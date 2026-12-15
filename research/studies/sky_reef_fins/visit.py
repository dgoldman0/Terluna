"""Requirements for water access by the reference reef, independent of weather."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

from shared.constants import JULIAN_DAY, MOON_GM, MOON_RADIUS, MOON_SURFACE_GRAVITY, STANDARD_ATMOSPHERE
from . import contact, drinking

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def inputs():
    digests = {}

    def read(name, expected=None):
        raw = (HERE/name).read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        if expected and sha != expected:
            raise ValueError(f'changed input {name}')
        digests[name] = sha
        return raw

    cfg = json.loads(read('visit_scenarios.json'))
    products = {name: json.loads(read(name, sha)) for name, sha in cfg['parents'].items()}
    costs = products['results/perfusion.json']
    if costs['schema'] != 'terluna.research.reef-perfusion/1':
        raise ValueError('unknown circulation cost schema')
    names = ('results/fin_motion.json', 'results/fin_organs.json', 'organ_scenarios.json',
             '../aerophytes/results/aerophytes.json', 'results/circulation.json')
    for name in names:
        products[name] = json.loads(read(name, costs['producer']['inputs_sha256'][name]))
    for name in ('visit.py', 'contact.py', 'drinking.py'):
        read(name)
    return cfg, products, digests


def flight(air, ref, host, gross, params, steps=400):
    """Pump atmospheric air into a fixed-volume hull around a flexible gas cell.

    Represent pressure by one lumped value for inventory changes. Keep
    full vertical head and the earlier gust allowance in the stress budget.
    """
    sea, sky = (next(row for row in air['environment']['air'] if row['height_km'] == z)
                for z in (0, ref['altitude_km']))
    p0 = air['assumptions']['reference']['bottom_overpressure_pa']
    up, down, cd = (params[k] for k in ('up_kg_m2', 'down_kg_m2', 'vertical_cd'))
    if min(up, down, cd, gross) <= 0 or steps < 2:
        raise ValueError('infeasible flight inputs')
    column = host['gas_column_m']
    dz = ref['altitude_km']*1000/steps
    z = np.arange(steps+1)*dz

    def log_profile(key):
        return np.exp(np.linspace(math.log(sea[key]), math.log(sky[key]), steps+1))

    rho = log_profile('density_kg_m3')
    p = STANDARD_ATMOSPHERE*log_profile('pressure_atm')
    g = MOON_GM/(MOON_RADIUS+z)**2
    k = column*rho/p
    # Set gas inventory before departure, including the pressure allowance.
    lift = float(gross+up+p0*k[-1])
    neutral = (lift-gross)/k
    descending = neutral+down/k
    ascending = neutral-up/k
    head = ref['depth_m']*g*log_profile('lift_hydrogen_kg_m3')
    gust = next(d['design_pressure_pa'] for d in air['structure']['design_gusts']
                if d['height_km'] == ref['altitude_km'])
    unused = host['design_pressure_pa']-head-gust-descending
    down_v = np.sqrt(2*g*down/(rho*cd))
    up_v = np.sqrt(2*g*up/(rho*cd))

    def duration(v):
        return float(dz*.5*np.sum(1/v[:-1]+1/v[1:]))

    # With fixed gas inventory at local temperature its displaced air
    # mass at ambient pressure is constant. Only the outer term varies.
    adm = column*rho+k*descending
    draw = (adm[:-1]-adm[1:])/(.5*(rho[1:]+rho[:-1]))
    draw_pressure = .5*(descending[:-1]+descending[1:])+params['air_entry_loss_pa']
    work = (draw@draw_pressure+down/rho[-1]*draw_pressure[-1])/params['pump_efficiency']
    # From neutral aloft to descent, release at sea, then refill to
    # neutral at the top. No credit for energy recovered on release.
    work += up/rho[-1]*(.5*(neutral[-1]+ascending[-1])+params['air_entry_loss_pa'])/params['pump_efficiency']
    b = air['trim_cycle']['net_supported_kg_per_hydrogen_kg']
    fraction = lift/(column*sky['lift_hydrogen_kg_m3'])
    temp = sea['temperature_c']+273.15
    kelvin_loss = lift*sea['density_kg_m3']/sea['lift_hydrogen_kg_m3']/temp
    available = lift-gross-p0*k[0]
    return dict(lift_kg_m2=lift, hydrogen_kg_m2=lift/b, fill_fraction_at_height=fraction,
                down_s=duration(down_v), up_s=duration(up_v), contact_m_s=float(down_v[0]),
                bottom_sea_pa=float(descending[0]), bottom_top_pa=float(descending[-1]),
                min_pressure_margin_pa=float(unused.min()), sea_neutral_pa=float(neutral[0]),
                sea_air_per_pa_kg_m2=float(k[0]), max_extra_at_sea_kg_m2=float(available),
                cooling_loss_kg_m2_k=kelvin_loss, ascent_cooling_tolerance_k=float(available/kelvin_loss),
                air_m3_m2=float(draw.sum()), pump_j_m2=float(work),
                pressure_feasible=bool(unused.min()>=0 and ascending.min()>=p0-1.e-8),
                within_fill_reserve=bool(fraction <= air['assumptions']['reference']['maximum_lift_utilization']))


def recovery(air, lift, spendable, cfg, test):
    """Emergency disposal bounds with nominal pressure released, after contact."""
    ref = air['assumptions']['reference']
    source = ref['incident_cycle_mean_w_m2']*ref['assumed_full_solar_to_h2_lhv_efficiency']
    reserve = lift['max_extra_at_sea_kg_m2']
    cases = []
    for loss in cfg['gas_loss']:
        for cool in cfg['gas_cooling_k']:
            need = (lift['lift_kg_m2']*loss + (1-loss)*lift['cooling_loss_kg_m2_k']*cool
                    + test - reserve)
            cases.append(dict(gas_lost=loss, cooling_k=cool, shed_to_neutral_kg_m2=max(0., need),
                              positive_after_draining=spendable > need,
                              ideal_replacement_days=lift['hydrogen_kg_m2']*loss*
                              air['assumptions']['hydrogen_lhv_j_kg']/source/JULIAN_DAY))
    return dict(available_water_kg_m2=spendable, contact_cost_kg_m2=test,
                isothermal_loss_limit=(spendable+reserve-test)/lift['lift_kg_m2'], cases=cases)


def calc():
    cfg, data, digests = inputs()
    props, pads, feed = (cfg[key] for key in ('flight', 'contact', 'intake'))
    costs = data['results/perfusion.json']['cases']['rim']
    air = data['../aerophytes/results/aerophytes.json']
    sea = data['../south_sea_ocean/results/south_sea_ocean.json']['salt']['strengths']['ocean']
    waves = data['../../../climate/waves/results/nearside.json']
    old = data['results/fin_motion.json']
    ref = old['reference']
    host = next(m for m in air['size_limits']['10_km']['rows']['colony_module']
                if m['diameter_m']==ref['depth_m'] and m['all_gates'])
    area = math.sqrt(3)*ref['depth_m']**2/2
    count = ref['area_m2']/area
    cell = dict(area_m2=area, count=count, g=MOON_SURFACE_GRAVITY)
    rho = next(r['density_kg_m3'] for r in air['environment']['air'] if r['height_km']==0)
    diet = data['results/circulation.json']['budget']
    sip = drinking.study(cell, rho, sea, old['shapes'], props['up_kg_m2'], diet,
                         ref['surplus_equivalent_w'], feed)
    fin = data['results/fin_organs.json']['mechanics']['low']['correction'][props['fin_case']]
    pad_area = pads['pad_count']*2*math.pi*pads['pad_radius_m']*(pads['pad_radius_m']+pads['pad_stroke_m'])
    payload = dict(base=host['supported_kg_m2'], channels=costs['wet_wall_kg_m2'],
                   drive=fin['all_sites_blades_and_motor_kg']/ref['area_m2'],
                   intake=sip['low']['reference']['tube_wall_kg_m2'],
                   pad_shell=pad_area*props['pad_skin_kg_m2']/area)
    flight_case = flight(air, ref, host, sum(payload.values()), props)
    gamma = data['organ_scenarios.json']['mechanics']['water_line_n_m']
    water = contact.study(area, ref['depth_m'], sea['density_kg_m3'], rho, cell['g'], gamma,
                          flight_case['bottom_sea_pa'], props['down_kg_m2'], flight_case['contact_m_s'], pads)
    spendable = (air['assumptions']['reference']['free_water_kg_m2']-props['water_floor_kg_m2']
                 - costs['water_commitment_kg_m2'])
    for case in water['release']:
        if case['pad_kg_m2'] is not None:
            case['unassisted_margin_kg_m2'] = flight_case['max_extra_at_sea_kg_m2']-case['pad_kg_m2']
    # A sample wet release, conditional on getting through the plunge.
    sample = next(row for row in water['release'] if row['film_mm']==1 and row['seal_pa']==10)
    rescue = recovery(air, flight_case, spendable, props, sample['pad_kg_m2']) if sample['pad_kg_m2'] is not None else None
    # A low pass can trade pressure for a changing line load at a fixed
    # height. At engagement, filling the tube and pulling down require
    # venting air. On release that part has to be pumped back in.
    for name in ('low', 'high'):
        item = sip[name]
        lane = item['reference']['vane']
        if not lane:
            continue
        for visit in item['visits']:
            peak = lane['added_kg_m2']+visit['peak_gain_kg_m2']
            recovery_load = visit['drinks_day']*peak
            visit['required_bottom_pa'] = (flight_case['sea_neutral_pa']
                                           - peak/flight_case['sea_air_per_pa_kg_m2'])
            visit['air_pump_upper_j_m2_day'] = (recovery_load/rho*(flight_case['sea_neutral_pa']
                                                + props['air_entry_loss_pa'])/props['pump_efficiency'])
            visit['cooling_room_k'] = ((flight_case['max_extra_at_sea_kg_m2']-peak)
                                       /flight_case['cooling_loss_kg_m2_k'])
            # Gross duty cost at the reference pumping rate. Charge the
            # rim circulation at full capacity throughout the day.
            energy = visit['air_pump_upper_j_m2_day']*ref['area_m2']
            delivery = next(x for x in sip['delivery'] if x['hours']==feed['drinking_reference']['hours'])
            duty = delivery['hours']/24
            base = costs['share_surplus']+energy/(ref['surplus_equivalent_w']*JULIAN_DAY)
            visit['fresh_daily_fraction'] = base+duty*delivery['lift_share']
            visit['salt_daily_fraction'] = [base+duty*x['total_share'] for x in delivery['salt']]
            pump = visit['priming_trial_w_each']*count/ref['surplus_equivalent_w']
            visit['fresh_primed_daily_fraction'] = base+duty*pump
            visit['salt_primed_daily_fraction'] = [base+duty*(pump+x['separation_w']*
                (1+visit['additional_priming_fraction'])/ref['surplus_equivalent_w']) for x in delivery['salt']]
    cruise_s = flight_case['up_s']+flight_case['down_s']
    travel = dict(vertical_trip_h=cruise_s*24/JULIAN_DAY,
                  nominal_water_used_kg_m2=cruise_s*sip['daily_kg_m2']/JULIAN_DAY,
                  air_pump_j=flight_case['pump_j_m2']*ref['area_m2'],
                  air_pump_surplus_h=flight_case['pump_j_m2']*ref['area_m2']/ref['surplus_equivalent_w']*24/JULIAN_DAY,
                  horizontal_drift_km_per_m_s=cruise_s/1000)
    travel['water_use_over_trim_band'] = travel['nominal_water_used_kg_m2']/ref['trim_kg_m2']
    return dict(schema='terluna.research.reef-water-visit/1',
                producer=dict(directory=str(HERE.relative_to(ROOT)), inputs_sha256=digests,
                              day_s=JULIAN_DAY, gravity_m_s2=cell['g'], atmosphere_pa=STANDARD_ATMOSPHERE),
                evidence=cfg['evidence'],
                reading_rule='Compare full contact and intake-only service separately. Pressure control assumes matched water intake during travel. Each sensitivity varies one quantity about the reference. No wave exceedance is a landing probability.',
                cell=cell, payload_kg_m2=payload, flight=flight_case, travel=travel,
                south_sea=dict(density_kg_m3=sea['density_kg_m3'], salinity_g_kg=sea['salinity_g_kg']),
                separate_fresh_seas={key:dict(mean_hs_m=waves[key]['area_time_mean_hs_m'],
                                               fraction_above_half_m=waves[key]['area_time_fraction']['0.5'])
                                     for key in ('statistics', 'smythii_marginis')},
                contact=water, recovery=rescue, intake=sip)


def rendered():
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        if isinstance(x, float):
            return float(f'{x:.9g}')
        return x
    return json.dumps(clean(calc()), indent=2, allow_nan=False)+'\n'


if __name__ == '__main__':
    destination = ROOT/'research/runs/sky_reef_fins/visit.json'
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(rendered())
    print(destination)
