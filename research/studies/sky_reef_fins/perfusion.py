"""Mass, wall stress and power for the two-way supply routes of a sky reef."""
from __future__ import annotations

import hashlib
import json
import math

import numpy as np

from shared.constants import CM1_WATER_DENSITY, GAS_CONSTANT, JULIAN_DAY, JULIAN_YEAR_DAYS
from . import choice, circulation, run_circulation

HERE, ROOT = run_circulation.HERE, run_circulation.ROOT
HOUR = JULIAN_DAY/24


def inputs():
    prior, ring, control, _, speed, _, digests = run_circulation.inputs()

    def read(name, expected=None):
        raw = (HERE/name).read_bytes()
        sha = hashlib.sha256(raw).hexdigest()
        if expected is not None and sha != expected:
            raise ValueError(f'changed input {name}')
        digests[name] = sha
        return raw

    cfg = json.loads(read('perfusion_scenarios.json'))
    product = 'results/circulation.json'
    parent = json.loads(read(product, cfg['parents'][product]))
    if parent['schema'] != 'terluna.research.reef-circulation/1':
        raise ValueError('unknown circulation study')
    for name, sha in parent['producer']['inputs_sha256'].items():
        if digests.get(name) != sha:
            raise ValueError(f'changed circulation input {name}')
    read('perfusion.py')
    ref = json.loads(read('results/fin_motion.json', digests['results/fin_motion.json']))['reference']
    path = '../aerophytes/results/aerophytes.json'
    air = json.loads(read(path, digests[path]))
    baseline = dict(area=ref['area_m2'], groups=len(ring.y), gravity=ref['gravity_m_s2'],
                    surplus_kg_year=ref['surplus_kg_c_year'], surplus_w=ref['surplus_equivalent_w'],
                    spare=ref['spare_lift_kg'], water=air['assumptions']['reference']['free_water_kg_m2'],
                    temp_k=air['water']['air_10km']['temperature_c']+273.15,
                    spacing=parent['spacing_m'], budget=parent['budget'])
    return cfg, prior['circulation'], baseline, ring, control, speed, digests


def bundle(cfg, ref, length, hours, volume, density, viscosity, osmotic=0.):
    """Size identical tubes in each direction from total volume per m² and travel time."""
    bore = cfg['max_bore_m']
    efficiency = cfg['pump_efficiency']
    if min(bore, length, hours, volume, density, viscosity, efficiency) <= 0 or efficiency > 1:
        raise ValueError('invalid conduit dimensions or efficiency')
    total = volume*ref['area']
    section = total/(2*ref['groups']*length)
    count = math.ceil(section/(math.pi*bore**2/4))
    d = 2*math.sqrt(section/(math.pi*count))
    seconds = hours*HOUR
    flow = total/seconds
    speed = length/seconds
    reynolds = density*d*speed/viscosity
    if reynolds >= cfg['reynolds_limit']:
        raise ValueError('outside laminar screen')
    loss = 32*viscosity*speed*length/d**2 + cfg['minor_loss_coefficient']*density*speed**2/2
    pressure = loss+density*ref['gravity']*cfg['head_m']+osmotic
    limit = cfg['wall_stress_pa']
    # For a cylinder with outer / inner radius R, the inner hoop stress
    # is p (R²+1)/(R²-1). It cannot be less than p at any thickness.
    wall = stress = thickness = None
    if pressure < limit:
        ratio = max(1+cfg['minimum_thickness_over_radius'], 1+2*cfg['minimum_thickness_m']/d,
                    math.sqrt((limit+pressure)/(limit-pressure)))
        thickness = d*(ratio-1)/2
        wall = volume*cfg['wall_density_kg_m3']*(ratio**2-1)
        stress = pressure*(ratio**2+1)/(ratio**2-1)
    return dict(bores_each_direction=count, bore_m=d, volume_m3=total, liquid_kg_m2=volume*density,
                speed_m_s=speed, flow_m3_s=flow, reynolds=reynolds, loss_pa=loss,
                osmotic_pa=osmotic, design_pressure_pa=pressure, thickness_m=thickness,
                stress_pa=stress, wall_kg_m2=wall, pump_w=flow*loss/efficiency)


def dimension(tubes, ref, protocol, variant):
    cfg = dict(tubes, **variant)
    times = [variant.get('all_hours', v)*variant.get('time_factor', 1)
             for v in protocol['mixed_hop_h']['water_fast']]
    length = ref['spacing']*variant.get('length_factor', 1)
    w, c, p = [f*protocol['in_transit']*scale
               for f, scale in zip(ref['budget']['capacity_per_m2'], (1.e-3, 1.e-3, 1.e-6))]
    sugar = c*cfg['sucrose_kg_per_mol']/(12*cfg['carbon_kg_per_mol'])
    osmotic = 0.
    if variant.get('sucrose_osmotic_head'):
        osmotic = GAS_CONSTANT*ref['temp_k']*cfg['carbon_kg_m3']/(12*cfg['carbon_kg_per_mol'])
    rho, mu = CM1_WATER_DENSITY, cfg['water_viscosity_pa_s']
    routes = dict(water=bundle(cfg, ref, length, times[0], w/rho, rho, mu),
                  sugar=bundle(cfg, ref, length, times[1], c/cfg['carbon_kg_m3'],
                               cfg['sap_density_kg_m3'], cfg['sap_viscosity_pa_s'], osmotic),
                  mineral=bundle(cfg, ref, length, times[2], p/cfg['phosphorus_kg_m3'], rho, mu))
    if routes['sugar']['liquid_kg_m2'] <= sugar or routes['mineral']['liquid_kg_m2'] <= p:
        raise ValueError('no space for solvent')
    liquid = sum(r['liquid_kg_m2'] for r in routes.values())
    # Account for hydration of starch when carried as sucrose.
    starch = c/cfg['starch_c_fraction']
    water = liquid-starch-p
    wall = None
    if all(r['wall_kg_m2'] is not None for r in routes.values()):
        wall = sum(r['wall_kg_m2'] for r in routes.values())
    pump = sum(r['pump_w'] for r in routes.values())
    # Full-load calculation. The dynamic trial later charges the actual
    # fraction of carbon and phosphorus present at each departure.
    value = ref['surplus_w']/ref['surplus_kg_year']
    loading = cfg['loading_c_per_c']*24*JULIAN_YEAR_DAYS*ref['area']*value
    carbon = loading*c/times[1]
    phosphorus = loading*p/times[2]*12*cfg['carbon_kg_per_mol']/cfg['phosphorus_kg_per_mol']
    return dict(length_m=length, hours=times, routes=routes, liquid_kg_m2=liquid,
                starch_credit_kg_m2=starch, phosphorus_credit_kg_m2=p,
                water_in_motion_kg_m2=w, water_commitment_kg_m2=water, extra_carrier_kg_m2=water-w,
                remaining_free_water_kg_m2=ref['water']-water,
                wet_wall_kg_m2=wall, added_with_new_solvent_kg_m2=None if wall is None else wall+water-w,
                share_spare_lift=None if wall is None else wall*ref['area']/ref['spare'],
                pump_w=pump, carbon_loading_w=carbon, phosphorus_loading_w=phosphorus,
                loading_w=carbon+phosphorus, share_surplus=(pump+carbon+phosphorus)/ref['surplus_w'])


def history(case, ref, protocol, ring, control, kernels, charge=True):
    """Replay the drier comparison with work taken from each group's own store.

    Charge the full pumping allowance throughout, but scale solute loading
    with the departing payload. A shortfall invalidates continued service.
    """
    if case['wet_wall_kg_m2'] is None or case['remaining_free_water_kg_m2'] < 0:
        raise ValueError('unavailable structure or solvent')
    n = len(ring.y)
    state = circulation.Circuit(n, protocol, ref['budget'], case['hours'])
    stages = [(protocol['exposure_h'], circulation.mosaic(n, protocol, 1)),
              (protocol['rest_h'], protocol['uniform'])]
    stages.extend((s['hours'], s['ratios']) for s in protocol['stages'])
    # W equivalent -> fraction of one sector's carbon capacity per time step.
    c = ref['budget']['capacity_per_m2'][1]/1000
    cost = (ref['surplus_kg_year']/ref['surplus_w']*state.dt/
            (24*JULIAN_YEAR_DAYS*ref['area']*c))
    work = np.array([case['pump_w'], case['carbon_loading_w'], case['phosphorus_loading_w']])
    advantage = []
    end = []
    spent = 0.
    for hours, inputs_at_site in stages:
        for _ in range(circulation.steps(hours, state.dt)):
            before = state.fill()
            advantage.append(circulation.priorities(before, 1) @ protocol['water_light'])
            state.advance(inputs_at_site)
            if charge:
                required = cost*(work[0]+before[:, 1:] @ work[1:])
                paid = np.minimum(state.x[:, 1], required)
                state.x[:, 1] -= paid
                state.used[1] += paid.sum()
                state.unmet[1] += (required-paid).sum()
                spent += paid.mean()
        end.append(state.k)
    advantage.append(circulation.priorities(state.fill(), 1) @ protocol['water_light'])
    advantage = np.array(advantage)
    command = circulation.movement(ring, control, state.dt, kernels, advantage)
    times = state.dt*np.arange(len(command))
    ledger = state.accounts()
    return dict(phase_end_h=[i*state.dt for i in end],
                water_support=[int(np.sum(advantage[i] > 1.e-10)) for i in end],
                water_moment=[float(command[i]) for i in end],
                first_water_h=choice.first(times, command >= .9),
                first_light_h=choice.first(times, command <= -.9),
                carbon_spent_g_m2=spent*c*1000, unmet=ledger['shortfall'],
                balance_error=ledger['balance_error'])


def calc():
    cfg, protocol, ref, ring, control, speed, digests = inputs()
    cases = {name: dimension(cfg['tubes'], ref, protocol, variant)
             for name, variant in cfg['cases'].items()}
    dry = circulation.catch_case(protocol, protocol['dry_trial_catch'])
    kernels = circulation.relay_kernel(ring, control['relay_retention'][-1], speed, dry['dt_h']*HOUR)
    traces = {name: history(cases[name], ref, dry, ring, control, kernels)
              for name in cfg['histories']}
    traces['rim_unpriced'] = history(cases['rim'], ref, dry, ring, control, kernels, charge=False)
    return dict(schema='terluna.research.reef-perfusion/1',
                producer=dict(directory=str(HERE.relative_to(ROOT)), inputs_sha256=digests,
                              water_density_kg_m3=CM1_WATER_DENSITY, gas_constant_j_mol_k=GAS_CONSTANT,
                              day_s=JULIAN_DAY, year_days=JULIAN_YEAR_DAYS),
                evidence=cfg['evidence'],
                reading_rule='Cases price full transport capacity. Wet walls add mass. Water commitment reserves inventory from the free water allowance. Histories charge full pumping and loading per unit of departing solute in the drier trial. A null wall means pressure exceeds the stress limit. A negative water balance needs outside water.',
                reference=ref, cases=cases, histories=traces)


def rendered():
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        return float(f'{x:.10g}') if isinstance(x, float) else x
    return json.dumps(clean(calc()), indent=2, allow_nan=False)+'\n'


if __name__ == '__main__':
    destination = ROOT/'research/runs/sky_reef_fins/perfusion.json'
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(rendered())
    print(destination)
