"""Hydration on a moving sky reef and constraints on a free drop."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from atmosphere.rain import drops
from atmosphere.radiative_convective.thermodynamics import R_VAPOUR, TRIPLE_POINT_K
from shared.constants import JULIAN_DAY, MOON_RADIUS, SYNODIC_MONTH_DAYS
from . import sun_paths as paths

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ARCHIVE = Path('/media/projectspace/terluna-research/gcm-runs')


def inputs():
    hashes = {}

    def read(name):
        raw = (HERE/name).read_bytes()
        hashes[name] = hashlib.sha256(raw).hexdigest()
        return raw

    cfg = json.loads(read('shade_scenarios.json'))
    products = {}
    for key, spec in cfg['parents'].items():
        name = spec['path']
        raw = read(name)
        if hashes[name] != spec['sha256']:
            raise ValueError(f'changed product {name}')
        data = json.loads(raw)
        if data['schema'] != spec['schema']:
            raise ValueError(f'changed schema {name}')
        products[key] = data
    for name in ('shade.py', 'sun_paths.py', '../../../shared/constants.json', '../../../shared/constants.py',
                 '../../../atmosphere/rain/drops.py', '../../../atmosphere/radiative_convective/thermodynamics.py',
                 '../../../climate/gcm/site_winds.py', '../../../climate/gcm/zonal_winds.py'):
        read(name)
    return cfg, products, hashes


def verify(path, sha):
    with path.open('rb') as stream:
        if hashlib.file_digest(stream, 'sha256').hexdigest() != sha:
            raise ValueError(f'archive hash mismatch at {path}')


def evaporation(temperature, pressure, rh, mixture, diameter_um):
    """Spherical diffusion to unsaturated air with evaporative cooling. No solute or ventilation."""
    if not 0 < rh < 1 or diameter_um <= 0:
        raise ValueError('need an evaporating drop')
    vapour = rh*drops.liquid_saturation_pressure(temperature)
    _, diffusivity, conductivity, _ = drops.transport(temperature, pressure, vapour/pressure, mixture)

    def flux(t):
        return diffusivity/R_VAPOUR * (drops.liquid_saturation_pressure(t)/t - vapour/temperature)

    def balance(t):
        return conductivity*(temperature-t) - drops.latent_heat(t)*flux(t)

    surface = brentq(balance, TRIPLE_POINT_K, temperature, xtol=1e-11)
    loss = flux(surface)
    return dict(rh=rh, diameter_um=diameter_um, surface_k=surface,
                dry_seconds=drops.WATER_DENSITY*(diameter_um*1.e-6)**2/(8*loss))


def parameters(products):
    aero, flow = products['aero'], products['flow']['budget']
    food = products['food']
    flight = products['visit']['flight']
    cost = next(x for x in aero['water']['needs'] if x['name'] == 'concentrating_cool_leaves')
    ambient = aero['water']['air_10km']
    motion = food['motion']['low']
    return dict(carbon_allowance=flow['capacity_per_m2'][1], reference_supply=flow['daily_cost_per_m2'][0],
                water_allowance=flow['capacity_per_m2'][0],
                daily_carbon=flow['daily_cost_per_m2'][1], full_carbon=flow['reference_gross_c_g_m2_day'],
                reference_price=flow['reference_water_g_m2_day']/flow['reference_gross_c_g_m2_day'],
                reference_gradient=cost['vpd_pa']/ambient['pressure_pa'],
                pump=food['vertical']['carbon_pump_g_m2'], speed=motion['unfiltered_m_s'],
                rowing_carbon=motion['rowing_share']*(flow['reference_gross_c_g_m2_day']-flow['daily_cost_per_m2'][1]),
                down_s=flight['down_s'], up_s=flight['up_s'])


def bounds(products, cfg):
    a = products['aero']
    env = a['water']['air_10km']
    mix = products['drops']['airs']['hot_world']['moon']['dry_fractions']
    drops_table = [evaporation(env['temperature_c']+273.15, env['pressure_pa'], rh, mix, size)
                   for rh in cfg['drop_rh'] for size in cfg['drop_diameter_um']]
    rates = products['plankton']['limits']['replacement']
    growth = [r for r in rates if r['cover'] > 0 and not r['migrating_share']]
    speed = {name: row['unfiltered_m_s'] for name, row in products['food']['motion'].items()}
    lat = [0., 60., 70.]
    base = cfg['start_km']
    sun = 2*np.pi*(MOON_RADIUS+1000*base)/(SYNODIC_MONTH_DAYS*JULIAN_DAY)
    p = parameters(products)
    hours = p['water_allowance']/products['flow']['budget']['daily_cost_per_m2'][0]*24
    lift = products['visit']['flight']['lift_kg_m2']
    fill = products['visit']['flight']['fill_fraction_at_height']
    buoyancy = {x['height_km']: x['lift_hydrogen_kg_m3'] for x in a['environment']['air']}
    return dict(drops=drops_table, active_fraction_all_hours=[
        dict(days=r['removal_days'], needed=r['minimum_active_share_of_light']*products['plankton']['habitat']['light'])
        for r in growth], hold_west_m_s={str(int(l)): sun*np.cos(np.deg2rad(l)) for l in lat},
        hours_at_reference_break_even=hours, horizontal=[
            dict(drag=k, speed_m_s=v, km_in_allowance=hours*3.6*v,
                 hours_to_shadow=[km/(3.6*v) for km in cfg['local_shadow_km']]) for k, v in speed.items()],
        half_leg_h={k: p[k]/7200 for k in ('down_s', 'up_s')},
        reference_leg_water_g_m2={k: p[k]/(2*JULIAN_DAY)*products['flow']['budget']['daily_cost_per_m2'][0]
                                  for k in ('down_s', 'up_s')},
        lift_kg_m2=lift, fill_10km=fill,
        fill_15km=fill*np.sqrt(buoyancy[10]/buoyancy[20]), fill_20km=fill*buoyancy[10]/buoyancy[20],
        design_limit=a['assumptions']['reference']['maximum_lift_utilization'])


def water(history, required, p, cfg, transmission=1., warm=True):
    """Throttle the same fraction of available assimilation throughout this window.

    A rate above one is impossible. Infeasible paths carry no water-saving claim.
    """
    _, beam, t, e, press, _ = np.moveaxis(history, -1, 0)
    light = beam*transmission
    active = (t >= TRIPLE_POINT_K)
    capacity = np.pi*light*p['full_carbon']*cfg['step_hours']/24 * active
    excess = cfg['hot_excess_k']*light if warm else 0.
    gradient = np.maximum(0., paths.saturated(t+excess)-e)/press
    price = p['reference_price']*gradient/p['reference_gradient']
    potential = capacity.sum(axis=0)
    duty = required / np.maximum(1.e-15, potential)
    used = price*capacity*np.minimum(1., duty)
    return dict(possible=duty <= 1., price=price, capacity=capacity, potential=potential,
                used=used, dose=used.sum(axis=0))


def attachment(habitat, cloud_active, days, survival, wet):
    """Minimum time on a wet host with unchanged losses and one round trip per reference cycle."""
    rate = habitat['rate_day']
    period = habitat['period_days']
    needed = days['needed'] - np.log(survival)/(period*rate)
    available = habitat['light']*wet
    if cloud_active >= needed:
        return 0.
    if available < needed:
        return None
    return (needed-cloud_active)/(available-cloud_active)


def buffered(p, cfg, trial, carbon, inflow):
    """Use photosynthesis to refill working carbon subject to light, temperature and actual water.

    A full store is the initial condition. Debit movement and upkeep uniformly.
    Return whether each route pays all bills so far, including draws from reserves.
    """
    dt = cfg['step_hours']
    debit = carbon*dt/cfg['duration_h']
    target = p['carbon_allowance']
    stock = np.full(trial['capacity'].shape[1:], target)
    water = np.full_like(stock, p['water_allowance'])
    ok = np.ones_like(stock, dtype=bool)
    for limit, price in zip(trial['capacity'], trial['price'], strict=True):
        water += inflow*dt/24
        stock -= debit
        gain = np.minimum(np.minimum(target-stock, limit), water/np.maximum(price, 1.e-12))
        water = np.clip(water-gain*price, 0., p['water_allowance'])
        stock += gain
        ok &= stock >= -1.e-10
    return dict(covered=ok, repaid=ok & (stock >= target-1.e-10),
                restored=ok & (stock >= target-1.e-10) & (water >= p['water_allowance']-1.e-10))


def midpoint(mask, values):
    return float(np.median(values[mask])) if mask.any() else None


def compare(route, cfg, p):
    h = route['history']
    good = route['ok']
    names = route['names']
    hours = cfg['duration_h']
    cost = p['daily_carbon']*hours/24
    extra = dict(drift=0., east=p['rowing_carbon']*hours/24, west=p['rowing_carbon']*hours/24,
                 lower=p['pump'], higher=p['pump'])
    need = cost + np.array([extra[k] for k in names])[:, None]
    normal = water(h, need, p, cfg)
    cool = water(h, need, p, cfg, warm=False)
    shade = water(h[:, 0], cost, p, cfg, cfg['shade_transmission'])
    # Local leaf angle changes only in strong light. Reflect the removed load.
    cap = np.minimum(1., cfg['shade_transmission']/np.maximum(h[:, 0, :, 1], 1.e-12))
    folded = water(h[:, 0], cost, p, cfg, cap)
    # Preserve all local weather and latitude while substituting the drifting
    # clock. This separates the change of hour from the change of temperature.
    unchanged = h.copy()
    unchanged[..., 1] = np.maximum(0., np.cos(np.deg2rad(h[..., 5])) *
                                  np.cos(np.deg2rad(h[:, :1, :, 0])))
    control = water(unchanged, need, p, cfg)
    services = {}
    for label, result, bill in [('normal', normal, need), ('shade', shade, cost),
                                ('folded', folded, cost), ('cool', cool, need)]:
        services[label] = {tag: buffered(p, cfg, result, bill, supply) for tag, supply in
                           [('dry', 0.), ('reference', p['reference_supply'])]}
    out = {}
    initial = route['start_hour']
    groups = dict(all=np.ones_like(initial, dtype=bool), noon=np.abs(initial) <= 15,
                  evening=initial >= 60, high_evening=(initial >= 60) & (np.abs(route['start_lat']) >= 60))
    for group, select in groups.items():
        d = select & good[0]
        eligible = d & normal['possible'][0]
        half = eligible & shade['possible']
        angled = eligible & folded['possible']
        low = eligible & cool['possible'][0]
        hot_water = normal['dose'][0]
        item = dict(launched=int(select.sum()), drift_valid=int(d.sum()), drift_can_pay=int(eligible.sum()),
                    drift_water=midpoint(eligible, hot_water),
                    cool_saving=midpoint(low, 1-cool['dose'][0]/np.maximum(hot_water, 1.e-12)),
                    shade_can_pay=int(half.sum()),
                    shade_saving=midpoint(half, 1-shade['dose']/np.maximum(hot_water, 1.e-12)),
                    folded_can_pay=int(angled.sum()),
                    folded_saving=midpoint(angled, 1-folded['dose']/np.maximum(hot_water, 1.e-12)),
                    options={}, stores={})
        for j, name in enumerate(names+['shade', 'folded', 'cool', 'higher_cool']):
            group_key = ('cool' if name == 'higher_cool' else name) if j >= len(names) else 'normal'
            idx = j if j < len(names) else (names.index('higher') if name == 'higher_cool' else 0)
            usable = d & good[idx]
            sub = dict(valid=int(usable.sum()))
            for tag, record in services[group_key].items():
                for key, flags in record.items():
                    values = flags if flags.ndim == 1 else flags[idx]
                    sub[tag+'_'+key] = int((values & usable).sum())
                    if key == 'covered':
                        drift = services['normal'][tag][key][0]
                        sub[tag+'_rescued'] = int((values & usable & ~drift).sum())
                        sub[tag+'_lost'] = int((~values & usable & drift).sum())
            item['stores'][name] = sub
        for i, name in enumerate(names):
            paired = d & good[i]
            both = paired & eligible & normal['possible'][i]
            dose = normal['dose'][i]
            ratio = dose/np.maximum(hot_water, 1.e-12)
            same = both & control['possible'][i]
            lag = route['final_hour'][i]-route['final_hour'][0]
            departure = cfg['step_hours']*(np.arange(h.shape[0])+1)
            if name in ('higher', 'lower'):
                end = p['up_s' if name == 'higher' else 'down_s']/7200
                weights = np.clip(1+(end-departure)/cfg['step_hours'], 0., 1.)
                transit = weights @ normal['used'][:, i]
            else:
                transit = np.zeros_like(dose)
            dim = np.mean(h[:, i, :, 1], axis=0)
            baseline = np.mean(h[:, 0, :, 1], axis=0)
            # Unwrapped hour. Daylight crossing here is geometric and horizontal.
            behind = (h[:, i, :, 0] >= 90.) & (h[:, 0, :, 0] < 90.)
            angles = np.vstack((initial, h[:, i, :, 0], route['final_hour'][i]))
            western_sunrise = np.any((angles[1:] < 90.) & (angles[:-1] >= 90.), axis=0)
            item['options'][name] = dict(
                western_sunrise=int((western_sunrise & paired).sum()),
                ever_reversed=int((paired & (np.diff(angles, axis=0) < 0).any(axis=0)).sum()),
                valid=int(paired.sum()), can_pay=int((paired & normal['possible'][i]).sum()),
                paired_can_pay=int(both.sum()), added_access=int((paired & ~eligible & normal['possible'][i]).sum()),
                lost_access=int((paired & eligible & ~normal['possible'][i]).sum()),
                median_final_shift_deg=midpoint(paired, lag), median_abs_shift_deg=midpoint(paired, abs(lag)),
                p90_abs_shift_deg=float(np.percentile(abs(lag[paired]), 90)) if paired.any() else None,
                extra_dark_h=midpoint(paired, behind.sum(axis=0)*cfg['step_hours']),
                any_extra_dark=int((paired & behind.any(axis=0)).sum()),
                mean_beam_change=midpoint(paired, dim-baseline),
                water=midpoint(both, dose), water_saving=midpoint(both, 1-ratio),
                saving_with_cool_leaves=midpoint(both, 1-cool['dose'][i]/np.maximum(cool['dose'][0], 1.e-12)),
                saves_water=int((both & (ratio < 1-1.e-9)).sum()),
                saving_at_least_tenth=int((both & (ratio <= .9)).sum()),
                clock_pairs=int(same.sum()),
                clock_saving=midpoint(same, 1-dose/np.maximum(control['dose'][i], 1.e-12)),
                clock_abs_saving=midpoint(same, abs(1-dose/np.maximum(control['dose'][i], 1.e-12))),
                fits_trim=int((both & (dose <= p['water_allowance'])).sum()),
                outbound_fits_trim=int((both & (transit <= p['water_allowance'])).sum()) if i>=3 else None,
                outbound_water=midpoint(both, transit) if i>=3 else None)
        out[group] = item
    return out


def launch(w, cfg, p):
    # Same sample grid across options and refinements.
    records = np.arange(0, len(w['phases'])-1-cfg['duration_h']*3600/w['seconds'], cfg['release_spacing_records'], dtype=int)
    trials = [paths.tracks(w, cfg, p, p['speed'], i) for i in records]
    return dict(names=trials[0]['names'], history=np.concatenate([x['history'] for x in trials], axis=2),
                final_hour=np.concatenate([x['final_hour'] for x in trials], axis=1),
                ok=np.concatenate([x['ok'] for x in trials], axis=1),
                start_lat=np.concatenate([x['start_lat'] for x in trials]),
                start_hour=np.concatenate([x['start_hour'] for x in trials]))


def refinement(w, cfg, p, base):
    fine = dict(cfg, step_hours=cfg['step_hours']/2)
    check = compare(launch(w, fine, p), fine, p)
    first, second = base['all']['options'], check['all']['options']
    def delta(key):
        return max(abs(first[x][key]-second[x][key]) for x in first)
    store_change = max(abs(base['all']['stores'][x]['reference_covered'] -
                           check['all']['stores'][x]['reference_covered']) for x in base['all']['stores'])
    return dict(max_covered_count_change=store_change, max_median_change_deg=delta('median_final_shift_deg'), max_median_saving_change=delta('water_saving'),
                max_valid_count_change=delta('valid'), max_paired_count_change=delta('paired_can_pay'))


def calculate(archive=ARCHIVE):
    cfg, products, digests = inputs()
    trial = cfg['trial']
    p = parameters(products)
    limits = bounds(products, trial)
    years = {}
    for name, expected in cfg['archives'].items():
        file = archive/name
        verify(file, expected)
        wind = products['wind']
        recorded = wind['producer']['inputs'].get('climate/gcm/runs/'+name)
        if recorded and not expected.startswith(recorded):
            raise ValueError('archive disagrees with the zonal wind study')
        w = paths.weather(file, wind, trial)
        runs = compare(launch(w, trial, p), trial, p)
        sky = paths.sky(w, trial)
        active = next(x['cloud_active'] for x in sky['occupancy']
                      if x['height_km'] == trial['start_km'] and x['band'] == 'low')
        sky['host_fraction'] = [dict(days=r['days'], return_survival=s, host_wet_daylight=wet,
            needed=attachment(products['plankton']['habitat'], active, r, s, wet))
            for r in limits['active_fraction_all_hours'] for wet in trial['host_wet_daylight']
            for s in trial['return_survival']]
        years[name] = dict(solar_step_error_deg=w['phase_error_deg'], sky=sky, routes=runs,
                           refinement=refinement(w, trial, p, runs))
    return dict(schema='terluna.research.shade/1', producer=dict(module='research.studies.sky_ecology.shade',
                inputs_sha256=digests, archives_sha256=cfg['archives']), evidence=cfg['evidence'],
                reading_rule='Route hours begin at geometric solar angle in degrees, noon zero. '
                'Route water is median transpiration in g per m² of reef over the trial at matched net carbon. '
                'Savings are median paired fractions of unshaded drift water, except clock savings relative '
                'to the same route with drift solar hour. Both must meet demand. Positive means less water. '
                'Dose beyond trim requires replacement. Sky active shares are fractions of total area-time.',
                physiology=p, limits=limits, years=years)


def rendered(archive=ARCHIVE):
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        if isinstance(x, (float, np.floating)):
            return float(f'{x:.9g}')
        return x
    return json.dumps(clean(calculate(archive)), indent=2, allow_nan=False)+'\n'


if __name__ == '__main__':
    out = ROOT/'research/runs/sky_ecology/shade.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(rendered())
    print(out)
