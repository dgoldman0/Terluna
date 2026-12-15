"""A seasonal phosphorus budget for an imported and a resident aerial population."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS
from . import surface_sources

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def inputs():
    hashes = {}

    def read(name):
        raw = (HERE / name).read_bytes()
        hashes[name] = hashlib.sha256(raw).hexdigest()
        return raw

    cfg = json.loads(read('aeroplankton_scenarios.json'))
    data = {}
    for key, spec in cfg['parents'].items():
        path = spec['path']
        raw = read(path)
        if hashes[path] != spec['sha256']:
            raise ValueError(f'changed input {path}')
        data[key] = json.loads(raw)
        if data[key]['schema'] != spec['schema']:
            raise ValueError(f'unexpected schema for {path}')
    for name in ('aeroplankton.py', 'surface_sources.py', '../../../shared/constants.json'):
        read(name)
    return cfg, data, hashes


def environment(data, settings):
    prior = data['foraging']
    cloud = data['aerophytes']['environment']['cloud_fractions']['low_sky']
    angle = cloud['heights_km'].index(settings['cloud_height_km'])
    route = next(r for r in data['aerophytes']['water']['dry_intervals']
                 if r['path'] == 'equator_riding_10_km_mean_wind')
    old = data['parameters']['microbes']
    graze = data['aerial_ecology']['assumptions']
    motion = prior['motion']['low']
    horizontal = motion['fixed_thrust_m_s'] * motion['face_to_plan'] * JULIAN_DAY
    vertical = 2 * settings['cloud_height_km'] * 1000 * 24 / prior['vertical']['hours']
    p_fraction = graze['carbon_share_dry'] / graze['carbon_phosphorus_mass_ratio']
    targets = {}
    for row in prior['suspended_layer']:
        if row['mode'] != 'rowing' or row['tau'] != settings['reference_tau']:
            continue
        d = row['diameter_um']
        speed = next(x['speed_m_s'] for x in data['aerial_ecology']['settling'] if x['diameter_um'] == d)
        targets[d] = dict(stock_p_mg_m2=row['standing_p_mg_m2'], dry_ug_m3=row['dry_ug_m3'],
                          fall_m_day=speed * JULIAN_DAY)
    return dict(column_m=old['column_depth_m'], period_days=route['relative_period_days'],
                cloud_in_light=cloud['day'][angle], cloud_in_dark=cloud['night'][angle],
                rate_day=math.log(2) / old['doubling_days'], mortality_day=old['other_mortality_per_day'],
                removal_days=old['removal_days'], light=settings['bright_fraction'],
                row_m_day=horizontal, migrate_m_day=vertical, capture=graze['capture'],
                retained_p=settings['reef_retention'], p_fraction=p_fraction,
                c_per_p=graze['carbon_phosphorus_mass_ratio'],
                n_per_p=data['sea_nutrients']['setting']['nitrogen']['n_mg_per_mg_p'],
                target_tau=settings['reference_tau'], targets=targets,
                reef_p_mg_m2_year={k: v * 1000 for k, v in prior['nutrition']['mature_p_g_m2_year'].items()})


def grazing(env, cover, migrants):
    # Plan-area equivalent swept vertically per day. The lateral frontage is
    # already included in row_m_day. Top collection redirects ordinary fallout.
    path = env['row_m_day'] * (1 - migrants) + env['migrate_m_day'] * migrants
    per_reef = path * env['capture'] / env['column_m']
    return per_reef, per_reef * cover


def thresholds(env, settings, reference):
    """Rare population, plentiful resources, no shading. Independent tests for P and light."""
    rows = []
    for lifetime in env['removal_days']:
        for cover, migrants in [(0., 0.), (settings['reef_cover'], 0.)] + [
                (f, 1.) for f in settings['special_migrant_cover']]:
            _, eaten = grazing(env, cover, migrants)
            losses = 1 / lifetime + env['mortality_day'] + eaten
            lit_duty = losses / (env['rate_day'] * env['light'])
            cloud_rate = env['rate_day'] * env['light'] * env['cloud_in_light'] - losses
            rows.append(dict(removal_days=lifetime, cover=cover, migrating_share=migrants,
                             extra_loss_day=eaten, minimum_active_share_of_light=lit_duty,
                             clear_light_share_required=max(0., (lit_duty - env['cloud_in_light'])
                                                            / (1 - env['cloud_in_light'])),
                             required_extra_h=env['period_days'] * 24 * env['light']
                                              * max(0., lit_duty - env['cloud_in_light']),
                             cloud_only_multiplier=math.exp(cloud_rate * env['period_days']),
                             dark_survival=math.exp(-losses * (1 - env['light']) * env['period_days'])))
    caps = []
    for diameter, target in env['targets'].items():
        for lifetime in env['removal_days']:
            if target['fall_m_day'] * lifetime > env['column_m']:
                raise ValueError('physical lifetime inconsistent with sedimentation')
            export = target['stock_p_mg_m2'] * JULIAN_YEAR_DAYS / lifetime
            cap = reference['total_delivered'] / export
            pulse = reference['total_delivered'] / target['stock_p_mg_m2']
            caps.append(dict(diameter_um=diameter, removal_days=lifetime, export_mg_m2_year=export,
                             max_global_share=cap, max_tau=cap * env['target_tau'],
                             max_dry_ug_m3=cap * target['dry_ug_m3'],
                             area_ratio_required=1 / cap, instantaneous_annual_pulse_share=pulse,
                             all_emitted_over_export=reference['before_losses'] / export,
                             donor_ratios={k: v['delivered'] / export for k, v in reference['donors'].items()}))
    return dict(replacement=rows, phosphorus_caps=caps)


def depth_limits(env, settings):
    """Least slab depth with nonnegative rare growth at the prescribed duty.

    Shrinking the occupied depth changes settling and the pressure of grazers,
    leaving all other physical removal rates fixed.
    """
    cover = settings['reef_cover']
    rows = []
    for lifetime in env['removal_days']:
        for d, target in env['targets'].items():
            fall = target['fall_m_day']
            other = 1 / lifetime - fall / env['column_m']
            for active in (env['cloud_in_light'], settings['carried_wet_day_share'], 1.):
                margin = active * env['light'] * env['rate_day'] - env['mortality_day'] - other
                speed = fall + cover * env['row_m_day'] * env['capture']
                limit = speed / margin if margin > 0 else None
                rows.append(dict(diameter_um=d, reference_lifetime_days=lifetime, active_light=active,
                                 limiting_depth_m=limit, fits_column=limit is not None and limit <= env['column_m']))
    return rows


def cases(env, cfg, supply):
    settings = cfg['community']
    ordinary = settings['carried_wet_day_share']
    cloud = env['cloud_in_light']
    ref = supply['reference']
    specs = []

    def add(name, days, active, diameter=settings['reference_diameter_um'], scale=1.,
            cover=settings['reef_cover'], migrants=0., recycled=settings['recycled_mortality'],
            arrivals=settings['mobile_input_share'], total=ref['total_delivered'],
            nonmineral=ref['nonmineral_delivered'], depth=env['column_m']):
        per_reef, _ = grazing(env, cover, migrants)
        # Thin-layer runs keep horizontal residents inside the band. A full
        # vertical transit instead meets a fixed column of particles.
        if depth != env['column_m'] and migrants:
            raise ValueError('thinning implemented for horizontal residents only')
        per_reef *= env['column_m'] / depth
        extra = per_reef * cover
        rate = 1 / days + env['targets'][diameter]['fall_m_day'] * (1 / depth - 1 / env['column_m'])
        specs.append(dict(name=name, removal_days=days, effective_days=1 / rate, depth_m=depth,
                          active_light=active, diameter_um=diameter,
                          area_multiplier=scale, cover=cover, migrants=migrants, recycled=recycled,
                          input_p=total * scale, live_fraction=arrivals * nonmineral / total,
                          extra_loss_day=extra, captured_day=per_reef))

    for days in env['removal_days']:
        for active, name in [(cloud, 'cloud'), (ordinary, 'carry'), (1., 'all_light')]:
            for diameter in env['targets']:
                add(name, days, active, diameter)
            add(name + '_no_arrivals', days, active, arrivals=0.)
        for cover in settings['special_migrant_cover']:
            add('migration', days, ordinary, cover=cover, migrants=1.)
        for scale in settings['local_multipliers']:
            if scale != 1:
                add('focused', days, ordinary, scale=scale)
        for depth in settings['depths_m']:
            for diameter in env['targets']:
                add('thin', days, ordinary, diameter, depth=depth)
        # Flux over a donor's own area with the same transport efficiency.
        # The remote column receives that donor alone in these local trials.
        for key in ['forest', 'open', 'salt', 'fresh', 'lakes']:
            names = ['crowns', 'floor'] if key == 'forest' else [key]
            donor = ref['donors'][names[0]]
            stream = sum(ref['donors'][k]['delivered'] for k in names)
            flux = stream * ref['geography']['moon_km2'] / donor['area_km2']
            add('above_' + key, days, ordinary, total=flux, nonmineral=flux)
        for share in settings['mortality_recovery_cases']:
            add('recycling', days, ordinary, recycled=share)
        for name, donors in settings['arrival_groups'].items():
            eligible = sum(ref['donors'][k]['delivered'] for k in donors)
            # Keep the full nutrient stream. Only these donors contribute
            # living immigrants in the alternative.
            for active, phase in [(cloud, 'cloud'), (ordinary, 'carry')]:
                add(phase + '_from_' + name, days, active, nonmineral=eligible)
        for rate in settings['arrival_trials']:
            add('cloud_import', days, cloud, arrivals=rate)
        for source in supply['sensitivity']:
            if source['changed'] in ('transit_days', 'biology_grade', 'crown_share', 'ocean_enrichment'):
                amount = source['total_delivered']
                add(f"{source['changed']}={source['value']}", days, ordinary, total=amount,
                    nonmineral=amount - source['donors']['dust'])
    return specs


def integrate(env, specs, settings, steps=None):
    """Integrate living P and available P. Each column of the arrays is a different case."""
    n = steps or settings['steps_per_cycle']
    period = env['period_days']
    light = env['light']
    nlight = round(light * n)
    if not 0 < nlight < n or n < 4:
        raise ValueError('need two resolved phases')

    def array(key):
        return np.array([r[key] for r in specs])

    source = array('input_p') / JULIAN_YEAR_DAYS
    seed = source * array('live_fraction')
    physical = 1 / array('effective_days')
    mortality = env['mortality_day']
    recycled = array('recycled')
    grazed = array('extra_loss_day')
    lit = array('active_light') * env['rate_day']
    if (np.any(source <= 0) or np.any(seed < 0) or np.any(seed > source)
            or np.any(recycled < 0) or np.any(recycled > 1)):
        raise ValueError('invalid supply or recovery')
    stock = np.array([env['targets'][d]['stock_p_mg_m2'] for d in array('diameter_um')])
    opacity = env['target_tau'] / stock
    scale = source / physical
    # Start both pools occupied. The no-arrival control asks whether founders
    # persist after all further biological immigration stops.
    state = np.array([scale * .5, scale * .5])
    phases = [(lit, period * light / nlight, nlight), (None, period * (1 - light) / (n - nlight), n - nlight)]

    def rhs(x, daylight):
        b, available = x
        if daylight is None:
            growth = 0.
        else:
            # Integrate direct irradiance down the mixed column. B times
            # the mean transmitted light is (1-exp(-opacity*B))/opacity.
            lit_b = -np.expm1(-opacity * b) / opacity
            growth = daylight * lit_b * available / (b + available)
        return np.array([seed + growth - (physical + mortality + grazed) * b,
                         source - seed + recycled * mortality * b - physical * available - growth])

    def cycle(x, record=False):
        means = np.zeros((3, len(specs)))
        lo = hi = x[0]
        for rate, dt, count in phases:
            for _ in range(count):
                a = rhs(x, rate)
                x2 = x + .5 * dt * a
                b = rhs(x2, rate)
                x3 = x + .5 * dt * b
                c = rhs(x3, rate)
                x4 = x + dt * c
                d = rhs(x4, rate)
                if record:
                    means[:2] += dt * (x + 2*x2 + 2*x3 + x4) / 6
                    if rate is not None:
                        means[2] -= (dt / (6 * light)) * (np.expm1(-opacity * x[0]) + 2*np.expm1(-opacity * x2[0])
                                                         + 2*np.expm1(-opacity * x3[0]) + np.expm1(-opacity * x4[0]))
                x = x + dt * (a + 2*b + 2*c + d) / 6
                if record:
                    if x.min() < -1.e-12:
                        raise ArithmeticError('negative inventory')
                    lo = np.minimum(lo, x[0])
                    hi = np.maximum(hi, x[0])
        return x, means / period, lo, hi

    for iteration in range(1, settings['max_periods'] + 1):
        before = state
        state = cycle(before)[0]
        if np.max(np.abs(state - before) / scale) < settings['period_tolerance']:
            break
    else:
        raise ArithmeticError('seasonal inventory has not converged')
    end, (living, reserve, beam), low, high = cycle(state, True)
    growth = (end[0] - state[0]) / period + (mortality + grazed + physical) * living - seed
    # Fluxes averaged over a year, including the small change across the last cycle.
    removed = physical * (living + reserve)
    shed = mortality * living * (1 - recycled)
    caught = grazed * living
    drift = (end - state).sum(axis=0) / period
    discrepancy = (source - removed - shed - caught - drift) / source
    if not np.all(np.isfinite(end)) or np.max(np.abs(discrepancy)) > 1.e-9:
        raise ArithmeticError('phosphorus does not balance')
    rows = []
    for i, run in enumerate(specs):
        target = env['targets'][run['diameter_um']]
        share = living[i] / target['stock_p_mg_m2']
        intercept = target['fall_m_day'] / run['depth_m'] * env['capture'] * (1 - run['migrants'])
        retained = (run['captured_day'] + intercept) * living[i] * env['retained_p'] * JULIAN_YEAR_DAYS
        rows.append(dict(**run, mean_live_p=living[i], mean_free_p=reserve[i],
                         min_live_p=low[i], max_live_p=high[i], dry_ug_m3=share * target['dry_ug_m3'] * env['column_m'] / run['depth_m'],
                         tau=share * env['target_tau'], beam_removed=beam[i],
                         fixed_c_g_m2_year=growth[i] * JULIAN_YEAR_DAYS * env['c_per_p'] / 1000,
                         gross_n_mg_m2_year=growth[i] * JULIAN_YEAR_DAYS * env['n_per_p'],
                         live_input_p=seed[i] * JULIAN_YEAR_DAYS, physical_loss_p=removed[i] * JULIAN_YEAR_DAYS,
                         lost_remains_p=shed[i] * JULIAN_YEAR_DAYS, additional_catch_p=caught[i] * JULIAN_YEAR_DAYS,
                         retained_p_per_reef=retained, reef_fraction={k: retained / need
                             for k, need in env['reef_p_mg_m2_year'].items()}))
    return dict(periods=iteration, steps=n, maximum_relative_balance_error=max(abs(discrepancy)),
                maximum_relative_cycle_change=float(np.max(np.abs(end - state) / scale)), runs=rows)


def calc():
    cfg, products, hashes = inputs()
    setting = cfg['community']
    source = surface_sources.study(products, cfg)
    env = environment(products, setting)
    limits = thresholds(env, setting, source['reference'])
    limits['depths'] = depth_limits(env, setting)
    experiment = cases(env, cfg, source)
    seasonal = integrate(env, experiment, setting)
    return dict(schema='terluna.research.aeroplankton/1',
                producer=dict(module='research.studies.sky_ecology.aeroplankton', inputs_sha256=hashes),
                evidence=cfg['evidence'],
                reading_rule='All P stocks are mg/m² of receiving area. Annual P flows are mg/m²/year, '
                             'except retained_p_per_reef per m² of reef per year. Only the live stock '
                             'enters the dry mass and optical terms. The surface and upper stages are sequential. '
                             'The local area multiplier redistributes a fixed input. Scenarios are alternatives.',
                sources=source, habitat=env, limits=limits, seasonal=seasonal)


def rendered():
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        if isinstance(x, (float, np.floating)):
            return float(f'{x:.11g}')
        return x
    return json.dumps(clean(calc()), indent=2, allow_nan=False) + '\n'


if __name__ == '__main__':
    out = ROOT / 'research/runs/sky_ecology/aeroplankton.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(rendered())
    print(out)
