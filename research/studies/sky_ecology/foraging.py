"""Particle budgets, sustained aerial grazing and imports to a mature sky reef."""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS, MOON_SURFACE_GRAVITY, STANDARD_GRAVITY
from . import encounters

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
YEAR = JULIAN_YEAR_DAYS * JULIAN_DAY


def inputs():
    hashes = {}

    def read(name):
        raw = (HERE / name).read_bytes()
        hashes[name] = hashlib.sha256(raw).hexdigest()
        return raw

    cfg = json.loads(read('foraging_scenarios.json'))
    parents = {}
    for key, spec in cfg['parents'].items():
        name = spec['path']
        raw = read(name)
        if hashes[name] != spec['sha256']:
            raise ValueError(f'changed input {name}')
        parents[key] = json.loads(raw)
        if parents[key]['schema'] != spec['schema']:
            raise ValueError(f'unexpected schema {name}')
    for filename in ('foraging.py', 'encounters.py', '../../../shared/constants.json'):
        read(filename)
    return cfg, parents, hashes


def mode_mass(mode, density, cuts):
    """Third moment in µg/m³ and its analytic partition by dry physical diameter."""
    sigma = math.log(mode['sigma'])
    d = mode['d_nm'] / 1e3
    # cm^-3 * µm^3 * kg/m³ -> µg/m³.
    mass = math.pi / 6 * mode['number_cm3'] * d**3 * density * 1e-3 * math.exp(4.5 * sigma**2)
    median = d * math.exp(3 * sigma**2)
    cdf = [0.] + [.5 * math.erfc(math.log(median / cut) / (math.sqrt(2) * sigma))
                   for cut in cuts] + [1.]
    return mass, [mass * (b - a) for a, b in zip(cdf, cdf[1:])]


def ground(aerosol, cfg):
    rows = []
    for region, record in aerosol['regions'].items():
        for case in cfg['particle_cases']:
            for phase in ('day', 'night'):
                modes = record['cases'][case][phase]['modes']
                cuts = cfg['diameter_cuts_um']
                bins = [0.] * (len(cuts) + 1)
                parts = {}
                for mode in modes:
                    name = mode['name']
                    densities = cfg['density_kg_m3']
                    mass, split = mode_mass(mode, densities.get(name, densities['remaining']), cuts)
                    parts[name] = parts.get(name, 0.) + mass
                    bins = [a + b for a, b in zip(bins, split)]
                rows.append(dict(region=region, case=case, phase=phase,
                                 number_cm3=sum(m['number_cm3'] for m in modes),
                                 mixed_depth_m=record['weather'][phase]['mixed_layer_km'] * 1000,
                                 dry_ug_m3=sum(parts.values()), by_mode_ug_m3=parts, by_size_ug_m3=bins))
    return rows


def gravity_cases(settling, cfg):
    """Equal areal emission into a well mixed column. Only fall speed scales with gravity."""
    results = []
    height = cfg['source_height_m']
    for entry in settling:
        moon = entry['speed_m_s']
        earth = moon * STANDARD_GRAVITY / MOON_SURFACE_GRAVITY
        for days in cfg['other_loss_days']:
            # At steady state, source flux = concentration * (fall speed + H / lifetime).
            ratio = (earth + height / (days * JULIAN_DAY)) / (moon + height / (days * JULIAN_DAY))
            deep = (earth + height / (days * JULIAN_DAY)) / (moon + cfg['deep_height_m'] / (days * JULIAN_DAY))
            results.append(dict(diameter_um=entry['diameter_um'], other_days=days,
                                moon_m_s=moon, earth_m_s=earth, moon_to_earth_mass=ratio,
                                moon_to_earth_settled_flux=ratio * moon / earth,
                                deeper_moon_mass_ratio=deep))
    return results


def speeds(data, cfg):
    """Horizontal speeds refer to air. A reef towed by its tubes slips relative to wind."""
    fin = data['fin_motion']
    ref = fin['reference']
    face = ref['diameter_m'] * ref['depth_m']
    result = {}
    for shape in ('low', 'high'):
        row = fin['shared_air'][shape]['forward']
        target = row['targets'][0]
        v0 = row['test_speed_m_s']
        work = target['wet_and_air_fraction'] * (v0 / target['air_speed_m_s'])**3
        extra = cfg['frontal_drag'] * face / fin['shapes'][shape]['drag_area_m2']
        tow = data['visit']['intake'][shape]['reference']
        result[shape] = dict(unfiltered_m_s=v0, face_to_plan=face / ref['area_m2'],
                             rowing_share=work, fixed_thrust_m_s=v0 / math.sqrt(1 + extra),
                             added_drag_share=extra, tow_slip_m_s=tow['wind_water_m_s'] - tow['vane']['speed_m_s'],
                             tow_duty=tow['hours'] / 24,
                             continuous_slip_m_s=tow['wind_water_m_s'] - next(
                                 r['vane']['speed_m_s'] for r in data['visit']['intake'][shape]['sensitivity']
                                 if r['changed'] == 'hours' and r['value'] == 24))
    return result


def intercepts(data, cfg, speeds_by_shape):
    """Reference biological mode. Integrate over mass, keeping downward and lateral fluxes separate."""
    spec = data['open_moon_aerosol']['regions']['wet_land']['cases'][cfg['reference_phase']]
    day = cfg['day_angle_deg'] / 180
    density = cfg['density_kg_m3']['biological']
    x, weights = np.polynomial.hermite.hermgauss(cfg['quadrature_order'])
    weights = weights / math.sqrt(math.pi)
    mu = data['fin_motion']['reference']['dynamic_viscosity_proxy_pa_s']
    mass = falling = 0.
    sizes = []
    for key, duty in [('day', day), ('night', 1 - day)]:
        mode = next(m for m in spec[key]['modes'] if m['name'] == 'biological')
        s = math.log(mode['sigma'])
        diameter = 1e-9 * mode['d_nm'] * np.exp(3 * s**2 + math.sqrt(2) * s * x)
        weight = weights * mode_mass(mode, density, [])[0] * duty
        # Stokes continuum settling of coarse particles. Slip omitted for this proxy.
        falling += np.dot(weight, density * MOON_SURFACE_GRAVITY * diameter**2 / (18 * mu))
        mass += weight.sum()
        sizes.append((diameter, weight))
    horizontal = []
    for shape, entry in speeds_by_shape.items():
        for mode in ('drift', 'rowing', 'drinking', 'continuous_tow'):
            v, duty = {'drift': (0., 1.), 'rowing': (entry['fixed_thrust_m_s'], 1.),
                       'drinking': (entry['tow_slip_m_s'], entry['tow_duty']),
                       'continuous_tow': (entry['continuous_slip_m_s'], 1.)}[mode]
            width = cfg['coarse_impactor_mm'] / 1000
            flux = 0.
            for d, w in sizes:
                stokes = density * d**2 * v / (9 * mu * width)
                flux += np.dot(w, stokes / (stokes + math.pi / 2))
            projected = entry['face_to_plan'] * v * duty
            horizontal.append(dict(shape=shape, mode=mode, speed_m_s=v, duty=duty,
                                   lateral_m3_m2_s=projected, impact_proxy=flux / mass,
                                   incident_g_m2_year=projected * mass * YEAR / 1e6))
    return dict(bio_ug_m3=mass, settling_m_s=falling / mass, incident_top_g_m2_year=falling * YEAR / 1e6,
                horizontal=horizontal)


def needs(data):
    phos = data['sky_ecology']['phosphorus']
    return {x['edge']: x for x in phos['loops'] if x['state'] == 'mature'
            and x['retention_case'] == 'earth_forest' and x['body'] == 'sky_reef_60m'}


def food_value(data, cfg, collection):
    """Per square metre of footprint, before rain or dusty fallout credits."""
    traits = data['aerial_ecology']['assumptions']
    c = traits['carbon_share_dry']
    usable_c = c * traits['assimilation']
    # Convert atomic P:C using the same elemental weights as the earlier C:P comparison.
    bio_p = c * cfg['bio_p_c_atomic'] * cfg['redfield_c_p_atomic'] / traits['carbon_phosphorus_mass_ratio']
    costs = data['circulation']['budget']['daily_cost_per_m2']
    p_need = {k: x['need_g_m2_year'] for k, x in needs(data).items()}
    top = collection['incident_top_g_m2_year']
    for row in collection['horizontal']:
        side = row['incident_g_m2_year']
        caught = traits['capture'] * (top + side)
        retained = caught * bio_p * cfg['dry_p_retained']
        row.update(caught_g_m2_year=caught, retained_p_g_m2_year=retained,
                   assimilated_c_g_m2_year=caught * usable_c,
                   carbon_fraction=caught * usable_c / (costs[1] * JULIAN_YEAR_DAYS),
                   phosphorus_fraction={k: retained / n for k, n in p_need.items()},
                   needed_ug_m3={k: collection['bio_ug_m3'] * n / retained for k, n in p_need.items()},
                   carbon_needed_ug_m3=collection['bio_ug_m3'] * costs[1] * JULIAN_YEAR_DAYS / (caught * usable_c),
                   even_perfect_p_g_m2_year=(top + side) * bio_p,
                   impact_side_p_g_m2_year=side * row['impact_proxy'] * bio_p * cfg['dry_p_retained'])
    # A sphere's frontal and plan areas coincide. A hypothetical filter can occupy the entire face.
    speed = next(r['speed_m_s'] for r in collection['horizontal'] if r['shape'] == 'low' and r['mode'] == 'rowing')
    giant_need = next(x['need_g_m2_year'] for x in data['sky_ecology']['phosphorus']['loops']
                      if x['body'] == 'round_giant_1km' and x['retention_case'] == 'earth_forest'
                      and x['state'] == 'mature' and x['edge'] == 'low')
    lateral = collection['bio_ug_m3'] * speed * YEAR / 1e6
    giant = (lateral + collection['incident_top_g_m2_year']) * bio_p * traits['capture'] * cfg['dry_p_retained']
    return dict(mature_p_g_m2_year=p_need, biological_p_fraction=bio_p,
                round_at_same_speed=dict(speed_m_s=speed, retained_p_g_m2_year=giant,
                                         lean_need_g_m2_year=giant_need, fraction=giant / giant_need))


def living_layer(data, cfg, air, speeds_by_shape):
    """Optical-depth-limited alternative to the ground spectra. Replacement is a separate test."""
    eco = data['aerial_ecology']
    traits = eco['assumptions']
    fall = {r['diameter_um']: r['speed_m_s'] for r in eco['settling']}
    need = needs(data)
    b = data['circulation']['budget']
    speed = speeds_by_shape['low']
    rim = speed['face_to_plan'] * speed['fixed_thrust_m_s']
    p = traits['carbon_share_dry'] / traits['carbon_phosphorus_mass_ratio']
    edible = traits['carbon_share_dry'] * traits['assimilation']
    rows = []
    for pop in data['aerial_productivity']['microbial_optical_scenarios']:
        d = pop['diameter_m'] * 1e6
        tau = pop['optical_depth']
        concentration = pop['dry_concentration_mg_m3'] * 1000
        if not math.isclose(concentration * 1e-9 * cfg['layer_m'], pop['dry_column_kg_m2']):
            raise ValueError('optical column depth changed')
        for mode, sweep, work in [('drift', 0., 0.), ('rowing', rim, speed['rowing_share'])]:
            flux = (fall[d] + sweep) * traits['capture']
            caught = flux * concentration * YEAR / 1e6
            retained = caught * p * air['dry_p_retained']
            # Top interception substitutes for some sedimentation at the base.
            # Rim catch is an extra sink in the mixed column.
            growth = pop['growth_minus_removal_per_day']
            grazing = []
            for cover in cfg['covers']:
                loss = cover * sweep * traits['capture'] * JULIAN_DAY / cfg['layer_m']
                for lifetime in cfg['removal_days']:
                    if 1 / lifetime < fall[d] * JULIAN_DAY / cfg['layer_m']:
                        raise ValueError('total removal below settling floor')
                    net = growth[str(float(lifetime))] - loss
                    grazing.append(dict(cover=cover, total_removal_days=lifetime, extra_loss_day=loss,
                                        net_growth_day=net, replaceable=net >= 0))
            penalty = pop['light_removed_fraction_geometric'] * b['reference_gross_c_g_m2_day'] * JULIAN_YEAR_DAYS
            cost = work * (b['reference_gross_c_g_m2_day'] - b['daily_cost_per_m2'][1]) * JULIAN_YEAR_DAYS
            needed = {edge: tau * n['need_g_m2_year'] / retained for edge, n in need.items()}
            rows.append(dict(mode=mode, diameter_um=d, tau=tau, dry_ug_m3=concentration,
                             catch_g_m2_year=caught, assimilated_c_g_m2_year=caught * edible,
                             retained_p_g_m2_year=retained, required_tau=needed,
                             standing_p_mg_m2=pop['dry_column_kg_m2'] * p * 1e6,
                             # Total physical removal includes sedimentation and precipitation.
                             physical_p_loss_mg_m2_year={str(days): pop['dry_column_kg_m2'] * p * 1e6 * JULIAN_YEAR_DAYS / days
                                                         for days in cfg['removal_days']},
                             direct_beam_loss_c_g_m2_year=penalty, row_cost_c_g_m2_year=cost,
                             relative_c_g_m2_year=caught * edible - cost - penalty, replacement=grazing))
    return rows


def vertical(data, sky, cfg, collection, food):
    """Two legs over 10 km. Uniform food is a requirement. The true profile is unknown."""
    trip = data['visit']['travel']
    ref = data['fin_motion']['reference']
    height = ref['altitude_km'] * 1000
    duration = trip['vertical_trip_h'] / 24
    traits = data['aerial_ecology']['assumptions']
    carbon_g = trip['air_pump_j'] / ref['area_m2'] * (
        ref['surplus_kg_c_year'] * 1000 / (ref['surplus_equivalent_w'] * YEAR))
    fixed_c = data['circulation']['budget']['daily_cost_per_m2'][1] * duration
    p_need = {edge: amount * 1000 * duration / JULIAN_YEAR_DAYS
              for edge, amount in food['mature_p_g_m2_year'].items()}
    layers = [('ground_transfer', collection['bio_ug_m3'], food['biological_p_fraction'])]
    growth = None
    for pop in data['aerial_productivity']['microbial_optical_scenarios']:
        if pop['optical_depth'] == sky['reference_tau']:
            if growth is not None and growth != pop['growth_minus_removal_per_day']:
                raise ValueError('size-specific growth requires separate population limits')
            growth = pop['growth_minus_removal_per_day']
            layers.append((f"layer_{pop['diameter_m'] * 1e6:g}um",
                           pop['dry_concentration_mg_m3'] * 1000,
                           traits['carbon_share_dry'] / traits['carbon_phosphorus_mass_ratio']))
    cases = []
    for name, concentration, p in layers:
        for fresh in (1, 2):
            # One productive leg, or two independent parcels. Ignore the smaller settling speed.
            swept = fresh * height
            incident_g = concentration * swept / 1e6
            p_at_full_capture = incident_g * p * 1000 * cfg['dry_p_retained']
            caught = incident_g * traits['capture']
            support = {k: duration * traits['capture'] * p_at_full_capture / n for k, n in p_need.items()}
            cases.append(dict(source=name, fresh_legs=fresh, incident_g_m2=incident_g,
                              days_covered=support,
                              retained_p_mg_m2=traits['capture'] * p_at_full_capture,
                              required_capture={k: n / p_at_full_capture for k, n in p_need.items()},
                              assimilated_c_g_m2=caught * traits['carbon_share_dry'] * traits['assimilation']))
    # Consider a population repeatedly making this circuit without lingering
    # at sea. The well-mixed stock is renewed across the full optical column.
    if growth is None:
        raise ValueError('missing reference column')
    crossing = height * 2 * traits['capture'] / (sky['layer_m'] * duration)
    limits = []
    for lifetime in sky['removal_days']:
        rate = growth[str(float(lifetime))]
        limits.append(dict(removal_days=lifetime, maximum_continuous_cover=max(0., rate / crossing),
                           net_day=[rate - f * crossing for f in sky['covers']]))
    return dict(hours=trip['vertical_trip_h'], carbon_pump_g_m2=carbon_g, fixed_c_g_m2=fixed_c,
                need_p_mg_m2=p_need,
                cases=cases, repeated_limits=limits, covers=sky['covers'])


def community(data, cfg, capture, retained):
    """External P need before any rain or dust, litter routing and the residual animal subsidy."""
    sky = data['sky_ecology']
    p = sky['phosphorus']
    ref = data['fin_motion']['reference']
    cases = []
    # Global outer bound if every grain raised entered this sky community.
    dust = [r['phosphorus_mg_m2_yr'] for r in data['dust']['natural']['central']]
    for edge, body in needs(data).items():
        for retention in ('organism_only', 'earth_forest', 'designed_pools'):
            candidates = [x for x in p['loops'] if x['body'] == body['body'] and x['state'] == 'mature'
                          and x['edge'] == edge and x['retention_case'] == retention]
            r, = candidates
            annual = r['need_g_m2_year']
            same_area = r['litter_g_m2_year'] * cfg['litter_interception']
            cover = cfg['turnover_cover']
            # Independent vertical ordering of two patches. A directed pair instead
            # places one lower reef beneath one upper reef, with no top-up from below.
            random = same_area * cover / 2
            cases.append(dict(edge=edge, retention=retention, need_g_m2_year=annual,
                              litter_g_m2_year=r['litter_g_m2_year'],
                              random_recovered_g_m2_year=random,
                              paired_lower_g_m2_year=same_area, pair_mean_need_g_m2_year=annual - same_area / 2))
    flyers = []
    for row in p['roosting_flyers_per_body']:
        if (row['body'], row['retention_case'], row['state']) != ('sky_reef_2km', 'earth_forest', 'mature'):
            continue
        edge = row['edge']
        gross = needs(data)[edge]['need_g_m2_year']
        grazer = p['consumers']['sky_reef_60m'][edge]
        grams = [row['need_kg_year'] * 1000 / n for n in row['roosting_flyers']]
        for tag, caught in capture.items():
            # Assign this one supply to the whole community. Do not add the earlier dust/rain credit.
            deficit = max(0., gross - caught)
            # Alternative allocation. Feed the undigested catch directly to
            # grazers. Their earlier dietary shortfall already includes assimilation.
            grazer_share = caught / retained / grazer['subsidy_for_carbon_limit_g_m2_year']
            flyers.append(dict(edge=edge, diet=tag, p_g_m2_year=caught, deficit_g_m2_year=deficit,
                               alternative_grazer_gap_fraction=grazer_share,
                               roost_equivalents=[deficit * ref['area_m2'] / x for x in grams]))
    global_dust = []
    for cover in cfg['covers']:
        for edge, r in needs(data).items():
            demand = r['need_g_m2_year'] * cover * 1000
            global_dust.append(dict(cover=cover, edge=edge, demand_mg_m2_year=demand,
                                    fraction_of_natural_supply_needed=[demand / x for x in dust]))
    return dict(litter=cases, roosts=flyers, global_dust=global_dust, natural_dust_p_mg_m2_year=dust)


def calc():
    cfg, data, hashes = inputs()
    air, sky = cfg['air'], cfg['sky']
    eco = data['aerial_ecology']
    spectra = ground(data['open_moon_aerosol'], air)
    speed = speeds(data, air)
    catch = intercepts(data, air, speed)
    food = food_value(data, air, catch)
    living = living_layer(data, sky, air, speed)
    layer = next(r for r in living if r['mode'] == 'rowing' and r['diameter_um'] == 10
                 and r['tau'] == sky['reference_tau'])
    capture = {row['mode']: row['retained_p_g_m2_year'] for row in catch['horizontal'] if row['shape'] == 'low'}
    capture['suspended_layer'] = layer['retained_p_g_m2_year']
    drift = next(r for r in living if r['mode'] == 'drift' and r['diameter_um'] == 10
                 and r['tau'] == sky['reference_tau'])
    rich = dict(moving=layer, still=drift)
    return dict(schema='terluna.research.sky-foraging/1',
                producer=dict(module='research.studies.sky_ecology.foraging', inputs_sha256=hashes),
                evidence=cfg['evidence'],
                reading_rule='Alternative columns and paths. Mass bins in µg/m³ use dry physical diameters. '
                             'Costs and catches per plan m². Exhaustion of a working store is a service limit. '
                             'Neither the passage grid nor the older climates define frequencies.',
                cuts_um=air['diameter_cuts_um'], spectra=spectra, gravity=gravity_cases(eco['settling'], air),
                motion=speed, biological_mode=catch, nutrition=food, suspended_layer=living,
                vertical=vertical(data, sky, air, catch, food), community=community(data, sky, capture, air['dry_p_retained']),
                encounters=encounters.study(data, cfg['passage'], speed, catch['horizontal'], rich))


def rendered():
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        if isinstance(x, (float, np.floating)):
            return float(f'{x:.10g}')
        return x
    return json.dumps(clean(calc()), indent=2, allow_nan=False) + '\n'


if __name__ == '__main__':
    out = ROOT / 'research/runs/sky_ecology/foraging.json'
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(rendered())
    print(out)
