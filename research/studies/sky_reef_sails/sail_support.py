"""Static growth and load requirements for the existing 5 km sky-reef sail.

Replay the old suspension before adding tissue. Forces in a trial are prescribed
horizontal loads, not an updated solution of the relative wind. SI inside.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

from shared.constants import JULIAN_YEAR_DAYS, MOON_GM, MOON_RADIUS

ROOT = Path(__file__).resolve().parents[3]
HERE = Path(__file__).resolve().parent
PARENTS = {
    'results/aerophytes.json': '3721a734cfc100c2d2070db9f7b56de94b03e227631cb56ac6a7b08801f096ca',
    'results/sail_biology.json': '858b66ee9af54ecaf6a628b38cbb19122e878acb6ac35a99d70dc90499f7c709',
    'sail_biology_scenarios.json': '0c29d9ae9f8472e0b41993f3974ccdf1e1865c5a0f6e6e4fe8b17fe7ab565445',
}


def positive(*values):
    if any(not math.isfinite(x) or x <= 0 for x in values):
        raise ValueError('expected positive finite values')


def line(length, area, rho, service, g, bottom, pull, drag_per_m, carrying):
    """Uniform core under gravity and specified aligned horizontal forces.

    At s above the tip the force vector is F(s) = (pull, bottom*g) + s*b.
    Its unit direction integrated from tip to root gives the vertical drop.
    Resolve F parallel and perpendicular to b to integrate exactly.
    """
    positive(length, area, rho, g, carrying)
    if carrying > 1 or any(not math.isfinite(x) or x < 0
                           for x in (service, bottom, pull, drag_per_m)):
        raise ValueError('invalid fraction or load')
    w = area*rho*(1+service)*g
    v = bottom*g
    h, u = pull+length*drag_per_m, v+length*w
    force = math.hypot(h, u)
    b = math.hypot(drag_per_m, w)
    p = (pull*drag_per_m+v*w)/b
    k = (v*drag_per_m-pull*w)/b
    along = length*(2*p+b*length)/(force+math.hypot(pull, v))
    cross = 0. if k == 0 else k/b*(math.asinh((p+b*length)/abs(k))-math.asinh(p/abs(k)))
    return dict(drop_m=(w*along+drag_per_m*cross)/b, top_horizontal_n=h, top_vertical_n=u,
                top_n=force, working_pa=force/(area*carrying), core_kg=area*rho*length,
                service_kg=area*rho*length*service, tip_kg=bottom, total_kg=u/g)


def taper_ratio(length, rho, service, g, allowable, carrying):
    """Upper to lower core area for a fully stressed vertical line with a tip load."""
    positive(length, rho, g, allowable, carrying)
    if not math.isfinite(service) or service < 0 or carrying > 1:
        raise ValueError('invalid service or bearing share')
    return math.exp(rho*(1+service)*g*length/(allowable*carrying))


def taper_bound(length, rho, service, g, strength, carrying, mass, pull, depth):
    """Lower bounds on total hanging mass, ignoring cable drag.

    For persistent horizontal force H, dV/ds >= k*hypot(H,V) on any
    admissible line, with equality at full stress. Independent geometry
    bound follows since V/hypot(H,V) increases from the tip to the reef.
    """
    positive(mass, depth)
    if not 0 < depth < length or not math.isfinite(pull) or pull < 0:
        raise ValueError('invalid depth or horizontal force')
    u = math.log(taper_ratio(length, rho, service, g, strength, carrying))
    lower = mass*math.cosh(u)+math.hypot(mass, pull/g)*math.sinh(u)
    d = depth/length
    geometric = pull/g*d/math.sqrt(1-d*d)
    return dict(strength_pa=strength, pull_n=pull, equal_stress_minimum_kg=lower,
                at_depth_minimum_kg=max(geometric, lower), geometry_alone_kg=geometric)


def panel(span, sag_ratio, pressure, weight_per_area, allowable, density):
    """One horizontal strip in a square bay. The top hem takes the weight.

    Report transverse strip tension and vertical edge load separately. The sum
    is a conservative allowance per unit width if one support sees both.
    """
    positive(span, sag_ratio, pressure, weight_per_area, allowable, density)
    drag = pressure*span*math.hypot(1/(8*sag_ratio), .5)
    weight = weight_per_area*span
    return dict(strip_edge_n_m=drag, weight_n_m=weight,
                equivalent_fibre_kg_m2=(drag+weight)*density/allowable,
                edge_resultant_per_bay_n=drag*span, wind_resultant_n=pressure*span**2)


def replay(row, case, rho, g):
    # The parent suspended the body's drag, which differs slightly from the
    # wing resultant because its air balance includes drag on the line.
    area = math.pi*row['tether_diameter_m']**2/4
    length = row['paid_line_m']
    if not math.isclose(length*area*rho, row['tether_kg'], rel_tol=1e-9):
        raise ValueError('line mass changed')
    end = row['bottom_ballast_kg']
    h = g*end/case['ballast_over_pull']
    old = line(length, area, rho, 0, g, end, h, 0, 1)
    limit = area*row['allowable_mpa']*1e6
    if not math.isclose(old['drop_m'], row['depth_m'], abs_tol=1e-5) or old['top_n'] > limit:
        raise ValueError('saved suspension did not reproduce')
    return dict(cd=row['body_drag_coefficient'], allowable_mpa=row['allowable_mpa'],
                horizontal_n=h, diameter_m=row['tether_diameter_m'], state=old,
                extra_kg_at_fixed_pull=(math.sqrt(limit**2-h**2)-old['top_vertical_n'])/g)


def turnover(length, area, strength, load, bundles, years):
    """Lower bound for serial end-to-end replacement, one front per idle bundle.

    Each retired path is still present as mass. Ignore maturation time and
    every handoff. Local patching and parallel pre-growth are different cases.
    """
    positive(length, area, strength, load, bundles, years)
    live = math.ceil(bundles*load/(strength*area))
    slots = bundles-live
    days = years*JULIAN_YEAR_DAYS*max(0, slots)/bundles
    return dict(needed_bundles=live, concurrent_whole_replacements=max(0, slots),
                days_per_replacement=days, serial_minimum_m_day=length/days if days else None)


def matching_case(parent, scenario, row):
    matches = [c for c in parent['sailing']['tethered_sails']
               if c['body_radius_m'] == scenario['body_radius_m']
               and c['body_km'] == scenario['body_height_km']
               and c['lower_km'] == scenario['sail_height_km']
               and c['wing_share'] == scenario['wing_share']
               and all(c[k] == row[k] for k in ('allowable_mpa', 'body_drag_coefficient', 'wing_force_n'))]
    if len(matches) != 1:
        raise ValueError('expected one inherited wind case')
    return matches[0]


def load_inputs():
    data, hashes = {}, {}
    for name in [*PARENTS, 'sail_support_inputs.json']:
        path = (HERE.parent/'aerophytes' if name in PARENTS else HERE)/name
        raw = path.read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if name in PARENTS and digest != PARENTS[name]:
            raise ValueError(f'changed input {name}')
        data[name] = json.loads(raw)
        hashes[str(path.relative_to(ROOT))] = digest
    return (*data.values(), hashes)


def calc():
    parent, bio, old, spec, hashes = load_inputs()
    trial, sources = spec['trial'], spec['sources']
    h = old['body_height_km']*1000
    g = MOON_GM/(MOON_RADIUS+h)**2
    g_lower = MOON_GM/(MOON_RADIUS+1000*old['sail_height_km'])**2
    ref = parent['assumptions']['reference']
    rho = ref['material_density_kg_m3']
    rows = bio['inherited_cases']
    saved = [replay(r, matching_case(parent, old, r), rho, g) for r in rows]
    # Use the larger pull of the two 28 MPa cases as the trial. Keep the
    # other three in the stress audit, including their own ballast targets.
    base = max((r for r in rows if r['allowable_mpa'] == 28), key=lambda r: r['wing_force_n'])
    length, wing = base['paid_line_m'], bio['wing_area_m2']
    pressure = old['stress_case_resultant_n_m2']
    service = trial['service_mass_per_core_mass']
    wet, dry = trial['finished_sail_kg_m2'], trial['dry_sail_kg_m2']
    count = trial['parallel_bundles']
    active = count-trial['bundles_offline']
    share = active/count
    diameter = trial['core_diameter_m']
    area = math.pi*diameter**2/4
    strength = base['allowable_mpa']*1e6
    # Compact, same bulk density for core and service material in the
    # projected diameter only. Drag is a prescribed load per unit arc length.
    drag_width = diameter*math.sqrt(1+service)*trial['line_drag_coefficient']
    mean, qp = base['mean_resultant_n_m2'], trial['line_pressure_pa']
    rain, soaked = old['water_loading_kg_m2']
    if not 0 < dry <= wet or not 0 < share <= 1:
        raise ValueError('inconsistent wet or fibre fractions')
    tip = (wet+rain)*wing
    if tip < base['bottom_ballast_kg']:
        raise ValueError('trial needs an explicit ballast choice')
    for r, check in zip(rows, saved):
        a = math.pi*r['tether_diameter_m']**2/4
        m = max(r['bottom_ballast_kg'], tip)
        check['wet_tip_and_service_pa'] = line(length, a, rho, service, g, m,
                                              check['horizontal_n'], 0, 1)['working_pa']

    def state(face_pa=mean, line_pa=qp, mass=tip, arc=length, fraction=share, gravity=g):
        return line(arc, area, rho, service, gravity, mass, wing*face_pa,
                    line_pa*drag_width, fraction)

    working = state()
    bare = state(0, qp, 0)
    # Available horizontal force for a retained vertical load, with no
    # load redistribution credit. A negative remainder means the line alone
    # exhausts the horizontal budget at that imposed pressure.
    capacity = strength*share*area
    vertical = working['top_vertical_n']
    side = math.sqrt(max(0, capacity**2-vertical**2))
    gust_line = pressure*drag_width*length
    cases = dict(growing_tip=state(0, qp, 0, trial['growing_end_m']),
                 tip_if_sail_already_open=state(arc=trial['growing_end_m']),
                 bare_full_length=bare, folded=state(0), steering=working,
                 steering_lower_altitude_gravity=state(gravity=g_lower),
                 all_bundles_in_service=state(fraction=1),
                 soaked=state(mass=(wet+soaked)*wing), exposed=state(pressure, pressure),
                 furled_in_gust=state(0, pressure))

    # The cross-section is the final one, even in the soft part. A lighter
    # tip also has less bearing area. No end payload is charged to a bare tip.
    stages = [dict(length_fraction=f, terminal_sail_fraction=0.,
                   **state(0, qp, 0, arc=f*length)) for f in (.1, .25, .5, .75, 1.)]
    stages.extend(dict(length_fraction=1., terminal_sail_fraction=f,
                       **state(mean*f, qp, tip*f)) for f in (.25, .5, .75, 1.))
    struct = parent['structure']
    weak = struct['collagen_tendon']['allowable_pa']
    factor = next(r['knockdown'] for r in struct['tendon_allowables']
                  if r['joint_efficiency'] == .8 and r['renewal_years'] == trial['core_renewal_years']
                  and r['coupon_pa'] == 100e6)
    sheet = struct['reference_film']['allowable_pa']
    span = math.sqrt(old['panel']['area_m2'])
    bays = {}
    for label, width, p in [('mean', span, mean), ('gust', span, pressure),
                            ('unsplit', math.sqrt(wing), mean)]:
        bay = panel(width, trial['panel_sag_over_span'], p, (wet+rain)*g, sheet, rho)
        bay.update(span_m=width, pressure_pa=p, fraction_of_dry_mass=bay['equivalent_fibre_kg_m2']/dry,
                   max_span_if_all_dry_mass_is_fibre_m=width*dry/bay['equivalent_fibre_kg_m2'])
        bays[label] = bay

    # The modular raft calculation is per unit of horizontal footprint.
    # Do not also credit the reef with the 30% emergency lift reserve.
    host = next(r for r in parent['size_limits']['10_km']['rows']['colony_module']
                if r['diameter_m'] == 60 and r['all_gates'])
    growth = next(r for r in parent['ages']['colony']
                  if r['module_diameter_m'] == host['diameter_m'] and r['growth_share'] == 1
                  and r['hydrogen_route'] == 'photolysis'
                  and r['gpp_c_kg_m2_year'] == ref['gpp_c_kg_m2_year'])
    footprint = bio['projected_area_m2']
    spare = host['supported_kg_m2']*(ref['maximum_lift_utilization']/host['gas_fraction']-1)
    module = growth['start_area_m2']
    spare_per_module = module*spare
    surplus = host['surplus_c_kg_m2_year']*footprint
    cost = parent['assumptions']['construction_assimilate_c_per_kg_dry']
    fibre_dry = working['core_kg']*ref['structural_dry_fraction']
    service_dry = working['service_kg']*(1-ref['living_water_fraction'])
    blade_dry = dry*wing
    supply = working['total_kg']*host['hydrogen_kg_m2']/host['supported_kg_m2']
    capital = cost*(fibre_dry+service_dry+blade_dry)+supply*growth['carbon_per_kg_h2']
    annual_c = cost*(fibre_dry/trial['core_renewal_years']+service_dry*ref['living_turnover_per_year']
                     +blade_dry/trial['blade_renewal_years'])
    # One young piece at a time if deposition is serial. At fixed diameter
    # the full-length bare cable bounds all shorter bare states. Adding
    # blades at fixed pressure increases both force components monotonically.
    sources_per_day = sources['patino']['rates_mm_day']+[sources['moso']['fast_shoot_mm_day']]
    extension = []
    for years in trial['deployment_years']:
        rate = length/(JULIAN_YEAR_DAYS*years)
        extension.append(dict(years=years, required_mm_day=1000*rate,
                              dry_cable_kg_day=(fibre_dry+service_dry)*rate/length,
                              days_before_leaving_tip=trial['growing_end_m']/rate,
                              minimum_simultaneous_fronts_at_9mm_day=math.ceil(rate*1000/sources_per_day[0]),
                              construction_plus_full_turnover_share=(capital/years+annual_c)/surplus))

    replacement = turnover(length, area, strength, working['top_n'], count, trial['core_renewal_years'])
    replacement['two_offline_pa'] = state(fraction=(count-2)/count)['working_pa']
    replacement['joint_efficiency_at_100mpa'] = working['working_pa']/(100e6*factor/.8)
    replacement['bare_tip_needed_fraction'] = cases['growing_tip']['working_pa']/strength
    replacement['loaded_tip_needed_fraction'] = cases['tip_if_sail_already_open']['working_pa']/strength
    # An ideal strength check on the attachment itself. Each backing module
    # also needs lateral load paths. No strength is attributed to gas skin.
    attach = dict(equal_n_per_live_bundle=working['top_n']/active,
                  required_m2_per_live_bundle=working['top_n']/active/strength,
                  vertical_kg_per_module=spare_per_module,
                  minimum_supporting_modules=math.ceil(working['total_kg']/spare_per_module),
                  minimum_supporting_modules_soaked=math.ceil(cases['soaked']['total_kg']/spare_per_module),
                  share_reef_spare_lift=working['total_kg']/(spare*footprint))
    high = max(r['allowable_mpa'] for r in rows)*1e6
    bounds = {condition: [taper_bound(length, rho, service, g, sig, share, tip,
                                      p*wing, base['depth_m']) for sig in (strength, high)]
              for condition, p in [('mean', mean), ('gust', pressure)]}
    attach['spare_kg_across_reef'] = spare*footprint
    # A stronger line may survive more than its sustained working limit.
    # Include a no-creep, no-joint-loss 100 MPa core for a peak-load comparison.
    limit = dict(working_capacity_n=capacity, max_horizontal_n=side, gust_line_drag_n=gust_line,
                 allowed_gust_face_fraction=(side-gust_line)/(pressure*wing),
                 max_extra_water_kg_m2=(math.sqrt(max(0, capacity**2-working['top_horizontal_n']**2))
                                        -bare['top_vertical_n'])/(g*wing)-wet,
                 max_load_if_all_fibres_reach_100mpa_n=area*100e6,
                 coupon_pa_at_assumed_knockdown=working['working_pa']/factor,
                 bare_minimum_retained_fraction=bare['working_pa']/strength,
                 wet_minimum_retained_fraction=working['working_pa']/strength,
                 bare_uniform_self_weight_pa=rho*g*length,
                 dressed_uniform_self_weight_pa=rho*g*length*(1+service)/share,
                 weak_core_allowable_pa=weak,
                 weak_plain_vertical_taper_area_ratio=taper_ratio(length, rho, 0, g, weak, 1),
                 weak_dressed_vertical_taper_area_ratio=taper_ratio(length, rho, service, g, weak, share),
                 weak_dressed_minimum_kg_with_wet_tip=tip*taper_ratio(length, rho, service, g, weak, share),
                 supply_head_pa=next(v['static_head_pa'] for v in bio['liquid_columns']
                                     if v['depth_m'] == base['depth_m']))
    # Peak area limit uses intact unjointed short samples with no safety
    # allowance. This intentionally optimistic bound separates breakage
    # from the much tighter design stress for repeated service.
    limit['peak_face_fraction_100mpa'] = (
        math.sqrt(max(0, (area*100e6)**2-vertical**2))-gust_line)/(pressure*wing)
    limit['gust_face_fraction_if_no_line_drag'] = side/(pressure*wing)
    carbon = dict(reef_surplus_kg_c_year=surplus, additional_lifting_gas_kg=supply,
                  construction_kg_c=capital, annual_replacement_kg_c=annual_c,
                  core_dry_kg=fibre_dry, service_dry_kg=service_dry, sail_dry_kg=blade_dry,
                  extension=extension, years_extrapolated_at_mm_day={
                      str(v): length*1000/(v*JULIAN_YEAR_DAYS) for v in sources_per_day})
    return dict(schema='terluna.research.sail-support/1',
                producer=dict(path=str(Path(__file__).resolve().relative_to(ROOT)),
                              sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), inputs=hashes),
                constants=dict(gm=MOON_GM, radius_m=MOON_RADIUS, year_days=JULIAN_YEAR_DAYS),
                evidence='Static requirements on historical forces and hypothetical wet masses, material allowances and load sharing.',
                reading_rule='Compare stresses with assembled working strengths. A pass is conditional. No wet cable life, reef anatomy, storm response, deposition rate or circulation is validated.',
                gravity_m_s2=g, inherited=saved, trial=trial, states=cases, limits=limit,
                tapers=bounds, panels=bays, attachment=attach, growth=carbon, stages=stages, replacement=replacement)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'research/runs/sky_reef_sails/sail_support.json')
    args = parser.parse_args()
    result = calc()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
