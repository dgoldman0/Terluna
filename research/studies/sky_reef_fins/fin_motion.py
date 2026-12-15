"""How much steering can a ring of fins give a drifting sky reef?

SI units. Independent pressure, cycle and glide comparisons. The prescribed
design wind is a historical input, not a prediction of weather along a path.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ellipe, hankel2

from shared.constants import (CM1_VISCOSITY_COEFFICIENT, CM1_VISCOSITY_SUTHERLAND,
                              JULIAN_DAY, JULIAN_YEAR_DAYS, MOON_GM, MOON_RADIUS)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
YEAR = JULIAN_DAY*JULIAN_YEAR_DAYS


def positive(*xs):
    if any(not math.isfinite(x) or x <= 0 for x in xs):
        raise ValueError('positive finite input required')


def read_inputs():
    f = HERE/'fin_scenarios.json'
    raw = f.read_bytes()
    source = json.loads(raw)
    hashes = {str(f.relative_to(ROOT)): hashlib.sha256(raw).hexdigest()}
    parents = {}
    for path, sha in source['parents'].items():
        f = HERE.parent/path
        data = f.read_bytes()
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(f'changed fin input: {f}')
        hashes[str(f.relative_to(ROOT))] = sha
        parents[f.stem] = json.loads(data)
    return source, parents, hashes


def drift(delta, drag_area, fin_area, lift=1., drag=.1):
    """Two equal-density air currents. Return (along, across) in the reef's air.

    At force balance u = b R(alpha)(delta-u) with R the lift/drag rotation.
    The quadratic speed law makes b the square root of the force-area ratio.
    """
    positive(drag_area, drag)
    if not all(map(math.isfinite, (delta, fin_area, lift))) or fin_area < 0:
        raise ValueError('invalid flow or projected area')
    polar = complex(drag, lift)
    z = math.sqrt(fin_area*abs(polar)/drag_area)*polar/abs(polar)
    u = delta*z/(1+z)
    return u.real, u.imag


def pitching(k, a, aspect, coefficients):
    """Ayancik et al. (2019), table 2, coefficients based on dynamic pressure.

    k = f chord / speed, a = peak-to-peak trailing-edge travel / chord.
    Theodorsen takes angular frequency times half chord divided by speed.
    SciPy ellipe takes the *square* of the paper's modulus.
    """
    positive(k, a, aspect)
    if a >= 2:
        raise ValueError('impossible pitching amplitude')
    c1, c2, c3, c4, c5, c6 = coefficients
    st, x = a*k, math.pi*k
    h1 = hankel2(1, x)
    lift = h1/(h1+1j*hankel2(0, x))
    f, g = lift.real, lift.imag
    span = (aspect+1)/(aspect+2)
    phi2 = (1.5*f+f/x**2-g/(2*x)-abs(lift)**2*(1/x**2+2.25))*span
    phi3 = a*(aspect+1)/aspect
    ks = k/(1+4*st**2)
    q = 4*aspect**2*k*ks
    gamma = .5*(ellipe(1-1/q)+ellipe(1-q)/math.sqrt(q))
    phi5 = st**2/k*gamma*ks/(1+gamma*ks)*span
    phi6 = st**2*ks*gamma*span
    scale = 2*st**2*aspect/(aspect+1)
    return float(scale*(c1+c2*phi2+c3*phi3)), float(scale*(c4+c5*phi5+c6*phi6))


def pitch_grid(p, aspect):
    rows = []
    for f in p['frequency_hz']:
        k = f*p['chord_m']/p['flow_m_s']
        for a in p['amplitude_over_chord']:
            if k*a > p['max_strouhal']+1e-12:
                continue
            ct, cp = pitching(k, a, aspect, p['water_fit'])
            rows.append(dict(k=k, travel_over_chord=a, st=k*a, thrust_coefficient=ct,
                             power_coefficient=cp, propulsive_efficiency=ct/cp))
    return rows


def glide(speed, ratio, drag_area, rho, area, fin_area, trim, gravity, height):
    """Required net buoyancy and lift for a constant flight angle on each leg."""
    positive(speed, ratio, drag_area, rho, area, fin_area, trim, gravity, height)
    w = speed/ratio
    d = .5*rho*(speed**2+w**2)*drag_area
    b = d*math.hypot(1, ratio)
    change = b/(gravity*area)
    return dict(horizontal_m_s=speed, vertical_m_s=w, leg_seconds=height/w,
                glide_drag_n=d, required_lift_n=ratio*d, net_buoyancy_n=b,
                fin_only_cl=ratio*drag_area/fin_area, reef_cl=ratio*drag_area/area,
                one_side_kg_m2=change, one_side_over_trim=change/trim,
                reversal_kg=2*change*area, minimum_aero_work_per_leg_j=b*height)


def layout(diameter, cfg, scenario, blade):
    """Opposing banks in the two side quadrants, or the full circumference."""
    positive(diameter, blade, cfg['spacing_m'], cfg['sweep_one_way_m'])
    sites = math.floor(math.pi*diameter/cfg['spacing_m'])
    banks = sites if scenario['all_sites'] else 2*(sites//4)
    if not banks or not isinstance(scenario['tiers'], int) or scenario['tiers'] < 1:
        raise ValueError('empty fin bank')
    # Individual 10 m square panels stay vertical beneath the rim. Their
    # bounding boxes must clear one another at every phase and heading.
    if diameter*math.sin(math.pi/sites) <= math.hypot(blade, cfg['sweep_one_way_m']):
        raise ValueError('overlapping stroke envelopes')
    return sites, banks*scenario['tiers']


def cycle(loading, closed, push, returning, lag=0., samples=4000, inflow=1.):
    """Solve periodic mean thrust = body drag for advance / peak stroke speed.

    Forces divided by 0.5 rho S V^2, where V is peak speed relative to the
    body. The drag switch follows mechanical reversal after a fraction of a
    period. Split integration at the two switches to avoid sampling bias.
    """
    positive(closed, push, inflow)
    if not math.isfinite(loading) or loading < 0:
        raise ValueError('negative or invalid loading')
    if (not 0 <= returning <= 1 or push > 1 or not 0 <= lag <= .5
            or samples < 8 or samples % 2):
        raise ValueError('invalid fin fractions, delay or sample count')
    phase = math.tau*((np.arange(samples)+.5)/samples+lag+.25)
    velocity, acceleration = np.cos(phase), -np.sin(phase)
    coeff = closed*np.where(np.arange(samples) < samples//2, push, returning)

    def force(z):
        v = velocity+inflow*z
        return -coeff*v*np.abs(v)

    def net(z):
        return float(force(z).mean())-loading*z*z

    if net(0.) <= 1e-14:
        return None
    z = brentq(net, 0., 1., xtol=1e-14)
    # Take both one-sided limits at each switch for peak loads. The
    # quadrature above intentionally excludes these four endpoints.
    angles = math.tau*(lag+np.array([.25, .75, .75, 1.25]))
    boundary = np.cos(angles)
    flow = boundary+inflow*z
    switched = -closed*np.array([push, push, returning, returning])*flow*abs(flow)
    limits = boundary, -np.sin(angles), switched
    return z, velocity, acceleration, force(z), inflow, limits


def drive(stroke, speed, density, blade, count, cfg, moving_kg, surplus_w):
    """Average the positive actuator work. Keep signed fluid work separate."""
    positive(speed, density, blade, count, cfg['sweep_one_way_m'], moving_kg, surplus_w)
    efficiency = cfg['chemical_to_positive_work']
    if not 0 < efficiency <= 1:
        raise ValueError('invalid actuator efficiency')
    z, velocity, acceleration, force, inflow, limits = stroke
    peak = speed/z
    omega = 2*peak/cfg['sweep_one_way_m']
    v, acc = velocity*peak, acceleration*peak*omega
    scale = .5*density*blade**2*peak**2
    air = force*scale
    edge_speed, edge_acc, edge_air = limits[0]*peak, limits[1]*peak*omega, limits[2]*scale
    thrust = float(air.mean())
    work = float((-air*v).mean())
    useful = speed*thrust
    induced = thrust*(inflow-1)*speed
    spent = float((-air*(v+speed*inflow)).mean())
    if not math.isclose(work, useful+induced+spent, rel_tol=1e-11) or spent < 0:
        raise ArithmeticError('fluid work does not close')
    period = math.tau/omega
    out = dict(air_speed_m_s=speed, km_per_day=speed*JULIAN_DAY/1000,
               period_s=period, cycles_year=YEAR/period, peak_stroke_m_s=peak,
               peak_acceleration_m_s2=peak*omega, mean_forward_n_each=thrust,
               total_thrust_n=count*thrust, peak_air_n_each=float(max(abs(air).max(), abs(edge_air).max())),
               signed_fluid_work_w_each=work, useful_w_each=useful,
               induced_w_each=induced, dissipated_w_each=spent,
               ideal_recovery_surplus_fraction=count*work/(efficiency*surplus_w))
    extra = cfg['extra_inertia_in_air_cubes']*density*blade**3
    for label, mass in [('wet', moving_kg), ('wet_and_air', moving_kg+extra)]:
        motor = mass*acc-air
        power = motor*v
        cost = float(np.maximum(power, 0).mean())
        edges = mass*edge_acc-edge_air
        out[label] = dict(moving_kg_each=mass, positive_w_each=cost,
                          peak_drive_n_each=float(max(abs(motor).max(), abs(edges).max())),
                          peak_drive_w_each=float(max(power.max(), (edge_speed*edges).max())),
                          chemical_w=count*cost/efficiency, net_efficiency=useful*efficiency/cost,
                          surplus_fraction=count*cost/(efficiency*surplus_w))
    return out


def projected_bank(sites, diameter, blade, placement):
    """Horizontal force along x. Count each strip across y only once."""
    positive(diameter, blade)
    if sites < 4 or sites % 2:
        raise ValueError('need opposite pairs')
    bank = sites//4
    if placement == 'sides':
        # Azimuth measured from the direction of travel on the positive y side.
        angles = math.pi/2+(np.arange(bank)-(bank-1)/2)*(math.tau/sites)
    elif placement == 'forward':
        angles = np.arange(1, bank+1)*(math.tau/sites)
    else:
        raise ValueError('unknown bank')
    y = .5*diameter*np.sin(angles)
    centres = np.sort(np.concatenate((y, -y)))
    width = blade+np.minimum(np.diff(centres), blade).sum()
    return dict(area_m2=float(width*blade), mean_lever_m=float(y.mean()), count=2*bank)


def disk_ratio(drag_area, disk_area):
    # T = 2 rho S v_i (U+v_i) = 0.5 rho B U^2. Return (U+v_i)/U.
    positive(drag_area, disk_area)
    return .5*(1+math.sqrt(1+drag_area/disk_area))


def shared_air(cfg, trial, drag, d, blade, density, moving, surplus, samples):
    """Use the nominal closed face with induced velocity in place of the push discount."""
    sites, count = layout(d, cfg, trial, blade)
    rows = {}
    for place in ['sides', 'forward']:
        bank = projected_bank(sites, d, blade, place)
        if bank['count'] != count:
            raise ValueError('one tier of paired working fins required')
        inflow = disk_ratio(drag, bank['area_m2'])
        motion = cycle(drag/(count*blade**2), cfg['drag_closed'], trial['push'],
                       trial['return'], samples=samples, inflow=inflow)
        targets = []

        def cruise_ratio(area):
            speedup = disk_ratio(area, bank['area_m2'])
            return cycle(area/(count*blade**2), cfg['drag_closed'], trial['push'],
                         trial['return'], samples=samples, inflow=speedup)[0]
        peak = math.pi*cfg['sweep_one_way_m']/cfg['test_period_s']
        unloaded = cycle(0., cfg['drag_closed'], trial['push'], trial['return'], samples=samples)[0]*peak
        for u in cfg['targets_m_s']:
            r = drive(motion, u, density, blade, count, cfg, moving, surplus)
            # Invert the same model at fixed cadence. The local air speed
            # rises with the drag area as well as with the reef speed.
            limit = None
            if u < unloaded:
                hi = bank['area_m2']
                while cruise_ratio(hi)*peak > u:
                    hi *= 2
                limit = brentq(lambda area: cruise_ratio(area)*peak-u, 1.e-9, hi)
            targets.append(dict(air_speed_m_s=u, disk_speed_m_s=u*inflow,
                                max_drag_area_at_test_period_m2=limit,
                                period_s=r['period_s'], thrust_n=r['total_thrust_n'],
                                induced_w=count*r['induced_w_each'],
                                wet_fraction=r['wet']['surplus_fraction'],
                                wet_and_air_fraction=r['wet_and_air']['surplus_fraction']))
        rows[place] = dict(**bank, inflow_ratio=inflow, targets=targets,
                           unloaded_speed_m_s=unloaded, test_speed_m_s=motion[0]*peak)
    return rows


def waves(cfg, pair, ref, d, blade, moving, rho, samples):
    """Paired banks fire symmetrically, with a phase offset between neighbours.

    Compare the horizontal reaction at all wet attachments at fixed speed.
    Air interaction is left at the same prescribed fraction as in ref.
    """
    count = ref['working']
    if count % 12:
        raise ValueError('six equal phase groups needed on each side')
    z, _, acc, air, _, _ = cycle(ref['loading'], cfg['drag_closed'], pair['push'], pair['return'],
                                  samples=3*samples)
    speed = ref['targets'][0]['air_speed_m_s']
    v = speed/z
    omega = 2*v/cfg['sweep_one_way_m']
    reaction = .5*rho*blade**2*v*v*air-moving*v*omega*acc
    result = {}
    for groups in (1, 2, 6):
        # A travelling sequence around each bank, repeated every groups sites.
        total = sum(np.roll(reaction, j*len(reaction)//groups) for j in range(groups))*count/groups
        mean = float(total.mean())
        rms = float(np.sqrt(np.mean((total-mean)**2)))
        result[str(groups)] = dict(mean_n=mean, rms_about_mean_n=rms, minimum_n=float(total.min()),
                                   maximum_n=float(total.max()),
                                   propagation_m_s=(math.pi*d/ref['sites']*groups*omega/math.tau
                                                    if groups > 1 else None))
    return result


def drag_areas(d, cfg, original):
    area = math.pi*(d/2)**2
    edge = cfg['edge_drag_coefficient']*cfg['module_diameter_m']*d
    return dict(low=min(original)*area, high=max(original)*area,
                thin=edge+2*cfg['side_friction_per_face']*area, edge_only=edge)


def row_case(cfg, scenario, diameter, blade, cda, density, moving, surplus, samples):
    sites, n = layout(diameter, cfg, scenario, blade)
    loading = cda/(n*blade**2)
    stroke = cycle(loading, cfg['drag_closed'], scenario['push'], scenario['return'], samples=samples)
    if stroke is None:
        raise ValueError('specified baseline cannot generate forward thrust')
    nominal = math.pi*cfg['sweep_one_way_m']/cfg['test_period_s']
    speeds = [drive(stroke, u, density, blade, n, cfg, moving, surplus)
              for u in cfg['targets_m_s']]
    for row in speeds:
        if not math.isclose(row['total_thrust_n'], .5*density*cda*row['air_speed_m_s']**2, rel_tol=1e-10):
            raise ArithmeticError('thrust does not balance body drag')
    return dict(sites=sites, working=n, loading=loading, advance_ratio=stroke[0],
                test_speed_m_s=nominal*stroke[0], targets=speeds)


def compare(source, parents, samples):
    cfg, trials = source['conditions'], source['rowing']
    data = parents['aerophytes']
    setup = parents['sail_biology_scenarios']
    film = parents['sail_support_inputs']['trial']
    sky = data['sailing']
    nav = data['navigation']
    assumptions = nav['source_assumptions']
    z = setup['body_height_km']
    air = nav['air_10km']
    if air['height_km'] != z:
        raise ValueError('wrong flight layer')
    g = MOON_GM/(MOON_RADIUS+z*1000)**2
    rho = air['density_kg_m3']
    t = air['temperature_c']+273.15
    mu = CM1_VISCOSITY_COEFFICIENT*t**1.5/(t+CM1_VISCOSITY_SUTHERLAND)
    thickness = cfg['module_diameter_m']
    host = next(r for r in data['size_limits']['10_km']['rows']['colony_module']
                if r['diameter_m'] == thickness and r['all_gates'])
    d = 2*setup['body_radius_m']
    area = math.pi*(d/2)**2
    blade = math.sqrt(setup['panel']['area_m2'])
    wet = film['finished_sail_kg_m2']+setup['water_loading_kg_m2'][0]
    moving = wet*blade**2
    carbon = host['surplus_c_kg_m2_year']*area
    surplus = carbon*assumptions['carbon_energy_j_kg_c']/YEAR
    reserve = data['assumptions']['reference']['maximum_lift_utilization']
    spare = area*host['supported_kg_m2']*(reserve/host['gas_fraction']-1)
    pair = trials['paired']
    sites, n = layout(d, cfg, pair, blade)
    wing = [r for r in sky['tethered_sails']
            if r['body_radius_m'] == d/2 and r['wing_share'] == setup['wing_share']
            and r['body_km'] == z and r['lower_km'] == setup['sail_height_km']
            and r['allowable_mpa'] == 28]
    cds = sorted({r['body_drag_coefficient'] for r in wing})
    if len(cds) != 2:
        raise ValueError('both baseline drag cases required')
    gradient = next(r['per_km']/1000 for r in sky['shear']
                    if r['upper_km'] == z and r['lower_km'] == setup['sail_height_km'])
    faces = sites*blade**2
    construction = data['assumptions']['construction_assimilate_c_per_kg_dry']
    reference = dict(diameter_m=d, altitude_km=z, depth_m=thickness,
                     area_m2=area, gravity_m_s2=g, density_kg_m3=rho,
                     dynamic_viscosity_proxy_pa_s=mu, wind_gradient_per_s=gradient,
                     surplus_kg_c_year=carbon, surplus_equivalent_w=surplus,
                     trim_kg_m2=host['water_swing_kg_m2_at_spare'], spare_lift_kg=spare,
                     sites=sites, wet_kg_each=moving, one_tier_kg=sites*moving,
                     annual_one_tier_renewal_fraction=construction*faces*film['dry_sail_kg_m2']/carbon,
                     gust_force_n_each=blade**2*setup['stress_case_resultant_n_m2'],
                     suspended_across_m_s={name: next(r['across_m_s'] for r in wing
                                             if r['body_drag_coefficient'] == cd)
                                           for name, cd in zip(('low', 'high'), cds)})
    base = drag_areas(d, cfg, cds)
    rows = {}
    for shape, drag in base.items():
        speed_cases = []
        for u in cfg['targets_m_s']:
            need = .5*rho*drag*u*u
            speed_cases.append(dict(air_speed_m_s=u, required_n=need,
                                    previous_surplus_fraction=need*u/(
                                        assumptions['biological_overall_efficiency']*surplus),
                                    chord_reynolds=rho*u*blade/mu))
        passive = []
        for fin in cfg['passive']:
            count = math.floor(math.pi*d/fin['spacing_m'])
            face = count*blade*fin['depth_m']
            gap = (thickness+fin['depth_m'])/2
            along, cross = drift(1., drag, face)
            passive.append(dict(fins=count, fin_area_m2=face, centre_gap_m=gap,
                                differential_m_s=gradient*gap, along_m_s=along*gradient*gap,
                                across_m_day=cross*gradient*gap*JULIAN_DAY,
                                required_differentials_m_s=[u/cross for u in cfg['targets_m_s']]))
        glides = [glide(u, cfg['glide_horizontal_per_vertical'], drag, rho, area, faces,
                        reference['trim_kg_m2'], g, cfg['glide_leg_height_m']) for u in cfg['targets_m_s']]
        rows[shape] = dict(drag_area_m2=drag, required=speed_cases, passive=passive, glide=glides)

    # Keep only the best thrust point in the output. The source grid is fully specified.
    peaks = []
    for ar in source['pitch']['aspect_ratios']:
        grid = pitch_grid(source['pitch'], ar)
        peak = max(grid, key=lambda r: r['thrust_coefficient'])
        capacity = peak['thrust_coefficient']*faces*ar
        peaks.append(dict(aspect=ar, queries=len(grid), **peak, total_area_m2=faces*ar,
                          max_body_drag_area_m2=capacity,
                          fraction_of_required={s: capacity/b for s, b in base.items()},
                          at_speed=[dict(air_speed_m_s=u, period_s=blade/(u*peak['k']),
                                         force_n=.5*rho*capacity*u*u,
                                         fluid_w=.5*rho*u**3*faces*ar*peak['power_coefficient'])
                                    for u in cfg['targets_m_s']]))

    rowing, timing, flow = {}, {}, {}
    for shape in ('low', 'high', 'thin'):
        rowing[shape] = {}
        for name, trial in trials.items():
            if shape == 'thin' and name != 'paired':
                continue
            case = row_case(cfg, trial, d, blade, base[shape], rho, moving, surplus, samples)
            rowing[shape][name] = case
        ref = rowing[shape]['paired']
        timing[shape] = []
        for lag in cfg['delay_cycle_fractions']:
            motion = cycle(ref['loading'], cfg['drag_closed'], pair['push'], pair['return'], lag, samples)
            timing[shape].append(dict(lag_fraction=lag, delay_s=lag*cfg['test_period_s'],
                                      speed_m_s=(motion[0]*math.pi*cfg['sweep_one_way_m']
                                                 /cfg['test_period_s'] if motion else 0.)))
        # The fins on opposite side arcs pull along the same heading. Reduce
        # mean thrust on one side at the original forward speed.
        flow[shape] = shared_air(cfg, trials['clear'], base[shape], d, blade, rho, moving, surplus, samples)
        lever = flow[shape]['sides']['mean_lever_m']
        cut = cfg['yaw_one_bank_thrust_cut']
        ref['phase_groups_at_first_target'] = waves(cfg, pair, ref, d, blade, moving, rho, samples)
        ref['yaw'] = dict(mean_lever_m=float(lever), loss_fraction=cut/2,
                          moment_n_m=[float(r['total_thrust_n']*lever*cut/2) for r in ref['targets']])

    sizes = []
    for width in cfg['comparison_diameters_m']:
        _, active = layout(width, cfg, pair, blade)
        speeds = {}
        for shape, drag in drag_areas(width, cfg, cds).items():
            z0 = cycle(drag/(active*blade**2), cfg['drag_closed'], pair['push'],
                       pair['return'], samples=samples)[0]
            speeds[shape] = z0*math.pi*cfg['sweep_one_way_m']/cfg['test_period_s']
        sizes.append(dict(diameter_m=width, working=active, speed_m_s=speeds))
    return dict(reference=reference, shapes=rows, pitching=peaks, rowing=rowing,
                shared_air=flow, timing_at_test_period=timing, scale_at_test_period=sizes)


def calc(samples=4000):
    source, parents, hashes = read_inputs()
    return dict(schema='terluna.research.fin-motion/1',
                producer=dict(path=str(Path(__file__).relative_to(ROOT)),
                              sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                              inputs=hashes, phase_samples=samples),
                constants=dict(day_s=JULIAN_DAY, year_days=JULIAN_YEAR_DAYS, gm=MOON_GM,
                               radius_m=MOON_RADIUS, viscosity_coefficient=CM1_VISCOSITY_COEFFICIENT,
                               sutherland_k=CM1_VISCOSITY_SUTHERLAND),
                evidence='Prescribed historical shear, water-tunnel pitch scaling and hypothetical rowing cycles. No air-array validation.',
                reading_rule='Speeds relative to the local air. Compare shapes separately. Costs use continuous activity and exclude hinge upkeep, controls and extra trim. Glide is a force requirement.',
                **compare(source, parents, samples))


def rendered(samples=4000):
    def clean(value):
        if isinstance(value, dict):
            return {k: clean(v) for k, v in value.items()}
        if isinstance(value, list):
            return [clean(v) for v in value]
        return float(f'{value:.10g}') if isinstance(value, float) else value

    return json.dumps(clean(calc(samples)), indent=2, allow_nan=False)+'\n'


if __name__ == '__main__':
    path = ROOT/'research/runs/sky_reef_fins/fin_motion.json'
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(rendered())
    print(path)
