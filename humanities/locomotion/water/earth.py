"""Timed Earth boosts. A marker on the cap can peak before the body does."""
from dataclasses import asdict, dataclass, replace
import csv
import json
from math import pi, sqrt

import numpy as np
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq, least_squares

from .model import (DATA, HERE, ROOT, State, Stroke, Water, advance, clamp, ease,
                    passive, pulse, rise, sample, shape)
from .study import coast_threshold, fit, producer, sha

OBS = HERE/"earth_measurements.json"
MEASURED = json.loads(OBS.read_text())
SOURCE = MEASURED["annino"]
HELD = DATA["arms_held"]
POOL = Water("earth", HELD["height_m"], HELD["mass_kg"], rho=SOURCE["rho_water_kg_m3"])
DT = .002


def rate(x):
    return 6*x*(1-x) if 0. < x < 1. else 0.


@dataclass(frozen=True)
class Boost:
    """Vertical projections of the thigh, trunk and shank in the ready pose."""
    duration: float = .183
    strength: float = 7.
    thigh: float = -.30
    trunk: float = .55
    shank: float = .90
    arms: float = .10
    recovery: float = .21
    fold_area: float = .03
    fold: float = 1.
    extension: float = 1.
    support: float = 0.
    limit: float = 4.
    ramp: float = .5

    def fraction(self, t):
        return self.extension*(ease(t/self.duration) -
                               self.fold*ease((t-self.duration)/self.recovery))

    def pose(self, h, t):
        u = self.fraction(t)
        return shape(h, self.shank+(1-self.shank)*u, self.trunk+(1-self.trunk)*u,
                     self.arms, self.thigh+(1-self.thigh)*u)

    def relative_rate(self, t):
        return self.extension*(rate(t/self.duration)/self.duration
                               - self.fold*rate((t-self.duration)/self.recovery)/self.recovery)

    def drive(self, t, z, v, pose):
        if t >= self.duration:
            return 0., 0.
        # Main pulse is sin². A plateau between smooth cubic ramps tests its shape.
        x = t/self.duration
        u = min(x, 1-x)/self.ramp
        profile = pulse(t, self.duration) if self.ramp == .5 else ease(u)/((1-self.ramp)*self.duration)
        active = self.strength*profile
        support = self.support*(1-ease(x))
        return 0., (active*clamp(1-v/self.limit)+support)*clamp(-(z+pose.foot)/.10)


def attached(w, kg, density=7800., cd=.5):
    """Illustrative submerged sphere. The article does not specify its geometry."""
    ratio = kg/w.mass
    radius = (3*kg/(4*pi*density))**(1/3)
    return (ratio, ratio*w.g*(1-w.rho/density), .5*w.rho*cd*pi*radius**2/w.mass)


def launch(w, motion, load):
    pose = motion.pose(w.height, 0.)
    z = -pose.shoulder
    support = w.g+load[1]-passive(w, pose.wet(z), 0.)[0]
    return State(0., z, 0.), replace(motion, support=support)


def path(w, motion, load, dt, end, keep=False):
    """Split the integration at the start of recovery and at the requested time."""
    state, s = launch(w, motion, load)
    trace = [sample(state, w, s)] if keep else None
    work = np.zeros(7) if keep else None
    peak = 0.
    for stop in (min(s.duration, end), end):
        while state.t < stop-1e-12:
            h = min(dt, stop-state.t)
            after, terms = advance(w, s, state, h, load=load)
            if keep:
                trace.append(sample(after, w, s))
                work += terms
                peak = max(peak, terms[1]/h)
            state = after
    return state, s, trace, work, peak


def offsets(w, s):
    # All offsets are linear in the projected lengths, even when a knee crosses the hip.
    a = s.pose(w.height, 0.)
    b = s.pose(w.height, s.duration)
    return np.array([b.crown-a.crown, b.foot-a.foot])/s.extension


def target(w, s, time, dt):
    end, s, *_ = path(w, s, attached(w, 0.), dt, time)
    start = s.pose(w.height, 0.)
    height = end.z+s.pose(w.height, time).crown+start.shoulder-start.crown
    speed = end.v + offsets(w, s)[0]*s.relative_rate(time)
    return height, speed


def match(w=POOL, s=Boost(), dt=DT):
    """Two fitted parameters for two observations. Check the *global* peak separately."""
    def err(x):
        trial = replace(s, duration=float(x[0]), strength=float(x[1]))
        height, speed = target(w, trial, HELD["rise_s"], dt)
        return [height-HELD["cap_rise_m"], .2*speed]

    sol = least_squares(err, [s.duration, s.strength], bounds=([.105, 1.], [.255, 14.]),
                        diff_step=1.e-5, gtol=1.e-9, max_nfev=25)
    if not sol.success or np.linalg.norm(sol.fun) > 1.e-6:
        raise ArithmeticError(f"No joint match for {s}, residuals {sol.fun}")
    return replace(s, duration=float(sol.x[0]), strength=float(sol.x[1]))


def maximum(t, value, speed):
    curve = CubicHermiteSpline(t, value, speed)
    roots = curve.derivative().roots(extrapolate=False)
    points = np.r_[t[0], roots[np.isfinite(roots)], t[-1]]
    moment = float(points[np.argmax(curve(points))])
    return moment, float(curve(moment))


def simulate(w, motion, kg=0., *, dt=DT, density=7800., cd=.5, end=.76):
    load = attached(w, kg, density, cd)
    last, s, trace, work, peak = path(w, motion, load, dt, end, True)
    arr = np.array(trace)
    t, z, cap, _, feet, v, wet = arr.T
    relative = np.array([s.relative_rate(x) for x in t])
    head, soles = offsets(w, s)
    cap_v = v+head*relative
    foot_v = v+soles*relative
    tc, hc = maximum(t, cap-cap[0], cap_v)
    tm, hm = maximum(t, z-z[0], v)
    tf, hf = maximum(t, feet, foot_v)
    balance = (sum(work[2:5])-work[5]-(w.g+load[1])*(last.z-z[0])
               -.5*(1+w.added*wet[-1]+load[0])*last.v**2)
    if tc == end or tm == end or tf == end:
        raise ArithmeticError("A trajectory needs a longer observation window")
    return dict(water=asdict(w), stroke=asdict(s), load_kg=kg, cap_rise_m=hc, cap_peak_s=tc,
                centre_rise_m=hm, centre_peak_s=tm, feet_peak_m=hf, feet_peak_s=tf,
                cap_speed_m_s=float(max(cap_v)), foot_down_m_s=float(-min(foot_v)),
                foot_up_m_s=float(max(foot_v)), thrust_peak_N=peak*w.mass,
                impulse_Ns_kg=float(work[1]), drive_J_kg=float(work[2]),
                recovery_J_kg=float(work[6]), residual_J_kg=float(balance),
                at_cap_peak_m_s=float(np.interp(tc, t, v)),
                at_cap_peak_m=float(np.interp(tc, t, z-z[0]))), np.column_stack(
                    (t, cap-cap[0], z-z[0], feet, cap_v, v, foot_v, wet))


def shorten(s, kg, slope):
    """A single fractional loss across the load series, normalized at the heaviest load."""
    excursion = 1.-slope*kg/SOURCE["load_kg"][-1]
    scale = excursion**(1/3)
    return replace(s, extension=excursion, duration=s.duration*scale,
                   recovery=s.recovery*scale, strength=s.strength*excursion)


def fit_slope(s, dt=DT):
    # Fit only two heights. Keep all loaded times and the second day out of the loss.
    def residual(x):
        result = []
        for i in (2, 4):
            kg = SOURCE["load_kg"][i]
            r, _ = simulate(POOL, shorten(s, kg, x[0]), kg, dt=dt)
            result.append(r["cap_rise_m"]-SOURCE["days"][0]["rise_m"][i])
        return result
    sol = least_squares(residual, [.5], bounds=(0., .9), diff_step=1.e-4, gtol=1.e-8, max_nfev=16)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return float(sol.x[0])


def marker_match(r):
    # Matching a local maximum alone can conceal a later, higher peak.
    return (abs(r["cap_rise_m"]-HELD["cap_rise_m"]) < .0001
            and abs(r["cap_peak_s"]-HELD["rise_s"]) < .0001)


def keeper_trace():
    data = MEASURED["klauck"]
    t = (np.array(data["cols"])-data["cols"][0])*data["seconds_spanned"]/data["axis_px"]
    v = (data["zero_speed_row"]-np.array(data["speed_row"]))/data["vertical_px_per_m_s"]
    z = (data["height_row"][0]-np.array(data["height_row"]))/data["vertical_px_per_m"]
    return t, v, z


def goalkeeper():
    """Test the rigid, unpowered tail from the first observed speed maximum."""
    d = MEASURED["klauck"]
    t, v, z = keeper_trace()
    cut = int(v.argmax())
    saved = []
    for h in (1.789, 1.869, 1.95):
        w = Water("earth", h, d["mass_kg"])
        for arms in (.10, 1.):
            p = shape(h, arms=arms)
            s = Stroke(legs=1., torso=1., arms=arms, sweep=False)
            initial = z[cut]-p.shoulder
            state = State(0., initial, v[cut])
            tail = []
            while state.t < .40:
                tail.append([t[cut]+state.t, state.v, state.z+p.shoulder])
                state, _ = advance(w, s, state, DT)
            a = np.array(tail)
            tc, top = maximum(a[:, 0], a[:, 2], a[:, 1])
            predicted = np.interp(t[cut+1:], a[:, 0], a[:, 1])
            record = dict(height_m=h, arm_projection=arms, rise_after_peak_speed_m=top-z[cut],
                          duration_s=tc-t[cut], endpoint_speed_m_s=predicted[-1],
                          speed_rmse_m_s=float(np.mean((predicted-v[cut+1:])**2)**.5))
            if h == 1.869 and arms == 1.:
                record["tail"] = a[::2].round(7).tolist()
            saved.append(record)
    return dict(observed_t_v_z=np.column_stack((t, v, z)).round(7).tolist(),
                duration_s=t[-1], speed_peak_m_s=v[cut], speed_peak_index=cut, rise_m=z[-1],
                rise_integral_m=float(np.trapezoid(v, t)),
                rise_after_peak_speed_m=z[-1]-z[cut], after_peak_speed_s=t[-1]-t[cut],
                passive=saved)


def support_check(s, slope):
    """Independent gauge reading for a static hold, with uncertain landmark and density."""
    ref = MEASURED["kawai"]
    rows = []
    for density in (945., 980., 1010.):
        w = Water("earth", ref["height_m"], ref["mass_kg"], density=density)
        p = s.pose(w.height, 0.)
        force = []
        for shoulder in (-.02, 0., .02):
            wet = p.wet(shoulder-p.shoulder)
            net = w.mass*(w.g-passive(w, wet, 0.)[0])
            force.append(dict(shoulder_m=shoulder, support_N=net))
        # Return to the harness cohort. Change only density and the initial
        # support needed at that density, leaving the fitted stroke rule fixed.
        trials = []
        for kg in (0., SOURCE["load_kg"][-1]):
            r, _ = simulate(replace(POOL, density=density), shorten(s, kg, slope), kg)
            trials.append(dict(load_kg=kg, start_support_N=POOL.mass*r["stroke"]["support"],
                               rise_m=r["cap_rise_m"], time_s=r["cap_peak_s"]))
        rows.append(dict(density_kg_m3=density, sternum_proxy=force, harness=trials))
    return rows


def compare_loads(s, slope, dt=DT):
    """Means are comparisons at the group level. Days use the same participants."""
    report = []
    for i, kg in enumerate(SOURCE["load_kg"]):
        values = []
        for day in SOURCE["days"]:
            values.append({k: v[i] for k, v in day.items()})
        row = dict(load_kg=kg, observed=values, day1_height_fitted=i in (0, 2, 4),
                   day1_time_fitted=i == 0)
        for key, scale in (("fixed", 0.), ("shortened", slope)):
            r, _ = simulate(POOL, shorten(s, kg, scale), kg, dt=dt)
            row[key] = dict(rise_m=r["cap_rise_m"], time_s=r["cap_peak_s"],
                            foot_down_m_s=r["foot_down_m_s"], residual_J_kg=r["residual_J_kg"])
        report.append(row)
    return report


def errors(rows, day, indices):
    return {mode: {key: float(np.mean([abs(rows[i][mode][key]-rows[i]["observed"][day][key])
                                      for i in indices])) for key in ("rise_m", "time_s")}
            for mode in ("fixed", "shortened")}


def height_only(s):
    """Keep kick duration and refit force to the observed height with no recovery."""
    def mismatch(j):
        return simulate(POOL, replace(s, strength=j))[0]["cap_rise_m"]-HELD["cap_rise_m"]
    return replace(s, strength=brentq(mismatch, 1., 12.))


def old_rise():
    w = replace(POOL, rho=DATA["freshwater_kg_m3"])
    motion = fit(w, Stroke(arm_share=0., arms=.10, sweep=False), HELD["cap_rise_m"])
    trace = []
    result = rise(w, motion, trace=trace, descent=True)
    a = np.array(trace)
    time, z, cap, _, feet, v, wet = a.T
    selected = time <= .76
    return result, np.column_stack((time, cap-cap[0], z-z[0], feet, np.gradient(cap, time), v,
                                    np.gradient(feet, time), wet))[selected]


def study():
    s = match()
    slope = fit_slope(s)
    loads = compare_loads(s, slope)
    main, trace = simulate(POOL, s)
    if not marker_match(main):
        raise ArithmeticError("The fitted marker point is not the highest point")
    old, baseline = old_rise()
    long, extended = simulate(POOL, height_only(replace(s, fold=0.)))
    partial = height_only(replace(s, thigh=.55, trunk=.80, shank=.55, fold=0.))
    quick, _ = simulate(POOL, partial)
    variants = {}
    for key, choice in (
            ("fast_partial_return", Boost(fold=.8, recovery=.15)),
            ("broader_thrust", Boost(ramp=.15)),
            ("bent_start", Boost(thigh=-.4, trunk=.45, recovery=.23, ramp=.15)),
            ("small_area", Boost(fold_area=.015)),
            ("large_area", Boost(fold_area=.06)),
            ("more_upright", Boost(thigh=-.4, trunk=.90, shank=.8, recovery=.14, fold_area=.06)),
            ("late_peak", Boost(thigh=-.20, trunk=.65, recovery=.18))):
        alternative = match(s=choice)
        r, _ = simulate(POOL, alternative)
        variants[key] = dict(matches_highest_point=marker_match(r), result=r)

    checks = []
    for step in (.004, DT, .001, .0005):
        trial = match(dt=step)
        r, _ = simulate(POOL, trial, dt=step)
        frozen, _ = simulate(POOL, s, dt=step)
        checks.append(dict(dt_s=step, duration_s=trial.duration, strength_Ns_kg=trial.strength,
                           peak_N=r["thrust_peak_N"], centre_peak_s=r["centre_peak_s"],
                           fixed_height_m=frozen["cap_rise_m"], fixed_time_s=frozen["cap_peak_s"]))
    load_checks = []
    for rho in (2700., 7800., 11500.):
        for cd in (.25, .5, 1.):
            r, _ = simulate(POOL, shorten(s, 25., slope), 25., density=rho, cd=cd)
            load_checks.append(dict(density_kg_m3=rho, cd=cd, rise_m=r["cap_rise_m"],
                                    time_s=r["cap_peak_s"]))

    coast = []
    for world in ("earth", "moon"):
        for drag in (1., 1.5, 2., 3.):
            water = Water(world, drag=drag)
            reference = sqrt(water.g*water.height)
            speed = coast_threshold(water)
            coast.append(dict(world=world, drag_factor=drag, coast_m_s=speed, Fr=speed/reference,
                              unit_Fr_m_s=reference))
    timing = dict(fps=SOURCE["camera_hz"], equivalent_frames=HELD["rise_s"]*SOURCE["camera_hz"],
                  mean_m_s=HELD["cap_rise_m"]/HELD["rise_s"],
                  rest_to_rest_min_peak_acceleration_m_s2=4*HELD["cap_rise_m"]/HELD["rise_s"]**2)
    report = dict(primary=main, alternatives=variants, controls=dict(
        original_height_fit=old, shorter_only=quick, straight_finish=long),
        timing=timing, observations=MEASURED, load_slope=slope, series=loads,
        mean_absolute_error=dict(unfitted_loads_day1=errors(loads, 0, (1, 3, 5)),
                                 repeat_day2=errors(loads, 1, range(6)),
                                 moderate_day2=errors(loads, 1, (1, 2, 3, 4))),
        goalkeeper=goalkeeper(), coast=coast, load_sensitivity=load_checks,
        support_check=support_check(s, slope), convergence=checks)
    return report, dict(recovery=trace, extended=extended, original=baseline)


def build():
    result, traces = study()
    data = HERE/"earth_motion.csv"
    with data.open("w") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("case", "t_s", "cap_rise_m", "centre_rise_m", "feet_m",
                      "cap_m_s", "centre_m_s", "feet_m_s", "wet_fraction"))
        for name, trace in traces.items():
            for row in trace:
                out.writerow([name, *row.round(9)])
    origin = producer()
    origin["exporter"] = "python -m humanities.locomotion.water.earth"
    origin["files"][str((HERE/"earth.py").relative_to(ROOT))] = sha(HERE/"earth.py")
    origin["inputs"][str(OBS.relative_to(ROOT))] = sha(OBS)
    report = dict(schema="terluna.humanities.water-earth/1", producer=origin,
                  evidence="Earth cap height and timing calibration and group comparisons. "
                           "Prescribed postures, inferred forces and assumed load geometry. "
                           "No transfer of the fitted recovery to the Moon.",
                  reading_rule="SI units. Vertical coordinates positive upwards. Cap and centre "
                               "rise are changes from the initial posture. Feet use the waterline. "
                               "A matching stationary point must also be the highest point.",
                  dt_s=DT, tables={data.name: sha(data)}, **result)
    (HERE/"earth_trials.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print("Timed boosts, two days at six loads, goalkeeper trace and glide thresholds")


if __name__ == "__main__":
    build()
