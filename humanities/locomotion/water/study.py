"""Reproduce the vertical water motion study from the checked-in inputs."""
import csv
from dataclasses import asdict, replace
import hashlib
import json
from math import expm1, sqrt, atanh

from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from shared.provenance import constants_used
from .model import (AIR, BODY, DATA, DRY, GLIDE, HERE, HIP, INPUT, JUMP, ROOT, SHOULDER,
                    Stroke, Water, passive, planted, push, rise, shape)

DT = .005
GAME = json.loads((HERE/"game.json").read_text())


def fit(water, stroke, target, dt=DT):
    """Infer one parameter from one Earth marker height. No lunar target."""
    def mismatch(j):
        measured = rise(water, replace(stroke, strength=j), dt=dt)
        return measured["crown_rise_m"] - target

    return replace(stroke, strength=brentq(mismatch, 1.2 if target < .4 else 2.25, 8., xtol=1.e-7))


def coast_threshold(water):
    """Independent upward glide calculation, integrated backwards in height."""
    pose = shape(water.height)

    def derivative(z, speed2):
        f = pose.wet(z)
        buoy, drag = passive(water, f, sqrt(max(0., speed2[0])))
        return [2*(buoy+drag-water.g)/(1+water.added*f)]

    sol = solve_ivp(derivative, (-pose.foot, -pose.crown), [0.], rtol=1e-9, atol=1e-10, max_step=.01)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sqrt(sol.y[0, -1])


def swim_up(water, speed, distance):
    """Mean continuous thrust needed to arrive from rest, still fully immersed."""
    inertia = 1+water.added
    k = water.k
    net = k * speed**2 / -expm1(-2*k*distance/inertia)
    drive = net + water.g*(1-water.rho/water.density)
    if drive < 0:
        raise ValueError("Buoyancy alone overshoots the requested speed")
    time = inertia*atanh(speed*sqrt(k/net))/sqrt(k*net)
    return dict(distance_m=distance, arrival_m_s=speed, duration_s=time,
                mean_drive_N_kg=drive, work_J_kg=drive*distance)


def support(water, depth, extension=0.):
    p = planted(water.height, extension)
    f = p.wet(-p.foot-depth)
    # Positive values are upward forces required to hold still.
    return (water.g-passive(water, f, 0.)[0])*water.mass


def sensitivity():
    """Each perturbation is refit on Earth before the lunar transfer."""
    main = DATA["boost"]
    w = Water("earth", main["height_m"], main["mass_kg"])
    s = Stroke()
    target = main["cap_rise_m"]
    yield "central", w, s, target
    for field, values in (("drag", (1., 3.)), ("added", (0., .50)),
                          ("exponent", (.5,)), ("density", (945., 1010.)), ("surface", (.5, 1., 2.))):
        for x in values:
            yield f"{field}_{x}", replace(w, **{field: x}), s, target
    for field, values in (("duration", (.30, .60)), ("arm_share", (0., .40)),
                          ("limit", (2.5, None))):
        for x in values:
            yield f"{field}_{x}", w, replace(s, **{field: x}), target
    yield "folded", w, replace(s, legs=.35, torso=.55), target
    yield "upright", w, replace(s, legs=.85, torso=.95), target
    yield "minus_sd", w, s, target-main["sd_m"]
    yield "plus_sd", w, s, target+main["sd_m"]
    yield "combined", replace(w, drag=3.), replace(s, legs=.35, torso=.55, limit=2.5), target


def summary(water, stroke, **kwargs):
    return dict(water=asdict(water), stroke=asdict(stroke),
                start=kwargs.get("start", "shoulder"), **rise(water, stroke, **kwargs))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def producer():
    sources = [HERE/f for f in ("model.py", "study.py", "game.py", "__main__.py", "__init__.py")]
    inputs = [BODY, AIR, JUMP, INPUT, HERE/"game.json"]
    return dict(domain="humanities", exporter="python -m humanities.locomotion.water",
                files={str(p.relative_to(ROOT)): sha(p) for p in sources},
                inputs={str(p.relative_to(ROOT)): sha(p) for p in inputs},
                constants=constants_used(sources))


def cases():
    water = Water()
    tracks = {}
    results = {}

    def run(name, w, s, *, record=False, **kwargs):
        trace = [] if record else None
        r = summary(w, s, **kwargs, dt=DT, trace=trace, descent=True)
        results[name] = r
        if record:
            # Keep the apex, every fourth sample and the end of the descent.
            tracks[name] = [row for i, row in enumerate(trace)
                            if i % 4 == 0 or row[0] == r["apex_s"] or i == len(trace)-1]
        return r

    variations = []
    for label, ref, s, target in sensitivity():
        fitted = fit(ref, s, target)
        earth = rise(ref, fitted)
        moon = rise(replace(ref, world="moon"), fitted)
        lab = rise(replace(ref, world="moon", height=water.height, mass=water.mass), fitted)
        variations.append(dict(case=label, **asdict(ref), **asdict(fitted),
                               target_m=target, earth_head_m=earth["crown_rise_m"],
                               earth_apex_s=earth["apex_s"], earth_peak_drive_N_kg=earth["peak_drive_N_kg"],
                               earth_drive_J_kg=earth["drive_J_kg"], moon_drive_J_kg=moon["drive_J_kg"],
                               moon_feet_m=moon["feet_at_apex_m"], lab_feet_m=lab["feet_at_apex_m"]))
        if label == "central":
            reference, stroke = ref, fitted

    run("earth_fit", reference, stroke, record=True)
    run("moon_same_body", replace(reference, world="moon"), stroke, record=True)
    run("earth_lab", replace(water, world="earth"), stroke, record=True)
    full = run("tread", water, stroke, record=True)
    run("tread_75", water, replace(stroke, strength=.75*stroke.strength), record=True)
    run("no_arm_drive", water, replace(stroke, strength=(1-stroke.arm_share)*stroke.strength,
                                        arm_share=0.), record=True)
    # Same initial foot depth as the game with shoulders at the waterline.
    legs = (DATA["game"]["depth_m"]-.95*(SHOULDER-HIP))/HIP
    run("game_depth", water, replace(stroke, legs=legs, torso=.95), record=True)
    for share in (1., .75):
        for area in (0., .015, .04):
            fold = replace(stroke, strength=share*stroke.strength, fold=.35, fold_area=area)
            run(f"fold_{share}_{area}", water, fold, record=area == .015)
    for b in (.5, 1., 2.):
        run(f"surface_{b}", replace(water, surface=b), stroke, record=b == 1.)
    for scale in (1., 2., 3.):
        run(f"fixed_stroke_drag_{int(scale)}", replace(water, drag=scale), stroke)
    # Hold the body and stroke timing fixed when matching impulse, work or clearance.
    def match(key, value, **kwargs):
        def mismatch(j):
            return rise(water, replace(stroke, strength=j), dt=DT, **kwargs)[key]-value
        j = brentq(mismatch, .65, 6., xtol=1.e-7)
        return replace(stroke, strength=j)

    kick = DATA["game_kick"]
    budget = kick["impulse_Ns"]/kick["mass_kg"]
    run("tread_budget", water, match("impulse_Ns_kg", budget))
    boundary = match("feet_at_apex_m", 0.)
    run("just_clear", water, boundary)
    run("earth_boundary", replace(water, world="earth"), boundary)
    equal = match("drive_J_kg", results["earth_lab"]["drive_J_kg"])
    run("equal_work", water, equal, record=True)
    drag_boundary = brentq(lambda b: rise(replace(water, surface=b), stroke)["feet_at_apex_m"], 0., 3.)
    run("surface_boundary", replace(water, surface=drag_boundary), stroke)

    # Other studies have different landmarks and protocols. Fit separately.
    held = DATA["arms_held"]
    w = Water("earth", held["height_m"], held["mass_kg"])
    still = Stroke(arm_share=0., arms=.10, sweep=False)
    arms_held = fit(w, still, held["cap_rise_m"])
    run("arms_held_fit", w, arms_held)
    run("arms_held_moon", replace(w, world="moon"), arms_held)
    for when in ("before", "after"):
        # The neck base and crown have identical travel in this upright head.
        w = Water("earth", 1.80, 80.)
        quiet = Stroke(arm_share=0., arms=1., sweep=False, torso=.95, legs=.85)
        fit_neck = fit(w, quiet, DATA["neck"][when+"_m"])
        run("neck_"+when+"_fit", w, fit_neck)
        run("neck_"+when+"_moon", replace(w, world="moon"), fit_neck, record=True)

    approaches = {}
    # Approach speed when the crown crosses, independent of speed deeper down.
    for name, v in (("game", GAME["lake_rise"]["crown"]["speed_m_s"]),
                    ("1.5", 1.5), ("2.0", 2.), ("2.5", 2.5)):
        approaches[name] = swim_up(water, v, 1.78)
        options = dict(start="crown", speed=v)
        run("glide_"+name, water, GLIDE, record=True, **options)
        run("extend_"+name, water, replace(stroke, strength=0.), record=name == "game", **options)
        if name == "game":
            limited = match("impulse_Ns_kg", budget, **options)
            run("finish_budget", water, limited, record=True, **options)
            threshold = match("feet_at_apex_m", 0., **options)
            run("finish_boundary", water, threshold, **options)
        run("finish_"+name, water, stroke, record=True, **options)
        same = match("drive_J_kg", full["drive_J_kg"], **options)
        run("same_work_"+name, water, same, record=True, **options)

    limits = []
    for drag in (1., 1.5, 2., 3.):
        w = replace(water, drag=drag)
        v = coast_threshold(w)
        up = rise(w, GLIDE, speed=v, start="crown")
        limits.append(dict(drag=drag, k_per_m=w.k, coast_m_s=v,
                           forward_feet_m=up["feet_at_apex_m"], **swim_up(w, v, 1.78)))

    contact = []
    extension = DRY["jumps"]["model"]["push_off_m"]
    for world in ("moon", "earth"):
        w = replace(water, world=world)
        for depth in (0., .35, .75, 1.12, 1.13, 1.30):
            for instant in (False, True):
                speed = push(w, depth, instantaneous=instant)
                r = rise(w, GLIDE, start=depth, speed=speed)
                contact.append(dict(world=world, depth_m=depth, instantaneous=instant,
                                    support_upright_N=support(w, depth),
                                    support_crouch_N=support(w, depth, extension), release_m_s=speed,
                                    rise_m=r["com_rise_m"], feet_m=r["feet_at_apex_m"]))
                if world == "moon" and depth in (0., .75, 1.13) and not instant:
                    run(f"bottom_{depth}", w, GLIDE, start=depth, speed=speed, record=True)

    comparisons = []
    for h in (DT*2, DT, DT/2, DT/4):
        s = fit(reference, Stroke(), DATA["boost"]["cap_rise_m"], h)
        top = rise(water, s, dt=h, descent=True)
        folded = rise(water, replace(s, fold=.35, strength=.75*s.strength), dt=h)
        glide = rise(water, GLIDE, start="crown", speed=limits[1]["coast_m_s"], dt=h)
        bottom = push(water, .75, n=round(1/h))
        comparisons.append(dict(dt_s=h, strength_Ns_kg=s.strength, tread_feet_m=top["feet_at_apex_m"],
                                exit_m_s=top["exit_speed_m_s"], dry_s=top["airtime_s"],
                                fold_feet_m=folded["feet_at_apex_m"],
                                glide_feet_m=glide["feet_at_apex_m"], bottom_m_s=bottom))

    poses = {}
    for world in ("moon", "earth"):
        w = replace(water, world=world)
        pos = stroke.pose(w.height, 0.)
        f = pos.wet(-pos.shoulder)
        poses[world] = dict(gravity_m_s2=w.g, volume_fraction=f,
                            tread_support_N=w.mass*(w.g-passive(w, f, 0.)[0]),
                            floating_feet_depth_m=brentq(lambda d: support(w, d), 0., w.height),
                            immersed_rest_acceleration_m_s2=w.g*(w.rho/w.density-1)/(1+w.added))

    footing = []
    for rho in (945., 980., 1010.):
        w = replace(water, density=rho)
        for x in (0., extension):
            holding = support(w, 1.13, x)
            balance = brentq(lambda d: support(w, d, x), 0., w.height) if w.density < w.rho else None
            footing.append(dict(body_density_kg_m3=rho, remaining_m=x, neutral_depth_m=balance,
                                support_at_1_13_m_N=holding))
    return dict(runs=results, coast=limits, approaches=approaches, contact=contact, footing=footing,
                static=poses, convergence=comparisons), variations, tracks


def build():
    result, variants, tracks = cases()
    with (HERE/"sensitivity.csv").open("w") as f:
        writer = csv.DictWriter(f, list(variants[0]), lineterminator="\n")
        writer.writeheader()
        for row in variants:
            writer.writerow({k: round(v, 7) if isinstance(v, float) else v for k, v in row.items()})
    with (HERE/"trajectories.csv").open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("case", "t_s", "com_m", "crown_m", "shoulder_m", "feet_m", "speed_m_s", "wet_fraction"))
        for key, samples in tracks.items():
            for sample in samples:
                writer.writerow([key]+[round(x, 7) for x in sample])
    product = dict(schema="terluna.humanities.water-leaps/1", producer=producer(),
                   evidence="Prescribed poses and inferred stroke forces. Conditional mechanics for still freshwater. "
                            "Game traces and Earth measurements have separate protocols. No lunar validation.",
                   reading_rule="SI units. Heights are relative to still water, positive up. Rise is displacement. "
                                "Only positive feet_at_apex_m with an exit indicates clearance. No interpolation across cases.",
                   dt_s=DT, tables={f: sha(HERE/f) for f in ("sensitivity.csv", "trajectories.csv")}, **result)
    (HERE/"water_leaps.json").write_text(json.dumps(product, indent=2, allow_nan=False)+"\n")
    print(f"{len(result['runs'])} arcs, {len(variants)} Earth fits, {len(tracks)} tracks, "
          f"{len(result['contact'])} bottom comparisons")
