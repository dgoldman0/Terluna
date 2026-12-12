"""Read the saved gaits, check both beats and quantify the leg roles."""
import csv
from hashlib import sha256
import json
from pathlib import Path
import platform

import casadi
import numpy as np
import pinocchio

from ..audit import audit
from ..dynamics import MASS, PARTS, equations, frame
from ..study import ROOT as BASE, BODY
from .duration import trials
from .study import ROOT, RUN, FixedLead, SplitSkip, cached

EVIDENCE = ("Discrete periodic candidates on one body for specified contact sequences. "
            "Check force disagreement, sampling and flags. Mechanical work and the search "
            "score do not estimate metabolic cost, stability or human preference.")
PRODUCER = "humanities.locomotion.bouncing.report"
TERMS = ("torque_score", "rate_score", "point_force_score", "load_change_score", "acceleration_score")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inputs():
    paths = [*sorted(ROOT.glob("*.py")), BODY, BASE/"study.py", BASE/"stride.py",
             BASE/"audit.py", BASE/"dynamics.py", Path("shared/constants.json"),
             Path("shared/constants.py"), *(BASE.parent/"dance"/p for p in
             ("worlds.json", "motion_io.py", "body/dancer.xml", "motion/apart.py", "motion/pinmodel.py"))]
    return {str(p.resolve().relative_to(BASE.parents[1])): digest(p) for p in paths}


def contacts(p, loads, weight):
    """Compare the observed loads against the scheduled contacts, including touchdown and release."""
    active = np.zeros((2*p.n, 2), dtype=bool)
    for k in (-1, 0, 1):
        for e in p.events(k):
            active[max(e.time, 0):max(0, e.time+p.m+1), e.leg] = True
    vertical = loads[:, :, 2]
    if np.any(np.abs(loads[~active]) > 1e-6):
        raise ValueError("unplanned support")
    # Walking transfers load through double support. Only the total has a floor.
    reserve = vertical.sum(axis=1) if p.family == "walk" else vertical[active]
    if np.min(reserve) < .05*weight-1e-4:
        raise ValueError("missing support")
    return np.min(reserve)/weight


def leg_work(a, result):
    """Positive joint work at the hip, knee, ankle and toes of each leg over two beats."""
    q, f, t = result["q"], result["force"], result["step"]
    dt = t/a.n
    shift = np.zeros(q.shape[1])
    shift[0] = 2*a.speed*t
    full = np.vstack((q[-1]-shift, q, q[0]+shift))
    eq, _ = equations()
    power = np.array([np.array(eq(*full[i:i+3], dt, a.gravity, a.drag, load.T)[4]).ravel()
                      for i, load in enumerate(f)])
    segments = [name for name, s in reversed(list(PARTS.items())) if s["parent"]]
    sides = []
    for side in "LR":
        indices = [segments.index(side+"_"+key) for key in ("thigh", "shank", "foot", "toes")]
        sides.append(np.maximum(power[:, indices], 0).sum(axis=0)*dt)
    return np.array(sides)


def roles(a, result):
    p = a.pattern
    n, t = p.n, result["step"]
    dt = t/n
    feet = result["force"].reshape(2*n, 2, 5, 3).sum(axis=2)
    reserve = contacts(p, feet, MASS*a.gravity)
    joints = leg_work(a, result)/(2*t*MASS*a.speed)
    work = joints.sum(axis=1)
    impulse = feet.sum(axis=0)*dt/MASS
    long, short = p.main_flight*dt, p.short_flight*dt
    count = len(list(p.events(0)))
    # The random-cue delay is zero during support. Within a flight of length d
    # the expected remaining time is d/2 and the chance of that flight is d/T.
    metrics = dict(main_flight_s=long, short_flight_s=short,
                   mean_wait_s=(long**2+short**2)/(2*t),
                   landings_per_min=count*60/t, contact_s=p.m*dt,
                   offset_m=result["spacing"], half_width_m=result["b"],
                   minimum_supported_weight=reserve, peak_one_foot_weight=feet[:, :, 2].max()/(MASS*a.gravity),
                   left_support_share=impulse[0, 2]/impulse[:, 2].sum(),
                   left_work_share=work[0]/work.sum(), leg_work_J_kg_m=work.sum(),
                   **dict(zip(TERMS, result["terms"])))
    for side, leg in zip("LR", joints):
        for key, value in zip(("hip", "knee", "ankle"), leg[:3]):
            metrics[f"{side}_{key}_J_kg_m"] = value
    if p.paired:
        # First contact on the left during the first beat, right foot ahead at placement.
        push = feet[:n].sum(axis=0)*dt/MASS
        gap = []
        for q in result["q"][:n]:
            x, _, _ = frame(casadi.DM(q))
            gap.append(float(x["R_foot"][0]-x["L_foot"][0]))
        metrics.update(first_support_share=push[0, 2]/push[:, 2].sum(),
                       first_forward_m_s=push[0, 0], second_forward_m_s=push[1, 0],
                       min_ankle_lead_m=min(gap))
    return metrics


def row(group, a, result, model_hash):
    p = a.pattern
    name = "split" if isinstance(p, SplitSkip) else p.family
    if isinstance(a, FixedLead):
        name = "lead"
    trial = dict(family=name, min_lead_m=getattr(a, "min_lead", 0.), speed=a.speed, gravity=a.gravity, grip=a.grip, drag=a.drag, n=p.n,
                 support=1. if name == "walk" else p.support, strike=p.strike,
                 stagger=p.stagger if p.paired else 0., fixed_s=a.fixed_s)
    r = dict(group=group, **trial, motion="", status=result["status"])
    if "q" not in result:
        return r
    measures = roles(a, result)
    example = group in ("resolution", "split", "lead", "brief") and p.n == 60
    suffix = "_brief" if group == "brief" else ""
    path = RUN/("bounce_"+name+suffix+".npz") if example else None
    meta = dict(producer=PRODUCER, model_sha256=model_hash, gravity_m_s2=a.gravity,
                air_density_kg_m3=0., evidence=EVIDENCE, experiment=group, trial=trial,
                stride_period_s=2*result["step"], **measures)
    checks = audit(a, result, path, meta)
    if example:
        if checks["flags"]:
            raise ValueError((name, checks["flags"]))
        r["motion"] = path.stem
    checks["flags"] = ",".join(checks["flags"]) or "clear"
    r.update(checks, **measures)
    return {k: round(float(v), 9) if isinstance(v, (float, np.floating)) else v for k, v in r.items()}


def publish():
    sources = inputs()
    model_hash = sha256(json.dumps(sources, sort_keys=True).encode()).hexdigest()
    rows = [row(group, a, cached(a), model_hash) for group, a in trials()]
    with (ROOT/"results.csv").open("w", newline="") as f:
        fields = list(dict.fromkeys(k for r in rows for k in r))
        writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(schema="terluna.humanities.bouncing/1", producer=PRODUCER,
                   inputs=sources, model_sha256=model_hash, csv_sha256=digest(ROOT/"results.csv"),
                   evidence=EVIDENCE, read="Read results.csv by group and family. One step column spans one beat. "
                   "Absent results denote unsuccessful solves. Pair-only metrics are blank for single and simultaneous contacts. "
                   "Clear screens discrete constraints. Compare pin_force_fraction and mesh dependence separately.",
                   versions=dict(python=platform.python_version(), numpy=np.__version__,
                                 pinocchio=pinocchio.__version__, casadi=casadi.__version__),
                   attempts=len(rows), solved=sum("flags" in r for r in rows),
                   clear=sum(r.get("flags") == "clear" for r in rows))
    (ROOT/"results.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    print({k: summary[k] for k in ("attempts", "solved", "clear")})


if __name__ == "__main__":
    publish()
