"""Audit every raw solution, publish a row per attempt, save motion lab examples."""
import csv
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import platform

import casadi
import numpy as np
import pinocchio

from . import arms, comparison, posture, refine, smooth, study, traction
from .reference import references
from .audit import audit

ROOT, RUN = study.ROOT, study.RUN
EVIDENCE = ("Periodic model candidates on a discrete time mesh. Compare flags, mesh sensitivity and independent "
            "inverse dynamics before interpreting. No demonstrated maximum, endurance or preferred gait.")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def experiments():
    for phase, trials in (("grid", study.cases()), ("control", study.controls()),
                          ("sensitivity", study.sensitivities())):
        for a in trials:
            yield phase, a, study.cached(a)
    for a in [*smooth.refined_cases(), *comparison.finer(), *traction.additional()]:
        yield "smooth", a, refine.refined(a)
    for a in arms.matched():
        yield "paired_arms", a, arms.result(a)
    for a in comparison.upright():
        yield "smooth_upright", a, comparison.restricted(a)
    for key, a in posture.cases():
        yield key+"_rolling", a, posture.result(key, a)


def example(group, a):
    if group == "smooth" and a.family == "free" and a.n == 50:
        return ("rolling" if a.stance > 1 else "lope")+"_"+str(a.speed)
    if group == "paired_arms":
        return "paired_"+str(a.speed)
    if group == "smooth" and a.n == 40 and a.speed == 1.7:
        return "grip_"+str(a.grip)
    if group == "smooth_upright" and a.speed == 1.42:
        return "upright_1.42"
    if group in ("crouch_rolling", "lean_rolling") and a.speed == 1.42:
        return group
    if group == "grid" and a.family in ("walk", "crouch", "lean", "shuffle") and a.speed == .85:
        return a.family
    if group == "smooth" and a.family == "lope" and a.n == (70 if a.speed == 2. else 42):
        return "game_"+str(a.speed)
    if group == "grid" and a.family == "free" and a.speed == 1.7 and a.stance == 1.2:
        return next(k for k, g in study.WORLDS.items() if g == a.gravity)+"_1.7"
    return ""


def row(group, a, result, model_hash):
    name = example(group, a)
    inputs = asdict(a)
    meta = dict(producer="humanities.locomotion.report", model_sha256=model_hash,
                gravity_m_s2=a.gravity, air_density_kg_m3=0., evidence=EVIDENCE,
                experiment=group, trial=inputs, stride_period_s=2*result.get("step", 0.))
    path = RUN/(name+".npz") if name else None
    r = audit(a, result, path, meta)
    if name and r.get("flags") != []:
        raise ValueError((name, r))
    if "flags" in r:
        r["flags"] = ",".join(r["flags"]) or "clear"
    return dict(group=group, **inputs, motion=name,
                **{k: round(float(v), 9) if isinstance(v, (float, np.floating)) else v for k, v in r.items()})


def publish():
    hashes = {p.name: digest(p) for p in sorted(ROOT.glob("*.py"))}
    hashes["humanities/dance/body/body.json"] = digest(study.BODY)
    for path in ("shared/constants.json", "shared/constants.py", "humanities/dance/worlds.json",
                 "humanities/dance/motion_io.py", "humanities/dance/body/dancer.xml",
                 "humanities/dance/motion/apart.py", "humanities/dance/motion/pinmodel.py"):
        hashes[path] = digest(Path(path))
    model_hash = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
    rows = [row(group, a, r, model_hash) for group, a, r in experiments()]
    with (ROOT/"results.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(schema="terluna.humanities.locomotion/1", producer="humanities.locomotion.report",
                   model_sha256=model_hash, inputs=hashes, evidence=EVIDENCE,
                   read="Use the input columns and status in results.csv. Missing metrics mean no solution. "
                        "Flags check the discrete solve, strength and sign of grounded support. Read pin_force_fraction separately.",
                   csv_sha256=digest(ROOT/"results.csv"),
                   versions=dict(python=platform.python_version(), numpy=np.__version__,
                                 pinocchio=pinocchio.__version__, casadi=casadi.__version__),
                   attempts=len(rows), solved=sum("flags" in r for r in rows),
                   clear=sum(r.get("flags") == "clear" for r in rows), reference=references())
    (ROOT/"results.json").write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    print({k: summary[k] for k in ("attempts", "solved", "clear")})


if __name__ == "__main__":
    publish()
