"""Control for the restriction to flat soles when studying lean or deep flexion."""
from dataclasses import asdict
import hashlib
import json
from pathlib import Path

import casadi as ca
import numpy as np
from .dynamics import MASS, equations
from .stride import Trial, mirror, program, solve
from .study import MOON, RUN, cached, identity


def cases():
    for family in ("upright", "lean", "bend", "crouch"):
        for v in (.85, 1.42):
            yield family, Trial("free", v, MOON)
    for s in (1., .5):
        for v in (1.42, 2.):
            yield "work", Trial("free", v, MOON, stance=s)


def path(key, a):
    record = [identity(), hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), key, asdict(a)]
    return RUN/(hashlib.sha256(json.dumps(record, sort_keys=True).encode()).hexdigest()+".npz")


def result(key, a):
    with np.load(path(key, a), allow_pickle=False) as z:
        return {k: z[k].item() if z[k].ndim == 0 else z[k] for k in z.files}


def alternative(key, a):
    program.cache_clear()
    opt, params, t, _, q, loads, _ = program(a.family, a.n, a.m, False)
    v, g = params[:2]
    if key == "lean":
        opt.subject_to(q[3, :] >= np.radians(20))
        opt.subject_to(q[3, :] <= np.radians(30))
    elif key != "work":
        opt.subject_to(opt.bounded(-.1, q[3, :], .14))
    centres, positive = [], []
    if key in ("bend", "crouch", "work"):
        shift = ca.vertcat(t*v, ca.DM.zeros(q.shape[0]-1))
        poses = ca.horzcat(mirror(q[:, -1])-shift, q, mirror(q[:, 0])+shift)
        for i in range(a.n):
            if key in ("bend", "crouch"):
                for side in range(2):
                    if (i-side*a.n) % (2*a.n) <= a.m:
                        opt.subject_to(q[9+side*4, i] >= np.radians(65 if key == "crouch" else 45))
            _, _, _, com, power, _ = equations()[0](poses[:, i], q[:, i], poses[:, i+2], t/a.n, g, 0,
                                                     loads[:, i*10:i*10+10]*MASS*g)
            centres.append(com[2])
            if key == "work":
                # Exact epigraph of max(0, power) avoids a stiff rounded corner.
                aux = opt.variable(power.numel())
                opt.subject_to(aux >= power)
                opt.subject_to(aux >= 0)
                positive.append(ca.sum1(aux))
        if key == "work":
            opt.minimize(opt.f+.05*sum(positive)/(MASS*a.n*v))
        else:
            opt.subject_to(opt.bounded(-.005, ca.vertcat(*centres)-sum(centres)/a.n, .005))
    try:
        return solve(a, start=cached(a))
    finally:
        program.cache_clear()


if __name__ == "__main__":
    for key, a in cases():
        if not path(key, a).exists():
            row = alternative(key, a)
            print(key, a.speed, a.stance, row["status"], row.get("score"), flush=True)
            np.savez_compressed(path(key, a), **row)
