"""Mesh refinement and a matched restriction on torso lean."""
import hashlib
from pathlib import Path
import numpy as np

from . import smooth, refine
from .stride import Trial, program, solve
from .study import MOON


def finer():
    for n in (40, 50):
        for stance in (1.2, .5):
            for v in (1.42, 2.):
                yield Trial("free", v, MOON, n=n, stance=stance)


def upright():
    for v in (1.42, 2.):
        yield Trial("free", v, MOON, n=30, stance=1.2)


def path(a):
    ref = refine.path(a)
    name = hashlib.sha256(Path(__file__).read_bytes()+ref.name.encode()).hexdigest()
    return ref.with_name(name+".npz")


def restricted(a):
    with np.load(path(a), allow_pickle=False) as z:
        return {
            k: z[k].item() if z[k].ndim == 0 else z[k] for k in z.files}


def run():
    trials = [a for a in upright() if not path(a).exists()]
    if not trials:
        return
    program.cache_clear()
    try:
        a = trials[0]
        smooth.regularize(a)
        opt, _, _, _, q, *_ = program(a.family, a.n, a.m, False)
        opt.subject_to(opt.bounded(-.1, q[3, :], .14))
        for trial in trials:
            r = solve(trial, start=refine.refined(trial))
            np.savez_compressed(path(trial), **r)
            print(trial, r["status"], flush=True)
    finally:
        program.cache_clear()


if __name__ == "__main__":
    run()
