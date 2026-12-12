"""Remove the option of keeping both arms swept behind the body."""
import hashlib
from pathlib import Path
import numpy as np

from . import refine, smooth
from .stride import Trial, program, solve
from .study import MOON


def matched():
    for speed in (1.42, 2.):
        yield Trial("free", speed, MOON, n=40, stance=1.2)


def path(a):
    ref = refine.path(a)
    return ref.with_name(hashlib.sha256(Path(__file__).read_bytes()+ref.name.encode()).hexdigest()+".npz")


def result(a):
    with np.load(path(a), allow_pickle=False) as z:
        return {k: z[k].item() if z[k].ndim == 0 else z[k] for k in z.files}


def run():
    trials = [a for a in matched() if not path(a).exists()]
    if not trials:
        return
    program.cache_clear()
    try:
        a = trials[0]
        smooth.regularize(a)
        opt, _, _, _, q, *_ = program(a.family, a.n, a.m, False)
        # Paired pitches about the vertical in the sagittal projection.
        # Exact for zero lumbar yaw, expressed in joint coordinates throughout.
        opt.subject_to(q[5, :]+q[6, :]+2*q[3, :] == 0)
        for a in trials:
            row = solve(a, start=refine.refined(a))
            np.savez_compressed(path(a), **row)
            print(a.speed, row["status"], flush=True)
    finally:
        program.cache_clear()


if __name__ == "__main__":
    run()
