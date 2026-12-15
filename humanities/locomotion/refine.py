"""Cache the paired smoother-load sensitivity runs separately."""
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import numpy as np

from . import smooth
from .study import identity, RUN


def path(a):
    key = json.dumps([identity(), hashlib.sha256(Path(smooth.__file__).read_bytes()).hexdigest(), asdict(a)],
                     sort_keys=True)
    return RUN/(hashlib.sha256(key.encode()).hexdigest()+".npz")


def refined(a):
    with np.load(path(a), allow_pickle=False) as z:
        return {k: z[k].item() if z[k].ndim == 0 else z[k] for k in z.files}


def run():
    from .comparison import finer
    from .traction import additional
    groups = {}
    for a in [*smooth.refined_cases(), *finer(), *additional()]:
        if not path(a).exists():
            groups.setdefault(smooth.group(a), []).append(a)
    for trials in groups.values():
        for a, r in zip(trials, smooth.solve_group(trials)):
            np.savez_compressed(path(a), **r)
            print(a.family, a.n, a.stance, a.speed, r["status"], r.get("score"), flush=True)


if __name__ == "__main__":
    run()
