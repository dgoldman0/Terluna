"""Repeat the contact-pattern comparisons, caching raw solves by input identity."""
from dataclasses import asdict, dataclass
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

import numpy as np

from .. import study
from .pattern import FAMILIES, Pattern, Run
from .solve import problem, solve
from ..dynamics import frame

ROOT = Path(__file__).resolve().parent
RUN = study.RUN/"bouncing"
AIR = study.ROOT.parent/"dance/worlds.json"


class SplitSkip(Pattern):
    """Exchange legs after the long flight of an otherwise identical bound."""

    @property
    def mirrored(self):
        return True


@dataclass(frozen=True)
class FixedLead(Run):
    """Hold the front ankle ahead of the rear ankle even during flight."""
    min_lead: float = .05


def constrained(run):
    # As in the arm and posture controls, add constraints to a fresh graph.
    problem.cache_clear()
    try:
        opt, _, _, _, _, q, _, _ = problem(run.pattern, bool(run.fixed_s))
        for j in range(run.n):
            x, _, _ = frame(q[:, j])
            opt.subject_to(x["R_foot"][0]-x["L_foot"][0] >= run.min_lead)
        return solve(run)
    finally:
        problem.cache_clear()


def controls():
    for n in (20, 40, 60):
        yield "split", Run(SplitSkip("bound", n=n), 2.)
        yield "lead", FixedLead(Pattern("gallop", n=n), 2.)
    for speed in (1.1, 1.42):
        yield "speed_fine", Run(Pattern("hop", n=40), speed)
    yield "forefoot_fine", Run(Pattern("hop", n=60, strike="toe"), 2.)
    # At equal points per landing the paired gaits get twice as many nodes
    # per beat as the lope. Check the faster and slower pairings as well.
    for name in ("skip", "gallop", "bound"):
        yield "resolution", Run(Pattern(name, n=80), 2.)
        for speed in (1.42, 2.5):
            yield "speed_fine", Run(Pattern(name, n=40), speed)
    # A smaller asymmetry moves the two-flight pattern toward an ordinary lope.
    yield "spacing", Run(Pattern("bound", n=40, stagger=.2), 2.)


def cases():
    for family in FAMILIES:
        for speed in (2., 1.42, 2.5, 1.1, 3.):
            yield "speed", Run(Pattern(family), speed)
    for n in (40, 60):
        for family in FAMILIES:
            yield "resolution", Run(Pattern(family, n=n), 2.)
    density = json.loads(AIR.read_text())["moon"]["air_density_kg_m3"]
    for family in FAMILIES[1:]:
        for share in (.4, .6):
            yield "airtime", Run(Pattern(family, support=share), 2.)
        yield "forefoot", Run(Pattern(family, strike="toe"), 2.)
        yield "grip", Run(Pattern(family), 2., grip=.5)
        yield "air", Run(Pattern(family), 2., drag=.5*density*.5*2.**2)
        # Match beat times. A bound still has two separate flights.
        yield "tempo", Run(Pattern(family), 2., fixed_s=.6)
    yield from controls()


def cached(run, generate=False):
    inputs = study.identity()
    for name in ("pattern.py", "solve.py"):
        inputs[name] = sha256((ROOT/name).read_bytes()).hexdigest()
    if isinstance(run.pattern, SplitSkip) or isinstance(run, FixedLead):
        inputs["control_"+type(run.pattern).__name__] = sha256(Path(__file__).read_bytes()).hexdigest()
    key = json.dumps([inputs, asdict(run)], sort_keys=True)
    path = RUN/(sha256(key.encode()).hexdigest()+".npz")
    if not path.exists():
        if not generate:
            raise FileNotFoundError(path)
        start = monotonic()
        r = constrained(run) if isinstance(run, FixedLead) else solve(run)
        np.savez_compressed(path, **r)
        print(run.pattern.family, run.speed, run.pattern.n, r["status"],
              "%.5f"%r.get("score", 0), "%.2fs"%(monotonic()-start), flush=True)
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k].item() if z[k].ndim == 0 else z[k] for k in z.files}


if __name__ == "__main__":
    RUN.mkdir(parents=True, exist_ok=True)
    for group, run in cases():
        cached(run, generate=True)
