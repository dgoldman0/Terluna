"""Reproduce the locomotion cases. Run from the repository root."""
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
from time import monotonic

import numpy as np

from shared.constants import DATA, LEGACY_MOON_GRAVITY, MOON_SURFACE_GRAVITY, STANDARD_GRAVITY
from humanities.dance.motion_io import BODY
from .stride import Trial, solve

ROOT = Path(__file__).resolve().parent
RUN = Path("research/runs/locomotion")
MOON = MOON_SURFACE_GRAVITY
# Radius assumption from World-crafting Lab worlds/mars/world.toml (see README).
MARS = DATA["solar_system_gm_m3_s2"]["mars"]/3389500.**2
EARTH = STANDARD_GRAVITY
WORLDS = {"moon": MOON, "mars": MARS, "earth": EARTH}


def cases():
    for family in ("walk", "roll", "lean", "bend", "crouch", "shuffle"):
        speeds = [.85, 1.2, 1.42, 1.7, 2.] if family in ("walk", "roll", "lean") else [.85, 1.42]
        if family == "shuffle":
            speeds = [.5, .85, 1.2, 1.42]
        for v in speeds:
            yield Trial(family, v, MOON)
    for family in ("free", "flat"):
        for stance in (1.2, 1., .8, .5, .3):
            for v in (.85, 1.2, 1.42, 1.7, 2., 2.5, 3., 4.5):
                if (v >= 2.5 and stance >= 1.2) or (v >= 3 and stance >= .8) or (v < 1.2 and stance <= .3):
                    continue
                yield Trial(family, v, MOON, stance=stance)
    for world in (MARS, EARTH):
        for stance in (1.2, 1., .8, .5):
            for v in (1.2, 1.7, 2.1, 2.5):
                yield Trial("free", v, world, stance=stance)


def identity():
    return {f.name: hashlib.sha256(f.read_bytes()).hexdigest()
            for f in (BODY, ROOT/"dynamics.py", ROOT/"stride.py")}


def cached(a, generate=False):
    key = json.dumps([identity(), asdict(a)], sort_keys=True)
    path = RUN/(hashlib.sha256(key.encode()).hexdigest()+".npz")
    if not path.exists():
        if not generate:
            raise FileNotFoundError(path)
        start = monotonic()
        r = solve(a)
        np.savez_compressed(path, **r)
        print(a.family, a.speed, round(a.gravity, 3), a.grip, a.stance, a.n,
              r["status"], "%.4f"%r.get("score", 0), "%.2fs"%(monotonic()-start), flush=True)
    with np.load(path, allow_pickle=False) as z:
        return {k: z[k].item() if z[k].ndim == 0 else z[k] for k in z.files}


def controls():
    for n in (20, 30):
        for stance in (1., .5):
            for v in (1.42, 2.):
                yield Trial("free", v, MOON, n=n, stance=stance)
    for v in (1.42, 1.7, 2.):
        yield Trial("roll", v, MOON, n=20)
    for v in (1.2, 2., 4.5):
        # Game period at a 5 cm flight rise. 4 of 14 intervals in stance.
        yield Trial("lope", v, MOON, n=14, stance=4/14, step=.2+2*(.1/LEGACY_MOON_GRAVITY)**.5)


def sensitivities():
    rho = json.loads((ROOT.parent/"dance/worlds.json").read_text())["moon"]["air_density_kg_m3"]
    for stance in (1., .5):
        for v in (1.42, 2.):
            for mu in (.2, .5, 1.2):
                yield Trial("free", v, MOON, grip=mu, stance=stance)
            yield Trial("free", v, MOON, stance=stance, work=.05)
            yield Trial("free", v, MOON, stance=stance, drag=.5*rho*.5*v*v)
    for v in (2., 4.5):
        yield Trial("free", v, MOON, stance=.3, drag=.5*rho*.5*v*v)
    for v in (1.2, 1.42, 2.):
        for stance in (1.1, .9, .7, .6, .4):
            yield Trial("free", v, MOON, stance=stance)
