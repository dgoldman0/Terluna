"""Integer footfall times and fixed ground locations, including the cycle seam."""
from dataclasses import dataclass
from functools import lru_cache
import math

from shared.constants import MOON_SURFACE_GRAVITY

FAMILIES = ("walk", "lope", "hop", "skip", "gallop", "bound")


@dataclass(frozen=True)
class Pattern:
    family: str
    n: int = 20                   # intervals per beat, two beats in every saved cycle
    support: float = .5           # fraction of a beat on the ground, 1 for a walk
    strike: str = "heel"
    stagger: float = .1           # overlap (skip, gallop) or short flight (bound)

    def __post_init__(self):
        if self.family not in FAMILIES or self.strike not in ("heel", "toe"):
            raise ValueError(self)
        if self.n < 20 or self.n % 20 or not .3 <= self.support <= .7:
            raise ValueError("use a mesh divisible by 20 and support between 0.3 and 0.7")
        if self.family == "walk" and self.support != .5:
            raise ValueError("walking uses the original 1.2-beat stance")
        if not all(math.isclose(i, round(i)) for i in self.durations):
            raise ValueError("contact boundaries must fall on nodes")
        if self.m < 3 or (self.paired and (self.delay <= 0 or self.delay+self.m > self.n-2)):
            raise ValueError("unresolved contact or flight")
        if self.family == "bound" and not 2 <= self.delay-self.m < self.n-self.delay-self.m:
            raise ValueError("need distinct short and long flights")
        if self.family in ("skip", "gallop") and self.delay > self.m:
            raise ValueError("the pair must exchange support")

    @property
    def mirrored(self):
        return self.family in ("walk", "lope", "skip")

    @property
    def paired(self):
        return self.family in ("skip", "gallop", "bound")

    @property
    def durations(self):
        # Contact duration on one foot and delay to the second foot.
        if self.family == "walk":
            return self.n*1.2, 0
        c = self.support*self.n
        h = self.stagger*self.n
        if self.family == "bound":
            return c/2, c/2+h
        if self.family in ("gallop", "skip"):
            return (c+h)/2, (c-h)/2
        return c, 0

    @property
    def m(self):
        return round(self.durations[0])

    @property
    def delay(self):
        return round(self.durations[1])

    def events(self, beat):
        first = beat % 2 if self.mirrored else 0
        yield Landing(beat*self.n, first, beat, 0)
        if self.paired or self.family == "hop":
            yield Landing(beat*self.n+self.delay, 1-first, beat, int(self.paired))

    @property
    def main_flight(self):
        return max(0, self.n-self.delay-self.m)

    @property
    def short_flight(self):
        return max(0, self.delay-self.m)

    @property
    def overlap(self):
        if self.family in ("walk", "lope"):
            return max(0, self.m-self.n)
        return max(0, self.m-self.delay)


@dataclass(frozen=True)
class Landing:
    time: int
    leg: int                     # L = 0, R = 1
    beat: int
    second: int                  # longitudinal offset of the second footprint

    def x(self, advance, spacing):
        return self.beat*advance + self.second*spacing


@lru_cache(maxsize=64)
def timeline(pattern):
    """Last and next placement of each leg at every node. Include adjacent beats."""
    events = [e for beat in range(-2, 4) for e in pattern.events(beat)]
    out = []
    for j in range(2*pattern.n):
        legs = []
        for i in (0, 1):
            prior = max((e for e in events if e.leg == i and e.time <= j), key=lambda e: e.time)
            nxt = min((e for e in events if e.leg == i and e.time > j), key=lambda e: e.time)
            if prior.time+pattern.m >= nxt.time:
                raise ValueError("a leg must swing between consecutive placements")
            legs.append((prior, nxt))
        out.append(tuple(legs))
    return tuple(out)


def allowed(pattern, age):
    if age > pattern.m:
        return ()
    if age < .15*pattern.m:
        return (0, 1) if pattern.strike == "heel" else (4,)
    return (4,) if age > .72*pattern.m else (0, 1, 2, 3, 4)


@dataclass(frozen=True)
class Run:
    pattern: Pattern
    speed: float
    gravity: float = MOON_SURFACE_GRAVITY
    grip: float = .8
    drag: float = 0.
    fixed_s: float = 0.

    def __post_init__(self):
        if min(self.speed, self.gravity, self.grip) <= 0 or min(self.drag, self.fixed_s) < 0:
            raise ValueError(self)

    @property
    def n(self):
        return self.pattern.n

    @property
    def m(self):
        return self.pattern.m

    side = False

    def placement(self, j, leg, result):
        e, _ = timeline(self.pattern)[j][leg]
        return (allowed(self.pattern, j-e.time),
                [e.x(result["step"]*self.speed, result["spacing"]), (1-2*leg)*result["b"], 0.])
