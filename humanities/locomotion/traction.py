"""Intermediate lunar speed, lower grip and a finer check of game timing."""
from shared.constants import LEGACY_MOON_GRAVITY
from .study import MOON
from .stride import Trial


def additional():
    for grip in (.8, .5):
        for v in (1.42, 1.7, 2.):
            if grip != .8 or v == 1.7:
                yield Trial("free", v, MOON, grip=grip, n=40, stance=1.2)
    for n in (42, 70):
        for v in ((1.2, 2., 4.5) if n == 42 else (2., 4.5)):
            yield Trial("lope", v, MOON, n=n, stance=2/7, step=.2+2*(.1/LEGACY_MOON_GRAVITY)**.5)
