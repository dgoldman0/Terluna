"""Compare single and simultaneous landings with shorter stance times."""
from .pattern import Pattern, Run
from .study import cases


def short_contacts():
    for n in (40, 60):
        for family in ("lope", "hop"):
            yield "brief", Run(Pattern(family, n=n, support=.3), 2.)
    for family in ("lope", "hop"):
        yield "airtime_fine", Run(Pattern(family, n=60, support=.4), 2.)


def trials():
    yield from cases()
    yield from short_contacts()
