"""Sensitivity to more gradual contact loading, foot rotation and joint acceleration."""
import casadi as ca
import numpy as np

from .stride import Trial, mirror, program, solve
from .study import MOON


def refined_cases():
    for n in (10, 20, 30):
        for stance in (1.2, .5):
            for v in (1.42, 2.):
                yield Trial("free", v, MOON, n=n, stance=stance)
    for stance in (1.2, .5):
        for v in (.85, 1.2, 1.7):
            yield Trial("free", v, MOON, n=20, stance=stance)
    for family in ("walk", "lean", "bend", "crouch", "shuffle"):
        for v in (.85, 1.42):
            yield Trial(family, v, MOON, n=10)
    for v in (1.2, 2., 4.5):
        yield Trial("lope", v, MOON, n=14, stance=4/14, step=.2+2*(.1/1.62)**.5)


def regularize(a):
    """Add a second objective to a fresh program, keeping the periodic seam."""
    opt, params, t, _, q, loads, _ = program(a.family, a.n, a.m, bool(a.step))
    speed = params[0]
    count = q.shape[1]
    dt = t/a.n
    forces = [ca.vertcat(*[ca.sum2(loads[:, j*10+i:j*10+i+5]) for i in (0, 5)])
              for j in range(count)]
    start = forces[-1]
    if not a.side:
        start = ca.vertcat(start[3:], start[:3])*ca.DM([1, -1, 1]*2)
    rate = ca.horzcat(*forces)-ca.horzcat(start, *forces[:-1])
    first = q[:, -1] if a.side else mirror(q[:, -1])
    last = q[:, 0] if a.side else mirror(q[:, 0])
    acc = (ca.horzcat(first, q[:, :-1])+ca.horzcat(q[:, 1:], last)-2*q)[3:, :]/dt**2
    opt.subject_to(opt.bounded(-.35, q[10, :], .8))
    opt.subject_to(opt.bounded(-.35, q[14, :], .8))
    opt.minimize(opt.f+(1.e-5*ca.sumsqr(rate/dt)+2.e-7*ca.sumsqr(acc))/count/speed)


def group(a):
    return a.family, a.n, a.m, bool(a.step)


def solve_group(trials):
    """Reuse the same graph at several speeds, without changing the base sweep."""
    trials = list(trials)
    if not trials or len({group(a) for a in trials}) != 1:
        raise ValueError("one contact mesh per group")
    program.cache_clear()
    try:
        regularize(trials[0])
        return [solve(a) for a in trials]
    finally:
        program.cache_clear()
