"""One repeating beat with an arbitrary pair of timed footprints.

Use the same segment equations, torque limits, normalized rates and smoother
objective as the rolling step in the first locomotion study. The second beat
either exchanges left and right or repeats with the same leading leg.
"""
from functools import lru_cache
import math

import casadi as ca
import numpy as np

from ..dynamics import BODY, MASS, NQ, PARTS, equations
from ..stride import RATES, SIGN, SWAP, mirror
from .pattern import allowed, timeline


def initial(run, seed):
    """Flat-foot inverse kinematics as a start for the dynamic solve."""
    p = run.pattern
    t = run.fixed_s or seed
    advance = run.speed*t
    distance = max(.09, min(.6, p.delay/p.n*advance)) if p.paired else 0.
    h = .765
    thigh = -PARTS["L_shank"]["offset"][2]
    shank = -PARTS["L_foot"]["offset"][2]
    ankle = PARTS["L_foot"]["origin"][2]
    guess = []
    for j, legs in enumerate(timeline(p)[:p.n]):
        x = (j-p.m/2)/p.n*advance
        q = [x, 0., h, .08, 0., 0., 0.]
        for prior, nxt in legs:
            u = max(0., (j-prior.time-p.m)/(nxt.time-prior.time-p.m))
            dx = (prior.x(advance, distance)-x
                  + (nxt.x(advance, distance)-prior.x(advance, distance))*u*u*(3-2*u))
            z = h-ankle-.05*math.sin(math.pi*u)**2
            k = math.acos(np.clip((dx**2+z**2-thigh**2-shank**2)/(2*thigh*shank), -.96, .995))
            q.extend([0., -math.atan2(dx, z)-math.atan2(shank*math.sin(k), thigh+shank*math.cos(k)), k, 0.])
        guess.append(q)
    return t, distance, np.array(guess).T


def constrain_pose(opt, q, u, dt, knee_gap):
    """Common angular, rate and clearance limits at all nodes of the beat."""
    def within(lo, field, hi):
        opt.subject_to(opt.bounded(lo, ca.vec(field), hi))

    within(.42, q[2, :], 1.16)
    within(-.17, q[3, :], .53)
    within(-.31, q[4, :], .31)
    within(-1.3, q[5:7, :], .9)
    opt.subject_to(knee_gap >= .119)
    for leg in (7, 11):
        a, thigh, k, f = ca.vertsplit(q[leg:leg+4, :])
        within(-.345, a, .345)
        within(-2., thigh-q[3, :], .52)
        within(.015, k, 2.4)
        within(-.436, f-thigh-k, 1.48)
        within(-.35, f, .8)
    speed = (u-q)/dt
    within(-1, speed/ca.repmat(ca.DM(RATES), 1, q.shape[1]), 1)


@lru_cache(maxsize=1)
def problem(p, fixed):
    n = p.n
    opt = ca.Opti()
    v, g, mu, drag = [opt.parameter() for _ in range(4)]
    period = opt.parameter() if fixed else opt.variable()
    width = opt.variable()
    spacing = opt.variable() if p.paired else ca.DM(0.)
    if not fixed:
        opt.subject_to(opt.bounded(.18, period, 1.2))
    opt.subject_to(opt.bounded(.055, width, .19))
    dt, advance = period/n, v*period
    if p.paired:
        # Every new footprint advances, even when the leg repeats after flight.
        opt.subject_to(opt.bounded(.06, spacing, advance-.06))
    q = opt.variable(NQ, n)
    shift = ca.vertcat(advance, ca.DM.zeros(NQ-1))
    left = mirror(q[:, -1]) if p.mirrored else q[:, -1]
    right = mirror(q[:, 0]) if p.mirrored else q[:, 0]
    prev = ca.horzcat(left-shift, q[:, :-1])
    nxt = ca.horzcat(q[:, 1:], right+shift)
    columns = []
    summed = []
    for j, legs in enumerate(timeline(p)[:n]):
        pair = []
        for prior, _ in legs:
            points = allowed(p, j-prior.time)
            forces = []
            for i in range(5):
                if i in points:
                    f = opt.variable(3)
                    opt.set_initial(f, [0., 0., n/p.m/len(points)/(2 if p.paired or p.family == "hop" else 1)])
                    opt.subject_to(opt.bounded(-mu*f[2], f[0]+f[1], mu*f[2]))
                    opt.subject_to(opt.bounded(-mu*f[2], f[0]-f[1], mu*f[2]))
                else:
                    f = ca.DM.zeros(3)
                forces.append(f)
            column = ca.horzcat(*forces)
            columns.append(column)
            total = ca.sum2(column)
            # Keep the two contacts distinct. A zero-load touch is not a step.
            if points and p.family != "walk":
                opt.subject_to(total[2] >= .05)
            pair.append(total)
        if p.family == "walk":
            opt.subject_to(pair[0][2]+pair[1][2] >= .05)
        summed.append(ca.vertcat(*pair))

    loads, feet = ca.horzcat(*columns), ca.horzcat(*summed)
    eq, _ = equations()
    residual, ratios, xyz, _, _, knees = eq.map(n)(prev, q, nxt, dt, g, drag, loads*MASS*g)
    opt.subject_to(ca.vec(residual)/(MASS*g) == 0)
    opt.subject_to(opt.bounded(-1, ca.vec(ratios), 1))
    constrain_pose(opt, q, nxt, dt, knees)
    opt.subject_to(xyz[1, 0::10]-xyz[1, 5::10] >= .072)
    for j, legs in enumerate(timeline(p)[:n]):
        for i, (prior, following) in enumerate(legs):
            age = j-prior.time
            points = allowed(p, age)
            start = 10*j+5*i
            if not points:
                phase = (age-p.m)/(following.time-prior.time-p.m)
                opt.subject_to(xyz[2, start:start+5] >= .035*math.sin(math.pi*phase)**2)
                continue
            f = q[10+4*i, j]
            if len(points) == 5:
                opt.subject_to(f == 0)
            elif len(points) == 2:
                opt.subject_to(f <= 0)
            else:
                opt.subject_to(f >= 0)
            key = ("L", "R")[i]+("_toe" if points[0] == 4 else "_heel_m")
            pt = BODY["contacts"][key]
            local = np.array(pt["pos"])+PARTS[pt["segment"]]["origin"]
            local[1] -= PARTS[("L", "R")[i]+"_thigh"]["origin"][1]
            anchor = ca.vertcat(prior.x(advance, spacing), (1-2*i)*width, 0)
            opt.subject_to(xyz[:, start+points[0]] == anchor+local)

    # A fixed-lead cycle repeats as is. Reflect the last force only for a
    # cycle that exchanges legs, including at the end of the long flight.
    seam = feet[:, -1]
    if p.mirrored:
        seam = ca.vertcat(seam[3:], seam[:3])*ca.DM([1, -1, 1]*2)
    rate = (feet-ca.horzcat(seam, feet[:, :-1]))/dt
    acc = (prev+nxt-2*q)[3:, :]/dt**2
    rates = (nxt-q)[3:, :]/dt/ca.repmat(ca.DM(RATES[3:]), 1, n)
    parts = ca.vertcat(ca.sumsqr(ratios), .015*ca.sumsqr(rates), .004*ca.sumsqr(loads),
                       1.e-5*ca.sumsqr(rate), 2.e-7*ca.sumsqr(acc))/(n*v)
    opt.minimize(ca.sum1(parts))
    opt.solver("ipopt", {"print_time": False},
               {"print_level": 0, "sb": "yes", "max_iter": 135, "tol": 2e-6,
                "acceptable_tol": 1e-5, "bound_relax_factor": 0., "mu_strategy": "adaptive"})
    return opt, (v, g, mu, drag), period, width, spacing, q, loads, parts


def solve(run, seed=.6, start=None):
    p = run.pattern
    opt, parameters, period, width, spacing, poses, forces, parts = problem(p, bool(run.fixed_s))
    for parameter, value in zip(parameters, (run.speed, run.gravity, run.grip, run.drag)):
        opt.set_value(parameter, value)
    t, distance, guess = initial(run, seed)
    b = .082
    if start is not None:
        t, distance, b = start["step"], start["spacing"], start["b"]
        guess = start["q"][:p.n].T
    if run.fixed_s:
        opt.set_value(period, run.fixed_s)
    else:
        opt.set_initial(period, t)
    opt.set_initial(poses, guess)
    if p.paired:
        opt.set_initial(spacing, distance)
    opt.set_initial(width, b)
    try:
        sol = opt.solve()
    except RuntimeError:
        if opt.return_status() in ("Infeasible_Problem_Detected", "Maximum_Iterations_Exceeded",
                                   "Search_Direction_Becomes_Too_Small", "Restoration_Failed"):
            return {"status": opt.return_status()}
        raise
    t = float(sol.value(period))
    q = sol.value(poses).T
    f = sol.value(forces).T.reshape(p.n, 10, 3)*MASS*run.gravity
    q = np.vstack((q, q[:, SWAP]*SIGN if p.mirrored else q))
    q[p.n:, 0] += run.speed*t
    f = np.concatenate((f, np.roll(f, 5, axis=1)*[1, -1, 1] if p.mirrored else f))
    return dict(step=t, b=float(sol.value(width)), spacing=float(sol.value(spacing)) if p.paired else 0.,
                score=float(sol.value(opt.f)), terms=sol.value(parts).ravel(),
                q=q, force=f, status=opt.return_status())
