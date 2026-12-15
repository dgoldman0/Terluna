"""Search for periodic strides with prescribed or competing contact schedules."""
from dataclasses import dataclass
from functools import lru_cache
import math

import casadi as ca
import numpy as np

from .dynamics import MASS, NQ, equations

FAMILIES = ("walk", "crouch", "shuffle", "lean", "roll", "lope", "free", "flat", "bend")
# A mirrored stride swaps the legs and shoulders, reversing lateral translation,
# lumbar yaw and abduction. Only forward travel has this symmetry.
SWAP = [0, 1, 2, 3, 4, 6, 5, 11, 12, 13, 14, 7, 8, 9, 10]
SIGN = np.array([1, -1, 1, 1, -1, 1, 1, -1, 1, 1, 1, -1, 1, 1, 1])
RATES = np.array([5, 2, 3, 3, 4, 8, 8] + [6, 10, 13, 10]*2)


@dataclass(frozen=True)
class Trial:
    family: str
    speed: float
    gravity: float
    grip: float = .8
    n: int = 10                 # intervals per step
    stance: float = 1.2         # stance duration / time between successive footfalls
    drag: float = 0.            # N of resistance at the pelvis
    work: float = 0.            # additional positive-work penalty
    step: float = 0.            # zero lets the timing vary

    def __post_init__(self):
        if self.family not in FAMILIES or self.speed <= 0 or self.gravity <= 0 or self.grip <= 0:
            raise ValueError(self)
        if self.n < 6 or not 2 <= self.m <= 2*self.n-2 or self.drag < 0 or self.work < 0:
            raise ValueError(self)
        if self.family == "lope" and self.m >= self.n:
            raise ValueError("a lope needs flight")
        if self.family not in ("lope", "free", "flat") and self.m < self.n:
            raise ValueError("grounded gait needs support")
        if self.family == "shuffle" and self.drag:
            raise ValueError("drag here acts along x")

    @property
    def m(self):
        return round(self.n*self.stance)

    @property
    def side(self):
        return self.family == "shuffle"


def mirror(q):
    return q[SWAP] * SIGN


def contact(family, age, m):
    """Indices of permitted load points on one foot. Empty means swing."""
    if age > m:
        return ()
    roll = family in ("roll", "free", "lope")
    if roll and age < .15*m:
        return (0, 1)
    if roll and age > .72*m:
        return (4,)
    return (0, 1, 2, 3, 4)


def guess(speed, n, m, family, step):
    """Start from approximate flat-foot inverse kinematics, before balance."""
    side = family == "shuffle"
    t = step or min(.65, max(.19, (.30 if side else .56)/speed * min(2.2, n/m)))
    b = .085 + (.5*speed*t if side else 0)
    h = .635 if family in ("crouch", "bend") else .765
    out = []
    for j in range(2*n if side else n):
        x = (j-m/2)/n*speed*t
        q = [0 if side else x, x if side else 0, h, .36 if family == "lean" else 0., 0., 0., 0.]
        for i in range(2):
            age = (j-i*n) % (2*n)
            s = max(0., (age-m)/(2*n-m))
            offset = speed*t*((m/2-age)/n + 2*s*s*(3-2*s))
            z = h-.069555-.05*math.sin(math.pi*s)**2
            dx = 0 if side else offset
            dy = (1-2*i)*(b-.082) + (offset if side else 0)
            z2 = math.hypot(z, dy)
            k = math.acos(np.clip((dx*dx+z2*z2-.348323**2-.410629**2)/(2*.348323*.410629), -.96, .995))
            q.extend([math.atan2(dy, z), -math.atan2(dx, z2)-.54*k, k, 0.])
        out.append(q)
    return t, b, np.array(out)


@lru_cache(maxsize=4)
def program(family, n, m, fixed):
    """Build a sparse nonlinear program once for a family and contact mesh."""
    side = family == "shuffle"
    count = 2*n if side else n
    opt = ca.Opti()
    v, g, mu, drag, weight, specified = [opt.parameter() for _ in range(6)]
    T = opt.variable()
    b = opt.variable()
    dt = T/n
    step = ca.vertcat(0, v*T, 0) if side else ca.vertcat(v*T, 0, 0)
    shift = ca.vertcat(step, ca.DM.zeros(NQ-3))
    if fixed:
        opt.subject_to(T == specified)
    else:
        opt.subject_to(opt.bounded(.18, T, .90))
    opt.subject_to(opt.bounded(.055, b-(v*T/2 if side else 0), .19))
    poses = opt.variable(NQ, count)
    before = poses[:, -1]-2*shift if side else mirror(poses[:, -1])-shift
    after = poses[:, 0]+2*shift if side else mirror(poses[:, 0])+shift
    all_q = ca.horzcat(before, poses, after)
    eq, _ = equations()
    loads, initial, costs, centres = [], [], [], []
    for j in range(count):
        p, q, u = [all_q[:, j+i] for i in range(3)]
        # Ground reaction in units of body weight.
        columns, modes = [], []
        for i in range(2):
            age = (j-i*n) % (2*n)
            allowed = contact(family, age, m)
            modes.append((age, allowed))
            for pt in range(5):
                if pt not in allowed:
                    columns.append(ca.DM.zeros(3, 1))
                    continue
                f = opt.variable(3)
                initial.append((f, [0., 0., n/m/len(allowed)]))
                # The diamond lies inside the circular Coulomb cone.
                opt.subject_to(opt.bounded(-mu*f[2], f[0]+f[1], mu*f[2]))
                opt.subject_to(opt.bounded(-mu*f[2], f[0]-f[1], mu*f[2]))
                columns.append(f)
        load = ca.horzcat(*columns)
        loads.append(load)
        residual, ratios, points, com, watts, knee_gap = eq(p, q, u, dt, g, drag, load*MASS*g)
        opt.subject_to(residual/(MASS*g) == 0)
        opt.subject_to(opt.bounded(-1, ratios, 1))
        opt.subject_to(knee_gap >= .119)
        centres.append(com)
        total = ca.sum2(load[2, :])
        if m >= n:
            opt.subject_to(total >= .05)
        for i, (age, allowed) in enumerate(modes):
            a, thigh, k, f = ca.vertsplit(q[7+i*4:11+i*4])
            foot = points[:, 5*i:5*i+5]
            if allowed:
                anchor = (j-age)*step/n + ca.vertcat(0, (1-2*i)*b, 0)
                if len(allowed) == 5:
                    opt.subject_to(f == 0)
                elif len(allowed) == 2:
                    opt.subject_to(f <= (-.09 if family == "roll" and age == 0 else 0.))
                else:
                    opt.subject_to(f >= (.21 if family == "roll" and age == m else 0.))
                # Holding one point and the sole orientation fixes the others.
                # The two heel points share a transverse pivot.
                pt = allowed[0]
                dx, dy = ((.170, -.010*(1-2*i)) if pt == 4 else (-.04, -.018*(1-2*i)))
                opt.subject_to(foot[:, pt] == anchor+ca.vertcat(dx, dy, 0))
                if family == "walk":
                    opt.subject_to(k <= np.radians(40))
                if family in ("crouch", "bend"):
                    opt.subject_to(k >= np.radians(65 if family == "crouch" else 45))
            else:
                clearance = .035*math.sin(math.pi*(age-m)/(2*n-m))**2
                opt.subject_to(foot[2, :] >= clearance)
            opt.subject_to(opt.bounded(-.345, a, .345))
            opt.subject_to(opt.bounded(-2.0, thigh-q[3], .52))
            opt.subject_to(opt.bounded(.015, k, 2.4))
            opt.subject_to(opt.bounded(-.436, f-thigh-k, 1.48))
            opt.subject_to(opt.bounded(-.65, f, 1.1))
        opt.subject_to(points[1, 0]-points[1, 5] >= .072)
        opt.subject_to(opt.bounded(.42, q[2], 1.16))
        opt.subject_to(opt.bounded(-.31, q[4], .31))
        opt.subject_to(opt.bounded(-1.3, q[5:7], .9))
        if family == "lean":
            opt.subject_to(opt.bounded(math.radians(20), q[3], math.radians(30)))
        elif family in ("free", "lope", "flat"):
            opt.subject_to(opt.bounded(-.17, q[3], .53))
        else:
            opt.subject_to(opt.bounded(-.1, q[3], .14))
        vel = (u-q)/dt
        opt.subject_to(opt.bounded(-RATES, vel, RATES))
        # Per metre, with small rate and individual point-load regularizers.
        positive = ca.sum1(.5*(watts+ca.sqrt(watts**2+.01)))
        costs.append(ca.sumsqr(ratios) + .015*ca.sumsqr(vel[3:]/RATES[3:])
                     + .004*ca.sumsqr(load) + weight*positive/MASS)
    z = ca.horzcat(*centres)[2, :]
    if family in ("crouch", "bend"):
        opt.subject_to(opt.bounded(-.005, z-ca.sum2(z)/count, .005))
    opt.minimize(sum(costs)/count/v)
    opt.solver("ipopt", {"print_time": False},
               {"print_level": 0, "sb": "yes", "max_iter": 100, "tol": 2e-6,
                "acceptable_tol": 1e-5, "bound_relax_factor": 0., "mu_strategy": "adaptive"})
    return opt, (v, g, mu, drag, weight, specified), T, b, poses, ca.horzcat(*loads), initial


def solve(trial, start=None):
    a = trial
    opt, params, T, b, poses, loads, initial = program(a.family, a.n, a.m, bool(a.step))
    for parameter, value in zip(params, (a.speed, a.gravity, a.grip, a.drag, a.work, a.step)):
        opt.set_value(parameter, value)
    t0, b0, q0 = guess(a.speed, a.n, a.m, a.family, a.step)
    if start is not None:
        t0, b0, q0 = start["step"], start["b"], start["q"][:len(q0)]
    opt.set_initial(T, t0)
    opt.set_initial(b, b0)
    opt.set_initial(poses, q0.T)
    for f, val in initial:
        opt.set_initial(f, val)
    try:
        s = opt.solve()
    except RuntimeError:
        if opt.return_status() in ("Infeasible_Problem_Detected", "Maximum_Iterations_Exceeded",
                                   "Search_Direction_Becomes_Too_Small", "Restoration_Failed"):
            return {"status": opt.return_status()}
        raise
    t = float(s.value(T))
    q = s.value(poses).T
    force = s.value(loads).T.reshape(len(q), 10, 3) * MASS*a.gravity
    if not a.side:
        q = np.vstack((q, q[:, SWAP]*SIGN))
        q[a.n:, 0] += a.speed*t
        force = np.concatenate((force, np.roll(force, 5, axis=1)*[1, -1, 1]))
    return dict(step=t, b=float(s.value(b)), score=float(s.value(opt.f)),
                q=q, force=force, status=opt.return_status())
