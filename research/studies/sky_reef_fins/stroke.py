"""Trial four-bar drive and hinged leaves for a sky-reef paddle. SI units."""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.optimize import brentq


@dataclass(frozen=True)
class Paddle:
    area: float
    wet: float
    extra_air: float
    gravity: float
    radius: float  # half the one-way travel
    q: float       # half air density times broadside drag coefficient
    arm: float
    chord: float
    stop: float
    fixed: float
    switch: float

    def __post_init__(self):
        if not all(math.isfinite(x) and x > 0 for x in vars(self).values()):
            raise ValueError('positive finite paddle inputs required')
        if self.arm <= self.radius or self.stop >= math.pi/2 or self.switch >= .5 or self.fixed >= 1:
            raise ValueError('infeasible linkage, stop or switch')


def guided(p, phase, omega):
    """A smooth mechanical linkage opens the leaves near each travel reversal."""
    scale = math.sin(math.pi*p.switch)
    z = np.clip(np.cos(phase)/scale, -1, 1)
    dz, ddz = -omega*np.sin(phase)/scale, -omega**2*np.cos(phase)/scale
    shape = .5+z*(15-10*z*z+3*z**4)/16
    first, second = 15/16*(1-z*z)**2, -15/4*z*(1-z*z)
    return p.stop*shape, p.stop*first*dz, p.stop*(second*dz**2+first*ddz)


def stroke(p, period, flow, samples=1440):
    """Resolve forces on translating and rotating parts throughout a guided stroke.

    Positive x is forward. Height y is measured down from the bearing.
    Mirror neighbouring leaves to cancel lateral forces.
    """
    if not math.isfinite(period) or period <= 0 or not math.isfinite(flow) or flow < 0 or samples < 12:
        raise ValueError('invalid period, forward flow or resolution')
    phase = np.arange(samples)*math.tau/samples
    omega = math.tau/period
    x = p.radius*np.sin(phase)
    v = p.radius*omega*np.cos(phase)
    a = -omega**2*x
    y = np.sqrt(p.arm**2-x*x)
    vy = -x*v/y
    ay = -(v*v+x*a+vy*vy)/y
    angle, rate, accel = guided(p, phase, omega)
    cs = np.cos(angle)
    u = flow+v
    force = -p.q*p.area*p.fixed*u*abs(u)
    torque = np.zeros(samples)
    loss = p.q*p.area*p.fixed*abs(u)**3
    # Integrate the normal speed across each leaf, including its rotation.
    nodes, weights = np.polynomial.legendre.leggauss(8)
    for point, wt in zip(nodes, weights):
        s = (1+point)*p.chord/2
        vn = u*cs-s*rate
        d = .5*wt*p.q*p.area*(1-p.fixed)*vn*abs(vn)
        force -= d*cs
        torque += d*s
        loss += d*vn
    # Centre of each rotating leaf at x - (chord / 2) sin(angle).
    mass = p.wet*(1-p.fixed)
    coupling = mass*p.chord/2
    inertia = mass*p.chord**2/3
    cam = inertia*accel-coupling*a*cs-torque
    recoil = coupling*(accel*cs-rate**2*np.sin(angle))
    return dict(v=v, a=a, x=x, y=y, angle=angle, rate=rate, force=force, cam=cam,
                actuator_x=p.wet*a-recoil-force, actuator_y=p.wet*(ay-p.gravity),
                loss=loss, up_speed=-vy, air_torque=torque)


def period_for(p, flow, required, samples=1440):
    """Find the period at which the guided blade supplies required mean thrust."""
    if not math.isfinite(required) or required <= 0:
        raise ValueError('invalid thrust')
    def residual(t):
        return float(stroke(p, t, flow, samples)['force'].mean())-required
    return brentq(residual, .1, 300., xtol=1e-11)


def work(p, history, flow, extra, cfg):
    """Positive work with separate motors and with reversible common transmission."""
    h = history
    vx, vy = h['v'], -h['up_speed']
    fx, fy = h['actuator_x']+extra*h['a'], h['actuator_y']
    torque = fx*h['y']-fy*h['x']
    speed = vx/h['y']
    arm_power = torque*speed
    valve_power = h['cam']*h['rate']
    total = arm_power+valve_power
    signed = float(total.mean())
    balance = signed-float((h['force']*flow+h['loss']).mean())
    # The two pulling muscles act on opposite sides of the bearing.
    r = cfg['lever_m']
    travel = 2*r*math.asin(p.radius/p.arm)
    length = travel/cfg['shortening_fraction']
    forward = max(0., float(torque.max()))/r
    reverse = max(0., -float(torque.min()))/r
    cross = (forward+reverse)/cfg['working_stress_pa']
    useful = np.maximum(arm_power, 0)+np.maximum(valve_power, 0)
    hydraulic_area = max(forward, reverse)/cfg['hydraulic_pressure_pa']
    return dict(bearing_peak_nm=max(forward, reverse)*r,
                tendon_peak_n=max(forward, reverse), tendon_section_mm2=1e6*max(forward, reverse)/cfg['tendon_allowable_pa'],
                tendon_travel_m=travel, fibre_length_m=length, peak_strain_per_s=float(abs(speed).max())*r/length,
                moving_muscle_pair_kg=cross*cfg['tissue_density_kg_m3']*length,
                cylinder_stroke_l=1000*hydraulic_area*travel,
                peak_l_s=1000*hydraulic_area*r*float(abs(speed).max()),
                signed_w=signed, separate_positive_w=float(useful.mean()),
                peak_positive_w=float(useful.max()), linked_positive_w=float(np.maximum(total, 0).mean()),
                air_work_residual_w=balance, peak_valve_torque_nm=float(abs(h['cam']).max()),
                positive_valve_w=float(np.maximum(valve_power, 0).mean()))


def passive(p, period, flow, fraction, cycles=4, samples=1440, open_at_start=False, adhesion=0.):
    """Pressure-driven leaves on a prescribed stroke. Reflect no energy at stops.

    Integrate one vertical hinge, with torques per m² of movable face. The
    translating frame supplies an inertial moment. A counterbalanced frame is
    NOT assumed. Use the last cycle after starting at either hard stop.
    """
    if not 0 < fraction <= 1 or period <= 0 or cycles < 2 or samples < 60 or adhesion < 0:
        raise ValueError('invalid free leaf trial')
    dt = period/samples
    omega = math.tau/period
    b = p.chord
    mass = fraction*p.wet/p.area
    inertia = mass*b*b/3
    lever = mass*b/2
    half = b/2
    s1, s2 = half*(1-1/math.sqrt(3)), half*(1+1/math.sqrt(3))

    def evaluate(t, angle, rate):
        cs = math.cos(angle)
        u = flow+p.radius*omega*math.cos(t)
        a = -p.radius*omega*omega*math.sin(t)
        u1, u2 = u*cs-s1*rate, u*cs-s2*rate
        f1, f2 = p.q*.5*u1*abs(u1), p.q*.5*u2*abs(u2)
        push = -p.area*(p.q*p.fixed*u*abs(u)+(1-p.fixed)*(f1+f2)*cs)
        torque = s1*f1+s2*f2+lever*a*cs
        # A breakaway threshold acts only at rest against a stop. The
        # contact line lies at the free edge. It exerts no sliding torque.
        if not rate and ((angle == 0 and torque <= adhesion)
                         or (angle == p.stop and torque >= -adhesion)):
            torque = 0.
        return torque/inertia, push

    angle, rate = (p.stop if open_at_start else 0.), 0.
    means = []
    for _ in range(cycles):
        summed = peak = loss = 0.
        high, low = 0., p.stop
        for i in range(samples):
            phase = math.tau*i/samples
            acc, thrust = evaluate(phase, angle, rate)
            summed += thrust
            high, low = max(high, angle), min(low, angle)
            trial = angle+dt*(rate+.5*dt*acc)
            if trial <= 0 or trial >= p.stop:
                stop = 0. if trial <= 0 else p.stop
                # Estimate the velocity at impact, before applying the stop.
                square = max(0., rate*rate+2*acc*(stop-angle))
                loss += .5*inertia*square
                peak = max(peak, math.sqrt(square)*b)
                angle, rate = stop, 0.
            else:
                acc2, _ = evaluate(phase+omega*dt, trial, rate+dt*acc)
                rate += .5*dt*(acc+acc2)
                angle = trial
        means.append(summed/samples)
    return dict(mean_forward_n=means[-1], last_change_n=means[-1]-means[-2],
                low_deg=math.degrees(low), high_deg=math.degrees(high),
                peak_contact_m_s=peak, stop_loss_j=p.area*(1-p.fixed)*loss)


def release(p, period, flow, fraction=1., samples=1440):
    """Maximum torque at each stop expressed as force per metre of free edge."""
    phase = np.arange(samples)*math.tau/samples
    omega = math.tau/period
    a = -omega**2*p.radius*np.sin(phase)
    u = flow+omega*p.radius*np.cos(phase)

    def line_load(angle):
        normal = u*math.cos(angle)
        return .5*p.chord*(p.q*normal*abs(normal)+
                           fraction*p.wet/p.area*a*math.cos(angle))
    return dict(open_n_m=float(line_load(0.).max()), close_n_m=float(-line_load(p.stop).min()))


def shaft_sharing(p, history, extra):
    """Positive work if a reversible transmission joins three staggered drives."""
    h = history
    power = ((h['actuator_x']+extra*h['a'])*h['v']-h['up_speed']*h['actuator_y']+
             h['cam']*h['rate'])
    if len(power) % 3:
        raise ValueError('need three equal phase bins')
    combined = sum(np.roll(power, i*len(power)//3) for i in range(3))
    return float(np.maximum(combined, 0).mean()/3)


def resistance_limit(p, period, u, samples):
    """Mean thrust from a blocked blade at the corresponding full stroke."""
    v = u+p.radius*math.tau/period*np.cos(np.arange(samples)*math.tau/samples)
    return float(-p.q*p.area*np.mean(v*abs(v)))
