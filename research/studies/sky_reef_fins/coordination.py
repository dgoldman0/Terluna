"""Rhythms within one module, forces across many and slow changes of course.

Drivers and neighbours are abstract oscillators. Model times are in nominal
cycles within the delay solver and seconds at its interface.
"""
from __future__ import annotations

import math
import numpy as np


def positions(diameter, sites, count):
    """Lateral coordinates for the two halves of the advancing bank."""
    if count % 2 or not 0 < count < sites or diameter <= 0:
        raise ValueError('invalid advancing bank')
    y = diameter/2*np.sin(math.tau*np.arange(1, count//2+1)/sites)
    return np.r_[-y[::-1], y]


def combine(load, y, offsets):
    """Exact periodic shifts by sample, summed with their signed moment arms."""
    n = len(load)
    if len(y) != len(offsets) or n < 2:
        raise ValueError('invalid bank or load trace')
    shifts = np.rint(n*np.asarray(offsets)/math.tau).astype(int) % n
    counts = np.bincount(shifts, minlength=n)
    arms = np.bincount(shifts, weights=y, minlength=n)
    spec = np.fft.rfft(load)
    return tuple(np.fft.irfft(spec*np.fft.rfft(weights), n=n) for weights in (counts, arms))


def ripple(load, y, groups, error_deg, control):
    """Common nominal cadence, independent starts between local phase groups."""
    if len(y) % groups:
        raise ValueError('incomplete group')
    gen = np.random.default_rng(control['seed'])
    results = []
    direction = control['command_turn_fraction']*load.mean()*y[y > 0].sum()
    for _ in range(control['trials']):
        start = gen.uniform(0, math.tau, len(y)//groups)
        angles = np.repeat(start, groups)+math.tau*(np.arange(len(y)) % groups)/groups
        angles += gen.normal(0., math.radians(error_deg), len(y))
        f, m = combine(load, y, angles)
        results.append([f.std()/f.mean(), m.std()/direction, f.min()/f.mean()])
    r = np.asarray(results)
    return dict(group_size=groups, error_deg=error_deg, rms_fraction_median=float(np.median(r[:, 0])),
                rms_fraction_p90=float(np.quantile(r[:, 0], .9)),
                moment_rms_over_command_median=float(np.median(r[:, 1])),
                trials_with_reversal=int((r[:, 2] < 0).sum()))


def oscillators(period, delay, cfg, gain, steps=120, disturb=True, returned=False, end_to_end=False, bias=0.):
    """Three identical links per triangle, no external clock or assigned phases.

    Positive gain inhibits simultaneous firing. Signals arrive with a physical
    delay. Use a constant free-running history before the links turn on.
    """
    if period <= 0 or delay < 0 or steps < 12:
        raise ValueError('invalid trial')
    gen = np.random.default_rng(cfg['seed'])
    size = (cfg['trials'], 3)
    spread = cfg['free_rate_half_width']
    natural = math.tau*gen.uniform(1-spread, 1+spread, size)+bias
    start = gen.uniform(0, math.tau, size)
    n = steps*cfg['cycles']
    kick = cfg['kick_cycle']*steps
    if not steps < kick < n-steps:
        raise ValueError('kick needs time either side')
    past = steps*delay/period
    trace = np.empty((n+1, *size))
    trace[0] = start

    def tap(index):
        return trace[index] if index >= 0 else start+(index/steps)*natural

    def signal(i, time):
        lag = math.ceil(time)
        frac = lag-time
        if frac:
            return (1-frac)*tap(i-lag)+frac*tap(i-lag+1)
        return tap(i-lag)
    def rate(i, theta, shift):
        def delayed(time):
            if time < shift:
                return trace[i]+(theta-trace[i])*(1-time/shift)
            return signal(i, time-shift)
        return feedback(theta, delayed)

    def feedback(theta, delayed):
        msg = delayed(past)
        # Each controller reads its two peers. In a line the outer pair
        # experiences twice the transmission time of the nearer pair.
        left, right = msg[:, [1, 2, 0]], msg[:, [2, 0, 1]]
        if end_to_end:
            distant = delayed(2*past)
            left[:, 2], right[:, 0] = distant[:, 0], distant[:, 2]
        coupling = np.sin(theta-left)+np.sin(theta-right)
        return natural+gain*coupling

    for i in range(n):
        if disturb and i == kick:
            trace[i, :, 0] += math.pi
        theta = trace[i]
        mid = theta+rate(i, theta, 0.)/(2*steps)
        trace[i+1] = theta+rate(i, mid, .5)/steps
    if returned:
        return trace

    def stats(section):
        ordered = np.sort(trace[section] % math.tau, axis=-1)
        gaps = np.diff(ordered, axis=-1, append=ordered[:, :, :1]+math.tau)
        return np.max(abs(np.rad2deg(gaps)-120), axis=-1)

    before = stats(slice(kick-steps, kick))
    after = stats(slice(n-steps+1, n+1))
    window = cfg['gap_tolerance_deg']
    prev = (before <= window).all(axis=0)
    now = (after <= window).all(axis=0)
    actual = (trace[n]-trace[n-steps])/math.tau
    good_rate = (abs(actual-1) <= cfg['rate_tolerance']).all(axis=1)
    return dict(delay_s=delay, delay_cycles=delay/period, gain=gain, bias=bias, line=end_to_end,
                settled_before=int(prev.sum()), settled_after=int(now.sum()),
                both=int((prev & now).sum()), spaced_and_on_rate_after=int((good_rate & now).sum()), median_worst_gap_error_deg=float(np.median(after.max(axis=0))),
                median_rate_ratio=float(np.median(actual)),
                rate_ratio_range=[float(actual.min()), float(actual.max())])


def latency(cfg, diameter, sites, period, stroke_fraction):
    """Transmission only. All decision, muscle and relay times would add."""
    pitch = math.pi*diameter/sites
    return {name: dict(speed_m_s=speed, neighbour_s=pitch/speed,
                       rim_to_opposite_s=math.pi*diameter/(2*speed),
                       direct_to_opposite_s=diameter/speed,
                       one_cut_worst_s=(sites-1)*pitch/speed,
                       same_phase_path_skew_m=speed*period*cfg['gap_tolerance_deg']/360,
                       switch_path_m=speed*period*stroke_fraction,
                       local_times_s=[x/speed for x in cfg['local_patches_m']])
            for name, speed in cfg['signal_m_s'].items()}


def routes(period, pitch, cfg, steps):
    """Compare short links in a compact triad with controllers at the fins."""
    speeds = cfg['signal_m_s']
    gain = cfg['gain']
    delay = cfg['local_patches_m'][0]/speeds['epithelium_order']
    bias = gain*math.sin(math.tau*delay/period)
    cases = {'uncoupled': (0., 0., False, 0.),
             'attract': (0., -gain, False, 0.),
             'local_limit': (0., gain, False, 0.),
             'compact': (delay, gain, False, 0.),
             'compact_trimmed': (delay, gain, False, bias),
             'longer': (cfg['local_patches_m'][1]/speeds['epithelium_order'], gain, False, 0.),
             'slow_patch': (cfg['local_patches_m'][0]/speeds['plant_order'], gain, False, 0.)}
    for name in ('epithelium_order', 'slow_cord_trial', 'giant_fibre_order'):
        cases['line_'+name] = (pitch/speeds[name], gain, True, 0.)
    out = {name: oscillators(period, d, cfg, k, steps, end_to_end=line, bias=b)
           for name, (d, k, line, b) in cases.items()}
    for name in ('compact', 'slow_patch', 'line_slow_cord_trial'):
        original = out[name]
        original['on_rate_when_period_10pc_longer'] = oscillators(
            1.1*period, original['delay_s'], cfg, gain, steps,
            end_to_end=original['line'])['spaced_and_on_rate_after']
    return out


def outage(y, size, missing, normal, boosted, turn_fraction):
    """Disable adjacent groups on one side. Ask the two neighbours for help.

    One extra share at most per surviving group, up to its rate ceiling.
    Assume members of a disabled group fold clear of the flow.
    """
    if size <= 0 or missing < 1 or boosted < normal or normal <= 0:
        raise ValueError('invalid failure or available thrust')
    n = len(y)//2
    first = n+size*((n//size-missing)//2)
    last = first+size*missing
    if first-size < n or last+size > len(y) or n % size:
        raise ValueError('need two surviving neighbours')
    extra = min(boosted-normal, normal*missing/2)
    loads = np.full(len(y), float(normal))
    loads[first:last] = 0.
    turn = normal*turn_fraction*y[n:].sum()
    before = float(np.dot(loads, y))
    loads[first-size:first] += extra
    loads[last:last+size] += extra
    return dict(missing=missing*size, initial_deficit=missing*size/len(y),
                compensation_n_each=extra, residual_deficit=1-float(loads.mean())/normal,
                yaw_before_over_turn=before/turn, yaw_after_over_turn=float(np.dot(loads, y))/turn)


def command(y, diameter, sites, group_size, period, speed, detour=False):
    """A cue at the nose reaches each group at its centre along the rim.

    Once it arrives, change the local mean force linearly over one period.
    Report the time to develop the torque, not the time to rotate the reef.
    """
    half = y[y > 0]
    if speed <= 0 or period <= 0 or len(half) % group_size:
        raise ValueError('invalid propagation or group size')
    distance = np.arange(1, len(half)+1)*math.pi*diameter/sites
    if detour:
        distance = math.pi*diameter-distance
    arrivals = distance.reshape(-1, group_size).mean(axis=1)/speed
    weights = half.reshape(-1, group_size).sum(axis=1)/half.sum()

    def fraction(t):
        return float(weights@np.clip((t-arrivals)/period, 0., 1.))

    lo, hi = 0., float(arrivals.max()+period)
    for _ in range(55):
        mid = (lo+hi)/2
        if fraction(mid) < .9:
            lo = mid
        else:
            hi = mid
    return dict(first_s=float(arrivals.min()), almost_full_s=hi, full_s=float(arrivals.max()+period),
                after_one_cycle=fraction(period))
