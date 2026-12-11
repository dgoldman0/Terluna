"""Which flank should relax? Compare local responses and delayed integration."""
from __future__ import annotations

from dataclasses import dataclass
import math
import numpy as np

from .coordination import positions


@dataclass(frozen=True)
class Ring:
    y: np.ndarray           # resource sample coordinate / radius
    distance: np.ndarray    # arc from sender to receiver, m
    leverage: np.ndarray    # signed share of one flank's moment
    front: np.ndarray       # actively rowing groups
    trim: float             # maximum fraction of mean thrust removed per group


def geometry(ref, count, trim, groups):
    """Three adjacent sites per group. Leave the foremost and aft sites free."""
    sites, d = ref['sites'], ref['diameter_m']
    if groups % 4 or 3*groups+2 != sites or groups*3 != 2*count or not 0 < trim < 1:
        raise ValueError('need two equal banks of triplets and two spare sites')
    a = np.arange(2, sites//2, 3)
    i = np.r_[-a[::-1], a]
    delta = np.abs(i[:, None]-i[None, :])
    arc = math.pi*d/sites*np.minimum(delta, sites-delta)
    y = np.sin(math.tau*i/sites)
    front = abs(i) < sites/4
    arm = positions(d, sites, count).reshape(-1, 3).sum(axis=1)
    weights = np.zeros_like(y)
    weights[front] = arm/arm[arm>0].sum()
    return Ring(y, arc, weights, front, trim)


def score(cfg, water_short, water, light, nutrient=0., hot=0.):
    """Anomalies against a local baseline, weighted by each module's need."""
    lo, hi = cfg['light_water_pair']
    water_weight = np.where(water_short, hi, lo)
    light_weight = np.where(water_short, lo, hi)
    return (water_weight*water + light_weight*light + cfg['food_weight']*nutrient
            - cfg['thermal_penalty']*hot)


def output(ring, cut):
    """Fraction of the earlier steering moment, and fraction of total thrust lost."""
    return cut @ ring.leverage, ring.trim*np.mean(cut[..., ring.front], axis=-1)


def local(ring, q, cfg):
    """A favourable local cue reduces mean effort, with no long-distance messages."""
    return output(ring, np.clip(q/cfg['local_saturation'], 0., 1.))


def contrast(ring, q):
    """A positive report on one side and a negative one opposite favour the same turn."""
    return q*np.sign(ring.y)/len(ring.y)


def switch(cfg, x, old=0):
    """Maintain a side until evidence falls through the release threshold."""
    on, off = cfg['threshold'], cfg['release']
    if not on > off >= 0:
        raise ValueError('need separate thresholds')
    return np.where(abs(x) >= on, np.sign(x), np.where(x*old > off, old, 0.))


def orders(ring, directions):
    return output(ring, (directions*ring.y > 0).astype(float))


def received(ring, reports, speed, times, memory):
    """Response to sustained sources switched on together at t = 0.

    Give each source one shortest arc to each receiver. Sum by travel
    distance. Each individual response is a continuous delayed step or
    exponential, independent of how frequently we sample the receivers.
    """
    if speed <= 0 or memory < 0 or times.ndim != 1:
        raise ValueError('invalid propagation trial')
    distance, bins = np.unique(ring.distance, return_inverse=True)
    bins = bins.reshape(ring.distance.shape)
    summed = np.array([np.bincount(row, reports, minlength=len(distance)) for row in bins])
    age = times[:, None] - distance/speed
    rise = -np.expm1(-np.maximum(0., age)/memory) if memory else (age >= 0.)
    return rise @ summed.T


def first(times, match):
    ix = np.flatnonzero(match)
    return float(times[ix[0]]) if len(ix) else None


def track(ring, cfg, x, initial):
    """Record state changes at the observation times, separately at every receiver."""
    state = np.full(len(ring.y), initial, dtype=float)
    history = np.empty_like(x)
    for k, row in enumerate(x):
        state = switch(cfg, row, state)
        history[k] = state
    return orders(ring, history)[0]


def changes(ring, cfg, reports, speed, memory):
    """Compare a new gradient, a persistent reversal and a brief reversal."""
    step = cfg['slow_step_s'] if speed < 0.1 else cfg['step_s']
    pulse = cfg['transient_minutes']*60
    # Sample the long, slow front more sparsely, retaining a separate short trial.
    dt = max(step, math.ceil(ring.distance.max()/speed/3000))
    duration = ring.distance.max()/speed+6*memory+2*dt
    times = np.arange(0, duration, dt)
    incoming = received(ring, reports, speed, times, memory)
    steady = reports.sum()
    initial = float(switch(cfg, steady))
    onset = track(ring, cfg, incoming, 0)
    reversal = track(ring, cfg, steady-2*incoming, initial)
    # Inspect the whole travelling pulse even when it takes days to pass.
    flash_time = np.arange(0, duration+pulse, step)
    flash = steady-2*(received(ring, reports, speed, flash_time, memory)
                      - received(ring, reports, speed, flash_time-pulse, memory))
    transient = track(ring, cfg, flash, initial)
    return dict(speed_m_s=speed, memory_s=memory, long_step_s=dt,
                onset_90_s=first(times, onset >= .9),
                reversal_release_90_s=first(times, reversal < .9),
                reversal_zero_s=first(times, reversal <= 1.e-12),
                reversal_90_s=first(times, reversal <= -.9),
                brief_minimum=float(transient.min()),
                brief_opposite_s=int(np.sum(transient < -1.e-12))*step)


def alarm(ring, cfg, sources, speed):
    """Each receiver counts different active senders on each side.

    An urgent signal pre-empts an established turn. Equal warnings
    on both sides suppress steering. Warning duration is finite.
    """
    duration = cfg['alert_duration_min']*60
    step = cfg['slow_step_s'] if speed < 0.1 else cfg['step_s']
    times = np.arange(0, ring.distance.max()/speed+duration+2*step, step)

    def side_warning(side):
        emit = (sources & (side*ring.y > 0)).astype(float)
        if emit.sum() < cfg['quorum']:
            return np.zeros((len(times), len(emit)), dtype=bool)
        count = (received(ring, emit, speed, times, 0.)
                 - received(ring, emit, speed, times-duration, 0.))
        return count >= cfg['quorum']

    positive, negative = side_warning(1), side_warning(-1)
    state = np.where(positive, np.where(negative, 0., -1.), 1.)
    moment, _ = orders(ring, state)
    return dict(first_away_90_s=first(times, moment <= -.9),
                minimum=float(moment.min()), away_s=step*int(np.sum(moment < -1.e-12)),
                away_after_source_stops_s=step*int(np.sum((times >= duration) & (moment < -1.e-12))))


def fields(ring, cfg):
    """Give all control schemes the same local observations and needs."""
    y, front = ring.y, ring.front
    water = cfg['gradient']*y
    q = score(cfg, True, water, -water)
    flank = front & (abs(y) > np.median(abs(y[front])))
    return dict(
        water_short=q, carbon_short=score(cfg, False, water, -water),
        aft_alone_senses=q*~front, front_alone_water_short=score(cfg, front, water, -water),
        flanks_carbon_short=score(cfg, ~flank, water, -water),
        centre_carbon_short=score(cfg, ~front | flank, water, -water),
        even_glow=score(cfg, True, 0., np.ones_like(y)),
        food_only=score(cfg, True, 0., 0., water),
        hot_water_side=score(cfg, True, water, -water, hot=2*np.maximum(0., water)))


def comparisons(ring, cfg):
    """Compare local and pooled commands starting from neutral in settled fields."""
    rows = {}
    for name, values in fields(ring, cfg).items():
        moment, cost = local(ring, values, cfg)
        evidence = float(contrast(ring, values).sum())
        side = switch(cfg, evidence)
        shared, loss = orders(ring, side)
        rows[name] = dict(local_moment=moment, local_loss=cost, evidence=evidence,
                          shared_moment=shared, shared_loss=loss)
    return rows


def sensors(ring, cfg, diameter, reports):
    """Compare transmission loss, independent errors and a shared calibration bias."""
    attenuation = []
    for d in cfg['decay_diameters']:
        gain = np.exp(-ring.distance/(d*diameter))
        measured = gain @ reports
        attenuation.append(dict(length_m=d*diameter, min_evidence=measured.min(),
                                max_evidence=measured.max(),
                                moment=orders(ring, switch(cfg, measured))[0]))
    rng = np.random.default_rng(cfg['seed'])
    errors = rng.normal(0., cfg['noise'], size=(cfg['noise_trials'], len(ring.y)))
    tests = {}
    for label, signal in [('uniform', 0.), ('flank_bias', cfg['bias']*np.sign(ring.y))]:
        readings = signal+errors
        vote = contrast(ring, readings).sum(axis=1)
        move = switch(cfg, vote)
        tests[label] = dict(local_rms=float(np.mean(local(ring, readings, cfg)[0]**2)**.5),
                            shared_nonzero=int(np.count_nonzero(move)),
                            shared_positive=int(np.sum(move > 0)))
    return dict(attenuation=attenuation, errors=tests)


def relay_step(pair, reports, keep):
    """Two directed sums. Each site hears one scalar from each neighbour."""
    if not 0 <= keep < 1:
        raise ValueError('relay needs finite retention')
    forward, reverse = pair
    new = (1-keep)*reports
    return keep*np.roll(forward, 1)+new, keep*np.roll(reverse, -1)+new


def equilibrium(reports, keep):
    """Sum one circuit exactly, then all later circuits by a geometric series."""
    pair = (np.zeros_like(reports),)*2
    for _ in range(len(reports)):
        pair = relay_step(pair, reports, keep)
    return tuple(x/(1-keep**len(reports)) for x in pair)


def step_response(ring, reports, keep, speed, uniform):
    """Sum arrivals of a step, including repeated trips of dwindling weight.

    Exact transit times are integer multiples of the time between fin sites.
    Stop when the omitted geometric tail has less than one part in 100,000.
    """
    if speed <= 0 or not 0 <= keep < 1:
        raise ValueError('invalid delay or retention')
    i = np.arange(len(reports))
    pitch = ring.distance[i, np.roll(i, 1)].min()/3
    unit = pitch/speed
    hops = math.ceil(math.log(1.e-5)/math.log(keep)) if keep > 0 else 1
    impulses = np.zeros((4*hops, len(reports)))
    for direction in (-1, 1):
        source = i
        elapsed = np.zeros_like(i)
        for h in range(hops):
            impulses[elapsed, i] += .5*(1-keep)*keep**h*reports[source]
            neighbour = (source+direction) % len(i)
            elapsed += 4 if uniform else np.rint(ring.distance[source, neighbour]/pitch).astype(int)
            source = neighbour
    return unit, np.cumsum(impulses, axis=0)


def relay(ring, cfg, reports, keep, speed, uniform=False, memory=0.):
    """Test neighbouring relays starting at equilibrium with a positive gradient."""
    settled = sum(equilibrium(reports, keep))/2
    initial = switch(cfg, settled)
    step, rise = step_response(ring, reports, keep, speed, uniform)
    length = math.ceil(cfg['transient_minutes']*60/step)
    # A sustained reversal subtracts twice the step response. For a pulse
    # add back the same response after the pulse, rounded up to one pitch.
    rise = np.pad(rise, ((0, length+math.ceil(6*memory/step)), (0, 0)), mode='edge')
    if memory:
        weight = -math.expm1(-step/memory)
        previous = np.zeros_like(reports)
        for k, row in enumerate(rise):
            current = previous+weight*(row-previous)
            rise[k] = previous
            previous = current
    duration = np.arange(len(rise))*step
    field = settled-2*rise
    steady = track(ring, cfg, field, initial)
    field[length:] += 2*rise[:-length]
    flash = track(ring, cfg, field, initial)
    alt = {}
    cases = fields(ring, cfg)
    for name in ('flanks_carbon_short', 'centre_carbon_short', 'aft_alone_senses'):
        q = cases[name]
        x = sum(equilibrium(np.sign(ring.y)*q, keep))/2
        alt[name] = float(orders(ring, switch(cfg, x))[0])
    return dict(keep=keep, speed_m_s=speed, uniform=uniform, memory_s=memory, step_s=step, pulse_steps=length,
                initial_moment=orders(ring, initial)[0], final_moment=steady[-1],
                reversal_90_s=first(duration, steady <= -.9), brief_minimum=flash.min(),
                static_moment=alt)


def study(ref, control, count, cfg):
    ring = geometry(ref, count, control['command_turn_fraction'], cfg['rim_groups'])
    dy = cfg['gradient']*ring.y
    signed = np.sign(ring.y)*score(cfg, True, dy, -dy)
    reports = signed/len(ring.y)
    # A short arc, centred on the last active triplet on the positive side.
    indices = np.arange(len(dy))
    centre = indices[ring.front][-1]
    patch = abs(indices-centre) <= cfg['hazard_arc_groups']//2
    if cfg['hazard_arc_groups'] != patch.sum() or not 0 < cfg['quorum'] <= patch.sum():
        raise ValueError('need an odd arc and a feasible quorum')
    fast = max(control['signal_m_s'].values())
    keeps = cfg['relay_retention']
    relays = [relay(ring, cfg, signed, keep, fast) for keep in keeps]
    keep = keeps[-1]
    relays.append(relay(ring, cfg, signed, keep, fast, uniform=True))
    relays.append(relay(ring, cfg, signed, keep, fast, memory=60*cfg['history_minutes']))
    routes = {}
    for label, v in control['signal_m_s'].items():
        routes[label] = dict(direct=changes(ring, cfg, reports, v, 0.),
                             history=changes(ring, cfg, reports, v, 60*cfg['history_minutes']),
                             warning=alarm(ring, cfg, patch, v))
    return dict(static=comparisons(ring, cfg), routes=routes, relays=relays,
                solo_warning=alarm(ring, cfg, indices == centre, fast),
                sensors=sensors(ring, cfg, ref['diameter_m'], reports))
