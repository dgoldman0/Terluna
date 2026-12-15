"""Conservative transport between neighbouring sky reef sectors.

State order is water, photosynthetic carbon and phosphorus. Each resource
has its own inventory unit. Internally one is a full local allocation,
including the allocation carried along the outgoing links.
"""
from __future__ import annotations

import math
import numpy as np

from shared.constants import JULIAN_YEAR_DAYS
from . import choice


def scales(air, ecology, ref, config):
    traits = air['assumptions']['reference']
    module = next(m for m in air['size_limits']['10_km']['rows']['colony_module']
                  if m['diameter_m'] == ref['depth_m'] and m['all_gates'])
    water = next(w for w in air['water']['needs'] if w['name'] == config['water_case'])
    dark = next(row for row in air['biology']['dark_storage']
                if all(row[k] == traits[k] for k in ('living_dry_kg_m2',
                       'maintenance_glucose_kg_kg_day', 'night_maintenance_fraction')))
    loop = next(row for row in ecology['phosphorus']['loops']
                if row['body'] == 'sky_reef_60m' and row['state'] == 'mature'
                and row['retention_case'] == 'earth_forest' and row['edge'] == config['phosphorus_edge'])
    gross = traits['gpp_c_kg_m2_year']
    use = gross-module['surplus_c_kg_m2_year']
    cap = [module['water_swing_kg_m2_at_spare']*1000, dark['minimum_stored_c_kg_m2']*1000,
           config['p_pool_mg_m2']]
    day = [water['water_kg_m2_day']*1000*use/gross, use*1000/JULIAN_YEAR_DAYS,
           loop['need_g_m2_year']*1000/JULIAN_YEAR_DAYS]
    return dict(capacity_per_m2=cap, daily_cost_per_m2=day, units=['g water', 'g C', 'mg P'],
                reference_gross_c_g_m2_day=gross*1000/JULIAN_YEAR_DAYS,
                reference_water_g_m2_day=water['water_kg_m2_day']*1000,
                inventory_hours=(24*np.array(cap)/day).tolist())


def steps(hours, dt):
    if dt <= 0 or hours <= 0 or round(hours/dt) < 1 or not math.isclose(round(hours/dt)*dt, hours):
        raise ValueError('duration must contain whole positive time steps')
    return round(hours/dt)


class Circuit:
    """Two opposed flows with finite travel time and an explicit in-transit inventory.

    The control loops return to their own source after the same delay.
    Each component has a constant carrying capacity. The simulator tracks
    its payload, leaving the carrier fluid and pumping work unspecified.
    """

    def __init__(self, n, cfg, budget, hop_h, connected=True, copies=1):
        self.ring_size = n
        n *= copies
        self.dt = cfg['dt_h']
        f, start = cfg['in_transit'], cfg['start_full']
        hours = np.broadcast_to(hop_h, (3,))
        self.lag = np.array([steps(t, self.dt) for t in hours])
        self.local = 1-f
        self.flow = f/self.lag
        if not 0 <= f < 1 or np.max(self.flow) > self.local or not 0 <= start <= 1:
            raise ValueError('invalid store or time step too large for export')
        self.x = np.full((n, 3), self.local*start, dtype=float)
        self.initial = n*start
        self.packet = np.zeros((max(self.lag), n, 3))
        for r, ticks in enumerate(self.lag):
            self.packet[:ticks, :, r] = self.flow[r]*start
        self.k = 0
        self.cost = self.dt/np.asarray(budget['inventory_hours'])
        self.connected = np.broadcast_to(np.asarray(connected, dtype=bool), (3,))
        self.supply = np.zeros(3)
        self.used = np.zeros(3)
        self.lost = np.zeros(3)
        self.unmet = np.zeros(3)

    def fill(self):
        return self.x/self.local

    def advance(self, ratios):
        # Neighbours share equal amounts of the earlier payload. A full
        # delay from departure to arrival is retained even for one-step links.
        if np.min(ratios) < 0:
            raise ValueError('negative supply')
        j = self.k % self.lag
        arriving = self.packet[j, :, np.arange(3)].T.reshape(-1, self.ring_size, 3)
        exchange = .5*(np.roll(arriving, 1, axis=1)+np.roll(arriving, -1, axis=1))
        delivered = np.where(self.connected, exchange, arriving).reshape(-1, 3)
        departing = self.flow*self.fill()
        self.packet[j, :, np.arange(3)] = departing.T
        self.k += 1
        self.x += delivered-departing

        external = np.broadcast_to(ratios, self.x.shape)*self.cost
        # Carbon cannot be fixed without the associated transpiration.
        # The phosphorus sink is net replacement after recycling.
        transpiration = external[:, 1]*(self.cost[0]/self.cost[1])
        draw = np.minimum(transpiration, self.x[:, 0]+external[:, 0])
        supplied = external.copy()
        supplied[:, 1] = draw*(self.cost[1]/self.cost[0])
        request = np.broadcast_to(self.cost, self.x.shape).copy()
        request[:, 0] = transpiration
        used = np.minimum(request, self.x+supplied)
        uncapped = (self.x+supplied)-used
        self.x = np.minimum(self.local, uncapped)
        self.supply += supplied.sum(axis=0)
        self.used += used.sum(axis=0)
        self.lost += (uncapped-self.x).sum(axis=0)
        self.unmet += (request-used).sum(axis=0)

    def accounts(self):
        away = self.packet.sum(axis=(0, 1))
        present = self.x.sum(axis=0)
        error = self.initial+self.supply-self.used-self.lost-away-present
        n = len(self.x)
        return dict(colony_fill=((present+away)/n).tolist(), in_transit=(away/n).tolist(),
                    received=(self.supply/n).tolist(), expended=(self.used/n).tolist(),
                    overflow=(self.lost/n).tolist(), shortfall=(self.unmet/n).tolist(),
                    balance_error=float(np.max(abs(error))/n))


def mosaic(n, cfg, width):
    if width < 1 or n % (2*width):
        raise ValueError('need whole pairs of patches')
    return np.array(cfg['supply_ratios'])[np.arange(n)//width % 2]


def priorities(fill, power):
    """Identical response to fractional depletion of every store."""
    if power <= 0:
        raise ValueError('positive power required')
    demand = np.maximum(1.-fill, 0.)**power
    total = demand.sum(axis=-1, keepdims=True)
    return np.divide(demand, total, out=np.zeros_like(demand), where=total > 1.e-12)


def observe(ring, cfg, fill, cue, power):
    """Each receiver begins at rest. Hold the stores fixed for a settled probe."""
    w = priorities(fill, power)
    pull = w @ cue
    q = cfg['gradient']*ring.y*pull
    signal = sum(choice.equilibrium(np.sign(ring.y)*q, cfg['relay_retention'][-1]))/2
    shared = choice.orders(ring, choice.switch(cfg, signal))[0]
    return dict(positive=int(np.sum(pull > 1.e-10)), negative=int(np.sum(pull < -1.e-10)),
                least_preference=float(pull.min()), greatest_preference=float(pull.max()),
                mean_preference=float(np.mean(pull)), low_signal=float(signal.min()),
                high_signal=float(signal.max()), local_moment=float(choice.local(ring, q, cfg)[0]),
                relay_moment=float(shared))


def run(ring, cfg, budget, hop_h, connected, width, phases=None):
    state = Circuit(len(ring.y), cfg, budget, hop_h, connected)
    phases = phases or [(cfg['exposure_h'], mosaic(len(ring.y), cfg, width)),
                        (cfg['rest_h'], cfg['uniform'])]
    result = []
    for hours, ratios in phases:
        for _ in range(steps(hours, state.dt)):
            state.advance(ratios)
        result.append((state.fill(), state.accounts()))
    return result


def relay_kernel(ring, keep, speed, dt_s):
    """Timed version of the earlier two-stream relay, without a global average.

    Every path contributes (1-keep)*keep**hops in its own direction.
    Bin exact flight times by linear interpolation between observations.
    """
    if speed <= 0 or dt_s <= 0 or not 0 <= keep < 1:
        raise ValueError('invalid relay')
    hops = math.ceil(math.log(1.e-5)/math.log(keep)) if keep else 1
    n = len(ring.y)
    i = np.arange(n)
    unit = ring.distance[i, np.roll(i, 1)].max()/(speed*dt_s)
    kernels = np.zeros((math.ceil(hops*unit)+2, n, n))
    for direction in (-1, 1):
        sender = i
        elapsed = np.zeros(n)
        for h in range(hops):
            first = elapsed.astype(int)
            part = elapsed-first
            amount = .5*(1-keep)*keep**h
            kernels[first, i, sender] += amount*(1-part)
            kernels[first+1, i, sender] += amount*part
            other = (sender+direction) % n
            elapsed += ring.distance[sender, other]/(speed*dt_s)
            sender = other
    return kernels


def movement(ring, control, dt, kernels, advantage):
    """Start the memory at neutral. Approximate reports as linear between samples."""
    signed = control['gradient']*np.abs(ring.y)*advantage
    rise = dt/(control['history_minutes']/60)
    alpha = -math.expm1(-rise)
    smooth = np.zeros_like(signed)
    for k in range(1, len(signed)):
        smooth[k] = (smooth[k-1]*(1-alpha) + (alpha/rise-1+alpha)*signed[k-1]
                     + (1-alpha/rise)*signed[k])
    incoming = np.zeros_like(signed)
    for offset, kernel in enumerate(kernels):
        if offset < len(smooth):
            incoming[offset:] += smooth[:len(smooth)-offset] @ kernel.T
    return choice.track(ring, control, incoming, 0.)


def timeline(ring, control, cfg, budget, connected, kernels):
    """Use two fixed sensory comparisons throughout one changing supply history."""
    n = len(ring.y)
    circuit = Circuit(n, cfg, budget, cfg['trace_hop_h'], connected)
    stages = [('mosaic', cfg['exposure_h'], mosaic(n, cfg, 1)),
              ('balanced', cfg['rest_h'], cfg['uniform'])]
    stages.extend((row['name'], row['hours'], row['ratios']) for row in cfg['stages'])
    history = [circuit.fill()]
    reports = {}
    for name, hours, ratio in stages:
        for _ in range(steps(hours, circuit.dt)):
            circuit.advance(ratio)
            history.append(circuit.fill())
        reports[name] = dict(hour=circuit.k*circuit.dt, accounts=circuit.accounts())
    weights = priorities(np.asarray(history), 1)
    times = np.arange(len(weights))*circuit.dt
    for probe in ('water_light', 'phosphorus_light'):
        advantage = weights @ cfg[probe]
        command = movement(ring, control, circuit.dt, kernels, advantage)
        start = 0
        for name, row in reports.items():
            end = steps(row['hour'], circuit.dt)
            ix = slice(start, end+1)
            x = advantage[ix]
            row[probe] = dict(first_unanimous_positive_h=choice.first(times[ix], np.all(x > 1.e-10, axis=1)),
                              first_unanimous_negative_h=choice.first(times[ix], np.all(x < -1.e-10, axis=1)),
                              first_positive_turn_h=choice.first(times[ix], command[ix] >= .9),
                              first_negative_turn_h=choice.first(times[ix], command[ix] <= -.9),
                              positive=int(np.sum(x[-1] > 1.e-10)), negative=int(np.sum(x[-1] < -1.e-10)),
                              moment=float(command[end]))
            start = end+1
    return reports


def catch_case(cfg, ratio):
    return dict(cfg, supply_ratios=[[ratio, light, nutrient] for _, light, nutrient in cfg['supply_ratios']])


def patch_trial(ring, control, cfg, budget, connected, hop_h, width):
    """A pair of cold-start choices after exposure and again after redistribution."""
    snapshots = run(ring, cfg, budget, hop_h, connected, width)
    row = dict(hop_h=hop_h, patch_groups=width)
    for label, (x, ledger) in zip(('after_exposure', 'after_rest'), snapshots):
        a = observe(ring, control, x, cfg['water_light'], 1)
        b = observe(ring, control, x, cfg['water_light'], 2)
        margin = priorities(x, 1) @ cfg['water_light']
        row[label] = dict(water=a['positive'], light=a['negative'],
                          water_above_margin=int(np.sum(margin >= cfg['min_preference'])),
                          mean_margin=a['mean_preference'], local_moment=a['local_moment'],
                          relay_linear=a['relay_moment'], relay_quadratic=b['relay_moment'],
                          balance_error=ledger['balance_error'])
    return row


def irregular(ring, cfg, budget):
    """Mix locations without changing the number or intensity of the sources."""
    rng = np.random.default_rng(cfg['seed'])
    n = len(ring.y)
    sources = mosaic(n, cfg, 1)
    count = cfg['shuffled_trials']
    drive = np.vstack([rng.permutation(sources) for _ in range(count)])
    state = Circuit(n, cfg, budget, cfg['trace_hop_h'], copies=count)
    for hours, ratios in [(cfg['exposure_h'], drive), (cfg['rest_h'], cfg['uniform'])]:
        for _ in range(steps(hours, state.dt)):
            state.advance(ratios)
    x = state.fill().reshape(count, n, 3)
    score = priorities(x, 1) @ cfg['water_light']
    positives = (score > 1.e-10).sum(axis=1)
    return dict(trials=len(positives), unanimous=int(np.sum(positives == n)),
                fewest=int(positives.min()), median=float(np.median(positives)), most=int(positives.max()))


def comparisons(ring, control, cfg, budget):
    """Isolate the effects of patch width, rate, resource and inlet."""
    hop = cfg['trace_hop_h']
    patches = [patch_trial(ring, control, cfg, budget, True, t, w)
               for t in cfg['hop_h'] for w in cfg['block_groups']]
    for times in cfg['mixed_hop_h'].values():
        patches.extend(patch_trial(ring, control, cfg, budget, True, times, w)
                       for w in cfg['block_groups'])
    channels = {}
    for key, active in dict(local=False, all=True, **cfg['exchange_trials']).items():
        x, ledger = run(ring, cfg, budget, hop, active, 1)[-1]
        channels[key] = dict(first_two=x[:2].tolist(), balance=ledger,
                             water_light=observe(ring, control, x, cfg['water_light'], 1))
    sensitivities = []
    for t in [*cfg['hop_h'], *cfg['mixed_hop_h'].values()]:
        for f in cfg['in_transit_trials']:
            case = dict(cfg, in_transit=f)
            x, _ = run(ring, case, budget, t, True, 1)[-1]
            margin = priorities(x, 1) @ cfg['water_light']
            sensitivities.append(dict(hop_h=t, in_transit=f, minimum_margin=float(margin.min()),
                                      water_above_margin=int(np.sum(margin >= cfg['min_preference']))))
    catches = []
    for ratio in cfg['catch_trials']:
        case = catch_case(cfg, ratio)
        entry = dict(ratio=ratio)
        for label, active in [('local', False), ('all', True)]:
            x, ledger = run(ring, case, budget, hop, active, 1)[-1]
            a = observe(ring, control, x, cfg['water_light'], 1)
            entry[label] = dict(water=a['positive'], low=a['low_signal'], high=a['high_signal'],
                                moment=a['relay_moment'], water_shortfall=ledger['shortfall'][0])
        catches.append(entry)
    return dict(patches=patches, channels=channels, random=irregular(ring, cfg, budget),
                carrying_fraction=sensitivities, collection=catches)
