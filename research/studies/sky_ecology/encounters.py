"""Paired strip crossings. All costs and working pools are per projected square metre."""
from __future__ import annotations

import math

import numpy as np

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS


def strip_share(x, half_width, radius):
    """Area of a disc in a long strip, normalized by the disc area."""
    def segment(distance):
        t = np.clip(distance / radius, -1., 1.)
        return (np.arcsin(t) + t * np.sqrt(1 - t*t)) / math.pi

    return segment(half_width - x) - segment(-half_width - x)


def rates(data, cfg):
    """Uptake before paying for regeneration. Both warming and the vapour gradient enter uptake."""
    water = data['aerophytes']['water']
    budget = data['circulation']['budget']
    gross = budget['reference_gross_c_g_m2_day']
    fixed = budget['daily_cost_per_m2'][1]
    ref = data['fin_motion']['reference']
    carbon_j_g = ref['surplus_equivalent_w'] * JULIAN_DAY * JULIAN_YEAR_DAYS / (ref['surplus_kg_c_year'] * 1000)
    activity = cfg['activity']
    work = water['vapour_work'][0]
    j_kg = (work['j_per_kg'] * math.log(work['tissue_activity'] / activity)
            / math.log(work['tissue_activity'] / work['relative_humidity']))
    trial = {}
    for name in ('concentrating_cool_leaves', 'concentrating_humid_layer'):
        need = next(r for r in water['needs'] if r['name'] == name)
        rate = next(r for r in water['vapour'] if r['relative_humidity'] == need['relative_humidity']
                    and r['water_activity'] == activity and r['height_km'] == ref['altitude_km']
                    and r['convective_w_m2_k'] == cfg['transfer_w_m2_k'])
        trial[name] = dict(rh=need['relative_humidity'], water_g_day=1000 * need['water_kg_m2_day'],
                           uptake_g_day_per_area=1000 * rate['uptake_kg_m2_day'])
    day = data['visit']['intake']['delivery']
    pump = next(x for x in day if x['hours'] == 24)
    return dict(dry=trial['concentrating_cool_leaves'], moist=trial['concentrating_humid_layer'],
                sorption_c_per_g=j_kg / (1000 * cfg['cost_efficiency'] * carbon_j_g),
                tube_c_per_g=pump['lift_share'] * (gross - fixed) / budget['daily_cost_per_m2'][0],
                circulation_c_day=data['perfusion']['cases']['rim']['share_surplus'] * (gross - fixed),
                gross_c_day=gross, fixed_c_day=fixed, p_mg_day=budget['daily_cost_per_m2'][2],
                water_g_day=budget['daily_cost_per_m2'][0], reserve=budget['capacity_per_m2'],
                radius_m=ref['diameter_m'] / 2)


def patch_intake(rich, active, share, key):
    """A stopped reef receives falling particles. Rowing adds the frontal catch."""
    return share * ((1 - active) * rich['still'][key] + active * rich['moving'][key])


def paired(r, cfg, motion, capture, low, area, hours, step=None, rich=None):
    """Run the same starting offsets and lateral drift for three response rules.

    An overlap with the strip supplies a directional cue. Outside it the colony
    cannot perceive a direction. No forecast, heading inertia or vertical wind.
    """
    dt = step or cfg['dt_h']
    n = round(hours / dt)
    lag = round(cfg['delay_h'] / dt)
    if not math.isclose(n * dt, hours) or not math.isclose(lag * dt, cfg['delay_h']):
        raise ValueError('resolve the duration and delay exactly')
    half = cfg['width_km'] * 500
    radius = r['radius_m']
    initial = np.array([(u, x * 1000, sign) for u in cfg['cross_flows_m_s']
                        for x in cfg['offsets_km'] for sign in (1, -1)])
    # Keep one trial at the centre and paired trials elsewhere.
    initial = initial[(initial[:, 2] > 0) | (initial[:, 1] > 0)]
    drift, offsets, side = initial.T
    x = np.broadcast_to(offsets * side, (3, len(initial))).copy()
    polarity = np.array([[0.], [1.], [-1.]])
    wmax, cmax, pmax = r['reserve']
    if low:
        wmax = cfg['low_reserve_g_m2']
    w, c, p = [np.full_like(x, full) for full in (wmax, cmax, pmax)]
    commands = [np.zeros_like(x) for _ in range(lag)]
    carbon_limit = np.zeros_like(x, dtype=bool)
    b = {name: np.zeros_like(x) for name in
               ('time_in', 'travel_m', 'water_in', 'water_out',
         'carbon_in', 'food_c', 'carbon_out', 'lost_c', 'restricted_h', 'p_in', 'p_out', 'first_limit')}
    dry, moist = r['dry'], r['moist']
    for i in range(n):
        # The side nearer the wet strip signals a turn. Use a small dead zone at the centre.
        visible = (np.abs(x) < radius + half) & (np.abs(x) > abs(radius - half))
        v = motion['unfiltered_m_s'] if rich is None else motion['fixed_thrust_m_s']
        respond = visible & (np.abs(x) > cfg['dead_zone_m'])
        commands.append(-polarity * np.sign(x) * respond)
        drive = commands.pop(0)
        active = np.abs(drive)
        dx = (drift + drive * v) * dt * (JULIAN_DAY / 24)
        share = strip_share(x + dx / 2, half, radius)
        x += dx
        b['time_in'] += share * dt
        b['travel_m'] += active * dt * v * (JULIAN_DAY / 24)
        # On low passes only immersed modules drink. No steering with the tubes down.
        if low:
            wet = share * (1 - active)
            incoming = r['water_g_day'] * wet * dt / 24
            demand = dry['water_g_day'] * dt / 24
            price = r['tube_c_per_g']
        else:
            incoming = (dry['uptake_g_day_per_area'] * (1 - share)
                        + moist['uptake_g_day_per_area'] * share) * area * dt / 24
            demand = (dry['water_g_day'] * (1 - share) + moist['water_g_day'] * share) * dt / 24
            price = r['sorption_c_per_g']
        # A rich column co-located with the humid strip attenuates the direct
        # beam. Reduce the leaf demand and potential fixation together.
        light = 1. if rich is None else 1 - share * (1 - math.exp(-rich['still']['tau']))
        demand = demand * light
        used = np.minimum(w + incoming, demand)
        uptake = np.minimum(incoming, wmax - w + used)
        w += uptake - used
        b['water_in'] += uptake
        b['water_out'] += used
        fixed = r['gross_c_day'] * dt / 24 * light * (used / demand)
        move = motion['rowing_share'] * (r['gross_c_day'] - r['fixed_c_day']) * active
        paid = (r['fixed_c_day'] + r['circulation_c_day'] + move) * dt / 24 + uptake * price
        # Unmet costs accumulate as debt. A later refill cannot undo an earlier limit.
        food_c = 0.
        if rich is not None:
            food_c = patch_intake(rich, active, share, 'assimilated_c_g_m2_year') * dt / (24 * JULIAN_YEAR_DAYS)
        c += fixed + food_c - paid
        surplus = np.maximum(0, c - cmax)
        c -= surplus
        b['lost_c'] += surplus
        b['carbon_in'] += fixed
        b['food_c'] += food_c
        b['carbon_out'] += paid
        b['restricted_h'] += (used < demand - 1e-11) * dt
        # Apply only the settling credit in flight. While drinking, add horizontal
        # collection on the wetted share, using the full tow speed as an upper trial.
        credit = capture['drift']
        if low:
            credit = credit + wet * (capture['continuous_tow'] - credit)
        if rich is not None:
            # Replace the background on the wetted footprint. The accessible
            # fraction of the frontal filter is approximated by the same share.
            credit = ((1 - share) * credit
                      + patch_intake(rich, active, share, 'retained_p_g_m2_year'))
        pin = credit * 1000 / JULIAN_YEAR_DAYS * dt / 24
        pout = r['p_mg_day'] * dt / 24
        p += pin - pout
        b['p_in'] += pin
        b['p_out'] += pout
        carbon_limit |= c < -1e-10
        limited = carbon_limit | (p < -1e-10)
        b['first_limit'] = np.where(limited & (b['first_limit'] == 0), (i + 1) * dt, b['first_limit'])
    # The stores use distinct units. Report the largest absolute error in each.
    residual = [np.max(np.abs(a)) for a in
                (w - wmax - b['water_in'] + b['water_out'],
                 c - cmax - b['carbon_in'] - b['food_c'] + b['carbon_out'] + b['lost_c'],
                 p - pmax - b['p_in'] + b['p_out'])]
    success = b['first_limit'] == 0
    groups = []
    for flow in cfg['cross_flows_m_s']:
        mask = drift == flow
        base = success[0, mask]
        trials = {}
        for index, name in enumerate(('drift', 'seek', 'reversed')):
            ok = success[index, mask]

            def mean(values):
                return float(np.mean(values[index, mask]))

            trials[name] = dict(hold=int(ok.sum()), with_p_return=int((~carbon_limit[index, mask]).sum()),
                                gains=int((ok & ~base).sum()), losses=int((~ok & base).sum()),
                                mean_overlap_h=mean(b['time_in']), mean_distance_m=mean(b['travel_m']),
                                mean_water_g=mean(b['water_in']), mean_restricted_h=mean(b['restricted_h']),
                                mean_fixed_g_c=mean(b['carbon_in']), mean_spent_g_c=mean(b['carbon_out']),
                                mean_end_g_c=mean(c), mean_food_g_c=mean(b['food_c']),
                                mean_end_mg_p=mean(p), mean_p_mg=mean(b['p_in']))
        groups.append(dict(cross_m_s=flow, paths=int(mask.sum()), trials=trials))
    return dict(hours=hours, low=low, collector_area=area, comparisons=groups,
                max_balance_errors=residual)


def study(data, cfg, speeds, horizontal, rich):
    r = rates(data, cfg)
    reference = data['visit']['intake']['low']
    continuous = next(line['vane'] for line in reference['sensitivity']
                      if line['changed'] == 'hours' and line['value'] == 24)
    # Use the more demanding entry load at first immersion.
    low_limit = (data['visit']['flight']['max_extra_at_sea_kg_m2'] - continuous['entry_added_kg_m2']) * 1000
    if cfg['low_reserve_g_m2'] > low_limit:
        raise ValueError('low reserve exceeds entry allowance')
    rows = []
    enriched = []
    for shape, motion in speeds.items():
        capture = {q['mode']: q['retained_p_g_m2_year'] for q in horizontal if q['shape'] == shape}
        for hours in cfg['windows_h']:
            for fraction in [None] + cfg['sorbent_areas']:
                trial = paired(r, cfg, motion, capture, fraction is None, fraction, hours)
                rows.append(dict(drag=shape, **trial))
        # The optical layer and added filter drag are priced for the low-drag body only.
        if shape == 'low':
            for hours in cfg['windows_h']:
                trial = paired(r, cfg, motion, capture, False, cfg['rich_sorbent_area'], hours, rich=rich)
                enriched.append(dict(drag=shape, **trial))
    travel = data['visit']['travel']
    threshold = 1 - r['reserve'][0] / (1000 * travel['nominal_water_used_kg_m2'])
    return dict(rates=r, low_entry_limit_g=low_limit, vertical_h=travel['vertical_trip_h'],
                vertical_minimum_replacement_fraction=threshold, paths=rows, rich_strip=enriched)
