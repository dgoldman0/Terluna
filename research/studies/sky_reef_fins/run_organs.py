"""Compare wet paddles and distributed control against the pinned reef loads."""
from __future__ import annotations

from dataclasses import replace
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS
from . import coordination as control
from . import stroke as motor

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def inputs():
    raw = (HERE/'organ_scenarios.json').read_bytes()
    cfg = json.loads(raw)
    digests = {'organ_scenarios.json': hashlib.sha256(raw).hexdigest()}
    saved = {}
    for key, sha in cfg['parents'].items():
        data = (HERE/key).read_bytes()
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError(f'changed parent {key}')
        digests[key] = sha
        saved[key] = json.loads(data)
    if saved['results/fin_motion.json']['schema'] != 'terluna.research.fin-motion/1':
        raise ValueError('unknown fin product')
    for name in ('run_organs.py', 'stroke.py', 'coordination.py'):
        digests[name] = hashlib.sha256((HERE/name).read_bytes()).hexdigest()
    return cfg, saved['results/fin_motion.json'], saved['fin_scenarios.json']['conditions'], digests


def geometry(cfg, old, design):
    ref = old['reference']
    p = cfg['mechanics']
    blade = design['passive'][0]['depth_m']
    rho = ref['density_kg_m3']
    return motor.Paddle(blade**2, ref['wet_kg_each'], design['extra_inertia_in_air_cubes']*rho*blade**3,
                        ref['gravity_m_s2'], design['sweep_one_way_m']/2, .5*rho*design['drag_closed'],
                        p['arm_m'], p['louvre_chord_m'], math.radians(p['stop_deg']), p['fixed_fraction'],
                        p['pitch_fraction'])


def mechanics(p, m, old, design, shape, index, samples):
    bank = old['shared_air'][shape]['forward']
    ref = old['reference']
    target = bank['targets'][index]
    n, flow = bank['count'], target['disk_speed_m_s']
    required = target['thrust_n']/n
    period = motor.period_for(p, flow, required, samples)
    h = motor.stroke(p, period, flow, samples)
    # Supports and the power source remain attached to the body. Stress and
    # actuator mass below are requirements before sizing these extra parts.
    scale = n/(design['chemical_to_positive_work']*ref['surplus_equivalent_w'])
    cases = {}
    for key, extra in [('wet', 0.), ('wet_and_air', p.extra_air)]:
        row = motor.work(p, h, flow, extra, m)
        sharing = motor.shaft_sharing(p, h, extra)
        row.update(share_positive=scale*row['separate_positive_w'], share_three_linked=scale*sharing,
                   share_signed=scale*row['signed_w'],
                   all_sites_blades_and_motor_kg=ref['sites']*(row['moving_muscle_pair_kg']+p.wet),
                   equivalent_overload_fraction=row['bearing_peak_nm']/(p.arm*ref['gust_force_n_each']))
        cases[key] = row

    return dict(air_speed_m_s=target['air_speed_m_s'], through_flow_m_s=flow,
                mean_forward_n=required, old_period_s=target['period_s'], period_s=period,
                cycles_year=JULIAN_DAY*JULIAN_YEAR_DAYS/period, valve_switch_s=period*p.switch,
                valve_travel_deg=math.degrees(p.stop), rise_m=float(np.ptp(h['y'])),
                peak_speed_m_s=float(max(abs(h['v']))),
                peak_angular_speed_rad_s=float(max(abs(h['rate']))),
                peak_air_load_n=float(max(abs(h['force']))),
                threshold=motor.release(p, period, flow, 1., samples),
                stalled_closed_n=motor.resistance_limit(p, period, flow, samples), **cases)


def valve_trials(p, cfg, row, samples):
    results = []
    for b in cfg['passive_chords_m']:
        for share in cfg['passive_mass_fractions']:
            leaf = replace(p, chord=b)
            args = (leaf, row['period_s'], row['through_flow_m_s'], share, cfg['passive_cycles'], samples)
            free = motor.passive(*args)
            other = motor.passive(*args, open_at_start=True)
            results.append(dict(chord_m=b, leaf_density_fraction=share, **free,
                                initial_stop_difference_n=other['mean_forward_n']-free['mean_forward_n'],
                                thrust_fraction=free['mean_forward_n']/row['mean_forward_n']))
    return results


def banks(p, cfg, old, row, samples, steps):
    n = old['shared_air']['low']['forward']['count']
    ref = old['reference']
    sites, diameter = ref['sites'], ref['diameter_m']
    y = control.positions(diameter, sites, n)
    flow, period = row['through_flow_m_s'], row['period_s']
    h = motor.stroke(p, period, flow, samples)
    normal = row['mean_forward_n']
    boosted = motor.stroke(p, period/(1+cfg['max_rate_boost']), flow, samples)
    extra = float(boosted['force'].mean())
    size = cfg['cohort_sizes'][1]
    trim = cfg['command_turn_fraction']
    heading = normal*trim*y[y>0].sum()
    turn_period = motor.period_for(p, flow, normal*(1-trim), samples)
    recover_one = motor.period_for(p, flow, normal*1.5, samples)
    rhythms = control.routes(period, math.pi*diameter/sites, cfg, steps)
    for trial in rhythms.values():
        if trial['settled_after'] == cfg['trials']:
            # Test the force consequence of settling on a common but biased tempo.
            proxy = motor.stroke(p, period/trial['median_rate_ratio'], flow, samples)
            trial['thrust_fraction_at_median_tempo'] = float(proxy['force'].mean())/normal
    lag = {kind: {label: control.command(y, diameter, sites, size, period, v, detour)
                  for label, detour in [('direct', False), ('detour', True)]}
           for kind, v in cfg['signal_m_s'].items()}
    return dict(working_sites=n, mean_thrust_n=normal*n, turn_nm=heading, command=lag,
                slow_side_period_s=turn_period, boost_needed_one_gap=period/recover_one-1,
                peak_compensating_thrust_n=extra,
                simultaneous_rms_fraction=float(h['actuator_x'].std()/normal),
                banks=[control.ripple(-h['actuator_x'], y, k, error, cfg)
                       for k in cfg['cohort_sizes'] for error in cfg['phase_sd_deg'] if k > 1 or not error],
                damage=[control.outage(y, size, missing, normal, extra, trim)
                        for missing in cfg['missing_groups']],
                signalling=control.latency(cfg, diameter, sites, period, p.switch),
                rhythms=rhythms)


def calc(samples=2880, steps=120):
    if samples % 6:
        raise ValueError('phase bins must resolve both triplets and sextets')
    cfg, old, design, digests = inputs()
    p = geometry(cfg, old, design)
    m = cfg['mechanics']
    cases, networks = {}, {}
    for shape in ('low', 'high', 'thin'):
        base = mechanics(p, m, old, design, shape, 0, samples)
        cases[shape] = dict(correction=base, fast=mechanics(p, m, old, design, shape, 1, samples))
        if shape != 'thin':
            cases[shape]['passive'] = valve_trials(p, m, base, samples)
            cases[shape]['sticking'] = [
                dict(line_n_m=q, **motor.passive(p, base['period_s'], base['through_flow_m_s'], 1.,
                                                  m['passive_cycles'], samples, adhesion=q))
                for q in m['sticking_trials_n_m']]
            networks[shape] = banks(p, cfg['control'], old, base, samples, steps)
    lengths = []
    for length in m['arm_variants_m']:
        alt = mechanics(replace(p, arm=length), m, old, design, 'low', 0, samples)
        lengths.append(dict(arm_m=length, rise_m=alt['rise_m'], positive_w=alt['wet']['separate_positive_w'],
                            bearing_peak_nm=alt['wet']['bearing_peak_nm'],
                            motor_kg=alt['wet']['moving_muscle_pair_kg']))
    return dict(schema='terluna.research.fin-organs/1',
                producer=dict(directory=str(HERE.relative_to(ROOT)), inputs_sha256=digests,
                              phase_bins=samples, steps_per_cycle=steps,
                              day_s=JULIAN_DAY, year_days=JULIAN_YEAR_DAYS),
                evidence='A prescribed four-bar motion, a free hinge integration and hypothetical oscillator networks. No wet prototype or viable neural tissue established.',
                reading_rule='Use the historical forward-bank flow at the target speed. Compare alternative inertia and communication assumptions separately. Disturbances hold the inflow fixed.',
                mechanics=cases, arm_length=lengths, control=networks)


def rendered():
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        return float(f'{x:.9g}') if isinstance(x, float) else x
    return json.dumps(clean(calc()), indent=2, allow_nan=False)+'\n'


if __name__ == '__main__':
    destination = ROOT/'research/runs/sky_reef_fins/fin_organs.json'
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(rendered())
    print(destination)
