"""Regenerate the resource-sharing and steering trials on the reference reef."""
from __future__ import annotations

import hashlib
import json
import math

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS
from . import choice, circulation as model, run_colony

HERE, ROOT = run_colony.HERE, run_colony.ROOT


def inputs():
    organs, old, _, saved, colony, digests = run_colony.inputs()

    def read(name, expected=None):
        raw = (HERE/name).read_bytes()
        actual = hashlib.sha256(raw).hexdigest()
        if expected is not None and actual != expected:
            raise ValueError(f'changed input {name}')
        digests[name] = actual
        return raw

    trial = json.loads(read('circulation_scenarios.json'))
    parents = {name: json.loads(read(name, sha)) for name, sha in trial['parents'].items()}
    result = parents['results/colony.json']
    air = parents['../aerophytes/results/aerophytes.json']
    ecology = parents['../sky_ecology/results/sky_ecology.json']
    if (result['schema'] != 'terluna.research.reef-colony/1'
            or air['schema'] != 'terluna.research.aerophytes/1'
            or ecology['schema'] != 'terluna.research.sky-ecology/1'):
        raise ValueError('incompatible parent')
    for name, sha in result['producer']['inputs_sha256'].items():
        if digests.get(name) != sha:
            raise ValueError(f'changed colony input {name}')
    for name in ('circulation.py', 'run_circulation.py'):
        read(name)

    control, signals = colony['choice'], organs['control']
    n = saved['control']['low']['working_sites']
    ring = choice.geometry(old['reference'], n, signals['command_turn_fraction'], control['rim_groups'])
    budget = model.scales(air, ecology, old['reference'], trial['reference'])
    speed = max(signals['signal_m_s'].values())
    spacing = math.pi*old['reference']['diameter_m']/len(ring.y)
    return trial, ring, control, budget, speed, spacing, digests


def calc():
    trial, ring, control, budget, speed, spacing, digests = inputs()
    cfg = trial['circulation']
    kernels = model.relay_kernel(ring, control['relay_retention'][-1], speed, cfg['dt_h']*JULIAN_DAY/24)
    dry = model.catch_case(cfg, cfg['dry_trial_catch'])
    histories = {name: model.timeline(ring, control, settings, budget, linked, kernels)
                 for name, settings, linked in [('local', cfg, False), ('connected', cfg, True),
                                                ('drier_local', dry, False), ('drier_connected', dry, True)]}
    for name, times in cfg['mixed_hop_h'].items():
        settings = dict(dry, trace_hop_h=times)
        histories[name] = model.timeline(ring, control, settings, budget, True, kernels)
        histories[name+'_local'] = model.timeline(ring, control, settings, budget, False, kernels)
    pools = []
    for cap in cfg['pool_trials_mg_m2']:
        trial_budget = dict(budget, inventory_hours=[*budget['inventory_hours'][:2],
                                                     cap*24/budget['daily_cost_per_m2'][2]])
        r = model.timeline(ring, control, cfg, trial_budget, True, kernels)['poor_deposition']
        pools.append(dict(pool_mg_m2=cap, phosphorus_vs_light=r['phosphorus_light'],
                          unmet_mg_m2=r['accounts']['shortfall'][2]*cap))
    return dict(schema='terluna.research.reef-circulation/1',
                producer=dict(directory=str(HERE.relative_to(ROOT)), inputs_sha256=digests,
                              day_s=JULIAN_DAY, year_days=JULIAN_YEAR_DAYS),
                evidence=trial['evidence'],
                reading_rule='Stocks, flux totals and balance residuals are per group in units of full capacity. Probe commands are fractions of the earlier moment. Stage times are hours from the start. Separate settled probes from continuous histories.',
                budget=budget, spacing_m=spacing, speeds_m_h=[spacing/t for t in cfg['hop_h']],
                signal_m_s=speed, comparisons=model.comparisons(ring, control, cfg, budget),
                histories=histories, phosphorus=pools)


def rendered():
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in x.items()}
        if isinstance(x, list):
            return [clean(v) for v in x]
        if isinstance(x, float):
            return float(f'{x:.9g}') if abs(x) > 1.e-14 else 0.
        return x
    return json.dumps(clean(calc()), indent=2, allow_nan=False)+'\n'


if __name__ == '__main__':
    destination = ROOT/'research/runs/sky_reef_fins/circulation.json'
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(rendered())
    print(destination)
