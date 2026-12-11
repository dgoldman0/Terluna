"""Reproduce the reef's wear and directional choice scenarios."""
from __future__ import annotations

import hashlib
import json
from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS
from . import choice, renewal, run_organs

HERE, ROOT = run_organs.HERE, run_organs.ROOT


def inputs():
    cfg, old, design, digests = run_organs.inputs()

    def read(name, expected=None):
        data = (HERE/name).read_bytes()
        sha = hashlib.sha256(data).hexdigest()
        if expected is not None and sha != expected:
            raise ValueError(f'changed input {name}')
        digests[name] = sha
        return data

    trial = json.loads(read('colony_scenarios.json'))
    parents = {k: json.loads(read(k, sha)) for k, sha in trial['parents'].items()}
    organs = parents['results/fin_organs.json']
    if organs['schema'] != 'terluna.research.fin-organs/1' or parents['results/fin_motion.json'] != old:
        raise ValueError('incompatible fin results')
    for name, sha in organs['producer']['inputs_sha256'].items():
        if digests.get(name) != sha:
            raise ValueError(f'changed organ input {name}')
    for name in ('choice.py', 'renewal.py', 'run_colony.py'):
        read(name)
    return cfg, old, run_organs.geometry(cfg, old, design), organs, trial, digests


def calc():
    cfg, old, p, organs, trial, digests = inputs()
    count = organs['control']['low']['working_sites']
    return dict(schema='terluna.research.reef-colony/1',
                producer=dict(directory=str(HERE.relative_to(ROOT)), inputs_sha256=digests,
                              day_s=JULIAN_DAY, year_days=JULIAN_YEAR_DAYS),
                evidence=trial['evidence'],
                reading_rule='Read wear as a requirement at fixed inflow. Read each command as a fraction of the earlier single-flank moment at the same load. Durability and choice are independent trials.',
                renewal=renewal.study(p, cfg['mechanics'], organs, old, trial['renewal']),
                choice=choice.study(old['reference'], cfg['control'], count, trial['choice']))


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
    destination = ROOT/'research/runs/sky_reef_fins/colony.json'
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(rendered())
    print(destination)
