"""Export the same mature source and uptake assumptions as the uncapped methane study."""
import hashlib
import json
from pathlib import Path

from research.studies.starting_atmosphere import balance

HERE = Path(__file__).resolve().parent


def rates():
    inputs = balance.load()
    model = balance.Model(inputs, balance.Case(basis='coupled'))
    source = balance.HERE/'methane.json'
    central = json.loads(source.read_bytes())['cases']['reference']
    assert abs(model.methane(central['vs_coupled'])-central['methane']) < 1.e-9
    predecessor = HERE.parent/'initial_cover/paired_sources.json'
    y = json.loads(predecessor.read_bytes())['cases']['natural'][-1]
    assert y['year'] == 89
    def digest(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()
    return dict(schema='terluna.water-lock.biological-rates/1', parent=digest(source),
                balance=digest(Path(balance.__file__)), state=digest(predecessor), start_K=y['global_K'],
                initial_ppm=central['methane'], Mt_per_ppm=inputs['ppm_M'], offset_K=[0., 2., 3.],
                source_Mt_per_year=[r[0] for r in model.knots],
                uptake_Mt_per_year_ppm=[r[1] for r in model.knots],
                rule='Linear interpolation in annual temperature anomaly, endpoints held outside the range.')


if __name__ == '__main__':
    print(json.dumps(rates(), indent=2, allow_nan=False))
