"""Prescribed profiles for the trace gases during the carbon comparison. Run on GEEKOM."""
from itertools import product
import json
from pathlib import Path

from research.studies.greenhouse_gases import columns as c
from .beds import sha

CH4 = (1., 1.8663, 3.4, 6., 10., 15., 22., 32., 48., 80.)
N2O = (.1, .15, .25, .4, .65, 1., 1.6, 2.5, 4., 6., 9.)


def build():
    inputs, _ = c.inputs()
    c.gas.register()
    pairs = [(0., 0.), *product(CH4, N2O), (4.5, .2), (12., .5), (25., 1.2), (18., 3.2)]
    row = c.fluxes(c.SCENARIO.column(inputs['start_K'], c.SCENARIO.longwave_levels), pairs, 4)
    first, *values = row.pop('cases')
    return dict(schema='terluna.research.carbon-radiation/1', producer=sha(Path(__file__)),
                inputs=inputs, column=row, baseline=first['outgoing'],
                evidence='Prescribed year 29 clear-sky column at 400 ppm CO2, with joint infrared absorption.',
                reading_rule='CH4 rows and N2O columns in ppm. Retained infrared relative to zero in W/m². '
                             'Last four cases are interpolation checks.',
                methane=CH4, nitrous=N2O, forcing=[dict(ch4=v['ch4_ppm'], n2o=v['n2o_ppm'],
                    retained=first['outgoing']-v['outgoing']) for v in values])


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Keep source checks enabled')
    data = build()
    with Path('radiation.json').open('x') as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write('\n')
    print(sha(Path('radiation.json')))
