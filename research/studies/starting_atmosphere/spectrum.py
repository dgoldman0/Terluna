"""Extend the infrared table for the 100,000 year controls. Run on GEEKOM."""
from itertools import product
import json
from pathlib import Path

from research.studies.carbon_return import response as ref
from research.studies.greenhouse_gases import columns

HERE = Path(__file__).resolve().parent
TABLE = HERE/'extended.json'
EXTRA = (13., 18., 25., 34., 46., 62., 84., 115.)
# None of these pairs are nodes in the interpolation table.
TESTS = ((21.5, .125), (22.5, .18), (22.5, 1.3), (22.5, 3.2), (22.8, 6.3),
         (16., 11.), (28., 16.), (21., 28.), (23., 44.), (31., 55.), (46., 75.), (18., 98.))


def baseline():
    old = ref.read(ref.check(ref.FLUX, ref.PINS[ref.FLUX]))
    ref.check(ref.FLUX.with_suffix('.py'), old['producer'])
    for name, h in old['inputs']['files'].items():
        ref.check(ref.ROOT/name, h)
    return old


def extend(old, rows):
    methane = old['methane']
    nitrous = old['nitrous'] + list(EXTRA)
    values = {(x['ch4'], x['n2o']):x['retained'] for x in old['forcing']
              if x['ch4'] in methane and x['n2o'] in nitrous}
    for r in rows:
        k = r['ch4'], r['n2o']
        if k in values:
            assert abs(r['retained']-values[k]) < 1.e-6
        else:
            values[k] = r['retained']
    return dict(methane=methane, nitrous=nitrous, forcing=[
        dict(ch4=m, n2o=n, retained=values[m,n]) for m,n in product(methane,nitrous)])


def build():
    old = baseline()
    inputs, _ = columns.inputs()
    assert old['inputs'] == inputs
    columns.gas.register()
    profile = columns.SCENARIO.column(inputs['start_K'], columns.SCENARIO.longwave_levels)
    pairs = [(0., 0.), (1.87, .1), (22., .1), (22., 9.), *product(old['methane'], EXTRA), *TESTS]
    result = columns.fluxes(profile, pairs, 4)
    zero, design, *other = result['cases']
    assert abs(zero['outgoing']-old['baseline']) < 1.e-6
    rows = [dict(ch4=r['ch4_ppm'], n2o=r['n2o_ppm'], retained=zero['outgoing']-r['outgoing'])
            for r in other]
    grid = extend(old, rows[:-len(TESTS)])
    errors = [ref.interpolate(grid, r['ch4'], r['n2o'])-r['retained'] for r in rows[-len(TESTS):]]
    assert max(map(abs,errors)) < .1
    return dict(schema='terluna.research.starting-spectrum/1', producer=ref.sha(Path(__file__)),
                parent=ref.sha(ref.FLUX), baseline=zero['outgoing'],
                design=zero['outgoing']-design['outgoing'], rows=rows, errors=errors,
                evidence='Same prescribed 400 ppm CO2 column, layer structure and spectral inputs as the parent.',
                reading_rule='Two overlap nodes, extension and twelve withheld pairs. Gas levels in dry ppm. '
                             'Fluxes in W/m², errors are interpolated minus direct retention.')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run with assertions')
    out = build()
    dest = Path('extended.json')
    with dest.open('x') as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write('\n')
    print('Largest check error', max(map(abs,out['errors'])))
    print(ref.sha(dest))
