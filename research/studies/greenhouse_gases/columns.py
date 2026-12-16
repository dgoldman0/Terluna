"""Recalculate trace-gas forcing on GEEKOM using the archived line-by-line model."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import platform
import time

import numpy as np
import scipy

from atmosphere.radiative_convective import reduced_gases as gas

ROOT = Path(__file__).resolve().parents[3]
SPECTRA = ROOT/'atmosphere/radiative_convective'
SOURCE = ROOT/'research/studies/initial_cover/paired_sources.json'
OLD = SPECTRA/'results/reduced_gases.json'
PINS = {SOURCE: '3eaaa60d066788039956f94ef4bb660385964be0344404fd8d23a11a713d03fd',
        OLD: 'db883e4fa1cbac6d26526af5a979c30ce49e73af26c1b8c5ea39334ce61e3167'}
SCENARIO = gas.SCENARIOS['moon_12atm']
OFFSETS = (0., 2., 3.)
LEVELS = (1.01, 1.75, 1.8663, 2.16, 2.78, 2.9, 3.4)
PAIRS = ((0., 0.), (.3, .03), (0., .1), (1.8663, 0.), (3.4, 0.)) + tuple((m, .1) for m in LEVELS)


def inputs():
    """Check the original program and every external input before using spectral caches."""
    for f, expected in PINS.items():
        assert gas.digest(f) == expected, f
    previous = json.loads(OLD.read_bytes())
    for name, expected in (previous['producer']['files'] | previous['producer']['inputs']).items():
        path = (SPECTRA if name.startswith('inputs/') else ROOT)/name
        assert gas.digest(path) == expected, path
    files = [*PINS, *[ROOT/k for k in previous['producer']['files']], SPECTRA/'shortwave.py',
             SPECTRA/'fetch_inputs.py', ROOT/'shared/external_inputs.py', ROOT/'shared/constants.py',
             ROOT/'shared/constants.json', SPECTRA/'inputs.json', SPECTRA/'inputs_added.json',
             Path(__file__).resolve()]
    external = gas.input_records()
    for name, expected in external.items():
        assert gas.digest(SPECTRA/'inputs'/name) == expected, name
    parent = json.loads(SOURCE.read_bytes())
    state = parent['cases']['natural'][-1]
    assert state['year'] == 89
    return dict(files={str(f.relative_to(ROOT)): gas.digest(f) for f in files},
                spectra=external, year=state['year']-60, raw=state['raw'], start_K=state['global_K'],
                archive=parent['run']), previous


def fluxes(column, pairs, processes):
    cfg = replace(gas.optics.LONGWAVE, processes=processes)
    nu, base = gas.optics.optical_depth(column, cfg)
    fields = []
    for name in ('CH4', 'N2O'):
        grid, tau = gas.per_ppm(column, name, cfg)
        np.testing.assert_array_equal(grid, nu)
        fields.append(tau)
    assert all(np.isfinite(x).all() and x.min() >= 0 for x in (base, *fields))
    cases = []
    k = gas.tropopause_level(column)
    for ch4, n2o in pairs:
        up, down = gas.fluxes(column, nu, base+ch4*fields[0]+n2o*fields[1])
        assert down[-1] == 0 and np.isfinite([up, down]).all()
        cases.append(dict(ch4_ppm=ch4, n2o_ppm=n2o, outgoing=float(up[-1]),
                          tropopause_down=float(down[k]-up[k]),
                          surface_down=float(down[0]), surface_up=float(up[0])))
        print('ppm', ch4, n2o, 'outgoing', round(float(up[-1]), 7), flush=True)
    return dict(surface_K=float(column['t_k'][0]), pressure_Pa=float(column['p_pa'][0]),
                reference_Pa=float(column['p_pa'][k]), layers=len(column['t_k'])-1, cases=cases)


def metadata(sources, processes):
    return dict(schema='terluna.research.trace-gas-columns/1', sources=sources, processes=processes,
                software=dict(python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__),
                units='Dry volume ppm, longwave fluxes in W/m2. Tropopause down is net downward.',
                evidence='Prescribed profiles. Instantaneous clear-sky radiation at fixed temperatures. '
                         'No gas shortwave absorption, chemistry, cloud response or ocean adjustment.')


def run(dest, processes):
    sources, previous = inputs()
    gas.register()
    dest.mkdir()
    result = metadata(sources, processes)
    result['profiles'] = []
    result['method'] = 'Original moist adiabat, prescribed humidity, 200 K upper atmosphere.'
    for shift in OFFSETS:
        start = time.monotonic()
        t = sources['start_K'] + shift
        print('Computing', t, 'K', flush=True)
        row = fluxes(SCENARIO.column(t, SCENARIO.longwave_levels), PAIRS, processes)
        row['offset_K'] = shift
        row['seconds'] = time.monotonic()-start
        result['profiles'].append(row)
        (dest/f'plus{int(shift)}.json').write_text(json.dumps(row, indent=2)+'\n')
        print('Finished offset', shift, row['seconds'], flush=True)
    # A previously published column is the regression control, outside the new series.
    k = '290'
    old = previous['columns']['moon_12atm'][k]
    control = fluxes(SCENARIO.column(float(k), SCENARIO.longwave_levels),
                     [(0., 0.), (1.8663, .1), (3.4, .1)], processes)
    a, b, c = control['cases']
    errors = [a['outgoing']-old['olr_w_m2']]
    for x in (b, c):
        original = old['both'][f"{x['ch4_ppm']}+0.1"]
        errors.extend([a['outgoing']-x['outgoing']-original['toa'],
                       x['tropopause_down']-a['tropopause_down']-original['tropopause']])
    result['control'] = dict(**control, max_error_W_m2=max(map(abs, errors)))
    print('290 K control errors', errors)
    assert result['control']['max_error_W_m2'] < 1.e-5
    (dest/'columns.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--processes', type=int, default=6)
    args = parser.parse_args()
    if not __debug__ or not 1 <= args.processes <= 16:
        raise ValueError('Enable assertions and use 1 to 16 processes')
    run(args.dest, args.processes)
