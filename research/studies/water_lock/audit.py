"""Reconstruct convergence and check year-to-year continuity from the research drive."""
import argparse
import json
import re
from pathlib import Path

import numpy as np

if __package__:
    from .combine import digest, read
    from .methane_forcing import advance, verify_spectrum
else:
    from combine import digest, read
    from methane_forcing import advance, verify_spectrum

HERE = Path(__file__).resolve().parent
TARGET = 287.52


def review(rows):
    if len(rows) != 20 or [r['year']-rows[0]['year'] for r in rows] != list(range(20)):
        raise ValueError('A complete sequence of twenty years is required')
    def x(key):
        return np.array([r[key] for r in rows])
    def trend(key):
        t = np.arange(20)-9.5
        return float(t @ x(key)/(t @ t))
    temperature = float(x('temperature_K').mean())
    net = float(x('net_W_m2').mean())
    tests = dict(temp_trend=trend('temperature_K'), net_trend=trend('net_W_m2'),
                 storage=float(x('ocean_W_m2').mean()), deep=float(x('deep_W_m2').mean()))
    passed = all(abs(v) <= limit for v, limit in zip(tests.values(), (.005, .02, 1., 1.), strict=True))
    return dict(first=rows[0]['year'], last=rows[-1]['year'], **tests, temperature_K=temperature,
                net_W_m2=net, ch4_change_ppm=rows[-1]['end_ppm']-rows[0]['start_ppm'],
                passed=passed, near_target=abs(temperature-TARGET) <= .1, small_imbalance=abs(net) <= 1.,
                eligible=passed and abs(net) <= 1. and abs(temperature-TARGET) <= .1)


def audit(root, last):
    native = read(root/'native.json')
    verify_spectrum(read(root/'spectra.json', native['spectra']))
    rates = read(HERE/'rates.json', native['rates'])
    control = read(root/'replay.json')
    pair = read(HERE.parent/'initial_cover/paired_sources.json', rates['state'])
    original = pair['cases']['natural'][-1]
    assert control['parent'] == rates['state']
    assert control['files'] == {'MOST.00089': original['raw'], 'MOST_REST.00089': original['end'],
                                'series.00089': original['series'], 'MOST_ICE.00089': original['ice'],
                                **original['ocean_at_end']}
    build = read(root/'build.json', control['build'])
    assert build['water.inc'] == native['source'] == digest(HERE/'water.inc')
    warm = root/'runs/warm'
    prior = original['end']
    ocean = original['ocean_at_end']
    ppm = rates['initial_ppm']
    seconds = float(re.search(r'\bSIDEREAL_YEAR\s*=\s*([0-9.]+)', (warm/'planet_namelist').read_text())[1])
    rows, windows = [], []
    for year in range(29, last+1):
        case = 'control' if year == 29 else 'warm'
        tag = f'{year+60:05d}'
        folder = root/'runs'/case
        path = root/f'water/{case}.{tag}.json'
        water = read(path)
        packed = read(root/f'water/{case}.{tag}/packed.json')
        assert {k.removesuffix('.zst'): v['unpacked'] for k, v in packed.items()} == water['streams']
        assert len(packed) == 16
        assert water['code'] == digest(HERE/'vertical_water.py')
        assert water['blocks'] == 1320 and water['year'] == year+60
        if year == 29:
            start = water['first_step']
        assert water['first_step'] == start+17160*(year-29)
        assert digest(path.with_suffix('.npz')) == water['atlas']
        y = read(folder/f'year.{tag}.json', water['source'])
        assert digest(root/f'reduced/{case}.{tag}.npz') == y['reduction']
        with np.load(root/f'reduced/{case}.{tag}.npz') as fields:
            w = fields['weight']
            np.testing.assert_allclose(np.average(fields['m_ts'], weights=w), y['temperature'], atol=1.e-10)
            np.testing.assert_allclose(np.average(fields['m_top_sw']+fields['m_top_lw'], weights=w), y['net'],
                                       atol=1.e-10)
        a = read(folder/f'ocean.{tag}.json')
        b = read(folder/f'salt.{tag}.json')
        assert y['sha256']['MOST_REST'] == a['atmosphere']
        assert a['steps'] == 17160 and abs(a['residual_w_m2']) < .15 and a['max_water_m_s'] < 1.e-11
        assert b['salt_relative_max'] < 1.e-7
        heat = b['layers']['storage_w_m2']
        assert abs(sum(heat)-a['w_m2']) < .15
        if year == 29:
            assert a['pickup'] == ocean and a['atmosphere'] == prior
            assert not water['top_W_m2'] and y['temperature'] == rates['start_K']
            gas = dict(start_ppm=0., end_ppm=0., clipped=False)
        else:
            assert y['initial'] == prior and a['initial'] == ocean
            previous = rows[-1]
            assert abs(b['layers']['all_start_c']-previous['water_end_C']) < 1.e-8
            gas = read(folder/f'methane.{tag}.json')
            assert gas['table'] == digest(folder/f'trace.{tag}.dat')
            assert gas['water'] == digest(path)
            assert gas['start_ppm'] == ppm and gas['top_W_m2'] == water['top_W_m2']
            expected = advance(ppm, y['temperature'], rates, seconds)
            for key, value in expected.items():
                assert gas[key] == value, (year, key)
            ppm = gas['end_ppm']
        prior, ocean = a['atmosphere'], a['pickup']
        errors = water['checks_mm_day']
        closure = max(errors[k] for k in ('liquid', 'solid', 'column'))
        assert closure < 1.e-9
        rows.append(dict(year=year, temperature_K=y['temperature'], net_W_m2=y['net'],
                         ocean_W_m2=sum(heat), deep_W_m2=heat[2], water_end_C=b['layers']['all_end_c'],
                         ground_mm_day=y['rain'], start_ppm=gas['start_ppm'], end_ppm=gas['end_ppm'],
                         held_rate_endpoint=gas['clipped'], trace_W_m2=water['top_W_m2'],
                         water_error_mm_day=closure, surface_error_mm_day=errors['surface'],
                         integration_seconds=y['seconds'], bytes=sum(v['bytes'] for v in packed.values()),
                         water_record=digest(path), raw_weather=y['sha256']['MOST'],
                         ocean_record=digest(folder/f'ocean.{tag}.json'), atmosphere_end=prior))
        if year > 29 and (year-29) % 20 == 0:
            window = review(rows[-20:])
            check = read(root/f'review.{year+60}.json')
            for key, value in window.items():
                offset = 60 if key in ('first', 'last') else 0
                assert abs(check[key]-value-offset) < 1.e-9, (year, key)
            windows.append(window)
    return dict(schema='terluna.water-lock.audit/1', target_K=TARGET, parent=rates['state'],
                script=digest(Path(__file__)), remote='terluna_lock_20261218_fp5vEqTC', archive=root.name,
                producer=dict(atmosphere=build['plasim.x'], sea=read(warm/'sea.json')['ocean'],
                              projection=digest(root/'spectra.json'), smoke=digest(root/'native.json')),
                years=rows, reviews=windows,
                evidence='Simulated annual values. Year 29 is a control. Only complete warm windows test convergence.',
                reading_rule='Coupled years, downward net flux positive. Ocean heat storage uses wet area. '
                             'Methane is updated from annual global temperature with endpoint holding outside 0 to +3 K.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path)
    p.add_argument('last', type=int)
    a = p.parse_args()
    print(json.dumps(audit(a.archive, a.last), indent=2, allow_nan=False))
