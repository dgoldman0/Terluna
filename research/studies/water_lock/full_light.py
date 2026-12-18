"""Compare equal, consecutive full-light windows with the same methane law."""
import argparse
import json
from pathlib import Path

import numpy as np

from research.studies.water_lock import audit, combine

HERE = Path(__file__).resolve().parent


def water(root, first, last, rows):
    record = root/f'altitudes_{first}_{last}.json'
    meta = combine.read(record)
    path = record.with_suffix('.npz')
    assert meta['records'] == [r['water_record'] for r in rows]
    assert meta['script'] == combine.digest(HERE/'flight_heights.py')
    assert combine.digest(path) == meta['sha256']
    with np.load(path) as f:
        dry = f['dryland']
        assert dry.sum() == meta['dry_cells']
        np.testing.assert_array_equal(dry, f['land'] & (f['ground'] < .1))
        np.testing.assert_allclose(np.average(f['ground'], weights=f['weight']),
                                   np.mean([r['ground_mm_day'] for r in rows]), rtol=1.e-6)
        w = f['weight'][dry]
        def mean(x):
            return np.average(x[:, dry], weights=w, axis=1)
        columns = {k: mean(f[k]) for k in meta['interval']}
        for k in columns:
            np.testing.assert_allclose(columns[k], meta['interval'][k], rtol=1.e-10, atol=1.e-15)
        peaks = mean(f['longest'])*6.5/24
        counts = mean(f['starts'])/(last-first+1)
        profiles = []
        for i, h in enumerate(f['height_km']):
            v = {k: float(values[i]) for k, values in columns.items()}
            profiles.append(dict(height_km=float(h), **v, mean_longest_gap_days=float(peaks[i]),
                                 starts_per_year=float(counts[i])))
        return dict(land_fraction=float(w.sum()/f['weight'][f['land']].sum()),
                    dry_ground_mm_day=float(np.average(f['ground'][dry], weights=w)),
                    receipt=combine.digest(record), profiles=profiles)


def summary(root, last):
    if last not in (49, 69, 89, 109, 129):
        raise ValueError('Only publish complete 20-year groups')
    review = root/f'audit{last}.json'
    weather = root/f'local{last}.json'
    climate = combine.read(review)
    local = combine.read(weather)
    assert climate['script'] == combine.digest(HERE/'audit.py')
    for name, h in local['producer'].items():
        path = HERE/name
        if not path.exists():
            path = HERE.parent/'climate_emissions'/name
        assert combine.digest(path) == h
    initial, *rows = climate['years']
    assert initial['year'] == 29 and rows[-1]['year'] == last
    assert len(rows) == len(local['rows']) == last-29
    full = combine.read(root/'runs/warm/input.json')['inputs']['planet_namelist']
    assert combine.digest(root/'runs/warm/planet_namelist') == full
    assert combine.digest(root/'runs/control/planet_namelist') == full
    assert 'GSOL0 = 1236.1201775833852' in (root/'runs/warm/planet_namelist').read_text()
    for r, b in zip(rows, local['rows'], strict=True):
        assert b['year'] == r['year'] and b['recorded_ppm'] == r['end_ppm']
        assert b['source_weather'] == r['raw_weather'] and b['temperature_K'] == r['temperature_K']
        assert r['held_rate_endpoint'] == (b['reference_shift_K'] < 0)
    windows = []
    for idx, first in enumerate(range(30, last+1, 20)):
        group = rows[20*idx:20*(idx+1)]
        measured = audit.review(group)
        assert measured == climate['reviews'][idx]
        end = first+19
        data = combine.read(root/f'sky{end}.json')
        assert data['coupled_years'] == [first, end]
        assert data['producer']['atmosphere'] == climate['producer']['atmosphere']
        assert [r['source'] for r in data['years']] == [r['water_record'] for r in group]
        assert abs(data['temperature_K']-measured['temperature_K']) < 1.e-9
        assert data['sha256'] == combine.digest(root/f'sky{end}.npz')
        last_gas = local['rows'][20*(idx+1)-1]
        windows.append(dict(first=first, last=end, climate=measured,
                            stable_with_full_light=measured['passed'] and measured['small_imbalance'],
                            last_K=group[-1]['temperature_K'], warmest_K=max(r['temperature_K'] for r in group),
                            warming_K=measured['temperature_K']-initial['temperature_K'],
                            mean_trace_W_m2=float(np.mean([r['trace_W_m2'] for r in group])),
                            ground_mm_day=data['ground_mm_day'], atlas=data['sha256'],
                            viewer=combine.digest(root/f'sky{end}.html'), water=water(root, first, end, group),
                            last_methane=last_gas, days=(end-first+1)*357.5))
    warmest = max(rows, key=lambda x: x['temperature_K'])
    return dict(schema='terluna.water-lock.full-light/1', archive=root.name, remote=climate['remote'],
                producer=dict(script=combine.digest(Path(__file__)), **climate['producer']),
                audit=combine.digest(review), biology=combine.digest(weather), illumination=full,
                reference_K=initial['temperature_K'], comparison_K=audit.TARGET, years=len(rows),
                year_of_maximum=warmest['year'], peak_K=warmest['temperature_K'],
                max_closure_mm_day=max(x['water_error_mm_day'] for x in rows),
                max_ground_error_mm_day=max(x['surface_error_mm_day'] for x in rows),
                compressed_bytes=sum(r['bytes'] for r in rows), windows=windows,
                evidence='Coupled climate at constant full shield light. The temperature comparison is independent '
                         'of stability. Only the recorded methane inventory affected the radiation.',
                reading_rule='Coupled years. For each window select dry land anew below 0.1 mm per Earth day. '
                             'Dry contributions average over all intervals. Altitudes are above sea level. '
                             'Heat storage uses ocean area. Global net flux is positive downward.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('last', type=int)
    args = parser.parse_args()
    print(json.dumps(summary(args.archive, args.last), indent=2, allow_nan=False))
