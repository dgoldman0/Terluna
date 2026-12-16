"""On GEEKOM, recover complete months from the two saved trajectories.

The annual receipts bind the coupled state to the raw files. The compact
record keeps air at surface pressure (167), precipitation and solar phase.
"""
from pathlib import Path
import argparse
import hashlib
import json
import struct

import numpy as np

from extend import AGENTS, PINS, SOURCES, sha

if not __debug__:
    raise RuntimeError('Keep integrity checks enabled')

TAG = 'terluna_seasons_20261216_1HZV0aVC'
GRID = '62a2c910752403d7e889f606a28501148c0e308e72ae100957e7f7ca83c762c3'
SEA = '2122a89b59da1825e23db28efc3be0c5058ed76812f38833b9ce9998918fd79c'
INTERVAL_H = 71.5
START = 61


def fields(path, expected):
    """Read PlaSim grid fields using the same record layout as regional warmth."""
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == expected
    wanted = {k: [] for k in (139, 142, 143, 167, 172, 178, 203)}
    pos = 0
    while pos < len(data):
        header = struct.unpack_from('<11i', data, pos)
        size = header[10]
        assert header[0] == header[9] == 32 and size > 0
        assert struct.unpack_from('<i', data, pos + 44 + size)[0] == size
        if header[1] in wanted:
            rows = wanted[header[1]]
            assert header[5:8] == (64, 32, 143 * (len(rows) + 1) - 1) and size == 8192
            rows.append(np.frombuffer(data, '<f4', 2048, pos + 44).reshape(32, 64))
        pos += 48 + size
    assert pos == len(data) and all(len(rows) == 120 for rows in wanted.values())
    return {k: np.stack(v).astype(float) for k, v in wanted.items()}


def read(path):
    return json.loads(path.read_text())


def recover_year(folder, year, basin, weights, last):
    k = f'{year:05d}'
    path = folder / 'runs/basin'
    air, ocean, salt = [read(path / f'{name}.{k}.json') for name in ('year', 'ocean', 'salt')]
    w = folder / f'weather/basin.{k}.npz'
    receipt = read(w.with_suffix('.json'))
    reduction = folder / f'reduced/basin.{k}.npz'
    assert air['year'] == ocean['year'] == receipt['year'] == year
    assert sha(w) == receipt['file'] and sha(reduction) == air['reduction'] == receipt['reduction']
    assert sha(path / f'MOST_REST.{year-1:05d}') == air['initial'] == last['atmosphere']
    assert sha(path / f'MOST_REST.{k}') == air['sha256']['MOST_REST'] == ocean['atmosphere']
    assert ocean['steps'] == 17160 and ocean['initial'] == last['pickup']
    for name, digest in ocean['pickup'].items():
        assert sha(path / name) == digest
    assert sha(path / f'data.{k}') == ocean['data']
    assert sha(path / f'series.{k}') == ocean['series']
    assert sha(path / f'MOST_DIAG.{k}') == air['sha256']['MOST_DIAG']
    assert abs(ocean['residual_w_m2']) < .15 and ocean['max_water_m_s'] < 1e-11
    assert salt['salt_relative_max'] < 1e-7 and salt['min_surface_c'] > 0
    assert abs(sum(salt['layers']['storage_w_m2']) - ocean['w_m2']) < 1e-7
    series = np.memmap(path / f'series.{k}', dtype='>f8', mode='r').reshape(-1, 32, 64)
    exchange = series[17:].reshape(120, 28, 32, 64)
    assert np.all(exchange[:, 7, basin == 143] == 0.)  # no ice heat adjustment in saline sea
    assert air['sha256']['MOST'] == receipt['source']
    g = fields(path / f'MOST.{k}', receipt['source'])
    assert np.all((g[172] < .5) == (basin > 0))
    assert np.isfinite(g[167]).all() and g[167].min() > 100 and g[167].max() < 400
    with np.load(w) as raw, np.load(reduction) as r:
        np.testing.assert_array_equal(g[139], raw['ts'])
        np.testing.assert_array_equal(r['land'] > .5, basin == 0)
        assert not raw['ice'][:, basin == 143].any()
        rain = raw['rain'].astype(float)
        beam = raw['beam'].astype(float)
        np.testing.assert_allclose((g[142] + g[143]) * 86400000, rain, atol=1e-6, rtol=2e-7)
        np.testing.assert_allclose(rain.mean(0), r['m_rain'], atol=1e-6, rtol=2e-7)
        np.testing.assert_allclose(g[178] - g[203], beam, atol=1e-4, rtol=1e-7)
        assert np.isfinite(rain).all() and rain.min() >= 0.
        assert abs(np.average(g[139].mean(0), weights=weights) - air['temperature']) < 1e-4
        dark = np.cos(raw['phase'][:, None, :]) < 0
        site = g[167][:, 13, 56]
        site_dark = dark[:, 0, 56]
    monthly = g[167].reshape(12, 10, 32, 64).mean(1)
    water = rain.reshape(12, 10, 32, 64).sum(1) * INTERVAL_H / 24
    delta = np.sum(beam * weights * np.sign(np.arange(32)[::-1, None] - 15.5), axis=(1, 2))
    phase = delta.reshape(12, 10).mean(1)
    # Rotate complete cycles by the brightest northern half year. Its
    # calendar position advances as the output year slips against the orbit.
    first = int(np.argmax([np.roll(phase, -i)[:6].sum() for i in range(12)]))
    assert min(np.roll(phase, -first)[:6]) > max(np.roll(phase, -first)[6:])
    row = dict(year=year, first_cycle=first+1, start=air['initial'], end=ocean['atmosphere'],
               raw=receipt['source'], weather=receipt['file'], reduction=receipt['reduction'],
               ocean=sha(path / f'ocean.{k}.json'), atmosphere=sha(path / f'year.{k}.json'),
               salt=sha(path / f'salt.{k}.json'), series=ocean['series'], data=ocean['data'],
               heat_error_W_m2=ocean['residual_w_m2'], water_error_m_s=ocean['max_water_m_s'],
               relative_salt_error=salt['salt_relative_max'], min_saline_surface_C=salt['min_surface_c'],
               seconds=air['seconds'], global_surface_K=air['temperature'], net_W_m2=air['net'],
               water_storage_W_m2=ocean['w_m2'], deep_storage_W_m2=salt['layers']['storage_w_m2'][-1],
               site_day_K=float(site[~site_dark].mean()), site_night_K=float(site[site_dark].mean()))
    return monthly, water, phase, row, ocean


def recover(tag, last, dest):
    dest.mkdir(exist_ok=True)
    records, arrays = {}, {}
    for label in SOURCES:
        folder = AGENTS / (tag + '_' + label)
        assert sha(folder / 'map.npz') == GRID
        with np.load(folder / 'map.npz') as z:
            basin = z['basin']
        arrays['basin'] = basin
        weights = np.broadcast_to(np.polynomial.legendre.leggauss(32)[1][::-1, None] / 128, basin.shape)
        path = folder / 'runs/basin'
        conf = read(path / 'input.json')
        assert sha(path / 'input.json') == PINS[label][0] and sha(path / 'sea.json') == SEA
        assert conf['mode'] == (1 if label == 'reference' else 2)
        prior = dict(atmosphere=conf['inputs']['MOST_REST.00060'], pickup={})
        years, temperature, precipitation, light = [], [], [], []
        for year in range(START, last+1):
            t, p, s, r, prior = recover_year(folder, year, basin, weights, prior)
            years.append(r)
            temperature.append(t)
            precipitation.append(p)
            light.append(s)
        for name, values in [('air_K', temperature), ('rain_mm', precipitation), ('north_minus_south_W_m2', light)]:
            arrays[label + '_' + name] = np.stack(values)
        records[label] = dict(years=years, source=SOURCES[label], archive=folder.name, mode=conf['mode'],
                              settings=sha(path / 'input.json'), driver=sha(folder / 'extend.py'),
                              trend=read(path / 'window.00080.json') if last == 80 else None)
        print(label, len(years), 'annual chains verified', flush=True)
    assert all(a['data'] == b['data'] for a, b in zip(records['reference']['years'], records['ascent']['years']))
    out = dest / 'monthly.npz'
    np.savez_compressed(out, **arrays)
    meta = dict(schema='terluna.research.coupled-seasons/1', producer=dict(file='recover.py',
                sha256=sha(Path(__file__)), grid=GRID, ocean_config=SEA), cases=records,
                evidence='Coupled model output during ocean adjustment. Each case has one trajectory.',
                reading_rule='Air diagnostic 167 in K and precipitation in mm per 715 h cycle, native order. '
                             'First cycle numbers start at one. Rotate each year before combining cycles. '
                             'Basin zero is land. Light contrast per unit global area.',
                sha256=sha(out))
    (dest / 'coupled_seasons.json').write_text(json.dumps(meta, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    arg = argparse.ArgumentParser()
    arg.add_argument('--tag', default=TAG)
    arg.add_argument('--last', type=int, choices=range(62, 81), default=80)
    arg.add_argument('--dest', type=Path, default=Path('extract'))
    args = arg.parse_args()
    recover(args.tag, args.last, args.dest)
