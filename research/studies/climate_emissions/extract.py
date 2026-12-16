"""Recover matched land and water observations from the ten unmodified coupled years."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
COVER = HERE.parent/'initial_cover'
PAIR = '3eaaa60d066788039956f94ef4bb660385964be0344404fd8d23a11a713d03fd'
GRID = {'RF.data': '832b46e07c53b65c691f2a39f90781979f17e0e8eef33c599d7d3080a9d041a1',
        'hFacC.data': '88e2ac11bd91623bd68626a3c64fe5c3c16a2980b7e84624cba7b6d099b481fb'}
SHAPE = (32, 64)


def digest(path):
    with path.open('rb') as f:
        return file_digest(f, 'sha256').hexdigest()


def checked(path, expected):
    if digest(path) != expected:
        raise ValueError(f'Wrong input {path}')
    return path


def read(path):
    return json.loads(path.read_bytes())


def land_fields(path):
    """ExoPlaSim native sequential records in this run. Preserve every interval."""
    arrays = {n: [] for n in (139, 140, 167, 172, 183, 210)}
    with path.open('rb') as src:
        while block := src.read(40):
            size, code, level, _, _, nx, ny, step, _, end = np.frombuffer(block, '<i4')
            assert size == end == 32
            nb = src.read(4)
            count = int.from_bytes(nb, 'little')
            if code in arrays:
                assert level == 0 and (ny, nx) == SHAPE and count == 8192
                assert step == (len(arrays[code])+1)*143-1
                arrays[code].append(np.frombuffer(src.read(count), '<f4').reshape(SHAPE))
            else:
                src.seek(count, 1)
            assert src.read(4) == nb and count > 0
    assert all(len(a) == 120 for a in arrays.values())
    return {k: np.stack(v) for k, v in arrays.items()}


def water_fields(folder, tag, record, basin):
    """Match the mean upper four metres with interval-end profiles and original bottom."""
    salt = read(checked(folder/f'salt.{tag}.json', record['salt']))
    assert abs(salt['sp_end']-35) < .001
    native = checked(folder/f'series.{tag}', record['series'])
    data = np.memmap(native, dtype='>f8', mode='r').reshape(-1, *SHAPE)[17:].reshape(120, 28, *SHAPE)
    surface, deep = data[:, 9], data[:, 13:]
    south = basin == 143
    np.testing.assert_allclose(surface[:, south].min(), salt['min_interval_c'])
    np.testing.assert_allclose(deep[:, 0, south].min(), salt['min_surface_c'])
    for f, expected in GRID.items():
        checked(folder/f, expected)
    wet = np.fromfile(folder/'hFacC.data', '>f8').reshape(15, 34, 64)[:, -2:0:-1]
    edge = -np.fromfile(folder/'RF.data', '>f8')
    np.testing.assert_array_equal(edge[:2], [0, 4])
    np.testing.assert_array_equal(wet[0], basin > 0)
    depth = (np.diff(edge)[:, None, None]*wet).sum(axis=0)
    water = basin > 0
    level = (wet[:, water] > 0).sum(axis=0)-1
    profile = deep[:, :, water]
    bottom = profile[:, level, np.arange(len(level))]
    assert np.all(wet[:, water][level, np.arange(len(level))] > 0)
    return dict(water_C=surface[:, water], bed_C=bottom, depth_m=depth[water],
                profile_C=profile.mean(axis=0), fraction=wet[:, water], edge_m=edge,
                salt_sp=salt['surface_mean'])


def extract(agents, out):
    parent = read(checked(COVER/'paired_sources.json', PAIR))
    start = read(checked(COVER/'cover_inputs.json', parent['parent']))
    history = parent['cases']['natural']
    assert [v['year'] for v in history] == list(range(80, 90))
    assert all(a['end'] == b['start'] and a['ocean_at_end'] == b['ocean_at_start']
               for a, b in zip(history, history[1:]))
    out.mkdir()
    weights = np.broadcast_to(np.polynomial.legendre.leggauss(32)[1][::-1, None]/128, SHAPE)
    index = dict(schema='terluna.research.emissions-extract/1', producer=digest(Path(__file__)),
                 parents=[PAIR, parent['parent']], grid=GRID, map=start['producer']['map.npz'],
                 years=[], evidence='Model output in 120 intervals per year. Water profiles are samples.',
                 reading_rule='Land cells have basin zero. Negative body means lake. Temperatures in Celsius.')
    for record in history:
        year = record['year']
        tag = f'{year:05d}'
        arch = agents/(start if year == 80 else parent)['run']
        folder = arch/'runs/natural'
        setting = read(folder/'input.json')
        assert setting['case'] == 'natural' and setting['exe'] == start['atmosphere']
        with np.load(checked(arch/'map.npz', index['map'])) as grid:
            body, basin = grid['body'], grid['basin']
        np.testing.assert_array_equal(body == 0, basin == 0)
        assert np.all(body[basin == 143] == 3934)
        land = basin == 0
        yr = read(folder/f'year.{tag}.json')
        assert yr['year'] == year and yr['sha256']['MOST'] == record['raw']
        atm = land_fields(checked(folder/f'MOST.{tag}', record['raw']))
        np.testing.assert_array_equal(atm[172], np.broadcast_to(land, atm[172].shape))
        with np.load(checked(arch/f'reduced/natural.{tag}.npz', yr['reduction'])) as data:
            np.testing.assert_allclose(atm[139].mean(axis=0, dtype=float), data['m_ts'], atol=1.e-5, rtol=0)
            np.testing.assert_allclose(atm[210].mean(axis=0, dtype=float), data['m_sic'], atol=1.e-6)
            np.testing.assert_allclose(np.sum(data['m_ts']*weights), record['global_K'], atol=1.e-6, rtol=0)
            pressure = data['m_ps'][~land]
        assert 90000 < pressure.min() < 150000
        fields = dict(area=weights, body=body, basin=basin, pressure_Pa=pressure,
                      water_store_m=atm[140][:, land], air_C=atm[167][:, land].astype(float)-273.15,
                      soil_C=atm[183][:, land].astype(float)-273.15, ice=atm[210][:, ~land],
                      **water_fields(folder, tag, record, basin))
        assert all(np.isfinite(v).all() for v in fields.values())
        assert fields['water_store_m'].min() >= 0 and fields['water_store_m'].max() <= .50001
        dest = out/f'climate_{year-60}.npz'
        np.savez_compressed(dest, **fields)
        index['years'].append(dict(year=year-60, archive=arch.name, file=dest.name, sha256=digest(dest),
                                   settings=digest(folder/'input.json'), reduction=yr['reduction'],
                                   weather=record['raw'], ocean=record['series'], salt=record['salt'],
                                   surface_K=record['global_K']))
        print(year-60, record['global_K'], pressure.mean(), fields['salt_sp'], flush=True)
    (out/'climate_inputs.json').write_text(json.dumps(index, indent=2)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('agents', type=Path)
    p.add_argument('out', type=Path)
    args = p.parse_args()
    if not __debug__:
        raise ValueError('Enable numerical checks')
    extract(args.agents, args.out)
