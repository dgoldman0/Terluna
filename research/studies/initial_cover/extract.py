"""On GEEKOM, audit the six starts and save regional fields from completed runs."""
import argparse
import json
from pathlib import Path

import numpy as np

from experiment import CASES, MANIFEST, archive, check, digest, field, initial, masks, read

ROOT = Path(__file__).resolve().parent
HOURS = 71.5
SEA = '2122a89b59da1825e23db28efc3be0c5058ed76812f38833b9ce9998918fd79c'


def ice_record(path, start, end, lake):
    """Include both exact boundaries and the native 16-hour samples."""
    def counter(data):
        i = data.index(b'naccuice'.ljust(16)) + 24
        return int.from_bytes(data[i:i+4], 'little')

    offset = counter(start)
    n, remainder = divmod(offset+17160, 32)
    assert 0 <= offset < 32 and remainder == counter(end)
    records = np.memmap(path, mode='r', dtype='<i4').reshape(n, 24, 2060)
    for pos, expected in [(0, 32), (9, 32), (10, 8192), (-1, 8192), (5, 64), (6, 32)]:
        assert np.all(records[:, :, pos] == expected)
    assert np.all(records[:, 10, 1] == 711)
    h = records[:, 10, 11:-1].view('<f4')[:, lake.ravel()]
    assert np.isfinite(h).all() and np.all(h >= 0.)
    steps = np.r_[0, np.arange(1, n+1)*32-offset, 17160]
    return steps / 2, np.vstack((field(start, 'xiced')[lake], h, field(end, 'xiced')[lake]))


def case_data(name, src, case, basin, lake, shore, pc):
    folder = ROOT/'runs'/name
    assert (ROOT/(name+'.exit')).read_text().strip() == '0'
    parent = src/'runs/basin'
    conf = read(folder/'input.json')
    assert conf['mode'] == 2 and conf['experiment'] == digest(ROOT/'experiment.py')
    original = read(check(parent/'input.json', case['settings']))['inputs']
    expected = {k: h for k, h in original.items() if k != 'MOST_REST.00060'}
    assert {k: v for k, v in conf['inputs'].items() if k != 'MOST_REST.00079'} == expected
    sea = read(check(folder/'sea.json', SEA))
    previous, archived = case['years'][-2:]
    prior = read(check(parent/'ocean.00079.json', previous['ocean']))
    for filename, sha in {**conf['inputs'], **sea['grid'], **prior['pickup']}.items():
        check(folder/filename, sha)
    start = (folder/'MOST_REST.00079').read_bytes()
    source = check(parent/'MOST_REST.00079', previous['end']).read_bytes()
    assert start == initial(source, basin, name)
    assert (name == 'natural') == (start == source)
    air = read(folder/'year.00080.json')
    ocean = read(folder/'ocean.00080.json')
    salt = read(folder/'salt.00080.json')
    assert air['initial'] == conf['inputs']['MOST_REST.00079']
    assert ocean['initial'] == prior['pickup'] and ocean['steps'] == 17160
    assert ocean['atmosphere'] == air['sha256']['MOST_REST']
    for key, sha in air['sha256'].items():
        check(folder/(key+'.00080'), sha)
    for key, sha in ocean['pickup'].items():
        check(folder/key, sha)
    assert abs(ocean['residual_w_m2']) < .15 and ocean['max_water_m_s'] < 1.e-11
    assert salt['salt_relative_max'] < 1.e-7 and salt['min_surface_c'] > 0
    end = (folder/'MOST_REST.00080').read_bytes()
    series = check(folder/'series.00080', ocean['series'])
    raw = np.memmap(series, dtype='>f8', mode='r').reshape(-1, 32, 64)
    history = raw[17:].reshape(120, 28, 32, 64)
    np.testing.assert_allclose(raw[2, lake]+273.15, field(start, 'ysst')[lake], atol=1.e-8)
    assert (history[:, 9, lake] >= -1.e-8).all()
    region = lake | shore
    ids = np.flatnonzero(region)
    clock, thickness = ice_record(folder/'MOST_ICE.00080', start, end, lake)
    data = dict(ice_hours=clock, ice_m=thickness, water_C=history[:, 9, lake].copy(),
                initial_surface_K=field(start, 'dt')[region], final_surface_K=field(end, 'dt')[region],
                initial_snow_m=field(start, 'dsnowz')[shore], final_snow_m=field(end, 'dsnowz')[shore],
                initial_ice_snow_m=field(start, 'xsnow')[lake],
                initial_fraction=field(start, 'xicecc')[lake], initial_mask=field(start, 'xicec')[lake])
    # Surface pressure air diagnostic and net shortwave come from native interval means.
    raw_air = pc.read_output(folder/'MOST.00080', [167, 176])
    wfile = ROOT/'weather'/f'{name}.00080.npz'
    receipt = read(wfile.with_suffix('.json'))
    assert receipt['source'] == air['sha256']['MOST'] and receipt['reader'] == digest(Path(pc.__file__))
    with np.load(check(wfile, receipt['file'])) as w:
        for key in ('ts', 'air', 'snow', 'albedo', 'cover', 'ice', 'sun'):
            data[key] = w[key].reshape(120, -1)[:, ids]
        for code, key in [(167, 'tas'), (176, 'sun')]:
            np.testing.assert_array_equal(raw_air[code]['steps'], np.arange(1, 121)*143-1)
            x = raw_air[code]['field'].reshape(120, 32, 64)
            if key == 'sun':
                np.testing.assert_array_equal(x, w[key])
            else:
                data[key] = x[:, region]
                # Distant land at the same two latitudes gives a weather comparison.
                far = (np.abs(np.arange(64)-32) <= 16) & (basin == 0)
                data['far_air'] = np.stack([x[:, i, far[i]].mean(1, dtype=float) for i in (0, 1)], axis=1)
        np.testing.assert_allclose(np.average(w['ts'].mean(0, dtype=float).mean(1),
                                   weights=np.polynomial.legendre.leggauss(32)[1]),
                                   air['temperature'], rtol=0, atol=1.e-4)
    assert all(np.isfinite(x).all() for x in data.values())
    provenance = dict(start=air['initial'], end=ocean['atmosphere'], raw=air['sha256']['MOST'],
                      ice=digest(folder/'MOST_ICE.00080'), series=ocean['series'],
                      weather=receipt['file'], reader=receipt['reader'],
                      ocean=digest(folder/'ocean.00080.json'), salt=digest(folder/'salt.00080.json'),
                      ocean_at_start=prior['pickup'], ocean_at_end=ocean['pickup'],
                      heat_error_W_m2=ocean['residual_w_m2'], water_error_m_s=ocean['max_water_m_s'],
                      relative_salt_error=salt['salt_relative_max'], seconds=air['seconds'])
    if name == 'natural':
        for key in ('start', 'end', 'raw', 'series', 'weather'):
            assert provenance[key] == archived[key], key
        assert provenance['ice'] == digest(parent/'MOST_ICE.00080')
        saved_ocean = read(check(parent/'ocean.00080.json', archived['ocean']))
        assert ocean['pickup'] == saved_ocean['pickup']
    return data, provenance


def extract(dest):
    import marine_driver as driver

    src, case = archive()
    check(ROOT/'map.npz', '62a2c910752403d7e889f606a28501148c0e308e72ae100957e7f7ca83c762c3')
    with np.load(ROOT/'map.npz') as grid:
        basin = grid['basin']
    lake, shore = masks(basin)
    assert lake.sum() == 11 and shore.sum() == 10
    dest.mkdir()
    # Distinguish inherited snow and ice at the original coupled start from year 20.
    first = case['years'][0]
    assert first['year'] == 61
    original = check(src/'runs/basin/MOST_REST.00060', first['start']).read_bytes()
    arrays = dict(basin=basin, original_ice_m=field(original, 'xiced'),
                  original_snow_m=field(original, 'dsnowz'), original_surface_K=field(original, 'dt'))
    cases = {}
    for name in CASES:
        fields, cases[name] = case_data(name, src, case, basin, lake, shore, driver.run.reduce_year.pc)
        arrays.update({name+'_'+k: v for k, v in fields.items()})
    output = dest/'regional.npz'
    np.savez_compressed(output, **arrays)
    inputs = ['launch.sh', 'experiment.py', 'extract.py', 'marine_driver.py', 'base.py',
              'vertical.py', 'salt_balance.py', 'weather.py', 'map.npz', 'fingerprints3']
    origin = read(ROOT/'runs/natural/sea.json')
    record = dict(schema='terluna.research.initial-cover-fields/1', run=ROOT.name,
                  original_start=first['start'], producer={k: digest(ROOT/k) for k in inputs}, atmosphere=origin['air'],
                  ocean=origin['ocean'], manifest=MANIFEST, sha256=digest(output), cases=cases,
                  hours_per_interval=HOURS, year=80,
                  evidence='One coupled year from one late warm restart, six initial covers.',
                  reading_rule='C-order cells from the union of lake and shore, or each separately. '
                               'Weather and water are interval means. Ice depth includes native samples '
                               'and both endpoints. Temperatures are K unless marked C. Snow is m of water.')
    (dest/'inputs.json').write_text(json.dumps(record, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    args = parser.parse_args()
    if not __debug__ or Path.cwd() != ROOT:
        raise RuntimeError('Run with assertions enabled in the GEEKOM experiment folder')
    extract(args.dest)
