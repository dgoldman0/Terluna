"""On GEEKOM, verify completed continuations and reduce their native records."""
import argparse
import json
from pathlib import Path

import numpy as np

from continue_pair import HERE, PAIR, PARENT, SEA, inputs
from experiment import AGENTS, check, digest, field, masks, read

# Native output codes, ice density and heat of fusion follow World-crafting's
# open_moon_freshwater_ice analysis for the same atmosphere and sea executables.
ICE_J_M3 = 920. * 328000.
STEPS = 17160
ACCUM = {701: 'xheata', 702: 'xofluxa', 703: 'xtsfluxa', 704: 'xsmelta',
         705: 'ximelta', 706: 'xcfluxa', 713: 'xcfluxra'}
FLUX = {176: 'sw_surface', 177: 'lw_surface', 178: 'sw_top', 179: 'lw_top',
        203: 'reflected', 146: 'sensible', 147: 'latent'}


def ice_count(raw):
    tag = b'naccuice'.ljust(16)
    assert raw.count(tag) == 1
    i = raw.index(tag)+24
    return int.from_bytes(raw[i:i+4], 'little')


def ice_fields(path, a, b, lake):
    """Integrate annual fluxes, correcting for records spanning a year boundary."""
    offset = ice_count(a)
    n, tail = divmod(offset+STEPS, 32)
    assert offset < 32 and tail == ice_count(b)
    raw = np.memmap(path, mode='r', dtype='<i4').reshape(n, 24, 2060)
    for pos, val in ((0, 32), (9, 32), (10, 8192), (-1, 8192), (5, 64), (6, 32)):
        assert np.all(raw[:, :, pos] == val)

    def samples(code):
        i = np.flatnonzero(raw[0, :, 1] == code).item()
        assert np.all(raw[:, i, 1] == code)
        return raw[:, i, 11:-1].view('<f4')[:, lake.ravel()].astype(float)

    q = {code: (32*samples(code).sum(0) - field(a, key)[lake] + field(b, key)[lake])/STEPS
         for code, key in ACCUM.items()}
    assert np.all(q[713] == 0)
    start, end = (field(r, 'xiced')[lake] for r in (a, b))
    depth = np.vstack((start, samples(711), end))
    assert depth.min() >= 0
    assert np.max(np.abs(end-start + q[705]*(STEPS*1800)/ICE_J_M3)) < 1.e-7
    assert np.max(np.abs(q[701]+q[702]-q[706]-q[703]-q[704]-q[705])) < 1.e-6
    return dict(start_m=start, end_m=end, min_m=depth.min(0), max_m=depth.max(0),
                lower_m=depth.mean(1).min(), upper_m=depth.mean(1).max(),
                gain_m=np.maximum(np.diff(depth, axis=0), 0.).sum(0),
                loss_m=np.maximum(-np.diff(depth, axis=0), 0.).sum(0),
                ice_air=q[701], ice_water=q[702]-q[706], ice_skin=q[703],
                ice_snow=q[704], ice_melt=q[705])


def annual(case, year, meta, basin, pc):
    """Year 80 comes from the original archive. The two branches forked before it."""
    root = AGENTS/meta['run'] if year == 80 else HERE
    p = root/'runs'/case
    tag = f'{year:05d}'
    conf = read(p/'input.json')
    assert conf['mode'] == 2 and conf['case'] == case
    sea = read(check(p/'sea.json', SEA))
    for key, sha in {**conf['inputs'], **sea['grid']}.items():
        check(p/key, sha)
    atm = read(p/f'year.{tag}.json')
    ocean = read(p/f'ocean.{tag}.json')
    salt = read(p/f'salt.{tag}.json')
    receipt = read(root/f'weather/{case}.{tag}.json')
    assert atm['year'] == year == ocean['year'] == receipt['year']
    assert ocean['steps'] == STEPS and abs(ocean['residual_w_m2']) < .15
    assert ocean['max_water_m_s'] < 1.e-11 and salt['salt_relative_max'] < 1.e-7
    assert salt['min_surface_c'] > 0
    assert receipt['source'] == atm['sha256']['MOST'] and receipt['reduction'] == atm['reduction']
    assert receipt['script'] == meta['producer']['weather.py']
    assert receipt['reader'] == digest(Path(pc.__file__)) == meta['cases'][case]['reader']
    assert ocean['atmosphere'] == atm['sha256']['MOST_REST']
    for key, sha in atm['sha256'].items():
        check(p/f'{key}.{tag}', sha)
    for key, sha in ocean['pickup'].items():
        check(p/key, sha)
    a = check(p/f'MOST_REST.{year-1:05d}', atm['initial']).read_bytes()
    b = (p/f'MOST_REST.{tag}').read_bytes()
    lake, shore = masks(basin)
    ice_file = p/f'MOST_ICE.{tag}'
    result = ice_fields(ice_file, a, b, lake)
    series = check(p/f'series.{tag}', ocean['series'])
    raw = np.memmap(series, mode='r', dtype='>f8').reshape(-1, 32, 64)
    h = raw[17:].reshape(120, 28, 32, 64)
    for state, r in [(raw[2], a), (h[-1, 13], b)]:
        np.testing.assert_allclose(state[lake]+273.15, field(r, 'ysst')[lake], rtol=0, atol=1.e-8)
    result['liquid_C'] = h[:, 9, lake].mean(1)
    assert result['liquid_C'].min() >= -1.e-8
    weights = np.broadcast_to(np.polynomial.legendre.leggauss(32)[1][::-1, None], basin.shape)

    def mean(x, m):
        return np.average(x[:, m], weights=weights[m], axis=1)

    codes = pc.read_output(p/f'MOST.{tag}', [*FLUX, 167, 139, 210, 211, 141])
    assert all(np.array_equal(v['steps'], np.arange(1, 121)*143-1) for v in codes.values())
    data = {k: v['field'].reshape(120, 32, 64).astype(float) for k, v in codes.items()}
    wfile = check(root/f'weather/{case}.{tag}.npz', receipt['file'])
    with np.load(wfile) as w:
        for code, key in [(139, 'ts'), (210, 'cover'), (211, 'ice'), (141, 'snow'), (176, 'sun')]:
            np.testing.assert_array_equal(data[code], w[key])
        np.testing.assert_allclose(data[178]-data[203], w['beam'], rtol=1.e-6, atol=1.e-5)
    region = lake | shore
    result['ice_m'] = mean(data[211], lake)
    result['covered_pct'] = 100*mean(data[210], lake)
    result['snow_mm'] = 1000*mean(data[141], shore)
    far = (np.abs(np.arange(64)-32) <= 16) & (basin == 0)
    rows = (region*weights).sum(1)[:2]
    result['distant_C'] = np.average([data[167][:, j, far[j]].mean(1) for j in (0, 1)],
                                     weights=rows, axis=0)-273.15
    for place, m in [('lake', lake), ('shore', shore), ('region', region)]:
        result[place+'_C'] = mean(data[139], m)-273.15
        result[place+'_air_C'] = mean(data[167], m)-273.15
        if place != 'shore':
            for code, key in FLUX.items():
                result[place+'_'+key] = mean(data[code], m).mean()*(-1 if code == 203 else 1)
    energy = sum(result['lake_'+k] for k in ('sw_surface', 'lw_surface', 'sensible', 'latent'))
    assert abs(energy-result['ice_air'].mean()) < .0001
    for value, key in [(data[139], 'temperature'), (data[178]+data[179], 'net')]:
        np.testing.assert_allclose(mean(value, basin >= 0).mean(), atm[key], rtol=0, atol=.0001)
    assert all(np.isfinite(a).all() for a in result.values())
    record = dict(year=year, start=atm['initial'], end=ocean['atmosphere'], raw=receipt['source'],
                  ice=digest(ice_file), series=ocean['series'], weather=receipt['file'],
                  ocean=digest(p/f'ocean.{tag}.json'), salt=digest(p/f'salt.{tag}.json'),
                  ocean_at_start=ocean['initial'], ocean_at_end=ocean['pickup'],
                  global_K=atm['temperature'], net_W_m2=atm['net'], storage_W_m2=ocean['w_m2'],
                  deep_W_m2=salt['layers']['storage_w_m2'][-1], heat_error_W_m2=ocean['residual_w_m2'],
                  water_error_m_s=ocean['max_water_m_s'], relative_salt_error=salt['salt_relative_max'],
                  seconds=atm['seconds'])
    if year == 80:
        for key in record.keys() & meta['cases'][case].keys():
            assert record[key] == meta['cases'][case][key], key
    return result, record


def reduce_pair(dest, last):
    import marine_driver as driver

    meta = inputs()
    with np.load(check(HERE/'map.npz', meta['producer']['map.npz'])) as grid:
        basin = grid['basin']
    assert masks(basin)[0].sum() == 11 and masks(basin)[1].sum() == 10
    check(driver.atm, meta['atmosphere'])
    check(driver.ocean, meta['ocean'])
    arrays, logs = {}, {}
    for name in ('bare', 'ice_deep', *PAIR):
        logs[name] = []
        for year in range(80, (last if name in PAIR else 80)+1):
            fields, row = annual(name, year, meta, basin, driver.run.reduce_year.pc)
            if logs[name]:
                prev = logs[name][-1]
                assert row['start'] == prev['end'] and row['ocean_at_start'] == prev['ocean_at_end']
            logs[name].append(row)
            arrays.update({f'{name}_{year}_{k}': v for k, v in fields.items()})
    dest.mkdir()
    path = dest/'paired_fields.npz'
    np.savez_compressed(path, **arrays)
    files = ('continue_pair.py', 'continue_pair.sh', 'pair_fields.py', 'experiment.py', 'persistence_plan.md')
    output = dict(schema='terluna.research.paired-cover-fields/1', run=HERE.name, parent=PARENT,
                  producer={name: digest(HERE/name) for name in files}, sha256=digest(path),
                  evidence='Paired continuations of one state. Each time series has one weather history.',
                  reading_rule='Output year minus 60 gives coupled year. Lake ice arrays include all '
                               'eleven equal-area cells. Monthly inputs have 120 equal 71.5 h means per year. '
                               'Fluxes in W/m2 are positive downward except reflected sunlight and heat '
                               'from water. Ice storage terms are positive for warming or melting.',
                  cases=logs)
    (dest/'paired_sources.json').write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    parser.add_argument('last', type=int)
    args = parser.parse_args()
    if Path.cwd() != HERE or not __debug__ or args.last < 80:
        raise RuntimeError('Extract in the paired archive, with assertions enabled')
    reduce_pair(args.dest, args.last)
