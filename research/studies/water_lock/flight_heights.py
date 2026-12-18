"""Compare two interpolation orders for a collector staying at a fixed altitude."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

if __package__:
    from .vertical_water import BLOCKS, FIELDS, STEPS, THRESHOLD, edges, update_spell
    from .combine import digest, read, sample
else:
    from vertical_water import BLOCKS, FIELDS, STEPS, THRESHOLD, edges, update_spell
    from combine import digest, read, sample

HEIGHTS = np.array([10., 15., 20., 30., 45., 60.])


def cross(z, flux, levels=HEIGHTS):
    """No interpolation beyond either end of a column."""
    return np.stack([sample(z, flux, h*1000) for h in levels])


def sequence(blocks, grid):
    """Use each interval's hydrostatic grid before time-averaging."""
    shape = (len(HEIGHTS), *grid['land'].shape)
    sums = np.zeros((6, *shape))
    surface = np.zeros(shape[1:])
    spells = {}
    for i, b in enumerate(blocks):
        z = edges(b.sigma, grid['half'], b.height_m)+grid['elevation_m']
        rain, snow = cross(z, b.rain_out), cross(z, b.snow_out)
        if not np.isfinite(rain+snow).all():
            raise ValueError('A requested altitude lies outside the flux samples')
        dry = b.surface == 0.
        wet = rain+snow >= THRESHOLD
        sums += [rain, snow, rain*dry, snow*dry, wet, wet & dry]
        update_spell(spells, wet, i)
        surface += b.surface
    assert i+1 == BLOCKS
    fields = ('rain_out', 'snow_out', 'rain_dry', 'snow_dry', 'episode_fraction', 'episode_dry_fraction')
    return dict(**dict(zip(fields, sums/BLOCKS, strict=True)), **spells, ground=surface/BLOCKS)


def analyze(root, first, last):
    from checked_reader import intervals
    from install import check, guard, save, REPLAY
    from marine_driver import check_resources
    from vertical_water import join_spells

    guard()
    check(root/'checked_reader.py', REPLAY['checked_reader.py'])
    names = ('rain_out', 'snow_out', 'rain_dry', 'snow_dry')
    count = 0
    source = []
    assert 30 <= first <= last <= 129
    for year in range(first, last+1):
        check_resources(2)
        assert shutil.disk_usage(root).free > 116.e9
        tag = f'warm.{year+60:05d}'
        data = root/f'water/{tag}'
        receipt = root/f'water/{tag}.json'
        manifest = read(receipt)
        source.append(digest(receipt))
        read_path = check(root/f'water/{tag}.npz', manifest['atlas'])
        with np.load(read_path) as archive:
            grid = {k: archive[k] for k in ('half', 'elevation_m', 'land', 'weight', 'lat_deg', 'lon_deg')}
            assert tuple(archive['fields']) == FIELDS
            annual = archive['mean']
            if not count:
                total = np.zeros_like(annual)
                start = int(archive['first_step'])
            assert int(archive['first_step']) == start+count*STEPS
            total += annual
        packed = read(data/'packed.json')
        with tempfile.TemporaryDirectory(dir=root/'tmp') as temp:
            for rank in range(8):
                file = f'fall_{rank}.bin'
                compressed = data/(file+'.zst')
                check(compressed, packed[compressed.name]['sha256'])
                dest = Path(temp)/file
                subprocess.run(['zstd', '-qd', compressed, '-o', dest], check=True)
                check(dest, manifest['streams'][file])
            new = sequence(intervals(temp, expected_steps=STEPS), grid)
        np.testing.assert_allclose(new['ground'], annual[FIELDS.index('rain_out'), -1]
                                   +annual[FIELDS.index('snow_out'), -1], rtol=0, atol=1.e-9)
        if not count:
            merged = new
        else:
            joined = join_spells(merged, new, count*BLOCKS, BLOCKS)
            for key in new.keys()-joined.keys():
                merged[key] += new[key]
            merged.update(joined)
        count += 1
        print('Verified interval heights for coupled year', year, flush=True)
    mean = dict(zip(FIELDS, total/count, strict=True))
    for key in (*names, 'ground', 'episode_fraction', 'episode_dry_fraction'):
        merged[key] /= count
    z = mean['edge_agl_m']+grid['elevation_m']
    dryland = grid['land'] & (merged['ground'] < THRESHOLD)
    weights = grid['weight'][dryland]
    def avg(x):
        return np.average(x[:, dryland], weights=weights, axis=1)
    estimate = {key: avg(cross(z, mean[key])).tolist() for key in names}
    interval = {key: avg(merged[key]).tolist() for key in (*names, 'episode_fraction', 'episode_dry_fraction')}
    path = root/f'altitudes_{first}_{last}.npz'
    with path.open('xb') as stream:
        np.savez_compressed(stream, height_km=HEIGHTS, **grid, **merged, dryland=dryland)
    meta = dict(schema='terluna.water-lock.heights/1', first=first, last=last, records=source,
                script=digest(Path(__file__)), native_reader=REPLAY['checked_reader.py'], sha256=digest(path),
                height_km=HEIGHTS.tolist(), dry_cells=int(dryland.sum()), interval=interval, mean_levels=estimate,
                evidence='Interpolated model flux at fixed altitude above sea level. No collection imposed.',
                reading_rule='mm per 24 h, dry contributions over all intervals, spatial means weighted by dry land '
                             'area. Episode fractions count intervals at or above 0.1 mm per 24 h.')
    save(path.with_suffix('.json'), meta)
    print(json.dumps(interval), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=int)
    parser.add_argument('last', type=int)
    args = parser.parse_args()
    analyze(Path(__file__).resolve().parent, args.first, args.last)
