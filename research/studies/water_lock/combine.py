"""Combine complete native windows without breaking episodes at annual restarts."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

if __package__:
    from .vertical_water import FIELDS, HOURS, BLOCKS, STEPS, THRESHOLD, join_spells
else:
    from vertical_water import FIELDS, HOURS, BLOCKS, STEPS, THRESHOLD, join_spells

GRID = ('land', 'weight', 'elevation_m', 'sigma', 'half', 'lat_deg', 'lon_deg')
SPELL = ('starts', 'longest', 'prefix', 'suffix', 'first_wet', 'last_wet')
MEANS = ('mean', 'vanished', 'vanished_time', 'trace_top', 'trace_surface')


def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read(p, h=None):
    if h and digest(p) != h:
        raise ValueError(f'Source digest mismatch at {p}')
    return json.loads(p.read_bytes())


def sample(height_m, values, at_m):
    """Interpolate profiles without extrapolating below terrain or above the grid."""
    if np.any(np.diff(height_m, axis=0) >= 0):
        raise ValueError('Nonmonotonic levels')
    idx = np.clip((height_m > at_m).sum(0)-1, 0, len(height_m)-2)[None]
    def at(x, k):
        return np.take_along_axis(x, k, axis=0)[0]
    a, b = at(height_m, idx), at(height_m, idx+1)
    v = ((at_m-b)*at(values, idx)+(a-at_m)*at(values, idx+1))/(a-b)
    return np.where((at_m <= height_m[0]) & (at_m >= height_m[-1]), v, np.nan)


def dry_land(grid, mean):
    """Area averages over land with mean precipitation below 0.1 mm per 24 h."""
    m = dict(zip(FIELDS, mean, strict=True))
    surface = m['rain_out'][-1]+m['snow_out'][-1]
    weight = grid['weight']
    land = grid['land']
    dry = land & (surface < THRESHOLD)
    if not dry.any():
        return dict(cells=0, share=0.)
    def avg(x):
        keep = np.isfinite(x) & dry
        return float(np.average(x[keep], weights=weight[keep])) if keep.any() else None
    result = dict(cells=int(dry.sum()), share=float(weight[dry].sum()/weight[land].sum()),
                  ground_mm_day=avg(surface), dry_fraction=avg(m['surface_dry'][-1]), above_sea={})
    for km in (5, 10, 15, 20, 30, 45, 60):
        z = km*1000-grid['elevation_m']
        row = {}
        for key in ('rain_out', 'snow_out', 'rain_dry', 'snow_dry', 'liquid_g_m3', 'ice_g_m3', 'vapour_g_m3'):
            levels = m['centre_agl_m'] if key.endswith('m3') else m['edge_agl_m']
            row[key] = avg(sample(levels, m[key], z))
        row['coverage'] = avg((z >= 0).astype(float))
        result['above_sea'][str(km)] = row
    return result


def combine(root, case, first, last, output):
    """Build a portable atlas from a contiguous sequence of checked annual reductions."""
    if case not in ('control', 'warm') or first > last or (case == 'control' and (first, last) != (29, 29)):
        raise ValueError('Invalid climate interval')
    checks = []
    folder = root/'runs'/case
    count = 0
    previous = None
    for coupled in range(first, last+1):
        y = coupled+60
        tag = f'{case}.{y:05d}'
        manifest = root/f'water/{tag}.json'
        info = read(manifest)
        assert info['case'] == case and info['year'] == y and tuple(info['fields']) == FIELDS
        year = read(folder/f'year.{y:05d}.json', info['source'])
        if previous:
            assert previous['sha256']['MOST_REST'] == year['initial']
        previous = year
        path = manifest.with_suffix('.npz')
        if digest(path) != info['atlas']:
            raise ValueError(f'Changed water map in {tag}')
        if case == 'warm':
            gas = read(folder/f'methane.{y:05d}.json')
            assert gas['water'] == digest(manifest) and gas['year'] == y
            if count:
                assert gas['start_ppm'] == checks[-1]['end_ppm']
        else:
            gas = dict(start_ppm=0., end_ppm=0.)
        with np.load(path, allow_pickle=False) as f:
            assert tuple(f['fields']) == FIELDS and f['hours'] == HOURS and f['blocks'] == BLOCKS
            assert int(f['first_step']) == info['first_step']
            if count == 0:
                grid = {k: f[k] for k in GRID}
                sums = {k: np.zeros_like(f[k]) for k in MEANS}
                n = np.zeros_like(f['n'])
                phase = np.zeros_like(f['phase'], dtype=float)
                start = info['first_step']
            else:
                for name in GRID:
                    np.testing.assert_array_equal(f[name], grid[name])
                assert info['first_step'] == start+STEPS*count
            for k in MEANS:
                sums[k] += f[k]
            new = {k: f[k] for k in SPELL}
            spells = join_spells(spells, new, count*BLOCKS, BLOCKS) if count else new
            phase += f['phase']*f['n'][:, None, None, None, :]
            n += f['n']
            count += 1
        checks.append(dict(year=coupled, source=digest(manifest), atlas=info['atlas'], air=info['source'],
                           temperature_K=year['temperature'], net_W_m2=year['net'], start_ppm=gas['start_ppm'],
                           end_ppm=gas['end_ppm'], trace_W_m2=info['top_W_m2']))
    means = {k: v/count for k, v in sums.items()}
    np.testing.assert_allclose(phase.sum(0)/(count*BLOCKS), means['mean'], rtol=1.e-6, atol=2.e-5)
    phase /= n[:, None, None, None, :]
    assert np.all(n.sum(0) == count*BLOCKS)
    assert np.isfinite(phase).all()
    m = dict(zip(FIELDS, means['mean'], strict=True))
    ground = m['rain_out'][-1]+m['snow_out'][-1]
    formed = m['rain_formed']+m['snow_formed']
    np.testing.assert_allclose(ground, (formed-m['evaporated']-m['sublimated']).sum(0), atol=1.e-9, rtol=0)
    np.testing.assert_allclose(m['rain_dry'][-1]+m['snow_dry'][-1], 0., atol=0)
    model = read(root/'build.json')
    config = read(folder/'input.json')
    assert config['exe'] == model['plasim.x']
    producer = dict(domain='climate', model='ExoPlaSim + MITgcm', atmosphere=config['exe'],
                    ocean=read(folder/'sea.json')['ocean'], cloud_and_gases=model['radmod.f90'],
                    water=model['water.inc'], precipitation=model['rainmod.f90'],
                    input_record=digest(folder/'input.json'), driver=digest(root/'build.json'),
                    reader=digest(Path(__file__).with_name('vertical_water.py')),
                    exporter=digest(Path(__file__)), study='research/studies/water_lock')
    units = dict(fluxes='mm of liquid equivalent per 86400 s', cloud='g per m3 of total air',
                 height='m above local ground', elevation='m above sea level', humidity='kg per kg moist air',
                 pressure='Pa', temperature='K', spells='counts of 6.5 hour blocks or contiguous episodes',
                 phase='24 bins per local solar cycle', trace='W per m2', frequency='fraction')
    meta = dict(schema='terluna.water-lock.atlas/1', run=root.name, case=case, coupled_years=[first, last],
                producer=producer, units=units,
                years=checks, dry_land=dry_land(grid, means['mean']),
                temperature_K=float(np.mean([x['temperature_K'] for x in checks])),
                net_W_m2=float(np.mean([x['net_W_m2'] for x in checks])),
                ground_mm_day=float(np.average(ground, weights=grid['weight'])),
                evidence='Numerical model. Climate settlement requires separate window review.',
                reading_rule='Fluxes cross lower faces. Cloud water and vapour occupy layer centres. '
                             'Dry contributions are averaged over all intervals. Levels run from space to ground.')
    with output.open('xb') as stream:
        np.savez_compressed(stream, **grid, **means, **spells, phase=phase.astype('f4'), n=n, hours=HOURS,
                            blocks=count*BLOCKS, fields=FIELDS, first_step=start, metadata=json.dumps(meta))
    meta['sha256'] = digest(output)
    with output.with_suffix('.json').open('x') as f:
        json.dump(meta, f, indent=2, allow_nan=False)
        f.write('\n')
    return meta


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path)
    p.add_argument('case', choices=('control', 'warm'))
    p.add_argument('first', type=int)
    p.add_argument('last', type=int)
    p.add_argument('dest', type=Path)
    a = p.parse_args()
    print(combine(a.archive, a.case, a.first, a.last, a.dest)['sha256'])
