"""Build a compact census of lake beds, air and runoff from the archived climate."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS, MOON_RADIUS
from research.studies.lake_oxygen import lakes
from geography import topography

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
WEATHER = HERE.parent/'climate_emissions/climate_inputs.json'
PINS = {WEATHER: '58904b1518a442c476068071af34f1fcbb2c89d38345a5e1de1c11e34a87c518',
        lakes.OUT: '056679f12a6dfb5f19da1994616dbe3fd80c6c4906ab7aff70f4a445796ef2aa'}
DEPTHS = (0, 5, 10, 15, 25, 40, 60, 90, 130, 180, 250, 350, 500, 700, 1000, 1500,
          2000, 2500, 3000, 3350, 4000, 5000, 10000)
SIZES = (0, 1, 10, 100, 1000, 10000, 100000, 10000000)
AREA_EXPONENTS = (.142, .124)


def sha(path):
    with path.open('rb') as f:
        return file_digest(f, 'sha256').hexdigest()


def check(path, expected):
    if sha(path) != expected:
        raise ValueError(f'Changed input {path}')
    return path


def read(path):
    return json.loads(path.read_bytes())


def validate():
    for f, h in PINS.items():
        check(f, h)
    parent = read(lakes.OUT)['producer']
    for kind in ('inputs', 'files'):
        for name, h in parent[kind].items():
            check(ROOT/name, h)


def runoff(path, land, w, annual):
    """Audit a land surplus estimate against the global integral of the river diagnostic."""
    totals = {k: [] for k in [142, 143, 160, 182]}
    with path.open('rb') as src:
        while header := src.read(40):
            size, k, level, _, _, nx, ny, step, _, end = np.frombuffer(header, '<i4')
            assert size == end == 32
            n = src.read(4)
            count = int.from_bytes(n, 'little')
            if k in totals:
                assert level == 0 and (ny, nx) == land.shape and count == land.size*4
                assert step == 143*(len(totals[k])+1)-1
                totals[k].append(np.frombuffer(src.read(count), '<f4').reshape(land.shape))
            else:
                src.seek(count, 1)
            assert count and src.read(4) == n
    assert all(len(x) == 120 for x in totals.values())
    means = {k: np.mean(v, axis=0, dtype=float)*JULIAN_DAY*1000 for k, v in totals.items()}
    rain, evap = means[142]+means[143], -means[182]
    for field, ref in [(rain, 'm_rain'), (evap, 'm_evap')]:
        np.testing.assert_allclose(field, annual[ref], atol=2.e-5)
    scale = JULIAN_YEAR_DAYS/w[land].sum()
    return dict(rain_mm=float((rain*w)[land].sum()*scale), evap_mm=float((evap*w)[land].sum()*scale),
                surplus_mm=float(((rain-evap)*w)[land].sum()*scale),
                runoff_mm=float((means[160]*w).sum()*scale),
                runoff_on_land_mm=float((means[160]*w)[land].sum()*scale))


def bed_by_depth(data, z):
    lake = data['body'][data['basin'] > 0] < 0
    weight = data['area'][data['basin'] > 0][lake]
    edge = data['edge_m']
    dz = data['fraction'][:, lake]*np.diff(edge)[:, None]
    depth = dz.sum(0)
    profiles = data['profile_C'][:, lake]
    t, w = np.zeros_like(z), np.zeros_like(z)
    for i, a in enumerate(weight):
        wet = dz[:, i] > 0
        centres = (edge[:-1]+dz[:, i]/2)[wet]
        # Hold the terminal temperature to each bed. Beyond the grid use its deepest column.
        select = (depth[i] >= z) | (depth[i] == depth.max())
        t[select] += a*np.interp(z[select], centres, profiles[wet, i])
        w[select] += a
    assert np.all(w > 0)
    return t/w, float(depth.max())


def terrain_slope(cells, degree):
    """Area-weighted mean of local slope angles over terrain above sea level outside lakes."""
    z, _, grid = topography.height_above_geoid(16, degree)
    dry = z > read(lakes.ATLAS)['sea_level_m']
    dry.ravel()[cells] = False
    step = MOON_RADIUS*np.deg2rad(1/16)
    c = np.cos(np.radians(grid.lat_deg))[:, None]
    dy = np.gradient(z, axis=0)/step
    dx = (np.roll(z, 1, axis=1)-np.roll(z, -1, axis=1))/(2*step*c)
    return float((np.degrees(np.arctan(np.hypot(dx, dy)))*c*dry).sum()/(dry*c).sum())


def census():
    d = lakes.lake_depths()
    b = lakes.bodies(d)
    ref = read(lakes.OUT)['lakes']
    assert b['n'] == 27865
    a = d['area']/1e6
    area = b['area'][b['body']]/1e6
    assert abs(a.sum()-ref['lake_area_km2']) < 2
    assert min(d['depth']) > -.1 and max(d['depth']) < DEPTHS[-1]
    size = np.searchsorted(SIZES, b['area'][1:]/1e6, side='right')-1
    z = np.maximum(d['depth'], 0)
    idx = np.searchsorted(DEPTHS, z, side='right')-1
    by_depth = lambda x: np.bincount(idx, x, minlength=len(DEPTHS)-1)
    m = by_depth(a)
    keep = m > 0
    t = by_depth(a*z)[keep]/m[keep]
    data = []
    for j, lo in enumerate(SIZES[:-1]):
        take = size[b['body']-1] == j
        if not take.any():
            continue
        data.append(dict(min_km2=lo, n=int((size == j).sum()), area_km2=by_depth(a*take)[keep].tolist(),
                         moments=[by_depth(a*take*area**(-p))[keep].tolist() for p in AREA_EXPONENTS]))
    return dict(n=b['n'], area_km2=float(a.sum()), max_km2=float(area.max()), depth_m=t.tolist(),
                giant_area_km2=float(a[b['deepest'][b['body']] > 1000].sum()),
                mean_depth_m=float(a@z/a.sum()), groups=data,
                slope_deg=terrain_slope(d['cells'], read(lakes.ATLAS)['grid']['geoid_degree']))


def build(fields, agents):
    validate()
    geo = census()
    print('Census', geo['n'], geo['area_km2'], geo['slope_deg'], flush=True)
    years = []
    for y in read(WEATHER)['years']:
        tag = f"{y['year']+60:05d}"
        arch = agents/y['archive']
        src = check(arch/'runs/natural'/f'MOST.{tag}', y['weather'])
        red = check(arch/'reduced'/f'natural.{tag}.npz', y['reduction'])
        with np.load(red) as annual, np.load(check(fields/y['file'], y['sha256'])) as record:
            land, w = record['basin'] == 0, record['area']
            np.testing.assert_array_equal(land, annual['land'])
            np.testing.assert_allclose(w, annual['weight'])
            r = runoff(src, land, w, annual)
            bed, deepest = bed_by_depth(record, np.array(geo['depth_m']))
            air = np.average(record['air_C'].mean(0), weights=w[land])
            years.append(dict(year=y['year'], land_C=float(air), bed_C=bed.tolist(),
                              deepest_m=deepest, **r))
            print(y['year'], r, flush=True)
    deps = [*PINS, ROOT/'shared/constants.json', ROOT/'shared/constants.py',
            ROOT/'geography/topography.py', ROOT/'geography/fetch_inputs.py', ROOT/'shared/external_inputs.py']
    return dict(schema='terluna.research.carbon-beds/1', producer=sha(Path(__file__)),
                inputs={str(f.relative_to(ROOT)): sha(f) for f in deps},
                evidence='Fixed drainage geometry. Matched 20–29 temperatures at comparable depths, '
                         'not observed sediment temperatures or basin-specific catchments.',
                reading_rule='Each size group gives km² by local depth and the sums of cell area times '
                             'whole lake area in km² raised to each negative exponent. Water in mm per Earth year.',
                exponents=AREA_EXPONENTS, census=geo, years=years)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('fields', type=Path)
    p.add_argument('agents', type=Path)
    p.add_argument('dest', type=Path)
    a = p.parse_args()
    if not __debug__:
        raise ValueError('Keep verification enabled')
    product = build(a.fields, a.agents)
    with a.dest.open('x') as f:
        json.dump(product, f, indent=2, allow_nan=False)
        f.write('\n')
    print(sha(a.dest))
