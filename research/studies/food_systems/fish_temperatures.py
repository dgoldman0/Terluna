"""Reduce archived ocean fields for the food study. Print JSON to standard output."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


MANIFEST = '2e8164e708babdff3c74336e34bcf54aca0cde1efa2f65bc577831e42f36676b'
SHORES = 'd5546f681da6d9fd4f301cb93fef82517855076ec396c858b563f074ec05d2b5'


def digest(path):
    with path.open('rb') as src:
        return hashlib.file_digest(src, 'sha256').hexdigest()


def checked(path, expected):
    if digest(path) != expected:
        raise ValueError(f'Input changed: {path}')
    return path


def neighbours(basin, cells):
    """Distinct wet neighbours of land cells. Only longitude wraps."""
    mask = np.zeros_like(basin, dtype=bool)
    for cell in cells:
        i, j = divmod(int(cell), basin.shape[1])
        if basin[i, j] != 0:
            raise ValueError(f'Expected land at {cell}')
        mask[max(0, i-1):i+2, j] = True
        mask[i, [(j-1) % basin.shape[1], (j+1) % basin.shape[1]]] = True
    return mask & (basin > 0)


def summary(values, weights):
    """Rows are equally spaced times, columns are wet cells."""
    if not np.isfinite(values).all():
        raise ValueError('Nonfinite water temperature')

    def mean(x, scale=1):
        return round(float(np.average(x.mean(axis=0), weights=weights)) * scale, 4)

    return dict(cells=len(weights), mean_C=mean(values),
                min_C=round(float(values.min()), 4), max_C=round(float(values.max()), 4),
                pct_12_to_17_C=mean((values >= 12) & (values <= 17), 100),
                pct_at_least_20_C=mean(values >= 20, 100))


def read_case(root, case, producer, basin, coast):
    folder = root.parent / case['archive']
    checked(folder / 'map.npz', producer['grid'])
    path = folder / 'runs/basin'
    checked(path / 'input.json', case['settings'])
    config = checked(path / 'sea.json', producer['ocean_config'])
    for name, sha in json.loads(config.read_text())['grid'].items():
        checked(path / name, sha)

    # Native grid files include two polar rows and run south to north.
    wet = np.fromfile(path / 'hFacC.data', '>f8').reshape(15, 34, 64)[:, -2:0:-1]
    edges = -np.fromfile(path / 'RF.data', '>f8')
    np.testing.assert_array_equal(edges[[0, 1, 7, 8, 11, 12, 13]], [0, 4, 98, 153, 623, 1003, 1618])
    np.testing.assert_array_equal(wet[0], basin > 0)
    depth = (wet * np.diff(edges)[:, None, None]).sum(axis=0)
    near, south = basin == 125, basin == 143
    deep = south & (depth >= 1210)
    masks = dict(near_surface=near, all_fresh_surface=(basin > 0) & ~south,
                 mild_shore_surface=coast, south_surface=south,
                 near_98_153=near & (wet[7] == 1), south_623_1003=deep, south_1003_1618=deep)
    series = {key: [] for key in masks}
    years = case['years'][10:]
    np.testing.assert_array_equal([y['year'] for y in years], np.arange(71, 81))
    for year in years:
        tag = f"{year['year']:05d}"
        native = checked(path / f'series.{tag}', year['series'])
        salt = json.loads(checked(path / f'salt.{tag}.json', year['salt']).read_text())
        # Skip initial state. Each record carries the interval mean and final profile.
        records = np.memmap(native, dtype='>f8', mode='r').reshape(-1, 32, 64)[17:].reshape(120, 28, 32, 64)
        surface, profile = records[:, 9], records[:, 13:]
        np.testing.assert_allclose(surface[:, south].min(), salt['min_interval_c'])
        np.testing.assert_allclose(profile[:, 0, south].min(), salt['min_surface_c'])
        layers = dict(near_98_153=7, south_623_1003=11, south_1003_1618=12)
        for key, mask in masks.items():
            field = profile[:, layers[key]] if key in layers else surface
            series[key].append(field[:, mask])

    area = np.broadcast_to(np.polynomial.legendre.leggauss(32)[1][::-1, None], basin.shape)
    result = {key: summary(np.concatenate(rows), area[masks[key]]) for key, rows in series.items()}
    result['near_surface_final_year'] = summary(series['near_surface'][-1], area[near])
    return result


def calculate(root, shores):
    meta = json.loads(checked(root / 'extract/coupled_seasons.json', MANIFEST).read_text())
    cells = json.loads(checked(shores, SHORES).read_text())['cells']
    with np.load(checked(root / 'extract/monthly.npz', meta['sha256'])) as monthly:
        basin = monthly['basin']
    coast = neighbours(basin, cells)
    if (basin[coast] == 143).any():
        raise ValueError('Expected freshwater neighbours')
    return dict(schema='terluna.research.fish-temperatures/1',
                producer={'fish_temperatures.py': digest(Path(__file__)),
                          'coupled_seasons.json': MANIFEST, 'shore_weather.json': SHORES},
                evidence='Two adjusting coupled runs. No fish, river or farm simulation.',
                reading_rule='Coupled years 11–20. Area and time weighted over each mask. '
                             'Surface is a 71.5 h mean over 0–4 m. Deeper layers are snapshots. '
                             'Southern profiles include columns at least 1210 m deep. '
                             'Temperature percentages describe samples, not habitat or biological success.',
                shore_water_cells=np.flatnonzero(coast).tolist(),
                cases={name: read_case(root, case, meta['producer'], basin, coast)
                       for name, case in meta['cases'].items()})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('control', type=Path)
    parser.add_argument('shore_weather', type=Path)
    args = parser.parse_args()
    print(json.dumps(calculate(args.control.resolve(), args.shore_weather), indent=2, allow_nan=False))
