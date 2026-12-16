"""Change the initial polar cover once and run the archived coupled drivers on GEEKOM."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np

MANIFEST = '2e8164e708babdff3c74336e34bcf54aca0cde1efa2f65bc577831e42f36676b'
AGENTS = Path('/media/projectspace/world-crafting-research/agents')
CONTROL = AGENTS / 'terluna_seasons_20261216_1HZV0aVC'
CASES = ('bare', 'ice', 'snow', 'natural', 'deep', 'ice_deep')
SNOW_M = 0.05  # imposed snow water equivalent on the shore, in metres
START = 79


def digest(file):
    with file.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read(file):
    return json.loads(file.read_text())


def check(file, expected):
    if digest(file) != expected:
        raise ValueError(f'Changed input {file}')
    return file


def masks(basin):
    lake = basin == 112
    adjacent = np.roll(lake, 1, axis=1) | np.roll(lake, -1, axis=1)
    adjacent[1:] |= lake[:-1]
    adjacent[:-1] |= lake[1:]
    return lake, adjacent & (basin == 0)


def field(raw, key):
    """The restart stores one little-endian grid per selected Fortran record."""
    tag = key.ljust(16).encode()
    if raw.count(tag) != 1:
        raise ValueError(f'Missing or ambiguous field {key}')
    i = raw.index(tag) + 24
    for k in (i-4, i+16384):
        if int.from_bytes(raw[k:k+4], 'little') != 16384:
            raise ValueError(f'Invalid record size for {key}')
    return np.frombuffer(raw, '<f8', 2048, i).reshape(32, 64)


def initial(source, basin, case):
    """Leave the water column, atmosphere aloft, soil layers and all other cells intact."""
    if case not in CASES:
        raise ValueError(case)
    lake, shore = masks(basin)
    assert lake.sum() == 11 and shore.sum() == 10
    raw = bytearray(source)

    def grid(name):
        return field(raw, name)

    def set_grid(key, mask, values):
        grid(key)[mask] = values

    # Water beneath the ice is already at freezing. On removal, expose it directly.
    assert np.all(grid('ysst')[lake] == 273.15)
    assert np.all(grid('dtsl')[shore] < 273.15)
    if case in ('bare', 'snow', 'deep'):
        open_water = lake & (grid('xicec') == 0) & (grid('xts') == grid('ysst'))
        assert open_water.any()
        # seamod sets the open-water roughness at initialization, then recomputes
        # it from surface stress. The saved open-cell values depend on wind.
        set_grid('dz0', lake & (grid('xicec') == 1), 1.5e-5)
        for name in ('dalb', 'dsalb1', 'dsalb2', 'drhs'):
            values = grid(name)[open_water]
            np.testing.assert_allclose(values, values[0], rtol=0, atol=1.e-12)
            set_grid(name, lake, values[0])
        for name in ('xicec', 'xicecc', 'xiced', 'xsnow', 'dicec', 'diced'):
            set_grid(name, lake, 0.)
        for name in ('xts', 'dts', 'dt'):
            set_grid(name, lake, grid('ysst')[lake])

    # landmod.f90, landstep. Match the archived albedo before changing snow depth.
    if case not in ('natural', 'snow'):
        ts = grid('dtsl')[shore]
        forest = grid('dforest')[shore]
        assert np.all(forest == .5)
        assert np.all(grid('dwmax')[shore] > 0)
        def albedo(z, broadband):
            # Spectral limits from MOST_DIAG.00079, forest factors from landmod.
            low, high = (.4, .8) if broadband else (.40265521590889275, .80688488167493644)
            lo = low*(1-forest) + .375*high*forest
            hi = high*(1-.5*forest)
            snow_albedo = np.clip(hi - (hi-lo)*(ts-263.16)/10., lo, hi)
            return .2 + (snow_albedo-.2)*z/(z+.01)

        depth = SNOW_M if case in ('deep', 'ice_deep') else 0.
        for name in ('dalb', 'dsalb1', 'dsalb2'):
            np.testing.assert_allclose(grid(name)[shore], albedo(grid('dsnowz')[shore], name == 'dalb'), atol=1.e-7)
            set_grid(name, shore, albedo(depth, name == 'dalb'))
        set_grid('dsnowz', shore, depth)
        set_grid('dsnowt', shore, ts if depth else 273.16)
        availability = grid('dwatc')[shore] / (.4 * grid('dwmax')[shore])
        set_grid('drhs', shore, 1. if depth else np.minimum(1., availability))
    return bytes(raw)


def archive():
    manifest = read(check(CONTROL/'extract/coupled_seasons.json', MANIFEST))
    case = manifest['cases']['ascent']
    return AGENTS / case['archive'], case


def stage(root):
    src, case = archive()
    row = case['years'][-2]
    assert row['year'] == START
    parent = src/'runs/basin'
    conf = read(check(parent/'input.json', case['settings']))
    sea = read(check(parent/'sea.json', '2122a89b59da1825e23db28efc3be0c5058ed76812f38833b9ce9998918fd79c'))
    assert conf['mode'] == 2
    for name in ('air2', 'marine', 'sea-marine'):
        shutil.copytree(src/name, root/name, symlinks=True)
    pins = {'base.py': '3ca6e41c173e4050c3a8bf178461d9798a554b3747be7b60885f2dbd060eb9b8',
            'marine_driver.py': sea['driver'], 'weather.py': sea['diagnostics'],
            'vertical.py': sea['layers'], 'salt_balance.py': sea['salt'],
            'fingerprints3': sea['fingerprints'], 'map.npz': '62a2c910752403d7e889f606a28501148c0e308e72ae100957e7f7ca83c762c3'}
    for name, sha in pins.items():
        shutil.copy2(check(src/name, sha), root/name)
    subprocess.run(['sha256sum', '-c', '--quiet', 'fingerprints3'], check=True)
    for sub in ('tmp', 'weather', 'reduced', 'runs', 'runs/basin'):
        (root/sub).mkdir()
    basin = np.load(root/'map.npz')['basin']
    ocean = read(check(parent/'ocean.00079.json', row['ocean']))
    for name, sha in [('ocean.00079.json', row['ocean']), ('salt.00079.json', row['salt']),
                      ('series.00079', row['series'])]:
        shutil.copy2(check(parent/name, sha), root/'runs/basin'/name)
    restart = check(parent/'MOST_REST.00079', row['end']).read_bytes()
    assert row['end'] == case['years'][-1]['start']
    for name in CASES:
        dest = root/'runs'/name
        dest.mkdir()
        inputs = {k: v for k, v in conf['inputs'].items() if k != 'MOST_REST.00060'}
        for key, sha in {**inputs, **ocean['pickup'], **sea['grid']}.items():
            shutil.copy2(check(parent/key, sha), dest/key)
        for pipe in ('air.pipe', 'sea.pipe'):
            os.mkfifo(dest/pipe)
        path = dest/'MOST_REST.00079'
        path.write_bytes(initial(restart, basin, name))
        inputs[path.name] = digest(path)
        record = dict(conf, case=name, base='ascent', inputs=inputs, parent=row['end'],
                      year=START, experiment=digest(root/'experiment.py'))
        (dest/'input.json').write_text(json.dumps(record, indent=2)+'\n')
        shutil.copy2(parent/'sea.json', dest/'sea.json')
        print(name, inputs[path.name], flush=True)


def run(root, case):
    import marine_driver as driver  # archived experimental runtime, only on GEEKOM

    folder = root/'runs'/case
    conf = read(folder/'input.json')
    assert conf['experiment'] == digest(root/'experiment.py')
    assert driver.files(folder, conf['inputs']) == conf['inputs']
    driver.run.modes[case] = conf['mode']
    driver.segment(folder, START+1, START)
    driver.check_year(folder, START+1, START)
    driver.check_salt(folder, START+1, START)
    driver.weather(case, START+1)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('stage', *CASES))
    action = parser.parse_args().action
    root = Path.cwd()
    if not __debug__ or root.parent != AGENTS or not root.name.startswith('terluna_cover_'):
        raise RuntimeError('Use a fresh GEEKOM experiment directory with assertions enabled')
    if action == 'stage':
        stage(root)
    else:
        run(root, action)
