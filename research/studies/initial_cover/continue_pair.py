"""Continue the two matching snow starts in a fresh GEEKOM directory."""
from pathlib import Path
import argparse
import os
import shutil
import subprocess

from experiment import AGENTS, START, archive, check, digest, read

HERE = Path(__file__).resolve().parent
PARENT = '4cc4aefd7ca8fd613ca2d9d38ce64d0011bce5ace07765415efcdc18f1a6c4cd'
SEA = '2122a89b59da1825e23db28efc3be0c5058ed76812f38833b9ce9998918fd79c'
PAIR = ('natural', 'snow')


def inputs():
    return read(check(HERE/'cover_inputs.json', PARENT))


def stage():
    meta = inputs()
    original = AGENTS/meta['run']
    src, parent = archive()
    parent_inputs = read(check(src/'runs/basin/input.json', parent['settings']))['inputs']
    expected = {k: v for k, v in parent_inputs.items() if k != 'MOST_REST.00060'}
    for name in ('marine', 'air2', 'sea-marine'):
        shutil.copytree(original/name, HERE/name, symlinks=True)
    for name, sha in meta['producer'].items():
        if name in ('launch.sh', 'extract.py'):
            continue
        if name != 'experiment.py':
            shutil.copy2(check(original/name, sha), HERE/name)
        check(HERE/name, sha)
    subprocess.run(['sha256sum', '-c', '--quiet', 'fingerprints3'], check=True)
    for name in ('tmp', 'runs', 'weather', 'reduced'):
        (HERE/name).mkdir()
    for name in PAIR:
        d = HERE/'runs'/name
        d.mkdir()
        p = original/'runs'/name
        prior = meta['cases'][name]
        conf = read(p/'input.json')
        assert conf['mode'] == 2 and conf['freeze'] == 273.15 and conf['case'] == name
        assert conf['inputs'] == {**expected, 'MOST_REST.00079': prior['start']}
        sea = read(check(p/'sea.json', SEA))
        files = {**conf['inputs'], **sea['grid'], **prior['ocean_at_end'], 'sea.json': SEA,
                 'MOST_REST.00080': prior['end'], 'series.00080': prior['series'],
                 'ocean.00080.json': prior['ocean'], 'salt.00080.json': prior['salt']}
        for key, sha in files.items():
            shutil.copy2(check(p/key, sha), d/key)
            check(d/key, sha)
        first = read(p/'year.00080.json')
        assert first['initial'] == prior['start'] and first['sha256']['MOST_REST'] == prior['end']
        assert first['sha256']['MOST'] == prior['raw']
        for key in ('year.00080.json', 'input.json'):
            shutil.copy2(p/key, d/key)
        for pipe in ('air.pipe', 'sea.pipe'):
            os.mkfifo(d/pipe)
        print('Validated coupled year 20', name, prior['end'], flush=True)


def advance(name, first, last):
    import marine_driver as driver

    meta = inputs()
    for path, sha in meta['producer'].items():
        if path not in ('launch.sh', 'extract.py'):
            check(HERE/path, sha)
    check(driver.atm, meta['atmosphere'])
    check(driver.ocean, meta['ocean'])
    folder = HERE/'runs'/name
    check(folder/'sea.json', SEA)
    conf = read(folder/'input.json')
    assert conf['mode'] == 2 and driver.files(folder, conf['inputs']) == conf['inputs']
    driver.run.modes[name] = 2
    for year in range(first, last+1):
        k = f'{year-1:05d}'
        old = read(folder/f'ocean.{k}.json')
        check(folder/f'MOST_REST.{k}', old['atmosphere'])
        check(folder/f'series.{k}', old['series'])
        assert not (folder/f'year.{year:05d}.json').exists()
        # The intervention took place at step zero of year 80. Later ocean parents
        # are the preceding year of this same case, including its salinity state.
        driver.segment(folder, year, START)
        driver.check_year(folder, year, START)
        driver.check_salt(folder, year, START)
        driver.weather(name, year)
        info = read(folder/f'salt.{year:05d}.json')
        assert info['salt_relative_max'] < 1.e-7 and info['min_surface_c'] > 0
        driver.run.msg(name, 'verified', year)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=('stage', *PAIR))
    p.add_argument('first', type=int, nargs='?')
    p.add_argument('last', type=int, nargs='?')
    args = p.parse_args()
    if not __debug__ or Path.cwd() != HERE or HERE.parent != AGENTS or not HERE.name.startswith('terluna_persistence_'):
        raise RuntimeError('Use a dedicated GEEKOM experiment directory with assertions enabled')
    if args.action == 'stage':
        stage()
    else:
        assert 81 <= args.first <= args.last
        advance(args.action, args.first, args.last)
