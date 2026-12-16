"""Continue a private copy of either archived circulating ocean run on GEEKOM."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise RuntimeError("Checks must be enabled")
HERE = Path(__file__).resolve().parent
AGENTS = Path('/media/projectspace/world-crafting-research/agents')
SOURCES = {'reference': 'near_sea_20261213_ShFLWBjU', 'ascent': 'cloud_seas_20261213_91xRDxyk'}
PINS = {
    'reference': ('b388c99d28a14217fd1164b5f6198a32981bcc99fe67a900e377deada2da1528',
                  'cdd3d174ffd123e38643dae960b72257e3371ee655e8d1e2cf424ce2edbb7174',
                  '6ad71057410947d07e8022ae8e0b0e4cc37ea2217e658f5063c3fe94e0aca502',
                  '128f27765cdf4f9b40327ef04c48c944bdc1a2de3670c0917d024ea158356fa9'),
    'ascent': ('d8cad76ab82fed37bb9c29e3d65ee7c801eca549c550e600523b7a9611cf186c',
               'b1db637a608dbf10dbb0568f4c35d2057f07a07f838a5de39335e00fb86d6581',
               'd1c8adb670a0dd598b0aedb1d8e689f6e35e69e0262aeb090de3711a7c3f1363',
               '4c8791f068b788a9ab4a3f5ee9d8bdf6d4796d769d79097c1600eb6e6ddddf41')
}


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main(label, action):
    assert HERE == Path.cwd() and HERE.parent == AGENTS
    assert HERE.name.startswith('terluna_seasons_') and HERE.name.endswith('_' + label)
    assert action in ('check', 'extend')
    original = AGENTS / SOURCES[label]
    case = HERE / 'runs/basin'
    assert case.resolve() == case and not case.samefile(original / 'runs/basin')
    record = AGENTS / SOURCES['reference'] / 'paired.json'
    assert sha(record) == 'eed06476125e1b0499a9491b564d743231b5c0bdd96f9fc2f82a4ad9059ccbd6'
    for file, digest in json.loads(record.read_text())['hashes'].items():
        assert sha(HERE / file) == digest, file
    subprocess.run(['sha256sum', '-c', '--quiet', 'fingerprints3'], check=True)
    assert sha(case / 'sea.json') == '2122a89b59da1825e23db28efc3be0c5058ed76812f38833b9ce9998918fd79c'
    keys = ('input.json', 'year.00062.json', 'ocean.00062.json', 'salt.00062.json')
    for name, digest in zip(keys, PINS[label], strict=True):
        assert sha(case / name) == sha(original / 'runs/basin' / name) == digest, name
    import marine_driver as m
    assert m.W == HERE and m.run.W == HERE and m.seas.YEAR == 17160
    conf = m.read(case / 'input.json')
    sea = m.read(case / 'sea.json')
    assert m.files(case, conf['inputs']) == conf['inputs']
    assert m.files(case, m.grid_files()) == sea['grid']
    assert conf['mode'] == {'reference': 1, 'ascent': 2}[label]
    assert all((case / f'{kind}.pipe').is_fifo() for kind in ('air', 'sea'))
    m.run.modes['basin'] = conf['mode']
    for year in range(61, 81):
        k = f'{year:05d}'
        if year > 62:
            if action == 'check':
                break
            if not (case / f'year.{k}.json').exists():
                m.segment(case, year, 60)
        m.check_year(case, year, 60)
        m.check_salt(case, year, 60)
        m.weather('basin', year)
        air = m.read(case / f'year.{k}.json')
        ocean = m.read(case / f'ocean.{k}.json')
        sal = m.read(case / f'salt.{k}.json')
        assert sal['salt_relative_max'] < 1e-7 and sal['min_surface_c'] > 0
        assert ocean['steps'] == 17160 and ocean['atmosphere'] == air['sha256']['MOST_REST']
        if year > 61:
            assert ocean['initial'] == m.read(case / f'ocean.{year-1:05d}.json')['pickup']
        for key in ('MOST', 'MOST_DIAG'):
            assert sha(case / f'{key}.{k}') == air['sha256'][key]
        assert sha(HERE / f'weather/basin.{k}.npz') == m.read(HERE / f'weather/basin.{k}.json')['file']
        m.run.msg(label, year, 'verified', air['temperature'], 'K', sal['min_surface_c'], 'C saline minimum')
    if action == 'extend':
        m.run.msg(label, '20-year trends', m.trend(case, 80))
        m.run.msg(label, 'finished', 80)


if __name__ == '__main__':
    main(*sys.argv[1:])
