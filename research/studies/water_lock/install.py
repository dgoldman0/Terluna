"""Assemble the Terluna coupled model in a private directory on GEEKOM."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

W = Path(__file__).resolve().parent
AGENTS = Path('/media/projectspace/world-crafting-research/agents')
SRC = AGENTS/'seas_20261213_ZrEZyxH9/air2/plasim/src'
RAIN = AGENTS/'falling_water_20261217_NFkK2Vhw'
GAS = AGENTS/'terluna_bootstrap_20261216_GqVjzUFP'
PAIR = '3eaaa60d066788039956f94ef4bb660385964be0344404fd8d23a11a713d03fd'
SEA = '2122a89b59da1825e23db28efc3be0c5058ed76812f38833b9ce9998918fd79c'
CONFIG = 'a1e94aa5b356b3c53994f784b2326bd0e3e3fbdd4f24bb16100691231482fcd3'
DRIVER = {
    'base.py': '3ca6e41c173e4050c3a8bf178461d9798a554b3747be7b60885f2dbd060eb9b8',
    'marine_driver.py': '465a95f22fc49ee0e3a2a946f4e4b6895073059d9c95066e5fe0f874983c0051',
    'weather.py': 'edd9c74fc3d46aaf4835238b9ed6acecac7045d8ad7a89ef4c2655009dba6818',
    'salt_balance.py': 'a3da922ebf44ae6178ca817e562deb168c5b3b38128705adc5212277b69534f8',
    'vertical.py': '036497da270ede0babf70f62fb1897d8dc7ae4e9a6cabbd20b36b5576e7b7e58',
    'fingerprints3': '7373a110f4b48bdfadb576c722d4ef22be8e8925d8fe7036d63e8a878050bbd1',
    'map.npz': '62a2c910752403d7e889f606a28501148c0e308e72ae100957e7f7ca83c762c3',
}
REPLAY = {
    'falling-water.patch': 'fd87319b07e01512bf97f4d24c3b5d8c4e199b97f0c664d4a59d912ac6d68043',
    'checked_reader.py': 'e798623399837e8bbaffe96d35e5ba08dc6ab813a17fa0235c307d4755dcafce',
    'plasim_column.py': '3ceb39caa1986a1fe62ece7fc93fc3ab1485f137895843942f8578c4471c07ee',
}


def guard():
    if not __debug__ or Path.cwd() != W or W.parent != AGENTS or not W.name.startswith('terluna_lock_'):
        raise RuntimeError('Run only in a dedicated GEEKOM directory, with assertions enabled')


def sha(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def check(p, digest):
    if sha(p) != digest:
        raise ValueError(f'Unexpected bytes at {p}')
    return p


def read(p):
    return json.loads(p.read_bytes())


def save(path, obj):
    with path.open('x') as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write('\n')


def replace_one(path, a, b):
    text = path.read_text()
    assert text.count(a) == 1, a
    path.write_text(text.replace(a, b))


def stage():
    guard()
    parent = AGENTS/read(check(W/'paired_sources.json', PAIR))['run']
    for name in ('runs', 'weather', 'reduced', 'water'):
        (W/name).mkdir()
    for name in ('marine', 'sea-marine'):
        shutil.copytree(parent/name, W/name, symlinks=True)
    for origin, pins in [(parent, DRIVER), (RAIN, REPLAY)]:
        for name, h in pins.items():
            shutil.copy2(check(origin/name, h), W/name)
    src = W/'air2/plasim/src'
    shutil.copytree(SRC, src)
    subprocess.run(['sha256sum', '-c', '--quiet', 'fingerprints3'], check=True)
    check(src/'rainmod.f90', 'f8462e2938c40275ccbb9f2fc84fe542c747587dd8727f53242abddfbcc48f6e')
    check(src/'radmod.f90', '97117e177db4bdb03640eb59a3a08693408ff62992e376f4ba80dfd5acbe54e2')
    subprocess.run(['patch', '-F0', '-p1', '-i', W/'falling-water.patch'], cwd=W/'air2', check=True)
    replace_one(src/'radmod.f90', '      if (cloud_recipe==2) dql(:,1:nlev)=saved_condensate',
                '      call atlas_sample\n      if (cloud_recipe==2) dql(:,1:nlev)=saved_condensate')
    replace_one(src/'radmod.f90', '      return\n      end subroutine lwr',
                '      call trace_flux(ztaucc0)\n      return\n      end subroutine lwr')
    with (src/'radmod.f90').open('a') as f:
        f.write("\n      include 'water.inc'\n")
    for name in ('atmosphere', 'shared', 'research', 'protection', 'provisioning'):
        shutil.copytree(GAS/name, W/name)
    print('Staged', parent.name, flush=True)


def build():
    guard()
    src = W/'air2/plasim/src'
    shutil.copy2(W/'water.inc', src/'water.inc')
    (src/'radmod.f90').touch()
    # The two-way pipe exchange lives in oceanmod.f90, independent of the LSG stub.
    subprocess.run(['make', '-j1', 'OCEANCOUP=cpl_stub', 'plasim.x'], cwd=src, check=True)
    files = {f.name: sha(f) for f in src.iterdir() if f.is_file()}
    save(W/'build.json', files)


def prepare(case, prior, table=None):
    guard()
    meta = read(check(W/'paired_sources.json', PAIR))
    folder = W/'runs'/case
    folder.mkdir()
    src = AGENTS/meta['run']/'runs/natural'
    config = read(check(src/'input.json', CONFIG))
    row = next(x for x in meta['cases']['natural'] if x['year'] == prior)
    k = f'{prior:05d}'
    sea = read(check(src/'sea.json', SEA))
    files = {**config['inputs'], **sea['grid'], **row['ocean_at_end'], 'sea.json': SEA,
             f'MOST_REST.{k}': row['end'], f'series.{k}': row['series'],
             f'ocean.{k}.json': row['ocean'], f'salt.{k}.json': row['salt']}
    del files['MOST_REST.00079']
    for name, h in files.items():
        shutil.copy2(check(src/name, h), folder/name)
        check(folder/name, h)
    y = read(src/f'year.{k}.json')
    assert y['sha256']['MOST_REST'] == row['end'] and y['sha256']['MOST'] == row['raw']
    shutil.copy2(src/f'year.{k}.json', folder)
    for name in ('air.pipe', 'sea.pipe'):
        os.mkfifo(folder/name)
    replace_one(folder/'rainmod_namelist', '&rainmod_nl', '&rainmod_nl\n NFALLSTEPS = 13')
    inputs = {n: sha(folder/n) for n in config['inputs'] if not n.startswith('MOST_REST')}
    if table:
        shutil.copy2(W/table, folder/'trace_table.dat')
        inputs['trace_table.dat'] = sha(folder/'trace_table.dat')
    save(folder/'input.json', dict(case=case, parent=CONFIG, prior=prior, inputs=inputs,
                                   freeze=config['freeze'], depth=config['depth'], mode=config['mode'],
                                   exe=read(W/'build.json')['plasim.x'], table=table,
                                   start=row['end'], initial_ocean=row['ocean_at_end']))


if __name__ == '__main__':
    import sys
    if sys.argv[1] == 'stage':
        stage()
    elif sys.argv[1] == 'build':
        build()
    elif sys.argv[1] == 'control':
        prepare('control', 88)
    elif sys.argv[1] == 'warm':
        prepare('warm', 89, 'test_native/trace_table.dat')
