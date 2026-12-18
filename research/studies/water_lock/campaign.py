"""Run the verified configuration, preserve the streams and report every twenty years."""
import hashlib
from pathlib import Path
import subprocess
import sys

from install import W, guard, check, read, save, sha
from combine import combine
from run_lock import run, MAX_YEAR


def pack(tag):
    """Replace only this run's temporary streams with verified lossless copies."""
    guard()
    path = W/'water'/tag
    record = read(path.with_suffix(path.suffix+'.json'))
    files = record['streams']
    assert len(files) == 16
    result = {}
    for name, expected in files.items():
        assert Path(name).name == name and name.endswith('.bin')
        original = path/name
        dest = path/(name+'.zst')
        assert not original.is_symlink() and not dest.is_symlink()
        if not dest.exists():
            subprocess.run(['zstd', '-q', '-1', '-T1', '--check', str(original), '-o', str(dest)], check=True)
        with subprocess.Popen(['zstd', '-qdc', dest], stdout=subprocess.PIPE) as proc:
            recovered = hashlib.file_digest(proc.stdout, 'sha256').hexdigest()
            assert proc.wait() == 0
        if recovered != expected:
            raise ValueError(f'Could not recover {original}')
        result[dest.name] = dict(bytes=dest.stat().st_size, sha256=sha(dest), unpacked=recovered)
        if original.exists():
            check(original, expected).unlink()
    save(path/'packed.json', result)
    print('Verified lossless streams', tag, sum(x['bytes'] for x in result.values()), flush=True)


def campaign(first, last):
    guard()
    assert 91 <= first <= last <= MAX_YEAR
    assert (W/'pilot.exit').read_text().strip() == '0'
    pins = read(W/'start.90.json')['files']
    # The pilot used the shorter filenames in the first copy on the drive.
    aliases = {'atlas.py': 'vertical_water.py', 'forcing.py': 'methane_forcing.py'}
    for name, h in pins.items():
        if name == 'run_lock.py' and (W/'pilot_source').exists():
            original = check(W/'pilot_source'/name, h).read_text()
            renamed = original.replace('from forcing import', 'from methane_forcing import')
            renamed = renamed.replace('from atlas import', 'from vertical_water import')
            for short, long in aliases.items():
                renamed = renamed.replace("'"+short+"'", "'"+long+"'")
            assert (W/name).read_text() == renamed
        else:
            check(W/aliases.get(name, name), h)
    save(W/f'campaign.{first}.json', dict(first=first, last=last, code=sha(W/'campaign.py'),
                                          atlas=sha(W/'combine.py'), pilot=sha(W/'start.90.json')))
    for y in range(first, last+1):
        run(y, y)
        pack(f'warm.{y:05d}')
        if (y-89) % 20 == 0:
            result = read(W/f'review.{y}.json')
            meta = combine(W, 'warm', y-79, y-60, W/f'window_{y-79}_{y-60}.npz')
            print('Window atlas', meta['coupled_years'], meta['sha256'], flush=True)
            if result['eligible']:
                break


if __name__ == '__main__':
    if sys.argv[1] == 'pack':
        for tag in sys.argv[2:]:
            pack(tag)
    else:
        campaign(int(sys.argv[1]), int(sys.argv[2]))
