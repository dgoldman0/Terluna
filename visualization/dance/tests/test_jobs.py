"""Jobs on a machine: started detached, waited on, their outputs brought back, their times remembered.

    python -m pytest visualization/dance/tests

The machine here is this one, described as any other: a folder stands for its research drive and another for ours.
"""
import json
import os
import subprocess
import sys
import time

import pytest

from visualization.dance import jobs as J

WRITE = ('import sys, pathlib; p = pathlib.Path(sys.argv[1]); p.parent.mkdir(parents=True, exist_ok=True); '
         'p.write_text("made there"); print("hello from the job")')


@pytest.fixture
def here(tmp_path, monkeypatch):
    """A machine reached without ssh whose drive is one folder, with this machine's drive another."""
    theirs, ours = tmp_path / 'their_drive', tmp_path / 'our_drive'
    (theirs / 'checkout').mkdir(parents=True)
    ours.mkdir()
    table = {'here': dict(ssh=None, drive=str(theirs), checkout='checkout', python=sys.executable,
                          env={'FROM_THE_MACHINE': '{drive}/tools'}, nice=0), 'default': 'here'}
    (tmp_path / 'machines.json').write_text(json.dumps(table))
    monkeypatch.setenv('TERLUNA_MACHINES', str(tmp_path / 'machines.json'))
    monkeypatch.setattr(J, 'DRIVE', ours)
    return theirs, ours


def test_a_job_runs_there_and_its_outputs_and_record_come_back(here):
    theirs, ours = here
    r = J.run('write', ['python', '-c', WRITE, 'drive:results/out.txt'], outs=['drive:results/out.txt'], do_sync=False)
    assert r['state'] == 'done' and r['rc'] == 0 and r['machine'] == 'here'
    assert r['log_tail'] == ['hello from the job'] and r['expected_s'] is None and r['expected_from'] == 0
    assert (theirs / 'results' / 'out.txt').read_text() == 'made there'
    assert (ours / 'results' / 'out.txt').read_text() == 'made there'
    record = ours / J.JOBS / r['id']
    assert json.loads((record / 'job.json').read_text())['label'] == 'write' and (record / 'log.txt').exists()
    assert not any(f.get('missing') or f.get('error') for f in r['fetched'])
    # its time is remembered, and the next job of the label is told what to expect
    assert [t['id'] for t in J.times('write')] == [r['id']]
    assert J.expected_s('write') == (r['wall_s'], 1) and J.expected_s('another') == (None, 0)


def test_the_machines_environment_reaches_the_job_and_a_folder_comes_back_whole(here):
    theirs, ours = here
    code = ('import os, sys, pathlib; d = pathlib.Path(sys.argv[1]); d.mkdir(parents=True); '
            '(d / "a.txt").write_text(os.environ["FROM_THE_MACHINE"]); (d / "b.txt").write_text(os.environ["GIVEN"]); '
            '(d / "c.txt").write_text(os.environ["TERLUNA_RESEARCH"] + " " + os.getcwd())')
    r = J.run('folder', ['python', '-c', code, 'drive:made'], outs=['drive:made', 'drive:never_made'],
              env={'GIVEN': 'for this job'}, do_sync=False)
    assert r['rc'] == 0
    assert (ours / 'made' / 'a.txt').read_text() == f'{theirs}/tools'
    assert (ours / 'made' / 'b.txt').read_text() == 'for this job'
    assert (ours / 'made' / 'c.txt').read_text() == f'{theirs} {theirs / "checkout"}'
    assert [f for f in r['fetched'] if f.get('missing')] == [dict(path=str(ours / 'never_made'), missing=True)]


def test_an_input_is_taken_there_before_the_job_starts(here):
    theirs, ours = here
    (ours / 'motions').mkdir()
    (ours / 'motions' / 'sketch.npz').write_text('a motion made here')
    code = 'import sys, pathlib; print(pathlib.Path(sys.argv[1]).read_text())'
    r = J.run('read', ['python', '-c', code, 'drive:motions/sketch.npz'], sends=['drive:motions/sketch.npz'], do_sync=False)
    assert r['rc'] == 0 and r['log_tail'] == ['a motion made here'] and r['sent'] == [f'{theirs}/motions/sketch.npz']
    with pytest.raises(SystemExit, match='is not on this drive'):
        J.run('read', ['python', '-c', code, 'drive:motions/none.npz'], sends=['drive:motions/none.npz'], do_sync=False)


def test_a_job_that_fails_says_so_and_does_not_count_toward_the_expected_time(here):
    r = J.run('fail', ['python', '-c', 'import sys; print("it went wrong"); sys.exit(3)'], do_sync=False)
    assert r['state'] == 'done' and r['rc'] == 3 and r['log_tail'] == ['it went wrong']
    assert J.expected_s('fail') == (None, 0) and len(J.times('fail')) == 1
    assert J.main(['run', 'fail', '--no-sync', '--', 'python', '-c', 'raise SystemExit(2)']) == 1


def test_a_job_outlives_the_call_and_stop_ends_only_that_jobs_own_process(here):
    m = J.machine()
    r = J.run('sleep', ['python', '-c', 'import time; time.sleep(60)'], do_sync=False, do_wait=False)
    assert 'rc' not in r
    time.sleep(0.5)
    assert J.read_record(m, r['id'])['state'] == 'running'
    assert [row[:2] for row in J.listing(m)] == [[r['id'], 'running']]
    assert J.wait(m, r['id'], timeout=0.5)['state'] == 'running'          # a wait that gives up leaves it running
    pid = int((J.Path(J.job_dir(m, r['id'])) / 'pid').read_text())
    assert J.stop(m, r['id']) == 'stopped'
    time.sleep(0.3)
    done = J.read_record(m, r['id'])
    assert done['state'] == 'done' and done['rc'] == 143
    assert subprocess.run(['ps', '-p', str(pid)], capture_output=True).returncode != 0
    assert J.stop(m, r['id']) == 'already-ended'
    # a recorded process that is no longer this job's script is left alone
    other = J.run('sleep', ['python', '-c', 'import time; time.sleep(60)'], do_sync=False, do_wait=False)
    time.sleep(0.5)
    d = J.Path(J.job_dir(m, other['id']))
    real = d.joinpath('pid').read_text()
    d.joinpath('pid').write_text(str(os.getpid()))
    assert J.stop(m, other['id']) == 'not-this-jobs-process'
    d.joinpath('pid').write_text(real)
    assert J.stop(m, other['id']) == 'stopped'


def test_sync_sends_the_working_tree_as_it_stands(here, tmp_path):
    theirs, _ = here
    tree = tmp_path / 'tree'
    (tree / 'pkg').mkdir(parents=True)
    git = lambda *a: subprocess.run(['git', '-C', str(tree), *a], check=True, capture_output=True)
    git('init', '-q')
    (tree / 'pkg' / 'committed.py').write_text('1')
    (tree / '.gitignore').write_text('ignored.bin\n')
    git('add', '.')
    git('-c', 'user.name=t', '-c', 'user.email=t@example.org', 'commit', '-q', '-m', 'first')
    (tree / 'pkg' / 'committed.py').write_text('2, not committed')
    (tree / 'pkg' / 'new.py').write_text('untracked')
    (tree / 'ignored.bin').write_text('never sent')
    record = J.sync(J.machine(), tree)
    checkout = theirs / 'checkout'
    assert (checkout / 'pkg' / 'committed.py').read_text() == '2, not committed'
    assert (checkout / 'pkg' / 'new.py').read_text() == 'untracked' and not (checkout / 'ignored.bin').exists()
    assert record['uncommitted_changes'] and record['files'] == 3 and len(record['commit']) == 40
    assert json.loads((checkout / 'SYNC.json').read_text())['commit'] == record['commit']


def test_paths_map_between_the_two_drives_and_stay_on_them(here):
    theirs, ours = here
    m = J.machine()
    assert J.remote(m, 'drive:a/b.npz') == f'{theirs}/a/b.npz' and J.remote(m, '/elsewhere/x') == '/elsewhere/x'
    assert J.local(m, 'drive:a/b.npz') == ours / 'a' / 'b.npz' == J.local(m, f'{theirs}/a/b.npz')
    with pytest.raises(SystemExit, match='not on the research drive'):
        J.local(m, '/elsewhere/x')
    with pytest.raises(SystemExit, match='no machine'):
        J.machine('nowhere')
