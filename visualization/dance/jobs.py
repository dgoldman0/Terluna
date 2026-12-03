"""Jobs on the compute machine: send the code, start a command there, wait for it, bring its outputs back.

    python visualization/dance/jobs.py machines
    python visualization/dance/jobs.py sync [--machine NAME]
    python visualization/dance/jobs.py run LABEL [--machine NAME] [--card] [--send PATH ...] [--out PATH ...]
                                           [--no-wait] [--no-sync] [--env KEY=VALUE ...] -- COMMAND ...
    python visualization/dance/jobs.py status [ID]
    python visualization/dance/jobs.py wait ID [--timeout SECONDS]
    python visualization/dance/jobs.py fetch ID
    python visualization/dance/jobs.py stop ID
    python visualization/dance/jobs.py times [LABEL]

Part of the designer application's shell (humanities/dance/plan.md). Until 3 December every run on the compute
machine was started by hand: files copied over one by one, a command detached with its own done-file, a loop left
waiting on it, and its records copied back afterward. `run` does those steps as one, and answers with one JSON record:
the job's id, its exit code, how long it took beside how long such jobs have taken before, the end of its log, and
what was brought back.

A machine is described once, in machines.json on the research drive (TERLUNA_MACHINES names another file): how to
reach it (`ssh`, or null for this machine), its research drive, the checkout the code is sent to, its Python, the
environment its jobs need and their priority. Nothing about a machine is written in the repository.

    {"geekom": {"ssh": "geekom", "drive": "/media/projectspace/terluna-research",
                "checkout": "branches/humanities/checkout", "python": "venvs/dance/bin/python",
                "env": {"TERLUNA_CYCLES_DEVICE": "HIP"}, "nice": 10},
     "default": "geekom"}

`sync` sends the working tree as it stands, committed or not: every file Git tracks or would track. `run` syncs
first, then writes the job under dance-runs/jobs/ID on the machine and starts it detached, so it outlives the call.
In COMMAND the word `python` means the machine's Python and `drive:...` a path on its research drive. With --card
the job takes the machine's one slot for the graphics card and waits its turn (performance.py, the queue). Each
--send is a file or folder of this machine's drive to take to the same place on the machine's drive before the job
starts (a motion it reads), and each --out one to bring back the same way; the job's
own record and log always come back. LABEL names the kind of job (`solve`, `cloth-preview`), and `times` gives what
jobs of a label have taken; the expected time `run` prints is the median of those.

`stop` ends a job that this tool started and no other process: it reads the job's recorded process and checks that
the process is that job's own script before signalling its group.
"""
from __future__ import annotations

import argparse
import json
import os
import shlex
import statistics
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DRIVE = Path(os.environ.get('TERLUNA_RESEARCH', '/media/projectspace/terluna-research'))
JOBS = 'humanities/dance-runs/jobs'


def machines_file() -> Path:
    return Path(os.environ.get('TERLUNA_MACHINES', DRIVE / 'humanities' / 'dance-runs' / 'machines.json'))


def machine(name=None):
    table = json.loads(machines_file().read_text())
    name = name or table.get('default')
    if name not in table or name == 'default':
        raise SystemExit(f'no machine {name!r} in {machines_file()}; it has {sorted(k for k in table if k != "default")}')
    m = dict(table[name], name=name)
    m.setdefault('ssh', None)
    m.setdefault('env', {})
    m.setdefault('nice', 10)
    return m


def sh(m, script, timeout=None, check=True):
    """Run a bash script on the machine (over ssh, or here) and return its output."""
    cmd = ['ssh', m['ssh'], 'bash -s'] if m['ssh'] else ['bash', '-s']
    r = subprocess.run(cmd, input=script, capture_output=True, text=True, timeout=timeout)
    if check and r.returncode:
        raise SystemExit(f'{m["name"]}: {r.stderr.strip() or r.stdout.strip() or "command failed"}')
    return r.stdout


def remote(m, path) -> str:
    """A path on the machine: `drive:...` from its research drive, an absolute path as it is."""
    path = str(path)
    return str(Path(m['drive']) / path[6:]) if path.startswith('drive:') else path


def local(m, path) -> Path:
    """Where a path on the machine's drive belongs on this machine's drive."""
    path = str(path)
    rel = path[6:] if path.startswith('drive:') else os.path.relpath(path, m['drive'])
    if rel.startswith('..'):
        raise SystemExit(f'{path} is not on the research drive of {m["name"]}')
    return DRIVE / rel


def target(m, path):
    return f'{m["ssh"]}:{path}' if m['ssh'] else str(path)


# ---- the code -------------------------------------------------------------------------------------------------

def sync(m, worktree=ROOT):
    """Send the working tree as it stands (tracked files and those Git would track) to the machine's checkout."""
    files = subprocess.run(['git', '-C', str(worktree), 'ls-files', '-c', '-o', '--exclude-standard', '-z'],
                           capture_output=True, check=True).stdout
    present = b'\0'.join(f for f in files.split(b'\0') if f and (Path(worktree) / os.fsdecode(f)).is_file()) + b'\0'
    head = subprocess.run(['git', '-C', str(worktree), 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
    dirty = bool(subprocess.run(['git', '-C', str(worktree), 'status', '--porcelain'], capture_output=True,
                                text=True).stdout.strip())
    checkout = remote(m, 'drive:' + m['checkout'])
    sh(m, f'mkdir -p {shlex.quote(checkout)}')
    r = subprocess.run(['rsync', '-a', '--from0', '--files-from=-', f'{worktree}/', target(m, checkout + '/')],
                       input=present, capture_output=True)
    if r.returncode:
        raise SystemExit(f'sync to {m["name"]} failed: {r.stderr.decode().strip()}')
    record = dict(commit=head, uncommitted_changes=dirty, files=present.count(b'\0'),
                  at=time.strftime('%Y-%m-%d %H:%M:%S'))
    sh(m, f"cat > {shlex.quote(checkout)}/SYNC.json <<'SYNC_RECORD'\n{json.dumps(record)}\nSYNC_RECORD\n")
    return record


# ---- jobs -----------------------------------------------------------------------------------------------------

def history_file() -> Path:
    return DRIVE / JOBS / 'history.jsonl'


def times(label=None):
    rows = [json.loads(line) for line in history_file().read_text().splitlines()] if history_file().exists() else []
    return [r for r in rows if label is None or r['label'] == label]


def expected_s(label):
    """What jobs of this label that ended well have taken: the median, and how many there were."""
    took = [r['wall_s'] for r in times(label) if r.get('rc') == 0]
    return (statistics.median(took), len(took)) if took else (None, 0)


def job_dir(m, job_id):
    return remote(m, f'drive:{JOBS}/{job_id}')


def submit(m, label, command, card=False, outs=(), env=None):
    """Write a job on the machine and start it detached. Returns its record."""
    job_id = (time.strftime('%Y%m%d-%H%M%S') + '-' + ''.join(c if c.isalnum() else '_' for c in label)
              + '-' + os.urandom(2).hex())          # two jobs of a label may start in the same second
    d = job_dir(m, job_id)
    checkout = remote(m, 'drive:' + m['checkout'])
    python = remote(m, 'drive:' + m['python']) if not os.path.isabs(m['python']) else m['python']
    argv = [python if a == 'python' else remote(m, a) for a in command]
    if card:
        argv = [python, 'visualization/dance/performance.py', 'slot', label, '--'] + argv
    envs = dict({k: str(v).replace('{drive}', m['drive']) for k, v in m['env'].items()}, **(env or {}))
    exports = ' '.join(f'{k}={shlex.quote(v)}' for k, v in
                       dict(envs, PYTHONPATH=checkout, TERLUNA_RESEARCH=m['drive']).items())
    script = f"""#!/bin/bash
cd {shlex.quote(checkout)} || exit 97
export {exports}
echo $$ > {shlex.quote(d)}/pid
s=$(date +%s)
nice -n {int(m['nice'])} {' '.join(shlex.quote(a) for a in argv)} > {shlex.quote(d)}/log.txt 2>&1
echo $? > {shlex.quote(d)}/rc
echo $(( $(date +%s) - s )) > {shlex.quote(d)}/wall
touch {shlex.quote(d)}/done
"""
    record = dict(id=job_id, label=label, machine=m['name'], command=[str(a) for a in command], card=bool(card),
                  outs=[str(o) for o in outs], submitted=time.strftime('%Y-%m-%d %H:%M:%S'))
    start = f"""mkdir -p {shlex.quote(d)}
cat > {shlex.quote(d)}/job.json <<'JOB_RECORD'
{json.dumps(record)}
JOB_RECORD
cat > {shlex.quote(d)}/run.sh <<'JOB_SCRIPT'
{script}JOB_SCRIPT
chmod +x {shlex.quote(d)}/run.sh
setsid -f {shlex.quote(d)}/run.sh < /dev/null > /dev/null 2>&1
"""
    sh(m, start)
    return record


def read_record(m, job_id):
    d = job_dir(m, job_id)
    q = shlex.quote(d)
    out = sh(m, f'echo @@job; cat {q}/job.json 2>/dev/null; echo; echo @@rc; cat {q}/rc 2>/dev/null; echo; echo @@wall; '
                f'cat {q}/wall 2>/dev/null; echo; echo @@done; [ -f {q}/done ] && echo done; echo @@log; '
                f'tail -n 12 {q}/log.txt 2>/dev/null', check=False)
    part, name = {}, None
    for line in out.splitlines():
        if line.startswith('@@'):
            name = line[2:]
            part[name] = []
        elif name:
            part[name].append(line)
    text = lambda k: '\n'.join(part.get(k, [])).strip()
    if not text('job'):
        raise SystemExit(f'no job {job_id} on {m["name"]}')
    r = json.loads(text('job'))
    r['state'] = 'done' if text('done') == 'done' else 'running'
    if r['state'] == 'done':
        r['rc'], r['wall_s'] = int(text('rc') or 1), int(text('wall') or 0)
    r['log_tail'] = part.get('log', [])[-12:]
    return r


def wait(m, job_id, timeout=None):
    """Wait for a job to end (one quiet loop on the machine). Returns its record; state 'running' on a timeout."""
    d = job_dir(m, job_id)
    try:
        sh(m, f'until [ -f {shlex.quote(d)}/done ]; do sleep 3; done', timeout=timeout)
    except subprocess.TimeoutExpired:
        pass
    return read_record(m, job_id)


def fetch(m, record):
    """Bring a job's own record and its declared outputs back to this machine's drive."""
    got = []
    for path in [f'drive:{JOBS}/{record["id"]}'] + list(record.get('outs', [])):
        src, dst = remote(m, path), local(m, remote(m, path))
        if not sh(m, f'[ -e {shlex.quote(src)} ] && echo yes', check=False).strip():
            got.append(dict(path=str(dst), missing=True))
            continue
        folder = bool(sh(m, f'[ -d {shlex.quote(src)} ] && echo yes', check=False).strip())
        dst.parent.mkdir(parents=True, exist_ok=True)
        r = subprocess.run(['rsync', '-a', target(m, src + ('/' if folder else '')), str(dst) + ('/' if folder else '')],
                           capture_output=True, text=True)
        got.append(dict(path=str(dst)) if not r.returncode else dict(path=str(dst), error=r.stderr.strip()))
    return got


def send(m, paths):
    """Take files or folders of this machine's drive to the same places on the machine's drive (inputs a job reads)."""
    sent = []
    for path in paths:
        dst = remote(m, path)
        src = local(m, dst)
        if not src.exists():
            raise SystemExit(f'{src} is not on this drive, so it cannot be sent')
        sh(m, f'mkdir -p {shlex.quote(str(Path(dst).parent))}')
        slash = '/' if src.is_dir() else ''
        r = subprocess.run(['rsync', '-a', str(src) + slash, target(m, dst + slash)], capture_output=True, text=True)
        if r.returncode:
            raise SystemExit(f'sending {src} to {m["name"]} failed: {r.stderr.strip()}')
        sent.append(dst)
    return sent


def finish(m, record):
    """After a job has ended: fetch, and add its time to the history."""
    record['fetched'] = fetch(m, record)
    history_file().parent.mkdir(parents=True, exist_ok=True)
    seen = {r['id'] for r in times()}
    if record['id'] not in seen:
        with open(history_file(), 'a') as f:
            f.write(json.dumps({k: record.get(k) for k in ('id', 'label', 'machine', 'rc', 'wall_s', 'submitted')}) + '\n')
    return record


def run(label, command, machine_name=None, card=False, outs=(), env=None, do_sync=True, do_wait=True, timeout=None,
        sends=()):
    m = machine(machine_name)
    out = dict(label=label, machine=m['name'])
    if do_sync:
        out['sync'] = sync(m)
    if sends:
        out['sent'] = send(m, sends)
    median, n = expected_s(label)
    out['expected_s'] = median
    out['expected_from'] = n
    record = submit(m, label, command, card, outs, env)
    out.update(record)
    if do_wait:
        out.update(wait(m, record['id'], timeout))
        if out['state'] == 'done':
            finish(m, out)
    return out


def stop(m, job_id):
    """End a job this tool started: its recorded process, checked to be the job's own script, and that process's
    group. Returns what was done."""
    d = job_dir(m, job_id)
    script = f"""pid=$(cat {shlex.quote(d)}/pid 2>/dev/null)
[ -z "$pid" ] && {{ echo no-process-recorded; exit 0; }}
[ -f {shlex.quote(d)}/done ] && {{ echo already-ended; exit 0; }}
args=$(ps -ww -o args= -p "$pid" 2>/dev/null)
case "$args" in
  *{d}/run.sh*) kill -TERM -- -"$pid" 2>/dev/null || kill -TERM "$pid"; echo 143 > {shlex.quote(d)}/rc; echo 0 > {shlex.quote(d)}/wall; touch {shlex.quote(d)}/done; echo stopped;;
  *) echo not-this-jobs-process;;
esac
"""
    return sh(m, script, check=False).strip()


def listing(m):
    out = sh(m, f'cd {shlex.quote(remote(m, "drive:" + JOBS))} 2>/dev/null || exit 0; for d in */; do '
                f'[ -f "$d/job.json" ] || continue; if [ -f "$d/done" ]; then echo "${{d%/}} done $(cat $d/rc) $(cat $d/wall)"; '
                f'else echo "${{d%/}} running"; fi; done', check=False)
    return [line.split() for line in out.splitlines() if line.strip()]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('machines')
    for name in ('sync', 'run', 'status', 'wait', 'fetch', 'stop'):
        p = sub.add_parser(name)
        p.add_argument('--machine', default=None)
        if name == 'run':
            p.add_argument('label')
            p.add_argument('--card', action='store_true', help="take the machine's slot for the graphics card")
            p.add_argument('--out', action='append', default=[], help='a path on the drive to bring back (repeatable)')
            p.add_argument('--send', action='append', default=[], help='a path on this drive to take there first (repeatable)')
            p.add_argument('--env', action='append', default=[], metavar='KEY=VALUE')
            p.add_argument('--no-wait', action='store_true')
            p.add_argument('--no-sync', action='store_true')
            p.add_argument('--timeout', type=float, default=None, help='stop waiting after this many seconds')
            p.add_argument('command', nargs='*', help='after --: the command to run there')
        elif name == 'status':
            p.add_argument('id', nargs='?')
        elif name != 'sync':
            p.add_argument('id')
            if name == 'wait':
                p.add_argument('--timeout', type=float, default=None)
    p = sub.add_parser('times')
    p.add_argument('label', nargs='?')
    a = ap.parse_args(argv)
    show = lambda obj: print(json.dumps(obj, indent=1, default=str))
    if a.cmd == 'machines':
        table = json.loads(machines_file().read_text())
        show(dict(file=str(machines_file()), default=table.get('default'),
                  machines={k: v for k, v in table.items() if k != 'default'}))
    elif a.cmd == 'times':
        rows = times(a.label)
        by = {}
        for r in rows:
            if r.get('rc') == 0:
                by.setdefault(r['label'], []).append(r['wall_s'])
        show({k: dict(runs=len(v), median_s=statistics.median(v), least_s=min(v), most_s=max(v)) for k, v in by.items()})
    else:
        m = machine(a.machine)
        if a.cmd == 'sync':
            show(sync(m))
        elif a.cmd == 'run':
            cmd = a.command
            if not cmd:
                raise SystemExit('give the command after --')
            env = dict(item.split('=', 1) for item in a.env)
            r = run(a.label, cmd, a.machine, a.card, a.out, env, not a.no_sync, not a.no_wait, a.timeout, a.send)
            show(r)
            return 0 if a.no_wait or r.get('rc') == 0 else 1
        elif a.cmd == 'status':
            if a.id:
                show(read_record(m, a.id))
            else:
                for row in listing(m):
                    print(' '.join(row))
        elif a.cmd == 'wait':
            r = wait(m, a.id, a.timeout)
            show(finish(m, r) if r['state'] == 'done' else r)
        elif a.cmd == 'fetch':
            show(fetch(m, read_record(m, a.id)))
        elif a.cmd == 'stop':
            print(stop(m, a.id))
    return 0


if __name__ == '__main__':
    sys.exit(main())
