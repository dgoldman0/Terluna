"""One description of a performance, and the runner that builds what it describes.

    python visualization/dance/performance.py status PERF.json [--set KEY=VALUE ...]
    python visualization/dance/performance.py run PERF.json [--to look|review] [--shots NAME,...|all] [--only UNIT,...]
                                                           [--code] [--force] [--dry] [--set KEY=VALUE ...]
    python visualization/dance/performance.py adopt PERF.json UNIT PATH
    python visualization/dance/performance.py queue
    python visualization/dance/performance.py slot NAME -- COMMAND ...

A performance file (schema terluna.dance-performance/1) names everything one piece is made from: the world, the
motion, the dancer, the costume (a costume file, humanities/dance/garment/costume.py), the hair, the look the renderer
gives it, the views of its rough playback and its camera shots. The runner turns it into units of work:

    preview   a coarse cloth run of the costume on the motion (cells twice as large)         graphics card
    look      the preview's numbers (review.py), sheet of moments and rough clip (playblast.py)
    hair      the hair run                                                                     graphics card
    cloth     the full cloth run                                                               graphics card
    review    the full run's numbers, sheet and rough clip, with the hair
    shot:X    one rendered still or clip                                                       graphics card

`run` builds, in that order, whatever is missing or stale up to a target: `--to look` (the default) stops at the
preview's playback, which is looked at before the full run is paid for; `--to review` goes on through the hair and
the full cloth; shots are built only when named. `status` lists every unit with its state, the reason it is stale and
the time it took when last built.

What a change makes stale. Each unit's key is the hash of what it is made from: its own entries in the description,
the contents of the files it reads (a costume file counts with the body files it names), and the keys of the units it
needs. A unit is built when its outputs exist under the key the description gives now, and when no unit it needs has
been rebuilt since. So a new exposure or camera bearing makes only shots stale; a new hair length the hair, the review
and the shots that show hair; a costume edit both cloth runs and everything drawn from them, and not the hair. The
source files a unit ran are recorded with it: `status` says when they have changed since, and `run --code` rebuilds
on that as well (off by default, since a comment edited in the cloth solver would otherwise cost a full run).
`adopt` records an existing run as a unit's output after checking that it was made from the same costume, motion and
settings, so a run paid for before the description existed is not paid for again.

The queue. Units that use the graphics card take the machine's one slot before they start and wait their turn in
order of arrival, so two runners, or a runner and a job started by hand through `slot`, never render or simulate on
the card at once. `queue` shows who holds the slot and who waits. The slot's folder is TERLUNA_GPU_QUEUE, by default
humanities/dance-runs/queue on the research drive.

Variants. `--set name=veil_fig_wide --set motion=drive:.../wide.npz` runs the same description with those entries
changed, under the new name and so in a folder of its own: one file serves a study of several motions or hair lengths.

Paths in a performance file: `repo:` from the repository's root, `drive:` from the research drive's root
(TERLUNA_RESEARCH, by default /media/projectspace/terluna-research), absolute, or beside the file. Outputs go to the
file's `out`, by default drive:humanities/dance-runs/performances/NAME. The machine's own settings stay in its
environment (the renderer's device and threads, TERLUNA_MIN_FREE_GB to refuse a unit when the disk is fuller than
that, TERLUNA_NICE for the units' priority, 10 by default, TERLUNA_PLAYBLAST_WORKERS for the rough playback's
processes, 4 by default).
"""
from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SCHEMA = 'terluna.dance-performance/1'
DRIVE = Path(os.environ.get('TERLUNA_RESEARCH', '/media/projectspace/terluna-research'))
PY = sys.executable

# the source a unit runs: reported when it changes, and a reason to rebuild only under --code
CODE = dict(
    cloth=['humanities/dance/garment/cloth.py', 'humanities/dance/garment/garments.py',
           'humanities/dance/garment/construct.py', 'humanities/dance/garment/costume.py',
           'humanities/dance/garment/body.py', 'humanities/dance/worlds.json'],
    hair=['humanities/dance/hair/strands.py', 'humanities/dance/hair/run.py', 'humanities/dance/hair/physics.py'],
    review=['humanities/dance/garment/review.py', 'visualization/dance/playblast.py'],
    shot=['visualization/dance/render.py', 'visualization/dance/run_render.py'])


def resolve(p, base: Path) -> Path:
    p = str(p)
    if p.startswith('repo:'):
        return ROOT / p[5:]
    if p.startswith('drive:'):
        return DRIVE / p[6:]
    return Path(p) if os.path.isabs(p) else base / p


class Hashes:
    """SHA-256 of files, remembered by size and modification time so that large inputs are read once."""

    def __init__(self, cache: Path | None):
        self.cache, self.known = cache, {}
        if cache and cache.exists():
            self.known = json.loads(cache.read_text())

    def __call__(self, path: Path) -> str:
        path = Path(path)
        if not path.exists():
            return 'missing'
        st = path.stat()
        hit = self.known.get(str(path))
        if hit and hit[:2] == [st.st_size, st.st_mtime_ns]:
            return hit[2]
        h = hashlib.sha256()
        with open(path, 'rb') as f:
            for block in iter(lambda: f.read(1 << 22), b''):
                h.update(block)
        self.known[str(path)] = [st.st_size, st.st_mtime_ns, h.hexdigest()]
        return h.hexdigest()

    def save(self):
        if self.cache:
            self.cache.parent.mkdir(parents=True, exist_ok=True)
            self.cache.write_text(json.dumps(self.known))


@dataclass
class Unit:
    name: str
    parts: dict                       # what it is made from, beyond the units it needs: entry -> value or file hash
    needs: list
    gpu: bool
    outputs: object                   # a function returning the files that must exist
    commands: object                  # a function returning the command lines to run
    code: list
    clear: Path | None = None         # a folder of the unit's own whose .npz files are removed before a rebuild
    key: str = field(default='')


def flags(d, base):
    """A dict of renderer options as command-line flags: palette -> --palette, leggings: true -> --leggings."""
    out = []
    for k, v in d.items():
        if k.startswith('_') or v is False or v is None:
            continue
        out.append('--' + k.replace('_', '-'))
        if v is not True:
            out.append(str(resolve(v, base)) if isinstance(v, str) and v.startswith(('repo:', 'drive:')) else str(v))
    return out


def shot_flags(s):
    out = []
    if 'still' in s:
        times = s['still'] if isinstance(s['still'], list) else [s['still']]
        out += ['--stills-only', '--stills', ','.join(f'{t:g}' for t in times)]
    else:
        out += ['--frames', '%d:%d' % tuple(s['frames'])]
    for k, flag in (('az', '--cam-az'), ('dist', '--cam-dist'), ('aim', '--cam-aim'), ('fstop', '--cam-fstop'),
                    ('follow', '--cam-follow'), ('height', '--cam-height'), ('preset', '--preset'),
                    ('stills_preset', '--stills-preset'), ('samples', '--samples')):
        if k in s:
            out += [flag, str(s[k])]
    return out + [str(x) for x in s.get('args', [])]


def override(d, settings):
    """Apply `key=value` settings to a description: dotted keys reach into it (hair.length=0.45), and a value is read
    as JSON where it parses (numbers, true, lists) and as text where it does not (a path, a name)."""
    for item in settings or []:
        key, _, value = item.partition('=')
        try:
            value = json.loads(value)
        except ValueError:
            pass
        at = d
        *parents, last = key.split('.')
        for k in parents:
            at = at.setdefault(k, {})
        at[last] = value
    return d


class Performance:
    def __init__(self, path, out=None, settings=None):
        self.path = Path(path).resolve()
        self.d = d = override(json.loads(self.path.read_text()), settings)
        if d.get('schema') != SCHEMA:
            raise ValueError(f'{path}: a performance file has schema {SCHEMA}')
        base = self.path.parent
        self.name = d['name']
        self.out = Path(out) if out else resolve(d.get('out', f'drive:humanities/dance-runs/performances/{self.name}'), base)
        self.hash = Hashes(self.out / 'hashes.json')
        self.state_path = self.out / 'state.json'
        self.state = json.loads(self.state_path.read_text()) if self.state_path.exists() else {}
        self.motion = resolve(d['motion'], base)
        self.costume = resolve(d['costume'], base)
        self.setup = resolve(d['dancer']['setup'], base) if d.get('dancer', {}).get('setup') else None
        self.blend = resolve(d['dancer']['blend'], base) if d.get('dancer', {}).get('blend') else None
        self.world = d.get('world', 'moon')
        self.units = self.plan()

    # ---- the units ---------------------------------------------------------------------------------------------
    def costume_parts(self):
        """The costume file's hash and the hashes of the body files it names."""
        c = json.loads(self.costume.read_text())
        parts = {'costume': self.hash(self.costume)}
        body = c.get('body', {})
        for p in [body.get('form')] + list(body.get('add', [])) + list(body.get('replace', {}).values()):
            if p:
                parts[f'costume body {Path(str(p)).name}'] = self.hash(resolve(p, self.costume.parent))
        return parts

    def cloth_files(self, folder):
        return sorted(Path(folder).glob('*.npz'))

    def plan(self):
        d, out, base = self.d, self.out, self.path.parent
        stem = self.name
        common = {'motion': self.hash(self.motion), 'world': self.world}
        t_end = d.get('t_end')
        units = {}

        def cloth_unit(name, preview):
            folder = out / name
            cmd = [PY, '-m', 'humanities.dance.garment.costume', self.costume, self.motion, folder, '--world', self.world]
            cmd += ['--preview'] if preview else []
            cmd += ['--t-end', str(t_end)] if t_end is not None else []
            units[name] = Unit(name, dict(common, **self.costume_parts(), t_end=t_end, preview=preview), [], True,
                               lambda: self.cloth_files(folder) or [folder / 'no cloth files'], lambda: [cmd],
                               CODE['cloth'], clear=folder)

        def review_unit(name, cloth, hair):
            folder = out / name
            pb = d.get('playblast', {})
            views = pb.get('views', [[30.0, 5.5], [120.0, 5.5]])
            rv = [PY, '-m', 'humanities.dance.garment.review', out / cloth, self.motion, '--out', folder / 'review.json']
            rv += ['--skin', self.setup] if self.setup else []
            draw = [PY, HERE / 'playblast.py', out / cloth, self.motion, folder / f'{stem}_{name}', '--review',
                    folder / 'review.json', '--costume', self.costume, '--views',
                    ','.join(f'{a:g}:{b:g}' for a, b in views), '--aim', str(pb.get('aim', 0.06)), '--tile',
                    pb.get('tile', '640x360'), '--workers', os.environ.get('TERLUNA_PLAYBLAST_WORKERS', '4')]
            draw += ['--hair', out / 'hair.npz'] if hair else []
            parts = {'playblast': json.dumps(pb, sort_keys=True)}
            if self.setup:
                parts['dancer setup'] = self.hash(self.setup)
            units[name] = Unit(name, parts, [cloth] + (['hair'] if hair else []), False,
                               lambda: [folder / 'review.json', folder / f'{stem}_{name}_sheet.png',
                                        folder / f'{stem}_{name}.mp4'], lambda: [rv, draw], CODE['review'])

        cloth_unit('preview', True)
        review_unit('look', 'preview', False)
        hair = d.get('hair')
        if hair:
            if not self.setup:
                raise ValueError("a performance with hair names the dancer's setup file (dancer.setup)")
            cmd = [PY, '-m', 'humanities.dance.hair.run', self.setup, self.motion, out / 'hair.npz', '--style',
                   hair['style'], '--length', str(hair['length']), '--world', self.world]
            cmd += ['--half-up'] if hair.get('half_up') else []
            cmd += ['--t-end', str(t_end)] if t_end is not None else []
            units['hair'] = Unit('hair', dict(common, **{'dancer setup': self.hash(self.setup), 't_end': t_end,
                                                         'hair': json.dumps(hair, sort_keys=True)}), [], True,
                                 lambda: [out / 'hair.npz'], lambda: [cmd], CODE['hair'])
        cloth_unit('cloth', False)
        review_unit('review', 'cloth', bool(hair))
        look = d.get('look', {})
        look_files = {f'look {k}': self.hash(resolve(v, base)) for k, v in look.items()
                      if isinstance(v, str) and v.startswith(('repo:', 'drive:'))}
        for sname, s in d.get('shots', {}).items():
            with_hair = bool(hair) and s.get('hair', True)
            target = out / 'shots' / f'{sname}.mp4'

            def cmds(s=s, target=target, with_hair=with_hair):
                c = [PY, HERE / 'run_render.py', self.motion, '--out', target]
                for g in self.cloth_files(out / 'cloth'):
                    c += ['--garment', g]
                c += ['--dancer', self.blend] if self.blend else []
                c += ['--hair-sim', out / 'hair.npz'] if with_hair else []
                return [c + flags(look, base) + shot_flags(s)]

            def outs(s=s, sname=sname, target=target):
                if 'still' not in s:
                    return [target]
                times = s['still'] if isinstance(s['still'], list) else [s['still']]
                return [out / 'shots' / f'{sname}_t{t:05.2f}.png' for t in times]

            parts = dict({'motion': common['motion'], 'look': json.dumps(look, sort_keys=True),
                          'shot': json.dumps(s, sort_keys=True)}, **look_files)
            if self.blend:
                parts['dancer'] = self.hash(self.blend)
            units[f'shot:{sname}'] = Unit(f'shot:{sname}', parts, ['cloth'] + (['hair'] if with_hair else []), True,
                                          outs, cmds, CODE['shot'])
        for u in units.values():                       # in order: every unit comes after the units it needs
            u.key = hashlib.sha256(json.dumps(dict(parts=u.parts, needs={n: units[n].key for n in u.needs}),
                                              sort_keys=True, default=str).encode()).hexdigest()
        self.hash.save() if self.out.exists() else None
        return units

    # ---- state -------------------------------------------------------------------------------------------------
    def code_now(self, u):
        return {f: self.hash(ROOT / f) for f in u.code}

    def status(self, name, code=False):
        """(state, reasons) of a unit: 'built', 'missing' or 'stale', and why."""
        u, st = self.units[name], self.state.get(name)
        if not st:
            return 'missing', []
        why = [k for k in sorted(set(u.parts) | set(st.get('parts', {}))) if u.parts.get(k) != st.get('parts', {}).get(k)]
        for n in u.needs:
            up = self.state.get(n)
            if self.units[n].key != st.get('needs', {}).get(n) or self.status(n, code)[0] != 'built':
                why.append(f'{n} changed')
            elif up and up.get('built') != st.get('needs_built', {}).get(n):
                why.append(f'{n} rebuilt since')
        if code:
            why += [f'code {Path(f).name}' for f in self.code_changed(name)]
        if why:
            return 'stale', why
        if not all(Path(p).exists() for p in u.outputs()):
            return 'missing', ['outputs gone']
        return 'built', []

    def code_changed(self, name):
        st = self.state.get(name) or {}
        now = self.code_now(self.units[name])
        return [f for f, h in st.get('code', {}).items() if now.get(f, h) != h]

    def record(self, name, wall, adopted=None):
        u = self.units[name]
        self.state[name] = dict(key=u.key, parts=u.parts, needs={n: self.units[n].key for n in u.needs},
                                needs_built={n: self.state[n]['built'] for n in u.needs}, code=self.code_now(u),
                                built=time.strftime('%Y-%m-%dT%H:%M:%S') + f'.{time.time_ns() % 10**9:09d}',
                                wall_s=round(wall, 1), outputs=[str(p) for p in u.outputs()])
        if adopted:
            self.state[name]['adopted_from'] = str(adopted)
        self.out.mkdir(parents=True, exist_ok=True)
        tmp = self.state_path.with_suffix('.tmp')
        tmp.write_text(json.dumps(self.state, indent=1, default=str))
        tmp.replace(self.state_path)
        self.hash.save()

    def table(self, code=False):
        rows = []
        for name, u in self.units.items():
            state, why = self.status(name, code)
            st = self.state.get(name) or {}
            note = ', '.join(why)
            changed = self.code_changed(name) if state == 'built' else []
            if changed:
                note = 'source changed since: ' + ', '.join(Path(f).name for f in changed)
            if st.get('adopted_from') and state == 'built':
                note = (note + '; ' if note else '') + 'adopted'
            took = f"{st['wall_s'] / 60:.1f} min" if st.get('wall_s') is not None and state != 'missing' else ''
            rows.append((name, state, 'card' if u.gpu else '', took, note))
        w = [max(len(r[i]) for r in rows + [('unit', 'state', '', 'took', '')]) for i in range(4)]
        return '\n'.join('  '.join([r[0].ljust(w[0]), r[1].ljust(w[1]), r[2].ljust(w[2]), r[3].rjust(w[3]), r[4]]).rstrip()
                         for r in [('unit', 'state', '', 'took', 'why')] + rows)

    # ---- building ----------------------------------------------------------------------------------------------
    def wanted(self, to='look', shots='', only=''):
        if only:
            names = [n.strip() for n in only.split(',')]
        else:
            names = ['preview', 'look'] + (['hair', 'cloth', 'review'] if to == 'review' or shots else [])
            names = [n for n in names if n in self.units]
            if shots:
                names += [n for n in self.units if n.startswith('shot:')] if shots == 'all' \
                    else [f'shot:{s.strip()}' for s in shots.split(',')]
        for n in names:
            if n not in self.units:
                raise SystemExit(f'no unit {n}; units: {", ".join(self.units)}')
        need = set()

        def add(n):
            for m in self.units[n].needs:
                add(m)
            need.add(n)
        for n in names:
            add(n)
        return [n for n in self.units if n in need]

    def motion_checks(self):
        """What the motion file says of itself: its kind and the verdict of the checks its solve recorded
        (humanities/dance/motion/checks.py). A sketch answers to no forces and a file from before the checks were
        recorded has none; both are `unchecked`."""
        import numpy as np
        try:
            meta = json.loads(str(np.load(self.motion, allow_pickle=False)["meta"]))
        except (OSError, KeyError, ValueError):
            return dict(kind=None, verdict='unchecked', failing=[])
        c = meta.get('checks') or {}
        return dict(kind=meta.get('kind'), verdict=c.get('verdict', 'unchecked'), failing=c.get('failing', []))

    def run(self, to='look', shots='', only='', code=False, force=False, dry=False, log=print):
        names = self.wanted(to, shots, only)
        # A motion that fails its checks is not dressed: cloth on it would be evidence of nothing. A performance
        # that sets allow_failed_motion says the run is a study of the failure itself.
        mc = self.motion_checks()
        log(f'motion: {mc["kind"] or "unrecorded kind"}, checks {mc["verdict"]}')
        if mc['verdict'] == 'fails' and not self.d.get('allow_failed_motion'):
            what = '; '.join(', '.join(f'{k} {v}' for k, v in f.items()) for f in mc['failing'])
            raise SystemExit(f'{self.motion.name} fails its checks ({what}). Mend the motion, or set '
                             f'allow_failed_motion=true to dress it as a study of the failure.')
        forced = set(n.strip() for n in only.split(',')) if (force and only) else (set(names) if force else set())
        built = []
        for name in names:
            u = self.units[name]
            state, why = self.status(name, code)
            if state == 'built' and name not in forced:
                log(f'{name}: built ({self.state[name]["wall_s"] / 60:.1f} min when made)')
                continue
            why = why or (['forced'] if name in forced else ['never built'])
            if dry:
                log(f'{name}: would build ({", ".join(why)})')
                for c in u.commands():
                    log('    ' + ' '.join(str(x) for x in c))
                # what follows is judged as if this unit had been rebuilt
                self.state.pop(name, None)
                continue
            log(f'{name}: building ({", ".join(why)})')
            t0 = time.time()
            if u.gpu:
                with Slot(f'{self.name} {name}') as slot:
                    if slot.waited > 1:
                        log(f'{name}: waited {slot.waited / 60:.1f} min for the graphics card')
                    t0 = time.time()
                    self.build(u)
            else:
                self.build(u)
            self.record(name, time.time() - t0)
            built.append(name)
            log(f'{name}: done in {(time.time() - t0) / 60:.1f} min')
        return built

    def build(self, u):
        free_gb = float(os.environ.get('TERLUNA_MIN_FREE_GB', '0'))
        self.out.mkdir(parents=True, exist_ok=True)
        if free_gb and shutil.disk_usage(self.out).free < free_gb * 1e9:
            raise SystemExit(f'{u.name}: less than {free_gb:g} GB free on {self.out}')
        if u.clear is not None and u.clear.exists():
            for f in u.clear.glob('*.npz'):
                f.unlink()
        logs = self.out / 'logs'
        logs.mkdir(exist_ok=True)
        for p in u.outputs():
            Path(p).parent.mkdir(parents=True, exist_ok=True)
        env = dict(os.environ, PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get('PYTHONPATH', ''))
        nice = ['nice', '-n', os.environ.get('TERLUNA_NICE', '10')] if shutil.which('nice') else []
        with open(logs / f'{u.name.replace(":", "_")}.log', 'w') as lf:
            for cmd in u.commands():
                cmd = [str(x) for x in cmd]
                lf.write('$ ' + ' '.join(cmd) + '\n')
                lf.flush()
                rc = launch(nice + cmd, lf, env)
                if rc:
                    raise SystemExit(f'{u.name}: failed (exit {rc}); see {lf.name}')
        missing = [str(p) for p in u.outputs() if not Path(p).exists()]
        if missing:
            raise SystemExit(f'{u.name}: ran, and did not write {missing[0]}')

    def adopt(self, name, source):
        """Record an existing run as a unit's output, after checking what it was made from."""
        import numpy as np
        u, source, wall = self.units[name], Path(source), 0.0
        if name in ('preview', 'cloth'):
            files = self.cloth_files(source)
            if not files:
                raise SystemExit(f'no cloth files in {source}')
            want = dict(sha256=self.hash(self.costume), preview=(name == 'preview'))
            for f in files:
                with np.load(f, allow_pickle=False) as z:
                    meta = json.loads(str(z['meta']))
                got = meta.get('costume') or {}
                if got.get('sha256') != want['sha256'] or bool(got.get('preview', False)) != want['preview']:
                    raise SystemExit(f'{f.name} was made from another costume file or setting: {got}')
                if Path(meta.get('motion', '')).name != self.motion.name:
                    raise SystemExit(f'{f.name} was made on {meta.get("motion")}, not {self.motion.name}')
                wd = meta.get('world', {}).get('name')
                if wd != self.world:
                    raise SystemExit(f'{f.name} was made in the world {wd}, not {self.world}')
                wall = float(meta.get('timing', {}).get('wall_s', 0.0))
            u.clear.mkdir(parents=True, exist_ok=True)
            for f in u.clear.glob('*.npz'):
                f.unlink()
            for f in files:
                link_or_copy(f, u.clear / f.name)
        elif name == 'hair':
            with np.load(source, allow_pickle=False) as z:
                meta = json.loads(str(z['meta']))
            h = self.d['hair']
            got = dict(style=meta.get('style'), length=meta.get('length_m'), half_up=bool(meta.get('half_up')),
                       world=meta.get('world', {}).get('name'), motion=Path(meta.get('motion', '')).name)
            want = dict(style=h['style'], length=h['length'], half_up=bool(h.get('half_up')), world=self.world,
                        motion=self.motion.name)
            if got != want:
                raise SystemExit(f'{source.name} was made with {got}, and the description asks {want}')
            self.out.mkdir(parents=True, exist_ok=True)
            link_or_copy(source, self.out / 'hair.npz')
            wall = float(meta.get('wall_s', 0.0))
        else:
            raise SystemExit('only the preview, the cloth and the hair can be adopted')
        self.record(name, wall, adopted=source)                 # the time the run took when it was made


def link_or_copy(src, dst):
    if dst.exists():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def launch(cmd, log_file, env):
    """Run one command of a unit; the tests replace this."""
    return subprocess.run(cmd, cwd=ROOT, env=env, stdout=log_file, stderr=subprocess.STDOUT).returncode


# ---- the graphics card's queue ---------------------------------------------------------------------------------
def queue_dir() -> Path:
    return Path(os.environ.get('TERLUNA_GPU_QUEUE', DRIVE / 'humanities' / 'dance-runs' / 'queue'))


def alive(pid):
    try:
        os.kill(int(pid), 0)
    except (OSError, ValueError):
        return False
    return True


def waiting(folder):
    """The live waiters' tickets, oldest first; tickets left by processes that have ended are removed."""
    out = []
    for f in sorted(folder.glob('waiting_*.json')):
        try:
            w = json.loads(f.read_text())
        except (OSError, ValueError):
            continue
        if alive(w['pid']):
            out.append(w)
        else:
            f.unlink(missing_ok=True)
    return sorted(out, key=lambda w: w['ticket'])


HELD = 'TERLUNA_CARD_HELD'    # set for a command run inside the slot, whose own requests for the slot then pass


class Slot:
    """The machine's one slot for work on the graphics card. Entering waits for the slot in order of arrival: each
    waiter leaves a numbered ticket, and takes the lock only when no live waiter holds an earlier one."""

    def __init__(self, name, folder=None, poll=2.0):
        self.name, self.folder, self.poll, self.waited = name, Path(folder or queue_dir()), poll, 0.0

    def __enter__(self):
        if os.environ.get(HELD):
            # Started by a job that already holds the slot (the `slot` command): queueing again would wait on itself.
            self.fh = None
            return self
        self.folder.mkdir(parents=True, exist_ok=True)
        me = dict(name=self.name, pid=os.getpid(), ticket=time.time_ns(), since=time.strftime('%Y-%m-%d %H:%M:%S'))
        ticket = self.folder / f'waiting_{os.getpid()}_{me["ticket"]}.json'
        ticket.write_text(json.dumps(me))
        t0 = time.time()
        self.fh = open(self.folder / 'card.lock', 'a')
        try:
            while True:
                fcntl.flock(self.fh, fcntl.LOCK_EX)
                if not [w for w in waiting(self.folder) if w['ticket'] < me['ticket']]:
                    break
                fcntl.flock(self.fh, fcntl.LOCK_UN)
                time.sleep(self.poll)
        finally:
            ticket.unlink(missing_ok=True)
        self.waited = time.time() - t0
        (self.folder / 'holder.json').write_text(json.dumps(dict(me, since=time.strftime('%Y-%m-%d %H:%M:%S'))))
        return self

    def __exit__(self, *exc):
        if self.fh is None:
            return
        (self.folder / 'holder.json').unlink(missing_ok=True)
        fcntl.flock(self.fh, fcntl.LOCK_UN)
        self.fh.close()


def queue_report(folder=None):
    folder = Path(folder or queue_dir())
    lines = []
    hf = folder / 'holder.json'
    h = json.loads(hf.read_text()) if hf.exists() else None
    if h and alive(h['pid']):
        lines.append(f"on the card: {h['name']} (process {h['pid']}, since {h['since']})")
    else:
        lines.append('on the card: nothing from this queue')
    for w in waiting(folder) if folder.exists() else []:
        lines.append(f"waiting: {w['name']} (process {w['pid']}, since {w['since']})")
    return '\n'.join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    for name in ('status', 'run', 'adopt'):
        p = sub.add_parser(name)
        p.add_argument('performance')
        p.add_argument('--out', default=None, help="the outputs' folder, in place of the file's")
        p.add_argument('--set', action='append', default=[], metavar='KEY=VALUE',
                       help='change an entry of the description for this call (repeatable): name=..., motion=..., '
                            'hair.length=0.45; a variant made this way has its own name, and so its own outputs')
        if name == 'adopt':
            p.add_argument('unit')
            p.add_argument('path')
        if name != 'adopt':
            p.add_argument('--code', action='store_true', help='changed source counts as a reason to rebuild')
        if name == 'run':
            p.add_argument('--to', choices=['look', 'review'], default='look')
            p.add_argument('--shots', default='', help="shots to render, by name, or 'all'")
            p.add_argument('--only', default='', help='these units (and what they need) in place of a target')
            p.add_argument('--force', action='store_true', help='rebuild the named units even if built')
            p.add_argument('--dry', action='store_true', help='say what would be built, and how')
    sub.add_parser('queue')
    p = sub.add_parser('slot')
    p.add_argument('name')
    p.add_argument('command', nargs=argparse.REMAINDER)
    a = ap.parse_args(argv)
    if a.cmd == 'queue':
        print(queue_report())
        return 0
    if a.cmd == 'slot':
        cmd = a.command[1:] if a.command[:1] == ['--'] else a.command
        with Slot(a.name):
            return subprocess.run(cmd, env=dict(os.environ, **{HELD: a.name})).returncode
    perf = Performance(a.performance, a.out, a.set)
    if a.cmd == 'status':
        print(f'{perf.name}: outputs in {perf.out}')
        print(perf.table(a.code))
    elif a.cmd == 'run':
        perf.run(a.to, a.shots, a.only, a.code, a.force, a.dry, log=lambda s: print(time.strftime('%H:%M:%S'), s, flush=True))
        if not a.dry:
            print(perf.table(a.code))
    elif a.cmd == 'adopt':
        perf.adopt(a.unit, a.path)
        print(perf.table())
    return 0


if __name__ == '__main__':
    sys.exit(main())
