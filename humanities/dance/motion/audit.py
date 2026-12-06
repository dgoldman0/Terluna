"""Which units of the vocabulary the motion engine can solve: each unit alone, solved and checked.

    python -m humanities.dance.motion.audit OUT_DIR [--workers 12] [--units whirl,saute] [--maxiter 200]
    # needs the dance environment; about 2.3 minutes of one core for each second of dance

The composed phrases use 20 of the vocabulary's 35 units, and every unit first solved outside them in December (a
whirl from standing, its push, the waltz's steps) showed a fault in how the engine planned it. This solves each unit
on its own, placed by the grammar with whatever linking steps it needs from standing, and reads the checks a motion
passes before it is dressed (checks.py). Its table says which units a score can use as they are and which need the
planner's attention first. Partner units are left out: they need two bodies.

Writes OUT_DIR/UNIT.npz and its report for each unit and OUT_DIR/audit.json, the table. A unit already solved there
by this code is read from its files, so a stopped audit continues.
"""
from __future__ import annotations

import argparse
import json
import os
import time
import traceback
from multiprocessing import get_context
from pathlib import Path

SCHEMA = 'terluna.humanities.dance-motion-audit/1'


def place(unit):
    from humanities.dance import grammar as gr
    return gr.build(unit, gr.motif((unit, 'R', {})))


def one(job):
    unit, out_dir, maxiter = job
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    from humanities.dance import grammar as gr
    row = dict(unit=unit, family=gr.UNITS[unit]['family'])
    try:
        from humanities.dance.motion import realise as rl
        ph = place(unit)
        row.update(placed=[p.unit + (' (link)' if p.connector else '') for p in ph.placed], seconds_of_dance=round(ph.duration + 1.0, 2))
        out, code = Path(out_dir), rl.code_digest()
        report = out / f'{unit}_report.json'
        done = json.loads(report.read_text())['meta'] if report.exists() else None
        if not (done and done.get('audit_code') == code and (out / f'{unit}.npz').exists()):
            t0 = time.time()
            rl.realise(ph, out_dir=out, tag=unit, windows=True, finish_s=1.0, maxiter=maxiter,
                       checkpoint=out / f'{unit}_checkpoint.pkl')
            whole = json.loads(report.read_text())
            whole['meta'].update(audit_code=code, audit_wall_s=round(time.time() - t0, 1))
            report.write_text(json.dumps(whole, indent=1))
            done = whole['meta']
            (out / f'{unit}_checkpoint.pkl').unlink(missing_ok=True)
        checks = done['checks']
        row.update(solve_s=done.get('seconds'), verdict=checks['verdict'], failing=checks['failing'],
                   measures={k: v for k, v in checks.items() if k not in ('verdict', 'failing')})
    except Exception as e:                                   # a unit the grammar cannot place or the engine cannot plan
        row.update(verdict='error', error=f'{type(e).__name__}: {e}', where=traceback.format_exc().strip().splitlines()[-3:])
    return row


def audit(out_dir, units=None, workers=12, maxiter=200):
    from humanities.dance import grammar as gr
    names = [u for u in (units or gr.UNITS) if gr.UNITS[u]['family'] != 'partner']
    length = {}
    for u in names:
        try:
            length[u] = place(u).duration
        except Exception:
            length[u] = 0.0
    names.sort(key=lambda u: -length[u])                      # the longest first, so the pool ends together
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    rows = []
    with get_context('spawn').Pool(workers) as pool:
        for row in pool.imap_unordered(one, [(u, str(out_dir), maxiter) for u in names]):
            rows.append(row)
            print(json.dumps({k: row.get(k) for k in ('unit', 'verdict', 'seconds_of_dance', 'solve_s', 'error')}), flush=True)
            result = dict(schema=SCHEMA, maxiter=maxiter, units=sorted(rows, key=lambda r: r['unit']),
                          evidence='Each unit placed alone by the grammar and solved with whole-body dynamics at lunar '
                                   'gravity; the verdict is of the checks in humanities/dance/motion/checks.py over '
                                   'the whole short phrase, linking steps included.')
            (Path(out_dir) / 'audit.json').write_text(json.dumps(result, indent=1))
    return result


def table(result):
    lines = ['unit                  family   dance s  verdict    what fails']
    for r in result['units']:
        what = r.get('error') or '; '.join(
            f['check'] + (f' {f["nodes"]} nodes in {f["unit"]}' if 'nodes' in f else '') for f in r.get('failing', []))
        lines.append('%-21s %-8s %7s  %-9s  %s' % (r['unit'], r['family'], r.get('seconds_of_dance', ''), r['verdict'], what[:110]))
    return '\n'.join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('out_dir')
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--units', default='')
    ap.add_argument('--maxiter', type=int, default=200)
    a = ap.parse_args(argv)
    r = audit(a.out_dir, [u for u in a.units.split(',') if u] or None, a.workers, a.maxiter)
    print(table(r))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
