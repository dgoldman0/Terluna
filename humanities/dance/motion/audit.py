"""Which units of the vocabulary the motion engine can solve: each unit alone, solved and checked.

    python -m humanities.dance.motion.audit OUT_DIR [--workers 12] [--units whirl,saute] [--maxiter 200]
    python -m humanities.dance.motion.audit --plan OUT.json [--units ...]      # the plans only, in seconds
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


def plan_row(unit):
    """What the plan itself asks of a unit placed alone, with no solve (seconds): the least distance between the
    legs in the plan's own pose at every node (on the floor, the node's shape with its contacts at their footholds
    and the centre of mass over the planned point; in the air, the shape as it is), where that is, and the lowest
    a point of a foot that bears no weight goes under the floor. A plan whose own pose has the legs inside each
    other asks the solve for what its barrier forbids, and the solves that failed in December each began so."""
    import numpy as np
    import pinocchio as pin
    from humanities.dance import grammar as gr
    from humanities.dance.motion import realise as rl
    row = dict(unit=unit, family=gr.UNITS[unit]['family'])
    try:
        ph = place(unit)
        prob = rl.Problem(rl.timeline(ph.placed, finish_s=1.0), gravity=gr.G)
        prob.plan()
        model, data = prob.model, prob.model.createData()
        worst, low = (9.0, None), (9.0, None)
        for i, n in enumerate(prob.nodes):
            q = prob.reference_q(n)
            q[2] = prob.q0[2]
            if prob.node_targets[i]:
                q = rl.place_feet(model, data, q, prob.node_targets[i], com=n.com)
            d = float(rl.self_scan(model, np.array([q]))['legs'][0])
            if d < worst[0]:
                worst = (d, i)
            if n.contacts:
                pin.framesForwardKinematics(model, data, q)
                free = [(s, pt) for s in 'LR' for pt in rl.SOLE_POINTS
                        if pt not in (rl.CONTACTS[n.contacts[s]][2] if s in n.contacts else ())]
                z = min((float(data.oMf[model.getFrameId(f'{s}_{pt}')].translation[2]) for s, pt in free), default=9.0)
                if z < low[0]:
                    low = (z, i)
        at = lambda i: dict(t=round(prob.nodes[i].t, 3), unit=prob.nodes[i].unit, phase=prob.nodes[i].phase,
                            contacts=dict(prob.nodes[i].contacts))
        row.update(placed=[p.unit + (' (link)' if p.connector else '') for p in ph.placed],
                   legs_apart_m=round(worst[0], 4), legs_at=at(worst[1]),
                   free_foot_lowest_m=None if low[1] is None else round(low[0], 4),
                   free_foot_at=None if low[1] is None else at(low[1]),
                   verdict='clear' if worst[0] >= 0.0 else 'legs cross')
    except Exception as e:
        row.update(verdict='error', error=f'{type(e).__name__}: {e}')
    return row


def plan_audit(units=None, workers=4):
    from humanities.dance import grammar as gr
    names = [u for u in (units or gr.UNITS) if gr.UNITS[u]['family'] != 'partner']
    with get_context('spawn').Pool(workers) as pool:
        rows = pool.map(plan_row, names)
    return dict(schema=SCHEMA + '-plan', units=sorted(rows, key=lambda r: r['unit']))


def plan_table(result):
    lines = ['unit                  plan      legs apart  where                                   free foot  where']
    for r in result['units']:
        if 'error' in r:
            lines.append('%-21s %s' % (r['unit'], r['error'][:100]))
            continue
        a, b = r['legs_at'], r.get('free_foot_at')
        lines.append('%-21s %-9s %+.3f      %-39s %-10s %s' % (
            r['unit'], 'clear' if r['verdict'] == 'clear' else 'CROSS', r['legs_apart_m'],
            f"{a['t']:.2f} s {a['unit']} {a['phase']} {''.join(a['contacts']) or 'air'}",
            '' if r['free_foot_lowest_m'] is None else '%+.3f' % r['free_foot_lowest_m'],
            '' if b is None else f"{b['t']:.2f} s {b['unit']} {b['phase']}"))
    return '\n'.join(lines)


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
    ap.add_argument('out_dir', help="where the solves go; with --plan, the table's JSON file ('-' for none)")
    ap.add_argument('--workers', type=int, default=12)
    ap.add_argument('--units', default='')
    ap.add_argument('--maxiter', type=int, default=200)
    ap.add_argument('--plan', action='store_true', help="check each unit's plan only, with no solve (seconds)")
    a = ap.parse_args(argv)
    units = [u for u in a.units.split(',') if u] or None
    if a.plan:
        r = plan_audit(units, min(a.workers, 4))
        if a.out_dir != '-':
            Path(a.out_dir).write_text(json.dumps(r, indent=1) + '\n')
        print(plan_table(r))
        return 0
    r = audit(a.out_dir, units, a.workers, a.maxiter)
    print(table(r))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
