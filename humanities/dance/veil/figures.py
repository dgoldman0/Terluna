"""Arm work for a turn in veils: the figures tried, as phrases the motion engine solves.

    python -m humanities.dance.veil.figures list
    python -m humanities.dance.veil.figures solve NAME OUT_DIR [--smoke]      # needs the dance environment
    python -m humanities.dance.veil.figures section NAME OUT_DIR              # cut the whirl's section, with a run-in
    python -m humanities.dance.veil.figures collect RUNS_DIR OUT.json         # the table, from the runs' reviews

The phrase's whirl was composed for a gown without veils: its arms open in second and rise to a high V, the hands
coming in toward the turn's axis while she still turns, and the veil gown's tails wound round her. Each figure here is
that whirl with other arm work, written as a choreography document (figures/NAME.json, an ordered list of
operations; humanities/dance/design) and set inside the phrase it belongs to: *Under the Canopy* as composed up to the landing the
whirl is entered from, the whirl, the braking step the grammar adds, and the arms carried down. The motion engine
solves each whole phrase with the dancer's full dynamics (motion/realise.py), so the turn's spin, the pivot's friction
and the pushes answer to where the arms are, and nothing is edited by hand afterward.

The figures are solved inside the phrase because a short phrase of their own did not solve well. Three openings were
tried on 3 December (the whirl's own preparation as the first thing; two seconds standing; a weight shift and a pas
de bourree onto the turning foot). The first two gave no solution at all (a dynamic gap above 1 in every window:
nothing moved the feet from side by side into the preparation's fourth). The third closed the dynamics, and its turn
failed the checks the composed phrase's turn passes: the legs 8 to 9 cm into each other through the turn, friction
above the floor's 0.5 and joints at their strength, in every figure including the unchanged whirl. A whirl of two
revolutions gave no solution either (a gap above 1 as the turn begins), so the returning figure turns three and three.

`solve` writes NAME.npz (a motion file of the whole phrase) and NAME_report.json to OUT_DIR. `section` cuts the
whirl's section from it with the run-in the composed section has (NAME_section.npz). `collect` reads, for each figure
with a cloth run under RUNS_DIR/veil_fig_NAME, the run's review (garment/review.py), the section and the phrase's
report, and writes the table.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from humanities.dance import grammar as gr
from humanities.dance.design import document as dd
from humanities.dance.motion.checks import check
import humanities.dance.design  # noqa: F401  (registers the kinds of design and their operations)

SCHEMA = 'terluna.humanities.dance-veil-figures/1'
FIGURES_DIR = Path(__file__).resolve().parent / 'figures'


def documents():
    """The figures: each a choreography document (humanities/dance/design), an ordered list of operations: the
    composed phrase's opening to enter from, the whirl with its arm work, and the arms carried down."""
    return {f.stem: dd.Document.load(f) for f in sorted(FIGURES_DIR.glob('*.json'))}


ORDER = ('as_composed', 'wide', 'wide_high', 'wide_low', 'diagonal', 'exchange', 'returning')
FIGURES = {name: dict(about=doc.about, document=doc)
           for name, doc in sorted(documents().items(), key=lambda kv: ORDER.index(kv[0]) if kv[0] in ORDER else 99)}

RUN_IN_S = 2.7      # the section starts this long before the whirl, as the composed section does (18.97 s of 21.67 s)


def phrase(name):
    """A figure's phrase, placed by the grammar from its document: Under the Canopy up to its carve, then the figure."""
    return FIGURES[name]['document'].build().phrase()


def whirl_start(ph):
    return next(p.t0 for p in ph.placed if p.unit == 'whirl')


def solve(name, out_dir, smoke=False, maxiter=200, begin=None, begin_at=None):
    """Solve a figure's whole phrase in windows. With smoke, solve only the 3 s in which the whirl is prepared and
    first pushed, on their own, and say whether the engine closed the dynamics there. A `maxiter` other than the
    engine's 200 iterations a window writes NAME_itN files beside the ordinary ones. `begin`, the checkpoint of an
    earlier solve of a figure, starts this solve where the two phrases part (or at or before `begin_at` seconds) and
    keeps the earlier motion before it: every figure here shares the phrase up to its whirl."""
    from humanities.dance.motion import realise as rl
    ph = phrase(name)
    out_dir = Path(out_dir)
    if smoke:
        t0 = whirl_start(ph)
        prob, solver, _ = rl.realise(ph, out_dir=out_dir / 'smoke', tag=name, span=(t0, t0 + 3.0), finish_s=1.0)
        ok = float(solver.ffeas) < 1e-6 and float(solver.cost) < 1e4
        return dict(name=name, smoke='ok' if ok else 'FAILED', span_s=[t0, t0 + 3.0], iterations=int(solver.iter),
                    cost=float(solver.cost), gap=float(solver.ffeas), seconds=round(prob.seconds, 1))
    tag = name if maxiter == 200 else f'{name}_it{maxiter}'
    log = out_dir / f'{tag}_windows.jsonl'
    out_dir.mkdir(parents=True, exist_ok=True)
    if not (out_dir / f'{tag}_checkpoint.pkl').exists():
        log.write_text('')

    def hear(r):
        with open(log, 'a') as f:
            f.write(json.dumps(r) + '\n')
    prob, solver, _ = rl.realise(ph, out_dir=out_dir, tag=tag, windows=True, finish_s=1.0, window_log=hear,
                                 maxiter=maxiter, checkpoint=out_dir / f'{tag}_checkpoint.pkl', begin=begin,
                                 begin_at=begin_at)
    return dict(name=tag, nodes=len(prob.nodes), iterations=int(solver.iter), gap=float(solver.ffeas),
                seconds=round(prob.seconds, 1), begun_from=getattr(prob, 'begun_from', None))


def section(name, out_dir, run_in=RUN_IN_S):
    """Cut the whirl's section from a figure's solved phrase: from `run_in` seconds before the whirl to the end, its
    time counted from the cut, so that cloth dressed at rest meets the phrase's own motion before the turn."""
    out_dir = Path(out_dir)
    z = np.load(out_dir / f'{name}.npz', allow_pickle=True)
    t = z['time']
    start = whirl_start(phrase(name)) - run_in
    i0 = int(np.argmin(np.abs(t - start)))
    keep = {k: (z[k][i0:] if z[k].ndim >= 1 and z[k].shape[0] == len(t) else z[k]) for k in z.files}
    keep['time'] = keep['time'] - keep['time'][0]
    # The section carries the checks of its own span, read from the phrase's report: what is dressed is the section.
    report = out_dir / f'{name}_report.json'
    if report.exists():
        meta = json.loads(str(z['meta']))
        whole = json.loads(report.read_text())
        legs = None
        try:
            from humanities.dance.motion import realise as rl
            from humanities.dance.motion.pinmodel import build
            legs = float(rl.self_scan(build(gr.G)[0], z['q'][i0:])['legs'][0])
        except ImportError:
            pass
        meta['checks'] = check(whole['nodes'], legs_apart_m=legs, dynamic_gap=whole['meta'].get('dynamic_gap'),
                               span=(float(t[i0]), float(t[-1])))
        meta['section_of'] = dict(phrase=meta.get('phrase'), from_s=round(float(t[i0]), 3))
        keep['meta'] = np.array(json.dumps(meta))
    np.savez_compressed(out_dir / f'{name}_section.npz', **keep)
    return dict(name=name, cut_from_s=round(float(t[i0]), 3), seconds=round(float(keep['time'][-1]), 3),
                whirl_at_s=round(float(run_in), 3), frames=int(len(keep['time'])))


def gate(report, t0, t1, motion=None):
    """The checks a solved turn must pass before it is dressed, between t0 and t1 of the phrase, as the composed
    phrase's turn passes them (motion/checks.py): the share of the floor's friction asked and the nodes that ask more
    than it gives; the least press of any contact; the largest share of a joint's strength; and, with the motion and
    the dance environment, the least distance between the legs' surfaces. Also the turn's mean spin."""
    legs = arm_head = None
    rows = [r for r in report['nodes'] if r['contacts'] and t0 <= r['t'] <= t1]
    if motion is not None:
        try:
            import pinocchio as pin
            from humanities.dance.motion import realise as rl
            from humanities.dance.motion.pinmodel import build
            model = build(gr.G)[0]
            t = motion['time']
            sd = rl.self_scan(model, motion['q'][(t >= t0) & (t <= t1)])
            legs, arm_head = float(sd['legs'][0]), float(sd['arm-head'][0])
            if not all('off_floor_m' in r for r in rows):
                # A report from before 3 December: the heights of the weight-bearing points, from the motion itself.
                data = model.createData()
                rows = [dict(r) for r in rows]
                for r in rows:
                    pin.framesForwardKinematics(model, data, motion['q'][int(np.argmin(np.abs(t - r['t'])))])
                    z = [float(data.oMf[model.getFrameId(f'{sd_}_{pt}')].translation[2])
                         for sd_, kind in r['contacts'].items() for pt in rl.CONTACTS[kind][2]]
                    r['off_floor_m'] = round(max(z, key=abs), 4)
        except ImportError:
            pass
    out = check(rows, legs_apart_m=legs, span=(t0, t1))
    out['spin_rev_s'] = round(float(np.mean([abs(r['spin_rev_s']) for r in rows if r.get('spin_rev_s') is not None])), 3)
    if arm_head is not None:
        out['arm_head_apart_m'] = round(arm_head, 4)
    return out


# --- what a motion's hands do, and the table --------------------------------------------------------------------------

def yaw_turns(quat):
    """The pelvis's turning about the vertical, revolutions from the first frame."""
    w, x, y, z = np.asarray(quat, float).T
    return np.unwrap(np.arctan2(2 * (w * z + x * y), 1 - 2 * (y * y + z * z))) / (2 * math.pi)


def hands(motion, tail_m=2.0):
    """For each frame of a motion file's arrays: the time, the pelvis's turning (revolutions), each hand's distance
    from the vertical through the pelvis, and each hand's path winding: the turns its own path makes round that
    vertical over the last `tail_m` metres it travelled. A veil's tail lies roughly along the path its hand has just
    drawn, so this is the winding the hand asks of a tail of that length before any cloth is run."""
    names = [str(s) for s in motion['segments']]
    t, pos = np.asarray(motion['time'], float), np.asarray(motion['seg_pos'], float)
    pel = pos[:, names.index('pelvis')]
    out = dict(time=t, turns=yaw_turns(motion['seg_quat'][:, names.index('pelvis')]))
    for side in 'LR':
        h = pos[:, names.index(f'{side}_hand')]
        out[f'radius_{side}'] = np.hypot(*(h - pel)[:, :2].T)
        travelled = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(h, axis=0), axis=1))]
        wind = np.zeros(len(t))
        for f in range(len(t)):
            a = int(np.searchsorted(travelled, travelled[f] - tail_m))
            if f - a >= 2:
                d = h[a:f + 1, :2] - pel[f, :2]
                wind[f] = np.ptp(np.unwrap(np.arctan2(d[:, 1], d[:, 0]))) / (2 * math.pi)
        out[f'path_winding_{side}'] = wind
    return out


def turning(t, turns, rate=0.15, pad=0.25):
    """The frames in which the dancer turns: the pelvis faster than `rate` revolutions a second (over half a second)."""
    dt = float(np.median(np.diff(t)))
    k = max(1, int(round(pad / dt)))
    r = np.abs(turns[np.minimum(np.arange(len(t)) + k, len(t) - 1)] - turns[np.maximum(np.arange(len(t)) - k, 0)]) \
        / (t[np.minimum(np.arange(len(t)) + k, len(t) - 1)] - t[np.maximum(np.arange(len(t)) - k, 0)])
    return r > rate


def collect(runs_dir, tail_m=2.0, unit='look'):
    """The table: for each figure whose run exists, its motion's hand measures and its cloth run's review."""
    runs_dir = Path(runs_dir)
    rows = []
    for name, fig in FIGURES.items():
        rv_path = runs_dir / f'veil_fig_{name}' / unit / 'review.json'
        if not rv_path.exists():
            continue
        rv = json.loads(rv_path.read_text())
        motion_path = Path(rv['motion'])
        M = np.load(motion_path, allow_pickle=True)
        h = hands(M, tail_m)
        tc = np.array(rv['frames']['time'])
        k = np.clip(np.round(tc * float(M['fps'])).astype(int), 0, len(h['time']) - 1)
        turn = turning(h['time'], h['turns'])[k]
        veils = rv['frames']['veils']
        wind = np.max([v['winding_turns'] for v in veils.values()], axis=0)        # the worse veil, frame by frame
        close = np.mean([v['close'] for v in veils.values()], axis=0)
        reach = np.mean([v['reach_m'] for v in veils.values()], axis=0) if all('reach_m' in v for v in veils.values()) else None
        path = np.maximum(h['path_winding_L'], h['path_winding_R'])[k]
        radius = np.minimum(h['radius_L'], h['radius_R'])[k]
        last = tc >= tc[-1] - 1.0
        whole = motion_path.with_name(motion_path.name.replace('_section', ''))
        rep_path = whole.with_name(whole.stem + '_report.json')
        full = json.loads(rep_path.read_text()) if rep_path.exists() else None
        report = full['meta'] if full else {}
        ph = phrase(name)
        turns = [(p.t0 + p.phases[0]['duration'], p.t0 + p.duration) for p in ph.placed if p.unit == 'whirl']
        checks = [gate(full, a, b, np.load(whole, allow_pickle=True) if whole.exists() else None)
                  for a, b in turns] if full else []
        rows.append(dict(
            figure=name, about=fig['about'], seconds=round(float(tc[-1]), 2),
            revolutions=round(float(np.abs(np.diff(h['turns'])).sum()), 2),
            net_revolutions=round(float(h['turns'][-1] - h['turns'][0]), 2),
            hand_radius_turning_m=dict(mean=round(float(radius[turn].mean()), 2), least=round(float(radius[turn].min()), 2)),
            path_winding_turning=dict(mean=round(float(path[turn].mean()), 2), most=round(float(path[turn].max()), 2)),
            winding_turning=dict(mean=round(float(wind[turn].mean()), 2), most=round(float(wind[turn].max()), 2)),
            winding_end=round(float(wind[last].mean()), 2),
            over_half_a_turn_share=round(float((wind > 0.5).mean()), 2),
            close_turning=dict(mean=round(float(close[turn].mean()), 3), most=round(float(close[turn].max()), 3)),
            close_end=round(float(close[last].mean()), 3),
            reach_turning_m=None if reach is None else round(float(reach[turn].mean()), 2),
            at_head_most=round(float(max(rv['frames']['at_head'])), 4),
            on_floor_most=round(float(max(rv['frames']['on_floor'])), 4),
            lifted_most=round(float(max(rv['frames'].get('lifted', [0.0]))), 3),
            p99_stretch=rv['worst'].get('p99_stretch'),
            path_against_cloth=round(float(np.corrcoef(path, wind)[0, 1]), 2),
            cloth=dict(vertices=rv['vertices'], preview=unit == 'look', review=str(rv_path)),
            motion=dict(file=str(motion_path), sha256=hashlib.sha256(motion_path.read_bytes()).hexdigest(),
                        dynamic_gap=report.get('dynamic_gap'), solve_s=report.get('seconds'), turns=checks,
                        verdict=('unchecked' if not checks else
                                 'fails' if any(c['verdict'] == 'fails' for c in checks) else
                                 'marginal' if any(c['verdict'] == 'marginal' for c in checks) else 'passes'))))
    return dict(schema=SCHEMA, tail_m=tail_m, cloth_unit=unit, figures=rows,
                evidence='Each figure is a phrase solved with whole-body dynamics at lunar gravity and a cloth run of '
                         'the veil gown on it (XPBD, stated fabric values); the winding and the cloth near her are '
                         'read from the cloth, the path winding from the motion alone. Simulations of one costume on '
                         'one dancer; not compared with a filmed dancer.')


def table(result):
    lines = ['figure        revs  hand R   path wind   cloth wind (mean/most/end)   on her (mean/most/end)   at head  motion']
    for r in result['figures']:
        lines.append('%-12s %5.2f   %.2f     %.2f        %.2f / %.2f / %.2f           %4.1f%% / %4.1f%% / %4.1f%%     %.1f%%   %s' % (
            r['figure'], r['revolutions'], r['hand_radius_turning_m']['mean'], r['path_winding_turning']['mean'],
            r['winding_turning']['mean'], r['winding_turning']['most'], r['winding_end'],
            100 * r['close_turning']['mean'], 100 * r['close_turning']['most'], 100 * r['close_end'],
            100 * r['at_head_most'], r['motion']['verdict']))
    return '\n'.join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    sub.add_parser('list')
    p = sub.add_parser('solve')
    p.add_argument('name', choices=sorted(FIGURES))
    p.add_argument('out_dir')
    p.add_argument('--smoke', action='store_true')
    p.add_argument('--maxiter', type=int, default=200, help="iterations a window may take (the engine's 200)")
    p.add_argument('--begin', default=None, help="an earlier solve's checkpoint to begin from where the phrases part")
    p.add_argument('--begin-at', type=float, default=None, help='begin at or before this time of the phrase, s')
    p = sub.add_parser('section')
    p.add_argument('name', choices=sorted(FIGURES))
    p.add_argument('out_dir')
    p = sub.add_parser('collect')
    p.add_argument('runs_dir')
    p.add_argument('out')
    p.add_argument('--unit', default='look', choices=['look', 'review'])
    a = ap.parse_args(argv)
    if a.cmd == 'list':
        for name, fig in FIGURES.items():
            ph = phrase(name)
            print(f'{name:12s} {ph.duration + 1.0:5.2f} s  {fig["about"]}')
            after = [p for p in ph.placed if p.t0 >= whirl_start(ph) - 1e-9]
            print(f'             whirl at {whirl_start(ph):.2f} s: ' + ', '.join(
                f'{p.unit} {p.side}' + (' (link)' if p.connector else '') for p in after))
    elif a.cmd == 'solve':
        print(json.dumps(solve(a.name, a.out_dir, a.smoke, a.maxiter, a.begin, a.begin_at)))
    elif a.cmd == 'section':
        print(json.dumps(section(a.name, a.out_dir)))
    else:
        r = collect(a.runs_dir, unit=a.unit)
        Path(a.out).write_text(json.dumps(r, indent=1) + '\n')
        print(table(r))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
