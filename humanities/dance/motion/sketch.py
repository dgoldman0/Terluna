"""A sketch of a phrase before its long solve: the body carried through the plan's own shapes and footholds.

    python -m humanities.dance.motion.sketch DOCUMENT.json OUT.npz [--finish S] [--from-unit UNIT --run-in S]
    # needs the dance environment (Pinocchio)

Solving a phrase with the dancer's dynamics takes over two minutes for each second of dance. A choreographer looks
at a figure long before that, and so must the designer application's motion toolkit (humanities/dance/plan.md). The
sketch is what the engine plans before it solves: at every node the body takes the node's shape, its feet go to the
planned footholds and its centre of mass over the planned point by inverse kinematics, and the facing follows the
planned turn; in flight the pelvis rides the ballistic arc. It writes an ordinary motion file in seconds, which the
rough playback and a cloth preview read as they read a solved one.

It is a sketch and says so in the file (kind 'sketch'): nothing in it answers to forces. The solve leans, reaches
less far than the shapes ask where strength and balance cost, anticipates and follows through; the sketch does none
of that, and its free leg goes straight from one planned place to the next. It is for looking at a figure's shapes,
timing and where the hands go, and for a first run of the veils; conclusions wait for the solve and its checks.
Joint paths are smoothed over 0.12 s so that a foot leaving or taking the floor does not snap.

--from-unit cuts the file from `run-in` seconds before the first unit of that name to the end, its time counted from
the cut, as the sections given to the cloth are cut.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pinocchio as pin

from humanities.dance import grammar as gr
from humanities.dance.motion import realise as rl
from humanities.dance.motion_io import body_spec, save_motion

SMOOTH_S = 0.12


def node_poses(prob):
    """The body's coordinates at every node of a planned problem: the node's shape with its contacts at their
    footholds and its centre of mass over the planned point; in flight, the shape carried on the ballistic arc."""
    model, data = prob.model, prob.model.createData()
    qs, ground_z, q_last = [], float(prob.q0[2]), None
    for k, n in enumerate(prob.nodes):
        q = prob.reference_q(n)
        q[2] = prob.q0[2]
        if prob.node_targets[k]:
            q = rl.place_feet(model, data, q, prob.node_targets[k], com=n.com)
            ground_z = float(q[2])
        else:
            q[2] = ground_z + (n.z_rel or 0.0)
        if q_last is not None:                              # keep each quaternion on its neighbour's side
            for j in range(1, model.njoints):
                if model.nqs[j] in (4, 7):
                    i = model.idx_qs[j] + (3 if model.nqs[j] == 7 else 0)
                    if np.dot(q[i:i + 4], q_last[i:i + 4]) < 0:
                        q[i:i + 4] = -q[i:i + 4]
        qs.append(q)
        q_last = q
    return qs


def smoothed(model, qs, dt, sigma_s=SMOOTH_S):
    """The poses with their step-to-step changes smoothed in time (a Gaussian of `sigma_s`), so that what the plan
    switches at once (a foot's target appearing) is carried over a few nodes. The whole change is kept."""
    if sigma_s <= 0 or len(qs) < 3:
        return qs
    from scipy.ndimage import gaussian_filter1d
    steps = np.array([pin.difference(model, a, b) for a, b in zip(qs[:-1], qs[1:])])
    steps = gaussian_filter1d(steps, sigma_s / dt, axis=0, mode='nearest')
    out = [qs[0].copy()]
    for d in steps:
        out.append(pin.integrate(model, out[-1], d))
    return out


def sketch(phrase, out_path, finish_s=1.0, fps=60, sigma_s=SMOOTH_S, cut=None):
    """Write the phrase's sketch as a motion file. `cut` (unit name, run-in seconds) keeps only from that long before
    the unit's first placement. Returns the file's meta."""
    nodes = rl.timeline(phrase.placed, finish_s=finish_s, tracks=getattr(phrase, 'tracks', None))
    prob = rl.Problem(nodes, gravity=gr.G)
    prob.plan()
    model, data = prob.model, prob.model.createData()
    qs = smoothed(model, node_poses(prob), rl.DT, sigma_s)
    t_nodes = np.array([n.t for n in nodes])
    start = t_nodes[0]
    if cut:
        unit, run_in = cut
        start = max(t_nodes[0], next(p.t0 for p in phrase.placed if p.unit == unit) - float(run_in))
    names = [s['name'] for s in body_spec()['segments']]
    fids = [model.getFrameId(n) for n in names]
    times = np.arange(start, t_nodes[-1] + 1e-9, 1.0 / fps)
    P, Q, C, QS = [], [], [], []
    for t in times:
        i = min(int(np.searchsorted(t_nodes, t, side='right')) - 1, len(qs) - 2)
        a = (t - t_nodes[i]) / (t_nodes[i + 1] - t_nodes[i])
        q = pin.interpolate(model, qs[i], qs[i + 1], float(np.clip(a, 0, 1)))
        pin.framesForwardKinematics(model, data, q)
        P.append([data.oMf[f].translation.copy() for f in fids])
        Q.append([np.r_[pin.Quaternion(data.oMf[f].rotation).w, pin.Quaternion(data.oMf[f].rotation).vec()] for f in fids])
        C.append(pin.centerOfMass(model, data, q).copy())
        QS.append(q.copy())
    meta = dict(kind='sketch', gravity=gr.G, air_density=None, phrase=phrase.name,
                units=[p.unit for p in phrase.placed], dt=rl.DT, span_s=[round(float(start), 3), round(float(t_nodes[-1] + rl.DT), 3)],
                finish_s=finish_s, smoothed_s=sigma_s,
                evidence="A kinematic sketch: the engine's planned shapes, footholds, centre-of-mass path and turns, "
                         'joined by inverse kinematics and smoothed. No dynamics: nothing in it answers to forces, '
                         'balance or strength. For looking at a figure and a first run of the veils; not evidence '
                         'of what the dancer can do.',
                producer='humanities/dance/motion/sketch.py')
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    save_motion(Path(out_path), times - times[0], np.array(P), np.array(Q), np.array(C), np.array(QS), meta)
    return dict(meta, seconds=round(float(times[-1] - times[0]), 3), frames=len(times), file=str(out_path))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('document', help='a choreography document (humanities/dance/design)')
    ap.add_argument('out')
    ap.add_argument('--finish', type=float, default=1.0, help='seconds to hold the last shape at the end')
    ap.add_argument('--from-unit', default=None, help='cut from before the first unit of this name')
    ap.add_argument('--run-in', type=float, default=2.7)
    a = ap.parse_args(argv)
    import humanities.dance.design  # noqa: F401
    from humanities.dance.design import document as dd
    phrase = dd.Document.load(a.document).build().phrase()
    r = sketch(phrase, a.out, a.finish, cut=(a.from_unit, a.run_in) if a.from_unit else None)
    print(json.dumps({k: r[k] for k in ('kind', 'phrase', 'seconds', 'frames', 'span_s', 'file')}))
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
