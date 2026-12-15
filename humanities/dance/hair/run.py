"""Loose hair on a dance: lay the strands on the dancer, let them settle, and carry them through a motion.

    python -m humanities.dance.hair.run SETUP.npz MOTION.npz OUT.npz --style wavy --length 0.45 [--world earth]
                                        [--guides 3000] [--hairs 100000] [--settle 3.0] [--record-fps 30]

SETUP.npz is visualization/dance/hair_setup.py's (roots on the scalp, the skin as distance grids per segment).
The style sets each strand's natural shape (styles below) and how its mass of hair packs (physics.BULK); the world
sets gravity and air density, so `--world earth` is the same hair and the same motion under Earth's.

The hair starts standing straight out from the scalp, where no strand crosses the body, with its roots set to sweep
from a centre parting to the sides and back. Over `--settle` seconds it is combed down (Earth's gravity, damped, for
the first 60%) and then hangs in the run's own gravity, the body still; the body is then brought up to the motion's
first velocity over one second, so the hair meets the motion already moving with her.

Output (schema terluna.humanities.dance-hair/1): `guides` (F, G, P, 3) float16, the strands' points relative to
`head_pos` (F, 3) at `time` (F,); `guide_root` (G, 3) and each rendered hair's `child_root` (R, 3) and `child_guide`
(R,) in the rest pose, from which the renderer draws the lock each strand stands for; `meta`, a JSON string with the
style, world, fibre, settings, counts, timing, the worst stretch and the evidence statement.
"""
from __future__ import annotations

import argparse
import json
import math
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np
import torch

from ..garment.cloth import EARTH, MOON
from .physics import BULK, HAIR, elasto_gravity_length
from .strands import Hair, Settings

# natural shapes: segment length (m), and curvature (1/m) along the strand
STYLES = {
    'straight': dict(l0=0.010, dt=1 / 1200, note='nearly straight: a slight bend of its own, about 2 per metre'),
    'wavy': dict(l0=0.0075, dt=1 / 2400, wave=45.0, wavelength=0.075,
                 note='waves 7.5 cm long with a curvature of 45 per metre (a swing of about 6 mm to each side)'),
    'curly': dict(l0=0.0075, dt=1 / 2400, curl=75.0, torsion=25.0,
                  note='ringlets: a helix 12 mm in radius with a 25 mm pitch'),
    'curls': dict(l0=0.010, dt=1 / 2400, curl=30.0, torsion=15.0, bulk='wavy',
                  note='loose curls: a helix 27 mm in radius with an 84 mm pitch'),
}
ROOT_ANGLE = math.radians(55.0)      # the hair leaves the skin this far from its normal


def unit(v):
    return v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-12)


def smoothstep(a, b, x):
    t = np.clip((x - a) / (b - a), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def root_frames(root, normal):
    """Each root's direction and frame vector: hair sweeps from a centre parting sideways and back, then down."""
    side = np.sign(root[:, 1] + 1e-9)
    top = smoothstep(0.45, 0.9, normal[:, 2])
    front = smoothstep(0.15, 0.7, normal[:, 0])
    flow = np.stack([-0.35 - 1.2 * front, side * (0.25 + 0.9 * top), -np.ones(len(root))], 1)
    flow = unit(flow - (flow * normal).sum(1, keepdims=True) * normal)
    t0 = unit(math.cos(ROOT_ANGLE) * normal + math.sin(ROOT_ANGLE) * flow)
    u0 = unit(np.cross(t0, normal))                      # across the flow, along the skin: waves lie over the head
    return t0, u0


def natural_shape(style, root, P, rng):
    cfg = STYLES[style]
    G = len(root)
    s = np.arange(P) * cfg['l0']
    ramp = smoothstep(0.01, 0.05, s)[None]
    lock = 3.0 * (np.sin(40 * root[:, 0]) + np.sin(40 * root[:, 1] + 1.0) + np.sin(40 * root[:, 2] + 2.0))[:, None]
    if style == 'straight':
        return rng.normal(0, 1.5, (G, 1)) * np.ones((1, P)), rng.normal(0, 1.5, (G, 1)) * np.ones((1, P))
    if style == 'wavy':
        lam = cfg['wavelength'] * (1 + 0.12 * rng.normal(size=(G, 1)))
        ph = lock + 0.4 * rng.normal(size=(G, 1))
        return (cfg['wave'] * ramp * np.sin(2 * math.pi * s[None] / lam + ph),
                0.2 * cfg['wave'] * ramp * np.sin(2 * math.pi * s[None] / (1.7 * lam) + 2 * ph))
    kappa = cfg['curl'] * (1 + 0.15 * rng.normal(size=(G, 1)))
    tau = cfg['torsion'] * np.where(np.sin(lock) > 0, 1.0, -1.0)
    th = tau * s[None] + lock + 0.6 * rng.normal(size=(G, 1))
    return kappa * ramp * np.cos(th), kappa * ramp * np.sin(th)


def half_up(S, root, normal, l0, P, rng, tie_dir=(-0.72, 0.0, 0.69), lift=0.008, spread=0.014):
    """Hair worn half up: the strands rooted on the top and front of the head are taken back over the scalp to a tie
    at the back of the crown and held there; the rest hang loose. Returns hold_rest (G, H, 3) and hold_n (G,) for
    strands.Hair, every strand's starting points in the head's rest frame, and the tie's rest position.

    A strand is taken back if its root lies in the upper cap of the scalp or on the front above the temples. Its path
    marches from the root toward its own place in the tie (within `spread` of the tie point, `lift` to twice `lift` off
    the scalp, so the gathered hair has some body) in steps of one segment, each put back at its height above the
    scalp, which is read from the head's distance grid. From its last held point the strand starts straight out from
    the head, as the loose hair does, and is combed down with it."""
    from scipy.ndimage import map_coordinates
    arr, o, h = S['sdf_head'].astype(float), S['sdf_head_origin'].astype(float), float(S['sdf_head_h'])

    def field(p):
        c = ((p - o) / h).T
        d = map_coordinates(arr[0], c, order=1, mode='nearest')
        g = np.stack([map_coordinates(arr[k], c, order=1, mode='nearest') for k in (1, 2, 3)], 1)
        return d, unit(g)

    def at_height(p, height):
        for _ in range(3):
            d, g = field(p)
            p = p - (d - height)[:, None] * g
        return p

    centre = S['scalp_centre'].astype(float)
    n = unit(root - centre)
    tied = (n[:, 2] > 0.45) | ((n[:, 0] > 0.25) & (n[:, 2] > 0.10))
    tie = at_height((centre + 0.11 * unit(np.array(tie_dir, float)))[None], lift)[0]
    _, n_tie = field(tie[None])
    G = len(root)
    e1 = unit(np.cross(n_tie[0], [0.0, 1.0, 0.0]))
    e2 = np.cross(n_tie[0], e1)
    rr, th = spread * np.sqrt(rng.uniform(size=G)), rng.uniform(0, 2 * math.pi, G)
    height = lift * (1.0 + rng.uniform(size=G))
    target = at_height(tie + (rr * np.cos(th))[:, None] * e1 + (rr * np.sin(th))[:, None] * e2, height)
    H = int(math.ceil(0.30 / l0))
    hold = np.zeros((G, H, 3))
    hold[:, 0] = root
    hold_n = np.zeros(G, np.int64)
    going = tied.copy()
    p = root.copy()
    for i in range(1, H):
        idx = np.where(going)[0]
        if not len(idx):
            break
        q = p[idx] + l0 * unit(target[idx] - p[idx])
        for _ in range(2):                                     # onto its height, then back to one segment's length
            q = at_height(q, np.minimum(height[idx], 0.5 * i * l0))
            q = p[idx] + l0 * unit(q - p[idx])
        hold[idx, i] = q
        p[idx] = q
        hold_n[idx] = i + 1
        going[idx[np.linalg.norm(target[idx] - q, axis=1) < 1.5 * l0]] = False
    hold_n[tied & (hold_n < 2)] = 2
    out = unit(n_tie[0] + np.array([-0.2, 0.0, 0.1]))
    x = root[:, None, :] + (np.arange(P) * l0)[None, :, None] * normal[:, None, :]
    for k in np.where(tied)[0]:
        m = hold_n[k]
        x[k, :m] = hold[k, :m]
        x[k, m:] = hold[k, m - 1] + (np.arange(1, P - m + 1) * l0)[:, None] * out
    return hold, hold_n, x, tie


def qmul_np(a, b):
    aw, ax, ay, az = np.moveaxis(np.asarray(a, float), -1, 0)
    bw, bx, by, bz = np.moveaxis(np.asarray(b, float), -1, 0)
    return np.stack([aw * bw - ax * bx - ay * by - az * bz, aw * bx + ax * bw + ay * bz - az * by,
                     aw * by - ax * bz + ay * bw + az * bx, aw * bz + ax * by - ay * bx + az * bw], -1)


def qrot_np(q, v):
    w, u = q[..., :1], q[..., 1:]
    t = 2 * np.cross(u, v)
    return v + w * t + np.cross(u, t)


def simulate(setup_path, motion_path, out_path, style='wavy', length=0.45, world='moon', guides=None, hairs=100000,
             settle=3.0, record_fps=30.0, seed=3, device=None, t_end=None, tied=False):
    t_wall = time.time()
    S = np.load(setup_path, allow_pickle=True)
    M = np.load(motion_path, allow_pickle=True)
    names = [str(n) for n in S['segments']]
    assert [str(n) for n in M['segments']] == names
    head = names.index('head')
    rng = np.random.default_rng(seed)
    gi = S['guide'][:guides] if guides else S['guide']
    root, normal = S['root'][gi].astype(float), S['normal'][gi].astype(float)
    cfg = STYLES[style]
    l0 = cfg['l0']
    P = int(round(length / l0)) + 1
    t0, u0 = root_frames(root, normal)
    k1, k2 = natural_shape(style, root, P, rng)
    colliders = [(names.index(k[4:]), S[k + '_origin'], float(S[k + '_h']), S[k])
                 for k in S.files if k.startswith('sdf_') and not k.endswith(('_origin', '_h'))]
    w = MOON if world == 'moon' else EARTH
    fps = float(M['fps'])
    pos, quat = M['seg_pos'].astype(np.float32), M['seg_quat'].astype(np.float32)
    origin = S['segment_origin'].astype(float)
    # Before the motion: the hair is combed down under Earth's gravity with damping (a state it could have been left
    # in), then hangs in this world's gravity, both with the body still; then the body is brought up to the motion's
    # first velocity over `lead` seconds, moving as one rigid body with the head's velocity and turning rate, so that
    # the hair meets the motion already moving with her. The still pose is the first pose carried back along that path.
    lead = 1.0
    conj = np.array([1.0, -1, -1, -1])
    v_head = (pos[1, head] - pos[0, head]).astype(float) * fps
    dq = qmul_np(quat[1, head].astype(float), quat[0, head].astype(float) * conj)
    dq = dq * np.sign(dq[0] + 1e-12)
    ang = 2.0 * math.atan2(np.linalg.norm(dq[1:]), dq[0])
    axis = dq[1:] / max(np.linalg.norm(dq[1:]), 1e-12)

    def lead_pose(remaining):
        """The body `remaining` seconds of first-velocity travel before the motion's first pose."""
        th = -ang * fps * remaining
        r = np.concatenate([[math.cos(th / 2)], math.sin(th / 2) * axis])
        p = pos[0, head] - v_head * remaining + qrot_np(r[None], (pos[0] - pos[0, head]).astype(float))
        return p.astype(np.float32), qmul_np(r[None], quat[0].astype(float)).astype(np.float32)

    p_still, q_still = lead_pose(lead / 2)
    # the start: every strand straight out along its root's normal, clear of the body; it then falls into place
    x_rest = root[:, None, :] + (np.arange(P) * l0)[None, :, None] * normal[:, None, :]
    x_rest[:, 1] = root + l0 * t0
    hold, hold_n, tie = None, None, None
    if tied:
        hold, hold_n, x_rest, tie = half_up(S, root, normal, l0, P, rng)
    x0 = p_still[head] + qrot_np(q_still[head].astype(float), x_rest - origin[head])
    cfgs = Settings(dt=cfg['dt'])
    bulk = BULK[cfg.get('bulk', style)]
    h = Hair(root, t0, u0, k1, k2, l0, w, bulk=bulk, hairs_per_guide=hairs / len(root), head_origin=origin[head],
             colliders=colliders, segment_origins=origin, settings=cfgs, device=device, x0=x0, hold_rest=hold, hold_n=hold_n)
    n_sub = int(round(1.0 / (fps * cfgs.dt)))
    dt = 1.0 / (fps * n_sub)
    h.set_pose(p_still, q_still, head)
    h.set_pose(p_still, q_still, head)
    h.reset_frames()
    worst = 0.0
    n_comb, n_hang, n_lead = int(round(0.6 * settle / dt)), int(round(0.4 * settle / dt)), int(round(lead / dt))
    cfgs.extra_damping_time, h.gravity = 0.25, EARTH.gravity
    for k in range(n_comb):
        h.step(dt)
    cfgs.extra_damping_time, h.gravity = 0.0, None
    for k in range(n_hang):
        h.step(dt)
    for k in range(n_lead):
        u = (k + 1) / n_lead
        p_, q_ = lead_pose(lead * (0.5 - (u ** 3 - 0.5 * u ** 4)))                # speed eased in as a smooth step
        h.set_pose(p_, q_, head)
        h.step(dt)
    every = int(round(fps / record_fps))
    n_frames = len(pos) if t_end is None else min(len(pos), int(round(t_end * fps)) + 1)
    rec, rec_t, rec_head = [], [], []

    def record(k):
        rec.append((h.x - h.head_pos).to(torch.float16).cpu().numpy())
        rec_t.append(float(M['time'][k]))
        rec_head.append(pos[k, head].copy())

    record(0)
    for k in range(n_frames - 1):
        for j in range(n_sub):
            a = (j + 1) / n_sub
            q0, q1 = quat[k], quat[k + 1]
            q1 = np.where((q0 * q1).sum(1, keepdims=True) < 0, -q1, q1)
            q = q0 + a * (q1 - q0)
            h.set_pose(pos[k] + a * (pos[k + 1] - pos[k]), q / np.linalg.norm(q, axis=1, keepdims=True), head)
            h.step(dt)
        worst = max(worst, h.stretch_error())
        if (k + 1) % every == 0:
            record(k + 1)
        if not bool(torch.isfinite(h.x).all()):
            raise RuntimeError(f'the hair left the finite numbers at frame {k + 1}')
    meta = dict(schema='terluna.humanities.dance-hair/1', style=style, style_note=cfg['note'], length_m=length,
                segment_m=l0, points=P, guides=len(root), hairs=hairs, world=dict(name=w.name, gravity=w.gravity,
                                                                                   air_density=w.air_density),
                fibre=asdict(HAIR), bulk=asdict(bulk), settings=asdict(cfgs), substeps_per_frame=n_sub,
                settle_s=settle, elasto_gravity_length_m=elasto_gravity_length(w), motion=str(motion_path),
                setup=str(setup_path), worst_stretch=worst,
                half_up=None if tie is None else dict(tie_rest=[float(v) for v in tie], strands_tied=int((hold_n > 0).sum()),
                                                      held_points_mean=float(hold_n[hold_n > 0].mean())), wall_s=time.time() - t_wall, device=str(h.dev),
                evidence='a simulation: measured fibre properties, a drag law for cylinders with a stated shielding '
                         'model, and estimated packing and hair-on-hair friction; not compared with filmed hair')
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    np.savez(out_path, guides=np.stack(rec), head_pos=np.stack(rec_head), time=np.array(rec_t),
             guide_root=root.astype(np.float32), child_root=S['root'], child_guide=remap_children(S, gi), meta=json.dumps(meta))
    return meta


def remap_children(S, gi):
    """Each root's guide, as an index into the guides used (all of them, or the first few)."""
    if len(gi) == len(S['guide']):
        return S['root_guide'].astype(np.int32)
    root, g = S['root'].astype(np.float32), S['root'][gi].astype(np.float32)
    out = np.empty(len(root), np.int32)
    for a in range(0, len(root), 4000):
        out[a:a + 4000] = ((root[a:a + 4000, None] - g[None]) ** 2).sum(-1).argmin(1)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('setup')
    ap.add_argument('motion')
    ap.add_argument('out')
    ap.add_argument('--style', default='wavy', choices=sorted(STYLES))
    ap.add_argument('--length', type=float, default=0.45)
    ap.add_argument('--world', default='moon', choices=['moon', 'earth'])
    ap.add_argument('--guides', type=int, default=None)
    ap.add_argument('--hairs', type=int, default=100000)
    ap.add_argument('--settle', type=float, default=3.0)
    ap.add_argument('--record-fps', type=float, default=30.0)
    ap.add_argument('--t-end', type=float, default=None)
    ap.add_argument('--device', default=None)
    ap.add_argument('--half-up', action='store_true',
                    help='the top and front hair taken back over the scalp to a tie at the back of the crown')
    a = ap.parse_args(argv)
    meta = simulate(a.setup, a.motion, a.out, a.style, a.length, a.world, a.guides, a.hairs, a.settle, a.record_fps,
                    device=a.device, t_end=a.t_end, tied=a.half_up)
    print(json.dumps({k: meta[k] for k in ('style', 'length_m', 'points', 'guides', 'worst_stretch', 'wall_s', 'device', 'half_up')}))


if __name__ == '__main__':
    main()
