"""What a hair simulation needs from the rigged dancer: where hair grows, and the skin it lies on.

    blender -b --python hair_setup.py -- --dancer DANCER.blend --out SETUP.npz [--roots 100000] [--guides 3000]

Reads the dancer `build_mpfb.py` made (its `scalp` field marks where hair grows) and writes, in the dance's rest pose
(schema terluna.visualization.dance-hair-setup/1):

- `root` (R, 3), `normal` (R, 3): hair roots spread over the scalp by area, thinning across the hairline, with the
  skin's outward normal at each; `guide` (G,) indexes the roots chosen as simulated strands, spread evenly by taking
  each next one farthest from those already taken, and `root_guide` (R,) names each root's nearest guide;
- for each body segment hair can touch, a grid of the signed distance to the skin (negative inside) and its gradient,
  `sdf_<segment>` (4, nx, ny, nz) with `sdf_<segment>_origin` (3) and `sdf_<segment>_h`. A segment's grid holds the
  skin it carries a quarter or more of, so neighbouring grids overlap across a joint and each moves rigidly with its
  segment. The head's grid is 3 mm, the others 5 mm;
- `segment_origin` (S, 3) and `segments`, body.json's, and `scalp_centre`, the centre of a sphere through the scalp.
"""
import argparse
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Vector
from mathutils.bvhtree import BVHTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import render as R  # noqa: E402

TOUCHED = ('head', 'neck', 'thorax', 'abdomen', 'pelvis', 'L_clavicle', 'R_clavicle', 'L_upper_arm', 'R_upper_arm',
           'L_forearm', 'R_forearm', 'L_hand', 'R_hand')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dancer', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--roots', type=int, default=100000)
    ap.add_argument('--guides', type=int, default=3000)
    ap.add_argument('--seed', type=int, default=5)
    args = ap.parse_args(sys.argv[sys.argv.index('--') + 1:])
    bpy.ops.wm.open_mainfile(filepath=args.dancer)
    spec = R.body_spec()
    names = [s['name'] for s in spec['segments']]
    body = bpy.data.objects['dancer_body']
    V = R.mesh_coords(body)
    W = R.weights_matrix(body, names)
    me = body.data
    me.calc_loop_triangles()
    tris = np.empty(len(me.loop_triangles) * 3, np.int32)
    me.loop_triangles.foreach_get('vertices', tris)
    tris = tris.reshape(-1, 3)
    scalp = np.empty(len(V), np.float32)
    me.attributes['scalp'].data.foreach_get('value', scalp)
    rng = np.random.default_rng(args.seed)
    # roots
    st = tris[scalp[tris].mean(1) > 0.05]
    e1, e2 = V[st[:, 1]] - V[st[:, 0]], V[st[:, 2]] - V[st[:, 0]]
    cr = np.cross(e1, e2)
    area = 0.5 * np.linalg.norm(cr, axis=1)
    fn = cr / np.maximum(2 * area[:, None], 1e-12)
    roots, normals = [], []
    while sum(len(r) for r in roots) < args.roots:
        f = rng.choice(len(st), size=2 * args.roots, p=area / area.sum())
        u, v = rng.random(len(f)), rng.random(len(f))
        flip = u + v > 1
        u[flip], v[flip] = 1 - u[flip], 1 - v[flip]
        bary = np.c_[1 - u - v, u, v]
        keep = rng.random(len(f)) < R.smoothstep(0.40, 0.80, (scalp[st[f]] * bary).sum(1))
        roots.append((V[st[f]] * bary[:, :, None]).sum(1)[keep])
        normals.append(fn[f][keep])
    root, normal = np.concatenate(roots)[:args.roots], np.concatenate(normals)[:args.roots]
    centre = root.mean(0)
    normal *= np.sign((normal * (root - centre)).sum(1))[:, None]          # outward
    # guides: farthest-point sampling over a subset, then every root's nearest guide
    pool = rng.choice(len(root), size=min(len(root), 12 * args.guides), replace=False)
    chosen = [int(pool[0])]
    dmin = np.linalg.norm(root[pool] - root[chosen[0]], axis=1)
    for _ in range(args.guides - 1):
        k = int(np.argmax(dmin))
        chosen.append(int(pool[k]))
        dmin = np.minimum(dmin, np.linalg.norm(root[pool] - root[pool[k]], axis=1))
    guide = np.array(chosen)
    root_guide = np.empty(len(root), np.int32)
    for a in range(0, len(root), 4000):
        d = ((root[a:a + 4000, None, :] - root[None, guide, :]) ** 2).sum(-1)
        root_guide[a:a + 4000] = d.argmin(1)
    A = np.c_[2 * root, np.ones(len(root))]
    sol = np.linalg.lstsq(A, (root ** 2).sum(1), rcond=None)[0]
    out = dict(schema='terluna.visualization.dance-hair-setup/1', root=root.astype(np.float32),
               normal=normal.astype(np.float32), guide=guide.astype(np.int32), root_guide=root_guide,
               segment_origin=np.array([s['origin'] for s in spec['segments']], np.float32), segments=np.array(names),
               scalp_centre=sol[:3].astype(np.float32), dancer=str(args.dancer))
    # the skin as signed distance, one grid per segment
    bvh = BVHTree.FromPolygons(V.tolist(), tris.tolist())
    tri_w = W[tris].mean(1)                                               # (T, S)
    for seg in TOUCHED:
        j = names.index(seg)
        own = W[:, j] >= 0.25
        if not own.any():
            continue
        h = 0.003 if seg == 'head' else 0.005
        lo, hi = V[own].min(0) - 0.03, V[own].max(0) + 0.03
        n = np.ceil((hi - lo) / h).astype(int) + 1
        d = np.empty(tuple(n), np.float32)
        mine = np.empty(tuple(n), bool)
        xs, ys, zs = (lo[c] + h * np.arange(n[c]) for c in range(3))
        for ix, x in enumerate(xs):
            for iy, y in enumerate(ys):
                for iz, z in enumerate(zs):
                    loc, nrm, idx, dist = bvh.find_nearest((x, y, z))
                    sign = 1.0 if (Vector((x, y, z)) - loc).dot(nrm) >= 0 else -1.0
                    d[ix, iy, iz] = sign * dist
                    mine[ix, iy, iz] = tri_w[idx, j] >= 0.25
        g = np.gradient(d, h)
        d = np.where(mine, d, np.maximum(d, 0.03))                        # another segment's skin is not this grid's
        out[f'sdf_{seg}'] = np.stack([d, g[0], g[1], g[2]]).astype(np.float32)
        out[f'sdf_{seg}_origin'] = lo.astype(np.float32)
        out[f'sdf_{seg}_h'] = np.float32(h)
        print('[hair-setup] %-11s grid %s at %.0f mm, %.0f%% its own skin' % (seg, tuple(n), 1000 * h, 100 * mine.mean()),
              flush=True)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(args.out, **out)
    print('[hair-setup] %d roots, %d guides, scalp centre %s -> %s' % (len(root), len(guide), np.round(sol[:3], 3), args.out))


if __name__ == '__main__':
    main()
