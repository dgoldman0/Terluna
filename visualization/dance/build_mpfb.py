"""The rigged dancer from a MakeHuman character (character trial, 2 December 2026).

    blender -b --python build_mpfb.py -- --src SOURCE.blend --blend DANCER.blend [--subdiv 2] [--hair bun|none]

`mpfb_source.py` makes SOURCE.blend in a newer Blender with MakeHuman's plug-in; this script runs in the renderer's
Blender, which reads that file, and writes a dancer that `render.py render` takes with `--dancer` exactly as it takes
the one built from the sculpting base mesh: the same 21 bones from body.json, the same vertex groups and costume
fields. What differs is where the figure comes from:

- the mesh, its skin texture, eyes, brows, lashes, teeth and tongue are MakeHuman's (CC0 assets);
- the weights are MakeHuman's own for its standard rig, summed onto body.json's 21 segments: each of its 163 bones
  goes to the segment it belongs to by name, and the spine and neck bones to the segment whose span holds their middle;
- the figure is scaled so that hip joint to crown is body.json's, placed with its hip joints on body.json's, and its
  limbs carried into body.json's rest pose by `render.repose`, as the base mesh's are;
- the hair is strands alone, grown from the scalp: each runs from its root over the head to the bun, lying on the
  strands rooted behind it, with short hairs along the hairline. The scalp under them takes the hair's colour.

Frame: the dance's (x forward, y to her left, z up, metres). MakeHuman's figure faces -y with its left on +x.
"""
import argparse
import json
import math
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Vector
from mathutils.bvhtree import BVHTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import render as R  # noqa: E402

LIMB = (('upperarm', 'upper_arm'), ('lowerarm', 'forearm'), ('wrist', 'hand'), ('metacarpal', 'hand'),
        ('finger', 'hand'), ('clavicle', 'clavicle'), ('shoulder', 'clavicle'), ('upperleg', 'thigh'),
        ('lowerleg', 'shank'), ('foot', 'foot'), ('toe', 'toes'))
KEEP_FIELDS = ('scalp', 'lips', 'fingernails', 'toenails', 'ears')
HAIR_RGB = (0.045, 0.030, 0.024)


def log(*a):
    print('[build-mpfb]', *a, flush=True)


def load_source(src):
    bpy.ops.wm.read_factory_settings(use_empty=True)
    with bpy.data.libraries.load(str(src), link=False) as (d_from, d_to):
        d_to.objects = [n for n in d_from.objects if n.startswith('Human')]
    objs = {o.name: o for o in d_to.objects}
    for o in objs.values():
        bpy.context.scene.collection.objects.link(o)
    bpy.context.view_layer.update()
    return objs


def to_dance_frame(objs, spec):
    """Scale, turn and place the figure; returns its joints (bone heads and tails) in the dance frame."""
    jh, _jt = R.seg_targets(spec)
    rig = objs['Human.rig']
    body = objs['Human']
    Mr = np.array(rig.matrix_world)
    raw = {b.name: (Mr[:3, :3] @ np.array(b.head_local) + Mr[:3, 3], Mr[:3, :3] @ np.array(b.tail_local) + Mr[:3, 3],
                    b.parent.name if b.parent else None) for b in rig.data.bones}
    gi = body.vertex_groups['body'].index
    Mb = np.array(body.matrix_world)
    top = max((Mb[:3, :3] @ np.array(v.co) + Mb[:3, 3])[2] for v in body.data.vertices
              if any(g.group == gi for g in v.groups))
    hip = 0.5 * (raw['upperleg01.L'][0] + raw['upperleg01.R'][0])
    s = (spec['stature_m'] - jh['L_thigh'][2]) / (top - hip[2])
    rot = np.array([[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])       # (x, y) -> (-y, x)
    hip_d = s * rot @ hip
    shift = np.array([jh['L_thigh'][0] - hip_d[0], -hip_d[1], jh['L_thigh'][2] - hip_d[2]])
    T = np.eye(4)
    T[:3, :3] = s * rot
    T[:3, 3] = shift
    J = {n: (T[:3, :3] @ h + shift, T[:3, :3] @ t + shift, p) for n, (h, t, p) in raw.items()}
    for o in objs.values():
        if o.type != 'MESH':
            continue
        M = Matrix((T @ np.array(o.matrix_world)).tolist())
        o.parent = None
        o.matrix_parent_inverse = Matrix.Identity(4)
        o.matrix_world = Matrix.Identity(4)
        o.data.transform(M)
        o.data.update()
        for m in list(o.modifiers):
            if m.type == 'ARMATURE':
                o.modifiers.remove(m)
    bpy.data.objects.remove(rig)
    del objs['Human.rig']
    log('scale %.4f (stature %.3f m from %.3f m), hip joints placed at x %.3f z %.3f' % (s, spec['stature_m'], top,
                                                                                    jh['L_thigh'][0], jh['L_thigh'][2]))
    return J, s


def segment_of(name, J, jh):
    """body.json's segment for one of MakeHuman's bones."""
    side = 'L' if name.endswith('.L') else 'R' if name.endswith('.R') else None
    base = name.split('.')[0]
    if base in ('root', 'pelvis'):
        return 'pelvis'
    if base == 'breast':
        return 'thorax'
    if base == 'head':
        return 'head'
    if base.startswith(('spine', 'neck')):
        z = 0.5 * (J[name][0][2] + J[name][1][2])
        for seg in ('head', 'neck', 'thorax', 'abdomen'):
            if z >= jh[seg][2]:
                return seg
        return 'pelvis'
    if side:
        for prefix, seg in LIMB:
            if base.startswith(prefix):
                return f'{side}_{seg}'
    parent = J[name][2]
    return segment_of(parent, J, jh) if parent else 'pelvis'


def merge_weights(body, J, names, jh):
    """MakeHuman's weights summed onto body.json's segments; its named regions kept as fields for later."""
    groups = {g.index: g.name for g in body.vertex_groups}
    col = {n: j for j, n in enumerate(names)}
    seg = {n: segment_of(n, J, jh) for n in J}
    nv = len(body.data.vertices)
    W = np.zeros((nv, len(names)))
    fields = {k: np.zeros(nv) for k in KEEP_FIELDS}
    for v in body.data.vertices:
        for g in v.groups:
            n = groups[g.group]
            if n in seg:
                W[v.index, col[seg[n]]] += g.weight
            elif n in fields:
                fields[n][v.index] = g.weight
    # MakeHuman gives the upper arm a large share of the skin above the shoulder joint, since its own rig turns a
    # shoulder bone with the arm. Here that bone rides on the clavicle segment, so the arm's share on the trunk's side
    # of the joint goes to the clavicle, as on the base-mesh dancer the costume's armhole rules were set on.
    V = R.mesh_coords(body)
    for s_ in 'LR':
        joint = J[f'upperarm01.{s_}'][0]
        axis = J[f'lowerarm01.{s_}'][0] - joint
        axis /= np.linalg.norm(axis)
        keep = R.smoothstep(-0.035, 0.025, (V - joint) @ axis)
        for q in ('upper_arm', 'forearm', 'hand'):
            moved = W[:, col[f'{s_}_{q}']] * (1 - keep)
            W[:, col[f'{s_}_{q}']] -= moved
            W[:, col[f'{s_}_clavicle']] += moved
    lost = np.nonzero(W.sum(1) < 1e-6)[0]
    W[lost, col['pelvis']] = 1.0
    W /= W.sum(1, keepdims=True)
    for g in list(body.vertex_groups):
        body.vertex_groups.remove(g)
    R.write_weights(body, names, W)
    for k, f in fields.items():           # as vertex groups for now: the subdivision interpolates them
        g = body.vertex_groups.new(name='field_' + k)
        nz = np.nonzero(f > 1e-3)[0]
        for val in np.unique(np.round(f[nz], 2)):
            g.add(nz[np.round(f[nz], 2) == val].tolist(), float(val), 'REPLACE')
    spine = {n: seg[n] for n in J if n.startswith(('spine', 'neck'))}
    log('spine and neck bones ->', spine, '; vertices without a weight:', len(lost))


def fields_to_attributes(body):
    out = {}
    for k in KEEP_FIELDS:
        g = body.vertex_groups['field_' + k]
        f = np.zeros(len(body.data.vertices))
        for v in body.data.vertices:
            for e in v.groups:
                if e.group == g.index:
                    f[v.index] = e.weight
        out[k] = f
        body.vertex_groups.remove(g)
    return out


def skin_gain(path, tone_srgb):
    """The linear gain per channel that carries the texture's median skin colour to the wanted tone."""
    img = bpy.data.images.load(str(path), check_existing=True)
    px = np.array(img.pixels[:], np.float32).reshape(-1, 4)
    lin = lambda c: np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)
    rgb = lin(px[(px[:, 3] > 0.5) & (px[:, :3].mean(1) > 0.08), :3])
    med = np.median(rgb, axis=0)
    gain = lin(np.asarray(tone_srgb, float)) / med
    log('skin texture median (linear) %s, gain %s for tone %s' % (np.round(med, 3), np.round(gain, 3), tone_srgb))
    return gain


def set_attribute(obj, name, values):
    a = obj.data.attributes.get(name) or obj.data.attributes.new(name, 'FLOAT', 'POINT')
    a.data.foreach_set('value', np.asarray(values, np.float32))


def fit_skeleton(J, jh, jt):
    """Bone heads and tails at the figure's own joints, for `render.repose`; the trunk's are body.json's (unmoved)."""
    h, t = {}, {}
    for n in ('pelvis', 'abdomen', 'thorax', 'neck', 'head'):
        h[n], t[n] = jh[n], jt[n]
    for s in 'LR':
        mtp = np.mean([J[f'toe{i}-1.{s}'][0] for i in range(1, 6)], axis=0)
        h[f'{s}_clavicle'], t[f'{s}_clavicle'] = J[f'clavicle.{s}'][0], J[f'upperarm01.{s}'][0]
        h[f'{s}_upper_arm'], t[f'{s}_upper_arm'] = J[f'upperarm01.{s}'][0], J[f'lowerarm01.{s}'][0]
        h[f'{s}_forearm'], t[f'{s}_forearm'] = J[f'lowerarm01.{s}'][0], J[f'wrist.{s}'][0]
        h[f'{s}_hand'], t[f'{s}_hand'] = J[f'wrist.{s}'][0], J[f'finger3-3.{s}'][1]
        h[f'{s}_thigh'], t[f'{s}_thigh'] = J[f'upperleg01.{s}'][0], J[f'lowerleg01.{s}'][0]
        h[f'{s}_shank'], t[f'{s}_shank'] = J[f'lowerleg01.{s}'][0], J[f'foot.{s}'][0]
        h[f'{s}_foot'], t[f'{s}_foot'] = J[f'foot.{s}'][0], mtp
        h[f'{s}_toes'], t[f'{s}_toes'] = mtp, J[f'toe2-3.{s}'][1]
    return h, t


# ------------------------------------------------------------------------------------------------------------ hair
def sphere_fit(P):
    A = np.c_[2 * P, np.ones(len(P))]
    sol = np.linalg.lstsq(A, (P ** 2).sum(1), rcond=None)[0]
    c = sol[:3]
    return c, math.sqrt(sol[3] + c @ c)


class Scalp:
    """The head's surface as a radius over directions from a centre inside the skull (ears left out and filled in), so
    that strand paths are laid in directions and lifted off the skin by a chosen height."""

    def __init__(self, V, tris, ears, centre, n_theta=300, n_phi=600):
        self.c = centre
        keep = ears[tris].max(1) < 0.3
        bvh = BVHTree.FromPolygons(V.tolist(), tris[keep].tolist())
        th = (np.arange(n_theta) + 0.5) / n_theta * math.pi          # the angle from the +y (left ear) axis
        ph = (np.arange(n_phi) + 0.5) / n_phi * 2 * math.pi           # round that axis, from +z toward +x
        rad = np.full((n_theta, n_phi), np.nan)
        c = Vector(centre)
        for i, a in enumerate(th):
            for j, b in enumerate(ph):
                d = Vector((math.sin(a) * math.sin(b), math.cos(a), math.sin(a) * math.cos(b)))
                hit = bvh.ray_cast(c, d, 0.25)
                if hit[0] is not None:
                    rad[i, j] = hit[3]
        med = np.nanmedian(rad)
        rad[rad > 1.6 * med] = np.nan
        for _ in range(400):                                        # fill the ears' gaps from their surroundings
            bad = np.isnan(rad)
            if not bad.any():
                break
            pad = np.pad(rad, ((1, 1), (0, 0)), mode='edge')
            nb = np.stack([pad[:-2], pad[2:], np.roll(rad, 1, 1), np.roll(rad, -1, 1)])
            rad[bad] = np.nanmean(nb[:, bad], axis=0) if np.isfinite(nb[:, bad]).any() else med
        self.rad, self.nt, self.np_ = rad, n_theta, n_phi

    def radius(self, D):
        th = np.arccos(np.clip(D[..., 1], -1, 1)) / math.pi * self.nt - 0.5
        ph = (np.arctan2(D[..., 0], D[..., 2]) % (2 * math.pi)) / (2 * math.pi) * self.np_ - 0.5
        i0 = np.clip(np.floor(th).astype(int), 0, self.nt - 2)
        j0 = np.floor(ph).astype(int)
        fi = np.clip(th - i0, 0, 1)
        fj = ph - j0
        j0 %= self.np_
        j1 = (j0 + 1) % self.np_
        r = self.rad
        return ((r[i0, j0] * (1 - fj) + r[i0, j1] * fj) * (1 - fi) + (r[i0 + 1, j0] * (1 - fj) + r[i0 + 1, j1] * fj) * fi)


def coherent(D, rng, n=10, k=(12.0, 40.0)):
    """A smooth field over directions: a few waves of random bearing; a wave number of 20 is 3 cm long on the head."""
    q = rng.normal(size=(n, 3))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    kk = rng.uniform(*k, size=n)
    ph = rng.uniform(0, 2 * math.pi, size=n)
    return np.sin((D @ q.T) * kk + ph).sum(-1) / math.sqrt(n)


def groom(body, W_head, fields, n_strands=110000, n_bun=30000, n_baby=3000, npts=32, seed=11,
          bun_elev_deg=30.0, bun_R=0.023, bun_r=0.019):
    """Strand hair drawn back into a bun at the back of the crown. Returns the strands and the bun's core."""
    rng = np.random.default_rng(seed)
    V = R.mesh_coords(body)
    me = body.data
    me.calc_loop_triangles()
    tris = np.empty(len(me.loop_triangles) * 3, np.int32)
    me.loop_triangles.foreach_get('vertices', tris)
    tris = tris.reshape(-1, 3)
    tris = tris[W_head[tris].min(1) > 0.5]
    scalp = fields['scalp']
    c, r0 = sphere_fit(V[scalp > 0.8])
    log('hair: %d head triangles, %d scalp vertices, centre %s radius %.3f' % (len(tris), int((scalp > 0.6).sum()), np.round(c, 3), r0))
    S = Scalp(V, tris, fields['ears'], c)
    log('hair: scalp radius map %.3f-%.3f m' % (np.nanmin(S.rad), np.nanmax(S.rad)))
    # roots: on the scalp by area, thinning to nothing across the hairline's edge
    tw = scalp[tris].mean(1)
    st = tris[tw > 0.05]
    A = 0.5 * np.linalg.norm(np.cross(V[st[:, 1]] - V[st[:, 0]], V[st[:, 2]] - V[st[:, 0]]), axis=1)

    def roots(n, lo, hi, invert=False):
        out = []
        while sum(len(o) for o in out) < n:
            f = rng.choice(len(st), size=2 * n, p=A / A.sum())
            u, v = rng.random(2 * n), rng.random(2 * n)
            flip = u + v > 1
            u[flip], v[flip] = 1 - u[flip], 1 - v[flip]
            bary = np.c_[1 - u - v, u, v]
            P = (V[st[f]] * bary[:, :, None]).sum(1)
            w = (scalp[st[f]] * bary).sum(1)
            p = R.smoothstep(lo, hi, w)
            if invert:
                p = p * (1 - R.smoothstep(hi, hi + 0.25, w))
            out.append(P[rng.random(2 * n) < p])
        return np.concatenate(out)[:n]

    e = math.radians(bun_elev_deg)
    d_b = np.array([-math.cos(e), 0.0, math.sin(e)])
    rho_b = float(S.radius(d_b[None])[0])
    theta_b = (bun_R + 0.25 * bun_r) / rho_b                       # the combed hair ends under the bun's outer half

    def comb(P0, t_end=None, lift_scale=1.0, wander=1.0):
        n = len(P0)
        U = P0 - c
        rr = np.linalg.norm(U, axis=1)
        U /= rr[:, None]
        om = np.arccos(np.clip(U @ d_b, -1, 1))
        span = np.maximum(om - theta_b, 0.0)
        tk = (np.arange(npts) / (npts - 1)) ** 1.25
        frac = tk[None, :] * (np.ones(n) if t_end is None else t_end)[:, None]
        a = frac * span[:, None]
        so = np.maximum(np.sin(om), 1e-6)[:, None]
        D = (np.sin(om[:, None] - a) / so)[:, :, None] * U[:, None, :] + (np.sin(a) / so)[:, :, None] * d_b
        D /= np.linalg.norm(D, axis=2, keepdims=True)
        rad = S.radius(D)
        rad[:, 0] = rr                                           # the root is on the skin itself
        blend = R.smoothstep(0.0, 0.004, a * rho_b)              # ... and the path joins the mapped surface in 4 mm
        rad = rr[:, None] * (1 - blend) + rad * blend
        s_len = a * rho_b
        rem = (span[:, None] - a)
        layer = np.clip(0.55 * om / max(om.max(), 1e-6) + 0.45 * rng.random(n), 0, 1)[:, None]
        thick = 0.0012 + 0.0038 * (1 - R.smoothstep(0.0, 1.2, rem))
        ridge = coherent(D.reshape(-1, 3), rng, k=(12.0, 40.0)).reshape(n, npts)
        h = R.smoothstep(0.0, 0.008, s_len) * (0.0003 + layer * thick + 0.0003 * ridge) * lift_scale
        P = c + D * (rad + h)[:, :, None]
        # sideways: a coherent wave that gathers strands into locks, and each strand's own small wander
        tang = np.gradient(P, axis=1)
        tang /= np.maximum(np.linalg.norm(tang, axis=2, keepdims=True), 1e-9)
        side = np.cross(D, tang)
        lock = coherent(D.reshape(-1, 3), rng, k=(8.0, 28.0)).reshape(n, npts)
        own = np.sin(2 * math.pi * (rng.uniform(0.5, 1.8, n)[:, None] * tk[None, :] + rng.random(n)[:, None]))
        amp = R.smoothstep(0.0, 0.010, s_len) * wander
        P += side * (amp * (0.0009 * lock + rng.uniform(0.0, 0.0003, n)[:, None] * own))[:, :, None]
        return P, om, span

    P0 = roots(int(n_strands * 1.12), 0.40, 0.80)
    paths, om, span = comb(P0)
    ok = span > 0.25 * theta_b                                     # roots under the bun itself are left out
    paths = paths[ok][:n_strands]
    n_long = len(paths)
    # flyaways: a few strands that leave the surface and stop short
    nf = int(0.012 * n_long)
    Pf, _, _ = comb(P0[ok][:nf], t_end=rng.uniform(0.35, 0.9, nf), lift_scale=1.0, wander=3.0)
    tk = (np.arange(npts) / (npts - 1))
    Uf = Pf - c
    Uf /= np.linalg.norm(Uf, axis=2, keepdims=True)
    Pf += Uf * (rng.uniform(0.002, 0.007, nf)[:, None] * R.smoothstep(0.3, 1.0, tk)[None, :] ** 2)[:, :, None]
    # short hairs along the hairline, each ending a centimetre or two from its root
    Pb0 = roots(n_baby, 0.15, 0.50, invert=True)
    Ub = Pb0 - c
    Ub /= np.linalg.norm(Ub, axis=1, keepdims=True)
    span_b = np.maximum(np.arccos(np.clip(Ub @ d_b, -1, 1)) - theta_b, 1e-3)
    length = rng.uniform(0.006, 0.020, n_baby)
    Pb, _, _ = comb(Pb0, t_end=np.clip(length / (span_b * rho_b), 0, 1), lift_scale=0.6, wander=2.0)
    Ub2 = Pb - c
    Ub2 /= np.linalg.norm(Ub2, axis=2, keepdims=True)
    Pb += Ub2 * (rng.uniform(0.0, 0.0025, n_baby)[:, None] * tk[None, :] ** 1.5)[:, :, None]
    # the bun: a coil round a ring, standing on the head at the bun's bearing
    e1 = np.cross(d_b, [0.0, 1.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(d_b, e1)
    bc = c + d_b * (rho_b + 0.60 * bun_r)
    t = np.linspace(0, 1, npts)[None, :]
    phi = rng.uniform(0, 2 * math.pi, n_bun)[:, None] + rng.uniform(0.35, 1.1, n_bun)[:, None] * 2 * math.pi * t
    psi = rng.uniform(-0.5, math.pi + 0.5, n_bun)[:, None] + rng.uniform(-0.45, 0.45, n_bun)[:, None] * 2 * math.pi * t
    rr = bun_r * (1.0 + 0.05 * rng.random(n_bun))[:, None] + 0.0006 * np.sin(7 * phi + rng.uniform(0, 6.3, n_bun)[:, None])
    ring = (bun_R + rr * np.cos(psi))[:, :, None] * (np.cos(phi)[:, :, None] * e1 + np.sin(phi)[:, :, None] * e2)
    Pn = bc + ring + (0.85 * rr * np.sin(psi))[:, :, None] * d_b
    allp = np.concatenate([paths, Pf, Pb, Pn]).astype(np.float32)
    log('hair: %d strands of %d points, finite %s' % (len(allp), npts, bool(np.isfinite(allp).all())))
    cv = bpy.data.hair_curves.new('hair_strands')
    cv.add_curves([npts] * len(allp))
    cv.attributes['position'].data.foreach_set('vector', allp.reshape(-1))
    rad = cv.attributes.get('radius') or cv.attributes.new('radius', 'FLOAT', 'POINT')
    width = np.ones(len(allp))
    width[len(paths) + len(Pf):len(paths) + len(Pf) + len(Pb)] = 0.55        # the hairline's short hairs are finer
    rad.data.foreach_set('value', (width[:, None] * np.linspace(0.000055, 0.000038, npts)[None, :]).reshape(-1).astype(np.float32))
    strands = bpy.data.objects.new('hair_strands', cv)
    bpy.context.scene.collection.objects.link(strands)
    # the bun's core: a dark ring under the coil, so that nothing shows between its strands
    bpy.ops.mesh.primitive_torus_add(major_radius=bun_R, minor_radius=bun_r * 0.93, major_segments=64, minor_segments=24)
    core = bpy.context.active_object
    core.name = 'hair_bun'
    z = Vector(d_b)
    rot = z.to_track_quat('Z', 'Y').to_matrix().to_4x4()
    sc = Matrix.Diagonal((1.0, 1.0, 0.85, 1.0))
    core.data.transform(Matrix.Translation(Vector(bc)) @ rot @ sc)
    for p in core.data.polygons:
        p.use_smooth = True
    log('hair: %d long strands, %d flyaways, %d short hairs at the hairline, %d round the bun; scalp centre %s, '
        'radius %.3f m; bun at %s' % (n_long, nf, n_baby, n_bun, np.round(c, 3), r0, np.round(bc, 3)))
    return strands, core


def hair_material(name='hair_strands'):
    """Dark strands with a low sheen. Blender's hair shader, at its physical index of refraction, turned black hair
    grey under the stage key (its mirror lobe is some 5% against the hair's 2% colour), so the strands keep the plain
    dark surface the base-mesh dancer's strands had, with a little more gloss."""
    m, nt, out = R.node_mat(name)
    h = R.principled(nt, **{'Base Color': R.srgb(0.032, 0.021, 0.016), 'Roughness': 0.45, 'Specular IOR Level': 0.18})
    nt.links.new(h.outputs['BSDF'], out.inputs['Surface'])
    return m


def near_field(body, other, far, near):
    """1 on the body's vertices within `near` of another mesh's vertices, falling to 0 at `far`."""
    from mathutils.kdtree import KDTree
    P = R.mesh_coords(other)
    tree = KDTree(len(P))
    for i, p in enumerate(P):
        tree.insert(p, i)
    tree.balance()
    V = R.mesh_coords(body)
    lo, hi = P.min(0) - far, P.max(0) + far
    idx = np.nonzero(((V > lo) & (V < hi)).all(1))[0]
    f = np.zeros(len(V))
    for i in idx:
        f[i] = 1.0 - R.smoothstep(near, far, tree.find(V[i])[2])
    return f


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--src', required=True)
    ap.add_argument('--blend', required=True)
    ap.add_argument('--subdiv', type=int, default=2)
    ap.add_argument('--hair', default='bun', choices=['bun', 'none'])
    ap.add_argument('--bun-elev', type=float, default=30.0)
    ap.add_argument('--skin-tone', default='0.46,0.265,0.1825',
                    help="the skin's sRGB colour (the base-mesh dancer's by default), or 'texture' for the texture's own")
    args = ap.parse_args(sys.argv[sys.argv.index('--') + 1:])
    spec = R.body_spec()
    names = [s['name'] for s in spec['segments']]
    jh, jt = R.seg_targets(spec)
    objs = load_source(args.src)
    body = objs['Human']
    skin_image = body.get('skin_image', '')
    source_note = body.get('mpfb_source', '')
    assert body.data.shape_keys is None, 'the source keeps shape keys: bake them in mpfb_source.py'
    J, scale = to_dance_frame(objs, spec)
    followers = [o for n, o in objs.items() if o.type == 'MESH' and o is not body]
    R.set_active(body)
    bpy.ops.object.modifier_apply(modifier=next(m.name for m in body.modifiers if m.type == 'MASK'))
    merge_weights(body, J, names, jh)
    for m in list(body.modifiers):
        if m.type == 'SUBSURF':
            body.modifiers.remove(m)
    sub = body.modifiers.new('subd', 'SUBSURF')
    sub.levels = args.subdiv
    R.set_active(body)
    bpy.ops.object.modifier_apply(modifier=sub.name)
    log('body vertices', len(body.data.vertices))
    fields = fields_to_attributes(body)
    mh, mt = fit_skeleton(J, jh, jt)
    for n in ('L_upper_arm', 'L_forearm', 'L_hand', 'L_thigh', 'L_shank', 'L_foot', 'L_toes'):
        log('joint %-11s figure %s  body.json %s  length %.3f -> %.3f m' % (
            n, np.round(mh[n], 3), np.round(jh[n], 3), np.linalg.norm(mt[n] - mh[n]), np.linalg.norm(jt[n] - jh[n])))
    for o in followers:
        for g in list(o.vertex_groups):
            o.vertex_groups.remove(g)
    fit = R.make_armature('fit_rig', mh, mt)
    R.repose(body, followers, fit, (mh, mt), (jh, jt), names)
    bpy.data.objects.remove(fit)
    rig = R.make_armature('dancer_rig', jh, jt)
    rig.data.display_type = 'OCTAHEDRAL'
    leo, _slip = R.leotard_and_slipper_masks(body, names)
    R.yoke_mask(body, names)
    R.fabric_fill(body, leo)
    W = R.weights_matrix(body, names)
    set_attribute(body, 'lips', 0.55 * fields['lips'])
    set_attribute(body, 'gloss', np.clip(fields['fingernails'] + fields['toenails'] + 0.45 * fields['lips'], 0, 1))
    fields['scalp'] = R.smooth_field(fields['scalp'], R.mesh_edges(body), 80)
    hair = []
    if args.hair == 'bun':
        strands, core = groom(body, W[:, names.index('head')], fields, bun_elev_deg=args.bun_elev)
        set_attribute(body, 'hair_under', R.smoothstep(0.80, 0.97, fields['scalp']))
        g = core.vertex_groups.new(name='head')
        g.add(list(range(len(core.data.vertices))), 1.0, 'REPLACE')
        hair = [strands, core]
    R.bind_dancer(body, followers + hair[1:], rig, names, leo)
    for o in followers:
        if 'eyebrow' in o.name or 'eyelash' in o.name:      # thin strand geometry: a subdivision would thin it further
            for m in list(o.modifiers):
                if m.type == 'SUBSURF':
                    o.modifiers.remove(m)
        if 'eyebrow' in o.name:
            set_attribute(body, 'brow', 0.55 * near_field(body, o, 0.0045, 0.0015))
    for p in body.data.polygons:
        p.use_smooth = True
    body.data.materials.clear()
    gain = (skin_gain(skin_image, [float(v) for v in args.skin_tone.split(',')])
            if skin_image and args.skin_tone != 'texture' else None)
    body.data.materials.append(R.body_material(skin_image=skin_image or None, skin_gain=gain))
    body.data.polygons.foreach_set('material_index', np.zeros(len(body.data.polygons), np.int32))
    if hair:
        strands.data.materials.append(hair_material())
        cm, cnt, cout = R.node_mat('hair_bun')
        cp = R.principled(cnt, **{'Base Color': R.srgb(*HAIR_RGB), 'Roughness': 0.6, 'Specular IOR Level': 0.1})
        cnt.links.new(cp.outputs['BSDF'], cout.inputs['Surface'])
        core.data.materials.append(cm)
        hb = rig.data.bones['head']
        strands.parent = rig
        strands.parent_type = 'BONE'
        strands.parent_bone = 'head'
        strands.matrix_parent_inverse = (rig.matrix_world @ hb.matrix_local
                                         @ Matrix.Translation((0.0, hb.length, 0.0))).inverted()
    body.name = 'dancer_body'
    coll = bpy.data.collections.new('dancer')
    bpy.context.scene.collection.children.link(coll)
    for o in [rig, body] + followers + hair:
        for cc in list(o.users_collection):
            cc.objects.unlink(o)
        coll.objects.link(o)
    meta = dict(source=str(args.src), figure='MakeHuman (MPFB), CC0 assets', mpfb=str(source_note), scale=scale,
                subdivision=args.subdiv, body_json=str(R.BODY_JSON), producer='visualization/dance/build_mpfb.py')
    bpy.context.scene['dance_dancer_meta'] = json.dumps(meta)
    bpy.ops.file.pack_all()
    Path(args.blend).parent.mkdir(parents=True, exist_ok=True)
    bpy.ops.wm.save_as_mainfile(filepath=str(args.blend), compress=True)
    log('saved', args.blend)


if __name__ == '__main__':
    main()
