"""Export the rigged dancer's rest skin where the cloth's body is fitted to it (Blender side):

    blender -b DANCER.blend --python visualization/dance/export_cloth_body.py -- OUT.npz

The dress form (dress_form.py) gives the cloth tapered pieces measured on the skin. Two places need closer shapes, which
humanities/dance/garment/fit_body.py fits from this export: the bodice, where the form lies inside the skin, and the
hands. Written: 'points' and 'normals', the rest mesh between 0.98 and 1.28 m with less than 0.3 of its weight on the
arms and less than 0.3 on the head and neck (the skin the bodice's lining is built on, render.bodice_shell); 'L' and
'R', the points with more than half their weight on each hand.
"""
import sys

import bpy
import numpy as np

SEGMENTS = ('pelvis', 'abdomen', 'thorax', 'neck', 'head', 'clavicle', 'upper_arm', 'forearm', 'hand', 'thigh', 'shank',
            'foot', 'toes')


def main():
    out = sys.argv[sys.argv.index('--') + 1]
    ob = bpy.data.objects['dancer_body']
    me = ob.data
    V = np.empty(len(me.vertices) * 3)
    me.vertices.foreach_get('co', V)
    V = V.reshape(-1, 3)
    N = np.empty(len(me.vertices) * 3)
    me.vertices.foreach_get('normal', N)
    N = N.reshape(-1, 3)
    names = {g.index: g.name for g in ob.vertex_groups}
    arm, head, tot = np.zeros(len(V)), np.zeros(len(V)), np.zeros(len(V))
    for v in me.vertices:
        if not 0.98 < v.co.z < 1.28:
            continue
        for g in v.groups:
            n = names[g.group]
            if not any(n.endswith(s_) for s_ in SEGMENTS):
                continue
            tot[v.index] += g.weight
            if any(k in n for k in ('upper_arm', 'forearm', 'hand')):
                arm[v.index] += g.weight
            if n in ('head', 'neck'):
                head[v.index] += g.weight
    keep = (V[:, 2] > 0.98) & (V[:, 2] < 1.28) & (tot > 0) & (arm / np.maximum(tot, 1e-9) < 0.3) \
        & (head / np.maximum(tot, 1e-9) < 0.3)
    save = dict(points=V[keep].astype(np.float32), normals=N[keep].astype(np.float32))
    for side in 'LR':
        g = ob.vertex_groups[f'{side}_hand'].index
        idx = [v.index for v in me.vertices if any(e.group == g and e.weight > 0.5 for e in v.groups)]
        save[side] = V[idx].astype(np.float32)
    np.savez_compressed(out, **save)
    print('[cloth-body] exported', int(keep.sum()), 'bodice points and', len(save['L']), '+', len(save['R']), 'hand points')


if __name__ == '__main__':
    main()
