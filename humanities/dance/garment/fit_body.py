"""Fit the cloth's body to the rendered dancer where her dress form is not close enough.

    python -m humanities.dance.garment.fit_body FORM.json SKIN.npz OUT_DIR

FORM.json is the dress form measured on the rendered dancer (visualization/dance/dress_form.py) and SKIN.npz her rest
skin over the bodice and on the hands (visualization/dance/export_cloth_body.py). Written to OUT_DIR, as a costume
file's 'body' reads them (costume.py):

    dress_form.json      the form with body.json's slim clavicle capsules in place of its measured clavicle pieces,
                         which reach the shoulder's full width and swing into the neck when an arm rises
    bodice_spheres.json  spheres where the form lies inside the skin over the bodice, so that cloth resting on the
                         body stays outside the bodice's lining
    hand_pieces.json     pieces that enclose each hand in its shape, in place of the form's hand capsules

Bodice spheres. The lining stands 3.2 mm off the rest skin and cloth rides 4 mm off the body's pieces; with 2 mm asked
for, taut cloth still sank to the skin at a breast's apex, so wherever the form's surface is less than 5 mm outside
the skin a sphere of 5 cm radius is added whose surface passes 8 mm outside the skin there, which covers the skin
about 1.7 cm round it. They are chosen greedily, the worst point first, until every skin point is covered; a sphere
whose surface only just cleared the skin covered 5 mm round it and the bodice took 800 of them. Each follows the
thorax above 1.10 m and the abdomen below.

Hand pieces. The form keeps body.json's hand capsules, which are shorter and narrower than the rendered hands. Each
hand gets three rows of tapered pieces side by side along its length, from the wrist to the fingertips: at four
stations along the hand's long axis the pieces' radius is the skin's half-thickness there (its 98th percentile) plus
3 mm, and the outer rows stand to each side as far as the skin's half-width less that radius, so together they make a
flat rounded slab the shape of the hand.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

from humanities.dance.motion_io import body_spec

NEED, RADIUS, PROUD = 0.005, 0.050, 0.003


def slim_clavicles(form):
    spec = {s['name']: s for s in body_spec()['segments']}
    slim = [dict(segment=name, a=c['a'], b=c['b'], ra=c['radius'], rb=c['radius'])
            for name in ('L_clavicle', 'R_clavicle') for c in spec[name]['capsules']]
    return dict(form, pieces=[p for p in form['pieces'] if 'clavicle' not in p['segment']] + slim)


def _outside(Q, A, B, ra, rb):
    """Signed distance of points to the union of tapered pieces (negative inside)."""
    ab = B - A
    t = np.clip(((Q[:, None] - A[None]) * ab[None]).sum(2) / np.maximum((ab * ab).sum(1), 1e-12)[None], 0.0, 1.0)
    d = np.linalg.norm(Q[:, None] - (A[None] + t[..., None] * ab[None]), axis=2) - (ra[None] + t * (rb - ra)[None])
    return d.min(1)


def bodice_spheres(points, normals, form, log=print):
    origin = {s['name']: np.array(s['origin'], float) for s in body_spec()['segments']}
    P, Nn = np.asarray(points, float), np.asarray(normals, float)
    pieces = [p for p in form['pieces'] if not any(k in p['segment'] for k in ('upper_arm', 'forearm', 'hand'))]
    A = np.array([origin[p['segment']] + np.array(p['a'], float) for p in pieces])
    B = np.array([origin[p['segment']] + np.array(p['b'], float) for p in pieces])
    ra, rb = np.array([p['ra'] for p in pieces]), np.array([p['rb'] for p in pieces])
    d0 = _outside(P, A, B, ra, rb)
    log('bodice: %d skin points; %.1f%% lie outside the form, by up to %.1f mm' % (len(P), 100 * (d0 > 0).mean(), 1e3 * d0.max()))
    spheres, cover = [], d0.copy()
    while (cover > -NEED + 1e-4).any() and len(spheres) <= 2000:
        k = int(np.argmax(cover))
        c = P[k] + Nn[k] * (NEED + PROUD - RADIUS)
        spheres.append((c, 'thorax' if P[k, 2] > 1.10 else 'abdomen'))
        cover = np.minimum(cover, np.linalg.norm(P - c, axis=1) - RADIUS)
    log('bodice: %d spheres added; %d skin points still short' % (len(spheres), int((cover > -NEED + 1e-4).sum())))
    return dict(what='spheres added to the dress form over the bodice (fit_body.py)', need_m=NEED, radius_m=RADIUS,
                pieces=[dict(segment=s, a=[float(v) for v in c - origin[s] - [0, 0, 1e-4]],
                             b=[float(v) for v in c - origin[s] + [0, 0, 1e-4]], ra=RADIUS, rb=RADIUS) for c, s in spheres])


def hand_pieces(left, right, log=print):
    origin = {s['name']: np.array(s['origin'], float) for s in body_spec()['segments']}
    pieces = []
    for side, P in (('L', np.asarray(left, float)), ('R', np.asarray(right, float))):
        seg = f'{side}_hand'
        c = P.mean(0)
        _, _, Vt = np.linalg.svd(P - c, full_matrices=False)
        a, w, n = Vt[0], Vt[1], Vt[2]                     # along the hand, across it, through it
        if (c - origin[seg]) @ a < 0:
            a = -a
        s = (P - c) @ a
        stations = np.linspace(s.min() + 0.004, s.max() - 0.004, 4)
        half = 0.5 * (stations[1] - stations[0])
        rad, wide, mid = [], [], []
        for st in stations:
            q = P[np.abs(s - st) < half] - c
            centre_w, centre_n = np.median(q @ w), np.median(q @ n)
            r = np.percentile(np.abs(q @ n - centre_n), 98) + 0.003
            rad.append(r)
            wide.append(max(np.percentile(np.abs(q @ w - centre_w), 98) + 0.003 - r, 0.0))
            mid.append(c + st * a + centre_w * w + centre_n * n)
        for k in range(3):
            for lat in (-1.0, 0.0, 1.0):
                A, B = mid[k] + lat * wide[k] * w, mid[k + 1] + lat * wide[k + 1] * w
                pieces.append(dict(segment=seg, a=[float(v) for v in A - origin[seg]], b=[float(v) for v in B - origin[seg]],
                                   ra=float(rad[k]), rb=float(rad[k + 1])))
        log('%s: length %.3f m; radius %s mm; rows %s mm to each side' % (
            seg, s.max() - s.min(), ', '.join('%.0f' % (1e3 * r) for r in rad), ', '.join('%.0f' % (1e3 * x) for x in wide)))
    return dict(what='hand pieces fitted to the rendered hands (fit_body.py)', pieces=pieces)


def main(argv=None):
    form_path, skin_path, out = (argv or sys.argv[1:])[:3]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    form = slim_clavicles(json.loads(Path(form_path).read_text()))
    z = np.load(skin_path)
    (out / 'dress_form.json').write_text(json.dumps(form))
    (out / 'bodice_spheres.json').write_text(json.dumps(bodice_spheres(z['points'], z['normals'], form)))
    (out / 'hand_pieces.json').write_text(json.dumps(hand_pieces(z['L'], z['R'])))


if __name__ == '__main__':
    main()
