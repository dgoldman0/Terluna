"""Numbers to read a cloth run by before anyone looks at a picture of it.

    python -m humanities.dance.garment.review CLOTH_DIR MOTION.npz [--skin SETUP.npz] [--out review.json]

CLOTH_DIR holds one costume's files as costume.py writes them. For every recorded frame this measures what the first
runs of the veil gown showed only in stills, after the run was paid for:

    winding     for each veil, how many turns its cloth has wound round the dancer: the veil's middle line is followed
                from its seam to its end, and the turns are the range of its bearing about the vertical through her
                pelvis, unwrapped along the line. A veil streaming behind her reads well under half a turn; the first
                cut's 3 m tails read over a turn where the stills showed her wrapped.
    close       the share of each veil's cloth within 0.35 m of that vertical: cloth lying on her, not flying
    reach       the mean distance of each veil's cloth from that vertical, m: how far out the veil stands
    at head     the share of all the cloth within 0.15 m of her head's centre: cloth over her face or head
    on floor    the share of the cloth within 2 cm of the floor
    lifted      the share of the skirts' cloth above the waist
    in skin     with --skin (the rendered skin's distance grids, visualization/dance/hair_setup.py): the share of the
                cloth more than 2 mm inside the skin, and the deepest point, over the segments that file covers
    stretch     the solver's own strain log (the 99th percentile and the worst stretch at each second)

It prints a line per second and the worst of each, and writes everything as JSON. The measures are simple on purpose:
each is a number a picture can be checked against, and none replaces looking.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from .body import qrot_np

CLOSE_M, HEAD_M, FLOOR_M, INSIDE_M = 0.35, 0.15, 0.02, 0.002
HEAD_CENTRE = np.array([0.02, 0.0, 0.055])        # the head's centre from its segment origin, in the head's frame


def load_run(cloth_dir):
    """The run's pieces: (name, verts (N, V, 3), uv (V, 2), meta) for each main file, and the frame times."""
    pieces, times = [], None
    for f in sorted(Path(cloth_dir).glob('*.npz')):
        if f.stem.endswith('_binding'):
            continue
        with np.load(f, allow_pickle=False) as z:
            meta = json.loads(str(z['meta']))
            pieces.append((meta['garment'], z['verts'].astype(np.float32), z['uv'].astype(np.float32), meta))
            times = z['time'].astype(float)
    if not pieces:
        raise SystemExit(f'no cloth files in {cloth_dir}')
    return pieces, times


def poses_at(motion, times):
    """Segment positions and quaternions at the cloth's frame times (nearest motion frame), and the segments' names."""
    fps = float(motion['fps'])
    k = np.clip(np.round(times * fps).astype(int), 0, len(motion['seg_pos']) - 1)
    return motion['seg_pos'][k].astype(float), motion['seg_quat'][k].astype(float), [str(s) for s in motion['segments']]


def veil_lines(uv, n_host, depth=(0.15, 0.45), step=0.05):
    """A veil's middle line: its host vertices (the first n_host; a flounce's come after) between two depths below the
    top edge, in bins along the edge. Returns each bin's vertex indices, from the seam outward."""
    x, d = uv[:n_host, 0], -uv[:n_host, 1]
    if d.max() <= 0:                                   # a pattern whose depth runs the other way (the strip veils)
        d = uv[:n_host, 1]
    pick = np.where((d > depth[0]) & (d < depth[1]))[0]
    edges = np.arange(x.min(), x.max() + step, step)
    which = np.digitize(x[pick], edges)
    return [pick[which == b] for b in range(1, len(edges)) if (which == b).sum() >= 3]


def winding(points, centre):
    """Turns of a line of points (K, 3) round the vertical through `centre`: the range of its unwrapped bearing."""
    th = np.unwrap(np.arctan2(points[:, 1] - centre[1], points[:, 0] - centre[0]))
    return float(np.ptp(th) / (2 * np.pi))


def veil_sides(meta, n_vertices):
    """(start, host count, end) for each side of a pair of veils, from the file's garment parameters."""
    sides, start = [], 0
    # a file without its parts (the first cut's) holds a left and a right veil of equal size and no flounce
    for part in meta.get('garment_params', {}).get('parts') or [dict(vertices=n_vertices // 2)] * 2:
        n = int(part.get('vertices', n_vertices - start))
        fl = int((part.get('flounce') or {}).get('vertices', 0))
        sides.append((start, n - fl, start + n))
        start += n
    return sides


def skin_depth(X, pos, quat, names, skin):
    """Each cloth point's distance from the rendered skin (negative inside), the least over the segments the file
    covers: trilinear in each segment's grid, in that segment's frame."""
    from scipy.ndimage import map_coordinates
    origin = {str(n): o for n, o in zip(skin['segments'], skin['segment_origin'].astype(float))}
    best = np.full(len(X), 9.0)
    for key in skin.files:
        if not key.startswith('sdf_') or key.endswith(('_origin', '_h')):
            continue
        seg = key[4:]
        k = names.index(seg)
        conj = quat[k] * np.array([1.0, -1.0, -1.0, -1.0])
        local = qrot_np(conj[None], X - pos[k]) + origin[seg]
        g, o, h = skin[key][0].astype(float), skin[key + '_origin'].astype(float), float(skin[key + '_h'])
        c = ((local - o) / h).T
        inside = ((c >= 0) & (c <= np.array(g.shape)[:, None] - 1)).all(0)
        d = np.full(len(X), 9.0)
        d[inside] = map_coordinates(g, c[:, inside], order=1)
        best = np.minimum(best, d)
    return best


def review(cloth_dir, motion_path, skin_path=None):
    pieces, times = load_run(cloth_dir)
    motion = np.load(motion_path, allow_pickle=True)
    pos, quat, names = poses_at(motion, times)
    pel, head = names.index('pelvis'), names.index('head')
    waist_z = pos[:, names.index('abdomen'), 2] + 0.02
    skin = np.load(skin_path, allow_pickle=True) if skin_path else None
    all_v = np.concatenate([v for _, v, _, _ in pieces], axis=1)
    n_all = all_v.shape[1]
    head_c = pos[:, head] + qrot_np(quat[:, head], np.broadcast_to(HEAD_CENTRE, (len(times), 3)))
    frames = dict(time=times.tolist(),
                  at_head=(np.linalg.norm(all_v - head_c[:, None], axis=2) < HEAD_M).mean(1).tolist(),
                  on_floor=(all_v[..., 2] < FLOOR_M).mean(1).tolist())
    skirts = [v for name, v, _, _ in pieces if 'skirt' in name]
    if skirts:
        sk = np.concatenate(skirts, axis=1)
        frames['lifted'] = (sk[..., 2] > waist_z[:, None]).mean(1).tolist()
    veils = {}
    for name, v, uv, meta in pieces:
        if 'veil' not in name:
            continue
        for side, (a, n_host, b) in zip('LR', veil_sides(meta, v.shape[1])):
            bins = veil_lines(uv[a:b], n_host)
            turns, close, reach = [], [], []
            for f in range(len(times)):
                line = np.array([v[f, a + idx].mean(0) for idx in bins])
                turns.append(winding(line, pos[f, pel]))
                far = np.hypot(*(v[f, a:b, :2] - pos[f, pel, :2]).T)
                close.append(float((far < CLOSE_M).mean()))
                reach.append(float(far.mean()))
            veils[f'{name}_{side}'] = dict(winding_turns=turns, close=close, reach_m=reach)
    frames['veils'] = veils
    if skin is not None:
        share, deepest = [], []
        for f in range(len(times)):
            d = skin_depth(all_v[f].astype(float), pos[f], quat[f], names, skin)
            share.append(float((d < -INSIDE_M).mean()))
            deepest.append(float(-d.min()))
        frames['in_skin'] = share
        frames['in_skin_deepest_m'] = deepest
    meta0 = pieces[0][3]
    out = dict(schema='terluna.humanities.dance-cloth-review/1', cloth=str(cloth_dir), motion=str(motion_path),
               costume=meta0.get('costume'), vertices=int(n_all), pieces=[p[0] for p in pieces], frames=frames,
               stretch_log=meta0.get('log', []),
               worst=dict(at_head=max(frames['at_head']), on_floor=max(frames['on_floor']),
                          lifted=max(frames.get('lifted', [0.0])),
                          winding_turns={k: max(v['winding_turns']) for k, v in veils.items()},
                          close={k: max(v['close']) for k, v in veils.items()},
                          in_skin=max(frames['in_skin']) if skin is not None else None,
                          p99_stretch=max((r['p99_stretch'] for r in meta0.get('log', []) if r['t'] >= 0), default=None)))
    return out


def report(r, every=1.0):
    t = np.array(r['frames']['time'])
    veils = r['frames']['veils']
    cols = ['t', 'at head', 'on floor'] + (['lifted'] if 'lifted' in r['frames'] else []) \
        + [f'{k[-1]} turns' for k in veils] + [f'{k[-1]} close' for k in veils] + (['in skin'] if 'in_skin' in r['frames'] else [])
    lines = ['  '.join(f'{c:>9s}' for c in cols)]
    for sec in np.arange(0.0, t[-1] + 1e-6, every):
        f = int(np.argmin(np.abs(t - sec)))
        row = [f'{t[f]:9.1f}', f"{100 * r['frames']['at_head'][f]:8.1f}%", f"{100 * r['frames']['on_floor'][f]:8.1f}%"]
        if 'lifted' in r['frames']:
            row.append(f"{100 * r['frames']['lifted'][f]:8.1f}%")
        row += [f"{v['winding_turns'][f]:9.2f}" for v in veils.values()]
        row += [f"{100 * v['close'][f]:8.1f}%" for v in veils.values()]
        if 'in_skin' in r['frames']:
            row.append(f"{100 * r['frames']['in_skin'][f]:8.2f}%")
        lines.append('  '.join(row))
    w = r['worst']
    lines.append('worst: at head %.1f%%, on floor %.1f%%, lifted %.1f%%, winding %s turns, stretch p99 %s' % (
        100 * w['at_head'], 100 * w['on_floor'], 100 * w['lifted'],
        ', '.join('%s %.2f' % (k[-1], v) for k, v in w['winding_turns'].items()),
        'n/a' if w['p99_stretch'] is None else '%.1f%%' % (100 * w['p99_stretch'])))
    return '\n'.join(lines)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('cloth_dir')
    ap.add_argument('motion')
    ap.add_argument('--skin', default=None)
    ap.add_argument('--out', default=None)
    a = ap.parse_args(argv)
    r = review(a.cloth_dir, a.motion, a.skin)
    print(report(r))
    out = Path(a.out) if a.out else Path(a.cloth_dir) / 'review.json'
    out.write_text(json.dumps(r))
    print('wrote', out)


if __name__ == '__main__':
    main()
