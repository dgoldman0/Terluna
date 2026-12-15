"""A rough playback of a cloth run, drawn without Blender and without the graphics card.

    python visualization/dance/playblast.py CLOTH_DIR MOTION.npz OUT_STEM [--hair HAIR.npz] [--review REVIEW.json]
           [--views 119:5.5,209:5.5] [--aim 0.3] [--moments 0,1,2] [--t0 S] [--t1 S] [--tile 640x360]
           [--workers 4] [--costume COSTUME.json] [--no-clip]

A studio looks at a rough playback of a simulation before it lights and renders anything. This draws one: the cloth
(CLOTH_DIR holds one costume's files as humanities/dance/garment/costume.py writes them), the body the cloth collided
with (the costume's dress form, so what is drawn is what the cloth felt), the simulated hair's strands if given, and a
floor grid, from two bearings side by side. It writes

    OUT_STEM_sheet.png   moments of the run (every second by default), one row for each view
    OUT_STEM_pageN.png   the same moments from the first view, cut to the dancer, twelve to a page of 1,600 pixels:
                         pictures an agent can read whole
    OUT_STEM.mp4         the whole run at the cloth's frame rate, with the time and, given the run's review
                         (humanities/dance/garment/review.py), each frame's numbers written on it

Every surface is drawn as shaded points through a depth buffer: each cloth triangle is sampled densely enough to
close at the view's distance, each piece in its own colour with its free edges and bindings in gold, and everything
is opaque, so a sheer veil hides what is behind it. The camera is the renderer's (a 50 mm lens that follows the
smoothed centre of mass at a fixed bearing), so a view here frames what the same bearing and distance frame in a
render. It is a drawing to judge shape, timing and collisions by; colour, sheerness, light and the dancer's own skin
are the renderer's. A 10 s run of 60,000 vertices takes a few minutes on four processor threads.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
from multiprocessing import get_context
from pathlib import Path

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')            # the frames are drawn by a pool of processes, one thread each

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

HALF_VFOV = math.atan(10.125 / 50.0)          # the renderer's camera: a 50 mm lens on the 16:9 crop of a 36 mm sensor
GOLD = (0.86, 0.66, 0.26)
SKIN = (0.55, 0.40, 0.32)
HAIR = (0.13, 0.09, 0.08)
FLOOR = (0.20, 0.20, 0.24)
SKY_TOP, SKY_LOW = (0.07, 0.07, 0.10), (0.15, 0.14, 0.17)
EDGE_M = 0.010                                # cloth within this distance of a free edge is drawn gold
DEPTH_BITS, INDEX_BITS = 20, 24


def gauss_smooth(x, dt, sigma_s):
    from scipy.ndimage import gaussian_filter1d
    return gaussian_filter1d(np.asarray(x, float), max(sigma_s / dt, 1e-6), axis=0, mode='nearest')


def qrot(q, v):
    """Rotate vectors v (N, 3) by unit quaternions q (N, 4), scalar first."""
    w, u = q[:, :1], q[:, 1:]
    t = 2.0 * np.cross(u, v)
    return v + w * t + np.cross(u, t)


class Camera:
    """A pinhole camera at `eye` looking at `target`, world z up, drawing w x h pixels."""

    def __init__(self, eye, target, w, h):
        f = np.asarray(target, float) - np.asarray(eye, float)
        self.dist = float(np.linalg.norm(f))
        f /= self.dist
        r = np.cross(f, [0.0, 0.0, 1.0])
        r /= np.linalg.norm(r)
        self.eye, self.R = np.asarray(eye, float), np.stack([r, np.cross(r, f), f])
        self.w, self.h, self.focal = int(w), int(h), 0.5 * h / math.tan(HALF_VFOV)

    def project(self, X):
        c = (X - self.eye) @ self.R.T
        z = np.maximum(c[:, 2], 1e-6)
        return 0.5 * self.w + self.focal * c[:, 0] / z, 0.5 * self.h - self.focal * c[:, 1] / z, c[:, 2]

    def light(self):
        """The direction toward the light: over the camera's left shoulder."""
        d = -self.R[2] + 0.6 * self.R[1] - 0.5 * self.R[0]
        return d / np.linalg.norm(d)


def rasterise(layers, cam, background):
    """Draw layers of points through a depth buffer. Each layer is (X (N, 3), rgb (N, 3) uint8, splat): a point covers
    splat x splat pixels. For every pixel the nearest point's colour is kept: pixel, depth and point number are packed
    into one integer and sorted, and the first of each pixel's run is its nearest."""
    w, h = cam.w, cam.h
    near, far = max(cam.dist - 6.0, 0.2), cam.dist + 8.0
    keys, base = [], 0
    for X, rgb, splat in layers:
        x, y, z = cam.project(X)
        ok = (z > near) & (z < far)
        xi, yi = np.floor(x).astype(np.int64), np.floor(y).astype(np.int64)
        zq = (np.clip((z - near) / (far - near), 0.0, 1.0) * (2 ** DEPTH_BITS - 1)).astype(np.int64)
        tail = (zq << INDEX_BITS) | (base + np.arange(len(X), dtype=np.int64))
        for dx in range(splat):
            for dy in range(splat):
                px, py = xi + dx, yi + dy
                m = ok & (px >= 0) & (px < w) & (py >= 0) & (py < h)
                keys.append(((py[m] * w + px[m]) << (DEPTH_BITS + INDEX_BITS)) | tail[m])
        base += len(X)
    assert base < 2 ** INDEX_BITS, 'too many points for one picture'
    img = background.reshape(-1, 3).copy()
    k = np.sort(np.concatenate(keys)) if keys else np.zeros(0, np.int64)
    if len(k):
        pix = k >> (DEPTH_BITS + INDEX_BITS)
        first = np.r_[True, pix[1:] != pix[:-1]]
        img[pix[first]] = np.concatenate([c for _, c, _ in layers])[k[first] & (2 ** INDEX_BITS - 1)]
    return img.reshape(h, w, 3)


def bary_samples(n):
    """The centroids of the n x n small triangles a triangle splits into, as barycentric weights (n * n, 3)."""
    w = []
    for i in range(n):
        for j in range(n - i):
            w.append(((i + 1 / 3) / n, (j + 1 / 3) / n))
            if j < n - i - 1:
                w.append(((i + 2 / 3) / n, (j + 2 / 3) / n))
    w = np.array(w)
    return np.c_[1.0 - w.sum(1), w]


def sphere_dirs(m):
    k = np.arange(m) + 0.5
    z = 1.0 - 2.0 * k / m
    r = np.sqrt(np.maximum(1.0 - z * z, 0.0))
    ph = k * math.pi * (3.0 - math.sqrt(5.0))
    return np.c_[r * np.cos(ph), r * np.sin(ph), z]


def capsule_points(a, b, ra, rb, spacing):
    """Points on a tapered capsule's surface (a sphere where a and b meet), about `spacing` apart, with their outward
    directions. Points inside a neighbouring piece are drawn and hidden by the depth buffer."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = b - a
    L = float(np.linalg.norm(d))
    pts, nrm = [], []
    if L > 1e-9:
        e = d / L
        u = np.cross(e, [1.0, 0.0, 0.0])
        if np.linalg.norm(u) < 0.3:
            u = np.cross(e, [0.0, 1.0, 0.0])
        u /= np.linalg.norm(u)
        v = np.cross(e, u)
        for k, t in enumerate(np.linspace(0.0, 1.0, max(2, int(L / spacing) + 1))):
            r = ra + t * (rb - ra)
            m = max(6, int(2 * math.pi * r / spacing))
            ang = 2 * math.pi * (np.arange(m) + 0.5 * (k % 2)) / m
            n = np.cos(ang)[:, None] * u + np.sin(ang)[:, None] * v
            pts.append(a + t * d + r * n)
            nrm.append(n)
    for c, r in ((a, ra), (b, rb)):
        n = sphere_dirs(max(12, int(4 * math.pi * r * r / spacing ** 2)))
        pts.append(c + r * n)
        nrm.append(n)
    return np.concatenate(pts), np.concatenate(nrm)


def shade(rgb, lit):
    """Display colour (uint8) of a surface colour under `lit` (0 to 1): dark colours are lifted so that a deep wine
    still shows its folds."""
    c = np.asarray(rgb, float) ** 0.7
    return (255.0 * np.clip(c * (0.30 + 0.75 * lit[:, None]), 0.0, 1.0)).astype(np.uint8)


def load_cloth(cloth_dir):
    """The run's files as drawing pieces, and the frame times. A binding's file shares its piece's vertices."""
    pieces, times = [], None
    for f in sorted(Path(cloth_dir).glob('*.npz')):
        with np.load(f, allow_pickle=False) as z:
            meta = json.loads(str(z['meta']))
            look = meta.get('render', {})
            gold = f.stem.endswith('_binding') or look.get('look') == 'cord'
            verts = pieces[-1]['verts'] if f.stem.endswith('_binding') and pieces else z['verts'].astype(np.float32)
            pieces.append(dict(name=meta.get('garment', f.stem), faces=z['faces'].astype(np.int64), verts=verts,
                               edge=None if gold or 'edge' not in z.files else z['edge'].astype(np.float32),
                               color=GOLD if gold else tuple(look.get('color', (0.5, 0.5, 0.5))), meta=meta))
            times = z['time'].astype(float)
    if not pieces:
        raise SystemExit(f'no cloth files in {cloth_dir}')
    return pieces, times


def cloth_body(meta, costume_path=None):
    """The body the cloth collided with, from the costume file the run names; body.json's capsules if none is found."""
    from humanities.dance.garment.body import Body
    from humanities.dance.garment.costume import load, make_body
    path = costume_path or (meta.get('costume') or {}).get('file')
    for p in ([Path(path), ROOT / path] if path else []):
        if p.exists():
            return make_body(load(p)['body'], p.parent)[0]
    return Body()


class Scene:
    """Everything a frame is drawn from, prepared once for a set of views."""

    def __init__(self, cloth_dir, motion_path, hair_path=None, costume_path=None, views=((30.0, 5.5), (120.0, 5.5)),
                 aim=0.06, height=1.1, tile=(640, 360)):
        self.pieces, self.times = load_cloth(cloth_dir)
        M = np.load(motion_path, allow_pickle=True)
        fps = float(M['fps'])
        k = np.clip(np.round(self.times * fps).astype(int), 0, len(M['seg_pos']) - 1)
        self.pos, self.quat = M['seg_pos'][k].astype(float), M['seg_quat'][k].astype(float)
        names = [str(s) for s in M['segments']]
        self.views, self.aim, self.height, self.tile = [tuple(map(float, v)) for v in views], aim, height, tile
        # the renderer's follow camera: the centre of mass smoothed across the floor (0.8 s) and in height (0.35 s)
        t_all = M['time'].astype(float)
        dt = t_all[1] - t_all[0] if len(t_all) > 1 else 1.0 / fps
        com = M['com'].astype(float) if 'com' in M.files else M['seg_pos'][:, names.index('pelvis')].astype(float)
        self.cam_xy, zs = gauss_smooth(com[:, :2], dt, 0.8)[k], gauss_smooth(com[:, 2], dt, 0.35)[k]
        self.cam_z, self.cam_zref = zs, float(np.median(com[:, 2]))
        px_per_m = [0.5 * tile[1] / math.tan(HALF_VFOV) / d for _, d in self.views]
        fine = max(px_per_m)
        # cloth: each triangle sampled so that neighbouring samples are about 1.3 pixels apart in the nearest view
        for p in self.pieces:
            V0, F = p['verts'][0], p['faces']
            edge = float(np.median(np.linalg.norm(V0[F[:, 1]] - V0[F[:, 0]], axis=1))) if len(F) else 0.01
            p['W'] = bary_samples(int(np.clip(math.ceil(edge * fine / 1.3), 1, 10)))
            p['gold'] = None if p['edge'] is None else (np.einsum('sk,tk->ts', p['W'], p['edge'][F]) < EDGE_M).ravel()
        # the cloth's body, as points in each segment's frame
        body = cloth_body(self.pieces[0]['meta'], costume_path)
        order = [names.index(n) for n in body.names]
        self.pos, self.quat = self.pos[:, order], self.quat[:, order]
        seg, loc, nrm = [], [], []
        for s, a, b, ra, rb in zip(body.cap_seg, body.cap_a, body.cap_b, body.cap_r, body.cap_rb):
            P, N = capsule_points(a, b, float(ra), float(rb), 1.3 / fine)
            seg.append(np.full(len(P), s))
            loc.append(P)
            nrm.append(N)
        self.b_seg, self.b_loc, self.b_nrm = np.concatenate(seg), np.concatenate(loc), np.concatenate(nrm)
        # hair: every strand's points, with points added between them where a segment spans more than 1.5 pixels
        self.hair = None
        if hair_path:
            H = np.load(hair_path, allow_pickle=False)
            self.hair = (H['guides'], H['head_pos'].astype(float), H['time'].astype(float))
            seg_m = float(np.median(np.linalg.norm(np.diff(H['guides'][0, :50].astype(float), axis=1), axis=2)))
            self.hair_sub = int(np.clip(math.ceil(seg_m * fine / 1.5), 1, 6))
            rng = np.random.default_rng(1)
            tone = np.repeat(rng.uniform(0.6, 1.5, H['guides'].shape[1]), (H['guides'].shape[2] - 1) * self.hair_sub)
            self.hair_rgb = (255.0 * np.clip(np.asarray(HAIR) ** 0.7 * tone[:, None], 0, 1)).astype(np.uint8)
        # the floor's grid, a line every half metre, and the background
        g = np.arange(-6.0, 6.0001, 0.5)
        s = np.arange(-6.0, 6.0, 0.8 / fine)
        self.floor = np.concatenate([np.c_[np.repeat(g, len(s)), np.tile(s, len(g)), np.zeros(len(g) * len(s))],
                                     np.c_[np.tile(s, len(g)), np.repeat(g, len(s)), np.zeros(len(g) * len(s))]])
        ramp = np.linspace(0.0, 1.0, tile[1])[:, None, None]
        sky = (1 - ramp) * np.asarray(SKY_TOP) + ramp * np.asarray(SKY_LOW)
        self.background = np.broadcast_to((255 * sky).astype(np.uint8), (tile[1], tile[0], 3)).copy()

    def camera(self, f, view):
        az, dist = math.radians(view[0]), view[1]
        xy, z = self.cam_xy[f], self.cam_z[f]
        eye = (xy[0] + dist * math.cos(az), xy[1] + dist * math.sin(az),
               self.height + self.aim - 0.06 + 0.8 * (z - self.cam_zref))
        return Camera(eye, (xy[0], xy[1], z + self.aim), *self.tile)

    def frame(self, f):
        """Frame f from every view, side by side (h, w * views, 3) uint8."""
        cloth = []
        for p in self.pieces:
            T = p['verts'][f][p['faces']].astype(float)
            n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
            n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12)
            cloth.append((np.einsum('sk,tkc->tsc', p['W'], T).reshape(-1, 3), np.repeat(n, len(p['W']), axis=0), p))
        bx = self.pos[f][self.b_seg] + qrot(self.quat[f][self.b_seg], self.b_loc)
        bn = qrot(self.quat[f][self.b_seg], self.b_nrm)
        hx = None
        if self.hair is not None:
            G, head, th = self.hair
            k = int(np.argmin(np.abs(th - self.times[f])))
            g = G[k].astype(np.float32) + head[k].astype(np.float32)
            a = (np.arange(self.hair_sub) / self.hair_sub)[None, None, :, None]
            hx = (g[:, :-1, None] * (1 - a) + g[:, 1:, None] * a).reshape(-1, 3).astype(float)
        tiles = []
        for view in self.views:
            cam = self.camera(f, view)
            L = cam.light()
            floor = self.floor + np.r_[np.round(self.cam_xy[f] * 2) / 2, 0.0]
            layers = [(floor, np.broadcast_to((255 * np.asarray(FLOOR)).astype(np.uint8), floor.shape), 1),
                      (bx, shade(SKIN, np.clip(bn @ L, 0.0, 1.0)), 2)]
            for X, n, p in cloth:
                rgb = shade(p['color'], np.abs(n @ L))
                if p['gold'] is not None:
                    rgb[p['gold']] = shade(GOLD, np.abs(n @ L)[p['gold']])
                layers.append((X, rgb, 2))
            if hx is not None:
                layers.append((hx, self.hair_rgb, 1))
            tiles.append(rasterise(layers, cam, self.background))
        return np.concatenate(tiles, axis=1)


def label(img, lines):
    from PIL import Image, ImageDraw
    im = Image.fromarray(img)
    d = ImageDraw.Draw(im)
    for i, s in enumerate(lines):
        d.text((6, 4 + 12 * i), s, fill=(235, 235, 235))
    return np.asarray(im)


def review_lines(review):
    """For each frame of a review (review.py), its numbers as one line of text."""
    if not review:
        return None
    fr = review['frames']
    out = []
    for i in range(len(fr['time'])):
        s = ['winding ' + ' '.join(f"{k[-1]} {v['winding_turns'][i]:.2f}" for k, v in fr['veils'].items())] \
            if fr.get('veils') else []
        s.append(f"at head {100 * fr['at_head'][i]:.1f}%")
        if 'in_skin' in fr:
            s.append(f"in skin {100 * fr['in_skin'][i]:.2f}%")
        out.append('   '.join(s))
    return out


def encoder():
    """An ffmpeg to encode with: TERLUNA_FFMPEG, the one on the path, or imageio-ffmpeg's."""
    exe = os.environ.get('TERLUNA_FFMPEG') or shutil.which('ffmpeg')
    if not exe:
        try:
            import imageio_ffmpeg
            exe = imageio_ffmpeg.get_ffmpeg_exe()
        except ImportError:
            exe = None
    return exe


class Video:
    """An H.264 MP4 written frame by frame through ffmpeg; MPEG-4 through OpenCV where there is no ffmpeg."""

    def __init__(self, path, w, h, fps):
        self.proc = self.cv = None
        exe = encoder()
        if exe:
            self.proc = subprocess.Popen(
                [exe, '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', f'{w}x{h}', '-r', f'{fps:g}',
                 '-i', '-', '-an', '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '20', '-movflags', '+faststart',
                 str(path)], stdin=subprocess.PIPE)
        else:
            import cv2
            self.cv = cv2.VideoWriter(str(path), cv2.VideoWriter_fourcc(*'mp4v'), fps, (w, h))

    def write(self, img):
        if self.proc:
            self.proc.stdin.write(np.ascontiguousarray(img).tobytes())
        else:
            self.cv.write(np.ascontiguousarray(img[:, :, ::-1]))

    def close(self):
        if self.proc:
            self.proc.stdin.close()
            if self.proc.wait():
                raise RuntimeError('ffmpeg failed')
        else:
            self.cv.release()


_SCENE = None


def _frame(f):
    return _SCENE.frame(f)


PAGE_WIDTH = 1600            # pixels across a page of moments
PAGE_KEEP = 0.62             # the share of a view's width a page keeps, centred on the dancer


def playblast(cloth_dir, motion_path, out_stem, hair_path=None, review_path=None, costume_path=None,
              views=((30.0, 5.5), (120.0, 5.5)), aim=0.06, moments=None, t0=None, t1=None, tile=(640, 360), workers=4,
              clip=True, pages=(6, 2)):
    """Draw a run's sheet of moments, its pages (columns by rows of moments each) and its clip. Returns the files
    written."""
    global _SCENE
    _SCENE = sc = Scene(cloth_dir, motion_path, hair_path, costume_path, views, aim, tile=tile)
    t = sc.times
    lines = review_lines(json.loads(Path(review_path).read_text())) if review_path else None
    name = Path(cloth_dir).name
    heads = [f'{name}   bearing {az:g} deg, {d:g} m' for az, d in sc.views]

    def labelled(f, img):
        img = img.copy()
        for i, hd in enumerate(heads):
            img[:, i * tile[0]:(i + 1) * tile[0]] = label(img[:, i * tile[0]:(i + 1) * tile[0]],
                                                          [hd] if i else [hd, f't {t[f]:.2f} s'] + ([lines[f]] if lines else []))
        return img

    frames = [f for f in range(len(t)) if (t0 is None or t[f] >= t0 - 1e-9) and (t1 is None or t[f] <= t1 + 1e-9)]
    if moments is None:
        moments = np.arange(math.ceil(t[frames[0]]), t[frames[-1]] + 1e-6, 1.0)
    picks = [int(np.argmin(np.abs(t - m))) for m in moments]
    out_stem = Path(out_stem)
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    written = []
    pool = get_context('fork').Pool(workers) if workers > 1 else None
    run = pool.imap if pool else map
    try:
        from PIL import Image
        # the sheet: views as rows, moments as columns, each tile at half size
        tiles = list(run(_frame, picks))
        w2, h2 = tile[0] // 2, tile[1] // 2
        sheet = np.zeros((h2 * len(sc.views), w2 * len(picks), 3), np.uint8)
        for c, (f, img) in enumerate(zip(picks, tiles)):
            for r in range(len(sc.views)):
                part = Image.fromarray(img[:, r * tile[0]:(r + 1) * tile[0]]).resize((w2, h2), Image.LANCZOS)
                text = [f't {t[f]:.1f} s'] + ([lines[f].split('   ')[0]] if lines and r == 0 else [])
                sheet[r * h2:(r + 1) * h2, c * w2:(c + 1) * w2] = label(np.asarray(part), text)
        Image.fromarray(sheet).save(f'{out_stem}_sheet.png')
        written.append(Path(f'{out_stem}_sheet.png'))
        # pages: the same moments from the first view, cut to the dancer and set in rows, each page small enough to
        # be read whole by an agent (the sheet of a long run is several thousand pixels wide)
        cols, rows = pages
        cut = int(tile[0] * (1 - PAGE_KEEP) / 2)
        cw = min(PAGE_WIDTH // cols, tile[0] - 2 * cut)
        ch = int(round(tile[1] * cw / (tile[0] - 2 * cut)))
        for n in range(0, len(picks), cols * rows):
            page = np.zeros((ch * rows, cw * cols, 3), np.uint8)
            for k, (f, img) in enumerate(zip(picks[n:n + cols * rows], tiles[n:n + cols * rows])):
                part = Image.fromarray(img[:, cut:tile[0] - cut]).resize((cw, ch), Image.LANCZOS)
                text = [f't {t[f]:.1f} s'] + ([lines[f].split('   ')[0]] if lines else [])
                r, c = divmod(k, cols)
                page[r * ch:(r + 1) * ch, c * cw:(c + 1) * cw] = label(np.asarray(part), text)
            path = Path(f'{out_stem}_page{n // (cols * rows) + 1}.png')
            Image.fromarray(page).save(path)
            written.append(path)
        if clip:
            fps = 1.0 / float(np.median(np.diff(t))) if len(t) > 1 else 30.0
            w, h = tile[0] * len(sc.views), tile[1]
            vid = Video(f'{out_stem}.mp4', w - w % 2, h - h % 2, fps)
            for f, img in zip(frames, run(_frame, frames)):
                vid.write(labelled(f, img)[:h - h % 2, :w - w % 2])
            vid.close()
            written.append(Path(f'{out_stem}.mp4'))
    finally:
        if pool:
            pool.close()
            pool.join()
    return written


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('cloth_dir')
    ap.add_argument('motion')
    ap.add_argument('out_stem')
    ap.add_argument('--hair', default=None, help='simulated hair (humanities.dance.hair.run)')
    ap.add_argument('--review', default=None, help="the run's review.json, to write each frame's numbers on the clip")
    ap.add_argument('--costume', default=None, help="the costume file, if the cloth files' own record cannot be found")
    ap.add_argument('--views', default='30:5.5,120:5.5', help='bearing:distance of each view, degrees and metres')
    ap.add_argument('--aim', type=float, default=0.06, help='m above the centre of mass that the camera aims')
    ap.add_argument('--moments', default='', help="the sheet's times, s (default: every second)")
    ap.add_argument('--t0', type=float, default=None)
    ap.add_argument('--t1', type=float, default=None)
    ap.add_argument('--tile', default='640x360', help="one view's size in pixels")
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--no-clip', action='store_true')
    ap.add_argument('--pages', default='6x2', help="columns by rows of moments on each page")
    a = ap.parse_args(argv)
    views = [tuple(float(x) for x in v.split(':')) for v in a.views.split(',')]
    moments = [float(x) for x in a.moments.split(',')] if a.moments else None
    for f in playblast(a.cloth_dir, a.motion, a.out_stem, a.hair, a.review, a.costume, views, a.aim, moments, a.t0,
                       a.t1, tuple(int(x) for x in a.tile.split('x')), a.workers, not a.no_clip,
                       tuple(int(x) for x in a.pages.split('x'))):
        print('wrote', f)


if __name__ == '__main__':
    main()
