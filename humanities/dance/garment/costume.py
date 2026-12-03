"""A costume described as data, and the one runner that dresses it on a motion and simulates it.

    python -m humanities.dance.garment.costume COSTUME.json MOTION.npz OUT_DIR [--t-end T] [--record-fps 30] [--preview]
                                                [--world NAME]

A costume file (schema terluna.humanities.dance-costume/1) holds:

    name       the costume's name, used in the output files' names
    world      a name in humanities/dance/worlds.json, or a world's description inline
    body       the cloth's body: 'form' (a dress form measured on the rendered dancer), 'add' (files of further
               pieces, such as spheres fitted over the bodice) and 'replace' ({segment suffix: file}: the form's pieces
               on those segments give way to the file's, such as hands fitted to the rendered hands). A path beginning
               'repo:' is taken from the repository's root, any other from the costume file's folder.
    dressing   'stages_s': how long each dressing stage but the last runs; 'raised_hold_s', 'lower_s', 'hold_s': the
               last stage holds the arms raised, lowers them and holds the motion's first pose for these times
    pieces     the cloth, inside out. Each has a 'name', a 'kind' (KINDS: circle_skirt, bodice_overlay, cord_ends,
               strip_veils, gathered_veils) with that kind's 'params', a 'fabric' (materials.FABRICS), the dressing
               'stage' it joins at, a 'look' for the renderer, and optionally a 'flounce' ({'width', 'fullness'}) along
               its hem and 'binding_kg_m' for its bound free edges.

Dressing runs in stages because cloth must start clear of other cloth: a full-circle tier starts flat and has to fall
before the next lies over it, and veils start once the skirts hang. Stage k simulates every piece whose stage is at
most k, earlier pieces from where the stage before left them. The runner then carries the whole cloth through the
motion and writes one file per piece and one for each piece's bound edges (schema terluna.humanities.dance-garment/1,
as drive.py writes), with what the renderer draws trims from: each face corner's pattern coordinates, and each vertex's
distance from the nearest free edge, its place along that edge and the edge's length (construct.edge_fields).

--preview runs the same costume coarsely, to be looked at before the full run is paid for: every piece is cut with
cells twice as large (a quarter of the vertices) and the solver takes half as many substeps a frame. Large motions
show as they will in the full run (how the cloth trails, lifts, winds and lands); folds finer than two of its cells
do not form, so a preview says nothing about gathers or ruffles. Its files carry 'preview' in their names and meta.

This runner takes the place of the design rounds' scripts on the research drive, each of which patched the one before
(costume_design/round6 to round9); costumes/veil_gown_cut1.json describes round 9's cloth, and the same pieces,
fabrics, pins, tethers and contact groups come out of it as came out of that script.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import time
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .body import Body, MotionPose, run
from .cloth import Cloth, Settings, merged_tri_material, world as world_of
from .construct import edge_fields
from .drive import SCHEMA as OUT_SCHEMA, dressing_damping
from .garments import (BAND_CLEARANCE, Garment, bind_free_edges, bodice_overlay, combine, cord_ends, gathered_veils,
                       skirt, veil_wings, waist_tethers, with_flounce)
from .materials import FABRICS

SCHEMA = 'terluna.humanities.dance-costume/1'
ROOT = Path(__file__).resolve().parents[3]
WAIST_ZONE, SLIT_ZONE, CORD_ZONE, GATHER_ZONE = 0.035, 0.025, 0.03, 0.12   # m: cloth this near a seam joins its group


@dataclass
class Part:
    name: str
    garment: Garment
    fabric: str
    look: dict
    tethers: tuple | None
    role: str
    stage: int
    spec: dict


# ---------------------------------------------------------------------------------------------------------- tethers
def uv_tethers(G: Garment, slack=1.05):
    """Each vertex to the nearest pinned vertex of its own part in the flat pattern, at `slack` times that distance
    (for a garment combined from parts, params['offsets'])."""
    uv = G.piece.vertex_uv
    offs = G.params.get('offsets', [0, G.piece.n_vertices])
    pins = np.asarray(G.pinned)
    anchor = np.full(len(uv), -1)
    dist = np.zeros(len(uv))
    for lo, hi in zip(offs[:-1], offs[1:]):
        idx = np.arange(lo, hi)
        ring = pins[(pins >= lo) & (pins < hi)]
        d = np.linalg.norm(uv[idx, None, :] - uv[None, ring, :], axis=2)
        k = d.argmin(1)
        anchor[idx] = ring[k]
        dist[idx] = slack * d[np.arange(len(idx)), k]
    return anchor, dist


def cloth_tethers(G: Garment, slack=1.0):
    """Each vertex to the nearest pinned vertex through the cloth, at `slack` times the length of the shortest path
    to it along the mesh's edges at their rest lengths: for pieces with sewn seams, whose patterns do not lie in one
    plane. A path along edges runs a few per cent longer than the straight line it follows, which is the slack."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra
    pc = G.piece
    F, UV, V = pc.F, pc.UV, pc.n_vertices
    I = np.concatenate([F[:, 0], F[:, 1], F[:, 2]])
    J = np.concatenate([F[:, 1], F[:, 2], F[:, 0]])
    W = np.concatenate([np.linalg.norm(UV[:, b] - UV[:, a], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))])
    lo, hi = np.minimum(I, J), np.maximum(I, J)
    key, first = np.unique(lo * V + hi, return_index=True)
    g = coo_matrix((W[first], (key // V, key % V)), shape=(V, V)).tocsr()
    d, _, src = dijkstra(g, directed=False, indices=np.asarray(G.pinned), min_only=True, return_predecessors=True)
    ok = np.isfinite(d) & (src >= 0)
    return np.where(ok, src, -1), np.where(ok, slack * d, 0.0)


# ------------------------------------------------------------------------------------------------------------ kinds
def _skirt(body, p0, spec):
    p = dict(spec.get('params', {}))
    fl = spec.get('flounce')
    bound = spec.get('binding', True)
    h = p.get('h', 0.015)
    G = skirt(body, p0, cut=math.radians(p.get('cut_deg', 360.0)), length=p['length'], h=h,
              hem_weight_kg_m=p.get('hem_weight_kg_m', 0.0), band_clearance=p.get('band_clearance', BAND_CLEARANCE),
              binding=bound and not fl, slits=tuple(p.get('slits', ())), slit_top=p.get('slit_top'))
    if not fl:
        return G, waist_tethers(G), 'waist'
    G = with_flounce(G, 'outer', fl['width'], fl['fullness'], h)
    if bound:
        bind_free_edges(G, spec.get('binding_kg_m', 0.0023))
    return G, cloth_tethers(G), 'waist'


def _bodice(body, p0, spec):
    return bodice_overlay(body, p0, **spec.get('params', {})), None, 'bodice'


def _cord(body, p0, spec):
    G = cord_ends(body, p0, **spec.get('params', {}))
    return G, uv_tethers(G), 'cord'


def _strip_veils(body, p0, spec):
    G = veil_wings(body, p0, **spec.get('params', {}))
    return G, uv_tethers(G), 'veil'


def _gathered_veils(body, p0, spec):
    p = dict(spec.get('params', {}))
    for key in ('depth', 'band', 'cuff', 'flounce'):
        if p.get(key) is not None:
            p[key] = tuple(p[key])
    if 'binding_kg_m' in spec:
        p['binding_kg_m'] = spec['binding_kg_m']
    G = gathered_veils(body, p0, **p)
    return G, cloth_tethers(G), 'gathered'


KINDS = dict(circle_skirt=_skirt, bodice_overlay=_bodice, cord_ends=_cord, strip_veils=_strip_veils,
             gathered_veils=_gathered_veils)
# each kind's cell sizes: the names of its measurements that set them and their sizes when a costume leaves them out
CELLS = dict(circle_skirt=dict(h=0.015), bodice_overlay=dict(h=0.008, hv=0.005), cord_ends={},
             strip_veils=dict(h=0.015), gathered_veils=dict(h=0.015))


def coarsened(costume, factor=2.0):
    """The costume with every piece cut `factor` times as coarsely, for a preview run."""
    out = json.loads(json.dumps(costume))
    for spec in out['pieces']:
        p = spec.setdefault('params', {})
        for key, size in CELLS.get(spec['kind'], {}).items():
            p[key] = factor * p.get(key, size)
    out['name'] = costume['name'] + '_preview'
    out['substeps_per_frame'] = max(16, int(costume.get('substeps_per_frame', 40) / factor))
    return out


# -------------------------------------------------------------------------------------------------------- assembly
def _path(p, base: Path) -> Path:
    return ROOT / p[5:] if str(p).startswith('repo:') else (base / p)


def load(path):
    costume = json.loads(Path(path).read_text())
    if costume.get('schema') != SCHEMA:
        raise ValueError(f'{path}: a costume file has schema {SCHEMA}')
    return costume


def make_body(spec, base: Path):
    """The cloth's body from a costume's 'body', and the files read with their SHA-256."""
    read = {}

    def get(p):
        f = _path(p, base)
        read[str(p)] = hashlib.sha256(f.read_bytes()).hexdigest()
        return json.loads(f.read_text())
    form = get(spec['form'])
    replace = spec.get('replace', {})
    pieces = [q for q in form['pieces'] if not any(q['segment'].endswith(sfx) for sfx in replace)]
    for p in spec.get('add', []):
        pieces += get(p)['pieces']
    for p in replace.values():
        pieces += get(p)['pieces']
    return Body(form=dict(form, pieces=pieces)), read


def build_parts(costume, body, p0):
    parts = []
    for spec in costume['pieces']:
        if spec['kind'] not in KINDS:
            raise ValueError(f"piece {spec['name']}: kind in {sorted(KINDS)}")
        G, tethers, role = KINDS[spec['kind']](body, p0, spec)
        parts.append(Part(spec['name'], G, spec['fabric'], dict(spec.get('look', {})), tethers, role,
                          int(spec.get('stage', 0)), spec))
    return parts


def assemble(parts, binding_fabric='silk_satin_heavy'):
    """One cloth from the parts: the merged garment and its parts' vertex offsets, the fabrics' names, the fabric of
    each triangle (bound edges in the binding's), and the tethers."""
    G, offs = combine([p.garment for p in parts], 'costume')
    mats, idx = [], []
    for p in parts:
        if p.fabric not in mats:
            mats.append(p.fabric)
        idx.append(mats.index(p.fabric))
    if binding_fabric not in mats:
        mats.append(binding_fabric)
    tri = merged_tri_material([p.garment.piece for p in parts], idx)
    tri_off = np.cumsum([0] + [len(p.garment.piece.F) for p in parts])
    for p, to in zip(parts, tri_off[:-1]):
        tri[to + np.asarray(p.garment.params.get('binding_tris', []), np.int64)] = mats.index(binding_fabric)
    anchor = np.full(G.piece.n_vertices, -1)
    length = np.zeros(G.piece.n_vertices)
    for p, o in zip(parts, offs[:-1]):
        if p.tethers is None:
            continue
        a, L = (np.asarray(v) for v in p.tethers)
        n = p.garment.piece.n_vertices
        anchor[o:o + n] = np.where(a >= 0, a + o, -1)
        length[o:o + n] = L
    return G, offs, mats, tri, (anchor, length)


def contact_groups(G, offs, parts, X):
    """Vertices that share a group above 0 do not repel one another. Group 1: the skirts' cloth within WAIST_ZONE of
    their waist pins (their gathered tops lie on one another), the bodice's layer (its folds may lie close) and a cord
    end's first CORD_ZONE. Groups 5 up: each slit skirt's cloth within SLIT_ZONE in its pattern of its slits' lips,
    which start closed on one another. Groups 20 up: each gathered piece's cloth within GATHER_ZONE of each of its
    seams, where it starts folded as an accordion closer than the contact distance."""
    from scipy.spatial import cKDTree
    skip = np.zeros(G.piece.n_vertices, np.int64)
    pins = np.asarray(G.pinned)
    slit_group, gather_group = 5, 20
    for p, o in zip(parts, offs[:-1]):
        n = p.garment.piece.n_vertices
        mine = pins[(pins >= o) & (pins < o + n)]
        idx = np.arange(o, o + n)
        if p.role == 'waist':
            d, _ = cKDTree(X[mine]).query(X[idx])
            skip[idx[d <= WAIST_ZONE]] = 1
            lips = [v for pair in p.garment.params.get('slit_lips', []) for lip in pair for v in lip]
            if lips:
                uv = p.garment.piece.vertex_uv
                d, _ = cKDTree(uv[lips]).query(uv)
                skip[idx[(d <= SLIT_ZONE) & (skip[idx] == 0)]] = slit_group
                slit_group += 1
        elif p.role == 'bodice':
            skip[idx] = 1
        elif p.role == 'cord':
            d, _ = cKDTree(X[mine]).query(X[idx])
            skip[idx[d <= CORD_ZONE]] = 1
        elif p.role == 'gathered':
            # each run of pins is one seam: pins further than 5 cm from the last start another
            order = mine[np.argsort(mine)]
            seams = [[order[0]]]
            for a, b in zip(order[:-1], order[1:]):
                (seams.append([b]) if np.linalg.norm(X[b] - X[a]) > 0.05 else seams[-1].append(b))
            for seam in seams:
                d, _ = cKDTree(X[seam]).query(X[idx])
                skip[idx[d <= GATHER_ZONE]] = gather_group
                gather_group += 1
    return skip


# ---------------------------------------------------------------------------------------------------------- the run
def run_costume(costume_path, motion_path, out_dir, t_end=None, record_fps=30.0, device=None, log_fn=print,
                preview=False, world=None):
    """Run a costume on a motion and write its files. `world` (a name in worlds.json) takes the place of the costume
    file's own, so that one costume can be run under another gravity and air."""
    import torch
    costume_path, motion_path, out_dir = Path(costume_path), Path(motion_path), Path(out_dir)
    costume = load(costume_path)
    if preview:
        costume = coarsened(costume)
    world = world_of(world or costume.get('world', 'moon'))
    body, body_files = make_body(costume['body'], costume_path.parent)
    dr = costume.get('dressing', {})
    stage_s = [float(v) for v in dr.get('stages_s', [])]
    lower, hold = float(dr.get('lower_s', 1.5)), float(dr.get('hold_s', 1.5))
    pose = MotionPose(str(motion_path), body, t_raised=sum(stage_s) + float(dr.get('raised_hold_s', 3.0)),
                      t_lower=lower, t_hold=hold)
    p0 = pose(-pose.pre)
    damp = dressing_damping(pose)
    substeps = int(costume.get('substeps_per_frame', 40))
    s = Settings()
    s.dt = 1.0 / (pose.fps * substeps)
    parts = build_parts(costume, body, p0)
    stages = sorted({p.stage for p in parts})
    if len(stage_s) != len(stages) - 1:
        raise ValueError(f'{len(stages)} stages need {len(stages) - 1} durations in dressing.stages_s')
    cs = int(dr.get('contact_distance_stage', stages[-1]))
    s.self_distance = 0.75 * combine([p.garment for p in parts if p.stage <= cs], 'c')[0].piece.edge_length()
    log = []
    t0 = time.time()

    def cb(t, c):
        if abs(t * pose.fps - round(t * pose.fps)) < 1e-6 and int(round(t * pose.fps)) % int(pose.fps) == 0:
            st = c.strain_stats()
            log.append(dict(t=round(t, 2), p99_stretch=st['p99_stretch'], max_stretch=st['max_stretch'],
                            finite=bool(torch.isfinite(c.x).all()), wall=round(time.time() - t0, 0)))
            log_fn(json.dumps(log[-1]), flush=True)

    state, t = {}, -pose.pre
    cloth = G = offs = idx = None
    for si, st in enumerate(stages):
        idx = [k for k, p in enumerate(parts) if p.stage <= st]
        sub = [parts[k] for k in idx]
        G, offs, mats, tri, teth = assemble(sub, costume.get('binding_fabric', 'silk_satin_heavy'))
        X = np.concatenate([state.get(k, parts[k].garment.X0) for k in idx])
        skip = contact_groups(G, offs, sub, X)
        cloth = Cloth(G.piece, X, [FABRICS[m] for m in mats], world, s, pinned=G.pinned, extra_mass=G.extra_mass,
                      tethers=teth, tri_material=tri, contact_skip=skip, device=device)
        last = si == len(stages) - 1
        t1 = 0.0 if last else t + stage_s[si]
        log_fn(f'stage {st}: {[p.name for p in sub]}, {G.piece.n_vertices} vertices, fabrics {mats}, '
               f'contact distance {1e3 * s.self_distance:.1f} mm, from {t:g} s to {t1:g} s', flush=True)
        run(cloth, pose, G.attachment, body, t, t1, substeps, pose.fps, damping=damp, callback=cb)
        x = cloth.x.detach().cpu().numpy().astype(float)
        for k, o in zip(idx, offs[:-1]):
            state[k] = x[o:o + parts[k].garment.piece.n_vertices]
        t = t1
        if not last:
            del cloth
            if torch.cuda.is_available():
                torch.cuda.empty_cache()
    first = cloth.x.detach().cpu().numpy().astype(np.float32)
    end = pose.duration if t_end is None else min(float(t_end), pose.duration)
    if end <= 0:
        frames, times = first[None], np.zeros(1)
    else:
        keep = (lambda tt: abs(tt * record_fps - round(tt * record_fps)) < 1e-6)
        frames, times = run(cloth, pose, G.attachment, body, 0.0, end, substeps, pose.fps, record=keep, damping=damp,
                            callback=cb)
        frames = np.concatenate([first[None], frames]).astype(np.float32)
        times = np.r_[0.0, times]
    wall = time.time() - t0
    out_dir.mkdir(parents=True, exist_ok=True)
    written = write_parts(out_dir, f'{motion_path.stem}__{costume["name"]}', [parts[k] for k in idx], offs, G.piece.F,
                          frames, times, record_fps, dict(
                              costume=dict(name=costume['name'], file=str(costume_path), preview=bool(preview),
                                           sha256=hashlib.sha256(costume_path.read_bytes()).hexdigest()),
                              world=dict(name=world.name, gravity=world.gravity, air_density=world.air_density),
                              body_files=body_files, motion=str(motion_path), log=log,
                              timing=dict(wall_s=wall, vertices=int(G.piece.n_vertices)),
                              solver=dict(substeps_per_frame=substeps, contact_distance_m=s.self_distance,
                                          compression=s.compression),
                              dressing=dict(stages_s=stage_s, raised_hold_s=dr.get('raised_hold_s', 3.0),
                                            lower_s=lower, hold_s=hold),
                              evidence=costume.get('evidence', 'a design-study render input: one cloth for the costume '
                                                               '(XPBD, stated fabric values); not a validated garment run'),
                              producer='humanities/dance/garment/costume.py'))
    log_fn(f'done in {wall:.0f} s; wrote {len(written)} files to {out_dir}', flush=True)
    return written


def write_parts(out_dir, stem, parts, offs, F, frames, times, record_fps, meta_common):
    written = []
    for k, (p, o) in enumerate(zip(parts, offs[:-1])):
        g = p.garment
        n = g.piece.n_vertices
        sel = ((F >= o) & (F < o + n)).all(1)
        faces = (F[sel] - o).astype(np.int32)
        corner = g.piece.UV.astype(np.float32)
        assert len(faces) == len(corner)
        dist, place, length = edge_fields(g.piece, g.pinned)
        params = {key: v for key, v in g.params.items() if key not in ('offsets', 'binding_tris')}
        bt = np.asarray(g.params.get('binding_tris', []), np.int64)
        main = np.ones(len(faces), bool)
        main[bt] = False
        files = [(main, p.fabric, p.look, p.name)]
        if len(bt):
            files.append((~main, 'silk_satin_heavy', dict(p.look, bound_edge=True), f'{p.name}_binding'))
        for pick, fab, look, name in files:
            meta = dict(meta_common, schema=OUT_SCHEMA, garment=name, garment_params=params, fabric=dict(name=fab),
                        render=look, part=k)
            out = out_dir / f'{stem}__{k:02d}_{name}.npz'
            np.savez_compressed(out, schema=OUT_SCHEMA, faces=faces[pick], verts=frames[:, o:o + n], time=times,
                                uv=g.piece.vertex_uv.astype(np.float32), uv_corner=corner[pick],
                                edge=dist.astype(np.float32), edge_place=place.astype(np.float32),
                                edge_length=length.astype(np.float32), pinned=np.asarray(g.pinned, np.int32),
                                fps=np.float64(record_fps),
                                meta=json.dumps(meta, default=lambda v: v.item() if hasattr(v, 'item') else str(v)))
            written.append(out)
    return written


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('costume')
    ap.add_argument('motion')
    ap.add_argument('out_dir')
    ap.add_argument('--t-end', type=float, default=None, help='stop the motion after this many seconds (0: dressing only)')
    ap.add_argument('--record-fps', type=float, default=30.0)
    ap.add_argument('--device', default=None)
    ap.add_argument('--preview', action='store_true', help='a coarse run to look at first: cells twice as large')
    ap.add_argument('--world', default=None, help="a world in worlds.json, in place of the costume file's")
    a = ap.parse_args(argv)
    import torch
    torch.set_num_threads(3)
    run_costume(a.costume, a.motion, a.out_dir, a.t_end, a.record_fps, a.device, preview=a.preview, world=a.world)


if __name__ == '__main__':
    main()
