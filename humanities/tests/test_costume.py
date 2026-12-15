"""Costume construction (garment/construct.py) and the costume runner's assembly (garment/costume.py)."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pytest
import torch

from humanities.dance.garment import construct as C
from humanities.dance.garment import costume as K
from humanities.dance.garment.cloth import EARTH, MOON, Cloth, Settings, bending_operator, world
from humanities.dance.garment.materials import FABRICS
from humanities.dance.garment.patterns import boundary_vertices, mesh_edges, rectangle, sector

torch.set_num_threads(1)
LEAF = [[0.0, 0.0], [0.0, -0.5], dict(at=[0.9, -0.85], via=[0.4, -0.8]), dict(at=[1.9, -0.2], via=[1.4, -0.85]),
        dict(at=[2.0, 0.0], via=[2.0, -0.2])]


def _strain(piece, X):
    F, UV = piece.F, piece.UV
    return np.concatenate([np.linalg.norm(X[F[:, i]] - X[F[:, j]], axis=1) / np.linalg.norm(UV[:, i] - UV[:, j], axis=1)
                           for i, j in ((0, 1), (1, 2), (2, 0))])


def test_a_world_is_read_from_its_description():
    assert (MOON.gravity, MOON.air_density) == (1.6242, 1.40) and EARTH.gravity == 9.80665
    mars = world(dict(name='mars', gravity_m_s2=3.71, air_density_kg_m3=0.020))
    assert (mars.name, mars.gravity, mars.air_density) == ('mars', 3.71, 0.020)
    with pytest.raises(KeyError):
        world('schema')


def test_a_piece_is_cut_to_its_outline():
    """A leaf with two curved edges: the mesh fills the outline (its area within 0.5%), keeps every outline segment as
    an edge, has even triangles, and names its edges in order."""
    h = 0.02
    pc = C.outline_piece(LEAF, h, edges=dict(inner=[0, 1], lower=[1, 4], top=[4, 0]))
    dense = np.concatenate([C._segment(np.array(LEAF[k] if isinstance(LEAF[k], list) else LEAF[k]['at'], float),
                                       np.array(LEAF[(k + 1) % 5] if isinstance(LEAF[(k + 1) % 5], list) else LEAF[(k + 1) % 5]['at'], float),
                                       LEAF[(k + 1) % 5].get('via') if isinstance(LEAF[(k + 1) % 5], dict) else None, 400)[:-1]
                            for k in range(5)])
    shoelace = 0.5 * abs(np.sum(dense[:, 0] * np.roll(dense[:, 1], -1) - np.roll(dense[:, 0], -1) * dense[:, 1]))
    assert pc.area() == pytest.approx(shoelace, rel=0.005)
    e = mesh_edges(pc.F)
    L = np.linalg.norm(pc.vertex_uv[e[:, 0]] - pc.vertex_uv[e[:, 1]], axis=1)
    assert 0.75 * h < np.percentile(L, 1) and np.percentile(L, 99) < 1.3 * h
    assert sorted(boundary_vertices(pc.F).tolist()) == pc.rings['boundary']
    top = pc.vertex_uv[pc.rings['top']]
    assert np.allclose(top[:, 1], 0.0) and (np.diff(top[:, 0]) < 0).all() and top[0, 0] == 2.0 and top[-1, 0] == 0.0
    lengths, _, closed = C.boundary_chain(pc, pc.rings['lower'])
    assert not closed and lengths.sum() > 2.2
    with pytest.raises(ValueError):
        C.outline_piece(LEAF[::-1], h)                          # clockwise


def test_two_pieces_sewn_flat_bend_as_one():
    """Two rectangles sewn along an edge, the second's pattern drawn at another angle: laid flat, or rolled into a
    cylinder across the seam, the sewn piece's bending measure is what one rectangle's is, so the turn recorded at the
    seam's corners is the right one."""
    h = 0.02
    A = rectangle(0.2, 0.2, h)
    B = rectangle(0.2, 0.1, h, warp=(math.cos(1.2), math.sin(1.2)))       # sew() turns B's pattern by 0.37 rad
    a = C.oriented(A, A.rings['end'])
    start = np.array(B.rings['start'])
    S, to_new = C.sew(A, a, B, [int(start[np.argmin(np.abs(B.vertex_uv[start, 0] - A.vertex_uv[k, 0]))]) for k in a])
    whole = rectangle(0.2, 0.3, h)
    flat = np.zeros((S.n_vertices, 3))
    flat[:A.n_vertices, :2] = A.vertex_uv
    flat[to_new, 0] = B.vertex_uv[:, 0]
    flat[to_new, 1] = 0.2 + B.vertex_uv[:, 1]
    assert _strain(S, flat) == pytest.approx(1.0, abs=1e-9)
    M, area = bending_operator(S)
    Mw, _ = bending_operator(whole)
    inner = np.setdiff1d(np.arange(S.n_vertices), boundary_vertices(S.F))
    assert np.abs(M @ flat)[inner].max() < 1e-9
    R = 0.08                                                              # rolled about the x axis: curvature 1/R
    roll = lambda P: np.c_[P[:, 0], R * np.sin(P[:, 1] / R), R * (1 - np.cos(P[:, 1] / R))]
    got = np.linalg.norm(M @ roll(flat), axis=1)[inner] / area[inner]
    flat_w = np.c_[whole.vertex_uv, np.zeros(whole.n_vertices)]
    inner_w = np.setdiff1d(np.arange(whole.n_vertices), boundary_vertices(whole.F))
    want = np.linalg.norm(Mw @ roll(flat_w), axis=1)[inner_w] / mixed(whole)[inner_w]
    assert np.median(got) == pytest.approx(np.median(want), rel=0.02)
    assert got.max() < 1.2 * want.max()


def mixed(piece):
    return bending_operator(piece)[1]


@pytest.mark.parametrize('closed', [False, True])
def test_a_flounce_is_fuller_than_its_seam(closed):
    """A flounce sewn along an open edge and round a closed hem: the joined piece is one surface (no edge has more
    than two triangles, the seam is no longer an edge of the cloth), the flounce's hem is `fullness` times the seam's
    length, and its starting ripple leaves nothing stretched."""
    h, width, full = 0.02, 0.06, 1.8
    host = sector(0.11, 0.41, 2 * math.pi, h) if closed else rectangle(0.4, 0.2, h)
    chain = C.oriented(host, host.rings['outer' if closed else 'end'])
    seam, _, is_closed = C.boundary_chain(host, chain)
    assert is_closed == closed
    pc, new, along, out = C.flounce(host, chain, width, full, h)
    ee = np.sort(np.concatenate([pc.F[:, [0, 1]], pc.F[:, [1, 2]], pc.F[:, [2, 0]]]), 1)
    _, count = np.unique(ee, axis=0, return_counts=True)
    assert count.max() == 2
    assert not np.isin(chain[1:-1], boundary_vertices(pc.F)).any()
    hem = C.oriented(pc, pc.rings['flounce_outer'])
    hem_len, _, _ = C.boundary_chain(pc, hem)
    assert hem_len.sum() == pytest.approx(full * seam.sum(), rel=0.01)
    assert pc.area() - host.area() == pytest.approx(seam.sum() * width * (1 + full) / 2, rel=0.01)
    M, _ = bending_operator(pc)
    assert np.isfinite(M.data).all()
    X = np.zeros((pc.n_vertices, 3))
    X[:host.n_vertices, :2] = host.vertex_uv
    X = C.place_strip(X, host, chain, new, along, out, full)
    r = _strain(pc, X)
    assert np.percentile(r, 99) < 1.03 and r.max() < 1.25 and np.percentile(r, 1) > 0.5
    dist, place, run_len = C.edge_fields(pc, host.rings['inner' if closed else 'start'])
    # the free edge: the hem, and for the open panel its two sides down from the first vertex below the pinned top
    assert run_len[hem[0]] == pytest.approx(hem_len.sum() if closed else hem_len.sum() + 2 * (0.2 - h + width), rel=0.02)
    seam_inner = np.array(chain) if closed else np.array(chain)[6:-6]      # an open seam's ends lie on the panel's sides
    assert dist[hem].max() < 1e-12 and dist[seam_inner].min() > 0.9 * width


def test_a_hanging_flounce_ruffles():
    """A chiffon panel hung by its top edge, plain and with a flounce sewn to its lower edge, under the Moon's
    gravity for 2 s: the plain hem hangs flat; the flounce's hem stands in ruffles, with the cloth unstretched."""
    h = 0.02
    out = {}
    for full in (None, 1.8):
        host = rectangle(0.30, 0.20, h)
        chain = C.oriented(host, host.rings['end'])
        pc, hem = host, np.array(host.rings['end'])
        X = np.c_[host.vertex_uv[:, 0], np.zeros(host.n_vertices), 1.0 - host.vertex_uv[:, 1]]
        if full:
            pc, new, along, dist = C.flounce(host, chain, 0.06, full, h)
            X = C.place_strip(np.concatenate([X, np.zeros((len(new), 3))]), host, chain, new, along, dist, full)
            hem = np.array(pc.rings['flounce_outer'])
        s = Settings(self_collision=False)
        pins = np.sort(np.array(host.rings['start']))
        cl = Cloth(pc, X, FABRICS['silk_chiffon'], MOON, s, pinned=pins, device='cpu')
        cl.set_targets(torch.as_tensor(X[pins], dtype=torch.float32))
        for _ in range(int(2.0 / s.dt)):
            cl.substep(s.dt)
        x = cl.x.numpy()
        assert np.isfinite(x).all() and cl.strain_stats()['p99_stretch'] < 0.02
        out[full] = x[hem, 1].std()
    assert out[None] < 1e-4 and out[1.8] > 0.008


def test_gathered_cloth_starts_folded_at_its_cut_length():
    """A run of edge 0.24 m long gathered fourfold: at the edge it is 0.06 m long; below the first few centimetres
    every line across the run keeps its cut length, folded as an accordion; cloth beyond the run is moved, unturned."""
    x = np.linspace(-0.1, 0.5, 6001)
    for depth, tol in ((0.0, None), (0.08, 0.002), (0.4, 0.002)):
        along, lift = C.gather(x, np.full_like(x, depth), [(0.0, 0.24, 4.0)])
        inside = (x >= 0) & (x <= 0.24)
        assert np.ptp(along[inside]) == pytest.approx(0.06, abs=1e-4)
        path = np.sum(np.hypot(np.diff(along[inside]), np.diff(lift[inside])))
        if tol is None:
            assert np.abs(lift).max() == 0.0
        else:
            assert path == pytest.approx(0.24, rel=tol)
        assert np.allclose(np.diff(along[~inside & (x > 0.24)]), np.diff(x[~inside & (x > 0.24)])) and lift[~inside].max() == 0.0


def test_the_veil_gown_is_assembled_from_its_file():
    """The recut gown's file builds on the MakeHuman dancer's cloth body: six pieces in three stages, pins on their
    targets and in vertex order, every vertex tethered, the gathered veils' seams in contact groups of their own, and
    no more than a fraction of a per cent of the skirts' and veils' cloth starting stretched by more than a third."""
    from humanities.dance.garment.body import MotionPose
    from humanities.dance.garment.trials import TEST_PATTERN
    path = Path(K.ROOT) / 'humanities/dance/garment/costumes/veil_gown.json'
    costume = K.load(path)
    body, files = K.make_body(costume['body'], path.parent)
    assert len(files) == 3 and all(len(v) == 64 for v in files.values())
    dr = costume['dressing']
    pose = MotionPose(TEST_PATTERN, body, t_raised=sum(dr['stages_s']) + dr['raised_hold_s'], t_lower=dr['lower_s'],
                      t_hold=dr['hold_s'])
    p0 = pose(-pose.pre)
    parts = K.build_parts(costume, body, p0)
    assert [p.name for p in parts] == ['skirt_long', 'skirt_mid', 'skirt_top', 'bodice', 'veils', 'cord']
    assert sorted({p.stage for p in parts}) == [0, 1, 2]
    G, offs, mats, tri, (anchor, length) = K.assemble(parts)
    assert np.allclose(G.attachment.targets(*p0), G.X0[G.pinned], atol=1e-9) and (np.diff(G.pinned) > 0).all()
    assert mats == ['silk_georgette', 'nylon_tulle', 'silk_satin_heavy'] and set(np.unique(tri)) == {0, 1, 2}
    bodice = slice(offs[3], offs[4])
    assert (np.delete(anchor, np.r_[bodice]) >= 0).all()
    skip = K.contact_groups(G, offs, parts, G.X0)
    assert {20, 21, 22, 23} <= set(np.unique(skip).tolist()) and (skip[bodice] == 1).all()
    veil = parts[4].garment
    assert veil.params['parts'][0]['flounce']['fullness'] == 1.8 and len(veil.params['binding_tris']) > 2000
    for p in parts:
        if p.name == 'bodice':                 # the gathered bodice starts on its seams as before, part of it taut
            continue
        r = _strain(p.garment.piece, p.garment.X0)
        assert (r > 1.34).mean() < 0.004, p.name
    json.dumps({k: v for k, v in veil.params.items() if k != 'binding_tris'})


def test_a_preview_is_the_same_costume_cut_coarsely():
    path = Path(K.ROOT) / 'humanities/dance/garment/costumes/veil_gown.json'
    costume = K.load(path)
    coarse = K.coarsened(costume)
    assert coarse['name'] == 'veil_gown_preview' and coarse['substeps_per_frame'] == 20
    by = {p['name']: p for p in coarse['pieces']}
    assert by['skirt_long']['params']['h'] == 0.03 and by['veils']['params']['h'] == 0.03
    assert (by['bodice']['params']['h'], by['bodice']['params']['hv']) == (0.016, 0.01)
    assert 'h' not in by['cord'].get('params', {})
    assert by['veils']['params']['tail'] == 2.0 and costume['pieces'][0]['params']['h'] == 0.015     # the file's is untouched


def test_the_review_counts_a_veils_turns():
    """A line wound one and a half times round an axis reads 1.5 turns; a line streaming straight past reads under
    half a turn; and a veil's middle line is found from its pattern, a flounce's vertices left out."""
    from humanities.dance.garment import review as R
    th = np.linspace(0.3, 0.3 + 3 * math.pi, 60)
    wound = np.c_[1.0 + 0.4 * np.cos(th), 2.0 + 0.4 * np.sin(th), np.linspace(1.2, 0.4, 60)]
    assert R.winding(wound, np.array([1.0, 2.0, 0.9])) == pytest.approx(1.5, abs=1e-6)
    straight = np.c_[np.linspace(0.5, 3.0, 40), np.full(40, 2.4), np.full(40, 1.0)]
    assert R.winding(straight, np.array([1.0, 2.0, 0.9])) < 0.5
    x, y = np.meshgrid(np.linspace(0, 2.0, 81), np.linspace(0, -0.6, 25))
    uv = np.c_[x.ravel(), y.ravel()]
    uv = np.concatenate([uv, np.full((300, 2), 0.1)])                 # a flounce's vertices, in a frame of their own
    bins = R.veil_lines(uv, n_host=81 * 25)
    assert len(bins) == 40 and max(int(b.max()) for b in bins) < 81 * 25
    centres = np.array([uv[b, 0].mean() for b in bins])
    assert (np.diff(centres) > 0).all() and all((-uv[b, 1] > 0.15).all() and (-uv[b, 1] < 0.45).all() for b in bins)
