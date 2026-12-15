"""Costume construction: pieces cut from drawn outlines, strips sewn along edges with fullness, and edges gathered
onto the body.

The pattern module cuts rectangles, rings and ring sectors. A costume needs more: a piece of any outline, one piece
sewn to another along an edge, a flounce (a strip cut from a ring, whose outer edge is longer than the edge it is sewn
to and so falls in ruffles), and a long edge gathered into a short seam. This module adds them on the same Piece, so
the cloth solver takes the result as it takes any pattern:

    outline_piece    a piece cut to a closed outline of straight and curved segments, with named edges
    boundary_chain   an ordered run of a piece's edge, with its rest lengths and its direction at each vertex
    flounce_strip    a strip cut from a ring to be sewn along such a run
    sew              two pieces joined along runs of equal vertex count, their vertices welded
    flounce          flounce_strip and sew together
    place_strip      starting positions for a sewn strip, rippled so that its extra length has somewhere to go
    gather           where a pattern's points start when runs of one edge are gathered into shorter seams
    edge_fields      every vertex's distance in the cloth from the nearest free edge, and its place along that edge

A sewn seam welds vertices. The two pieces' flat patterns need not fit together in the plane (a ring sewn to a straight
edge cannot), so each triangle keeps its own pattern coordinates and each corner at a welded vertex records the turn
from that vertex's pattern frame to its triangle's (Piece.corner_rot), which the bending model reads.
"""
from __future__ import annotations

import math

import numpy as np

from .patterns import Piece, _orient, boundary_vertices


def _turn(v, a):
    c, s = np.cos(a), np.sin(a)
    return np.stack([c * v[..., 0] - s * v[..., 1], s * v[..., 0] + c * v[..., 1]], -1)


def _inside(P, poly):
    """Which points P (n, 2) lie inside the closed polygon poly (m, 2): crossings of a ray toward +x."""
    x, y = P[:, 0][:, None], P[:, 1][:, None]
    a, b = poly, np.roll(poly, -1, axis=0)
    ya, yb = a[:, 1][None], b[:, 1][None]
    cross = (ya > y) != (yb > y)
    with np.errstate(divide='ignore', invalid='ignore'):
        xi = a[:, 0][None] + (y - ya) * (b[:, 0] - a[:, 0])[None] / (yb - ya)
    return (cross & (x < xi)).sum(1) % 2 == 1


def _segment(p0, p1, via, n=96):
    """Points along a segment from p0 to p1: straight, or a quadratic curve through the control point `via`."""
    t = np.linspace(0.0, 1.0, n + 1)[:, None]
    if via is None:
        return (1 - t) * p0 + t * p1
    return (1 - t) ** 2 * p0 + 2 * t * (1 - t) * np.asarray(via, float) + t ** 2 * p1


def outline_piece(nodes, h, edges=None, edge_counts=None, warp=(0.0, 1.0), relax=3) -> Piece:
    """A piece cut to a closed outline. nodes: the outline's corners in order, anticlockwise, each [x, y] or a dict
    {'at': [x, y], 'via': [cx, cy]} whose 'via' makes the segment arriving at that corner a quadratic curve through
    that control point (the first node's 'via' curves the closing segment). The edge is sampled about h apart and the
    inside filled with points on a triangular lattice, joined by a Delaunay triangulation and relaxed.

    edges names runs of the outline: {name: [i, j]} is the run from corner i forward to corner j. Each becomes a ring
    of the piece (its vertices in order); 'boundary' is the whole outline. edge_counts {k: n} gives segment k (the
    one arriving at corner k) exactly n intervals, for an edge that is to be sewn to another vertex for vertex."""
    from scipy.spatial import Delaunay, cKDTree
    pts = [np.asarray(nd['at'] if isinstance(nd, dict) else nd, float) for nd in nodes]
    vias = [nd.get('via') if isinstance(nd, dict) else None for nd in nodes]
    m = len(pts)
    area2 = sum(pts[k][0] * pts[(k + 1) % m][1] - pts[(k + 1) % m][0] * pts[k][1] for k in range(m))
    if area2 <= 0:
        raise ValueError('an outline runs anticlockwise')
    bnd, corner_at, dense = [], [], []
    for k in range(m):                                         # the segment from corner k to corner k + 1
        j = (k + 1) % m
        seg = _segment(pts[k], pts[j], vias[j])
        s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(seg, axis=0), axis=1))]
        n = int((edge_counts or {}).get(j, max(1, int(round(s[-1] / h)))))
        u = np.linspace(0.0, s[-1], n + 1)[:-1]
        corner_at.append(len(bnd))
        bnd += list(np.c_[np.interp(u, s, seg[:, 0]), np.interp(u, s, seg[:, 1])])
        dense.append(seg[:-1])
    B = np.array(bnd)
    poly = np.concatenate(dense)
    lo, hi = poly.min(0), poly.max(0)
    row = h * math.sqrt(3) / 2
    ys = np.arange(lo[1] + 0.5 * row, hi[1], row)
    inner = []
    for r_, y in enumerate(ys):
        xs = np.arange(lo[0] + (0.5 if r_ % 2 else 0.0) * h, hi[0], h)
        inner.append(np.c_[xs, np.full(len(xs), y)])
    Q = np.concatenate(inner) if inner else np.zeros((0, 2))
    tree = cKDTree(poly)
    Q = Q[_inside(Q, poly) & (tree.query(Q)[0] > 0.6 * h)]
    nb = len(B)

    def triangulate(P):
        tri = Delaunay(P).simplices.astype(np.int64)
        UV = P[tri]
        e1, e2 = UV[:, 1] - UV[:, 0], UV[:, 2] - UV[:, 0]
        ar = 0.5 * np.abs(e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0])
        keep = _inside(UV.mean(1), poly) & (ar > 1e-3 * np.median(ar))
        return tri[keep]

    P = np.concatenate([B, Q])
    tri = triangulate(P)
    for _ in range(relax):                                     # inner points to the mean of their neighbours
        e = np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
        e = np.concatenate([e, e[:, ::-1]])
        acc = np.zeros_like(P)
        cnt = np.zeros(len(P))
        np.add.at(acc, e[:, 0], P[e[:, 1]])
        np.add.at(cnt, e[:, 0], 1.0)
        new = acc / np.maximum(cnt, 1.0)[:, None]
        P[nb:] = new[nb:]
        tri = triangulate(P)
    used = np.zeros(len(P), bool)
    used[tri] = True
    if not used[:nb].all():
        raise ValueError('the triangulation lost part of the outline; cut it with a smaller h')
    remap = np.cumsum(used) - 1
    P, tri = P[used], remap[tri]
    UV = P[tri]
    tri, UV = _orient(tri, UV)
    have = set(map(tuple, np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]).tolist()))
    for a in range(nb):
        if (a, (a + 1) % nb) not in have:
            raise ValueError('an outline segment is not an edge of the mesh; cut it with a smaller h')
    rings = dict(boundary=list(range(nb)))
    for name, (i, j) in (edges or {}).items():
        a, b = corner_at[i % m], corner_at[j % m]
        rings[name] = list(range(a, b + 1)) if b > a else list(range(a, nb)) + list(range(0, b + 1))
    return Piece(tri, UV, len(P), warp=tuple(warp), rings=rings, vertex_uv=P)


def _rot(piece):
    return piece.corner_rot if piece.corner_rot is not None else np.zeros(piece.F.shape)


def boundary_chain(piece: Piece, chain):
    """A run of a piece's edge given as its vertices in order, travelled with the cloth on the left (anticlockwise
    round the piece); a closed run does not repeat its first vertex and is given with closed=True by its caller.
    Returns (lengths, tangent angles, closed): each interval's rest length, and at each vertex the direction of
    travel as an angle in that vertex's own pattern frame. The run is closed if its last vertex leads to its first
    along the edge."""
    chain = np.asarray(chain, np.int64)
    F, UV, rot = piece.F, piece.UV, _rot(piece)
    key = {}
    for c0, c1 in ((0, 1), (1, 2), (2, 0)):
        for t, (a, b) in enumerate(zip(F[:, c0].tolist(), F[:, c1].tolist())):
            key[(a, b)] = (t, c0, c1)
    n = len(chain)
    closed = (int(chain[-1]), int(chain[0])) in key and (int(chain[0]), int(chain[-1])) not in key and n > 2
    pairs = [(int(chain[k]), int(chain[(k + 1) % n])) for k in range(n if closed else n - 1)]
    lengths = np.zeros(len(pairs))
    out_dir = np.zeros((n, 2))
    in_dir = np.zeros((n, 2))
    for k, (a, b) in enumerate(pairs):
        if (a, b) not in key or (b, a) in key:
            raise ValueError('a chain follows the piece\'s edge with the cloth on its left')
        t, ca, cb = key[(a, b)]
        e = UV[t, cb] - UV[t, ca]
        lengths[k] = np.linalg.norm(e)
        out_dir[k] = _turn(e, -rot[t, ca]) / lengths[k]
        in_dir[(k + 1) % n] = _turn(e, -rot[t, cb]) / lengths[k]
    d = out_dir + in_dir
    return lengths, np.arctan2(d[:, 1], d[:, 0]), closed


def _strip(lengths, closed, width, fullness, h, warp=(0.0, 1.0)):
    """A flounce: a strip cut from a ring, `width` wide, whose inner edge is as long as the run it will be sewn to
    (intervals `lengths`) and whose outer edge is `fullness` times as long, so that sewn on it falls in ruffles. The
    ring's inner radius is width / (fullness - 1) and the strip may wind round its centre more than once, its pattern
    then covering the plane several times; a closed strip's two ends are sewn together.

    Row 0, the inner edge, has one vertex per vertex of the run, at the run's own spacing; each row outward has
    vertices about h apart. Rings: 'inner' in order of angle (the order of the run it is sewn to), 'outer' (the free
    hem) and, for an open strip, 'ends'."""
    if fullness <= 1.0:
        raise ValueError('a flounce is fuller than the edge it is sewn to')
    lengths = np.asarray(lengths, float)
    L = float(lengths.sum())
    r_in = width / (fullness - 1.0)
    total = L / r_in                                           # the angle the strip winds through
    nr = max(2, int(round(width / (h * math.sqrt(3) / 2))))
    s0 = np.r_[0.0, np.cumsum(lengths)]
    rows, off = [], 0
    for k in range(nr + 1):
        r = r_in + width * k / nr
        if k == 0:
            psi = (s0[:-1] if closed else s0) / r_in
        else:
            n = max(3, int(round(total * r / h)))
            psi = (np.arange(n) + 0.5 * (k % 2)) * total / n if closed else np.linspace(0.0, total, n + 1)
        rows.append((off, len(psi), psi, r))
        off += len(psi)
    V = off
    vuv = np.concatenate([np.c_[r * np.cos(psi), r * np.sin(psi)] for _, _, psi, r in rows])
    F, UV, ROT = [], [], []

    def corner(row, l):
        o, n, psi, r = row
        lap = l // n if closed else 0
        a = psi[l % n if closed else l] + total * lap
        return o + (l % n if closed else l), (r * math.cos(a), r * math.sin(a)), total * lap

    for k in range(nr):
        ra, rb = rows[k], rows[k + 1]
        na, nb = (ra[1], rb[1]) if closed else (ra[1] - 1, rb[1] - 1)
        i = j = 0
        while i < na or j < nb:
            nxt = lambda row, l, n_: (row[2][(l + 1) % row[1]] + total * ((l + 1) // row[1])) if closed else \
                row[2][min(l + 1, row[1] - 1)]
            if j >= nb or (i < na and nxt(ra, i, na) <= nxt(rb, j, nb)):
                cs = [corner(ra, i), corner(ra, i + 1), corner(rb, j)]
                i += 1
            else:
                cs = [corner(ra, i), corner(rb, j + 1), corner(rb, j)]
                j += 1
            F.append([c[0] for c in cs])
            UV.append([c[1] for c in cs])
            ROT.append([c[2] for c in cs])
    F, UV, ROT = np.array(F, np.int64), np.array(UV, float), np.array(ROT, float)
    e1, e2 = UV[:, 1] - UV[:, 0], UV[:, 2] - UV[:, 0]
    flip = (e1[:, 0] * e2[:, 1] - e1[:, 1] * e2[:, 0]) < 0
    for A in (F, UV, ROT):
        A[flip] = A[flip][:, [0, 2, 1]]
    rings = dict(inner=list(range(rows[0][0], rows[0][0] + rows[0][1])),
                 outer=list(range(rows[-1][0], rows[-1][0] + rows[-1][1])))
    if not closed:
        rings['ends'] = [row[0] for row in rows] + [row[0] + row[1] - 1 for row in rows]
    piece = Piece(F, UV, V, warp=tuple(warp), rings=rings, vertex_uv=vuv, corner_rot=ROT if closed else None)
    along = np.concatenate([psi * r_in for _, _, psi, _ in rows])           # each vertex's place along the seam
    out = np.concatenate([np.full(n, r - r_in) for _, n, _, r in rows])     # and its distance out from it
    return piece, along, out


def flounce_strip(lengths, closed, width, fullness, h, warp=(0.0, 1.0)) -> Piece:
    return _strip(lengths, closed, width, fullness, h, warp)[0]


flounce_strip.__doc__ = _strip.__doc__


def sew(A: Piece, chain_a, B: Piece, chain_b, tag='sewn'):
    """A and B joined along two runs of their edges with as many vertices each: B's run is welded to A's, vertex for
    vertex. chain_a runs along A's edge with A's cloth on its left; chain_b lists B's vertices in the order in which
    they meet chain_a's (so along B's edge with B's cloth on its right, since the two pieces lie on opposite sides of
    the seam). A welded vertex keeps A's index and A's pattern frame; each of B's corners there records the turn from
    that frame to its own triangle's. B's pattern is first turned so that its grain lies along A's, since one piece
    has one warp direction. Returns the joined piece and B's vertices' indices in it. Rings: A's, and B's under
    '<tag>_<name>'."""
    chain_a, chain_b = np.asarray(chain_a, np.int64), np.asarray(chain_b, np.int64)
    if len(chain_a) != len(chain_b):
        raise ValueError(f'a seam joins runs of equal vertex count ({len(chain_a)} against {len(chain_b)})')
    a = math.atan2(A.warp[1], A.warp[0]) - math.atan2(B.warp[1], B.warp[0])
    UVb, vuvb = _turn(B.UV, a), _turn(B.vertex_uv, a)
    Bt = Piece(B.F, UVb, B.n_vertices, warp=A.warp, rings=B.rings, vertex_uv=vuvb, corner_rot=B.corner_rot)
    _, th_a, closed_a = boundary_chain(A, chain_a)
    _, th_b, closed_b = boundary_chain(Bt, chain_b[::-1])
    th_b = th_b[::-1]                                         # B's direction of travel at each welded vertex
    if closed_a != closed_b:
        raise ValueError('a closed run is sewn to a closed run')
    to_new = np.full(B.n_vertices, -1, np.int64)
    to_new[chain_b] = chain_a
    rest = np.where(to_new < 0)[0]
    to_new[rest] = A.n_vertices + np.arange(len(rest))
    delta = np.zeros(B.n_vertices)
    delta[chain_b] = th_b + math.pi - th_a                    # from A's frame at the vertex to B's
    rot_b = _rot(Bt) + delta[B.F]
    piece = Piece(np.concatenate([A.F, to_new[B.F]]), np.concatenate([A.UV, UVb]), A.n_vertices + len(rest),
                  warp=A.warp, rings={k: list(v) for k, v in A.rings.items()},
                  vertex_uv=np.concatenate([A.vertex_uv, vuvb[rest]]), corner_rot=np.concatenate([_rot(A), rot_b]))
    for k, v in B.rings.items():
        piece.rings[f'{tag}_{k}'] = [int(to_new[i]) for i in v]
    return piece, to_new


def oriented(piece: Piece, chain):
    """The run in the order boundary_chain asks for (the cloth on the left of travel), reversed if it was given the
    other way round."""
    try:
        boundary_chain(piece, chain)
        return list(chain)
    except ValueError:
        boundary_chain(piece, list(chain)[::-1])
        return list(chain)[::-1]


def flounce(piece: Piece, chain, width, fullness, h, tag='flounce'):
    """A flounce sewn along a run of the piece's edge (boundary_chain's order). Returns the piece with it, the new
    vertices' indices, and for each new vertex its place along the run (metres from the run's start) and its
    distance out from the seam, for place_strip."""
    lengths, _, closed = boundary_chain(piece, chain)
    strip, along, out = _strip(lengths, closed, width, fullness, h, warp=piece.warp)
    joined, to_new = sew(piece, chain, strip, strip.rings['inner'], tag=tag)
    new = np.setdiff1d(np.arange(strip.n_vertices), strip.rings['inner'])
    return joined, to_new[new], along[new], out[new]


def place_strip(X, host: Piece, chain, new, along, out, fullness, ripple=1.0, wave=None):
    """Starting positions for a strip sewn along `chain` of the piece `host` as it was before the strip was sewn on
    (flounce's new vertices, their places along the run and their distances out), given positions X for the host's
    vertices in an array sized for the joined piece: each new vertex lies out from the seam in the
    cloth's own plane there, lifted along the cloth's normal by a wave whose length of path takes up the strip's
    extra length (a strip laid flat would start crushed along its length). Returns X with the new rows filled."""
    chain = np.asarray(chain, np.int64)
    lengths, _, closed = boundary_chain(host, chain)
    n = len(chain)
    F = host.F
    third = {}
    for c0, c1, c2 in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        for a, b, c in zip(F[:, c0].tolist(), F[:, c1].tolist(), F[:, c2].tolist()):
            third[(a, b)] = c
    P = X[chain]
    nrm = np.zeros((n, 3))
    up = np.zeros((n, 3))
    for k in range(n if closed else n - 1):
        a, b = int(chain[k]), int(chain[(k + 1) % n])
        t = X[b] - X[a]
        t /= max(np.linalg.norm(t), 1e-12)
        w = X[third[(a, b)]] - 0.5 * (X[a] + X[b])
        o = -(w - (w @ t) * t)
        o /= max(np.linalg.norm(o), 1e-12)
        for v in (k, (k + 1) % n):
            nrm[v] += o
            up[v] += np.cross(t, o)
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-12)
    up /= np.maximum(np.linalg.norm(up, axis=1, keepdims=True), 1e-12)
    s = np.r_[0.0, np.cumsum(lengths)]
    L = s[-1]
    sv = s[:-1] if closed else s
    u = np.mod(along, L) if closed else np.clip(along, 0.0, L)
    k0 = np.clip(np.searchsorted(sv, u, side='right') - 1, 0, n - 1)
    k1 = (k0 + 1) % n if closed else np.minimum(k0 + 1, n - 1)
    seg = np.where(k1 > k0, sv[k1] - sv[k0], L - sv[k0]) if closed else np.maximum(sv[k1] - sv[k0], 1e-12)
    f = np.clip((u - sv[k0]) / np.maximum(seg, 1e-12), 0.0, 1.0)[:, None]
    base = (1 - f) * P[k0] + f * P[k1]
    o = (1 - f) * nrm[k0] + f * nrm[k1]
    z = (1 - f) * up[k0] + f * up[k1]
    width = float(out.max())
    wave = wave or max(0.06, 0.8 * width)
    waves = max(1, int(round(L / wave)))
    lam = L / waves
    # the outer edge is `full` times the seam's length there: a sine of amplitude (lam / pi) sqrt(full - 1) has it
    full = 1.0 + (out / width) * (fullness - 1.0)
    amp = ripple * (lam / math.pi) * np.sqrt(np.maximum(full - 1.0, 0.0)) * 0.7
    Y = X.copy()
    Y[new] = base + out[:, None] * o + (amp * np.sin(2 * math.pi * u / lam))[:, None] * z
    return Y


def along_chain(values, host: Piece, chain, along):
    """Values given at a run's vertices, read at places `along` the run (metres from its start), between vertices."""
    chain = np.asarray(chain, np.int64)
    lengths, _, closed = boundary_chain(host, chain)
    s_ = np.r_[0.0, np.cumsum(lengths)]
    v = np.asarray(values, float)
    if closed:
        v = np.concatenate([v, v[:1]])
        u = np.mod(along, s_[-1])
    else:
        u = np.clip(along, 0.0, s_[-1])
    return np.stack([np.interp(u, s_, v[:, k]) for k in range(v.shape[1])], 1)


def gather(x, depth, seams, pleat=0.03, taper=0.05):
    """Where a pattern's points start when runs of its top edge are gathered. x is each point's place along the edge
    and depth its distance from it; seams lists (x0, length, fullness) for each gathered run: `length` of edge from
    x0 sewn into length / fullness. Returns each point's place along the gathered edge and its lift off the sheet.

    The cloth under a gathered run starts folded as an accordion at every depth: drawn together along the edge by the
    run's fullness and lifted to either side of the sheet in pleats about `pleat` of cloth wide, which together keep
    each line of the cloth at its cut length. At the seam itself every point lies on the seam, so the pleats' lift
    grows from nothing over the first `taper` of depth, and only that margin starts crushed. (Letting the gathers
    fan back out to the cut width away from the seam instead slants every line of the cloth beyond the seam; two
    seams 0.24 and 0.30 m long drawn in four- and fivefold started the cloth beyond them stretched by 68%.)"""
    x = np.asarray(x, float)
    depth = np.asarray(depth, float)
    along = x.copy()
    lift = np.zeros_like(x)
    t = np.clip(depth / taper, 0.0, 1.0)
    grow = t * t * (3 - 2 * t)
    for x0, length, full in seams:
        along -= (1.0 - 1.0 / full) * np.clip(x - x0, 0.0, length)
        n = max(2, 2 * int(round(length / (2 * pleat))))        # half-pleats, an even number: the run ends as it began
        w = length / n
        u = np.clip(x - x0, 0.0, length) / w
        tri = 1.0 - np.abs(np.mod(u, 2.0) - 1.0)                # 0 at the run's ends and every second fold, 1 between
        lift += grow * w * math.sqrt(max(1.0 - 1.0 / full ** 2, 0.0)) * (tri - 0.5) * ((x > x0) & (x < x0 + length))
    return along, lift


def edge_fields(piece: Piece, pinned=()):
    """For every vertex: its distance through the cloth (along mesh edges at their rest lengths) from the nearest free
    edge, its place along that edge (metres from the start of the edge's run) and that run's whole length. A free
    edge is the piece's boundary less its pinned vertices; a sewn seam is no edge. The renderer draws a border from
    these: a trim's depth from the first, its repeat from the others. Vertices of a piece without a free edge get a
    distance of 9 m."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra
    F, UV, V = piece.F, piece.UV, piece.n_vertices
    pinned = np.asarray(list(pinned), np.int64)
    I, J, W = [], [], []
    for c0, c1 in ((0, 1), (1, 2), (2, 0)):
        I.append(F[:, c0])
        J.append(F[:, c1])
        W.append(np.linalg.norm(UV[:, c1] - UV[:, c0], axis=1))
    I, J, W = np.concatenate(I), np.concatenate(J), np.concatenate(W)
    und = {}
    for a, b, w in zip(I.tolist(), J.tolist(), W.tolist()):
        und[(min(a, b), max(a, b))] = w
    free = np.zeros(V, bool)
    free[boundary_vertices(F)] = True
    free[pinned] = False
    dist = np.full(V, 9.0)
    place = np.zeros(V)
    run = np.zeros(V)
    if not free.any():
        return dist, place, run
    keys = np.array(list(und.keys()))
    g = coo_matrix((np.array(list(und.values())), (keys[:, 0], keys[:, 1])), shape=(V, V)).tocsr()
    src = np.where(free)[0]
    d, _, nearest = dijkstra(g, directed=False, indices=src, min_only=True, return_predecessors=True)
    # the free edge's runs: directed boundary edges between free vertices, chained
    have = set(zip(I.tolist(), J.tolist()))
    nxt = {a: b for a, b in have if (b, a) not in have and free[a] and free[b]}
    prev = {b: a for a, b in nxt.items()}
    s_at = np.zeros(V)
    len_at = np.zeros(V)
    seen = set()
    for start in src.tolist():
        if start in seen:
            continue
        a = start
        while a in prev and prev[a] != start and prev[a] not in seen:      # back to the run's first vertex
            a = prev[a]
        chain, s = [a], [0.0]
        seen.add(a)
        while chain[-1] in nxt and nxt[chain[-1]] not in seen:
            b = nxt[chain[-1]]
            s.append(s[-1] + und[(min(chain[-1], b), max(chain[-1], b))])
            chain.append(b)
            seen.add(b)
        total = s[-1]
        if chain[-1] in nxt and nxt[chain[-1]] == chain[0]:                 # a closed run
            total += und[(min(chain[-1], chain[0]), max(chain[-1], chain[0]))]
        s_at[chain] = s
        len_at[chain] = total
    ok = np.isfinite(d) & (nearest >= 0)
    dist[ok] = d[ok]
    place[ok] = s_at[nearest[ok]]
    run[ok] = len_at[nearest[ok]]
    return dist, place, run
