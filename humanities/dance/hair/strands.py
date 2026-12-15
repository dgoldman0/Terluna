"""Loose hair as strands: inextensible rods with bending stiffness and a natural shape, pinned at the scalp, moving in
air, pressing on one another and on the body.

Each simulated strand (a guide) stands for a lock of real hairs and moves as one representative hair of it: its mass
per length and bending stiffness are one fibre's (physics.py), so its fall, swing and droop are a hair's own. The
number of hairs it stands for enters only where hairs act together: the air's shielding and the hair's packing.

State and step (XPBD with small steps, one pass of each constraint per substep):

- Stretch: neighbouring points stay a segment apart (two colours), and no point is farther from its root than its
  length along the strand, which stops the slow stretch a chain solved by passes would show.
- Bending, twisting and natural shape: a Cosserat rod in positions and orientations (Kugelstadt and Schoemer 2016).
  Each segment carries a quaternion whose third axis is held to the segment's direction, and neighbouring segments'
  relative rotation (the discrete Darboux vector, 2/l times the vector part of conj(q[i]) q[i+1]) is held to its
  value in the natural shape with stiffness EI about the two bending axes and GJ about the strand's own axis: the
  energy is the rod's 1/2 (Omega - Omega0) K (Omega - Omega0) per length. The orientations carry no momentum of their
  own (a hair's rotational inertia about its axis is nothing beside its points' masses): they follow the points and
  one another within each substep. A first form that held each point's second difference to a target carried in a
  twist-free frame from the root exerted a net torque whenever a curl was off its shape, and its ringlets wound
  tighter as the step was refined; it is gone.
- Air: each point feels a cylinder's drag across its length and half of it along, at its own Reynolds number, times
  the shielding of the hair around it (physics.shielding), found from the hair's projected area along each axis of a
  grid that moves with the head. Applied semi-implicitly.
- Hair on hair: on the same grid, van Wyk's pressure K E (phi^3 - phi0^3) pushes hair out of cells packed beyond
  phi0, and each point's velocity relaxes toward the hair's mean velocity in its cell at a rate that grows with the
  packing (friction between hairs; `friction_time` at the packing phi0 is an estimate).
- Body: signed-distance grids of the rendered skin, one per body segment and moving rigidly with it, push points out
  to a clearance and take the sliding along the skin with Coulomb friction.

Units SI; frame the dance's (z up). torch, on the GPU when there is one.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import torch
import torch.nn.functional as F

from ..garment.cloth import MOON, World
from .physics import AIR_VISCOSITY, BLUFF_CD, HAIR, Bulk, Fibre


@dataclass
class Settings:
    dt: float = 1.0 / 1200.0
    cell: float = 0.0125               # m, the hair grid's cell
    grid_n: int = 112                  # cells along each side (1.4 m)
    clearance: float = 0.0015          # m, hair's distance off the skin
    skin_friction: float = 0.4
    max_push: float = 0.006            # m, the most the skin moves a point out in one substep (7 m/s)
    friction_time: float = 0.06        # s, hair-on-hair velocity relaxation at the packing phi0 (estimate)
    phi_cap: float = 0.10              # packing beyond which the pressure stops rising (keeps the step stable)
    bend_sweeps: int = 2               # passes of the direction and bending-twisting constraints per substep
    twist_ratio: float = 0.4           # GJ / EI: hair twists more easily than it bends (estimate)
    frame_weight: float = 0.1          # a segment's inverse rotational inertia in units of 1 / (m l^2). A thin rod's
                                       # is 3; at 3 the two rod constraints trade corrections too slowly and a clamped
                                       # hair droops 1.3 to 3.3 times too far, at 0.1 within 1% (5 to 10 mm segments)
    stretch_sweeps: int = 2            # passes of the length constraints, before and again after the skin
    extra_damping_time: float = 0.0    # s, velocity decay used only while the hair is first laid (0: none)
    max_speed: float = 40.0            # m/s, a guard


def qmul(a, b):
    aw, ax, ay, az = a.unbind(-1)
    bw, bx, by, bz = b.unbind(-1)
    return torch.stack([aw * bw - ax * bx - ay * by - az * bz, aw * bx + ax * bw + ay * bz - az * by,
                        aw * by - ax * bz + ay * bw + az * bx, aw * bz + ax * by - ay * bx + az * bw], -1)


def qrot(q, v):
    shape = torch.broadcast_shapes(q.shape[:-1], v.shape[:-1])
    q, v = q.expand(shape + (4,)), v.expand(shape + (3,))
    w, u = q[..., :1], q[..., 1:]
    t = 2.0 * torch.cross(u, v, dim=-1)
    return v + w * t + torch.cross(u, t, dim=-1)


def qconj(q):
    return torch.cat([q[..., :1], -q[..., 1:]], -1)


def unit(v, eps=1e-12):
    return v / v.norm(dim=-1, keepdim=True).clamp_min(eps)


def quat_from_frame(d1, d2, d3):
    """Quaternions (w first) of the rotations whose columns are d1, d2, d3 (numpy, any leading shape)."""
    m00, m11, m22 = d1[..., 0], d2[..., 1], d3[..., 2]
    w = np.sqrt(np.maximum(0.0, 1 + m00 + m11 + m22)) / 2
    x = np.sqrt(np.maximum(0.0, 1 + m00 - m11 - m22)) / 2
    y = np.sqrt(np.maximum(0.0, 1 - m00 + m11 - m22)) / 2
    z = np.sqrt(np.maximum(0.0, 1 - m00 - m11 + m22)) / 2
    x = np.copysign(x, d2[..., 2] - d3[..., 1])
    y = np.copysign(y, d3[..., 0] - d1[..., 2])
    z = np.copysign(z, d1[..., 1] - d2[..., 0])
    q = np.stack([w, x, y, z], -1)
    return q / np.linalg.norm(q, axis=-1, keepdims=True)


def turn_coefficients(k1, k2, l0):
    """A point's natural second difference, in units of the segment length, as coefficients of the segment before it
    and that segment's frame vectors: the next segment is the one before turned by the angle l kappa toward the
    curvature's direction, so the difference is (cos - 1) t + sin (k1 u + k2 v) / kappa."""
    kappa = np.sqrt(k1 * k1 + k2 * k2)
    ang = l0 * kappa
    sinc = np.where(kappa > 1e-9, np.sin(ang) / np.maximum(kappa, 1e-9), l0)
    return np.cos(ang) - 1.0, sinc * k1, sinc * k2


def lay_strands(root, t0, u0, k1, k2, l0, droop=0.0, with_frames=False):
    """Points of strands in their natural shape (numpy): root (G, 3), unit root direction t0 and frame vector u0
    (perpendicular to t0), natural curvatures k1, k2 (G, P) at the points (entries 0, 1 and P-1 unused). `droop`
    bends each new segment a little toward -z, for a first lay that already hangs. With `with_frames`, also each
    segment's orientation (G, P-1, 4): its third axis along the segment, its first the frame vector carried without
    twist from u0, so the natural shape has the given curvatures and no twist."""
    G, P = k1.shape
    x = np.zeros((G, P, 3))
    x[:, 0] = root
    x[:, 1] = root + l0 * t0
    t, u = t0.copy(), u0.copy()
    frames = [quat_from_frame(u, np.cross(t, u), t)]
    for i in range(1, P - 1):
        v = np.cross(t, u)
        at, au, av = turn_coefficients(k1[:, i], k2[:, i], l0)
        d = t + at[:, None] * t + au[:, None] * u + av[:, None] * v       # the last segment turned by l kappa
        d[:, 2] -= droop
        d /= np.linalg.norm(d, axis=1, keepdims=True)
        x[:, i + 1] = x[:, i] + l0 * d
        u = u - ((u * d).sum(1) / (1.0 + (t * d).sum(1)).clip(1e-6))[:, None] * (t + d)
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        t = d
        frames.append(quat_from_frame(u, np.cross(t, u), t))
    return (x, np.stack(frames, 1)) if with_frames else x


class Hair:
    def __init__(self, root, t0, u0, k1, k2, l0, world: World = MOON, fibre: Fibre = HAIR, bulk: Bulk | None = None,
                 hairs_per_guide=1.0, head_origin=(0.0, 0.0, 0.0), colliders=(), segment_origins=None,
                 settings: Settings | None = None, device=None, x0=None, pin_roots=True, hold_rest=None, hold_n=None):
        """root, t0, u0 in the head's rest frame (the dance's rest pose); colliders: (segment index, grid origin (3),
        spacing, array (4, nx, ny, nz) of distance and its gradient in rest coordinates); segment_origins (S, 3).
        hold_rest (G, H, 3) and hold_n (G,): hair that is tied back. A strand's first hold_n points are held where
        hold_rest puts them in the head's rest frame (a path over the scalp to the tie), and move with the head; the
        strand is free from its last held point on."""
        self.dev = torch.device(device or ('cuda' if torch.cuda.is_available() else 'cpu'))
        f32 = dict(dtype=torch.float32, device=self.dev)
        self.set, self.world, self.fibre, self.bulk = settings or Settings(), world, fibre, bulk
        self.G, self.P = k1.shape
        self.l0 = float(l0)
        self.root, self.t0, self.u0 = (torch.as_tensor(np.asarray(a), **f32) for a in (root, t0, u0))
        _, q_rest = lay_strands(np.asarray(root, float), np.asarray(t0, float), np.asarray(u0, float), np.asarray(k1, float),
                                np.asarray(k2, float), l0, with_frames=True)
        self.q_rest = torch.as_tensor(q_rest, **f32)                              # (G, P-1, 4), in the head's rest frame
        self.darboux = qmul(qconj(self.q_rest[:, :-1]), self.q_rest[:, 1:])       # the natural relative rotations
        self.head_origin = torch.as_tensor(np.asarray(head_origin, float), **f32)
        self.hairs = float(hairs_per_guide)
        x = lay_strands(np.asarray(root), np.asarray(t0), np.asarray(u0), np.asarray(k1), np.asarray(k2), l0) if x0 is None else x0
        self.x = torch.as_tensor(np.asarray(x), **f32)
        self.v = torch.zeros_like(self.x)
        self.w = torch.ones(self.G, self.P, 1, **f32)                 # inverse mass, in units of one point's
        if pin_roots:
            self.w[:, :2] = 0.0
        self.pin = pin_roots
        self.arc = torch.arange(self.P, **f32) * self.l0
        self.lam = fibre.linear_density
        m = self.lam * self.l0                                                     # one point's mass, kg
        self.wq = (settings or Settings()).frame_weight / self.l0 ** 2   # a segment's inverse rotational inertia, per point mass
        ei = fibre.bending_stiffness
        k = torch.tensor([ei, ei, (settings or Settings()).twist_ratio * ei], **f32)
        self.alpha_bt = (self.l0 / (4.0 * k)) * m                                 # compliances, times the point's mass
        self.wq_seg = torch.full((self.G, self.P - 1, 1), self.wq, **f32)
        if pin_roots:
            self.wq_seg[:, 0] = 0.0
        self.hold = None
        if hold_rest is not None:
            H = int(np.asarray(hold_rest).shape[1])
            n = torch.as_tensor(np.asarray(hold_n), device=self.dev)
            self.hold = torch.as_tensor(np.asarray(hold_rest), **f32)
            self.hold_mask = (torch.arange(H, device=self.dev)[None] < n[:, None])[..., None]            # (G, H, 1)
            self.hold_seg = (torch.arange(H - 1, device=self.dev)[None] < (n[:, None] - 1))[..., None]   # (G, H-1, 1)
            self.w[:, :H] = torch.where(self.hold_mask, torch.zeros_like(self.w[:, :H]), self.w[:, :H])
            self.wq_seg[:, :H - 1] = torch.where(self.hold_seg, torch.zeros_like(self.wq_seg[:, :H - 1]),
                                                 self.wq_seg[:, :H - 1])
            # a held segment's frame: its natural one turned by the least rotation onto the segment as it is held
            qn = self.q_rest[:, :H - 1]
            seg = unit(self.hold[:, 1:] - self.hold[:, :-1])
            d3 = qrot(qn, torch.tensor([0.0, 0.0, 1.0], device=self.dev).expand(self.G, H - 1, 3))
            r = torch.cat([1.0 + (d3 * seg).sum(-1, keepdim=True), torch.cross(d3, seg, dim=-1)], -1)
            flip = r.norm(dim=-1, keepdim=True) < 1e-6
            r = torch.where(flip, torch.tensor([0.0, 1.0, 0.0, 0.0], device=self.dev).expand_as(r), r)
            self.q_hold = unit(qmul(unit(r), qn))
            # each tied strand's last held point, and every later point's length of hair from it
            self.hold_idx = (n - 1).clamp_min(0).reshape(self.G, 1, 1).expand(self.G, 1, 3)
            self.hold_arc = ((torch.arange(self.P, device=self.dev)[None] - (n[:, None] - 1)).clamp_min(0)
                             * self.l0).to(torch.float32)[..., None]
            self.hold_arc = torch.where((n > 0).reshape(self.G, 1, 1), self.hold_arc, torch.full_like(self.hold_arc, 1e9))
        self.col = []
        for seg, origin, h, arr in colliders:
            g = torch.as_tensor(np.asarray(arr), **f32).permute(0, 3, 2, 1)[None]     # (1, 4, nz, ny, nx)
            self.col.append((int(seg), torch.as_tensor(np.asarray(origin, float), **f32), float(h),
                             torch.as_tensor(np.array(arr.shape[1:], float) - 1.0, **f32), g))
        self.seg_origin = None if segment_origins is None else torch.as_tensor(np.asarray(segment_origins), **f32)
        self.head_pos = self.head_origin.clone()
        self.head_quat = torch.tensor([1.0, 0.0, 0.0, 0.0], **f32)
        self.pose = None
        self.gravity = None              # an override of the world's, for combing the hair down before a run
        self.time = 0.0
        self.reset_frames()

    def reset_frames(self):
        """Segment orientations for the points as they are: the natural ones, turned with the head and then each by
        the least rotation that brings its third axis onto its segment."""
        q = qmul(self.head_quat.expand(self.G, self.P - 1, 4), self.q_rest)
        d3 = qrot(q, torch.tensor([0.0, 0.0, 1.0], device=self.dev).expand(self.G, self.P - 1, 3))
        seg = unit(self.x[:, 1:] - self.x[:, :-1])
        r = torch.cat([1.0 + (d3 * seg).sum(-1, keepdim=True), torch.cross(d3, seg, dim=-1)], -1)
        flip = r.norm(dim=-1, keepdim=True) < 1e-6                                 # opposite: turn about any normal
        r = torch.where(flip, torch.tensor([0.0, 1.0, 0.0, 0.0], device=self.dev).expand_as(r), r)
        self.q = unit(qmul(unit(r), q))

    # ------------------------------------------------------------------------------------------------- the body
    def set_pose(self, pos, quat, head_index):
        """Segment positions (S, 3) and quaternions (S, 4, w first) at the end of the coming substep."""
        f32 = dict(dtype=torch.float32, device=self.dev)
        pos, quat = torch.as_tensor(pos, **f32), torch.as_tensor(quat, **f32)
        self.pose_prev = self.pose if self.pose is not None else (pos, quat)
        self.pose = (pos, quat)
        self.head_pos, self.head_quat = pos[head_index], quat[head_index]

    def _roots(self):
        r = self.head_pos + qrot(self.head_quat, self.root - self.head_origin)
        t = qrot(self.head_quat, self.t0)
        return r, t, qrot(self.head_quat, self.u0)

    # ------------------------------------------------------------------------------------------------- the grid
    def _grid(self, x, v):
        s = self.set
        n, h = s.grid_n, s.cell
        org = self.head_pos - 0.5 * n * h
        g = ((x - org) / h - 0.5).reshape(-1, 3)
        i0 = torch.floor(g).long()
        f = g - i0
        i0 = i0.clamp(0, n - 2)
        f = f.clamp(0.0, 1.0)
        length = self.hairs * self.l0                                 # hair length each point stands for
        mass = torch.zeros(n * n * n, device=self.dev)
        mom = torch.zeros(n * n * n, 3, device=self.dev)
        vv = v.reshape(-1, 3)
        idx, wts = [], []
        for dx in (0, 1):
            for dy in (0, 1):
                for dz in (0, 1):
                    wgt = ((f[:, 0] if dx else 1 - f[:, 0]) * (f[:, 1] if dy else 1 - f[:, 1])
                           * (f[:, 2] if dz else 1 - f[:, 2]))
                    k = ((i0[:, 0] + dx) * n + (i0[:, 1] + dy)) * n + (i0[:, 2] + dz)
                    mass.index_add_(0, k, wgt * length)
                    mom.index_add_(0, k, (wgt * length)[:, None] * vv)
                    idx.append(k)
                    wts.append(wgt)
        idx, wts = torch.stack(idx, 1), torch.stack(wts, 1)           # (N, 8)
        gather = lambda field: (field[idx] * wts.reshape(wts.shape + (1,) * (field.dim() - 1))).sum(1)
        phi = (mass * (self.fibre.area / h ** 3)).reshape(n, n, n)
        vbar = mom / mass.clamp_min(1e-9)[:, None]
        out = dict(phi=gather(phi.reshape(-1)), vbar=gather(vbar))
        # coverage along each axis: the hair's projected area per frontal area through the whole grid
        cov = mass.reshape(n, n, n) * (self.fibre.diameter / h ** 2)
        tx = cov.sum(0, keepdim=True).expand(n, n, n).reshape(-1)
        ty = cov.sum(1, keepdim=True).expand(n, n, n).reshape(-1)
        tz = cov.sum(2, keepdim=True).expand(n, n, n).reshape(-1)
        out['cover'] = torch.stack([gather(tx), gather(ty), gather(tz)], 1)
        if self.bulk is not None:
            p = self.bulk.k * self.fibre.modulus * (phi.clamp(max=s.phi_cap) ** 3 - self.bulk.phi0 ** 3).clamp_min(0.0)
            gp = torch.stack(torch.gradient(p, spacing=h), -1).reshape(-1, 3)
            out['grad_p'] = gather(gp)
        return out

    # ------------------------------------------------------------------------------------------------- one substep
    def step(self, dt=None):
        s = self.set
        dt = dt or s.dt
        x, v = self.x, self.v
        G, P = self.G, self.P
        rho, d, lam = self.world.air_density, self.fibre.diameter, self.lam
        grid = self._grid(x, v)
        # forces on the velocity: gravity, the hair's pressure, friction between hairs, air
        v = v.clone()
        v[..., 2] -= (self.world.gravity if self.gravity is None else self.gravity) * dt
        phi = grid['phi'].reshape(G, P, 1)
        if self.bulk is not None:
            a = -grid['grad_p'].reshape(G, P, 3) / (self.fibre.density * phi.clamp_min(self.bulk.phi0))
            a = a * (0.2 * s.cell / dt ** 2 / a.norm(dim=-1, keepdim=True).clamp_min(1e-9)).clamp(max=1.0)
            v = v + a * dt
            rate = (phi / self.bulk.phi0).clamp(max=4.0) / s.friction_time
            v = v + (grid['vbar'].reshape(G, P, 3) - v) * (1.0 - torch.exp(-dt * rate))
        seg = unit(x[:, 1:] - x[:, :-1])
        tan = unit(torch.cat([seg[:, :1], seg[:, 1:] + seg[:, :-1], seg[:, -1:]], 1))
        speed = v.norm(dim=-1, keepdim=True).clamp_min(1e-4)
        re = rho * speed * d / AIR_VISCOSITY
        cd = 1.0 + 10.0 / re ** (2.0 / 3.0)
        vh = v / speed
        cover = (grid['cover'].reshape(G, P, 3) * vh * vh).sum(-1, keepdim=True)
        c_n = 0.5 * rho * speed * d * cd / (1.0 + cover * cd / BLUFF_CD) / lam        # 1/s
        v_t = (v * tan).sum(-1, keepdim=True) * tan
        v = (v - v_t) / (1.0 + c_n * dt) + v_t / (1.0 + 0.5 * c_n * dt)
        if s.extra_damping_time > 0:
            v = v * math.exp(-dt / s.extra_damping_time)
        v = v * (s.max_speed / v.norm(dim=-1, keepdim=True).clamp_min(s.max_speed))
        y = x + v * dt * (self.w > 0)
        if self.pin:
            r, t0, u0 = self._roots()
            y[:, 0] = r
            y[:, 1] = r + self.l0 * t0
        else:
            t0, u0 = self.t0, self.u0
        if self.hold is not None:
            H = self.hold.shape[1]
            held = self.head_pos + qrot(self.head_quat, self.hold - self.head_origin)
            y[:, :H] = torch.where(self.hold_mask, held, y[:, :H])
        w = self.w
        # the rod: segment orientations to their segments, and neighbouring orientations to their natural relation
        q = self.q
        if self.pin:
            q = torch.cat([qmul(self.head_quat.expand(G, 1, 4), self.q_rest[:, :1]), q[:, 1:]], 1)
        if self.hold is not None:
            qh = qmul(self.head_quat.expand(G, H - 1, 4), self.q_hold)
            q = torch.cat([torch.where(self.hold_seg, qh, q[:, :H - 1]), q[:, H - 1:]], 1)
        wq = self.wq_seg
        at = (self.alpha_bt / dt ** 2).reshape(1, 1, 3)
        lam = torch.zeros(G, P - 2, 3, device=self.dev)
        l0 = self.l0
        for sweep in range(s.bend_sweeps):
            for colour in (0, 1):                                              # segments i: points i, i+1 and q[i]
                i = torch.arange(colour, P - 1, 2, device=self.dev)
                qi = q[:, i]
                qw, qx, qy, qz = qi.unbind(-1)
                d3 = torch.stack([2 * (qx * qz + qw * qy), 2 * (qy * qz - qw * qx), qw * qw - qx * qx - qy * qy + qz * qz], -1)
                gam = (y[:, i + 1] - y[:, i]) / l0 - d3
                gam = gam / ((w[:, i] + w[:, i + 1]) / l0 + 4.0 * l0 * wq[:, i] + 1e-9)
                y[:, i] = y[:, i] + w[:, i] * gam
                y[:, i + 1] = y[:, i + 1] - w[:, i + 1] * gam
                e3bar = torch.stack([qz, -qy, qx, -qw], -1)
                dq = qmul(torch.cat([torch.zeros_like(gam[..., :1]), gam], -1), e3bar) * (2.0 * l0 * wq[:, i])
                q[:, i] = unit(qi + dq)
            for colour in (0, 1):                                              # pairs j: q[j], q[j+1]
                j = torch.arange(colour, P - 2, 2, device=self.dev)
                if len(j) == 0:
                    continue
                q0, q1 = q[:, j], q[:, j + 1]
                om = qmul(qconj(q0), q1)
                rest = self.darboux[:, j]
                minus, plus = om - rest, om + rest
                om = torch.where((minus * minus).sum(-1, keepdim=True) > (plus * plus).sum(-1, keepdim=True), plus, minus)
                c = (om[..., 1:] + at * lam[:, j]) / (wq[:, j] + wq[:, j + 1] + at)
                lam[:, j] = lam[:, j] - c
                cq = torch.cat([torch.zeros_like(c[..., :1]), c], -1)
                q[:, j] = unit(q0 + wq[:, j] * qmul(q1, cq))
                q[:, j + 1] = unit(q1 - wq[:, j + 1] * qmul(q0, cq))
        self.q = q
        y = self._stretch(y)
        y = self._collide(y, x, dt)
        y = self._stretch(y)
        if self.pin:                                                       # no point beyond its length from the root
            dr = y - y[:, :1]
            dist = dr.norm(dim=-1, keepdim=True).clamp_min(1e-9)
            y = torch.where((dist > self.arc[None, :, None]) & (w > 0), y[:, :1] + dr * (self.arc[None, :, None] / dist), y)
        if self.hold is not None:                                          # nor, tied back, beyond it from the tie
            dr = y - self.hold_last(y)
            dist = dr.norm(dim=-1, keepdim=True).clamp_min(1e-9)
            y = torch.where((dist > self.hold_arc) & (w > 0), y - dr * (1.0 - self.hold_arc / dist), y)
        self.v = (y - x) / dt
        self.x = y
        self.time += dt

    def _stretch(self, y):
        w = self.w
        for colour in (0, 1) * self.set.stretch_sweeps:
            i = torch.arange(colour, self.P - 1, 2, device=self.dev)
            dvec = y[:, i + 1] - y[:, i]
            dist = dvec.norm(dim=-1, keepdim=True).clamp_min(1e-9)
            corr = dvec * ((dist - self.l0) / dist / (w[:, i] + w[:, i + 1]).clamp_min(1e-9))
            y[:, i] = y[:, i] + w[:, i] * corr
            y[:, i + 1] = y[:, i + 1] - w[:, i + 1] * corr
        return y

    def _collide(self, y, x_old, dt):
        if not self.col or self.pose is None:
            return y
        s = self.set
        pos, quat = self.pose
        pos0, quat0 = self.pose_prev
        flat = y.reshape(-1, 3)
        old = x_old.reshape(-1, 3)
        free = (self.w.reshape(-1, 1) > 0)
        for seg, origin, h, size, grid in self.col:
            o = self.seg_origin[seg]
            local = qrot(qconj(quat[seg]), flat - pos[seg]) + o
            gc = (local - origin) / h
            inside = ((gc > 0) & (gc < size)).all(-1, keepdim=True)
            if not bool(inside.any()):
                continue
            samp = F.grid_sample(grid, (2.0 * gc / size - 1.0).reshape(1, -1, 1, 1, 3), mode='bilinear',
                                 padding_mode='border', align_corners=True).reshape(4, -1).T
            pen = (s.clearance - samp[:, :1]).clamp(0.0, s.max_push) * inside * free
            nrm = qrot(quat[seg], unit(samp[:, 1:]))
            flat = flat + pen * nrm
            # sliding along the skin over this substep, relative to the skin's own motion there
            body_before = pos0[seg] + qrot(quat0[seg], local - o)
            rel = (flat - old) - (flat - body_before)
            rel_t = rel - (rel * nrm).sum(-1, keepdim=True) * nrm
            flat = flat - rel_t * (s.skin_friction * pen / rel_t.norm(dim=-1, keepdim=True).clamp_min(1e-9)).clamp(max=1.0)
        return flat.reshape(y.shape)

    def skin_distance(self):
        """Each point's signed distance to the skin now (the least over the segments' grids), metres."""
        pos, quat = self.pose
        flat = self.x.reshape(-1, 3)
        best = torch.full((len(flat), 1), 1.0, device=self.dev)
        for seg, origin, h, size, grid in self.col:
            local = qrot(qconj(quat[seg]), flat - pos[seg]) + self.seg_origin[seg]
            gc = (local - origin) / h
            inside = ((gc > 0) & (gc < size)).all(-1, keepdim=True)
            samp = F.grid_sample(grid, (2.0 * gc / size - 1.0).reshape(1, -1, 1, 1, 3), mode='bilinear',
                                 padding_mode='border', align_corners=True).reshape(4, -1).T
            best = torch.minimum(best, torch.where(inside, samp[:, :1], torch.ones_like(best)))
        return best.reshape(self.G, self.P)

    def hold_last(self, y):
        return torch.gather(y, 1, self.hold_idx)

    def stretch_error(self):
        dist = (self.x[:, 1:] - self.x[:, :-1]).norm(dim=-1)
        return float((dist / self.l0 - 1.0).abs().max())
