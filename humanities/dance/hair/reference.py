"""An independent answer for one clamped strand at rest under gravity, to hold the solver against.

    python -m humanities.dance.hair.reference          # a 45 cm ringlet and a 45 cm wave, hanging from a downward root

The strand is an inextensible chain of segments whose orientations are the unknowns; its energy is the rod's bending
and twisting energy about the natural shape plus the points' weight, and the answer is the orientation set that
minimises it (L-BFGS in double precision, with autograd's gradient). Nothing of the solver's stepping is used, only
its natural shape (strands.lay_strands) and the fibre's constants.

Results of 2 December 2026, hang being how far the tip ends below the root:

    ringlet (curvature 75 /m turning at 25 /m: 12 mm radius, 25 mm pitch), 7.5 mm segments:
        no gravity 0.039 m (the coil stands sideways from its root), Moon 0.160 m, Earth 0.254 m
    wave (curvature 45 /m, 7.5 cm long), 7.5 mm segments:
        no gravity 0.362 m, Moon 0.416 m, Earth 0.425 m

The solver settles to 0.253 m for the ringlet on Earth (within 1%); on the Moon one hair in still air is still
creeping toward its place after 8 s (0.150 m), as its settling speed of 0.12 m/s says it would.
"""
from __future__ import annotations

import math

import numpy as np
import torch

from ..garment.cloth import EARTH, MOON
from . import physics
from .strands import lay_strands


def _qmul(a, b):
    aw, ax, ay, az = a.unbind(-1)
    bw, bx, by, bz = b.unbind(-1)
    return torch.stack([aw * bw - ax * bx - ay * by - az * bz, aw * bx + ax * bw + ay * bz - az * by,
                        aw * by - ax * bz + ay * bw + az * bx, aw * bz + ax * by - ay * bx + az * bw], -1)


def hang(k1, k2, l0, gravity, twist_ratio=0.4, fibre=physics.HAIR):
    """How far below its root the tip of a strand ends, clamped pointing down, at its energy's minimum (m)."""
    f64 = dict(dtype=torch.float64)
    _, qr = lay_strands(np.zeros((1, 3)), np.array([[0.0, 0, -1]]), np.array([[1.0, 0, 0]]), k1[None], k2[None], l0,
                        with_frames=True)
    qr = torch.tensor(qr[0], **f64)
    conj = torch.tensor([1.0, -1, -1, -1], **f64)
    rest = _qmul(qr[:-1] * conj, qr[1:])
    ei = fibre.bending_stiffness
    K = torch.tensor([ei, ei, twist_ratio * ei], **f64)
    m = fibre.linear_density * l0
    free = qr[1:].clone().requires_grad_(True)
    opt = torch.optim.LBFGS([free], lr=0.5, max_iter=4000, tolerance_grad=1e-14, tolerance_change=1e-16,
                            history_size=50, line_search_fn='strong_wolfe')

    def energy():
        q = torch.cat([qr[:1], free / free.norm(dim=-1, keepdim=True)])
        w, x, y, z = q.unbind(-1)
        d3 = torch.stack([2 * (x * z + w * y), 2 * (y * z - w * x), w * w - x * x - y * y + z * z], -1)
        p = torch.cat([torch.zeros(1, 3, **f64), torch.cumsum(l0 * d3, 0)])
        om = _qmul(q[:-1] * conj, q[1:])
        om = om * torch.sign((om * rest).sum(-1, keepdim=True))
        return (2 / l0) * (K * (om[:, 1:] - rest[:, 1:]) ** 2).sum() + m * gravity * p[2:, 2].sum(), p

    def closure():
        opt.zero_grad()
        e, _ = energy()
        e.backward()
        return e

    for _ in range(5):
        opt.step(closure)
    return float(-energy()[1][-1, 2].detach())


def shapes(l0=0.0075, length=0.45):
    s = np.arange(int(round(length / l0)) + 1) * l0
    return dict(ringlet=(75 * np.cos(25 * s), 75 * np.sin(25 * s)),
                wave=(45 * np.sin(2 * math.pi * s / 0.075), np.zeros(len(s))))


if __name__ == '__main__':
    for name, (k1, k2) in shapes().items():
        print('%s: no gravity %.3f m, Moon %.3f m, Earth %.3f m' % (
            name, hang(k1, k2, 0.0075, 0.0), hang(k1, k2, 0.0075, MOON.gravity), hang(k1, k2, 0.0075, EARTH.gravity)))
