"""Loose hair: the closed-form quantities, and the strand solver against them."""
import math

import numpy as np
import pytest

torch = pytest.importorskip('torch')

from humanities.dance.garment.cloth import EARTH, MOON, World  # noqa: E402
from humanities.dance.hair import physics  # noqa: E402
from humanities.dance.hair.strands import Hair, Settings, lay_strands  # noqa: E402

SMALL = dict(grid_n=16)


def test_hair_holds_its_shape_over_twice_the_length_on_the_moon():
    lm, le = physics.elasto_gravity_length(MOON), physics.elasto_gravity_length(EARTH)
    assert lm == pytest.approx(0.104, abs=0.002) and le == pytest.approx(0.057, abs=0.002)
    assert lm / le == pytest.approx((EARTH.gravity / MOON.gravity) ** (1 / 3))


def test_one_hair_settles_far_slower_than_a_lock_and_slower_on_the_moon():
    one_m, one_e = physics.settling_speed(MOON), physics.settling_speed(EARTH)
    assert one_m == pytest.approx(0.12, abs=0.01) and one_e == pytest.approx(0.44, abs=0.02)
    lock = physics.settling_speed(MOON, physics.lock_coverage(1000, 0.012))
    sheet = physics.settling_speed(MOON, physics.lock_coverage(100000, 0.30))
    assert one_m < lock < sheet
    # a thick sheet falls as a body with its face's drag: weight per frontal area = 1/2 rho C v^2
    weight = 100000 * physics.HAIR.linear_density * MOON.gravity / 0.30
    assert sheet == pytest.approx(math.sqrt(2 * weight / (MOON.air_density * physics.BLUFF_CD)), rel=0.05)


def straight(G, P):
    return np.zeros((G, P)), np.zeros((G, P))


def test_a_clamped_hair_droops_as_a_cantilever():
    P, l0 = 7, 0.01
    k1, k2 = straight(1, P)
    h = Hair(np.zeros((1, 3)), np.array([[1.0, 0, 0]]), np.array([[0.0, 0, 1]]), k1, k2, l0, MOON, device='cpu',
             settings=Settings(extra_damping_time=0.05, **SMALL))
    for _ in range(3000):
        h.step()
    # the chain's own small-deflection answer: hinges of stiffness EI / l at points 1..P-2 under the points' weights
    f = physics.HAIR.linear_density * MOON.gravity * l0
    n = P - 2
    moment = [f * l0 * sum(j - a for j in range(a + 1, n + 1)) for a in range(n)]
    theory = sum(m * l0 / physics.HAIR.bending_stiffness * (n - a) * l0 for a, m in enumerate(moment))
    beam = physics.HAIR.linear_density * MOON.gravity * (n * l0) ** 4 / (8 * physics.HAIR.bending_stiffness)
    droop = -float(h.x[0, -1, 2])
    assert droop == pytest.approx(theory, rel=0.1), (droop, theory)
    assert 1.0 < theory / beam < 2.0                   # five segments lump the load outward of a continuous beam's
    assert h.stretch_error() < 1e-3


def test_one_free_hair_falls_at_its_settling_speed():
    P, l0 = 9, 0.01
    k1, k2 = straight(1, P)
    h = Hair(np.array([[0.0, 0, 0]]), np.array([[1.0, 0, 0]]), np.array([[0.0, 0, 1]]), k1, k2, l0, MOON, device='cpu',
             settings=Settings(**SMALL), pin_roots=False)
    for _ in range(1800):
        h.head_pos = h.x.mean((0, 1))                 # the grid follows the falling hair
        h.step()
    speed = -float(h.v[0, :, 2].mean())
    assert speed == pytest.approx(physics.settling_speed(MOON), rel=0.15), speed


def test_a_curl_rests_in_its_natural_shape_without_gravity():
    P, l0 = 40, 0.005
    kappa, tau = 75.0, 25.0                             # a helix 12 mm in radius with a 25 mm pitch
    s = np.arange(P) * l0
    k1, k2 = (kappa * np.cos(tau * s))[None], (kappa * np.sin(tau * s))[None]
    root, t0, u0 = np.zeros((1, 3)), np.array([[0.0, 0, -1]]), np.array([[1.0, 0, 0]])
    x0 = lay_strands(root, t0, u0, k1, k2, l0)
    h = Hair(root, t0, u0, k1, k2, l0, World('none', 0.0, 1.4), device='cpu', settings=Settings(**SMALL))
    for _ in range(300):
        h.step()
    moved = float(np.abs(h.x[0].numpy() - x0[0]).max())
    assert moved < 5e-4, moved
    radius = np.linalg.norm(x0[0, 10:, :2] - x0[0, 10:, :2].mean(0), axis=1)
    assert 0.008 < radius.mean() < 0.016


def test_a_swung_strand_keeps_its_length():
    P, l0 = 46, 0.01
    k1, k2 = straight(4, P)
    root = np.array([[0.0, 0.01 * i, 0] for i in range(4)])
    t0 = np.tile([[1.0, 0, 0]], (4, 1))
    u0 = np.tile([[0.0, 0, 1]], (4, 1))
    h = Hair(root, t0, u0, k1, k2, l0, MOON, device='cpu', settings=Settings(**SMALL))
    worst = 0.0
    for k in range(1200):
        h.step()
        worst = max(worst, h.stretch_error())
    assert worst < 0.01, worst
    assert float(h.x[:, -1, 2].mean()) < -0.1         # it has begun to swing down under lunar gravity within a second


def test_a_ringlet_hangs_as_the_rod_energy_says_on_earth():
    """Against reference.py's minimum of the rod's energy: 0.254 m for this ringlet under Earth's gravity (0.160 m on
    the Moon, where one hair alone needs far longer than a test to settle through the air)."""
    from humanities.dance.hair.reference import shapes
    l0 = 0.0075
    k1, k2 = shapes(l0)['ringlet']
    h = Hair(np.zeros((1, 3)), np.array([[0.0, 0, -1]]), np.array([[1.0, 0, 0]]), k1[None], k2[None], l0, EARTH,
             device='cpu', settings=Settings(dt=1 / 2400, extra_damping_time=0.3, **SMALL))
    for _ in range(3 * 2400):
        h.step()
    assert -float(h.x[0, -1, 2]) == pytest.approx(0.254, rel=0.05)
    assert h.stretch_error() < 0.01


def test_tied_back_hair_keeps_its_path_and_hangs_from_the_tie():
    """A strand whose first points are held (hair taken back to a tie) keeps them where they are held as the head
    moves, keeps its length, and falls from its last held point."""
    P, l0, held = 40, 0.01, 8
    k1, k2 = straight(3, P)
    root = np.array([[0.0, 0.02 * i, 0.0] for i in range(3)])
    t0 = np.tile([[1.0, 0, 0]], (3, 1))
    u0 = np.tile([[0.0, 0, 1]], (3, 1))
    path = root[:, None, :] + (np.arange(held) * l0)[None, :, None] * np.array([1.0, 0.0, 0.0])   # held level
    x0 = root[:, None, :] + (np.arange(P) * l0)[None, :, None] * np.array([1.0, 0.0, 0.0])
    n = np.array([held, held, 0])                                                                   # the third is loose
    h = Hair(root, t0, u0, k1, k2, l0, MOON, device='cpu', settings=Settings(**SMALL), x0=x0, hold_rest=path, hold_n=n)
    shift = np.array([0.3, 0.0, 0.1], np.float32)
    pos, quat = np.zeros((1, 3), np.float32), np.array([[1.0, 0, 0, 0]], np.float32)
    worst = 0.0
    for k in range(2400):
        u = min(k / 900.0, 1.0)
        h.set_pose(pos + shift * (u * u * (3 - 2 * u)), quat, 0)          # the head eases 30 cm aside and stops
        h.step()
        worst = max(worst, h.stretch_error())
    x = h.x.numpy()
    assert np.allclose(x[:2, :held], path[:2] + shift, atol=1e-5)
    assert worst < 0.01, worst
    assert (x[:2, -1, 2] < x[:2, held - 1, 2] - 0.05).all()         # the free part droops from the tie
    assert x[2, held - 1, 2] < x[0, held - 1, 2] - 0.002             # where the loose strand has already drooped
