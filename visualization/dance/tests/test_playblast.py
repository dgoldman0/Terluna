"""The rough playback draws what is nearest, frames as the renderer's camera does, and writes its sheet and clip.

    python -m pytest visualization/dance/tests
"""
import json
import math

import numpy as np
import pytest

from humanities.dance.garment.body import Body
from visualization.dance import playblast as B


def test_the_camera_puts_its_target_at_the_centre_and_a_known_point_where_it_belongs():
    cam = B.Camera((5.5, 0.0, 1.1), (0.0, 0.0, 1.1), 640, 360)
    x, y, z = cam.project(np.array([[0.0, 0.0, 1.1], [0.0, 0.0, 2.1], [0.0, 1.0, 1.1]]))
    assert x[0] == pytest.approx(320) and y[0] == pytest.approx(180) and z[0] == pytest.approx(5.5)
    # the renderer's lens: half the picture's height is tan(HALF_VFOV) of the distance, 1.114 m at 5.5 m
    assert 180 - y[1] == pytest.approx(180 * 1.0 / (5.5 * math.tan(B.HALF_VFOV)))
    assert x[2] > 320 and y[2] == pytest.approx(180)                # +y is to the right of a camera looking along -x


def test_the_nearest_point_wins_each_pixel_whatever_the_order_drawn():
    cam = B.Camera((5.0, 0.0, 1.0), (0.0, 0.0, 1.0), 64, 36)
    near, far = np.array([[1.0, 0.0, 1.0]]), np.array([[-1.0, 0.0, 1.0]])
    red, blue = np.array([[255, 0, 0]], np.uint8), np.array([[0, 0, 255]], np.uint8)
    bg = np.zeros((36, 64, 3), np.uint8)
    a = B.rasterise([(near, red, 2), (far, blue, 2)], cam, bg)
    b = B.rasterise([(far, blue, 2), (near, red, 2)], cam, bg)
    assert (a == b).all() and tuple(a[18, 32]) == (255, 0, 0)
    assert a.reshape(-1, 3).any(1).sum() == 4                       # one 2 x 2 splat; the far point is hidden
    c = B.rasterise([(far, blue, 1)], cam, bg)
    assert tuple(c[18, 32]) == (0, 0, 255) and c.reshape(-1, 3).any(1).sum() == 1
    off = B.rasterise([(np.array([[0.0, 30.0, 1.0], [9.0, 0.0, 1.0]]), np.repeat(red, 2, 0), 2)], cam, bg)
    assert not off.any()                                            # out of frame, and behind the camera


def test_triangle_samples_cover_the_triangle_evenly():
    for n in (1, 2, 5):
        W = B.bary_samples(n)
        assert W.shape == (n * n, 3) and np.allclose(W.sum(1), 1.0) and (W > 0).all()
        assert np.allclose(W.mean(0), 1 / 3)


def test_capsule_points_lie_on_its_surface():
    a, b, r = np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 0.4]), 0.05
    P, N = B.capsule_points(a, b, r, r, 0.01)
    t = np.clip(P[:, 2] / 0.4, 0.0, 1.0)
    d = np.linalg.norm(P - (a + t[:, None] * (b - a)), axis=1)
    # no point lies outside the surface; the end spheres' inner halves lie inside it, where the depth buffer hides them
    assert d.max() <= r + 1e-9 and np.isclose(d, r, atol=1e-9).mean() > 0.8
    assert np.allclose(np.linalg.norm(N, axis=1), 1.0)
    assert len(P) > 0.8 * (2 * math.pi * r * 0.4 + 4 * math.pi * r * r) / 0.01 ** 2
    S, _ = B.capsule_points(a, a, 0.1, 0.1, 0.01)                   # a sphere
    assert np.allclose(np.linalg.norm(S, axis=1), 0.1)


def run_files(tmp, frames=4):
    """A standing body.json dancer with a green sheet held 0.4 m in front of the chest, as cloth files and a motion."""
    body = Body()
    n = len(body.names)
    quat = np.tile([1.0, 0.0, 0.0, 0.0], (frames, n, 1))
    pos = np.tile(body.origin, (frames, 1, 1))
    t = np.arange(frames) / 30.0
    np.savez(tmp / 'motion.npz', time=t, fps=30.0, segments=np.array(body.names), seg_pos=pos, seg_quat=quat,
             com=np.tile(body.origin[body.index['pelvis']], (frames, 1)))
    chest = body.origin[body.index['chest']] if 'chest' in body.index else body.origin[body.index['pelvis']] + [0, 0, 0.3]
    g = np.linspace(-0.15, 0.15, 7)
    yy, zz = np.meshgrid(g, g, indexing='ij')
    V = np.c_[np.full(49, chest[0] + 0.4), chest[1] + yy.ravel(), chest[2] + zz.ravel()]
    F = np.array([[i * 7 + j, (i + 1) * 7 + j, i * 7 + j + 1] for i in range(6) for j in range(6)]
                 + [[(i + 1) * 7 + j, (i + 1) * 7 + j + 1, i * 7 + j + 1] for i in range(6) for j in range(6)])
    cloth = tmp / 'cloth'
    cloth.mkdir()
    np.savez(cloth / 'motion__sheet__00_sheet.npz', faces=F, verts=np.tile(V, (frames, 1, 1)).astype(np.float32),
             time=t, edge=np.full(49, 1.0, np.float32),
             meta=json.dumps(dict(garment='sheet', render=dict(look='matte', color=[0.0, 0.9, 0.0]))))
    return cloth, tmp / 'motion.npz', chest


def test_a_sheet_in_front_of_the_body_hides_it_and_the_body_shows_beside_it(tmp_path):
    cloth, motion, chest = run_files(tmp_path)
    sc = B.Scene(cloth, motion, views=((0.0, 4.0), (180.0, 4.0)), tile=(320, 180))
    img = sc.frame(0)
    assert img.shape == (180, 640, 3)
    front, back = img[:, :320].astype(int), img[:, 320:].astype(int)
    cam = sc.camera(0, sc.views[0])
    x, y, _ = cam.project(np.array([[chest[0] + 0.4, chest[1], chest[2]]]))
    px = front[int(y[0]), int(x[0])]
    assert px[1] > 2 * px[0] and px[1] > 2 * px[2]                  # the sheet's green, seen from the front
    cam = sc.camera(0, sc.views[1])
    x, y, _ = cam.project(np.array([[chest[0] + 0.4, chest[1], chest[2]]]))
    px = back[int(y[0]), int(x[0])]
    assert px[0] > px[1] > px[2]                                    # from behind, the body's skin tone hides the sheet
    green = (front[..., 1] > 2 * front[..., 0]) & (front[..., 1] > 100)
    skin = (front[..., 0] > front[..., 1] + 15) & (front[..., 1] > front[..., 2] + 5)
    assert green.sum() > 200 and skin.sum() > 500


def test_the_sheet_of_moments_and_the_clip_are_written(tmp_path):
    cloth, motion, _ = run_files(tmp_path, frames=6)
    review = dict(frames=dict(time=[0.0] * 6, at_head=[0.0] * 6, veils={}))
    (tmp_path / 'review.json').write_text(json.dumps(review))
    have_video = B.encoder() is not None
    if not have_video:
        try:
            import cv2  # noqa: F401
            have_video = True
        except ImportError:
            pass
    out = B.playblast(cloth, motion, tmp_path / 'draw' / 'run', review_path=tmp_path / 'review.json',
                      views=((0.0, 4.0), (90.0, 4.0)), moments=[0.0, 0.1, 0.2], tile=(160, 90), workers=1,
                      clip=have_video, pages=(2, 1))
    from PIL import Image
    sheet = Image.open(out[0])
    assert sheet.size == (3 * 80, 2 * 44) or sheet.size == (3 * 80, 2 * 45)
    # The moments again as pages an agent can read whole: the first view cut to the dancer, two to a page here.
    assert [f.name for f in out[1:3]] == ['run_page1.png', 'run_page2.png']
    first, second = Image.open(out[1]), Image.open(out[2])
    assert first.size == second.size and first.size[0] <= B.PAGE_WIDTH and first.size[0] == 2 * (160 - 2 * int(160 * (1 - B.PAGE_KEEP) / 2))
    assert np.asarray(second)[:, first.size[0] // 2:].max() == 0          # the last page's empty place is left dark
    if have_video:
        assert out[-1].name == 'run.mp4' and out[-1].stat().st_size > 1000
