"""Veil figures: the whirl takes its arm work from the phrase, and a motion's hands are measured as stated."""
import json
import math

import numpy as np
import pytest

from humanities.dance import grammar as gr
from humanities.dance.veil import figures as vf


def turn_phase(ph):
    return next(q for p in ph.placed if p.unit == 'whirl' for q in p.phases if q['kind'] == 'turn')


def test_the_whirl_keeps_its_composed_arms_unless_a_phrase_gives_others():
    composed = turn_phase(gr.canopy_and_salto())
    assert [(s['at'], s['arms']) for s in composed['shapes']] == [(0.2, 'second'), (0.8, 'high_v')]
    one = turn_phase(gr.build('x', gr.motif(('whirl', 'R', dict(revolutions=3, arm_path=['veil_wide'])))))
    assert [(s['at'], s['arms'], s['head']) for s in one['shapes']] == [(0.2, 'veil_wide', 'lifted')]
    four = turn_phase(vf.phrase('exchange'))
    assert [s['at'] for s in four['shapes']] == [0.2, 0.4, 0.6, 0.8]
    assert [s['arms'] for s in four['shapes']] == ['veil_diagonal', 'veil_diagonal_other'] * 2


def test_the_veil_arm_shapes_keep_the_hands_wide():
    arms = gr.POSES['regions']['arms']
    for name in ('veil_wide', 'veil_wide_high', 'veil_wide_low', 'veil_diagonal', 'veil_diagonal_other'):
        j = arms[name]['joints']
        for side in 'GS':
            assert j[f'{side}_elbow'] == 0 and j[f'{side}_shoulder']['az'] == 88       # straight, out to the side
            # the hand's distance from the shoulder's vertical is the arm's length times sin(elev): above 0.8 of it
            assert math.sin(math.radians(j[f'{side}_shoulder']['elev'])) > 0.8
    d, o = arms['veil_diagonal']['joints'], arms['veil_diagonal_other']['joints']
    assert d['G_shoulder'] == o['S_shoulder'] and d['S_shoulder'] == o['G_shoulder']


def test_every_figure_places_and_the_returning_turn_goes_back_the_other_way():
    composed = gr.canopy_and_salto()
    lead = next(i for i, p in enumerate(composed.placed) if p.unit == 'whirl')
    for name in vf.FIGURES:
        ph = vf.phrase(name)
        whirls = [p for p in ph.placed if p.unit == 'whirl']
        assert whirls and ph.placed[-1].unit == 'port_de_bras'
        # the whirl is entered exactly as the composed phrase enters it: the same units before it, at the same times
        assert [(p.unit, p.side, round(p.t0, 3)) for p in ph.placed[:ph.placed.index(whirls[0]) + 1]] == \
            [(p.unit, p.side, round(p.t0, 3)) for p in composed.placed[:lead + 1]]
        if name == 'returning':
            assert [p.side for p in whirls] == ['R', 'L']               # a whirl turns toward its supporting side
            between = ph.placed[ph.placed.index(whirls[0]) + 1:ph.placed.index(whirls[1])]
            assert between[0].unit == 'pas_de_bourree' and between[0].exit.spin == 0.0
        else:
            assert len(whirls) == 1
        assert all(w.params['revolutions'] == 3 for w in whirls)        # a whirl of two revolutions does not solve


def circling(radius, rev_per_s, seconds, fps=60, arm=None):
    """A motion in which the pelvis stands at the origin and turns, one hand on a circle and one at the axis."""
    t = np.arange(int(seconds * fps) + 1) / fps
    th = 2 * math.pi * rev_per_s * t
    pos = np.zeros((len(t), 3, 3))
    pos[:, 1] = np.c_[radius * np.cos(th), radius * np.sin(th), np.full(len(t), 1.2)]
    pos[:, 2] = [0.0, 0.0, 1.8]
    quat = np.zeros((len(t), 3, 4))
    quat[:, :, 0], quat[:, :, 3] = np.cos(th / 2)[:, None], np.sin(th / 2)[:, None]
    return dict(time=t, fps=fps, segments=np.array(['pelvis', 'L_hand', 'R_hand']), seg_pos=pos, seg_quat=quat)


def test_a_hand_on_a_circle_winds_its_tail_by_the_tails_length_over_the_circumference():
    h = vf.hands(circling(0.65, 0.45, 6.0), tail_m=2.0)
    assert h['turns'][-1] == pytest.approx(0.45 * 6.0, abs=1e-6)
    assert np.allclose(h['radius_L'], 0.65) and np.allclose(h['radius_R'], 0.0)
    late = h['time'] > 2.0                                       # once the hand has travelled a tail's length
    assert np.allclose(h['path_winding_L'][late], 2.0 / (2 * math.pi * 0.65), atol=0.01)       # 0.49 turns
    assert h['path_winding_L'][0] == 0.0 and (np.diff(h['path_winding_L'][:60]) >= -1e-9).all()
    assert np.allclose(h['path_winding_R'], 0.0)                 # a hand that has not travelled draws no path
    near = vf.hands(circling(0.30, 0.45, 6.0), tail_m=2.0)
    assert near['path_winding_L'][-1] == pytest.approx(2.0 / (2 * math.pi * 0.30), abs=0.02)   # 1.06 turns


def test_turning_marks_the_frames_in_which_the_pelvis_turns():
    m = circling(0.65, 0.45, 4.0)
    t = np.r_[m['time'], m['time'][-1] + np.arange(1, 121) / 60]
    turns = np.r_[0.45 * m['time'], np.full(120, 0.45 * 4.0)]
    on = vf.turning(t, turns)
    assert on[:len(m['time']) - 20].all() and not on[-90:].any()


def test_the_section_is_cut_with_the_composed_sections_run_in(tmp_path):
    ph = vf.phrase('wide')
    t = np.arange(0, ph.duration + 1.0, 1 / 60)
    np.savez(tmp_path / 'wide.npz', time=t, fps=60.0, seg_pos=np.zeros((len(t), 2, 3)), segments=np.array(['a', 'b']))
    r = vf.section('wide', tmp_path)
    z = np.load(tmp_path / 'wide_section.npz')
    assert r['cut_from_s'] == pytest.approx(vf.whirl_start(ph) - 2.7, abs=0.01) == pytest.approx(18.97, abs=0.01)
    assert z['time'][0] == 0.0 and len(z['seg_pos']) == len(z['time']) and len(z['segments']) == 2
    assert z['time'][-1] == pytest.approx(t[-1] - r['cut_from_s'], abs=1e-3)


def test_the_gate_reads_a_turns_friction_press_and_strength():
    rows = [dict(t=1.0, contacts=['L'], friction_used=0.9, least_press_N=-5.0, torque_share_max=1.0, spin_rev_s=0.0),
            dict(t=2.0, contacts=['L'], friction_used=0.31, least_press_N=2.0, torque_share_max=0.7, spin_rev_s=0.45),
            dict(t=3.0, contacts=['L'], friction_used=0.50, least_press_N=1.0, torque_share_max=0.8, spin_rev_s=-0.45),
            dict(t=3.5, contacts=[], friction_used=9.0, least_press_N=-9.0, torque_share_max=9.0, spin_rev_s=0.0)]
    good = vf.gate(dict(nodes=rows), 1.5, 4.0)
    assert good == dict(nodes=2, friction_most=0.5, friction_nodes_over=0, least_press_N=1.0, strength_share_most=0.8,
                        spin_rev_s=0.45, verdict='passes', failing=[], span_s=[1.5, 4.0])
    bad = vf.gate(dict(nodes=rows), 0.5, 4.0)                                    # pulls on the floor, at full strength
    assert bad['verdict'] == 'fails' and [f['check'] for f in bad['failing']] == ['friction', 'press', 'strength']
    assert bad['failing'][0] == dict(check='friction', nodes=1, first_s=1.0, last_s=1.0, unit=None)
    # The same checks stand on their own for any solve (motion/checks.py), with the legs' distance and the dynamic gap.
    from humanities.dance.motion.checks import check
    assert check(rows[1:3], legs_apart_m=0.002, dynamic_gap=0.0)['verdict'] == 'passes'
    assert [f['check'] for f in check(rows[1:3], legs_apart_m=-0.057, dynamic_gap=0.0)['failing']] == ['apart']
    assert check(rows[1:3], legs_apart_m=0.002, dynamic_gap=0.4)['verdict'] == 'fails'
    assert check(rows[3:])['verdict'] == 'unchecked'
    # A point that bears weight more than 1 cm from the floor fails: its push would be on air.
    held = [dict(r, off_floor_m=z) for r, z in zip(rows[1:3], (0.004, 0.062))]
    up = check(held, legs_apart_m=0.002, dynamic_gap=0.0)
    assert up['verdict'] == 'fails' and up['off_floor_most_m'] == 0.062
    assert up['failing'] == [dict(check='floor', nodes=1, first_s=3.0, last_s=3.0, unit=None)]
    assert check([dict(r, off_floor_m=0.004) for r in rows[1:3]], legs_apart_m=0.002)['verdict'] == 'passes'
    # A fresh solve's rows hold numpy's numbers; the result is plain and can be written as JSON.
    fresh = [{k: (np.float64(v) if isinstance(v, float) else v) for k, v in r.items()} for r in held]
    assert json.loads(json.dumps(check(fresh, legs_apart_m=np.float64(0.002), dynamic_gap=np.float64(0.0)))) == up | dict(
        legs_apart_m=0.002, dynamic_gap=0.0)
    rows[1]['friction_used'] = 0.53
    over = vf.gate(dict(nodes=rows), 1.5, 4.0)
    assert over['verdict'] == 'marginal' and over['friction_nodes_over'] == 1
    rows[1]['friction_used'] = 0.56
    assert vf.gate(dict(nodes=rows), 1.5, 4.0)['verdict'] == 'fails'
