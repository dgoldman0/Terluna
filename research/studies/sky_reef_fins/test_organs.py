"""Checks on mechanics, timing and saved calculations. No organism validation."""
from dataclasses import replace
import json
import math

import numpy as np
import pytest

from research.studies.sky_reef_fins import coordination as c, run_organs as run, stroke as s

CFG, OLD, DESIGN, _ = run.inputs()
P = run.geometry(CFG, OLD, DESIGN)
M, C = CFG['mechanics'], CFG['control']
RESULT = json.loads((run.HERE/'results/fin_organs.json').read_text())


def test_exact_regeneration():
    assert (run.HERE/'results/fin_organs.json').read_text() == run.rendered()


@pytest.mark.parametrize('shape', ['low', 'high', 'thin'])
@pytest.mark.parametrize('speed', ['correction', 'fast'])
def test_force_torque_and_work(shape, speed):
    r = RESULT['mechanics'][shape][speed]
    flow = r['through_flow_m_s']
    h = s.stroke(P, r['period_s'], flow, 5760)
    assert np.allclose(h['x']**2+h['y']**2, P.arm**2)
    assert np.allclose(h['x']*h['v'], h['y']*h['up_speed'])
    assert max(h['angle']) == pytest.approx(P.stop)
    assert min(h['angle']) == pytest.approx(0.)
    assert h['force'].mean() == pytest.approx(r['mean_forward_n'], rel=2e-6)
    assert -h['actuator_x'].mean() == pytest.approx(r['mean_forward_n'], rel=2e-6)
    assert h['actuator_y'].mean() == pytest.approx(-P.wet*P.gravity)
    for key, added in [('wet', 0.), ('wet_and_air', P.extra_air)]:
        w = s.work(P, h, flow, added, M)
        assert abs(w['air_work_residual_w']) < 2e-6*w['signed_w']
        assert w['signed_w'] >= r['mean_forward_n']*flow
        assert w['separate_positive_w'] >= w['linked_positive_w'] >= w['signed_w']-1e-7
        assert w['separate_positive_w'] == pytest.approx(r[key]['separate_positive_w'], rel=6e-6)
        assert w['bearing_peak_nm'] == pytest.approx(r[key]['bearing_peak_nm'], rel=6e-6)
        assert w['tendon_peak_n'] == pytest.approx(w['bearing_peak_nm']/M['lever_m'])
        assert r[key]['share_signed'] <= r[key]['share_three_linked'] <= r[key]['share_positive']
    assert r['wet']['signed_w'] == pytest.approx(r['wet_and_air']['signed_w'])


def test_cam_kinematics_against_finite_differences():
    omega, dt = .45, .00001
    angle = np.array([1.42, 4.37, 1.75, 5.9])
    x, v, acc = s.guided(P, angle, omega)
    plus, vp, _ = s.guided(P, angle+omega*dt, omega)
    minus, vm, _ = s.guided(P, angle-omega*dt, omega)
    assert v == pytest.approx((plus-minus)/(2*dt))
    assert acc == pytest.approx((vp-vm)/(2*dt))
    assert x[-1] == pytest.approx(P.stop)


def test_leverage_changes_area_not_motor_volume():
    h = s.stroke(P, 18., .23)
    short = s.work(P, h, .23, 0., M)
    long = s.work(P, h, .23, 0., dict(M, lever_m=2*M['lever_m']))
    assert long['tendon_peak_n'] == pytest.approx(.5*short['tendon_peak_n'])
    assert long['fibre_length_m'] == pytest.approx(2*short['fibre_length_m'])
    assert long['moving_muscle_pair_kg'] == pytest.approx(short['moving_muscle_pair_kg'])


def test_a_stuck_shutter_can_cancel_thrust():
    r = RESULT['mechanics']['low']
    a = r['correction']
    free, mobile, stuck = r['sticking']
    assert mobile['line_n_m'] < a['threshold']['close_n_m'] < stuck['line_n_m']
    assert free['mean_forward_n'] > 0 and mobile['mean_forward_n'] > 0 > stuck['mean_forward_n']
    assert stuck['low_deg'] == stuck['high_deg'] == M['stop_deg']
    assert stuck['mean_forward_n'] == pytest.approx(
        a['stalled_closed_n']*(P.fixed+(1-P.fixed)*math.cos(P.stop)**3))
    shut = s.passive(P, a['period_s'], a['through_flow_m_s'], 1., adhesion=1.)
    assert shut['mean_forward_n'] == pytest.approx(a['stalled_closed_n'])


@pytest.mark.parametrize('shape', ['low', 'high'])
def test_contact_limits_and_refinement(shape):
    case = RESULT['mechanics'][shape]
    r = case['correction']
    for row in case['passive']:
        assert row['last_change_n'] == pytest.approx(0., abs=1e-6)
        assert row['initial_stop_difference_n'] == pytest.approx(0., abs=1e-6)
        assert row['peak_contact_m_s'] > 0 and row['stop_loss_j'] > 0
        q = replace(P, chord=row['chord_m'])
        fine = s.passive(q, r['period_s'], r['through_flow_m_s'], row['leaf_density_fraction'], samples=11520)
        assert fine['mean_forward_n'] == pytest.approx(row['mean_forward_n'], rel=.001)
        assert fine['stop_loss_j'] == pytest.approx(row['stop_loss_j'], rel=.001)


def test_oscillators_keep_free_history_when_unlinked():
    settings = dict(C, kick_cycle=2, cycles=4, trials=4, free_rate_half_width=0.)
    trace = c.oscillators(8., 80., settings, 0., 40, disturb=False, returned=True)
    assert np.allclose(np.diff(trace, axis=0), math.tau/40)
    assert np.allclose(trace[0], c.oscillators(8., 0., settings, 1., 40, returned=True)[0])


def test_phase_bank_against_direct_sum():
    h = np.array([3., 8., -4., 9., 2., -5.])
    y = c.positions(30., 12, 4)
    phase = np.array([0, 3, 2, 3])
    push, torque = c.combine(h, y, math.tau*phase/len(h))
    direct = np.array([np.roll(h, i) for i in phase])
    assert push == pytest.approx(direct.sum(axis=0))
    assert torque == pytest.approx(y@direct)
    assert np.mean(torque) == pytest.approx(0., abs=1e-12)


@pytest.mark.parametrize('shape', ['low', 'high'])
def test_clock_groups_and_command(shape):
    b = RESULT['control'][shape]
    cases = {v['group_size']: v for v in b['banks'] if v['error_deg'] == 0.}
    assert b['simultaneous_rms_fraction'] > cases[1]['rms_fraction_median']
    assert cases[1]['rms_fraction_median'] > cases[3]['rms_fraction_median'] > cases[6]['rms_fraction_median']
    y = c.positions(2000, 314, 156)
    a = RESULT['mechanics'][shape]['correction']
    slow = s.stroke(P, b['slow_side_period_s'], a['through_flow_m_s'])
    push = np.where(y > 0, a['mean_forward_n'], slow['force'].mean())
    assert push@y == pytest.approx(b['turn_nm'], rel=1e-5)
    one, two, four = b['damage']
    assert one['residual_deficit'] == pytest.approx(0., abs=1e-12)
    assert abs(one['yaw_after_over_turn']) < .001
    assert four['residual_deficit'] > two['residual_deficit'] > 0
    assert b['boost_needed_one_gap'] < C['max_rate_boost']


def test_disorder_is_reintroduced_then_compact_triads_recover():
    t = RESULT['mechanics']['low']['correction']['period_s']
    trace = c.oscillators(t, 1/3, C, 1., steps=120, returned=True)
    order = np.abs(np.exp(1j*trace).mean(axis=-1))
    kick = C['kick_cycle']*120
    assert order[kick-1].max() < .1
    assert order[kick].min() > .5
    assert order[-1].max() < .1
    assert RESULT['control']['low']['rhythms']['longer']['settled_after'] == C['trials']
    assert RESULT['control']['low']['rhythms']['longer']['spaced_and_on_rate_after'] == 0


def test_link_timing_and_compensation():
    for shape, b in RESULT['control'].items():
        t = RESULT['mechanics'][shape]['correction']['period_s']
        slow = b['signalling']['epithelium_order']
        assert slow['neighbour_s'] == pytest.approx(math.pi*2000/314/.3)
        assert slow['same_phase_path_skew_m'] == pytest.approx(.3*t/24)
        assert b['rhythms']['local_limit']['both'] == C['trials']
        assert b['rhythms']['compact_trimmed']['spaced_and_on_rate_after'] == C['trials']
        assert b['rhythms']['line_epithelium_order']['spaced_and_on_rate_after'] == 0


def test_invalid_geometry_and_control():
    with pytest.raises(ValueError):
        replace(P, arm=P.radius)
    with pytest.raises(ValueError):
        s.stroke(P, 0., 0.)
    with pytest.raises(ValueError):
        c.positions(2000., 314, 157)
    with pytest.raises(ValueError):
        c.oscillators(0., .1, C, 1.)
    with pytest.raises(ValueError):
        s.passive(P, 18., 0., 0.)


def test_turn_command_propagates_from_the_leading_edge():
    b = RESULT['control']['low']
    period = RESULT['mechanics']['low']['correction']['period_s']
    for name, path in b['command'].items():
        link = b['signalling'][name]['neighbour_s']
        assert path['direct']['first_s'] == pytest.approx(2*link)
        assert path['direct']['full_s'] == pytest.approx(77*link+period)
        assert path['detour']['full_s'] == pytest.approx(312*link+period)
        for row in path.values():
            assert row['first_s'] < row['almost_full_s'] < row['full_s']
        assert path['direct']['full_s'] < path['detour']['first_s']
    one = c.command(np.array([-1., 1.]), 200., 10, 1, 4., 10.)
    assert one['almost_full_s']-one['first_s'] == pytest.approx(.9*4)
