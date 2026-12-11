"""Independent balance, transport, preference and timing controls for the reef."""
import json

import numpy as np
import pytest

from research.studies.sky_reef_fins import choice, circulation as model, run_circulation as run
from shared.constants import JULIAN_DAY

TRIAL, RING, CONTROL, BUDGET, SPEED, SPACING, _ = run.inputs()
CFG = TRIAL['circulation']
N = len(RING.y)
TEXT = (run.HERE/'results/circulation.json').read_text()
DATA = json.loads(TEXT)


def test_regeneration():
    assert run.rendered() == TEXT


def test_reference_and_symmetric_stores():
    cost = np.array(BUDGET['daily_cost_per_m2'])
    np.testing.assert_allclose(cost*BUDGET['inventory_hours']/24, BUDGET['capacity_per_m2'])
    assert cost[0]/cost[1] == pytest.approx(BUDGET['reference_water_g_m2_day']/
                                          BUDGET['reference_gross_c_g_m2_day'])
    state = model.Circuit(N, CFG, BUDGET, [1.5, 108, 108])
    for _ in range(120):
        state.advance(CFG['uniform'])
    np.testing.assert_allclose(state.fill(), CFG['start_full'], atol=1.e-12)
    a = model.observe(RING, CONTROL, state.fill(), CFG['water_light'], 1)
    assert a['positive'] == a['negative'] == 0
    assert a['relay_moment'] == pytest.approx(0.)
    assert a['local_moment'] == pytest.approx(0., abs=1.e-12)
    np.testing.assert_array_equal(model.priorities(np.ones((3, 3)), 1), 0.)


def test_before_first_delivery_matches_geometric_series():
    state = model.Circuit(N, CFG, BUDGET, 108.)
    x, totals = model.run(RING, CFG, BUDGET, 108., True, 1)[0]
    n = model.steps(CFG['exposure_h'], state.dt)
    f = CFG['in_transit']
    source = model.mosaic(N, CFG, 1)
    deviation = (source-1.)/BUDGET['inventory_hours']
    deviation[:, 0] = (source[:, 0]-source[:, 1])/BUDGET['inventory_hours'][0]
    attenuation = f*state.dt/(108*(1-f))
    gain = (1-(1-attenuation)**n)/attenuation
    np.testing.assert_allclose(x, CFG['start_full']+gain*state.dt*deviation/(1-f), atol=1.e-10)
    expected = CFG['start_full']+np.mean(deviation, axis=0)*CFG['exposure_h']
    np.testing.assert_allclose(totals['colony_fill'], expected)


def test_independent_transit_times_do_not_leak_between_batches():
    state = model.Circuit(8, CFG, BUDGET, [.2, .3, .4], copies=2)
    # A single pulse loads all three stores at site zero.
    drive = np.ones((16, 3))
    drive[0] = [1.2, 1.1, 1.1]
    state.advance(drive)
    pulse = state.fill()[0]-CFG['start_full']
    for tick in range(1, 10):
        state.advance(CFG['uniform'])
        for idx, lag in enumerate([4, 6, 8]):
            if tick <= lag:
                np.testing.assert_allclose(state.fill()[[1, 7], idx], CFG['start_full'], atol=1.e-12)
            if tick == lag+1:
                expect = CFG['start_full']+.5*pulse[idx]*state.flow[idx]/state.local
                np.testing.assert_allclose(state.fill()[[1, 7], idx], expect, rtol=0, atol=1.e-12)
        np.testing.assert_allclose(state.fill()[8:], CFG['start_full'], atol=1.e-12)
    assert state.accounts()['balance_error'] < 1.e-12


def test_water_limits_fixation_and_all_fluxes_close_at_bounds():
    state = model.Circuit(N, dict(CFG, start_full=0.), BUDGET, .1)
    state.advance([0., 1., 0.])
    np.testing.assert_array_equal(state.supply, 0.)
    assert np.all(state.unmet > 0)
    state.advance([.5, 1., .5])
    assert state.supply[1] == pytest.approx(.5*state.cost[1]*N)
    # Water catch must exceed transpiration even at a saturated light input.
    state.advance([2.e3, 1.e3, 2.e3])
    assert np.all(state.lost > 0) and state.accounts()['balance_error'] < 1.e-10
    np.testing.assert_array_equal(state.fill(), 1.)


def test_totals_and_preferences_are_different_measurements():
    rows = DATA['comparisons']['channels']
    reference = rows['local']['balance']
    assert rows['local']['water_light']['positive'] == N//2
    assert rows['all']['water_light']['positive'] == N
    assert rows['all']['water_light']['relay_moment'] == 0
    for row in rows.values():
        for key in ('received', 'expended', 'colony_fill', 'overflow', 'shortfall'):
            np.testing.assert_allclose(row['balance'][key], reference[key])
        assert row['balance']['balance_error'] < 1.e-10
    assert rows['phosphorus']['water_light']['positive'] == N//2
    assert rows['water']['water_light']['positive'] == N


def test_aggregation_matches_the_earlier_steady_relay():
    keep = CONTROL['relay_retention'][-1]
    kernel = model.relay_kernel(RING, keep, SPEED, CFG['dt_h']*JULIAN_DAY/24)
    q = np.cos(np.arange(N))+.2
    steady = sum(choice.equilibrium(q, keep))/2
    np.testing.assert_allclose(kernel.sum(axis=0) @ q, steady, atol=1.e-5*max(abs(q)))
    np.testing.assert_allclose(kernel.sum(axis=(0, 2)), 1., rtol=0, atol=1.e-5)
    # A sustained positive advantage and its reflection must give opposite commands.
    field = np.repeat((.7+.3*RING.y)[None, :], 100, axis=0)
    a = model.movement(RING, CONTROL, CFG['dt_h'], kernel, field)
    b = model.movement(RING, CONTROL, CFG['dt_h'], kernel, -field[:, ::-1])
    np.testing.assert_allclose(a, -b, atol=1.e-12)
    assert a[0] == 0 and a[-1] == pytest.approx(1.)


def test_spacing_and_effect_of_response_law():
    def count(hop, width):
        row = next(r for r in DATA['comparisons']['patches']
                   if r['hop_h'] == hop and r['patch_groups'] == width)
        return row['after_rest']
    assert count(108, 1)['water'] == N//2
    assert count(1, 1)['water'] == N
    assert count(1, 52)['water'] < count(1, 13)['water'] < N
    assert count(1, 1)['relay_linear'] == 0 and count(1, 1)['relay_quadratic'] == 1
    assert count(108, 1)['relay_quadratic'] == 1


@pytest.mark.parametrize('history', ['connected', 'water_fast'])
def test_timetable_at_half_step(history):
    dt = CFG['dt_h']/2
    cfg = dict(CFG, dt_h=dt)
    if history == 'water_fast':
        cfg = model.catch_case(cfg, cfg['dry_trial_catch'])
        cfg['trace_hop_h'] = cfg['mixed_hop_h'][history]
    kernel = model.relay_kernel(RING, CONTROL['relay_retention'][-1], SPEED, dt*JULIAN_DAY/24)
    fine = model.timeline(RING, CONTROL, cfg, BUDGET, True, kernel)
    for key, row in DATA['histories'][history].items():
        for probe in ('water_light', 'phosphorus_light'):
            for field in ('first_positive_turn_h', 'first_negative_turn_h'):
                expected, actual = row[probe][field], fine[key][probe][field]
                if expected is None:
                    assert actual is None
                else:
                    assert actual == pytest.approx(expected, abs=CFG['dt_h'])
        assert fine[key]['accounts']['balance_error'] < 1.e-10


def test_turn_and_reversal_and_phosphorus_stress():
    rows = DATA['histories']
    assert rows['water_fast_local']['balanced']['water_light']['first_positive_turn_h'] is None
    assert rows['water_fast']['balanced']['water_light']['moment'] == 1
    assert rows['water_fast']['cloud']['water_light']['moment'] == -1
    small, ordinary, large = DATA['phosphorus']
    assert small['unmet_mg_m2'] > 0
    assert ordinary['unmet_mg_m2'] == large['unmet_mg_m2'] == 0
    assert ordinary['phosphorus_vs_light']['moment'] == 1
    assert large['phosphorus_vs_light']['moment'] == 0


def test_bad_inputs():
    with pytest.raises(ValueError):
        model.steps(1., .3)
    with pytest.raises(ValueError):
        model.Circuit(8, dict(CFG, in_transit=.95), BUDGET, .1)
    with pytest.raises(ValueError):
        model.mosaic(N, CFG, 5)
    with pytest.raises(ValueError):
        model.Circuit(8, CFG, BUDGET, 1.).advance([-1., 1., 1.])
