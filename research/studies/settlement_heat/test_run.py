"""Check the heat ledger, the archived weather and the periodic storage bound."""
import hashlib
import json

import numpy as np
import pytest

from research.studies.settlement_heat import run


@pytest.fixture(scope='module')
def result():
    return run.calculate()


def test_saved_results_and_constants(result):
    assert json.loads((run.HERE / 'results.json').read_text()) == json.loads(json.dumps(result))
    assert result['producer']['stefan_boltzmann_W_m2_K4'] == run.STEFAN_BOLTZMANN
    assert run.read(run.WEATHER)['producer']['sha256'] == hashlib.sha256(
        (run.HERE / 'extract.py').read_bytes()).hexdigest()


def test_same_shore_and_time_window(result):
    w = run.read(run.WEATHER)
    assert w['cell'] == [13, 58] and 125 in w['neighbours']
    assert len(w['cases']) == 4 and w['interval_h'] * 10 == 715
    for key, case in w['cases'].items():
        t = np.array(case['air_C'])
        assert t.size == 120 and case['lowest_reported_air_C'] <= t.min()
        assert result['weather'][key]['coolest_cycle_C'] == pytest.approx(t.reshape(12, 10).mean(1).min())
    assert w['cases']['ascent_2']['best_land_cool_cycle_C'] == pytest.approx(12.208, abs=.001)
    assert result['weather']['ascent_2']['coolest_cycle_C'] == pytest.approx(12.080, abs=.001)
    assert result['weather']['reference_2']['coolest_cycle_C'] == pytest.approx(11.267, abs=.001)


def test_redistribution_conserves_power_and_threshold_inverts(result):
    for case in result['weather'].values():
        tests = case['width_and_ventilation']
        for v in ('100', '500', '2000'):
            for key, width in [('city', 50), ('focus', 20)]:
                row = tests[key][v]
                assert row['available_W_m2'] * width**2 / 1000 == pytest.approx(case['city_heat_GW'] / 2)
                assert row['floor_peak_GW'] >= row['cycle_target_GW']
                assert row['cycle_target_W_m2'] / row['loss_W_m2_K'] + case['coolest_cycle_C'] == pytest.approx(18)
        assert tests['focus']['500']['cycle_target_GW'] < 138.75 < tests['city']['500']['cycle_target_GW']
        assert tests['focus']['2000']['cycle_target_GW'] > 138.75
        assert tests['focus']['100']['floor_storage_TWh'] == 0


def test_zero_shortfall_and_zero_wind():
    vals = run.requirements(np.full(120, 21.0), 18, 10, 71.5, 15)
    assert vals['cycle_target_W_m2'] == vals['floor_peak_W_m2'] == vals['floor_storage_kWh_m2'] == 0
    assert run.loss(20, 0, 10) == run.loss(50, 0, 10) > 0


def test_cyclic_store():
    # Three kWh short across the year boundary with a small annual surplus.
    for start in range(4):
        assert run.ideal_store(np.roll([3, 0, 0, 4], start), 2, 1000) == 3
    assert run.ideal_store([1, 1], 2, 1000) == 0
    assert run.ideal_store([3, 3], 2, 1000) is None


def test_capacity_is_both_sufficient_and_necessary(result):
    # Forward battery arithmetic over two repeated years, allowing rejected surplus.
    for key, c in run.read(run.WEATHER)['cases'].items():
        row = result['weather'][key]['width_and_ventilation']['focus']['500']
        demand = np.maximum(0, 18 - np.array(c['air_C'])) * row['loss_W_m2_K']
        for delta in (.0001, -.0001):
            capacity = row['floor_storage_kWh_m2'] + delta
            level = capacity
            minimum = level
            for need in np.tile(demand, 2):
                level = min(capacity, level + (row['available_W_m2'] - need) * 71.5 / 1000)
                minimum = min(minimum, level)
            assert (minimum >= 0) == (delta > 0)


def test_passive_terms_are_separate(result):
    paving = result['pavement']
    assert paving['over_half_cycle_W_m2'] * 357.5 / 1000 == pytest.approx(paving['per_district_m2_kWh'])
    ref = result['weather']['reference_2']
    assert ref['darker_paving_change_W_m2'] == pytest.approx(ref['annual_absorbed_sun_W_m2'] / 16)
    assert ref['managed_garden_change_W_m2'] < 0
