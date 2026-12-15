"""Checks on the static requirements, distinct from any evidence of survival."""
import json
import math

import pytest

from research.studies.sky_reef_sails import sail_support as model


@pytest.fixture(scope='module')
def result():
    return model.calc()


def test_four_original_suspensions_close_at_original_depth(result):
    for r in result['inherited']:
        assert r['state']['drop_m'] == pytest.approx(5000., abs=1e-5)
        assert 0 < r['extra_kg_at_fixed_pull'] < 70
        assert r['state']['working_pa'] < r['allowable_mpa']*1e6 < r['wet_tip_and_service_pa']
    assert len(result['inherited']) == 4


def test_depth_reduces_to_catenary_and_line_mass_counts_once():
    h, weight, w, length = 17, 31, 5, 12
    a = model.line(length, 1, w, 0, 1, weight, h, 0, 1)
    exact = (math.hypot(h, weight+length*w)-math.hypot(h, weight))/w
    assert a['drop_m'] == pytest.approx(exact)
    assert a['top_n'] == pytest.approx(math.hypot(h, weight+length*w))
    assert a['total_kg'] == weight+length*w


@pytest.mark.parametrize('horizontal, load, drag', [(0., 0., 0.), (0., 8., 2.), (10., 15., 2.),
                                                    (4., 1., .1), (100., 0., 32.)])
def test_line_orientation_against_independent_midpoint_sum(horizontal, load, drag):
    n, length = 10000, 40
    a = model.line(length, 1, 3, 0, 1, load, horizontal, drag, .8)
    values = [(j+.5)*length/n for j in range(n)]
    dz = [(load+3*s)/math.hypot(horizontal+drag*s, load+3*s) for s in values]
    assert a['drop_m'] == pytest.approx(sum(dz)*length/n, rel=1e-7)


def test_thickening_cannot_fix_low_specific_strength():
    for section in [.0001, .1, 42]:
        a = model.line(5000, section, 1400, .2, 1.6, 0, 0, 0, .9)
        assert a['working_pa'] == pytest.approx(5000*1400*1.2*1.6/.9)
    ratio = model.taper_ratio(2, 1, 0, 1, 1, 1)
    assert ratio == pytest.approx(math.exp(2))
    assert ratio == pytest.approx(model.taper_ratio(1, 1, 0, 1, 1, 1)**2)


def test_best_taper_against_incremental_weight_and_geometry():
    for pull in (0., 2., 27.):
        r = model.taper_bound(3, 2, .25, 1, 10, .75, 1, pull, 2)
        v = 1.
        n = 10000
        for _ in range(n):
            # Each extra section must support all of the previous ones.
            dv = 2.5*3/n*math.hypot(v, pull)/7.5
            v += 2.5*3/n*math.hypot(v+dv/2, pull)/7.5
        assert r['equal_stress_minimum_kg'] == pytest.approx(v, rel=1e-8)
        if pull:
            force = r['geometry_alone_kg']
            assert force/math.hypot(force, pull) == pytest.approx(2/3)


def test_gust_taper_exceeds_spare_lift_at_design_stress(result):
    lo, hi = result['tapers']['gust']
    spare = result['attachment']['spare_kg_across_reef']
    assert hi['equal_stress_minimum_kg'] < spare < lo['equal_stress_minimum_kg']
    assert hi['at_depth_minimum_kg'] == lo['at_depth_minimum_kg'] > spare


def test_band_limits_and_stages(result):
    s, t, limits = result['states'], result['trial'], result['limits']
    assert s['growing_tip']['top_n'] < s['tip_if_sail_already_open']['top_n']
    loads = [row['working_pa'] for row in result['stages']]
    assert all(x < y for x, y in zip(loads, loads[1:]))
    assert result['stages'][-1]['top_n'] == s['steering']['top_n']
    assert s['steering_lower_altitude_gravity']['working_pa'] < 28e6 < s['soaked']['working_pa']
    assert s['furled_in_gust']['top_n'] < limits['working_capacity_n']
    assert s['exposed']['top_n'] > limits['max_load_if_all_fibres_reach_100mpa_n']
    wet = s['steering']
    wing = (wet['tip_kg']-s['soaked']['tip_kg'])/(.1-1)
    rain_max = wing*(limits['max_extra_water_kg_m2']+t['finished_sail_kg_m2'])
    vertical = (rain_max+wet['core_kg']+wet['service_kg'])*result['gravity_m_s2']
    assert math.hypot(vertical, wet['top_horizontal_n']) == pytest.approx(limits['working_capacity_n'])
    for key, cap in [('allowed_gust_face_fraction','working_capacity_n'),
                     ('peak_face_fraction_100mpa','max_load_if_all_fibres_reach_100mpa_n')]:
        horizontal = limits['gust_line_drag_n']+wing*143*limits[key]
        assert math.hypot(horizontal, wet['top_vertical_n']) == pytest.approx(limits[cap])


def test_attachment_and_turnover(result):
    m = result['states']['steering']['total_kg']
    b = result['attachment']
    n, spare = b['minimum_supporting_modules'], b['vertical_kg_per_module']
    assert (n-1)*spare < m <= n*spare
    r = result['replacement']
    assert r['concurrent_whole_replacements'] == 1
    assert r['two_offline_pa'] > 28e6
    assert r['serial_minimum_m_day'] == pytest.approx(8*result['growth']['extension'][2]['required_mm_day']/1000)
    assert model.turnover(1, 1, 1, 1, 8, 10)['serial_minimum_m_day'] is None


def test_panel_scaling_and_construction(result):
    a, b = (model.panel(width, .05, 1, 2, 5e6, 1500) for width in (5., 10.))
    assert b['equivalent_fibre_kg_m2'] == pytest.approx(2*a['equivalent_fibre_kg_m2'])
    assert b['wind_resultant_n'] == 4*a['wind_resultant_n']
    p = result['panels']
    assert p['mean']['fraction_of_dry_mass'] < 1 < p['gust']['fraction_of_dry_mass']
    c = result['growth']
    for step in c['extension']:
        days = step['years']*model.JULIAN_YEAR_DAYS
        assert step['dry_cable_kg_day']*days == pytest.approx(c['core_dry_kg']+c['service_dry_kg'])


@pytest.mark.parametrize('carrying', [0., -1., 1.1, float('nan')])
def test_invalid_carrying_share_rejected(carrying):
    with pytest.raises(ValueError):
        model.line(5, 1, 1000, 0, 1, 2, 0, 0, carrying)


def test_reject_changed_parent(monkeypatch):
    monkeypatch.setitem(model.PARENTS, 'results/aerophytes.json', 'changed')
    with pytest.raises(ValueError, match='changed input'):
        model.calc()


def test_saved_result_reproduces(result):
    assert result == json.loads((model.HERE/'results/sail_support.json').read_text())
