"""Boundary cases and independent checks of the coupled climate classification."""
import json

import numpy as np
import pytest

from research.studies.mediterranean import run

HERE = run.HERE


def test_months_and_dryness_boundaries():
    # Warmer first half. Adjust one warm and one cool month to test
    # both strict precipitation inequalities without becoming arid.
    t = np.tile([15.]*6+[9.]*6, (6, 1)).T
    p = np.tile([60.]*6+[90.]*6, (6, 1)).T
    p[0] = [20, 30, 40, 20, 20, 20]
    p[-1, 2] = 150
    t[0, 3] = 22
    t[:, 4] = [11.]*3+[10.]*3+[9.]*6
    p[:, 5] *= .05
    masks, north, _ = run.classify(t, p)
    assert north.all()
    assert masks['Cs'].tolist() == [True, False, False, True, True, False]
    assert masks['Csb'].tolist() == [True, False, False, False, False, False]
    assert masks['mild_drier_summer'].tolist() == [True, True, False, False, False, False]
    assert masks['Csa'][3] and masks['Csc'][4] and masks['arid'][5]
    opposite = run.classify(np.roll(t, 6, 0), np.roll(p, 6, 0))
    assert not opposite[1].any()
    for name, mask in masks.items():
        np.testing.assert_array_equal(opposite[0][name], mask)


def test_overlap_and_temperature_boundaries():
    t = np.tile([16.]*6+[9.]*6, (5, 1)).T
    p = np.tile([10.]+[80.]*5+[1.]+[90.]*5, (5, 1)).T
    p[1:6, 1] = 120  # both dry seasons, summer wins in volume
    t[-1, 2] = 0
    t[:, 3] = [10.]*6+[8.]*6
    t[:, 4] = [21.]*6+[18.]*6
    masks, _, _ = run.classify(t, p)
    assert masks['Cs'].tolist() == [True, False, False, False, False]
    assert masks['Cw'][1]
    with pytest.raises(ValueError):
        run.classify(t[:-1], p[:-1])


def test_orbit_alignment_before_averaging():
    source = np.arange(12.)
    light = np.array([2., 4., 6., 5., 3., 1., -1., -3., -5., -6., -4., -2.])
    series = np.stack([np.roll(source, i) for i in range(12)])
    sun = np.stack([np.roll(light, i) for i in range(12)])
    air, rain, first = run.align(series, series * 10, sun)
    np.testing.assert_array_equal(first, np.arange(12))
    np.testing.assert_array_equal(air, np.tile(source, (12, 1)))
    np.testing.assert_array_equal(rain, 10 * air)
    t = np.array([14.]*6+[7.]*6)
    p1 = np.array([10.]+[50.]*5+[90.]*6)
    p2 = p1.copy()
    p2[:2] = [50., 10.]
    for p in (p1, p2):
        assert run.classify(t, p)[0]['Csb']
    assert not run.classify(t, (p1+p2)/2)[0]['Cs']


def test_provenance_and_annual_chain():
    meta = json.loads((HERE / 'coupled_seasons.json').read_text())
    product = json.loads((HERE / 'mediterranean.json').read_text())
    src = product['producer']
    assert src['sha256'] == run.digest(HERE / 'run.py')
    assert src['manifest'] == run.digest(HERE / 'coupled_seasons.json')
    assert src['monthly'] == meta['sha256']
    assert meta['producer']['sha256'] == run.digest(HERE / 'recover.py')
    assert src['moon_radius_m'] == run.MOON_RADIUS
    a, b = [meta['cases'][name] for name in run.LABELS]
    assert (a['mode'], b['mode']) == (1, 2)
    assert a['years'][0]['start'] == b['years'][0]['start']
    assert a['years'][1]['end'] != b['years'][1]['end']
    assert [x['data'] for x in a['years']] == [x['data'] for x in b['years']]
    for case in (a, b):
        assert case['driver'] == run.digest(HERE / 'extend.py')
        years = case['years']
        assert [y['year'] for y in years] == list(range(61, 81))
        for x, y in zip(years, years[1:]):
            assert x['end'] == y['start']
        for y in years:
            assert y['min_saline_surface_C'] > 0 and y['relative_salt_error'] < 1e-7
            assert abs(y['heat_error_W_m2']) < .15 and y['water_error_m_s'] < 1e-11
        slope = np.polyfit(np.arange(20), [y['global_surface_K'] for y in years], 1)[0]
        assert slope == pytest.approx(case['trend']['temp_trend'])


def test_previous_two_years_and_area_totals():
    p = json.loads((HERE / 'mediterranean.json').read_text())
    assert p['land_km2'] == pytest.approx(23366274.43, abs=.1)
    for label, previous in zip(run.LABELS, [(6.07814, 4.74694), (9.76678, 8.94681)]):
        r = p['cases'][label]
        assert len(r['annual']) == 20
        early = r['windows']['first_two']['land_pct']
        assert (early['Cs'], early['Csb']) == pytest.approx(previous, abs=1.e-5)
        for row in list(r['windows'].values()) + r['annual']:
            v = row['land_pct']
            assert v['Cs'] == pytest.approx(v['Csa']+v['Csb']+v['Csc'], abs=2e-8)
            assert v['temperate'] == pytest.approx(v['Cs']+v['Cw']+v['Cf'], abs=2e-8)
            assert 0 <= v['Csb_wetter_winter'] <= v['Csb'] <= v['warm_temperate']
            assert v['temperate'] <= v['thermal'] <= 100


def test_twenty_year_result_and_season_choice():
    product = json.loads((HERE / 'mediterranean.json').read_text())
    reference, ascent = [product['cases'][label] for label in run.LABELS]
    assert reference['windows']['all']['cells'] == {}
    assert ascent['windows']['all']['cells'] == {'1532': 'Csb'}
    assert product['overlap_pct']['all']['Cs'] == 0
    for case, n in ((reference, 13), (ascent, 18)):
        full = case['windows']['all']
        assert sum(year['site']['Csb'] for year in case['annual']) == n
        assert not full['site']['Csb']
        assert full['land_pct']['Cs'] < full['land_pct']['mild_drier_summer']
        assert full['land_pct']['Csb'] == case['other_calendar_pct']['Csb']
        assert full['warmest_half_pct']['Cs'] < .5
        assert max(v['Cs'] for v in full['shift_pct'].values()) < .5
    cell = ascent['candidate_history']['1532']
    assert cell['first_decade']['Cs'] and cell['first_decade']['cycles_over_10'] == 2
    assert not cell['second_decade']['Cs']
    assert cell['all']['half_year_gap_C'] < .004
    assert cell['all']['Csb'] and cell['all']['north_lit_half_warmer']
    assert not cell['second_decade']['north_lit_half_warmer']
    assert {year['site']['driest_cycle_by_half'][1] for year in ascent['annual']} == set(range(7, 13))


def test_rebuild_with_archived_inputs():
    path = run.ARCHIVE / 'monthly.npz'
    if not path.is_file():
        pytest.skip('The monthly fields are on the Terluna research drive')
    result = run.calculate(HERE / 'coupled_seasons.json', path)
    assert json.loads(json.dumps(result)) == json.loads((HERE / 'mediterranean.json').read_text())
