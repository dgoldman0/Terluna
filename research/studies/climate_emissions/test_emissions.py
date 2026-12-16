"""Checks for the retained evidence, the temperature experiment and both mass balances."""
import math

import numpy as np
import pytest

from research.studies.climate_emissions import budget as b, exposure as e, warm_water
from research.studies.climate_emissions.extract import HERE, digest, read, land_fields


def product():
    return read(HERE/'emission_budget.json')


def test_inputs_and_reproduction():
    assert b.build() == product()
    inputs = read(HERE/'climate_inputs.json')
    source = read(e.COVER/'paired_sources.json')
    assert inputs['producer'] == digest(HERE/'extract.py')
    assert inputs['parents'] == [digest(e.COVER/'paired_sources.json'), digest(e.COVER/'cover_inputs.json')]
    assert inputs['map'] == read(e.COVER/'cover_inputs.json')['producer']['map.npz']
    for row, y in zip(inputs['years'], source['cases']['natural'], strict=True):
        assert (row['weather'], row['ocean'], row['salt']) == (y['raw'], y['series'], y['salt'])
        assert row['surface_K'] == y['global_K'] and row['year'] == y['year']-60
    with pytest.raises(ValueError, match='Wrong input'):
        e.checked(b.INPUT, 'wrong')


def test_native_reader_rejects_bad_time_and_record(tmp_path):
    f = tmp_path/'synthetic'
    def write_record(dest, code, step):
        np.array([32, code, 0, 0, 0, 64, 32, step, 21, 32, 8192], dtype='<i4').tofile(dest)
        np.full(2048, code, dtype='<f4').tofile(dest)
        np.array([8192], dtype='<i4').tofile(dest)
    with f.open('wb') as dst:
        for t in range(120):
            for key in (139, 140, 167, 172, 183, 210, 999):
                write_record(dst, key, 143*(t+1)-1)
    assert np.all(land_fields(f)[183] == 183)
    with f.open('ab') as dst:
        write_record(dst, 140, 142)
    with pytest.raises(AssertionError):
        land_fields(f)
    f.write_bytes(f.read_bytes()[:8500])
    with pytest.raises(ValueError, match='reshape'):
        land_fields(f)


def test_margin_capacity_poles_and_dry_cells():
    water = np.zeros((4, 6), dtype=bool)
    water[0, 0] = True
    adjacent = e.adjacent(water)
    assert adjacent[0, -1] and not adjacent[-1, 0] and adjacent.sum() == 3
    area = np.full(4, .25)
    f = e.shares_by_cell(area, np.array([0., .1, 1.e-35, 1.]), .4)
    assert np.all((0 <= f) & (f <= 1)) and f[0] == 0 and f[-1] == 1
    assert area @ f == pytest.approx(.4)
    with pytest.raises(ValueError):
        e.shares_by_cell(area, np.zeros(4), .1)


def test_water_benchmark_and_units():
    warm = read(HERE/'warm_beds.json')
    doc = read(warm_water.LAKES)
    assert warm['producer'] == digest(HERE/'warm_water.py')
    assert warm['methane'] == digest(warm_water.LAKES)
    assert all(warm['external'][doc[k]['index']] == doc[k]['index_sha256'] for k in ('kinds', 'seas'))
    for key, (state, lane) in e.SCENARIOS.items():
        rows = warm_water.partition(doc, warm['bed_C'], state, lane)['rows']
        for zone in ('lake', 'fresh', 'saline'):
            rebuilt = sum(f/e.arrhenius(t)*e.arrhenius(t) for _, t, f in rows[zone])
            assert rebuilt == pytest.approx(read(b.INPUT)['old_water_Tg'][key][zone])
        assert sum(x[2] for x in rows['fresh']+rows['saline']) == pytest.approx(
            doc['air']['seas_tg_yr'][state][lane])
    assert e.arrhenius(15.) == 1
    assert 56 < e.arrhenius(30.)/e.arrhenius(0.) < 58
    assert e.wetland_rate(10.)/e.wetland_rate(0.) == pytest.approx(2.57)
    assert e.wetland_rate(0.) == pytest.approx(7.5*16.04/12.01)


def test_floor_and_interpolation():
    centres = np.array([[2., 2.], [6., 6.], [11., 9.]])
    fraction = np.array([[1., 1.], [1., 1.], [1., 0.]])
    t = np.array([[20., 19.], [10., 13.], [5., -999.]])
    floor = np.array([5., 13.])
    def at(z):
        return e.at_depth(z, centres, fraction, t, floor)
    np.testing.assert_equal(at(1.), [20., 19.])
    np.testing.assert_equal(at(4.), [15., 16.])
    np.testing.assert_equal(at(8.), [8., 13.])
    np.testing.assert_equal(at(100.), floor)
    np.testing.assert_equal(at(-1.), floor)


def test_same_history_areas_temperature_and_oxygen():
    data = read(b.INPUT)
    for y in data['years']:
        start = y['land'][0]
        for land in y['land']:
            offset = land['offset']
            for key in ('air_C', 'soil_C'):
                assert land[key] == pytest.approx(start[key]+offset)
            assert land['dry'] == start['dry'] and land['full'] == start['full']
            for m in land['margin']:
                assert m['upland_area']+m['share']*e.AREA == pytest.approx(land['land_area'])
                assert 0 <= m['tighter'] <= m['upland_exposed'] <= m['wider'] <= m['upland_thermal']
            oceans = [s for s in y['water'] if s['offset'] == offset]
            assert sum(z['area'] for z in oceans)+land['land_area'] == pytest.approx(e.AREA)
            assert 34.9 < oceans[-1]['salt'] < 35.1
            assert oceans[-1]['saturation_mg_L'] < oceans[-1]['if_fresh_mg_L']
            assert all(u['saturation_mg_L'] == u['if_fresh_mg_L'] for u in oceans[:2])
        for zone in b.ZONES:
            rows = [s for s in y['water'] if s['zone'] == zone]
            assert all(r['bed_C'] == pytest.approx(rows[0]['bed_C']+r['offset']) for r in rows)
            assert rows[0]['saturation_mg_L'] > rows[1]['saturation_mg_L'] > rows[2]['saturation_mg_L']
            for r in rows:
                assert r['methane_Tg']['poor'] >= r['shallow_only_Tg']['poor']


def test_controls_and_mass():
    d = product()
    for case in d['decadal']:
        ch = case['methane']
        r = ch['cases']['temperature']
        src = np.array(ch['food_Tg'])+ch['margin_Tg']
        np.testing.assert_allclose(r['before_Tg'], src+r['water_Tg'])
        np.testing.assert_allclose(r['net_sources_Tg'], src*.1+r['water_Tg'])
        assert r['water_Tg'] == pytest.approx(sum(x['poor_Tg'] for x in case['water'].values()))
        for name, s in ch['cases'].items():
            k = s['uptake_Tg_ppm']
            for i, v in enumerate(s['net_sources_Tg']):
                assert s['no_removal_ppm'][i]*k == pytest.approx(v)
                assert s['after_100y_ppm'][i] == pytest.approx(1.87+(v/k-1.87)*(-math.expm1(-100*k/1760)))
                for lim in s['ceilings']:
                    assert lim['steady_ppm'][i] <= lim['ppm']
                    assert v == pytest.approx(k*lim['steady_ppm'][i]+lim['removal_Tg'][i])
                    assert max(-lim['margin_Tg'][i], 0.) == pytest.approx(lim['removal_Tg'][i])
                    if lim['prevention_pct'][i] > 0:
                        gross = s['before_Tg'][i]-s['water_Tg']
                        assert gross*(1-lim['prevention_pct'][i]/100)+s['water_Tg'] == pytest.approx(k*lim['ppm'])


def test_nitrogen_mass_and_time():
    for r in product()['decadal']:
        n = r['nitrous']
        for case in n['cases'].values():
            for i, v in enumerate(case['total']):
                assert v == pytest.approx(sum(case[k][i] for k in ('soil', 'fresh', 'salt'))+n['food_Tg_N'][i])
                assert case['years_with_95pct'][i]*case['after_95pct'][i] == pytest.approx(n['stock_Tg_N_ppm']*.1)
                assert case['years_to_limit'][i]*case['annual_ppb'][i] == pytest.approx(100.)
                assert case['water_uncut'][i] >= case['after_95pct'][i]
        scale = sum(r['water'][k]['area']*r['water'][k]['n_index'] for k in ('lake', 'fresh'))
        assert n['cases']['temperature']['fresh'][0] == pytest.approx(.0003*14.007*scale)


def test_decision_thresholds():
    d = product()
    assert len(d['annual']) == 10 and d['annual']['29'][0]['surface_C'] == pytest.approx(11.368, abs=.001)
    for i, case in enumerate(d['decadal']):
        assert case['surface_C'] == pytest.approx(11.19364+case['offset_C'], abs=.00001)
        c = case['methane']['cases']
        assert c['temperature']['ceilings'][0]['removal_Tg'][1] > 0
        assert c['half_activity']['ceilings'][1]['removal_Tg'] == [0., 0.]
        assert c['half_broad']['ceilings'][1]['margin_Tg'][1] < 0
        assert c['combined']['ceilings'][1]['margin_Tg'][1] < 0
        for tag in ('dry_moist_margin_Tg', 'nitrous_Tg_N', 'methane_Tg'):
            v = np.mean([y[i][tag] for y in d['annual'].values()], axis=0)
            ref = {'dry_moist_margin_Tg': c['half_activity']['ceilings'][1]['margin_Tg'],
                   'nitrous_Tg_N': case['nitrous']['cases']['temperature']['total'],
                   'methane_Tg': c['temperature']['net_sources_Tg']}[tag]
            np.testing.assert_allclose(v, ref)
