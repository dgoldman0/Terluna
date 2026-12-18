"""Check the source assumptions, water geometry, local time and annual handoffs."""
import json
from pathlib import Path

import numpy as np
import pytest

from research.studies.water_lock import combine, methane_forcing as forcing
from research.studies.water_lock import source_rates as rates, vertical_water as atlas

HERE = Path(__file__).resolve().parent


def test_inputs_and_uncapped_inventory():
    data = json.loads((HERE/'rates.json').read_bytes())
    assert rates.rates() == data
    def step(methane, anomaly):
        return forcing.advance(methane, data['start_K']+anomaly, data, 31558149.504)
    q = data['initial_ppm']
    assert 22.56 < q < 22.57
    original = json.loads((HERE.parent/'starting_atmosphere/methane.json').read_bytes())
    balance = original['cases']['reference']['vs_coupled']
    assert abs(step(q, balance)['change_ppm']) < 1.e-12
    assert step(q, 0.)['change_ppm'] < 0 < step(q, 3.)['change_ppm']
    assert step(q, 3.1)['clipped'] and not step(q, 3.)['clipped']
    assert step(q, 3.1)['change_ppm'] == step(q, 3.)['change_ppm']
    a = step(1.87, 2)
    assert a['earth_years'] == pytest.approx(357.5/365.25636, rel=1.e-6)
    assert a['emitted_Mt']-a['removed_Mt'] == pytest.approx(a['change_ppm']*data['Mt_per_ppm'])


def test_path_interpolation():
    nodes = np.array([21.5, 22.56, 23.])
    tables = np.arange(9.).reshape(3, 3)
    for x, y in zip(nodes, tables, strict=True):
        np.testing.assert_array_equal(forcing.lookup(nodes, tables, x), y)
    np.testing.assert_allclose(forcing.lookup(nodes, tables, 22.03), [1.5, 2.5, 3.5])
    with pytest.raises(ValueError):
        forcing.lookup(nodes, tables, 20.)
    with pytest.raises(ValueError):
        forcing.verify_spectrum(dict(rows={'bad': dict(top_error_W_m2=.15)}))


def test_interfaces_and_below_ground():
    sigma = np.array([.1, .4, .8])
    half = np.array([.2, .6, 1.])
    height = -np.log(sigma)[:, None, None]*np.ones((3, 2, 2))*10000
    face = atlas.edges(sigma, half, height)
    np.testing.assert_allclose(face[:, 0, 0], -np.log(half)*10000)
    levels = np.array([[-10., 0.], [2500., 50000.]])
    np.testing.assert_allclose(combine.sample(face, 3*face+1, levels),
                               [[np.nan, 1.], [7501., np.nan]])
    with pytest.raises(ValueError):
        atlas.edges(sigma, sigma, height)
    with pytest.raises(ValueError):
        combine.sample(face[::-1], 3*face, levels)


def test_local_sun_clock():
    for h in (0., 6., 12., 18.75, 23.98):
        hours = h+np.arange(64)*24./64
        z = np.cos((hours-12)*np.pi/12)[None]+np.linspace(-.1, .1, 32)[:, None]
        error = (atlas.solar_hour(z)-hours+12) % 24-12
        np.testing.assert_allclose(error, 0., atol=1.e-11)


def test_dry_spells_and_events_through_restarts():
    def count(xs):
        stats = {}
        for i, x in enumerate(xs):
            atlas.update_spell(stats, x, i)
        return stats
    blocks = np.arange(256)[None] & (1 << np.arange(8))[:, None] > 0
    expected = count(blocks)
    for i in range(1, len(blocks)):
        joined = atlas.join_spells(count(blocks[:i]), count(blocks[i:]), i, len(blocks)-i)
        for key in expected:
            np.testing.assert_array_equal(joined[key], expected[key])
    assert expected['longest'][0] == 8 and expected['starts'][0] == 0
    assert expected['longest'][-1] == 0 and expected['starts'][-1] == 1


def test_missing_data_are_rejected(tmp_path):
    (tmp_path/'sky_0.bin').write_bytes(b'truncated')
    with pytest.raises(ValueError):
        atlas.sky_maps(tmp_path)
    with pytest.raises(ValueError):
        combine.read(tmp_path/'sky_0.bin', '0'*64)
    with pytest.raises(ValueError):
        combine.combine(tmp_path, 'control', 29, 30, tmp_path/'mixed.npz')


def test_year_29_replay_and_first_inventory_steps():
    from research.studies.water_lock import audit
    summary = combine.read(HERE/'pilot_audit.json')
    assert summary['script'] == combine.digest(Path(audit.__file__))
    assert summary['producer']['atmosphere'] == combine.read(HERE/'reference.json')['producer']['atmosphere']
    assert summary['reviews'] == []
    control, first, second = summary['years']
    assert control['temperature_K'] == 284.5179828000669 and control['trace_W_m2'] == 0.
    assert first['start_ppm'] == rates.rates()['initial_ppm']
    assert first['end_ppm'] == second['start_ppm'] and second['start_ppm'] > second['end_ppm']
    assert max(x['water_error_mm_day'] for x in summary['years']) < 1.e-9
    assert first['trace_W_m2'] > 0 and second['deep_W_m2'] > 1.
    for name, years in [('reference', [control]), ('warming', [first, second])]:
        meta = combine.read(HERE/f'{name}.json')
        assert meta['producer']['exporter'] == combine.digest(Path(combine.__file__))
        assert meta['producer']['reader'] == combine.digest(Path(atlas.__file__))
        assert meta['producer']['water'] == combine.digest(HERE/'water.inc')
        assert [x['source'] for x in meta['years']] == [x['water_record'] for x in years]
        assert meta['temperature_K'] == pytest.approx(np.mean([y['temperature_K'] for y in years]))
        assert meta['ground_mm_day'] == pytest.approx(np.mean([y['ground_mm_day'] for y in years]))
        d = meta['dry_land']['above_sea']
        assert .8 < d['45']['snow_dry']/d['45']['snow_out'] < .9
        assert d['10']['rain_dry']+d['10']['snow_dry'] < 1.e-6


def test_temperature_alone_cannot_pass():
    from research.studies.water_lock.audit import review, TARGET
    years = [dict(year=i, temperature_K=TARGET, net_W_m2=0., start_ppm=22., end_ppm=22.,
                  ocean_W_m2=0., deep_W_m2=0.) for i in range(20)]
    with pytest.raises(ValueError):
        review(years[:-1])
    assert review(years)['eligible']
    for name in ('net_W_m2', 'ocean_W_m2', 'deep_W_m2'):
        assert not review([dict(y, **{name: -2.}) for y in years])['eligible']
    assert not review([dict(y, temperature_K=TARGET+.2) for y in years])['eligible']
    assert not review([dict(y, temperature_K=TARGET+.008*(y['year']-9.5)) for y in years])['eligible']
    assert not review([dict(y, net_W_m2=.03*(y['year']-9.5)) for y in years])['eligible']


def test_altitudes_follow_moving_faces():
    from research.studies.water_lock.flight_heights import cross, HEIGHTS
    receipt = combine.read(HERE/'altitudes_35_35.json')
    near = combine.read(HERE/'crossing35.json')
    assert receipt['records'] == [near['years'][0]['source']]
    assert receipt['script'] == combine.digest(HERE/'flight_heights.py')
    assert receipt['height_km'] == list(HEIGHTS)
    np.testing.assert_allclose(receipt['mean_levels']['snow_dry'],
                               [near['dry_land']['above_sea'][str(int(k))]['snow_dry'] for k in HEIGHTS])
    assert abs(receipt['mean_levels']['snow_dry'][4]-receipt['interval']['snow_dry'][4]) < 1.e-5
    assert receipt['interval']['snow_dry'][0] == receipt['interval']['rain_dry'][0] == 0.
    z = np.array([[[80000., 70000.]], [[15000., 30000.]], [[0., 0.]]])
    calculated = cross(z, z*.002)
    np.testing.assert_allclose(calculated, np.broadcast_to(2*HEIGHTS[:, None, None], calculated.shape))
    with pytest.raises(ValueError):
        cross(z[::-1], z)


def test_full_light_windows_and_local_inventory():
    from research.studies.water_lock import full_light, local_methane
    report = combine.read(HERE/'full_light.json')
    assert report['producer']['script'] == combine.digest(Path(full_light.__file__))
    assert report['comparison_K'] == 287.52
    assert report['max_closure_mm_day'] < 1.e-9
    assert report['years'] == 20*len(report['windows'])
    expected = 30
    for window in report['windows']:
        assert window['first'] == expected
        expected += 20
        assert window['last'] == expected-1
        climate = window['climate']
        assert window['stable_with_full_light'] == (climate['passed'] and climate['small_imbalance'])
        assert window['warming_K'] == pytest.approx(climate['temperature_K']-report['reference_K'])
        methane = window['last_methane']
        assert methane['year'] == window['last']
        assert methane['effect_above_3K_ppm'] == pytest.approx(methane['local_ppm']-methane['normalized_ppm'])
        assert methane['local_minus_recorded_ppm'] == pytest.approx(methane['local_ppm']-methane['recorded_ppm'])
        terms = methane['source_terms']
        assert terms['source'] == pytest.approx(terms['wetland']+terms['food']+terms['aquatic'])
        check = local_methane.follow(terms, methane['local_ppm']-methane['change_ppm'], rates.rates(),
                                     methane['temperature_K'], 31558149.504)
        assert check['end_ppm'] == pytest.approx(methane['local_ppm'])
        for p in window['water']['profiles']:
            assert 0 <= p['rain_dry'] <= p['rain_out']
            assert 0 <= p['snow_dry'] <= p['snow_out']
            assert 0 <= p['episode_dry_fraction'] <= p['episode_fraction'] <= 1
            assert 0 <= p['mean_longest_gap_days'] <= window['days']
    first = report['windows'][0]
    assert first['last_K'] == pytest.approx(289.8432, abs=.0001)
    assert not first['stable_with_full_light']
    assert first['water']['profiles'][4]['snow_dry'] == pytest.approx(.03964, abs=.00001)


def test_radiation_history_and_common_dry_cells():
    from research.studies.water_lock import energy_history as history
    data = combine.read(HERE/'energy_history.json')
    report = combine.read(HERE/'full_light.json', data['full_light'])
    assert data['producer']['exporter'] == combine.digest(Path(history.__file__))
    assert data['producer']['model'] == report['producer']
    assert len(data['years']) == report['years'] == 100
    assert [r['year'] for r in data['years']] == list(range(30, 130))
    assert data['dry_cells'] > 0
    for r in data['years'] + data['decades']:
        assert r['absorbed']-r['outgoing'] == pytest.approx(r['net'], abs=1.e-9)
        assert r['clear_absorbed']+r['cloud_solar'] == pytest.approx(r['absorbed'])
        assert r['clear_outgoing']-r['cloud_thermal'] == pytest.approx(r['outgoing'])
        assert r['vapour'] > 0 and 0 <= r['cover'] <= 1
    for i, (fixed, w) in enumerate(zip(data['common_dry'], report['windows'], strict=True)):
        years = data['years'][20*i:20*(i+1)]
        assert fixed['last'] == years[-1]['year'] == w['last']
        assert data['dry_land_share'] <= w['water']['land_fraction']
        assert 0 <= fixed['ground'] < .1
        assert np.mean([r['K'] for r in years]) == pytest.approx(w['climate']['temperature_K'])
        assert np.mean([r['rain'] for r in years]) == pytest.approx(w['ground_mm_day'], rel=1.e-6)
        assert years[-1]['ppm'] == w['last_methane']['recorded_ppm']
        assert years[-1]['local_ppm'] == w['last_methane']['local_ppm']
        assert np.all(np.asarray(fixed['snow_dry']) <= fixed['snow_out'])
        assert np.all(np.asarray(fixed['rain_dry']) <= fixed['rain_out'])
        region = data['regions'][i]
        assert region['last'] == fixed['last'] and region['cells'] >= data['dry_cells']
        for high, low in zip(region['above_point_one'], region['above_ground'], strict=True):
            assert 0 <= high <= low <= 1
        assert len(region['above_ground']) == len(data['km']) == 6


def test_clear_mean_columns_use_the_saved_atmosphere():
    comparison = combine.read(HERE/'clear_columns.json')
    history = combine.read(HERE/'energy_history.json')
    for name, digest in comparison['producer'].items():
        if name.endswith('.py'):
            assert combine.digest(HERE/name) == digest
    ref, end = comparison['rows']
    assert ref['year'] == 29 and end['year'] == 129
    assert ref['ppm'] == rates.rates()['initial_ppm']
    assert end['ppm'] == history['years'][-2]['ppm']
    for column, row in ((ref, history['reference']), (end, history['years'][-1])):
        assert column['reduction'] == row['weather']
        assert column['profile']['model_vapour_kg_m2'] == pytest.approx(row['vapour'])
        assert column['rebuilt_vapour_kg_m2'] > 0
        np.testing.assert_allclose(np.subtract(column['model'], column['direct']), column['error'])
    assert max(map(abs, ref['error'])) < .1
    assert end['profile']['skin'] == pytest.approx(history['years'][-1]['K'])
