"""Analytic limits, provenance and independent checks on the GEEKOM records."""
from dataclasses import asdict
import json

import numpy as np
import pytest

from research.studies.settlement_heat import transfer as tr


@pytest.fixture(scope='module')
def result():
    return json.loads((tr.HERE / 'transfer.json').read_text())


def test_identity_and_site(result):
    _, weather, profiles = tr.inputs()
    assert result['schema'] == 'terluna.research.settlement-transfer/1'
    producer = result['producer']
    assert producer['sha256'] == tr.digest(tr.HERE / producer['file'])
    assert producer['inputs'] == tr.PINS
    assert producer['gravity_m_s2'] == tr.G
    assert producer['stefan_boltzmann_W_m2_K4'] == tr.SB
    assert result['parameters'] == {k: asdict(v) for k, v in tr.experiments().items()}
    manifest = json.loads((tr.HERE / 'profiles.json').read_text())
    assert set(weather['cases']) == set(manifest['inputs']) == set(result['cases'])
    for key, row in weather['cases'].items():
        assert row['atmosphere_sha256'] == manifest['inputs'][key]['raw']
        p = {k.removeprefix(key+'_'): v for k, v in profiles.items() if k.startswith(key+'_')}
        assert all(np.isfinite(v).all() for v in p.values())
        np.testing.assert_array_equal(p['hus'][[0, -1]], p['hus'][[1, -2]])
        z, speed, barriers = tr.atmosphere(p)
        assert z.shape == (120, 6) and np.all(np.diff(z) > 0)
        assert np.all((z[:, 0] > 270) & (z[:, 0] < 330))
        assert np.all(np.diff(barriers) >= 0)
        assert np.all(barriers[:, 0] == 0)
        site = result['cases'][key]['site']
        assert site['median_wind_first_m_s'] == pytest.approx(np.median(speed[:, 1]))


def test_uniform_wind_and_neutral_profile():
    # 3 K through 1 km. In a uniform 2 m/s wind the export divided
    # by stored energy is exactly wind speed divided by fetch.
    z = np.array([300., 1000.])
    for cap, depth in [(None, 1000.), (0., 300.), (425., 425.)]:
        c = tr.column(z, [2., 2., 2.], [0., 0.], 1500., 20000., cap=cap)
        e = 1500 * depth * 3
        assert c.read(e) == pytest.approx((3., e * 2 / 20000, depth))
        assert c.read(0.) == (0., 0., 0.)
        with pytest.raises(ValueError):
            c.read(-1.)


def test_stability_and_wind_shear():
    # Two equally thick slabs, second with an onset at 2 K and 3x the wind.
    c = tr.column(np.array([100., 200.]), [1., 3., 3.], [0., 4.], 1000., 10000., slices=1)
    assert c.read(100000.) == pytest.approx((1., 10., 100.))
    assert c.read(400000.) == pytest.approx((3., 60., 200.))
    # With a linear 4 K barrier and 2 K at the bottom, the anomaly
    # integrates to 200 K m below the first level and 50 K m above.
    c = tr.column(np.array([100., 200.]), [1., 3., 3.], [0., 4.], 1000., 10000.)
    assert c.read(250000.) == pytest.approx((2., 35., 150.))


def test_store_shifts_energy_across_year_boundary():
    trial = tr.experiments()['air_store']
    dark = np.array([1, 1, 0, 0, 0, 0, 1, 1, 1, 1], bool)
    power = np.asarray(tr.delivery(dark, trial, 346.875, 71.5))
    assert np.min(power) > 0
    assert power.mean() == pytest.approx(346.875)
    shifted = 2e9 * 1000 * 4186 * 10  # 100 km² × 20 m, in joules for the whole district
    for select, sign in ((dark, 1), (~dark, -1)):
        assert np.sum(power[select] - 346.875) * 400e6 * 71.5 * 3600 == pytest.approx(sign * shifted)
    with pytest.raises(ValueError):
        tr.delivery(dark, trial, 10., 71.5)


def test_energy_accounting(result):
    for case in result['cases'].values():
        assert case['max_unheated_rise_K'] == 0
        assert case['trials'].keys() == result['parameters'].keys()
        for name, row in case['trials'].items():
            assert abs(row['error_W_m2']) < 1e-7 and abs(row['storage_W_m2']) < 1e-6
            assert row['supply_W_m2'] == pytest.approx(
                row['export_W_m2'] + row['radiation_W_m2'] + row['evaporation_W_m2']
                - row['local_return_W_m2'] + row['makeup_W_m2'] + row['storage_W_m2'], abs=2e-6)
            direct = row['supply_W_m2'] if result['parameters'][name]['route'] == 'air' else 0.
            assert row['export_W_m2'] == pytest.approx(
                direct + row['ground_to_air_W_m2'] + row['lake_to_air_W_m2'] + row['local_return_W_m2'],
                abs=2e-6)
            assert row['min_control_lake_C'] > 0 and row['peak_lake_C'] < 100
        for diff in case['refinement_absolute_difference'].values():
            for field, delta in diff.items():
                assert delta <= (.25 if field == 'median_half_time_h' else .003)


def test_mixing_and_storage_comparisons(result):
    for key in ('reference_2', 'ascent_2'):
        t = result['cases'][key]['trials']
        cycles = [t[f'air_{cap}m']['coolest_cycle_C'] for cap in (350, 400, 425, 450, 475, 500, 1000)]
        assert all(x > y for x, y in zip(cycles, cycles[1:]))
        assert cycles[1] > 18 > cycles[3]
        assert t['air_400m']['coldest_interval_C'] < 18
        assert {t[k]['supply_W_m2'] for k in ['air', 'ground', 'lake', 'air_store']} == {346.875}
        assert 18 > t['air']['coolest_cycle_C'] > t['ground']['coolest_cycle_C'] > t['lake']['coolest_cycle_C']
        assert t['air']['turnovers_ge_one'] == 120
        assert t['air_store']['night_rise_K'] > t['air_deep_lake']['night_rise_K']
        day = [t[k] for k in ('air_day', 'ground_day', 'lake_day', 'lake_deep_day')]
        assert all(x['last_dark_interval_rise_K'] < y['last_dark_interval_rise_K'] for x, y in zip(day, day[1:]))
        assert 0 < day[0]['median_half_time_h'] < day[1]['median_half_time_h'] < day[2]['median_half_time_h']
        assert day[3]['median_half_time_h'] is None
        assert all(r['dawn_storage_MJ_m2'] < r['dusk_storage_MJ_m2'] for r in day)
