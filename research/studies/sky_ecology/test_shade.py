"""Checks on moving daylight, usable light, water and attachment."""
import json
import os
import numpy as np
import pytest

from shared.constants import MOON_RADIUS, JULIAN_DAY
from . import shade as model, sun_paths as paths


CFG, DATA, DIGESTS = model.inputs()
C = CFG['trial']
P = model.parameters(DATA)
OUT = model.HERE/'results/shade.json'
Z = json.loads(OUT.read_bytes())


def flat(east=0., ground=0.):
    grid = np.zeros((3, 4, 3, 4, 7))
    grid[:] = [east, 0., 288., 1000., 100000., .025, ground]
    sec = DATA['wind']['sun']['output_interval_s']
    return dict(grid=grid, lat=np.array([70., 0., -70.]), lon=np.arange(4)*90.,
                seconds=sec, phases=-paths.OMEGA * np.arange(4)*sec)


def launch(wind, **overrides):
    trial = dict(C, latitudes_deg=[0], hours_deg=[0])
    trial.update(overrides)
    return paths.tracks(wind, trial, P, P['speed'], 0)


def test_pins_and_result():
    assert Z['producer']['inputs_sha256'] == DIGESTS
    assert Z['producer']['archives_sha256'] == CFG['archives']
    assert set(Z['years']) == set(CFG['archives'])
    assert Z['physiology']['speed'] == pytest.approx(P['speed'], rel=1.e-9)
    for source, sha in CFG['archives'].items():
        old = DATA['wind']['producer']['inputs'].get('climate/gcm/runs/'+source)
        assert not old or sha.startswith(old)


def test_reject_substitution(tmp_path):
    path = tmp_path/'wrong.nc'
    path.write_bytes(b'not the archived model year')
    with pytest.raises(ValueError, match='archive hash mismatch'):
        model.verify(path, next(iter(CFG['archives'].values())))


def test_geometric_clock():
    lon = np.linspace(0, 360, 64, endpoint=False)
    seconds = flat()['seconds']
    a = .2 - paths.OMEGA * np.arange(8)*seconds
    incident = 1+np.cos(np.deg2rad(lon)[None, None, :] - a[:, None, None])
    phi, error = paths.clock(incident, lon, seconds)
    np.testing.assert_allclose(phi, a)
    assert error < 1.e-10
    with pytest.raises(ValueError, match='solar phase'):
        paths.clock(incident[::-1], lon, seconds)


def test_signed_progress_and_shear():
    sun = paths.OMEGA*(MOON_RADIUS+1000*C['start_km'])
    for sign in (-1., 0., 1.):
        track = launch(flat((sign-1)*sun))
        expected = np.rad2deg(sign*paths.OMEGA*3600*C['duration_h'])
        assert track['final_hour'][0, 0] == pytest.approx(expected, abs=1.e-10)
        assert track['final_hour'][1, 0] > expected > track['final_hour'][2, 0]
    wind = flat()
    wind['grid'][0, ..., paths.U] = -2*sun
    track = launch(wind, hours_deg=[100])
    assert track['final_hour'][3, 0] < 90 < track['final_hour'][0, 0]
    assert np.any(np.diff(track['history'][:, 3, 0, 0]) < 0)


def test_interpolation_and_terrain():
    w = flat()
    w['grid'][1, 1, :, 0, paths.U] = 8.
    sample = paths.sample(w, .5, np.array([.5]), np.array([15.]), np.array([-45.]))
    assert sample[0, paths.U] == pytest.approx(1.)
    track = launch(flat(ground=5100.))
    assert track['ok'][:, 0].tolist() == [True, True, True, False, True]


def test_transit_cost_and_bounds():
    z = np.array([5., 10., 15.])
    for h in (0., C['duration_h']):
        np.testing.assert_allclose(paths.itinerary(h, z, C, P), C['start_km'])
    np.testing.assert_allclose(paths.itinerary(30., z, C, P), z)
    assert paths.itinerary(P['up_s']/7200, z, C, P)[2] == pytest.approx(15.)
    assert paths.itinerary(P['down_s']/7200, z, C, P)[0] == pytest.approx(5.)
    b = model.bounds(DATA, C)
    assert b['fill_10km'] < b['fill_15km'] < b['design_limit'] < b['fill_20km']
    assert b['reference_leg_water_g_m2']['down_s'] > P['water_allowance']
    for k, value in b['hold_west_m_s'].items():
        assert value == pytest.approx(b['hold_west_m_s']['0']*np.cos(np.deg2rad(float(k))))


def test_evaporation_scaling_and_cooling():
    rows = model.bounds(DATA, C)['drops']
    env = DATA['aero']['water']['air_10km']
    for rh in C['drop_rh']:
        group = [r for r in rows if r['rh'] == rh]
        times = [r['dry_seconds']/r['diameter_um']**2 for r in group]
        np.testing.assert_allclose(times, times[0])
        assert group[0]['surface_k'] < env['temperature_c']+273.15
    assert np.all(np.diff([r['dry_seconds'] for r in rows if r['diameter_um']==10]) > 0)
    with pytest.raises(ValueError):
        model.evaporation(286., 100000., 1., {}, 10.)


def test_occupancy_and_rare_growth():
    w = flat()
    # One of four frames has two of four meridians exactly on the horizon.
    assert paths.sky(w, C)['occupancy'][0]['daylight'] == pytest.approx(7/16)
    w['phases'] += .02
    rows = paths.sky(w, C)['occupancy']
    assert len(rows) == 6
    for r in rows:
        assert r['daylight'] == pytest.approx(.5)
        assert r['cloud_active'] == pytest.approx(.0125)
        assert r['rh_active'] == [0., 0., 0.]
    habitat = DATA['plankton']['habitat']
    for b in Z['limits']['active_fraction_all_hours']:
        for survival in (1., .9):
            fraction = model.attachment(habitat, .02, b, survival, 1.)
            rate = ((.02*(1-fraction)+.5*fraction)-b['needed'])*habitat['rate_day']
            assert survival*np.exp(rate*habitat['period_days']) == pytest.approx(1.)
        assert model.attachment(habitat, 0., b, 1., .1) is None
        assert model.attachment(habitat, .3, b, 1., 1.) == 0.


def test_same_carbon_same_weather():
    ts = launch(flat())['history'][:, 0]
    base = model.water(ts, 1., P, C, warm=False)
    less = model.water(ts, 1., P, C, .5, warm=False)
    assert base['possible'].all() and less['possible'].all()
    np.testing.assert_allclose(base['dose'], less['dose'])
    assert model.water(ts, 1., P, C)['dose'][0] > base['dose'][0]
    assert not model.water(ts, 1., P, C, 0.)['possible'].any()
    ts[..., 2] = 250.
    assert not model.water(ts, 1., P, C)['possible'].any()


def test_storage_cannot_borrow_tomorrows_light():
    trial = dict(capacity=np.ones((72, 1)), price=np.ones((72, 1))*P['reference_price'])
    cost = 3*P['daily_carbon']
    assert model.buffered(P, C, trial, cost, P['reference_supply']*1.01)['restored'].all()
    assert not model.buffered(P, C, trial, cost, 0.)['covered'].any()
    trial['capacity'][:40] = 0.
    assert not model.buffered(P, C, trial, cost, P['reference_supply']*2)['covered'].any()


def test_product_consistency_and_refinement():
    for y in Z['years'].values():
        r = y['refinement']
        assert r['max_median_change_deg'] < .03
        assert r['max_median_saving_change'] < .001
        assert r['max_valid_count_change'] <= 2
        assert r['max_covered_count_change'] <= 2
        assert 0 < y['sky']['high_evening_back_below_forward_above'] < 1
        for group in y['routes'].values():
            assert group['shade_can_pay'] <= group['folded_can_pay'] <= group['drift_can_pay']
            assert group['drift_valid'] <= group['launched']
            for item in group['options'].values():
                assert item['paired_can_pay'] + item['added_access'] == item['can_pay']
                assert item['can_pay'] <= item['valid']
                assert item['western_sunrise'] <= item['ever_reversed']
            for store in group['stores'].values():
                assert store['reference_restored'] <= store['reference_repaid'] <= store['reference_covered']
                assert store['dry_covered'] <= store['reference_covered'] <= store['valid']
        assert y['routes']['all']['options']['drift']['water_saving'] == 0.


@pytest.mark.skipif(os.getenv('TERLUNA_SHADE_REBUILD') != '1', reason='needs both NetCDF years and netCDF4')
def test_archive_rebuild():
    assert model.rendered() == OUT.read_text()


@pytest.mark.skipif(os.getenv('TERLUNA_SHADE_REBUILD') != '1', reason='needs both NetCDF years and netCDF4')
def test_western_rise_above_spherical_limb():
    """Check that the reversals also survive the lower horizon at altitude.

    Count only intervals with both samples already at cruise height. This
    removes rises due to ascent and excludes events on the descent itself.
    """
    for name, sha in CFG['archives'].items():
        path = model.ARCHIVE/name
        model.verify(path, sha)
        cfg = dict(C, latitudes_deg=[-70, -60, 60, 70], hours_deg=[60, 80, 100])
        w = paths.weather(path, DATA['wind'], cfg)
        reference = Z['years'][name]['routes']['high_evening']['options']
        for step in (1., .5):
            cfg['step_hours'] = step
            r = model.launch(w, cfg, P)
            for mode, km in [('drift', 10), ('lower', 5)]:
                i = r['names'].index(mode)
                hist = r['history'][:, i]
                angle = np.vstack((r['start_hour'], hist[..., 0]))
                lat = np.vstack((r['start_lat'], hist[..., 5]))
                hours = np.r_[0., (np.arange(len(hist))+.5)*step]
                level = paths.itinerary(hours, np.full_like(hours, km), cfg, P)
                steady = (level[1:] == km) & (level[:-1] == km)
                altitude = np.arcsin(np.cos(np.deg2rad(lat))*np.cos(np.deg2rad(angle)))
                horizon = -np.arccos(MOON_RADIUS/(MOON_RADIUS+km*1000))
                events = ((altitude[1:] > horizon) & (altitude[:-1] <= horizon)
                          & (np.diff(angle, axis=0) < 0) & steady[:, None])
                valid = r['ok'][0] & r['ok'][i]
                assert valid.sum() == reference[mode]['valid']
                count = int((events.any(axis=0) & valid).sum())
                if mode == 'drift':
                    assert count == 0
                elif name.startswith('A28_dim5'):
                    assert count == 22
                else:
                    assert count == (17 if step == 1. else 18)
