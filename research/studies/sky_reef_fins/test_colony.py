"""Controls on the two independent colony calculations."""
import json
import math

import numpy as np
import pytest

from research.studies.sky_reef_fins import choice as c, renewal as r, run_colony as run
from shared.constants import JULIAN_DAY

BASE, OLD, P, ORGANS, SCENARIO, _ = run.inputs()
DATA = (run.HERE/'results/colony.json').read_text()
RESULT = json.loads(DATA)
CFG = SCENARIO['choice']
REF = OLD['reference']
N = ORGANS['control']['low']['working_sites']
RING = c.geometry(REF, N, BASE['control']['command_turn_fraction'], CFG['rim_groups'])
FIELDS = c.fields(RING, CFG)


def test_exact_regeneration():
    assert run.rendered() == DATA


@pytest.mark.parametrize('shape', ['low', 'high'])
@pytest.mark.parametrize('mode,extra', [('wet', 0.), ('wet_and_air', P.extra_air)])
def test_path_and_time_resolution(shape, mode, extra):
    row = ORGANS['mechanics'][shape]['correction']
    m = BASE['mechanics']
    b = ORGANS['control'][shape]['boost_needed_one_gap']
    a, twice, four = RESULT['renewal'][shape]['paths'][mode]
    fine = r.traction(P, m, row, extra, 1, SCENARIO['renewal']['load_marker_mpa'], b, 46080)
    assert a['area_mm2_each'] == pytest.approx(row[mode]['tendon_section_mm2'], rel=2.e-5)
    assert a['backup_peak_mpa'] == pytest.approx(fine['backup_peak_mpa'], rel=1.e-6)
    assert a['backup_peak_mpa'] > m['tendon_allowable_pa']/1.e6
    for side in ['positive', 'negative']:
        assert a[side]['seconds_above'] == pytest.approx(fine[side]['seconds_above'], abs=.004)
        assert a[side]['excursions_per_beat'] == fine[side]['excursions_per_beat']
        assert a[side]['mean_mpa'] == pytest.approx(2*twice[side]['mean_mpa'])
        assert four[side]['seconds_above'] == 0


def test_flexure_and_coupon_units():
    assert r.flexure(.2, 20, math.radians(80)) == pytest.approx(math.pi/450)
    sample = r.reference_coupon(SCENARIO['renewal']['coupon'])
    assert math.log10(sample['seconds']/303000) == pytest.approx(-.043*(28-11.5))
    assert sample['cycles'] == pytest.approx(sample['seconds']*1.1)


@pytest.mark.parametrize('shape', ['low', 'high'])
def test_rotation_conserves_beat_demand_and_serial_budget(shape):
    x = RESULT['renewal'][shape]
    quarter, full = x['schedules'][2:4]
    assert quarter['hot_site_life_days'] == pytest.approx(4*full['hot_site_life_days'])
    assert REF['sites']*full['rotated_cycles_year'] == pytest.approx(N*full['hot_site_cycles_year'])
    assert full['blade_starts_year']*full['life_cycles'] == pytest.approx(N*x['beats_year'])
    a = x['three_fin_service'][1]
    groups = N//3
    # In a tight round each group rests once and covers for two others.
    length = SCENARIO['renewal']['rebuild_days']*JULIAN_DAY
    total = ((groups-3)+2*(1+x['boost']))*length/x['period_s']
    assert a['minimum_for_serial'] == pytest.approx(total)
    assert not a['fits_one_at_a_time']
    assert r.staggered(x['period_s'], groups, x['boost'], math.ceil(total), length/JULIAN_DAY)['fits_one_at_a_time']


def test_signed_moments_and_fixed_flow_units():
    q = FIELDS['water_short']
    turn, loss = c.local(RING, q, CFG)
    assert c.local(RING, q[::-1], CFG) == pytest.approx((-turn, loss))
    assert c.local(RING, FIELDS['even_glow'], CFG)[0] == pytest.approx(0.)
    assert c.orders(RING, 1.) == pytest.approx((1., .1))
    # Independently sum actual fin forces about the centre at both loads.
    y = REF['diameter_m']/2*np.sin(math.tau*np.arange(1, N//2+1)/REF['sites'])
    cuts = np.repeat(q[(RING.y>0) & RING.front]/CFG['local_saturation'], 3)
    for row in ORGANS['control'].values():
        torque = y @ cuts*row['mean_thrust_n']/N*RING.trim
        assert torque == pytest.approx(row['turn_nm']*turn)


def test_needs_conflict_and_tie():
    d = c.comparisons(RING, CFG)
    assert d['front_alone_water_short']['shared_moment'] == pytest.approx(0.)
    assert d['aft_alone_senses']['local_moment'] == 0.
    assert d['aft_alone_senses']['shared_moment'] == pytest.approx(1.)
    assert d['water_short']['shared_moment'] == -d['carbon_short']['shared_moment']
    assert d['food_only']['local_moment'] > 0
    assert d['hot_water_side']['shared_moment'] == 0
    for where in ['flanks', 'centre']:
        q = FIELDS[where+'_carbon_short']
        assert np.count_nonzero(q*RING.y<0) == len(q)//4
    assert d['flanks_carbon_short']['local_moment'] < 0 < d['centre_carbon_short']['local_moment']
    assert c.switch(CFG, .06, 0.) == 0. and c.switch(CFG, .06, 1.) == 1.
    assert c.switch(CFG, .03, 1.) == 0.


def test_single_sender_arrivals_and_reciprocity():
    v = 3.
    x = np.zeros_like(RING.y)
    x[12] = 1.
    times = np.array([0., 1., 30., 300., 1100.])
    np.testing.assert_allclose(RING.distance, RING.distance.T)
    assert RING.distance.max() == pytest.approx(math.pi*REF['diameter_m']/2)
    for tau in (0., 90.):
        age = times[:, None]-RING.distance[:, 12]/v
        expected = (age>=0.) if not tau else 1-np.exp(-np.maximum(age, 0.)/tau)
        np.testing.assert_allclose(c.received(RING, x, v, times, tau), expected)


def test_alarms_and_time_refinement():
    ix = np.arange(len(RING.y))
    patch = abs(ix-ix[RING.front][-1]) <= 2
    z = dict(CFG, step_s=1)
    reports = c.contrast(RING, FIELDS['water_short'])
    for label in ('giant_fibre_order', 'slow_cord_trial'):
        v = BASE['control']['signal_m_s'][label]
        saved = RESULT['choice']['routes'][label]
        t = c.alarm(RING, z, patch, v)['first_away_90_s']
        assert t == pytest.approx(saved['warning']['first_away_90_s'], abs=CFG['step_s'])
        for key, memory in [('direct', 0.), ('history', CFG['history_minutes']*60)]:
            test = c.changes(RING, z, reports, v, memory)
            for k in ('onset_90_s', 'reversal_90_s'):
                assert test[k] == pytest.approx(saved[key][k], abs=CFG['step_s'])
    assert c.alarm(RING, CFG, patch | patch[::-1], 30.)['minimum'] == pytest.approx(0., abs=1.e-12)
    assert RESULT['choice']['solo_warning']['minimum'] == 1.
    assert RESULT['choice']['routes']['epithelium_order']['warning']['minimum'] > 0.


def test_relay_against_explicit_neighbour_updates():
    q = np.sign(RING.y)*FIELDS['flanks_carbon_short']
    k = .97
    unit, rise = c.step_response(RING, q, k, 30., True)
    pair = (np.zeros_like(q),)*2
    for n in range(120):
        pair = c.relay_step(pair, q, k)
        np.testing.assert_allclose(rise[4*n], sum(pair)/2, atol=1.e-14)
    eq = c.equilibrium(q, k)
    np.testing.assert_allclose(c.relay_step(eq, q, k), eq, atol=1.e-14)
    np.testing.assert_allclose(rise[-1], sum(eq)/2, atol=max(abs(q))*1.e-5)
    assert unit*30 == pytest.approx(math.pi*REF['diameter_m']/REF['sites'])


def test_real_spacing_and_memory_effect():
    x = np.zeros_like(RING.y)
    x[0] = 1.
    _, response = c.step_response(RING, x, .7, 30., False)
    assert response[2, 1] == 0. and response[3, 1] > 0.
    assert response[3, -1] == 0. and response[4, -1] > 0.
    actual, uniform, history = RESULT['choice']['relays'][-3:]
    assert actual['reversal_90_s'] < CFG['transient_minutes']*60 < uniform['reversal_90_s']
    assert actual['brief_minimum'] < 0 <= uniform['brief_minimum'] < history['brief_minimum']
    assert history['final_moment'] == pytest.approx(-1.)
    assert history['static_moment']['aft_alone_senses'] == pytest.approx(1.)


def test_invalid_inputs():
    with pytest.raises(ValueError):
        r.budget(6., 156, 100, 1.e6, 1., 7., .001)
    with pytest.raises(ValueError):
        c.geometry(REF, N, .2, 103)
    with pytest.raises(ValueError):
        c.relay_step((RING.y, RING.y), RING.y, 1.)
    with pytest.raises(ValueError):
        r.flexure(1, 0, 1.)
