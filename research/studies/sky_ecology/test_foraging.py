"""Numerical controls on the foraging and paired route calculations."""
import hashlib
import json
import math

import numpy as np
import pytest
from scipy.integrate import quad

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS, MOON_SURFACE_GRAVITY, STANDARD_GRAVITY
from . import encounters, foraging


CFG, DATA, HASHES = foraging.inputs()
SAVED = foraging.HERE / 'results/foraging.json'
Z = json.loads(SAVED.read_text())
CATCH = Z['biological_mode']
TRIALS = Z['encounters']
AIR = CFG['air']
TRAITS = DATA['aerial_ecology']['assumptions']


def test_provenance_and_regeneration():
    assert Z['producer']['inputs_sha256'] == HASHES
    for name, digest in HASHES.items():
        assert hashlib.sha256((foraging.HERE / name).read_bytes()).hexdigest() == digest
    assert foraging.rendered() == SAVED.read_text()


def test_modes_against_quadrature():
    # Integrate single-sphere mass against the original number distribution in log diameter.
    record = DATA['open_moon_aerosol']['regions']['wet_land']['cases']['central']['day']
    mode = next(m for m in record['modes'] if m['name'] == 'biological')
    total, bins = foraging.mode_mass(mode, 1000, AIR['diameter_cuts_um'])
    s = math.log(mode['sigma'])

    def mass(z):
        d = mode['d_nm'] * 1e-9 * math.exp(z * s)
        sphere_kg = 1000 * math.pi * d**3 / 6
        return sphere_kg * mode['number_cm3'] * 1e15 * math.exp(-z*z/2) / math.sqrt(2 * math.pi)

    limits = [-12.] + [math.log(x * 1000 / mode['d_nm']) / s for x in AIR['diameter_cuts_um']] + [12.]
    assert bins == pytest.approx([quad(mass, x, y)[0] for x, y in zip(limits, limits[1:])])
    assert total == pytest.approx(sum(bins))
    assert foraging.mode_mass({**mode, 'd_nm': 2 * mode['d_nm']}, 1000, [])[0] == pytest.approx(total * 8)


def test_spectra_and_fragments():
    assert len(Z['spectra']) == 30
    for row in Z['spectra']:
        assert sum(row['by_size_ug_m3']) == pytest.approx(row['dry_ug_m3'])
        assert sum(row['by_mode_ug_m3'].values()) == pytest.approx(row['dry_ug_m3'])
        assert min(row['by_size_ug_m3']) >= 0
    day, night = [r for r in Z['spectra'] if r['region'] == 'wet_land' and r['case'] == 'central']
    assert night['number_cm3'] > day['number_cm3']
    assert night['dry_ug_m3'] < day['dry_ug_m3']
    assert night['by_mode_ug_m3']['fungal'] < .01
    duty = AIR['day_angle_deg'] / 180
    expected = duty * day['by_mode_ug_m3']['biological'] + (1 - duty) * night['by_mode_ug_m3']['biological']
    assert CATCH['bio_ug_m3'] == pytest.approx(expected)


def test_equal_source_gravity_and_deep_mixing():
    for r in Z['gravity']:
        days = r['other_days']
        h = AIR['source_height_m']
        earth_column = 1 / (r['earth_m_s'] / h + 1 / (days * JULIAN_DAY))
        moon_column = 1 / (r['moon_m_s'] / h + 1 / (days * JULIAN_DAY))
        assert moon_column / earth_column == pytest.approx(r['moon_to_earth_mass'])
        assert 1 < r['moon_to_earth_mass'] < STANDARD_GRAVITY / MOON_SURFACE_GRAVITY
        assert r['moon_to_earth_settled_flux'] < 1
        assert r['deeper_moon_mass_ratio'] < r['moon_to_earth_mass']
    assert min(r['deeper_moon_mass_ratio'] for r in Z['gravity']) < 1


def test_frontal_drag_and_impaction_control():
    for name, s in Z['motion'].items():
        assert s['fixed_thrust_m_s']**2 * (1 + s['added_drag_share']) == pytest.approx(s['unfiltered_m_s']**2)
        assert s['continuous_slip_m_s'] < DATA['visit']['intake'][name]['reference']['wind_water_m_s']
    bare = foraging.speeds(DATA, {**AIR, 'frontal_drag': 0})
    assert bare['low']['fixed_thrust_m_s'] == bare['low']['unfiltered_m_s']
    doubled = foraging.intercepts(DATA, {**AIR, 'quadrature_order': AIR['quadrature_order'] * 2}, Z['motion'])
    for r, high in zip(CATCH['horizontal'], doubled['horizontal']):
        assert r['impact_proxy'] == pytest.approx(high['impact_proxy'], abs=1e-8)
        assert 0 <= r['impact_proxy'] <= 1
        if r['mode'] == 'drift':
            assert r['lateral_m3_m2_s'] == r['incident_g_m2_year'] == 0
        assert r['caught_g_m2_year'] == pytest.approx(
            TRAITS['capture'] * (CATCH['incident_top_g_m2_year'] + r['incident_g_m2_year']))
        assert r['even_perfect_p_g_m2_year'] == pytest.approx(
            r['retained_p_g_m2_year'] / (TRAITS['capture'] * AIR['dry_p_retained']))
        assert r['phosphorus_fraction']['low'] * r['needed_ug_m3']['low'] == pytest.approx(CATCH['bio_ug_m3'])


def test_fixed_column_and_replacement():
    layers = Z['suspended_layer']
    for row in layers:
        for entry in row['replacement']:
            if row['mode'] == 'drift':
                assert entry['extra_loss_day'] == 0
            assert entry['replaceable'] == (entry['total_removal_days'] == 100)
        assert row['required_tau']['low'] * row['retained_p_g_m2_year'] == pytest.approx(
            row['tau'] * Z['nutrition']['mature_p_g_m2_year']['low'])
        assert row['physical_p_loss_mg_m2_year']['30'] == pytest.approx(
            row['standing_p_mg_m2'] * JULIAN_YEAR_DAYS / 30)
    focal = next(x for x in layers if x['tau'] == .1 and x['mode'] == 'rowing' and x['diameter_um'] == 10)
    assert focal['assimilated_c_g_m2_year'] < focal['row_cost_c_g_m2_year']


def test_vertical_sweep_and_cover_threshold():
    trip = Z['vertical']
    for single, double in zip(trip['cases'][::2], trip['cases'][1::2]):
        assert single['retained_p_mg_m2'] * 2 == pytest.approx(double['retained_p_mg_m2'])
        for edge, threshold in double['required_capture'].items():
            assert threshold * double['retained_p_mg_m2'] / TRAITS['capture'] == pytest.approx(
                trip['need_p_mg_m2'][edge])
    slow = next(r for r in trip['repeated_limits'] if r['removal_days'] == 100)
    assert .01 < slow['maximum_continuous_cover'] < .1
    assert slow['net_day'][0] > 0 > slow['net_day'][1]
    assert trip['cases'][-1]['assimilated_c_g_m2'] < trip['carbon_pump_g_m2']


def test_returns_and_interception_use_one_source():
    for r in Z['community']['litter']:
        assert r['pair_mean_need_g_m2_year'] * 2 + r['paired_lower_g_m2_year'] == pytest.approx(
            2 * r['need_g_m2_year'])
        assert 0 < r['random_recovered_g_m2_year'] < r['paired_lower_g_m2_year'] < r['need_g_m2_year']
    for r in Z['community']['roosts']:
        assert r['deficit_g_m2_year'] + r['p_g_m2_year'] == pytest.approx(
            Z['nutrition']['mature_p_g_m2_year'][r['edge']])
    for r in Z['community']['global_dust']:
        demand = r['demand_mg_m2_year']
        for stock, share in zip(Z['community']['natural_dust_p_mg_m2_year'], r['fraction_of_natural_supply_needed']):
            assert stock * share == pytest.approx(demand)


def test_disc_and_water_limit():
    x = np.array([0., 1., 2., 3.])
    assert encounters.strip_share(x, 1., 1.) == pytest.approx([1., .5, 0., 0.])
    assert encounters.strip_share(-x, 1., 1.) == pytest.approx(encounters.strip_share(x, 1., 1.))
    r = TRIALS['rates']
    assert r['moist']['water_g_day'] < r['dry']['water_g_day']
    assert r['moist']['uptake_g_day_per_area'] > r['dry']['uptake_g_day_per_area']
    assert TRIALS['low_entry_limit_g'] >= CFG['passage']['low_reserve_g_m2']
    assert .75 < TRIALS['vertical_minimum_replacement_fraction'] < .8


def test_pairs_and_conservation():
    for r in TRIALS['paths'] + TRIALS['rich_strip']:
        assert max(r['max_balance_errors']) < 1e-9
        for flow in r['comparisons']:
            assert flow['paths'] == 13
            groups = flow['trials']
            assert groups['drift']['mean_distance_m'] == 0
            for v in groups.values():
                assert groups['drift']['hold'] + v['gains'] - v['losses'] == v['hold']
                assert 0 <= v['hold'] <= v['with_p_return'] <= flow['paths']
                assert 0 <= v['mean_overlap_h'] <= r['hours']
                assert v['mean_end_mg_p'] == pytest.approx(
                    TRIALS['rates']['reserve'][2] + v['mean_p_mg'] - TRIALS['rates']['p_mg_day'] * r['hours'] / 24)


def test_steering_control_and_step_refinement():
    cfg = CFG['passage']
    assert len(TRIALS['rich_strip']) == len(cfg['windows_h'])
    for area in (None, cfg['rich_sorbent_area']):
        base = next(a for a in TRIALS['paths'] if a['hours'] == 48 and a['drag'] == 'low'
                    and a['collector_area'] == area)
        catch = {q['mode']: q['retained_p_g_m2_year'] for q in CATCH['horizontal'] if q['shape'] == 'low'}
        finer = encounters.paired(TRIALS['rates'], cfg, Z['motion']['low'], catch,
                                  area is None, area, 48, step=cfg['dt_h']/2)
        for a, b in zip(base['comparisons'], finer['comparisons']):
            for role, row in b['trials'].items():
                assert a['trials'][role]['hold'] == row['hold']
                assert abs(a['trials'][role]['mean_end_g_c'] - row['mean_end_g_c']) < .02
        middle = base['comparisons'][1]['trials']
        assert middle['seek']['hold'] > middle['drift']['hold'] >= middle['reversed']['hold']
        assert base['comparisons'][-1]['trials']['seek']['hold'] == 0


def test_food_in_humid_strip_and_separate_mineral_return():
    pair = next(x for x in TRIALS['rich_strip'] if x['hours'] == 48)['comparisons'][1]['trials']
    for metric in ('mean_water_g', 'mean_p_mg', 'mean_food_g_c', 'mean_fixed_g_c'):
        assert pair['seek'][metric] > pair['drift'][metric]
    assert pair['seek']['mean_food_g_c'] < pair['seek']['mean_fixed_g_c'] / 1000
    longer = next(x for x in TRIALS['rich_strip'] if x['hours'] == 72)['comparisons'][1]['trials']
    assert longer['seek']['hold'] == 0 < longer['seek']['with_p_return']
    assert all(0 < r['alternative_grazer_gap_fraction'] < .03 for r in Z['community']['roosts'])


def test_zero_drive_and_no_cue():
    cfg = {**CFG['passage'], 'offsets_km': [0, .5, 2.5]}
    r = TRIALS['rates']
    capture = {'drift': 0.}
    stopped = {**Z['motion']['low'], 'unfiltered_m_s': 0., 'rowing_share': 0.}
    control = encounters.paired(r, cfg, stopped, capture, False, .08, 48)
    for pair in control['comparisons']:
        trials = pair['trials']
        assert trials['drift'] == trials['seek'] == trials['reversed']
    beyond = encounters.paired(r, {**cfg, 'offsets_km': [2.5], 'cross_flows_m_s': [0.]},
                               Z['motion']['low'], capture, False, .08, 48)
    assert beyond['comparisons'][0]['trials']['seek']['mean_distance_m'] == 0.
