"""Controls on the separate source, seasonal and feeding budgets."""
import hashlib
import json
import math

import pytest

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS, MOON_RADIUS
from . import aeroplankton as a
from . import surface_sources as surface


SAVED = a.HERE / 'results/aeroplankton.json'
Z = json.loads(SAVED.read_bytes())
CFG, DATA, DIGESTS = a.inputs()
S = CFG['surface']
C = CFG['community']
ENV = a.environment(DATA, C)
REF = Z['sources']['reference']
DONORS = REF['donors']
RUNS = Z['seasonal']['runs']


def pick(name, days=100, diameter=10, **kwargs):
    condition = dict(name=name, removal_days=days, diameter_um=diameter, **kwargs)
    one, = (r for r in RUNS if all(r[k] == v for k, v in condition.items()))
    return one


def test_provenance_and_bytes():
    assert Z['producer']['inputs_sha256'] == DIGESTS
    for name, digest in DIGESTS.items():
        assert hashlib.sha256((a.HERE / name).read_bytes()).hexdigest() == digest
    assert a.rendered() == SAVED.read_text()


def test_land_area_has_only_one_forest():
    geo = REF['geography']
    areas = geo['area_km2']
    assert abs(sum(areas.values()) - 4 * math.pi * (MOON_RADIUS / 1000)**2) < 1
    assert areas['salt'] + areas['fresh'] == pytest.approx(DATA['sea_nutrients']['all_seas']['area_km2'])
    assert DONORS['crowns']['area_km2'] == DONORS['floor']['area_km2'] == areas['forest']
    assert DONORS['crowns']['local_p'] + DONORS['floor']['local_p'] == pytest.approx(REF['forest_emission'])
    assert DONORS['dust']['global_p'] == DONORS['dust']['local_p']


def test_crown_control_and_mass_conversion():
    def route(fraction, escape):
        return surface.sources(DATA, {**S, 'crown_share': fraction, 'floor_escape': escape})

    assert route(0, 1)['total_delivered'] == pytest.approx(route(1, 1)['total_delivered'])
    assert route(0, .5)['total_delivered'] < route(1, .5)['total_delivered']
    assert route(0, .5)['before_losses'] == pytest.approx(route(1, .5)['before_losses'])
    forest_kg = S['terrestrial_emission_kg_m2_s']['forest'][1] * JULIAN_YEAR_DAYS * JULIAN_DAY
    assert REF['forest_emission'] * 1e-6 == pytest.approx(
        forest_kg * S['dry_fraction'] * DATA['foraging']['nutrition']['biological_p_fraction'])


def test_recover_salt_from_equivalent_volume():
    chem = DATA['south_sea_ocean']['salt']['strengths']['ocean']
    water_m3 = REF['water_equivalent_l_m2_year'] / 1000
    salt = water_m3 * chem['density_kg_m3'] * chem['salinity_g_kg']
    assert salt == pytest.approx(DATA['spray']['source']['central']['salt_g_m2_yr'])
    assert water_m3 * S['salt_mg_m3'] * S['ocean_enrichment'] == pytest.approx(DONORS['salt']['local_p'])
    enriched = surface.sources(DATA, {**S, 'ocean_enrichment': 170})
    assert enriched['donors']['salt']['delivered'] / DONORS['salt']['delivered'] == pytest.approx(17)
    assert enriched['donors']['fresh']['delivered'] == pytest.approx(DONORS['fresh']['delivered'])


def test_competing_losses_and_global_units():
    assert surface.passage(.01, 1000., 0., 20.) == 1
    assert surface.passage(0., 1000., 10., 10.) == .5
    assert surface.passage(.001, 100., 1., 20.) < surface.passage(.001, 1000., 1., 20.)
    for r in DONORS.values():
        assert 0 <= r['delivered'] <= r['global_p']
        assert r['returned'] + r['unavailable'] + r['delivered'] == pytest.approx(r['global_p'])
    assert REF['total_tonnes_year'] == pytest.approx(sum(r['tonnes_year'] for r in DONORS.values()))
    assert REF['total_delivered'] * 4 * math.pi * MOON_RADIUS**2 / 1e9 == pytest.approx(REF['total_tonnes_year'])


def test_immigration_remains_distinct_from_nutrients():
    for phase in ('carry', 'cloud'):
        rows = [pick(phase + '_from_' + donor) for donor in C['arrival_groups']]
        assert all(x['input_p'] == pick(phase)['input_p'] for x in rows)
        assert sum(x['live_input_p'] for x in rows) == pytest.approx(pick(phase)['live_input_p'])
    assert pick('cloud_no_arrivals')['dry_ug_m3'] < 1e-8
    assert pick('carry_no_arrivals', 30)['dry_ug_m3'] < 1e-8
    assert pick('carry_no_arrivals')['dry_ug_m3'] > .9 * pick('carry')['dry_ug_m3']


def test_rare_growth_matches_previous_optical_model():
    old = DATA['aerial_productivity']['microbial_optical_scenarios'][0]
    for r in Z['limits']['replacement']:
        lifetime = r['removal_days']
        gross = ENV['rate_day'] * ENV['light'] * r['minimum_active_share_of_light']
        assert gross == pytest.approx(ENV['mortality_day'] + 1 / lifetime + r['extra_loss_day'])
        assert r['cloud_only_multiplier'] < 1
        if r['cover'] == 0:
            net = ENV['rate_day'] * ENV['light'] * C['carried_wet_day_share'] - gross
            assert net == pytest.approx(old['growth_minus_removal_per_day'][str(lifetime)])


def test_optical_cap_and_settling():
    for cap in Z['limits']['phosphorus_caps']:
        target = ENV['targets'][cap['diameter_um']]
        assert cap['max_global_share'] * cap['area_ratio_required'] == pytest.approx(1)
        assert cap['max_dry_ug_m3'] * ENV['column_m'] * ENV['p_fraction'] / 1000 == pytest.approx(
            REF['total_delivered'] * cap['removal_days'] / JULIAN_YEAR_DAYS)
        assert cap['instantaneous_annual_pulse_share'] * target['stock_p_mg_m2'] == pytest.approx(
            REF['total_delivered'])
    for limit in Z['limits']['depths']:
        depth = limit['limiting_depth_m']
        if depth is not None:
            fall = ENV['targets'][limit['diameter_um']]['fall_m_day']
            physical = 1 / limit['reference_lifetime_days'] + fall * (1 / depth - 1 / ENV['column_m'])
            graze = C['reef_cover'] * ENV['row_m_day'] * ENV['capture'] / depth
            assert ENV['rate_day'] * ENV['light'] * limit['active_light'] == pytest.approx(
                physical + ENV['mortality_day'] + graze)
    assert pick('thin', depth_m=100)['effective_days'] < 3
    assert pick('thin', diameter=1, depth_m=500)['dry_ug_m3'] > pick('thin', depth_m=500)['dry_ug_m3']


def test_stocks_flows_and_transmission():
    assert Z['seasonal']['maximum_relative_cycle_change'] < C['period_tolerance']
    assert Z['seasonal']['maximum_relative_balance_error'] < 1e-10
    for r in RUNS:
        assert min(r['min_live_p'], r['mean_free_p']) >= 0
        assert r['min_live_p'] <= r['mean_live_p'] <= r['max_live_p']
        assert 0 <= r['beam_removed'] < 1
        assert r['mean_live_p'] + r['mean_free_p'] <= r['input_p'] * r['effective_days'] / JULIAN_YEAR_DAYS + 1e-9
        assert r['input_p'] == pytest.approx(r['physical_loss_p'] + r['lost_remains_p'] + r['additional_catch_p'])
        assert r['dry_ug_m3'] * r['depth_m'] * ENV['p_fraction'] / 1000 == pytest.approx(r['mean_live_p'])
        # The top catch redirects some physical fallout. Its P may not be added twice.
        assert r['retained_p_per_reef'] * r['cover'] <= r['additional_catch_p'] + r['physical_loss_p']
        assert r['fixed_c_g_m2_year'] >= -1e-11


def test_no_growth_has_exact_imported_stock():
    rows = a.cases(ENV, CFG, Z['sources'])
    trial = {**rows[0], 'active_light': 0.}
    result = a.integrate(ENV, [trial], C)['runs'][0]
    total_loss = 1 / trial['effective_days'] + ENV['mortality_day'] + trial['extra_loss_day']
    assert result['mean_live_p'] == pytest.approx(result['live_input_p'] / JULIAN_YEAR_DAYS / total_loss)
    assert abs(result['fixed_c_g_m2_year']) < 1e-12
    with pytest.raises(ValueError):
        a.integrate(ENV, [{**trial, 'live_fraction': 2}], C)


def test_movement_and_scaling():
    # Income per reef includes both its own sweep and depletion by its neighbours.
    sparse = pick('migration', cover=.01)
    crowded = pick('migration', cover=.1)
    assert crowded['mean_live_p'] < sparse['mean_live_p']
    assert crowded['retained_p_per_reef'] < sparse['retained_p_per_reef']
    assert pick('focused', area_multiplier=1000)['tau'] > .1
    assert pick('focused', area_multiplier=1000)['tau'] < 1000 * pick('carry')['tau']


def test_doubled_time_resolution():
    runs = a.cases(ENV, CFG, Z['sources'])
    finer = a.integrate(ENV, runs, C, steps=2 * C['steps_per_cycle'])
    assert len(finer['runs']) == len(RUNS)
    for row, fine in zip(RUNS, finer['runs']):
        for key in ('tau', 'dry_ug_m3', 'mean_free_p', 'beam_removed', 'retained_p_per_reef'):
            assert row[key] == pytest.approx(fine[key], rel=1e-5, abs=1e-9)
