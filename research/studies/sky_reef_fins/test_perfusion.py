"""Checks on the full-load conduit envelope and its feedback on local carbon."""
import json
import math

import pytest

from research.studies.sky_reef_fins import circulation, perfusion as study

CFG, PRIOR, REF, RING, CONTROL, SPEED, _ = study.inputs()
TUBES = CFG['tubes']
SAVED = (study.HERE/'results/perfusion.json').read_text()
DATA = json.loads(SAVED)
RIM = DATA['cases']['rim']


def test_exact_result():
    assert study.rendered() == SAVED


@pytest.mark.parametrize('resource', ['water', 'sugar', 'mineral'])
def test_count_volume_and_poiseuille_flow(resource):
    r = RIM['routes'][resource]
    n = r['bores_each_direction']*2*REF['groups']
    radius = r['bore_m']/2
    assert radius <= TUBES['max_bore_m']/2
    area = n*math.pi*radius**2
    assert area*RIM['length_m'] == pytest.approx(r['volume_m3'])
    assert r['flow_m3_s'] == pytest.approx(area*r['speed_m_s'])
    rho = r['liquid_kg_m2']*REF['area']/r['volume_m3']
    mu = TUBES['sap_viscosity_pa_s' if resource == 'sugar' else 'water_viscosity_pa_s']
    dp = r['loss_pa']-TUBES['minor_loss_coefficient']*rho*r['speed_m_s']**2/2
    assert r['flow_m3_s'] == pytest.approx(n*math.pi*radius**4*dp/(8*mu*RIM['length_m']))
    assert r['pump_w']*TUBES['pump_efficiency'] == pytest.approx(r['flow_m3_s']*r['loss_pa'])
    assert r['reynolds'] < TUBES['reynolds_limit']


def test_existing_and_fresh_water_have_separate_ledgers():
    w, c, p = REF['budget']['capacity_per_m2']
    f = PRIOR['in_transit']
    assert RIM['water_in_motion_kg_m2'] == pytest.approx(w*f/1000)
    assert RIM['starch_credit_kg_m2'] == pytest.approx(2.25*c*f/1000)
    assert RIM['phosphorus_credit_kg_m2'] == pytest.approx(p*f/1.e6)
    for case in DATA['cases'].values():
        assert case['liquid_kg_m2'] == pytest.approx(
            case['water_commitment_kg_m2']+case['starch_credit_kg_m2']+case['phosphorus_credit_kg_m2'])
        if case['wet_wall_kg_m2'] is not None:
            assert case['added_with_new_solvent_kg_m2'] == pytest.approx(
                case['wet_wall_kg_m2']+case['water_commitment_kg_m2']-case['water_in_motion_kg_m2'])
    assert DATA['cases']['very_dilute']['remaining_free_water_kg_m2'] < 1.


def test_pressure_screen_rejects_fine_bores_and_sizes_the_osmotic_case():
    assert DATA['cases']['micro']['wet_wall_kg_m2'] is None
    assert DATA['cases']['micro']['routes']['water']['design_pressure_pa'] > TUBES['wall_stress_pa']
    sugar = DATA['cases']['osmotic']['routes']['sugar']
    assert sugar['stress_pa'] == pytest.approx(TUBES['wall_stress_pa'])
    for case in DATA['cases'].values():
        for route in case['routes'].values():
            if route['thickness_m'] is None:
                continue
            a = route['bore_m']/2
            b = a+route['thickness_m']
            assert route['stress_pa'] == pytest.approx(route['design_pressure_pa']*(a*a+b*b)/(b*b-a*a))
            assert route['stress_pa'] <= TUBES['wall_stress_pa']*1.00001


def test_loading_and_dynamic_ledger():
    cases = DATA['cases']
    assert cases['one_hour']['loading_w'] == pytest.approx(108*RIM['loading_w'])
    assert cases['six_minutes']['share_surplus'] > 1
    prior = json.loads((study.HERE/'results/circulation.json').read_text())
    old = prior['histories']['water_fast']
    histories = DATA['histories']
    assert histories['rim_unpriced']['water_moment'] == [r['water_light']['moment'] for r in old.values()]
    assert histories['rim_unpriced']['first_water_h'] == old['balanced']['water_light']['first_positive_turn_h']
    assert histories['rim']['first_water_h'] > histories['rim_unpriced']['first_water_h']
    assert histories['one_hour']['first_water_h'] is None
    for row in histories.values():
        assert row['balance_error'] < 1.e-9
        assert row['unmet'] == [0., 0., 0.]


def test_charge_refinement_and_inactive_loading():
    dt = PRIOR['dt_h']/2
    protocol = circulation.catch_case(dict(PRIOR, dt_h=dt), PRIOR['dry_trial_catch'])
    kernel = circulation.relay_kernel(RING, CONTROL['relay_retention'][-1], SPEED, dt*study.HOUR)
    refined = study.history(RIM, REF, protocol, RING, CONTROL, kernel)
    coarse = DATA['histories']['rim']
    for field in ('first_water_h', 'first_light_h'):
        assert refined[field] == pytest.approx(coarse[field], abs=PRIOR['dt_h'])
    assert refined['carbon_spent_g_m2'] == pytest.approx(coarse['carbon_spent_g_m2'], rel=.001)
    passive = study.dimension(TUBES, REF, PRIOR, dict(loading_c_per_c=0.))
    assert passive['loading_w'] == 0 and passive['pump_w'] == pytest.approx(RIM['pump_w'])


def test_invalid_sap_and_turbulence():
    with pytest.raises(ValueError):
        study.dimension(TUBES, REF, PRIOR, dict(carbon_kg_m3=1000.))
    with pytest.raises(ValueError):
        study.dimension(TUBES, REF, PRIOR, dict(all_hours=.001))
