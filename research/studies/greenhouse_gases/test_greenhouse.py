"""Independent consistency checks for the archived radiation and gas calculations."""
from copy import deepcopy
import json
import math

import numpy as np
import pytest

from research.studies.greenhouse_gases import summarize as s


def record(name):
    return json.loads((s.HERE/(name+'.json')).read_bytes())


def test_reproduction_and_state():
    data = s.build()
    assert data == record('greenhouse_gases')
    assert data['design_ppm'] == [1.8663, .1]
    parent = json.loads(s.PARENT.read_bytes())['cases']['natural'][-1]
    assert parent['year'] == 89
    sources = record('annual')['sources']
    assert len(sources['spectra']) == 62
    assert sources['start_K'] == pytest.approx(284.51798, abs=.00001)
    raw = record('gas_columns')
    for key in ('start_K', 'raw'):
        wrong = deepcopy(raw)
        wrong['sources'][key] = None
        with pytest.raises(ValueError, match='state'):
            s.validate(wrong, raw['schema'], parent)
    raw['sources']['spectra'].popitem()
    with pytest.raises(ValueError, match='Spectral'):
        s.validate(raw, raw['schema'], parent)


def test_archive_control():
    earlier = json.loads(s.OLD.read_bytes())
    control = record('gas_columns')['control']
    none, first, last = control['cases']
    old = earlier['columns']['moon_12atm']['290']
    assert control['surface_K'] == 290
    assert none['outgoing'] == pytest.approx(old['olr_w_m2'], abs=.00001)
    for case in (first, last):
        old_pair = old['both'][str(case['ch4_ppm'])+'+0.1']
        assert none['outgoing']-case['outgoing'] == pytest.approx(old_pair['toa'], abs=.00001)
        assert case['tropopause_down']-none['tropopause_down'] == pytest.approx(old_pair['tropopause'], abs=.00001)
    assert record('sunlight')['control']['unscaled']['absorbed'] == pytest.approx(230.42028238, abs=.00001)


def test_energy_balance():
    result = record('greenhouse_gases')
    sw = record('sunlight')
    longwave = record('gas_columns')['profiles']
    start = result['profiles'][0]
    base = start['absorbed_solar_W_m2']-start['outgoing_without_pair_W_m2']
    for row, ir, solar in zip(result['profiles'], longwave, sw['profiles'], strict=True):
        unscaled = solar['unscaled']
        incident = sw['full_light_W_m2']/4
        absorbed = (unscaled['surface_absorbed']+unscaled['atmosphere_absorbed'])*solar['scale']
        assert absorbed == pytest.approx(incident*(1-unscaled['albedo']))
        assert row['surface_K'] == pytest.approx(start['surface_K']+row['offset_K'])
        assert row['absorbed_solar_W_m2'] == pytest.approx(absorbed)
        for gas, flux in zip(row['cases'], ir['cases'], strict=True):
            assert gas['net_clear_gain_vs_start_W_m2'] == pytest.approx(absorbed-flux['outgoing']-base)
            assert gas['clear_W_m2'] == pytest.approx(ir['cases'][0]['outgoing']-flux['outgoing'])
            assert gas['extra_surface_down_W_m2'] == pytest.approx(
                flux['surface_down']-ir['cases'][0]['surface_down'])
            assert flux['surface_up'] == ir['cases'][0]['surface_up']


def test_profile_air_and_surface_are_distinct():
    annual = record('annual')
    profile = annual['profile']
    assert len(profile['sigma']) == len(profile['ta']) == len(profile['q']) == 15
    assert profile['skin'] == pytest.approx(annual['sources']['start_K'])
    assert profile['ta'][-1] != profile['skin']
    assert profile['model_net'] == pytest.approx(profile['model_absorbed']-profile['model_olr'])
    assert annual['power']['vapour_kg_m2'] == pytest.approx(annual['even']['vapour_kg_m2'], abs=1.e-9)
    assert annual['power']['vapour_kg_m2'] == pytest.approx(profile['model_vapour_kg_m2'], rel=.001)
    for setup in ('power', 'even'):
        cases = annual[setup]['cases']
        assert cases[0]['surface_up'] == pytest.approx(record('gas_columns')['profiles'][0]['cases'][0]['surface_up'])
        assert annual[setup]['layers'] == 64
        for item, x in zip(record('greenhouse_gases')['measured'][setup], cases, strict=True):
            assert item['clear_W_m2'] == pytest.approx(cases[0]['outgoing']-x['outgoing'])


def test_overlap_and_increments():
    result = record('greenhouse_gases')
    ratios = list(result['earth_factors'].values())
    slopes = result['response_W_m2_K']
    for cases in [r['cases'] for r in result['profiles']]+list(result['measured'].values()):
        numbers = {(r['ch4_ppm'], r['n2o_ppm']): r for r in cases}
        held = numbers[s.HELD]
        assert numbers[0., 0.]['scaled_W_m2'] == 0
        assert held['overlap_W_m2'] > 0
        assert held['clear_W_m2'] < numbers[0., .1]['clear_W_m2']+numbers[1.8663, 0.]['clear_W_m2']
        assert all(x > 0 for x in np.diff([r['clear_W_m2'] for r in cases if r['n2o_ppm'] == .1]))
        for x in (1.01, 1.8663, 2.9, 3.4):
            row = numbers[x, .1]
            inc = row['vs_held']
            expected = (row['clear_W_m2']-held['clear_W_m2'])*sum(ratios)/2
            assert inc['scaled_W_m2'] == pytest.approx(expected)
            assert inc['equivalent_K'] == pytest.approx(sorted(expected/r for r in slopes))


def test_methane_mass_and_time():
    budget = record('greenhouse_gases')['methane']
    rate, stock = budget['soil_Tg_y_ppm'], budget['stock_Tg_ppm']
    for scenario in budget['scenarios'].values():
        for i, source in enumerate(scenario['source_Tg_y']):
            init = s.LIMITS[0]
            steady = scenario['equilibrium_ppm'][i]
            assert s.evolve(init, source, rate, stock, 0) == init
            assert s.evolve(init, source, rate, stock, budget['years_for_90pct']) == pytest.approx(
                .1*init+.9*steady)
            assert s.evolve(init, source, rate, stock, 1.e6) == pytest.approx(steady)
            assert scenario['after_100y_from_held_ppm'][i] == pytest.approx(
                steady+(init-steady)*math.exp(-100*rate/stock))
            for limit in scenario['limits']:
                air = limit['atmospheric_removal_Tg_y'][i]
                actual = limit['steady_ppm'][i]
                assert actual <= limit['ppm'] and air >= 0
                assert air+rate*actual == pytest.approx(source)
                if air:
                    assert actual == limit['ppm']


def test_higher_ceiling_has_conditional_value():
    budget = record('greenhouse_gases')['methane']
    cases = budget['scenarios']
    natural = cases['aggregate']
    assert natural['equilibrium_ppm'] == pytest.approx([2.16, 2.9], abs=.003)
    assert natural['limits'][0]['atmospheric_removal_Tg_y'] == pytest.approx([.84, 3.], abs=.001)
    assert natural['limits'][-2]['ppm'] == 2.9
    assert natural['limits'][-2]['atmospheric_removal_Tg_y'] == [0, 0]
    assert natural['limits'][-2]['steady_ppm'] == natural['limits'][-1]['steady_ppm']
    assert cases['nutrient_poor']['limits'][0]['atmospheric_removal_Tg_y'] == [0, 0]
    for scenario in [cases['moderate_nutrients'], cases['half_cut'], budget['other_soil_rates']['1.07']]:
        assert min(scenario['limits'][-1]['atmospheric_removal_Tg_y']) > 0


def test_coupled_response_is_a_distinct_sensitivity():
    d = record('greenhouse_gases')
    audit = d['adjustment']
    years = json.loads(s.PAST.read_bytes())['cases']['ascent']['years'][9:-1]
    t = [x['global_surface_K'] for x in years]
    n = [x['net_W_m2'] for x in years]
    for row in json.loads(s.PARENT.read_bytes())['cases']['natural']:
        t.append(row['global_K'])
        n.append(row['net_W_m2'])
    assert len(t) == len(n) == 20
    loss = -np.polyfit(t, n, 1)[0]
    assert loss == pytest.approx(audit['recent_W_m2_K'])
    recent = next(r for r in audit['windows'] if r['first'] == 10)
    assert recent['r_squared'] == pytest.approx(np.corrcoef(t, n)[0, 1]**2)
    assert audit['remaining_if_rate_constant_K']*loss == pytest.approx(n[-1])
    for cases in [r['cases'] for r in d['profiles']]+list(d['measured'].values()):
        held = next(r for r in cases if [r['ch4_ppm'], r['n2o_ppm']] == d['design_ppm'])
        for row in cases:
            assert row['recent_rate_K']*loss == pytest.approx(row['scaled_W_m2'])
            if 'vs_held' in row:
                assert row['vs_held']['recent_rate_K'] == pytest.approx(row['recent_rate_K']-held['recent_rate_K'])
