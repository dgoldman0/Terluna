"""Numerical controls for the short reproductions and archived GEEKOM trajectories."""
import math

import numpy as np
import pytest

from research.studies.carbon_return import beds, sediment as s, run as c, response as r

fixed = c.read(r.FIXED)
coupled = c.read(c.HERE/'response.json')
grid = c.read(r.FLUX)
data = c.read(s.BEDS)


def test_record_and_producers(tmp_path):
    s.sources()
    for path, sig in r.PINS.items():
        assert beds.sha(path) == sig
    for doc in (fixed, coupled):
        for name, sig in doc['inputs'].items():
            assert beds.sha(c.ROOT/name) == sig
        for name, sig in doc['producer'].items():
            assert beds.sha(c.HERE/name) == sig
    f = tmp_path/'changed'
    f.write_text('different data')
    with pytest.raises(ValueError):
        s.check(f, r.PINS[r.FLUX])


def test_depth_and_area():
    geo = data['census']
    groups = geo['groups']
    assert sum(g['n'] for g in groups) == geo['n'] == 27865
    assert sum(sum(g['area_km2']) for g in groups) == pytest.approx(geo['area_km2'])
    assert geo['area_km2'] == pytest.approx(3922470.,abs=1.)
    z = np.array(geo['depth_m'])
    assert (np.diff(z) > 0).all()
    assert sum(np.dot(g['area_km2'], z) for g in groups)/geo['area_km2'] == pytest.approx(geo['mean_depth_m'])
    for g in groups:
        for exponent,m in zip(data['exponents'],g['moments']):
            positive = np.array(g['area_km2'])>0
            ratio = np.array(m)[positive]/np.array(g['area_km2'])[positive]
            i = beds.SIZES.index(g['min_km2'])
            assert min(ratio) >= beds.SIZES[i+1]**(-exponent)
            if i:
                assert max(ratio) <= beds.SIZES[i]**(-exponent)


def test_runoff_and_settings():
    b,inputs,rows = s.sources()
    st = c.old.setting(inputs)
    p = c.old.parameters(inputs, st, 'central')
    x = s.physical(b,st,p,inputs,rows[0])
    assert x == fixed['parameters']
    assert abs(x['surplus_mm']-x['runoff_mm']) < .1
    assert x['flow_factor'] == pytest.approx(x['flow_km3']/3750.89)
    assert x['old_flow_km3'] < st['discharge_m3_yr']/1.e9
    assert all(abs(y['rain_mm']-y['evap_mm']-y['surplus_mm']) < 1.e-10 for y in b['years'])


def test_fit_and_depth_reduction():
    # One 10 km² natural lake, separate calculation using Table 1.
    x = dict(cropland_pct=10., slope_deg=1., runoff_mm=100., land_C=10.)
    mock = [{'moments': [[10*10**(-e)] for e in data['exponents']]}]
    rate = s.empirical(mock, x)[0,0]*1e5
    assert rate == pytest.approx(10**(1.307+.105-.142+.268+.270-.310))
    with pytest.raises(ValueError):
        s.empirical(mock,x,shift=5.,fit=1)
    for item in fixed['cases']:
        m = s.sediment(data,fixed['parameters'],item['offset'])
        for key, row in m['cases'].items():
            assert row == pytest.approx(item['sediment']['cases'][key])
            assert row['delivered'] == pytest.approx(row['buried']+row['recycled'])
            assert 0 <= row['efficiency'] <= 1
        a = m['cases']
        for name in ('depths','sizes'):
            for k in ('delivered','buried','recycled'):
                assert sum(v[k] for v in m[name]) == pytest.approx(a['fixed'][k])
        assert a['complete']['buried'] == 0 and a['no_decay']['recycled'] == 0
        assert a['slower']['buried'] > a['fixed']['buried'] > a['faster']['buried']
        assert a['faster']['extra_recycled'] > 0
    assert s.fraction(10.) == pytest.approx(.48)


def test_fitted_burial_vs_fixed_supply():
    a,b,d = [row['sediment']['cases'] for row in fixed['cases']]
    assert a['fixed']['buried'] == pytest.approx(a['spatial_fit']['buried'])
    assert a['fixed']['buried'] > b['fixed']['buried'] > d['fixed']['buried']
    assert a['spatial_fit']['buried'] < b['spatial_fit']['buried'] < d['spatial_fit']['buried']
    assert d['warm_shallow']['buried'] > d['fixed']['buried']
    assert d['fixed']['delivered'] == pytest.approx(a['fixed']['delivered'])


def test_carbon_balance_and_convergence():
    for cell in fixed['cases']:
        for row in cell['sensitivity'].values():
            assert row['max_error'] < 1.e-10
            assert row['at_9000'] == pytest.approx(sum(row['accounts'].values()))
        for test in cell['half_step'].values():
            assert test['co2_ppm'] < .04 and test['crossing_yr'] < 2.
    for test in coupled['half_step'].values():
        assert test['co2_ppm'] < .04 and test['crossing_yr'] < 2.
    for paths in [c['paths'] for c in fixed['cases']]+list(coupled['runs'].values()):
        for path in paths.values():
            assert max(path['check'].values()) < 1.e-10
            for yr,ledger in path['accounts'].items():
                assert sum(ledger.values()) == pytest.approx(path['series'][yr]['annual_Mt'])
        for yr,f in paths['free']['series'].items():
            assert f['supplied_Mt'] == 0
            minimum = paths['floor']['series'][yr]
            full = paths['supply']['series'][yr]
            assert minimum['co2'] >= 353.64
            assert f['co2'] <= minimum['co2']+1.e-6
            assert full['co2'] == pytest.approx(400.)
            assert 0 <= minimum['supplied_Mt'] <= full['supplied_Mt']
            if int(yr)<paths['floor']['first_return']:
                assert f == minimum


def test_radiation_interpolation_and_limits():
    errors = r.diagnostics(grid,c.read(c.RADIATION))
    assert errors == coupled['checks']
    assert max(map(abs,errors['interpolation_W_m2'])) < .04
    for m,n in [(0.,1.),(10.,.05),(3.,10.),(100.,2.)]:
        with pytest.raises(ValueError):
            r.interpolate(grid,m,n)
    for case in coupled['runs'].values():
        for path in case.values():
            for v in path['series'].values():
                assert math.isfinite(v['change_C'])
                assert v['below_CO2_table'] == (v['co2'] < 150)
                assert v['added_gas_W_m2'] >= -1.e-10


def test_return_limits_and_historical_comparison():
    old = fixed['control']
    assert old['start'] == 932
    assert old['annual_at_10000']['import'] == pytest.approx(220.55,abs=.01)
    a = fixed['cases'][0]
    times = a['sensitivity']
    assert times['complete']['at_9000'] > times['no_burial']['at_9000'] > 0
    assert times['no_burial']['accounts']['lakes'] == times['no_burial']['accounts']['peat'] == 0
    assert times['no_burial']['accounts']['seas'] == 0
    assert times['faster']['to_Pa_yr']['43'] > a['paths']['free']['to_Pa_yr']['43']
    assert times['complete']['to_Pa_yr']['43'] < times['no_burial']['to_Pa_yr']['43']
    assert coupled['runs']['reference']['free']['to_Pa_yr']['43'] == pytest.approx(648,abs=1)
