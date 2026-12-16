"""Check retained GEEKOM products and equations. No climate simulation is launched here."""
import json
import math
from pathlib import Path

import pytest

from research.studies.starting_atmosphere import balance as b, intervention, run, spectrum

HERE = Path(__file__).resolve().parent
R = json.loads(run.RESULT.read_bytes())
BOUNDS = json.loads((HERE/'intervention.json').read_bytes())
X = b.load()
D = R['comparisons']['design']['runs']
C = R['comparisons']['coupled']['runs']


def test_sources_and_reproducibility(tmp_path):
    for obj in (R,b.ref.read(run.WARM)):
        for k,h in obj['inputs'].items():
            b.ref.check(b.ref.ROOT/k,h)
        for k,h in obj['producer'].items():
            b.ref.check(HERE/k,h)
    b.ref.check(run.RESULT,intervention.PIN)
    assert BOUNDS['input'] == intervention.PIN
    b.ref.check(HERE/'intervention.py',BOUNDS['producer'])
    assert max(map(abs,R['legacy_delta_C'].values())) < .00011
    f = tmp_path/'wrong'
    f.write_text('control')
    with pytest.raises(ValueError):
        b.ref.check(f,intervention.PIN)


def test_spectral_envelope_and_withheld_points():
    g = X['grid']
    assert len(g['forcing']) == 190
    for v in g['forcing']:
        assert b.ref.interpolate(g,v['ch4'],v['n2o']) == pytest.approx(v['retained'])
    doc = b.ref.read(b.TABLE)
    for (m,n),row,err in zip(spectrum.TESTS,doc['rows'][-len(spectrum.TESTS):],doc['errors'],strict=True):
        assert m == row['ch4'] and n == row['n2o']
        assert b.ref.interpolate(g,m,n)-row['retained'] == pytest.approx(err)
        assert abs(err) < .025
    for m,n in ((1.,.09),(85.,2.),(25.,116.)):
        with pytest.raises(ValueError):
            b.ref.interpolate(g,m,n)
    assert abs(b.ref.interpolate(g,*b.DESIGN[1:])-doc['design']) < .01


def test_warm_columns_and_bases():
    warm = b.ref.read(run.WARM)['cases']
    assert len(warm) == 6
    for v in warm:
        base = 'coupled' if v['basis']=='coupled' else 'design'
        model = b.Model(X,b.Case(basis=base,co2=v['co2']))
        assert model.temp(v['methane'],v['nitrous']) == pytest.approx(2.5)
        assert abs(v['corrected_C']-2.5) < .09
    d = b.Model(X,b.Case())
    c = b.Model(X,b.Case(basis='coupled'))
    assert d.temp(*b.DESIGN[1:]) == 0.
    assert c.temp(*b.DESIGN[1:]) == pytest.approx(1.32182,abs=1.e-5)
    assert c.solve(2.)['status'] == 'too warm at 0.10'
    for basis,v in R['comparisons'].items():
        for row in v['at_design_N']:
            z = b.Model(X,b.Case(basis=basis,co2=row['co2']))
            assert z.temp(row['methane'],.1) == pytest.approx(row['target'])


def test_surface_sink_and_failure():
    z = b.Model(X,b.Case(half=50.))
    m = z.methane(2.5)
    a,u,*_ = z.rates(2.5)
    assert z.slope(u,b.ANCHOR) == pytest.approx(u)
    assert z.slope(u,m)*m == pytest.approx(a)
    assert b.Model(X,b.Case(half=20.)).methane(2.5) is None
    for v in D,C:
        alt = v['centre']['alternatives']
        assert alt['half_20']['capacity_shortfall'] > 0.
        assert 0 < alt['half_20']['shortfall_at_start'] < 25.
        assert alt['half_50']['solved']['methane'] == pytest.approx(m)


@pytest.mark.parametrize('basis', ['design','coupled'])
def test_ranges_and_accounting(basis):
    rows = R['comparisons'][basis]
    assert len(rows['runs']) == 6 and len(rows['frontier']) == 9
    for k,v in rows['runs'].items():
        z = b.Model(X,b.Case(**v['case']))
        m,n = run.pair(v['start'])
        assert z.methane(v['start']['target']) == pytest.approx(m)
        assert z.temp(m,n) == pytest.approx(v['start']['target'])
        assert v['minimum'] == pytest.approx(v.get('minimum_fine',v['minimum']),abs=1.e-6)
        policies = v['policies']
        assert policies['no_control']['crossing'] < b.YEARS
        assert 2.9999 < policies['minimum']['high'] <= 3.
        assert policies['balance']['low'] == pytest.approx(policies['balance']['high'])
        for name,p in policies.items():
            assert max(p['check'].values()) < 1.e-9
            last = p['series']['100000']
            assert last['avoided_N']+(last['nitrous']-n)*X['ppm_N'] == pytest.approx(last['released_N'])
            assert last['oxidized_CH4']+(last['methane']-m)*X['ppm_M'] == pytest.approx(last['released_CH4'])
            for point in p['series'].values():
                assert z.temp(point['methane'],point['nitrous']) == pytest.approx(point['change_C'])
            if 'carbon' in p:
                ledger(p['carbon'])
        bounds = BOUNDS['cases'][basis][k]
        assert bounds['absolute_lower'] <= bounds['late_release'] <= policies['minimum']['annual_offset_N']
        assert 2.99 < bounds['late_final_C'] <= 3.
        assert bounds['annual_N_after_95_land'] > bounds['annual_N_after_95_all']
        for test in v['half_step'].values():
            assert test['temp'] < .00004 and test.get('crossing',0.) < .23
            assert test.get('annual_C',0.) < .0006
    assert all(2.9999 < v['end'] <= 3. for v in rows['frontier'])


def ledger(c):
    assert abs(sum(c['mean'].values())-c['annual']) < 1.e-7
    assert c['max_error'] < 1.e-10 and c['max_ledger_Mt'] < 1.e-6
    assert c['max_CH4_ppm'] < 1.e-9 and c['min_rate'] > 0.
    assert c['series']['100000']['supplied'] == pytest.approx(c['total'])
    assert c['annual']*b.YEARS == pytest.approx(c['total'])


def test_recovery_and_plant_supply():
    budgets = R['budgets']
    for record in budgets.values():
        ledger(record)
    main = D['centre']
    assert main['policies']['balance']['carbon'] == budgets['reference']
    assert budgets['reference']['annual'] == pytest.approx(79.86,abs=.01)
    assert budgets['recovery']['annual'] < budgets['reference']['annual'] < budgets['higher']['annual']
    assert abs(main['coast'][0]['to_43_Pa_yr']-main['coast'][1]['to_43_Pa_yr']) < .3
    assert 790 < main['coast'][1]['to_43_Pa_yr'] < 800
    assert main['policies']['all_95']['high'] < 3. < main['policies']['land_95']['high']


def test_uncapped_methane_and_all_gases_free():
    out = b.ref.read(HERE/'methane.json')
    b.ref.check(HERE/'methane.py',out['producer'])
    assert out['input'] == intervention.PIN
    m = out['cases']['reference']
    assert m['methane'] == pytest.approx(C['lower']['start']['methane'])
    assert out['starting_at_design']['series']['100000']['methane'] == pytest.approx(m['methane'])
    assert m['vs_design'] == pytest.approx(1.,abs=.003)
    assert out['cases']['saturation_20']['at_upper_Mt'] > 0
    for k,v in out['cases'].items():
        if k != 'saturation_20':
            assert v['end'] == pytest.approx(v['methane'])
            assert v['residual'] < 1.e-9
    for v in out['free_to_benchmark']:
        assert 793.5 < v['to_43_Pa_yr'] < 794.5 and v['max_error'] < 1.e-10


def test_sink_response_after_perturbation():
    for v in (D,C):
        h = v['centre']
        for k in ('all','after_95'):
            cases = h['controls'][k]
            assert math.isclose(cases['1.0']['final'],2.5)
            for scale in ('0.8','1.2'):
                r = cases[scale]
                assert abs(r['final']-2.5) < abs(r['series']['0']-2.5)
