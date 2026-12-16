"""Solve the two warming targets and follow the prepared atmospheres for 100,000 Earth years."""
from dataclasses import asdict, replace
import json
from pathlib import Path

from .balance import ANCHOR, Case, DESIGN, HERE, Model, PINS, REPORT, YEARS, fixed_nitrous, load, minimum, path, ref
from .inventory import Inventory, coast

WARM = HERE/'warm.json'
WARM_HASH = 'e1eb7ca5ee3be83bd1e0f34527463078acd9b5ebda3f1789aca7ac8e3ed5d6df'
RESULT = HERE/'starting.json'


def pair(row):
    if row['status'] != 'balanced':
        raise ValueError(row)
    return row['methane'],row['nitrous']


def prescription(model, target, low_n=False):
    if low_n:
        target = model.at_design_nitrous()['change']
    r = model.solve(target)
    if low_n:
        assert abs(r['nitrous']-DESIGN[2]) < 1.e-8
        r['nitrous'] = DESIGN[2]
    return r


def summary(r):
    return dict(peak=r['high'], final=r['series'][YEARS]['change_C'], crossing=r['crossing'],
                max_error=max(r['check'].values()), outside=r['outside_yr'])


def compare(a,b):
    def difference(k):
        return max(abs(a['series'][i][k]-b['series'][i][k]) for i in REPORT)
    out = dict(temp=difference('change_C'), methane=difference('methane'),nitrous=difference('nitrous'),
               offset_Mt=difference('avoided_N'))
    if 'carbon' in a:
        out['annual_C'] = abs(a['carbon']['annual']-b['carbon']['annual'])
    if a['crossing'] is not None:
        out['crossing'] = abs(a['crossing']-b['crossing'])
    return out


def explore(model, start):
    """Re-solve at each assumed methane sink and radiation response, then test the original start."""
    x = model.x
    c = model.case
    candidates = dict(lower=dict(food=0.), upper=dict(food=1.), better_soil=dict(soil='temperature'),
                      weaker_soil=dict(soil='half_broad'), half_50=dict(half=50.), half_200=dict(half=200.),
                      half_20=dict(half=20.), slow_cooling=dict(loss=1.6), fast_cooling=dict(loss=3.27),
                      land_cut_90=dict(methane_cut=.9), stronger_N=dict(nitrogen='land_at_10'),
                      total_heat_rates=dict(rates_total=True))
    factors = ref.read(ref.RADIATION)['earth_factors']
    candidates.update(less_retention=dict(factor=min(factors.values())),
                      more_retention=dict(factor=max(factors.values())))
    out = {}
    for name, changes in candidates.items():
        z = Model(x,replace(c,**changes))
        solved = z.solve(2.5)
        row = dict(solved=solved, case=changes, fixed_start=z.temp(*start))
        if solved['methane'] is not None:
            row['fixed_start_end'] = summary(path(z,start,offset=1.))
            if solved['status'] == 'balanced':
                row['resized_95'] = summary(path(z,pair(solved),offset=.95))
        else:
            source,k,*_ = z.rates(2.5)
            row.update(shortfall_at_start=source-z.slope(k,start[0])*start[0],
                       capacity_shortfall=source-k*(z.case.half+ANCHOR))
        out[name] = row
    return out


def controls(model, start):
    """A required proportional sink and its response to disturbances. No such sink is presumed."""
    row = model.solve(2.5)
    tau = row['required_N_lifetime']
    out = {}
    for label,offset in [('all',0.), ('after_95',.95)]:
        k = tau/(1.-offset)
        result = dict(lifetime=k)
        for scale in (.8,1.,1.2):
            r = path(model,(start[0]*scale,start[1]*scale),lifetime=k,offset=offset)
            result[str(scale)] = dict(summary(r),series={t:r['series'][t]['change_C'] for t in REPORT})
        out[label] = result
    return out


def long_run(x, case, target, *, low_n=False, detailed=False, check=False):
    model = Model(x,case)
    row = prescription(model,target,low_n)
    start = pair(row)
    assert 2.-1.e-8 <= row['target'] <= 3.
    result = dict(case=asdict(case), start=row, policies={})
    def simulate(dt=10, budget=False, **kw):
        ledger = Inventory(model,start,scale=min(1.,dt/10)) if budget else None
        return path(model,start,dt=dt,carbon=ledger,**kw)

    policies = dict(no_control={}, all_95=dict(offset=.95), balance=dict(offset=1.))
    if detailed:
        policies['land_95'] = dict(offset=.95,land_only=True)
        result['controls'] = controls(model,start)
        result['alternatives'] = explore(model,start)
        result['coast'] = [coast(model,start,d) for d in (2,1)]
    if row['target'] < 3.:
        limit = minimum(model,start,10)
        policies['minimum'] = dict(offset=limit)
        result['minimum'] = limit
        if check:
            result['minimum_fine'] = minimum(model,start,5)

    runs = result['policies']
    errors = {}
    for name,kw in policies.items():
        budget = name == 'balance' or (detailed and name in ('all_95','minimum','no_control'))
        r = simulate(budget=budget,**kw)
        runs[name] = r
        if name in ('balance','minimum'):
            assert r['low'] >= 2.-1.e-8 and r['high'] <= 3.+1.e-8
        if name == 'balance':
            assert abs(r['high']-r['low']) < 1.e-8
        if check:
            fine = simulate(dt=5,budget=budget,**kw)
            errors[name] = compare(r,fine)
    result['half_step'] = errors
    return result


def budgets(x):
    out = {}
    for name,options in dict(reference={}, faster=dict(burial='faster'), higher=dict(burial='cool_fit'),
                             recovery=dict(recovery=True), recovery_faster=dict(recovery=True,burial='faster'),
                             low_CO2_recovery=dict(recovery=True,co2=43.e6/x['state']['dry_pa'])).items():
        z = Model(x,Case(**options))
        start = pair(z.solve(2.5))
        out[name] = path(z,start,offset=1.,carbon=Inventory(z,start))['carbon']
    return out


def frontier(x,basis):
    """Scan the plant production range. Offset minimization is within the stated family."""
    out = []
    dry = x['state']['dry_pa']
    for pa in [43.,45.,47.,400.e-6*dry,49.,52.,55.,58.,60.]:
        z = Model(x,Case(co2=pa*1.e6/dry,basis=basis))
        floor = z.at_design_nitrous()
        points = [z.solve(target) for target in (2.,2.5,3.)]
        s = prescription(z,2.,low_n=floor['change'] > 2.)
        start = pair(s)
        f = minimum(z,start,20)
        r = path(z,start,dt=20,offset=f)
        assert r['low'] >= 2.-1.e-8 and r['high'] <= 3.+1.e-8
        out.append(dict(Pa=pa, low_N=floor, grid=points, start=s, offset=f,
                        mean_N=r['annual_offset_N'], end=r['series'][YEARS]['change_C']))
    return out


def build():
    warm = ref.read(ref.check(WARM,WARM_HASH))
    for k,h in warm['producer'].items():
        ref.check(HERE/k,h)
    x = load()
    comparison = {}
    dry = x['state']['dry_pa']
    low,high = 43.e6/dry,60.e6/dry
    for basis in ('design','coupled'):
        base = Case(basis=basis)
        at_low_n = [fixed_nitrous(x,basis,v) for v in (2.,2.5,3.)]
        scenarios = dict(
            centre=(base,2.5,dict(detailed=True,check=True)),
            plant_limit=(replace(base,co2=low),2.5,{}),
            plant_cool=(replace(base,co2=low),2.,dict(low_n=basis=='coupled')),
            same_nitrous=(replace(base,co2=at_low_n[1]['co2']),2.5,dict(low_n=True)),
            lower=(base,2.,dict(low_n=basis=='coupled',check=True)),
            plant_high=(replace(base,co2=high),2.5,dict(low_n=basis=='coupled')))
        runs = {}
        for name,(case,t,options) in scenarios.items():
            r = long_run(x,case,t,**options)
            runs[name] = r
            print(basis,name,round(r['start']['target'],4),round(r['minimum'],5),
                  round(r['policies']['balance']['carbon']['annual'],4),flush=True)
        comparison[basis] = dict(runs=runs, frontier=frontier(x,basis), at_design_N=at_low_n)
    # The previous transient includes ongoing growth during the first centuries.
    # Here mature sources begin immediately, so record the actual discrepancy.
    prior = x['previous']['runs']['reference']['supply']['series']
    trial = path(Model(x,Case()),DESIGN[1:],dt=5,duration=10000)
    legacy = {int(k):trial['series'][int(k)]['change_C']-v['change_C'] for k,v in prior.items()}
    print('Previous drift check',legacy,flush=True)
    assert max(map(abs,legacy.values())) < .01
    return dict(schema='terluna.research.starting-atmosphere/1',
                producer={f:ref.sha(HERE/f) for f in ('run.py','balance.py','inventory.py','spectrum.py','warm.py')},
                inputs={str(p.relative_to(ref.ROOT)):h for p,h in {**PINS,WARM:WARM_HASH}.items()},
                design=DESIGN, dry_pa=dry, loss=x['loss'], factor=x['factor'], stock_Mt_CH4=x['ppm_M'],
                stock_Mt_N=x['ppm_N'], years=YEARS, legacy_delta_C=legacy, comparisons=comparison,
                budgets=budgets(x),
                evidence='Reduced gas, stock and heat balances with fixed light, weather and settlement footprint. '
                         'No circulation, engineering, exposure or stability qualification.',
                reading_rule='Starting at world age 1000. Earth years, dry ppm, temperature shifts in degrees C. '
                             'Design counts from the planned gases. Coupled counts from 400 ppm CO2 alone. '
                             'Mass is Mt C, Mt CH4 or Mt N in N2O. Annual rates are per Earth year. '
                             'Minimum is a constant fraction of all nitrous sources. Null crossing means no crossing.')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable assertions')
    out = build()
    target = Path(RESULT.name)
    with target.open('x') as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write('\n')
    print(ref.sha(target))
