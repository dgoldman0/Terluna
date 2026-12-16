"""Feed the trace gas estimates through the reduced carbon balance. No climate integration."""
from bisect import bisect_right
from math import exp, log
from pathlib import Path
import json

from .run import (HERE, ROOT, RADIATION, check, gas_rate, configure, mature,
                  old, read, integrate, sha, sources, differences)

FLUX = HERE/'radiation.json'
FIXED = HERE/'return.json'
PINS = {FLUX: '175f0c581073cafc25845368cd4e81e8ee73c58154451eae9123936b7c219ac0',
        FIXED: '98c629b18f188c03abf7d45ac98ad5c1fcfad8dcb0954df6d57a7cfe817bd3e9'}


def interval(a, x):
    if x < a[0] or x > a[-1]:
        raise ValueError(f'Gas outside infrared grid {x}, {a[0]}–{a[-1]}')
    i = min(len(a)-2, bisect_right(a, x)-1)
    return i, log(x/a[i])/log(a[i+1]/a[i])


def interpolate(grid, m, n):
    """Bilinear in the logs of the two mixing ratios. Never extrapolate trace gases."""
    i,u = interval(grid['methane'], m)
    j,v = interval(grid['nitrous'], n)
    def value(i,j):
        return grid['forcing'][i*len(grid['nitrous'])+j]['retained']
    return ((1-u)*((1-v)*value(i,j)+v*value(i,j+1))+
            u*((1-v)*value(i+1,j)+v*value(i+1,j+1)))


def diagnostics(grid, r):
    assert grid['producer'] == sha(HERE/'radiation.py')
    for file, h in grid['inputs']['files'].items():
        check(ROOT/file,h)
    for i,m in enumerate(grid['methane']):
        for j,n in enumerate(grid['nitrous']):
            row = grid['forcing'][i*len(grid['nitrous'])+j]
            assert row['ch4'] == m and row['n2o'] == n
            assert abs(interpolate(grid, m, n)-row['retained']) < 1.e-9
    profile = r['profiles'][0]
    assert abs(grid['baseline']-profile['outgoing_without_pair_W_m2']) < 1.e-6
    controls = [abs(interpolate(grid,v['ch4_ppm'],v['n2o_ppm'])-v['clear_W_m2']) for v in profile['cases']
                if v['ch4_ppm'] in grid['methane'] and v['n2o_ppm']==.1]
    assert len(controls) == 2 and max(controls) < 1.e-6
    tests = [interpolate(grid,v['ch4'],v['n2o'])-v['retained'] for v in grid['forcing'][-4:]]
    assert max(map(abs,tests)) < .1
    return dict(reference_W_m2=controls, interpolation_W_m2=tests)


def thermal(grid, st, gases, factor, loss):
    joint = interpolate(grid, gases['methane'], gases['nitrous'])
    delta = (joint-interpolate(grid, 1.87, .1))*factor
    carbon = old.forcing(gases['co2'],st['sweep'])
    return dict(added_gas_W_m2=delta, carbon_W_m2=carbon, change_C=(delta+carbon)/loss,
                below_CO2_table=gases['co2'] < min(st['sweep']))


def run_case(data, fixed, rows, grid, factor, loss, policy, scale=1., food=.5,
             variant='fixed', n_case='temperature'):
    """Fast equilibration diagnostic. The base state already includes the planned gas pair."""
    x = fixed['parameters']
    st, p = configure(data, x, rows[0], fixed['cases'][0]['sediment'], name=variant, food=food)
    p['feedback_w_m2_k'] = loss
    s = mature(st,p,scale)
    rock = st['ground'][p['crust_case']]
    initial_rock = rock['rock_mol_yr'][:]
    eq = st['weathering_eq_yr']
    def values(i):
        ch = rows[i]['methane']
        source = ch['margin_Tg']+ch['cases']['temperature']['water_Tg']
        sink = ch['cases']['half_activity']['uptake_Tg_ppm']
        burial = fixed['cases'][i]['sediment']['cases'][variant]['buried']
        return source*1.e12/old.M_CH4, sink/st['tg_ch4_per_ppm'], burial*1.e12/old.M_C, gas_rate(rows[i],food,n_case)
    factors = [values(i) for i in range(3)]
    def update(state, st, p, n):
        gases = dict(co2=1.e6*state['air_co2']/st['air_mol'],
                     methane=1.e6*state['air_ch4']/st['air_mol'], nitrous=n)
        response = thermal(grid, st, gases, factor, loss)
        delta = response['change_C']
        # The original solver already includes CO2's effect on weathering for free CO2.
        # Add only the gas pair's term to those rates. Use bounded biology everywhere.
        add = exp(old.DESSERT_B*response['added_gas_W_m2']/loss)
        st['weathering_eq_yr'] = eq*add
        rock['rock_mol_yr'] = [v*add for v in initial_rock]
        u = max(0., min(3., delta))
        i, w = (0,u/2) if u < 2. else (1,u-2)
        source,sink,burial,annual = [(1-w)*a+w*b for a,b in zip(factors[i],factors[i+1])]
        p.update(wild_ch4_mol_yr=source, soil_ch4_per_yr=sink, lake_burial_mol_yr=burial)
        return annual, abs(delta-u)>1.e-8

    r = integrate(st,p,s,policy,gas_rate(rows[0],food,n_case),scale,update)
    for record in r['series'].values():
        record.update(thermal(grid, st, record, factor, loss))
    return r


def build():
    for file, sig in PINS.items():
        check(file, sig)
    r = read(RADIATION)
    grid, fixed = read(FLUX), read(FIXED)
    for file, sig in fixed['producer'].items():
        check(HERE/file,sig)
    errors = diagnostics(grid, r)
    _,data,rows = sources()
    factor = sum(r['earth_factors'].values())/2
    loss = fixed['parameters']['heat_loss_per_K']
    policies = ('free','supply','floor')
    def group(multiplier=factor, k=loss, **kw):
        return {key:run_case(data,fixed,rows,grid,multiplier,k,key,**kw) for key in policies}
    base = group()
    step = differences(base, group(scale=.5))
    trials = dict(reference=base, lower_food=group(food=0.), higher_food=group(food=1.),
                  weaker_loss=group(k=1.6), stronger_loss=group(k=3.27),
                  lower_factor=group(multiplier=min(r['earth_factors'].values())),
                  higher_factor=group(multiplier=max(r['earth_factors'].values())),
                  more_nitrous=group(n_case='land_at_10'),
                  faster=group(variant='faster'), spatial_fit=group(variant='spatial_fit'),
                  cool_fit=group(variant='cool_fit'))
    for name,cases in trials.items():
        print(name, [round(a['series']['1000']['change_C'],3) for a in cases.values()],
              cases['free']['to_Pa_yr'], flush=True)
    return dict(schema='terluna.research.carbon-feedback/1',
                producer={f:sha(HERE/f) for f in ('response.py','radiation.py')},
                inputs={**fixed['inputs'], **{str(f.relative_to(ROOT)):sha(f) for f in PINS}},
                sensitivity_W_m2_K=loss, clear_to_adjusted=factor, checks=errors, half_step=step, runs=trials,
                evidence='Instantaneous temperature sensitivity to gases, without ocean lag. Same rain, '
                         'light, soils, food and geometry. No radiation limit or stability assessment.',
                reading_rule='Years since age 1000. Degrees relative to the starting 400, 1.87, 0.10 ppm '
                             'CO2, methane and nitrous oxide. Biology uses the nearest endpoint outside 0–3 °C. '
                             'outside_yr counts that time. CO2 forcing below 150 ppm extends the earlier fit.')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Keep numerical checks enabled')
    result = build()
    with Path('response.json').open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    print(sha(Path('response.json')))
