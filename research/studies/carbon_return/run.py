"""Mass-conserving carbon trajectories after establishment. Run in a GEEKOM study directory."""
from copy import deepcopy
import json
import math
from pathlib import Path

from .sediment import (PARENT, HERE, ROOT, PINS, RADIATION, check, old, physical,
                       read, sediment, sha, sources)

START = 1000
REPORT = (0, 100, 500, 1000, 2000, 5000, 9000, 10000)
LIMITS = (43., 35., 29., 20.)
PPM = old.DESIGN_CO2_PPM


def old_control(data):
    """Run the actual prior calculation, including its management, date and baseline."""
    st = old.setting(data)
    p = old.parameters(data, st, 'central')
    held = old.simulate(st, p)
    free = old.simulate(st, p, 'free', start=held['grown'][1])
    target = read(PARENT)
    name = 'central/held/natural'
    compare = target['free'][name]
    assert held['grown'][0] == compare['start_year']
    for k, t in free['crossings'].items():
        assert abs(t-compare['years_to'][k]) < .55
    r = held['series'][10000]['rates_gt_c_yr']
    assert abs(r['import']-.221) < .0006
    return dict(start=held['grown'][0], threshold_yr=free['crossings'],
                annual_at_10000={k:v*1e3 for k,v in r.items()}, checks=free['checks'])


def configure(data, x, climate, material, name='fixed', *, corner='central', flow=True,
              weather=True, sea='fresh', peat=1., organics=True, filling=True,
              old_lakes=False, add_small=False, food=.5, sink='half_activity'):
    st = old.setting(data)
    p = old.parameters(data, st, corner, methane='soils', seas=sea)
    p['feedback_w_m2_k'] = x['heat_loss_per_K']
    w = climate['water']
    # The previous carbon model has a single sea. Keep its two end members separate.
    sea_t = w['saline' if sea == 'salted' else 'fresh']['surface_C']
    st.update(lake_const=old.fresh_constants(w['lake']['surface_C']+273.15),
              fresh_sea_const=old.fresh_constants(sea_t+273.15),
              salted_sea_const=old.sea_constants(sea_t+273.15, old.SEA_SALINITY))
    q = x['flow_factor'] if flow else 1.
    t = climate['land']['air_C']
    thermal = math.exp(old.DESSERT_B*(t-(old.LAND_AIR_K-273.15))) if weather else 1.
    # Preserve old ratios, which already discount rain on lakes. Scale only with
    # the change in dry-land supply. Do not apply that discount a second time.
    st['weathering_eq_yr'] *= q*thermal
    g = st['ground'][p['crust_case']]
    g['rock_mol_yr'] = [m*q*thermal for m in g['rock_mol_yr']]
    for span in g['spans']:
        span['land_mol_c_yr'] *= q
        if not filling:
            for k in ('land_mol_c_yr', 'lakes_kg_yr', 'seas_kg_yr'):
                span[k] = 0.
    # Organic burial rates are already net of ordinary decay.
    if not old_lakes:
        p['lake_burial_mol_yr'] = material['cases'][name]['buried']*1.e12/old.M_C
    if add_small:
        # Bound the separate small common-level waters. Replace their pro rata
        # sea contribution before giving them the rain-fed lakes' areal burial.
        share = st['small_waters_m2']/st['sea_m2']
        st['sea_burial_mol_yr'] *= 1-share
        p['lake_burial_mol_yr'] *= 1+st['small_waters_m2']/(x['area_km2']*1.e6)
    p['peat_mol_yr'] *= peat
    if not organics:
        p['lake_burial_mol_yr'] = p['peat_mol_yr'] = st['sea_burial_mol_yr'] = 0.
    ch = climate['methane']
    p['wild_ch4_mol_yr'] = (ch['margin_Tg']+ch['cases']['temperature']['water_Tg'])*1.e12/old.M_CH4
    lo, hi = ch['food_Tg']
    p['people_ch4_mol_yr'] = (lo+(hi-lo)*food)*1.e12/old.M_CH4
    p['soil_ch4_per_yr'] = ch['cases'][sink]['uptake_Tg_ppm']/st['tg_ch4_per_ppm']
    p['dredged_mol_yr'] = 0.
    return st, p


def mature(st, p, scale):
    """Start comparisons at the same age with the same 400 ppm and 1.87 ppm stocks."""
    initial = dict(p, methane='held')
    s = old.initial_state(st, initial)
    for t, dt in old.steps(0, scale):
        if t >= START:
            break
        old.step(s, st, initial, dt, held=True, managed=False)
    assert s['t'] == START
    target = st['air_mol']*1.87e-6
    s['cum']['import'] += target-s['air_ch4']
    s['air_ch4'] = target
    assert abs(old.checks_of(s, st)['carbon']) < 1.e-10
    return s


def restore_floor(s, st, p, pa):
    """Supply enough carbon for air AND water to equilibrate at the lower bound."""
    if s['air_co2']*st['dry_pa']/st['air_mol'] >= pa:
        return 0.
    air = st['air_mol']*pa/st['dry_pa']
    amount = air-s['air_co2']
    for box, constants in [(s['lake'], st['lake_const']), (s['sea'], old.sea_const(st, p))]:
        new = old.dic_mol(box, pa/old.ATM_PA, constants)
        amount += new-box['dic']
        box['dic'] = new
    assert amount > 0
    s['air_co2'] = air
    s['cum']['import'] += amount
    return amount


def report(s, st, f, dt, n2o_ppm, total):
    return dict(co2=s['air_co2']*1.e6/st['air_mol'], methane=s['air_ch4']*1.e6/st['air_mol'],
                nitrous=n2o_ppm, supplied_Mt=old.gt(total)*1.e3, annual_Mt=old.gt(f['import'])*1.e3/dt)


def ledger(f, dt):
    rate = lambda *keys: old.gt(sum(f[k] for k in keys))*1.e3/dt
    return dict(lakes=rate('lake_burial'), peat=rate('peat'), seas=rate('sea_burial'),
                land_and_sky=rate('land','sky'), methane_change=rate('methane'),
                dissolved=rate('dissolved'), crust_water=rate('crust'),
                rock=rate('rock_calcite','soil_carbonate'), carbonate=rate('calcite_lake','calcite_sea'),
                recovered=-rate('dredged','kiln_calcite','kiln_mg'))


def integrate(st, p, start, policy, n2o_rate, scale=1., feedback=None):
    """Ten thousand Earth years from identical establishment within each treatment."""
    if policy not in ('free','floor','supply','recovery'):
        raise ValueError(policy)
    s = deepcopy(start)
    initial = s['cum']['import']
    always = policy in ('supply', 'recovery')
    p = dict(p)
    elapsed, nitrous = 0, .10
    history = {'0':report(s, st, {'import':0.}, 1, nitrous, 0.)}
    times, residuals, accounts = {}, {}, {}
    overshoot = 0.
    first = None
    while elapsed < REPORT[-1]:
        dt = (2 if elapsed < 1000 else 5)*scale
        prev = s['air_co2']*st['dry_pa']/st['air_mol']
        if feedback is not None:
            n2o_rate, outside = feedback(s, st, p, nitrous)
            overshoot += outside*dt
        f = old.step(s, st, p, dt, held=always, managed=policy=='recovery')
        nitrous += n2o_rate*dt
        now = s['air_co2']*st['dry_pa']/st['air_mol']
        for v in LIMITS:
            if str(int(v)) not in times and prev > v >= now:
                times[str(int(v))] = elapsed+dt*(prev-v)/(prev-now)
        if policy == 'floor':
            f['import'] = restore_floor(s, st, p, LIMITS[0])
        if f['import'] > 0 and first is None:
            first = elapsed+dt
        elapsed += dt
        for key, err in old.checks_of(s, st).items():
            residuals[key] = max(abs(err), residuals.get(key, 0.))
        if elapsed in REPORT:
            yr = str(int(elapsed))
            history[yr] = report(s, st, f, dt, nitrous, s['cum']['import']-initial)
            if always and elapsed in (1000,9000,10000):
                accounts[yr] = ledger(f, dt)
                assert abs(sum(accounts[yr].values())-history[yr]['annual_Mt']) < 1.e-5
    assert abs(s['t']-START-REPORT[-1]) < 1.e-7
    assert max(residuals.values()) < 1.e-8, residuals
    return dict(series=history, to_Pa_yr=times, first_return=first, check=residuals,
                outside_yr=overshoot, accounts=accounts)


def gas_rate(row, food=.5, case='temperature'):
    n = row['nitrous']
    a,b = n['cases'][case]['total']
    return (a+food*(b-a))/n['stock_Tg_N_ppm']


def compare(data, x, row, material, policies=('free','supply'), scale=1., **kw):
    st, p = configure(data, x, row, material, **kw)
    s = mature(st, p, scale)
    out = {}
    for policy in policies:
        use = dict(p)
        if policy == 'recovery':
            use['dredged_mol_yr'] = old.parameters(data, st, p['corner'])['dredged_mol_yr']
        out[policy] = integrate(st, use, s, policy, gas_rate(row, kw.get('food', .5)), scale)
    return out


def summary(result):
    s = result['supply']
    free = result['free']
    return dict(to_Pa_yr=free['to_Pa_yr'], free_co2={str(y): free['series'][str(y)]['co2']
                                                  for y in (1000, 5000, 10000)},
                at_9000=s['series']['9000']['annual_Mt'], at_10000=s['series']['10000']['annual_Mt'],
                mean_Mt=s['series']['10000']['supplied_Mt']/10000, accounts=s['accounts']['9000'],
                max_error=max(max(row['check'].values()) for row in result.values()))


def differences(result, fine):
    out = {}
    for name, r in result.items():
        check_against = fine[name]
        def max_abs(k):
            return max(abs(v[k]-check_against['series'][y][k]) for y,v in r['series'].items())
        out[name] = dict(co2_ppm=max_abs('co2'), ch4_ppm=max_abs('methane'),
                         total_Mt=max_abs('supplied_Mt'), max_error=max(check_against['check'].values()),
                         crossing_yr=max([abs(v-check_against['to_Pa_yr'][q])
                                          for q,v in r['to_Pa_yr'].items()] or [0.]))
    return out


def variants(data, x, row, m):
    cases = {k:dict(name=k) for k in ('faster','slower','complete','slow_deep','fast_shallow',
                                     'warm_shallow','cool_fit','spatial_fit','log_spread',
                                     'half_supply','double_supply')}
    cases.update(no_peat=dict(peat=0.), half_peat=dict(peat=.5), double_peat=dict(peat=2.),
                 no_burial=dict(organics=False), no_filling=dict(filling=False),
                 no_burial_or_filling=dict(organics=False, filling=False),
                 all_seas_saline=dict(sea='salted'), small_waters=dict(add_small=True),
                 old_flow=dict(flow=False), old_land_and_flow=dict(flow=False, weather=False),
                 old_lake_rate=dict(old_lakes=True),
                 old_lakes_land_flow=dict(old_lakes=True, flow=False, weather=False),
                 lower_food=dict(food=0.), higher_food=dict(food=1.), weak_soil=dict(sink='half_broad'),
                 lower_ground=dict(corner='low'), higher_ground=dict(corner='high'))
    return {label:summary(compare(data,x,row,m,**kw)) for label,kw in cases.items()}


def build():
    beds, data, rows = sources()
    st = old.setting(data)
    x = physical(beds, st, old.parameters(data, st, 'central'), data, rows[0])
    assert [v['offset_C'] for v in rows] == [0, 2, 3]
    control = old_control(data)
    items = []
    policies = ('supply','free','floor','recovery')
    for r in rows:
        shift = r['offset_C']
        m = sediment(beds,x,shift)
        runs = compare(data,x,r,m,policies)
        tests = differences(runs,compare(data,x,r,m,policies,scale=.5))
        print('offset', shift, summary(runs), tests, flush=True)
        items.append(dict(offset=shift, surface_C=r['surface_C'], land_C=r['land']['air_C'], sediment=m,
                          paths=runs, sensitivity=variants(data,x,r,m), half_step=tests))
    return dict(schema='terluna.research.carbon-return/1', parameters=x, control=control, cases=items,
                inputs={str(f.relative_to(ROOT)): sha(f) for f in PINS},
                producer={file:sha(HERE/file) for file in ('run.py','sediment.py','beds.py')},
                evidence='Conditional carbon balances. The three climates prescribe temperatures and runoff. '
                         'The previous model retains its land stocks, soils and groundwater geometry. '
                         'Air chemistry and warming from CH4 and N2O do not drive these trajectories.',
                reading_rule='Years after establishment at age 1000. Annual amounts in million tonnes elemental '
                             'carbon per Earth year, cumulative supplied_Mt in million tonnes C. Fractions by mole '
                             'in ppm. Time to limits in years from the start. A missing crossing was not reached.')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Keep numerical checks enabled')
    product = build()
    with Path('return.json').open('x') as f:
        json.dump(product, f, indent=2, allow_nan=False)
        f.write('\n')
    print(sha(Path('return.json')))
