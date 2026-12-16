"""Climate-specific methane and nitrous oxide accounts, with the prior food and control cases."""
import json
from math import exp, fsum
from pathlib import Path

from .extract import HERE, checked, digest, read
from .warm_water import ROOT

INPUT = HERE/'gas_exposures.json'
LEDGER = HERE.parent/'domain_synthesis/results/ledgers.json'
NUTRIENTS = HERE.parent/'sea_nutrients/results/sea_nutrients.json'
SCREEN = ROOT/'biosphere/ecology/screen.py'
PINS = {INPUT: '02d9ad39018f37dd6a8b4369f80b9b6e373f745bd4a28dbc4ae91598242d3f4e',
        LEDGER: 'bec6ff018a55b3d887a06be8cf1ff3ab87fd2d8ea6e36f4e5ae60b025aef7111',
        NUTRIENTS: 'f4f467647424fd768e6e43884de459d6e8230c2d79c2024d8564b8946978d73b',
        SCREEN: '4ca788045f524525b17443f2feeb1070d7bbf721beec6402a715d526a99886aa'}
LEVELS = (1.87, 2.90, 3.40)
LAND_N = (.038, .050)    # g N/m²/yr, natural soil and saline sea from the ecology screen
MARINE_N = (.007, .012)
FRESH_N = (.3, 1.3)     # mmol N/m²/yr, natural lakes, mean minus/plus one reported uncertainty
ZONES = ('lake', 'fresh', 'saline')


def verify():
    for file, expected in PINS.items():
        checked(file, expected)
    data = read(INPUT)
    if data['schema'] != 'terluna.research.gas-exposures/1':
        raise ValueError('Unexpected exposure product')
    for folder, files in ((ROOT, data['inputs']), (HERE, data['producer'])):
        for name, sha in files.items():
            checked(folder/name, sha)
    return data, read(LEDGER)['gases'], read(NUTRIENTS)['seas']


def average(rows):
    """Equal-length model years. Average rates before deriving equilibria."""
    first = rows[0]
    if isinstance(first, dict):
        return {k: average([r[k] for r in rows]) for k in first if k != 'depth_counts'}
    if isinstance(first, list):
        return [average(list(r)) for r in zip(*rows, strict=True)]
    if isinstance(first, str):
        assert all(x == first for x in rows)
        return first
    return fsum(rows)/len(rows)


def balance(raw, water, uptake, stock, prevent=.90):
    """The prevention fraction applies to wetland and food emissions. Open water is uncut."""
    sources = [(1-prevent)*s+water for s in raw]
    steady = [s/uptake for s in sources]
    return dict(before_Tg=[s+water for s in raw], water_Tg=water, prevent=prevent,
                net_sources_Tg=sources, uptake_Tg_ppm=uptake,
                no_removal_ppm=steady, after_100y_ppm=[v+(LEVELS[0]-v)*exp(-100*uptake/stock) for v in steady],
                ceilings=[dict(ppm=cap, soil_capacity_Tg=cap*uptake,
                               removal_Tg=[max(0., s-cap*uptake) for s in sources],
                               margin_Tg=[cap*uptake-s for s in sources],
                               required_uptake_Tg_ppm=[s/cap for s in sources],
                               prevention_pct=[100*max(0., 1-(cap*uptake-water)/s) for s in raw],
                               steady_ppm=[min(cap, v) for v in steady]) for cap in LEVELS])


def methane(land, water, old, gases):
    gas = gases['methane']
    stock = gas['tg_per_ppm']
    food = [s['sources_tg_yr']['farms']+s['sources_tg_yr']['heritage_cattle'] for s in gas['central']]
    # Reconstruct the original terrestrial uptake per unit upland (Tg per million km² per ppm).
    # The old total also credited the assumed wetland area with atmospheric uptake.
    def case(margin=1, penalty=0., soil=30., prevent=.90, mode='poor', uncut=None,
             geography=True, sink_ref=10., wet_scale=1., exposed='upland_exposed',
             marsh_key='wetland_Tg'):
        u = land['margin'][margin]
        if uncut is None:
            uncut = sum(w[mode+'_Tg'] for w in water.values())
        marsh = (u[marsh_key] if geography else land['uniform_wetland_Tg'])*wet_scale
        rate = (u['upland_thermal']-penalty*u[exposed]) / 1.95**((sink_ref-10)/10)
        k = u['upland_area']*soil/130./1.85*rate
        return balance([marsh+f for f in food], uncut, k, stock, prevent)

    cases = dict(temperature=case(), half_activity=case(penalty=.5), inactive=case(penalty=1.),
                 weak_soil=case(soil=11.), strong_soil=case(soil=49.), sink_at_15=case(sink_ref=15.),
                 smaller_margin=case(margin=0), larger_margin=case(margin=2),
                 uniform_margin=case(geography=False), lower_flux=case(wet_scale=.5),
                 higher_flux=case(wet_scale=2.), moderate=case(mode='moderate'),
                 high_bed=case(mode='high_bed'), half_prevented=case(prevent=.5),
                 unchanged_water=case(uncut=sum(old['poor'].values())),
                 no_salt_flux=case(uncut=water['lake']['poor_Tg']+water['fresh']['poor_Tg']),
                 shallow_warming=case(uncut=sum(w['shallow_Tg'] for w in water.values())),
                 combined=case(mode='high_bed', penalty=.5),
                 saline_margin=case(marsh_key='if_saline_Tg'),
                 half_saline=case(penalty=.5, marsh_key='if_saline_Tg'),
                 half_narrow=case(penalty=.5, exposed='tighter'),
                 half_broad=case(penalty=.5, exposed='wider'),
                 half_fixed_water=case(penalty=.5, uncut=sum(old['poor'].values())))
    food_only = [cases['temperature']['water_Tg']+.1*land['margin'][1]['wetland_Tg']+f for f in food]
    k = cases['temperature']['uptake_Tg_ppm']
    return dict(food_Tg=food, margin_Tg=land['margin'][1]['wetland_Tg'], cases=cases,
                if_food_uncut=dict(net_sources_Tg=food_only,
                                   removal_at_290_Tg=[max(0., v-LEVELS[1]*k) for v in food_only]))


def nitrous(land, water, gas):
    n = gas['n2o']
    inventory = n['tg_n_per_ppb']*1000
    food = [n[k]['sources_tg_n_yr']['farms'] for k in ('low', 'high')]
    def case(index, freshwater=1., marine=1., ref=15.):
        soil = [land['land_area']*r*index/2.99**((ref-15)/10) for r in LAND_N]
        salt = [water['saline']['area']*r*marine for r in MARINE_N]
        fresh = [sum(water[z]['n_index']*water[z]['area'] for z in ('lake', 'fresh'))
                 *v*.014007*freshwater for v in FRESH_N]
        wild = [a+b+c for a, b, c in zip(soil, salt, fresh)]
        gross = [a+b for a, b in zip(wild, food)]
        uncut = [a+b+.05*(c+d) for a, b, c, d in zip(salt, fresh, soil, food)]
        return dict(soil=soil, salt=salt, fresh=fresh, wild=wild, total=gross,
                    annual_ppb=[1000*v/inventory for v in gross],
                    after_95pct=[.05*v for v in gross], water_uncut=uncut,
                    years_to_limit=[.1*inventory/v for v in gross],
                    years_with_95pct=[.1*inventory/(.05*v) for v in gross])
    ix = land['n_index']
    return dict(food_Tg_N=food, stock_Tg_N_ppm=inventory, cases=dict(
        temperature=case(ix), limited_fit=case(land['n_clipped']), land_at_10=case(ix, ref=10.),
        half_dry=case(ix-.5*land['n_dry']), less_aerated=case(ix-.5*(land['n_dry']+land['n_full'])),
        wet_pulse=case(ix+land['n_full']), neutral_freshwater=case(ix, freshwater=0.),
        double_marine=case(ix, marine=2.)))


def ocean(zone, observed, old, nutrients):
    ratio = observed['area']/old['old_area'][zone]
    result = {k: observed[k] for k in ('area', 'surface_C', 'bed_C', 'salt', 'saturation_mg_L',
                                      'if_fresh_mg_L', 'ice_share_held', 'n_index')}
    for key, value in observed['methane_Tg'].items():
        result[key+'_Tg'] = ratio*value
    result['shallow_Tg'] = ratio*observed['shallow_only_Tg']['poor']
    if zone != 'lake':
        # Compare potential oxygen headroom at identical geometry. No deep-water oxygen data.
        region = 'south_pole_aitken' if zone == 'saline' else 'near_side_main'
        prior = nutrients[region]
        factor = (result['saturation_mg_L']-2)/(prior['saturation_mg_l']-2)
        budget = prior['oxygen_above_2_mg_l_at_250_900_m_mol_m2']*factor
        demand = prior['what_the_supply_does']['rivers_and_dust']['high']['oxygen_spent_below_250_m_mol_m2_yr']
        result['oxygen_check'] = dict(region=region, prior_mg_L=prior['saturation_mg_l'],
                                      usable_ratio=factor, initial_mol_m2=budget,
                                      century_demand_mol_m2=demand*100)
    return result

def compare(record, data, gases, nutrients):
    cases = []
    for land in record['land']:
        shift = land['offset']
        water = {r['zone']: ocean(r['zone'], r, data, nutrients)
                 for r in record['water'] if r['offset'] == shift}
        assert tuple(water) == ZONES
        cases.append(dict(offset_C=shift, surface_C=record['surface_C']+shift, land=land, water=water,
                          methane=methane(land, water, data['old_water_Tg'], gases),
                          nitrous=nitrous(land, water, gases)))
    return cases


def annual(row):
    def select(case):
        a = case['methane']['cases']
        return dict(offset=case['offset_C'], surface_C=case['surface_C'], margin_Tg=case['methane']['margin_Tg'],
                    methane_Tg=a['temperature']['net_sources_Tg'],
                    dry_moist_margin_Tg=a['half_activity']['ceilings'][1]['margin_Tg'],
                    k_Tg_ppm=a['temperature']['uptake_Tg_ppm'],
                    nitrous_Tg_N=case['nitrous']['cases']['temperature']['total'])
    return [select(case) for case in row]


def build():
    data, gases, nutrients = verify()
    rows = data['years']
    assert [r['year'] for r in rows] == list(range(20, 30))
    assert gases['held']['methane_ppm'] == LEVELS[0] and gases['held']['n2o_ppm'] == .1
    decadal = compare(average(rows), data, gases, nutrients)
    yearly = {str(r['year']): annual(compare(r, data, gases, nutrients)) for r in rows}
    return dict(schema='terluna.research.climate-emissions/1', producer={'budget.py': digest(Path(__file__))},
                inputs={str(p.relative_to(ROOT)): sha for p, sha in PINS.items()},
                evidence='Sensitivity study on archived coupled years 20–29. Biology and wetland area are scenarios. '
                         'Warming offsets keep water supply, circulation, food production and weather fixed.',
                reading_rule='Fluxes are million tonnes per Earth year. Methane uses CH4 mass. '
                             'Nitrous oxide uses nitrogen mass. Pairs are low and high source cases. '
                             'A negative margin needs active removal. A ceiling never supplies gas.',
                old=dict(aggregate_methane_Tg=[a['sources_tg_yr']['total'] for a in gases['methane']['central']],
                         planned_methane_Tg=read(HERE.parent/'lake_methane/results/lake_methane.json')[
                             'air']['lakes_and_seas']['traits']['oligotrophic']['central']['lakes_uncut']['sources_tg_yr'],
                         n2o_Tg_N=[gases['n2o'][k]['sources_tg_n_yr']['total'] for k in ('low', 'high')]),
                decadal=decadal, annual=yearly)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable numerical checks')
    data = build()
    (HERE/'emission_budget.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    for c in data['decadal']:
        print(c['surface_C'], c['methane']['cases']['temperature']['net_sources_Tg'],
              c['nitrous']['cases']['temperature']['total'])
