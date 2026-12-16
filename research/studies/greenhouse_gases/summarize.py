"""Rebuild the greenhouse and removal comparisons from verified numerical records."""
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STUDIES = HERE.parent
OLD = ROOT/'atmosphere/radiative_convective/results/reduced_gases.json'
LEDGER = STUDIES/'domain_synthesis/results/ledgers.json'
WATERS = STUDIES/'lake_methane/results/lake_methane.json'
PARENT = STUDIES/'initial_cover/paired_sources.json'
PAST = STUDIES/'mediterranean/coupled_seasons.json'
ANCHORS = {
    PAST: '2e8164e708babdff3c74336e34bcf54aca0cde1efa2f65bc577831e42f36676b',
    OLD: 'db883e4fa1cbac6d26526af5a979c30ce49e73af26c1b8c5ea39334ce61e3167',
    LEDGER: 'bec6ff018a55b3d887a06be8cf1ff3ab87fd2d8ea6e36f4e5ae60b025aef7111',
    WATERS: '585fbca47a0d1807915fca9f8c6494e537a2587cf9db17ff41b61fac892d9585',
    PARENT: '3eaaa60d066788039956f94ef4bb660385964be0344404fd8d23a11a713d03fd',
}
HELD = (1.8663, .1)  # Spectral grid value, rounded to 1.87 in the methane ledger.
LIMITS = (1.87, 2.16, 2.78, 2.9, 3.4)


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def validate(record, schema, parent):
    if record['schema'] != schema:
        raise ValueError('Unexpected gas product')
    identity = record['sources']
    if identity['raw'] != parent['raw'] or identity['start_K'] != parent['global_K']:
        raise ValueError('Wrong climate state')
    for name, expected in identity['files'].items():
        if sha(ROOT/name) != expected:
            raise ValueError(f'Source changed: {name}')
    spectra = {f['name']: f['sha256'] for m in ('inputs.json', 'inputs_added.json')
               for f in json.loads((OLD.parents[1]/m).read_bytes())['files']}
    if identity['spectra'] != spectra:
        raise ValueError('Spectral inputs differ from the manifests')


def estimate(clear, ratio, response):
    effect = clear*ratio
    return dict(clear_W_m2=clear, scaled_W_m2=effect,
                equivalent_K=sorted(effect/r for r in response))


def radiation(cases, ratios, response):
    """Compare every mix at the same temperature. Account for overlap before scaling."""
    index = {(c['ch4_ppm'], c['n2o_ppm']): c for c in cases}
    assert len(index) == len(cases)
    bare = index[0., 0.]
    held = index[HELD]
    pair_scale = (ratios['CH4']+ratios['N2O'])/2
    rows = []
    for (m, n), case in index.items():
        clear = bare['outgoing']-case['outgoing']
        ratio = pair_scale if m and n else (ratios['CH4'] if m else ratios['N2O'])
        row = dict(ch4_ppm=m, n2o_ppm=n, **estimate(clear, ratio, response),
                   extra_surface_down_W_m2=case['surface_down']-bare['surface_down'])
        if 'tropopause_down' in case:
            row['tropopause_W_m2'] = case['tropopause_down']-bare['tropopause_down']
        if n == HELD[1] and m:
            delta = held['outgoing']-case['outgoing']
            row['vs_held'] = estimate(delta, pair_scale, response)
            row['vs_held_methane_scale'] = estimate(delta, ratios['CH4'], response)
        if m and n and (m, 0.) in index and (0., n) in index:
            row['overlap_W_m2'] = (bare['outgoing']-index[m, 0.]['outgoing']
                                   + bare['outgoing']-index[0., n]['outgoing']-clear)
        rows.append(row)
    return rows


def balance(thermal, sun, ratios, response):
    """Separate the imposed gas effect from the background response to temperature."""
    rows = []
    for ir, sw in zip(thermal['profiles'], sun['profiles'], strict=True):
        assert ir['surface_K'] == sw['surface_K'] and sw['offset_K'] == ir['offset_K']
        offset = ir['offset_K']
        s, scale = sw['unscaled'], sw['scale']
        assert abs(scale*s['incident']*4-sun['full_light_W_m2']) < 1.e-8
        absorbed = scale*s['absorbed']
        outgoing = ir['cases'][0]['outgoing']
        loss = outgoing-absorbed
        if offset == 0:
            base_loss = loss
        rates = radiation(ir['cases'], ratios, response)
        for gas in rates:
            gas['net_clear_gain_vs_start_W_m2'] = gas['clear_W_m2'] - (loss-base_loss)
            gas['scaled_balance_vs_start_W_m2'] = sorted(
                gas['scaled_W_m2']-r*offset for r in response)
        rows.append(dict(surface_K=ir['surface_K'], offset_K=offset, water_kg_m2=sw['water_kg_m2'],
                         absorbed_solar_W_m2=absorbed, outgoing_without_pair_W_m2=outgoing,
                         extra_clear_loss_without_pair_W_m2=loss-base_loss,
                         clear_response_W_m2_K=(loss-base_loss)/offset if offset else None, cases=rates))
    assert [r['offset_K'] for r in rows] == [0., 2., 3.]
    return rows


def evolve(initial, source, soil, inventory, years):
    """Concentration with a constant source and a first-order soil sink. No active removal."""
    return initial + (source/soil-initial)*(-math.expm1(-years*soil/inventory))


def removal(sources, soil, inventory):
    """A concentration ceiling only removes excess. It never adds methane."""
    return dict(source_Tg_y=sources, equilibrium_ppm=[s/soil for s in sources],
                after_100y_from_held_ppm=[evolve(LIMITS[0], s, soil, inventory, 100.) for s in sources],
                limits=[dict(ppm=cap, soil_capacity_Tg_y=cap*soil,
                             atmospheric_removal_Tg_y=[max(0., s-cap*soil) for s in sources],
                             steady_ppm=[min(cap, s/soil) for s in sources]) for cap in LIMITS])


def management(gases, waters):
    held = gases['held']
    m = gases['methane']
    assert held['methane_ppm'] == LIMITS[0] and held['n2o_ppm'] == HELD[1]
    assert round(HELD[0], 2) == LIMITS[0]
    soil = m['central'][0]['soil_sink_tg_yr_per_ppm']
    inventory = m['tg_per_ppm']
    original = held['methane_by_source_cut']['0.9']
    sources = original['sources_left_tg_yr']
    raw = [item['sources_tg_yr']['total'] for item in m['central']]
    scenarios = {'aggregate': sources, 'half_cut': held['methane_by_source_cut']['0.5']['sources_left_tg_yr']}
    for label, branch, kind, case in [
            ('nutrient_poor', 'lakes_and_seas', 'oligotrophic', 'central'),
            ('high_floor_share', 'lakes_and_seas_share', 'oligotrophic', 'high'),
            ('alternate_mixing', 'lakes_and_seas_shih', 'oligotrophic', 'central'),
            ('moderate_nutrients', 'lakes_and_seas', 'mesotrophic', 'central')]:
        study = waters['air'][branch]
        assert study['soil_sink_tg_yr_per_ppm'] == soil and study['held_ppm'] == LIMITS[0]
        scenarios[label] = study['traits'][kind][case]['lakes_uncut']['sources_tg_yr']
    # Vary the uptake independently, without also changing emissions.
    sensitivity = {}
    for key in ('high', 'low'):
        k = m[key]['soil_sink_tg_yr_per_ppm']
        sensitivity[str(k)] = removal(sources, k, inventory)
    return dict(soil_Tg_y_ppm=soil, stock_Tg_ppm=inventory, relaxation_y=inventory/soil,
                years_for_90pct=math.log(10)*inventory/soil, water_study_K=waters['setting']['ground_k'],
                n2o_95pct_cut=held['n2o_by_source_cut']['0.95'],
                scenarios={k: removal(v, soil, inventory) for k, v in scenarios.items()},
                min_source_cuts_pct=[dict(ppm=cap, cuts=[100*max(0., 1-cap*soil/s) for s in raw])
                                     for cap in LIMITS],
                other_soil_rates=sensitivity)


def fit(history, first, last):
    """Slope of global annual net gain versus temperature during adjustment, not a forced response."""
    rows = history[first-1:last]
    assert len(rows) == last-first+1 and len(rows) >= 2
    t, n = zip(*rows)
    mean_t, mean_n = sum(t)/len(t), sum(n)/len(n)
    ss = sum((x-mean_t)**2 for x in t)
    slope = -sum((x-mean_t)*(y-mean_n) for x, y in rows)/ss
    sse = sum((y-mean_n+slope*(x-mean_t))**2 for x, y in rows)
    return dict(first=first, last=last, span_K=max(t)-min(t), loss_W_m2_K=slope,
                r_squared=1-sse/sum((y-mean_n)**2 for y in n))


def adjustment(climate, parent, profiles, measured):
    """Vary the response assumption, keeping the gas calculation unchanged."""
    def history(name):
        rows = climate['cases'][name]['years']
        assert [x['year'] for x in rows] == list(range(61, 81))
        assert all(a['end'] == b['start'] for a, b in zip(rows, rows[1:]))
        return [(x['global_surface_K'], x['net_W_m2']) for x in rows]

    natural = parent['cases']['natural']
    assert [x['year'] for x in natural] == list(range(80, 90))
    assert all(a['end'] == b['start'] and a['ocean_at_end'] == b['ocean_at_start']
               for a, b in zip(natural, natural[1:]))
    for field in ('start', 'raw', 'end', 'series', 'salt'):
        assert climate['cases']['ascent']['years'][-1][field] == natural[0][field]
    ascent = history('ascent')
    assert ascent[-1] == (natural[0]['global_K'], natural[0]['net_W_m2'])
    ascent.extend((r['global_K'], r['net_W_m2']) for r in natural[1:])
    windows = [fit(ascent, start, end) for start, end in
               ((1, 20), (1, 29), (6, 29), (10, 29), (15, 29), (20, 29))]
    recent = next(w for w in windows if w['first'] == 10)['loss_W_m2_K']
    for series in [r['cases'] for r in profiles]+list(measured.values()):
        for row in series:
            row['recent_rate_K'] = row['scaled_W_m2']/recent
            if 'vs_held' in row:
                row['vs_held']['recent_rate_K'] = row['vs_held']['scaled_W_m2']/recent
    baseline = ascent[-1][1]/recent
    return dict(windows=windows, reference_clouds=fit(history('reference'), 1, 20),
                recent_W_m2_K=recent, year_29_net_W_m2=ascent[-1][1],
                extra_for_2K_W_m2=2*recent, extra_for_3K_W_m2=3*recent,
                remaining_if_rate_constant_K=baseline,
                interpretation='Sensitivity to the observed adjustment rate over coupled years 10–29. '
                               'This includes ocean adjustment and weather. It is not a measurement '
                               'of the equilibrium response to methane or a projection of temperature.')


def build():
    for path, expected in ANCHORS.items():
        if sha(path) != expected:
            raise ValueError(f'Parent changed: {path.name}')
    previous, ledger, waters, climate = [json.loads(p.read_bytes()) for p in (OLD, LEDGER, WATERS, PARENT)]
    paths = [HERE/name for name in ('gas_columns.json', 'annual.json', 'sunlight.json')]
    thermal, annual, sun = [json.loads(p.read_bytes()) for p in paths]
    parent = climate['cases']['natural'][-1]
    for item, schema in zip((thermal, annual, sun),
                            ('trace-gas-columns', 'annual-gas-check', 'annual-sunlight')):
        validate(item, f'terluna.research.{schema}/1', parent)
    assert annual['inputs']['planet_namelist'] == sun['planet_sha256']
    assert thermal['control']['max_error_W_m2'] < 1.e-5 and sun['control']['error_W_m2'] < 1.e-5
    ratios = {k: v['ratio'] for k, v in previous['ar6_check'].items()}
    response = previous['responses']['heat_block_w_m2_k']
    profiles = balance(thermal, sun, ratios, response)
    measured = {k: radiation(annual[k]['cases'], ratios, response) for k in ('power', 'even')}
    audit = adjustment(json.loads(PAST.read_bytes()), climate, profiles, measured)
    return dict(schema='terluna.research.greenhouse-gases/1',
                producer={'summarize.py': sha(Path(__file__))},
                inputs={str(p.relative_to(ROOT)): sha(p) for p in [*ANCHORS, *paths]},
                evidence='Instantaneous longwave forcing and background clear-sky response. '
                         'Earth scaling, temperature responses and methane sources are assumptions.',
                reading_rule='Positive forcing reduces outgoing infrared. Temperature equivalents '
                             'use two assumed response slopes. Emissions are alternative scenarios. '
                             'Annual removals are steady fluxes to hold a ceiling, not drawdown rates.',
                design_ppm=list(HELD), response_W_m2_K=response, earth_factors=ratios,
                old_295K=previous['moon_at_design']['both']['1.8663+0.1'],
                profiles=profiles, measured=measured, adjustment=audit,
                methane=management(ledger['gases'], waters))


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    (HERE/'greenhouse_gases.json').write_text(json.dumps(build(), indent=2, allow_nan=False)+'\n')
