"""Rebuild the matched lake-ice study from the compact regional record."""
import json
from pathlib import Path

import numpy as np

from research.studies.initial_cover.experiment import MANIFEST, check, digest, masks, read
from research.studies.initial_cover.run import rounded

HERE = Path(__file__).resolve().parent
CASES = ('natural', 'snow')
SCALE = .10  # operational stopping scale in metres, see persistence_plan.md
MELT = 920.*328000./(17160*1800)  # W per square metre for one metre lost per output year
TEMPERATURES = ('lake_C', 'shore_C', 'region_C', 'lake_air_C', 'shore_air_C',
                'region_air_C', 'distant_C', 'liquid_C')


def reading(fields, row, cells, focus):
    """Recover the annual means, native ice extrema and the two boundary fluxes."""
    def avg(k):
        return fields[k].mean(dtype=float)

    for key in (*TEMPERATURES, 'ice_m', 'covered_pct', 'snow_mm'):
        assert fields[key].shape == (120,)
    for key in ('start_m', 'end_m', 'min_m', 'max_m', 'gain_m', 'loss_m', 'ice_melt'):
        assert fields[key].shape == cells.shape
    assert all(np.isfinite(v).all() for v in fields.values())
    assert np.all((fields['covered_pct'] >= 0) & (fields['covered_pct'] <= 100.000001))
    assert np.all(fields['min_m'] >= 0)
    for key in ('start_m', 'end_m'):
        assert np.all(fields[key] >= fields['min_m']) and np.all(fields[key] <= fields['max_m'])
    delta = fields['end_m'] - fields['start_m']
    np.testing.assert_allclose(delta, fields['gain_m']-fields['loss_m'], rtol=0, atol=1.e-9)
    np.testing.assert_allclose(-delta*MELT, fields['ice_melt'], rtol=0, atol=1.e-6)
    residual = (fields['ice_air'] + fields['ice_water'] - fields['ice_melt']
                - fields['ice_skin'] - fields['ice_snow'])
    assert max(abs(residual)) < 1.e-6
    lake_surface_heat = sum(avg('lake_'+k) for k in ('sw_surface', 'lw_surface', 'sensible', 'latent'))
    assert abs(lake_surface_heat-avg('ice_air')) < 1.e-4
    x = {k: avg(k) for k in (*TEMPERATURES, 'start_m', 'end_m', 'gain_m', 'loss_m', 'lower_m',
                            'upper_m', 'ice_m', 'covered_pct', 'snow_mm')}
    free = np.flatnonzero(fields['ice_m'] == 0)
    x.update(ice_free_intervals=len(free),
             first_ice_free_interval=int(free[0]+1) if len(free) else None,
             snow_free_intervals=int(np.count_nonzero(fields['snow_mm'] == 0)),
             peak_snow_mm=fields['snow_mm'].max(),
             retained=cells[fields['min_m'] > 0].tolist(),
             end_by_cell_m=fields['end_m'].tolist(), change_m=delta.mean(),
             air_loss_W_m2=-avg('ice_air'), water_input_W_m2=avg('ice_water'),
             skin_W_m2=avg('ice_skin'), snow_melt_W_m2=avg('ice_snow'),
             melt_W_m2=avg('ice_melt'), max_error_W_m2=np.max(np.abs(residual)),
             global_C=row['global_K']-273.15, deep_W_m2=row['deep_W_m2'],
             global_net_W_m2=row['net_W_m2'], water_storage_W_m2=row['storage_W_m2'])
    x['original_thickest_cell'] = dict(cell=int(cells[focus]), **{
        key: fields[key][focus] for key in ('start_m', 'end_m', 'min_m', 'ice_air', 'ice_water',
                                            'ice_melt', 'ice_snow', 'ice_skin')})
    for place in ('lake', 'region'):
        def get(k):
            return avg(place+'_'+k)
        x[place+'_W_m2'] = dict(
            incoming=get('sw_top')+get('reflected'), reflected=get('reflected'),
            sunlight_in_air=get('sw_top')-get('sw_surface'), sunlight_at_surface=get('sw_surface'),
            infrared_out=-get('lw_top'), net_to_space=-get('sw_top')-get('lw_top'),
            surface_heat=get('sw_surface')+get('lw_surface')+get('sensible')+get('latent'))
    return x


def contrast(a, b):
    """First case minus second for thickness and energy, positive for cooling in Celsius."""
    result = dict(gap_m=a['end_m']-b['end_m'], mean_gap_m=a['ice_m']-b['ice_m'],
                  start_gap_m=a['start_m']-b['start_m'], same_cells=a['retained'] == b['retained'],
                  cooling={k: b[k]-a[k] for k in TEMPERATURES},
                  extra_melt_W_m2=a['melt_W_m2']-b['melt_W_m2'])
    for key in ('lake_W_m2', 'region_W_m2'):
        result[key] = {k: v-b[key][k] for k, v in a[key].items()}
    return result


def close(pair):
    return pair['same_cells'] and abs(pair['gap_m']) < SCALE and abs(pair['mean_gap_m']) < SCALE


def first_agreement(years):
    for left, right in zip(years, years[1:]):
        if (right['year'] == left['year']+1 and close(left['difference'])
                and close(right['difference'])):
            return right['year']
    return None


def period(years):
    """Averages and net changes over contiguous, equal-length output years."""
    differences = [x['difference'] for x in years]
    initial = differences[0]['start_gap_m']
    ending = differences[-1]['gap_m']
    a, b = ({k: np.mean([x[name][k] for x in years])
             for k in ('water_input_W_m2', 'air_loss_W_m2', 'melt_W_m2')} for name in CASES)
    change = {case: years[-1][case]['end_m']-years[0][case]['start_m'] for case in CASES}
    result = dict(first=years[0]['year'], last=years[-1]['year'], start_gap_m=initial, end_gap_m=ending,
                  gap_reduction_m=initial-ending, thickness_change_m=change,
                  extra_water_input_W_m2=a['water_input_W_m2']-b['water_input_W_m2'],
                  reduced_loss_to_air_W_m2=b['air_loss_W_m2']-a['air_loss_W_m2'],
                  extra_melt_W_m2=a['melt_W_m2']-b['melt_W_m2'],
                  cooler_air_years=sum(int(d['cooling']['region_air_C'] > 0) for d in differences),
                  greater_net_escape_years=sum(int(d['region_W_m2']['net_to_space'] > 0) for d in differences))
    for key in ('cooling', 'lake_W_m2', 'region_W_m2'):
        result[key] = {k: np.mean([d[key][k] for d in differences]) for k in differences[0][key]}
    return result


def verify_chain(meta, original):
    rows = meta['cases']
    assert set(rows) == {'bare', 'ice_deep', *CASES}
    assert len(rows['natural']) == len(rows['snow']) >= 1
    for case, series in rows.items():
        if case not in CASES:
            assert len(series) == 1
        for key in original['cases'][case].keys() & series[0].keys():
            assert series[0][key] == original['cases'][case][key], key
        for index, row in enumerate(series):
            assert row['year'] == index+80
            if index:
                assert row['start'] == series[index-1]['end']
                assert row['ocean_at_start'] == series[index-1]['ocean_at_end']
            assert abs(row['heat_error_W_m2']) < .15 and row['water_error_m_s'] < 1.e-11
            assert row['relative_salt_error'] < 1.e-7


def climate_window(series):
    """Apply the twenty-year comparison to the uninterrupted natural case only."""
    parent = read(check(HERE.parent/'mediterranean/coupled_seasons.json', MANIFEST))
    prior = parent['cases']['ascent']['years']
    fields = ('global_K', 'net_W_m2', 'storage_W_m2', 'deep_W_m2')
    parent_fields = ('global_surface_K', 'net_W_m2', 'water_storage_W_m2', 'deep_storage_W_m2')
    assert [row['year'] for row in prior] == list(range(61, 81))
    for key in ('start', 'end', 'raw', 'series', 'weather', 'salt'):
        assert prior[-1][key] == series[0][key]
    data = np.array([[row[k] for k in parent_fields] for row in prior])
    later = np.array([[row[k] for k in fields] for row in series])
    np.testing.assert_array_equal(data[-1], later[0])
    block = np.vstack([data[:-1], later])[-20:]
    t, q = np.polyfit(np.arange(20), block[:, :2], 1)[0]
    water, deep = block[:, 2:].mean(axis=0)
    last = series[-1]['year']-60
    return dict(first=last-19, last=last, parent_sha256=MANIFEST, surface_C_per_year=t,
                net_W_m2_per_year=q, mean_water_W_m2=water, mean_deep_W_m2=deep,
                passed=bool(abs(t) <= .005 and abs(q) <= .02 and abs(water) <= 1 and abs(deep) <= 1))


def build(folder=HERE):
    source = folder/'paired_sources.json'
    info = read(source)
    if info['schema'] != 'terluna.research.paired-cover-fields/1':
        raise ValueError('Unexpected continuation data')
    for path, sha in info['producer'].items():
        check(HERE/path, sha)
    original = read(check(HERE/'cover_inputs.json', info['parent']))
    verify_chain(info, original)
    with np.load(check(HERE/'regional.npz', original['sha256'])) as prior:
        cells = np.flatnonzero(masks(prior['basin'])[0])
        starts = {k: prior[k+'_ice_m'][[0, -1]] for k in info['cases']}
    focus = int(np.argmax(starts["natural"][0]))
    years = []
    with np.load(check(folder/'paired_fields.npz', info['sha256'])) as data:
        keys = [k.removeprefix('natural_80_') for k in data.files if k.startswith('natural_80_')]
        previous = {}
        for index in range(len(info['cases']['natural'])):
            items = {}
            for name in (info['cases'] if not index else CASES):
                row = info['cases'][name][index]
                fields = {k: data[f'{name}_{index+80}_{k}'] for k in keys}
                if index == 0:
                    np.testing.assert_array_equal([fields['start_m'], fields['end_m']], starts[name])
                else:
                    np.testing.assert_array_equal(fields['start_m'], previous[name])
                previous[name] = fields['end_m']
                items[name] = reading(fields, row, cells, focus)
            a, b = (items[k] for k in CASES)
            years.append(dict(year=index+20, natural=a, snow=b, difference=contrast(a, b)))
            if not index:
                baseline = {k+'_vs_bare': contrast(items[k], items['bare']) for k in ('natural', 'ice_deep')}
    return rounded(dict(schema='terluna.research.ice-persistence/1',
        producer={'persistence.py': digest(HERE/'persistence.py'), 'run.py': digest(HERE/'run.py'),
                  'experiment.py': digest(HERE/'experiment.py')},
        sources_sha256=digest(source), fields_sha256=info['sha256'],
        evidence='Two continuations under identical forcing, one weather history each. Ocean adjusting.',
        reading_rule='Natural begins with lake ice. Snow begins with open water and identical shore snow. '
                     'The ice and energy differences are first minus second. Positive cooling is colder '
                     'with ice. Ice thickness includes all lake cells. The year 20 bare comparisons also '
                     'change starting shore snow. Water input and loss to air are positive. In the cell '
                     'records ice_air and ice_water are positive into the surface, in W/m2. '
                     'Ice-free and snow-free counts use complete 71.5 h intervals, indexed 1 to 120.',
        lake_cells=cells.tolist(), scale_m=SCALE, first_agreement=first_agreement(years),
        year_20_controls=baseline, whole_record=period(years),
        natural_climate_window=climate_window(info['cases']['natural']),
        continuation=period(years[1:]) if len(years) > 1 else None, years=years))


if __name__ == '__main__':
    (HERE/'persistence.json').write_text(json.dumps(build(), indent=2, allow_nan=False)+'\n')
