"""Reproducibility and comparison checks for the matched continuations."""
from copy import deepcopy

import numpy as np
import pytest

from research.studies.initial_cover import persistence as p


def sample(year, gap=.03, mean_gap=.06, same=True):
    return dict(year=year, difference=dict(gap_m=gap, mean_gap_m=mean_gap, same_cells=same))


def test_persistence_rule():
    assert p.first_agreement([sample(20)]) is None
    assert p.first_agreement([sample(20), sample(22)]) is None
    for key in (dict(mean_gap=.11), dict(gap=-.11), dict(gap=.1), dict(same=False)):
        record = [sample(20), sample(21, **key), sample(22)]
        assert p.first_agreement(record) is None
        assert p.first_agreement(record+[sample(23, gap=-.01)]) == 23


def test_all_thermal_and_radiative_signs():
    a = dict(start_m=1., end_m=.5, ice_m=.8, retained=[5], melt_W_m2=2.,
             lake_W_m2={'net_to_space': 3.}, region_W_m2={'net_to_space': 1.})
    a.update({k: -2. for k in p.TEMPERATURES})
    b = dict(a, start_m=0., end_m=0., ice_m=.2, retained=[], melt_W_m2=-1.,
             lake_W_m2={'net_to_space': 1.}, region_W_m2={'net_to_space': 2.})
    b.update({k: 0. for k in p.TEMPERATURES})
    pair = p.contrast(a, b)
    assert pair['lake_W_m2']['net_to_space'] == 2
    assert pair['region_W_m2']['net_to_space'] == -1
    assert pair['extra_melt_W_m2'] == 3
    assert pair['cooling']['lake_C'] == 2
    assert pair['gap_m'] == .5 and not pair['same_cells']


def test_identity_across_both_models():
    original = p.read(p.HERE/'cover_inputs.json')
    meta = p.read(p.HERE/'paired_sources.json')
    assert len(meta['cases']['natural']) >= 4
    p.verify_chain(meta, original)
    for name in p.CASES:
        for key in ('start', 'ocean_at_start'):
            changed = deepcopy(meta)
            changed['cases'][name][1][key] = 'wrong parent'
            with pytest.raises(AssertionError):
                p.verify_chain(changed, original)


def test_original_year_reproduced():
    old = p.read(p.HERE/'initial_cover.json')
    redo = p.build()['years'][0]
    for case in p.CASES:
        assert redo[case]['end_m'] == old['cases'][case]['end']['ice_m']
        for key in ('ice_m', 'snow_mm', 'region_air_C', 'liquid_C'):
            assert redo[case][key] == pytest.approx(old['cases'][case]['annual'][key], abs=1.1e-6)
    diff = redo['difference']
    assert diff['gap_m'] == pytest.approx(1.032172, abs=1.e-6)
    assert diff['cooling']['lake_C'] == old['cooling']['natural_vs_snow']['year']['lake_surface_C']


def test_energy_and_thickness_closure():
    rebuilt = p.build()
    assert rebuilt == p.read(p.HERE/'persistence.json')
    for record in rebuilt['years']:
        d = record['difference']
        assert d['extra_melt_W_m2'] == pytest.approx((d['start_gap_m']-d['gap_m'])*p.MELT, abs=1.1e-5)
        for place in ('lake_W_m2', 'region_W_m2'):
            x = d[place]
            assert x['net_to_space'] == pytest.approx(x['reflected']+x['infrared_out']-x['incoming'],
                                                      abs=2.1e-6)
            assert x['incoming'] == pytest.approx(x['reflected']+x['sunlight_in_air']+x['sunlight_at_surface'],
                                                   abs=2.1e-6)
        for name in p.CASES:
            y = record[name]
            spot = y['original_thickest_cell']
            assert spot['cell'] == 4 and spot['end_m'] == y['end_by_cell_m'][4]
            assert spot['ice_air']+spot['ice_water'] == pytest.approx(
                spot['ice_melt']+spot['ice_snow']+spot['ice_skin'], abs=3.e-6)
            assert y['end_m'] == pytest.approx(np.mean(y['end_by_cell_m']), abs=1.e-6)
            assert y['melt_W_m2'] == pytest.approx(y['water_input_W_m2']-y['air_loss_W_m2']
                                                    -y['skin_W_m2']-y['snow_melt_W_m2'], abs=3.e-6)


def test_free_intervals_measure_the_whole_lake_and_shore():
    result = p.build()
    with np.load(p.HERE/'paired_fields.npz') as data:
        for row in result['years']:
            for case in p.CASES:
                record = row[case]
                prefix = f"{case}_{row['year']+60}_"
                ice = data[prefix+'ice_m']
                snow = data[prefix+'snow_mm']
                assert min(ice) >= 0 and min(snow) >= 0
                assert record['ice_free_intervals'] == list(ice).count(0)
                first = next((i for i, value in enumerate(ice, 1) if value == 0), None)
                assert first == record['first_ice_free_interval']
                if first is not None:
                    assert not record['retained'] and record['lower_m'] == 0
                assert record['snow_free_intervals'] == list(snow).count(0)
                assert record['peak_snow_mm'] == pytest.approx(max(snow), abs=1.e-6)


def test_uninterrupted_twenty_year_window():
    series = p.read(p.HERE/'paired_sources.json')['cases']
    with pytest.raises(AssertionError):
        p.climate_window(series['snow'])
    first = p.climate_window(series['natural'][:1])
    assert first['first'] == 1 and first['last'] == 20
    assert round(first['surface_C_per_year'], 3) == .072
    assert round(first['mean_deep_W_m2'], 1) == 17.6
    assert not first['passed']
    last = p.build()['natural_climate_window']
    assert last['last'] == series['natural'][-1]['year']-60
    assert last['last']-last['first'] == 19


def test_whole_period_and_continuation():
    r = p.build()
    for label, rows in [('whole_record', r['years']), ('continuation', r['years'][1:])]:
        v = r[label]
        assert (v['first'], v['last']) == (rows[0]['year'], rows[-1]['year'])
        assert v['gap_reduction_m'] == pytest.approx(v['thickness_change_m']['snow']
                                                     -v['thickness_change_m']['natural'], abs=1.1e-6)
        assert v['extra_melt_W_m2'] == pytest.approx(v['gap_reduction_m']*p.MELT/len(rows), abs=2.5e-6)
        for key in ('region_W_m2', 'lake_W_m2'):
            values = [y['difference'][key]['net_to_space'] for y in rows]
            assert v[key]['net_to_space'] == pytest.approx(np.mean(values), abs=1.1e-6)
