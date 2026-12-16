"""Controls for the cover perturbations and the paired temperature comparisons."""
import struct

import numpy as np
import pytest

from research.studies.initial_cover import experiment as exp, run


def grid():
    basin = np.zeros((32, 64), dtype=int)
    basin[0, np.r_[0:5, 58:64]] = 112
    basin[1, [4, 60, 61]] = 125
    return basin


def test_adjacency():
    lake, shore = exp.masks(grid())
    assert lake.sum() == 11
    # No diagonal corner contacts, double-counted neighbours or wrap across a pole.
    assert np.flatnonzero(shore).tolist() == [5, 57, 64, 65, 66, 67, 122, 123, 126, 127]
    b = np.zeros((32, 64), int)
    b[0, 0] = 112
    assert np.flatnonzero(exp.masks(b)[1]).tolist() == [1, 63, 64]


def synthetic():
    lake, shore = exp.masks(grid())
    keys = ('ysst xts dt dts xicec xicecc xiced xsnow dicec diced dtsl dforest dwatc dwmax '
            'dz0 drhs dalb dsalb1 dsalb2 dsnowt dsnowz untouched').split()
    fields = {key: np.full(lake.shape, .123, dtype='<f8') for key in keys}
    fields['ysst'][lake] = 273.15
    fields['xicec'][0, 0] = 0
    fields['xts'][0, 0] = 273.15
    fields['dtsl'][shore] = 267.
    fields['dforest'][shore] = .5
    fields['dsnowz'][shore] = 0
    for key in ('dalb', 'dsalb1', 'dsalb2'):
        fields[key][shore] = .2
    raw = b''.join(key.ljust(16).encode()+struct.pack('<ii', 16, 16384)+v.tobytes()+struct.pack('<i', 16384)
                   for key, v in fields.items())
    return raw, fields


def test_restart_targets_only_selected_cells():
    source, fields = synthetic()
    lake, shore = exp.masks(grid())
    assert exp.initial(source, grid(), 'natural') == source
    for case in exp.CASES:
        raw = exp.initial(source, grid(), case)
        for name, saved in fields.items():
            np.testing.assert_array_equal(exp.field(raw, name)[~(lake | shore)], saved[~(lake | shore)])
        for name in ('ysst', 'dtsl', 'dwatc', 'untouched'):
            np.testing.assert_array_equal(exp.field(raw, name), fields[name])
        removed = case in ('bare', 'snow', 'deep')
        for key in ('xicec', 'xicecc', 'xiced', 'dicec', 'diced', 'xsnow'):
            np.testing.assert_array_equal(exp.field(raw, key)[lake], 0. if removed else fields[key][lake])
        if removed:
            np.testing.assert_array_equal(exp.field(raw, 'dt')[lake], fields['ysst'][lake])
        depth = exp.SNOW_M if case in ('deep', 'ice_deep') else 0
        np.testing.assert_array_equal(exp.field(raw, 'dsnowz')[shore], depth)
    with pytest.raises(ValueError):
        exp.initial(source, grid(), 'invalid')
    with pytest.raises(ValueError):
        exp.field(source[:-5], 'untouched')


def test_averaging_and_contrast_sign():
    assert run.mean(np.array([1., 5.]), [3., 1.]) == 2.
    base = {key: np.full(120, 5.) for key in run.TEMPERATURES}
    covered = {key: np.repeat(np.arange(12.), 10) for key in base}
    result = run.contrast(covered, base)
    assert result['first_cycle']['region_air_C'] == 5
    assert result['last_three']['region_air_C'] == -5
    assert result['year']['region_air_C'] == -.5
    assert result['cycles']['liquid_C'][-1] == -6


def test_local_snow_history():
    field = np.full((120, 3), .01)
    field[3, 1] = 0
    fields = dict(snow=field, initial_snow_m=np.ones(2)*.03, final_snow_m=np.ones(2)*.01)
    result = run.snow_history(fields, np.array([True, True, False]), np.array([3, 1]))
    assert result['fourth_interval_mm'] == 7.5
    assert result['first_interval_below_1mm'] == [None, 4]
    assert result['first_snow_free_interval'] is None
    assert result['all_year_1mm_cells'] == 1
    assert result['all_year_1mm_pct'] == 75.
    fields['final_snow_m'][0] = 0
    assert run.snow_history(fields, [0, 1], [1, 2])['all_year_1mm_cells'] == 0


def test_matched_restarts_and_replay():
    record = exp.read(run.HERE/'cover_inputs.json')
    meta = exp.read(run.HERE.parent/'mediterranean/coupled_seasons.json')
    previous, target = meta['cases']['ascent']['years'][-2:]
    cases = record['cases']
    assert set(cases) == set(exp.CASES)
    assert len({d['start'] for d in cases.values()}) == len(cases)
    assert cases['natural']['start'] == previous['end']
    for key in ('start', 'end', 'raw', 'weather', 'series'):
        assert target[key] == cases['natural'][key]
    for row in cases.values():
        assert row['ocean_at_start'] == cases['natural']['ocean_at_start']
        assert abs(row['heat_error_W_m2']) < .15
        assert row['water_error_m_s'] < 1.e-11
        assert row['relative_salt_error'] < 1.e-7


def test_regional_data_and_full_rebuild():
    result = run.build()
    assert result == exp.read(run.HERE/'initial_cover.json')
    assert result['original_coupled_start'] == pytest.approx(dict(global_surface_C=11.523971,
        max_ice_m=0., land_snow_pct=3.329944, shore_snow_mm=1.835433), abs=1.e-6)
    cases = result['cases']
    assert [round(result[k]) for k in ('lake_km2', 'shore_km2')] == [22879, 42743]
    for name, case in cases.items():
        start = case['start']
        assert case['snow']['first_snow_free_interval'] == {'deep': 53, 'ice_deep': 44}.get(name, 4)
        assert start['shore_surface_C'] == cases['natural']['start']['shore_surface_C']
        if name in ('bare', 'snow', 'deep'):
            assert start['ice_m'] == 0 and start['lake_surface_C'] == 0
        else:
            assert start['ice_m'] == pytest.approx(1.299182, abs=1.e-6)
        if name in ('bare', 'ice'):
            assert start['shore_snow_mm'] == 0
        elif name in ('deep', 'ice_deep'):
            assert start['shore_snow_mm'] == 50
        else:
            assert start['shore_snow_mm'] == pytest.approx(2.201262, abs=1.e-6)
    assert result['shore_cell_ids'] == [5, 57, 64, 65, 66, 67, 122, 123, 126, 127]
    share = result['poleward_shore_pct']/100
    for case in cases.values():
        values = case['annual']
        for field in ('snow_mm', 'surface_C'):
            combined = values['poleward_'+field]*share + values['equatorward_'+field]*(1-share)
            assert combined == pytest.approx(values['snow_mm' if field == 'snow_mm' else 'shore_surface_C'],
                                             abs=1.2e-6)
    for a, b in run.PAIRS:
        comp = result['cooling'][a+'_vs_'+b]
        for key in run.TEMPERATURES:
            assert np.mean(comp['cycles'][key]) == pytest.approx(comp['year'][key], abs=1.1e-6)
            expected = cases[b]['annual'][key] - cases[a]['annual'][key]
            assert comp['year'][key] == pytest.approx(expected, abs=1.1e-6)
