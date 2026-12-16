"""Checks for the archived comparison of eel and sturgeon waters."""
import json
from pathlib import Path

import numpy as np
import pytest

from research.studies.food_systems import fish_temperatures as fish


def test_weighted_intervals_and_inclusive_limits():
    data = np.array([[12., 17.], [20., 19.]])
    assert fish.summary(data, [1, 3]) == dict(
        cells=2, mean_C=17.5, min_C=12., max_C=20., pct_12_to_17_C=50., pct_at_least_20_C=12.5)
    with pytest.raises(ValueError):
        fish.summary(np.array([[np.nan]]), [1])


def test_coast_counts_shared_water_once_and_wraps_only_longitude():
    basin = np.array([[0, 125, 0, 125], [125, 0, 0, 0], [143, 0, 0, 0]])
    np.testing.assert_array_equal(np.flatnonzero(fish.neighbours(basin, [0, 2])), [1, 3, 4])


def test_source_pin(tmp_path):
    src = tmp_path / 'input'
    src.write_text('original')
    sha = fish.digest(src)
    assert fish.checked(src, sha) == src
    src.write_text('changed')
    with pytest.raises(ValueError, match='Input changed'):
        fish.checked(src, sha)


def test_saved_comparison():
    here = Path(__file__).parent
    data = json.loads((here / 'results/fish_temperatures.json').read_text())
    assert data['producer'] == {'fish_temperatures.py': fish.digest(Path(fish.__file__)),
                                'coupled_seasons.json': fish.MANIFEST, 'shore_weather.json': fish.SHORES}
    assert len(set(data['shore_water_cells'])) == 9
    for label, mean, share in [('reference', 15.8259, 79.478), ('ascent', 17.2137, 43.9235)]:
        case = data['cases'][label]
        near = case['near_surface']
        assert (near['cells'], near['mean_C'], near['pct_12_to_17_C']) == (241, mean, share)
        assert case['near_surface_final_year']['pct_12_to_17_C'] < share
        assert case['mild_shore_surface']['cells'] == 9
        assert case['near_98_153']['cells'] == 232
        for layer in ('south_623_1003', 'south_1003_1618'):
            assert case[layer]['cells'] == 122 and case[layer]['max_C'] < 8
