"""Check the archived storm identification and the values on the original noon plot."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from climate.crm import cm1_files, cm1_output, cm1_run, ring_analysis

HERE = Path(__file__).resolve().parents[1] / 'illustrations'
ROOT = HERE.parents[2]


def test_storm_record_matches_archive_and_tracked_peak():
    digests = {}
    for line in (HERE / 'archive.sha256').read_text().splitlines():
        digest, name = line.split('  ', 1)
        digests[name] = digest
    record = HERE / 'equatorial-storm-view.json'
    view = json.loads(record.read_text())
    guide = view['composition']
    assert hashlib.sha256(record.read_bytes()).hexdigest() == digests[f'illustrations/{record.name}']
    assert digests['illustrations/' + view['image']] == view['image_sha256']
    assert digests['illustrations/' + guide['guide']] == guide['guide_sha256']
    assert view['image_generation']['structural_reference'] == guide['guide']

    product = ROOT / view['track_product']
    assert hashlib.sha256(product.read_bytes()).hexdigest() == view['track_product_sha256']
    tracks = json.loads(product.read_text())
    peak = tracks['tracks'][view['tracked_storm']]
    hour = (view['snapshot_model_time_s'] - tracks['start_s']) / 3600
    assert hour == pytest.approx(peak['peak_top_km_h'], abs=0.005)
    assert view['storm']['highest_cells_km_above_ground'] == pytest.approx(peak['peak_top_km'], abs=0.005)


def test_noon_profile_from_saved_ring():
    case = ring_analysis.RUNS / 'ring'
    raw = case / 'cm1out_t000439_s.dat'
    if not cm1_files.exists(raw):
        pytest.skip('The original ring snapshot requires the Terluna research drive')
    # Raw digest embedded in noon-cumulus-profile.png.
    assert cm1_files.sha256(raw) == 'ecc25188feb599557e553afaa277b5087856e92f546923ef6d54f4bf65f2579d'
    grid = ring_analysis.case_geometry(case)
    data = ring_analysis.read_snapshot(case, 439)
    column = 721
    elapsed = (439 - 1) * grid['record']['configuration']['output_s']
    day = cm1_run.solar_day_s()
    angle = ring_analysis.hour_angle(grid, elapsed, day)[column]
    assert elapsed / 86400 == 54.75
    assert round(angle * day / 360 / 60) == 56
    assert grid['land'][column] and data['prate'][column] == 0

    # The profile spans three columns on either side and reaches 28 km.
    height = grid['zh'] / 1000
    visible = np.s_[height <= 28, column - 3:column + 4]
    cloudy = (data['qc'] + data['qi']) >= 1e-5
    assert np.count_nonzero(cloudy[visible]) == 5
    assert np.all(data['qi'][visible][cloudy[visible]] == 0)
    base, _, top = np.flatnonzero(cloudy[:, column])
    temperature = cm1_output.temperature({k: data[k][:, column] for k in ('th', 'prs')}) - 273.15
    k = np.flatnonzero((temperature[:-1] >= 0) & (temperature[1:] < 0))[0]
    crossing = np.interp(0, temperature[k:k+2][::-1], height[k:k+2][::-1])
    np.testing.assert_allclose([height[base], height[top], temperature[top], crossing],
                               [13.8, 16.1, 7.7, 25.3], atol=0.05, rtol=0)
