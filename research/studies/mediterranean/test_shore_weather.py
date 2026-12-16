"""Recovery checks for the separate climate and solar clocks."""
import json

import numpy as np
import pytest

from research.studies.mediterranean import run, shore_weather as weather


RESULT = run.HERE / 'shore_weather.json'


def test_fractional_hours_conserve_precipitation_at_wrap():
    phase = np.arange(-17, 39)/10 + .03
    angle = (phase*2*np.pi+np.pi) % (2*np.pi) - np.pi
    t = weather.solar_time(angle)
    noons = np.array([2., 3.])
    pieces = [weather.fractions(t, noons, *weather.PHASES[key])
              for key in ('morning', 'afternoon', 'night')]
    np.testing.assert_allclose([p.sum(1) for p in pieces], [[2.5]*2, [2.5]*2, [5]*2])
    np.testing.assert_allclose(sum(pieces), weather.fractions(t, noons, -.25, .75))
    assert np.max(sum(pieces).sum(0)) <= 1 + 1e-12
    with pytest.raises(ValueError):
        weather.solar_time(np.delete(angle, 10))


def test_calendar_and_areas():
    result = json.loads(RESULT.read_text())
    previous = json.loads((run.HERE / 'mediterranean.json').read_text())
    for name, digest in result['producer'].items():
        if name.endswith(('.json', '.py')):
            assert run.digest(run.HERE / name) == digest
    assert result['producer']['monthly.npz'] == previous['producer']['monthly']
    assert result['shared_land_pct'] == previous['overlap_pct']['all']['mild_drier_summer']
    cells = result['cells']
    assert len(cells) == 6 and all(x['water_ids'] for x in cells.values())
    assert sum(125 in x['water_ids'] for x in cells.values()) == 5
    for case in result['cases'].values():
        assert set(case['sites']) == set(cells)
        assert sum(s['complete_days'] for s in case['sites'].values()) == 1445
        assert min(s['lowest_air_C'] for s in case['sites'].values()) > 0
        for site in case['sites'].values():
            p = {k: v['precipitation_mm'] for k, v in site['phases'].items()}
            for a, b, c in [('morning', 'early_morning', 'late_morning'),
                            ('afternoon', 'early_afternoon', 'late_afternoon'),
                            ('night', 'evening', 'predawn')]:
                assert p[a] == pytest.approx(p[b]+p[c], abs=2e-8)
        stats = case['temperate']
        assert 83 < stats['change_pct'] < 84
        assert 28 < stats['within_300_km']['same_year_pct'] < 29
        assert 16 < stats['beyond_1000_km']['same_year_pct'] < 18
        gap = case['temperate_dry_contrast']
        assert .88 < gap['afternoon_mm']/gap['precipitation_mm'] < .91
        assert .59 < gap['convective_mm']/gap['precipitation_mm'] < .69
        summary = case['shared_shores']
        assert 94 < summary['afternoon_wetter_than_rest_pct'] < 96
        assert summary['annual_mm'] == pytest.approx(summary['warm_half_mm']+summary['cool_half_mm'])


def test_rebuild_shore_weather():
    if not weather.INTERVALS.exists() or not (run.ARCHIVE / 'monthly.npz').exists():
        pytest.skip('The interval and monthly fields are on the Terluna research drive')
    assert weather.calculate() == json.loads(RESULT.read_text())
