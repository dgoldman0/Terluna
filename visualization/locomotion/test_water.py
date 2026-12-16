"""Check the values that reach the standalone water viewer."""
import json
import shutil

import pytest

from visualization.locomotion.water import (DOMAIN, EARTH_PAGE, PAGE, collect, collect_earth,
                                            render, render_earth)


def test_water_viewer_values(tmp_path):
    template = PAGE.read_text()
    left, right = template.split("/*WATER*/null")
    page = render()
    data = json.loads(page[len(left):-len(right)])
    assert data == collect()
    assert data["columns"] == ["t_s", "com_m", "crown_m", "shoulder_m", "feet_m", "speed_m_s", "wet_fraction"]
    for name, series in data["tracks"].items():
        run = data["runs"][name]
        assert series[0][0] == 0.
        assert series[0][4] == pytest.approx(run["initial_feet_m"], abs=1e-7)
        assert all(a[0] < b[0] for a, b in zip(series, series[1:]))
        assert all(0. <= s[-1] <= 1. for s in series)
        peak = max(series, key=lambda a: a[1])
        assert peak[0] == pytest.approx(run["apex_s"], abs=1e-7)
        assert peak[1]-series[0][1] == pytest.approx(run["com_rise_m"], abs=2e-7)
        assert peak[4] == pytest.approx(run["feet_at_apex_m"], abs=1e-7)
    shutil.copyfile(DOMAIN/"water_leaps.json", tmp_path/"water_leaps.json")
    (tmp_path/"trajectories.csv").write_text("bad data")
    with pytest.raises(ValueError, match="hash mismatch"):
        collect(tmp_path)


def test_earth_viewer_preserves_measurements_and_calculated_motion(tmp_path):
    left, right = EARTH_PAGE.read_text().split("/*EARTH*/null")
    data = json.loads(render_earth()[len(left):-len(right)])
    assert data == collect_earth()
    assert data["columns"] == ["t_s", "cap_rise_m", "centre_rise_m", "feet_m",
                               "cap_m_s", "centre_m_s", "feet_m_s", "wet_fraction"]
    product = json.loads((DOMAIN/"earth_trials.json").read_text())
    assert data["series"] == product["series"]
    assert data["keeper"] == product["goalkeeper"]
    assert data["primary"] == product["primary"]
    rows = data["tracks"]["recovery"]
    for field, key in ((1, "cap"), (2, "centre")):
        peak = max(rows, key=lambda r: r[field])
        assert peak[0] == pytest.approx(data["primary"][key+"_peak_s"], abs=.001)
        assert peak[field] == pytest.approx(data["primary"][key+"_rise_m"], abs=.0001)
    shutil.copyfile(DOMAIN/"earth_trials.json", tmp_path/"earth_trials.json")
    (tmp_path/"earth_motion.csv").write_text("incorrect")
    with pytest.raises(ValueError, match="hash mismatch"):
        collect_earth(tmp_path)
