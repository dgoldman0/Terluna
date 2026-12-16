"""Check the values that reach the standalone water viewer."""
import json
import shutil

import pytest

from visualization.locomotion.water import DOMAIN, PAGE, collect, render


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
