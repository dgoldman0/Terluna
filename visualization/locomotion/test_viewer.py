"""Compare projected data and time coordinates against the motion lab files."""
from pathlib import Path
import json
import numpy as np
import pytest

from humanities.dance.motion_io import body_spec, load_motion
from visualization.locomotion.build import DOMAIN, HERE, RUN, sha, track


def test_viewer_uses_reported_motion_keys():
    import csv
    with (DOMAIN/"results.csv").open() as f:
        examples = [r["motion"] for r in csv.DictReader(f) if r["motion"]]
    assert len(examples) == len(set(examples)) >= 16
    template = (HERE/"viewer.html").read_text()
    assert all(name in template for name in examples)
    assert template.count("/*STRIDES*/null") == 1


def test_motion_roundtrip():
    src = json.loads((DOMAIN/"results.json").read_text())
    if not (RUN/"strides.html").exists():
        pytest.skip("Local motion files and viewer have not been built")
    html = (RUN/"strides.html").read_text()
    assert sha(HERE/"viewer.html") in html and src["csv_sha256"] in html
    for name in ("rolling_1.42", "lope_1.42", "shuffle", "game_4.5"):
        path = RUN/(name+".npz")
        m = load_motion(path)
        t = track(path, body_spec(), src["model_sha256"])
        assert t["sha256"] in html
        assert len(t["forces"][0])/float(m["fps"]) == pytest.approx(m["meta"]["stride_period_s"])
        p = m["com"][:, [1, 0, 2]] if name == "shuffle" else m["com"]
        np.testing.assert_allclose(t["points"]["com"], p, atol=5.1e-6)
        assert np.array(t["forces"]).sum(axis=0).mean() == pytest.approx(1., abs=1.e-5)
        assert np.ptp(np.array(t["points"]["com"])[:, 2])*100 == pytest.approx(m["meta"]["vertical_cm"], abs=.0011)
