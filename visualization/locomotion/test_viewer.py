"""Compare projected data and time coordinates against the motion lab files."""
import csv
import json
import numpy as np
import pytest

from humanities.dance.motion_io import body_spec, load_motion
from visualization.locomotion.build import DOMAIN, HERE, RUN, sha, track


def test_viewer_uses_reported_motion_keys():
    with (DOMAIN/"results.csv").open() as f:
        examples = [r["motion"] for r in csv.DictReader(f) if r["motion"]]
    assert len(examples) == len(set(examples)) >= 16
    template = (HERE/"viewer.html").read_text()
    assert all(name in template for name in examples)
    assert template.count("/*STRIDES*/null") == 1


def test_motion_roundtrip():
    src = json.loads((DOMAIN/"results.json").read_text())
    if not (RUN/"strides.html").exists() or not (RUN/"rolling_1.42.npz").exists():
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


def test_paired_motion_examples():
    source = DOMAIN/"bouncing"
    with (source/"results.csv").open() as f:
        examples = [r for r in csv.DictReader(f) if r["motion"]]
    names = [r["motion"] for r in examples]
    assert len(set(names)) == len(names) >= 8
    template = (HERE/"viewer.html").read_text()
    assert all(key in template for key in names)
    if not (RUN/"strides.html").exists() or not (RUN/"bouncing/bounce_skip.npz").exists():
        pytest.skip("Build the local examples and page for round-trip tests")
    html = (RUN/"strides.html").read_text()
    src = json.loads((source/"results.json").read_text())
    assert src["csv_sha256"] in html
    for r in examples:
        tr = track(RUN/"bouncing"/(r["motion"]+".npz"), body_spec(), src["model_sha256"])
        assert tr["sha256"] in html
        m = tr["meta"]
        assert m["trial"]["family"] == r["family"]
        force = np.array(tr["forces"])
        assert force.shape == (2, 2*int(r["n"]))
        assert force.sum(axis=0).mean() == pytest.approx(1., abs=1e-6)
        assert force[0].sum()/force.sum() == pytest.approx(m["left_support_share"], abs=1e-6)
        for k in ("left_work_share", "mean_wait_s", "main_flight_s", "short_flight_s", "step_s", "flight_s"):
            assert m[k] == pytest.approx(float(r[k]), abs=1e-9)
        if r["family"] in ("bound", "split", "gallop", "lead", "skip"):
            # Recover the order of landings from the rendered curves alone.
            on = force > .01
            beats, legs = np.where((on & ~np.roll(on, 1, axis=1)).T)
            expected = [0, 1, 1, 0] if r["family"] in ("split", "skip") else [0, 1, 0, 1]
            assert list(legs) == expected
            assert beats[2]-beats[0] == int(r["n"])
            assert int(np.sum(~on.any(axis=0))) > 0
