"""Portable reference, evidence and trajectory checks for the locomotion study."""
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from humanities.locomotion.reference import level_step, references
from shared.constants import MOON_SURFACE_GRAVITY as G, STANDARD_GRAVITY

ROOT = Path(__file__).resolve().parents[2]
DOMAIN = ROOT/"humanities/locomotion"


@pytest.mark.parametrize("g", (G, STANDARD_GRAVITY))
@pytest.mark.parametrize("v", (.85, 1.42, 2., 4.5))
def test_constant_height_exchange_is_periodic_and_obeys_force_law(v, g):
    length, h, b = .55, .88, .07
    t = length/(2*v)
    end = level_step(v, t, g=g)
    start = level_step(v, -t, offset=-b, g=g)
    assert end["x"] == pytest.approx(start["x"]+length)
    for key in ("y", "vx", "vy"):
        assert end[key] == pytest.approx(start[key])
    assert end["required_grip"] == pytest.approx(math.hypot(length/2, b)/h)
    for instant in np.linspace(-t, t, 21):
        p = level_step(v, instant, g=g)
        assert p["normal_per_kg"] == g
        assert p["ax"] == pytest.approx(g*p["x"]/h)
        assert p["ay"] == pytest.approx(g*(p["y"]-b)/h)
        assert p["required_grip"] <= end["required_grip"]+1.e-12
    with pytest.raises(ValueError):
        level_step(v, 2*t)


def test_reference_and_provenance():
    s = json.loads((DOMAIN/"results.json").read_text())
    assert s["schema"] == "terluna.humanities.locomotion/1"
    assert s["reference"] == references()
    for key, value in s["inputs"].items():
        path = (ROOT if "/" in key else DOMAIN)/key
        assert hashlib.sha256(path.read_bytes()).hexdigest() == value
    assert hashlib.sha256((DOMAIN/"results.csv").read_bytes()).hexdigest() == s["csv_sha256"]
    assert s["model_sha256"] == hashlib.sha256(json.dumps(s["inputs"], sort_keys=True).encode()).hexdigest()
    assert references()["oxygen"][2]["ml_kg_km"] == pytest.approx(139.88)
    assert references()["oxygen"][4]["ml_kg_km"] == pytest.approx(116.09)
    assert references()["game_at_4_5_m_s"]["strafe_target_drift_m"] == pytest.approx(.405)


def test_attempts_include_failures_and_separate_support_from_flight():
    s = json.loads((DOMAIN/"results.json").read_text())
    with (DOMAIN/"results.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == s["attempts"]
    assert sum(bool(r["flags"]) for r in rows) == s["solved"] < len(rows)
    assert sum(r["flags"] == "clear" for r in rows) == s["clear"] < s["solved"]
    assert len(set(r["gravity"] for r in rows)) == 3
    assert {r["family"] for r in rows} >= {"walk", "crouch", "shuffle", "lean", "roll", "lope", "free"}
    for r in rows:
        if not r["flags"]:
            assert not r["score"] and not r["motion"]
            continue
        if r["flags"] != "clear":
            assert not r["motion"]
            continue
        assert float(r["step_s"])*float(r["speed"]) == pytest.approx(float(r["step_m"]))
        assert float(r["balance_N"]) < .002 and float(r["moment_Nm"]) < .002
        assert float(r["cone_error_N"]) < .001 and float(r["min_normal_N"]) > -.001
        assert float(r["anchor_error_mm"]) < .01
        assert float(r["mean_force_error_N"]) < .002
        assert float(r["separation_mm"]) >= -5 and float(r["torque_fraction"]) < 1
        if float(r["stance"]) >= 1:
            assert float(r["flight_s"]) == 0 and float(r["min_weight"]) > .0499
            assert float(r["pin_min_weight"]) > 0
        else:
            assert float(r["flight_s"]) > 0 and float(r["overlap_s"]) == 0
    for speed in ("1.42", "2.0"):
        matched = {r["stance"]: r for r in rows if r["n"] == "50" and r["speed"] == speed}
        assert set(matched) == {"0.5", "1.2"}
        assert float(matched["0.5"]["score"]) < float(matched["1.2"]["score"])
        assert float(matched["1.2"]["pin_min_weight"]) > 0
        assert float(matched["1.2"]["pin_force_fraction"]) < .07


def test_live_stride_export_and_detected_errors(tmp_path):
    for name in ("casadi", "pinocchio", "crocoddyl", "mujoco"):
        pytest.importorskip(name)
    from humanities.dance.motion_io import load_motion
    from humanities.locomotion.audit import audit
    from humanities.locomotion.dynamics import MASS, equations
    from humanities.locomotion.stride import Trial, solve

    a = Trial("free", 1.42, G, stance=1.)
    solution = solve(a)
    out = tmp_path/"stride.npz"
    r = audit(a, solution, out)
    assert not r["flags"]
    assert r["step_s"] == pytest.approx(.489, abs=.01)
    data = load_motion(out)
    assert data["q"].shape[0] == 2*a.n
    assert np.all(data["contact_on"].any(axis=1))
    np.testing.assert_allclose(data["contact_force"].sum(axis=1).mean(axis=0), [0, 0, MASS*G], atol=1e-4)
    np.testing.assert_allclose(data["time"][-1]+1/float(data["fps"]), 2*r["step_s"])
    # A deliberate horizontal force error at a permitted heel contact.
    solution["force"][0, 0, 0] += 500.
    assert {"balance", "friction"} <= set(audit(a, solution)["flags"])
    q = solution["q"][0]
    balance = equations()[0](q, q, q, .01, G, 0., np.zeros((3, 10)))[0]
    np.testing.assert_allclose(np.array(balance).ravel()[:3], [0, 0, MASS*G])
    with pytest.raises(ValueError):
        Trial("walk", 1.2, G, stance=.8)
