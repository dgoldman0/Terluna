"""Earth timing, submerged loads and separation of controls from fitted markers."""
import csv
import json

import numpy as np
import pytest

from humanities.locomotion.water import earth as e
from humanities.locomotion.water.model import (GLIDE, HERE, ROOT, State, Water, advance,
                                               passive, shape)
from humanities.locomotion.water.study import sha

REPORT = json.loads((HERE/"earth_trials.json").read_text())


def test_earth_sources_and_trajectory_identity():
    assert REPORT["schema"] == "terluna.humanities.water-earth/1"
    for part in ("files", "inputs"):
        for name, digest in REPORT["producer"][part].items():
            assert sha(ROOT/name) == digest
    assert REPORT["observations"] == e.MEASURED
    assert e.HELD["cap_rise_m"] == e.SOURCE["days"][0]["rise_m"][0]
    assert e.HELD["rise_s"] == e.SOURCE["days"][0]["time_s"][0]
    for name, digest in REPORT["tables"].items():
        assert sha(HERE/name) == digest
    with (HERE/"earth_motion.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert {r["case"] for r in rows} == {"original", "extended", "recovery"}
    t = [float(r["t_s"]) for r in rows if r["case"] == "recovery"]
    assert np.all(np.diff(t) > 0.)


def test_knee_projection_and_marker_speed():
    w, s = e.POOL, e.Boost()
    assert shape(w.height, thigh=1.).foot == pytest.approx(shape(w.height).foot)
    for thigh in (-.40, -.01, 0., .01, .50, 1.):
        p = shape(w.height, .90, .55, .1, thigh)
        assert all(bottom < top for bottom, top, _ in p.bands)
        assert sum(frac for _, _, frac in p.bands) == pytest.approx(1.)
        assert p.wet(-p.crown) == pytest.approx(1.)
        assert p.wet(-p.foot) == 0.
    for t in (.04, .12, .20, .33, .45):
        h = 1.e-6
        a, b = s.pose(w.height, t-h), s.pose(w.height, t+h)
        direct = np.array([b.crown-a.crown, b.foot-a.foot])/(2*h)
        assert direct == pytest.approx(e.offsets(w, s)*s.relative_rate(t), abs=1.e-7)


def test_steady_start_and_attached_mass():
    w = e.POOL
    for kg in (0., 10., 25.):
        load = e.attached(w, kg)
        initial, s = e.launch(w, e.Boost(), load)
        p = s.pose(w.height, 0.)
        thrust = s.drive(0., initial.z, 0., p)[1]
        assert thrust + passive(w, p.wet(initial.z), 0.)[0] == pytest.approx(w.g+load[1])
        assert s.drive(.1, -p.foot, 0., p) == (0., 0.)
    # Immersed neutral load with no load drag changes inertia only.
    w = Water("earth", density=1000.)
    state = State(0., -4., 1.5)
    load = e.attached(w, 25., density=w.rho, cd=0.)
    for _ in range(200):
        state, _ = advance(w, GLIDE, state, .002, load=load)
    assert state.v == pytest.approx(1.5/(1+1.5*w.k*.4/(1+w.added+25/w.mass)), abs=1.e-6)


def test_full_earth_peak_and_numerical_controls():
    s = e.match()
    r, a = e.simulate(e.POOL, s)
    assert e.marker_match(r)
    assert r["centre_peak_s"] > r["cap_peak_s"] + .14
    assert r["at_cap_peak_m_s"] > 1.
    assert r["cap_rise_m"] == pytest.approx(max(a[:, 1]), abs=1.e-4)
    for k in ("centre_peak_s", "thrust_peak_N", "foot_down_m_s", "recovery_J_kg"):
        assert r[k] == pytest.approx(REPORT["primary"][k])
    assert abs(r["residual_J_kg"]) < 1.e-7
    for step in REPORT["convergence"]:
        assert step["fixed_height_m"] == pytest.approx(.69, abs=.0001)
        assert step["fixed_time_s"] == pytest.approx(.258, abs=.0001)
    assert REPORT["controls"]["straight_finish"]["cap_peak_s"] > .4
    assert REPORT["controls"]["shorter_only"]["cap_peak_s"] > .5


def test_local_stationary_point_can_fail_the_full_trajectory():
    r = REPORT["alternatives"]["late_peak"]
    s = e.Boost(**r["result"]["stroke"])
    h, v = e.target(e.POOL, s, e.HELD["rise_s"], e.DT)
    assert [h, v] == pytest.approx([.69, 0.], abs=1.e-6)
    actual = e.simulate(e.POOL, s)[0]
    assert actual["cap_peak_s"] > .40
    assert not e.marker_match(actual) and not r["matches_highest_point"]
    matching = [a["result"] for a in REPORT["alternatives"].values() if a["matches_highest_point"]]
    assert all(e.marker_match(a) for a in matching)
    assert min(a["feet_peak_m"] for a in matching) < 0 < max(a["feet_peak_m"] for a in matching)


def test_unfitted_loads_and_repeat_comparisons():
    s = e.Boost(**REPORT["primary"]["stroke"])
    k = e.fit_slope(s)
    assert k == pytest.approx(REPORT["load_slope"], abs=1.e-6)
    series = e.compare_loads(s, k)
    assert [a["load_kg"] for a in series if not a["day1_height_fitted"]] == [5, 15, 25]
    assert [a["load_kg"] for a in series if a["day1_time_fitted"]] == [0]
    for mode in ("fixed", "shortened"):
        for a, b in zip(series, REPORT["series"], strict=True):
            assert abs(a[mode]["residual_J_kg"]) < 1.e-7
            assert a[mode] == pytest.approx(b[mode], abs=1.e-7)
    assert series[-1]["shortened"]["rise_m"]-series[-1]["observed"][0]["rise_m"] > .09
    err = e.errors(series, 0, (1, 3, 5))
    for key in ("rise_m", "time_s"):
        assert err["shortened"][key] < err["fixed"][key]
    assert len(REPORT["load_sensitivity"]) == 9
    assert min(r["rise_m"] for r in REPORT["load_sensitivity"]) > .24


def test_static_support_and_frozen_stroke_sensitivity():
    rows = REPORT["support_check"]
    assert [a["density_kg_m3"] for a in rows] == [945., 980., 1010.]
    for row in rows:
        a, mid, b = row["sternum_proxy"]
        assert a["support_N"] < mid["support_N"] < b["support_N"]
        free, heavy = row["harness"]
        assert heavy["start_support_N"]-free["start_support_N"] == pytest.approx(
            e.POOL.mass*e.attached(e.POOL, heavy["load_kg"])[1])
        assert heavy["rise_m"] > e.SOURCE["days"][0]["rise_m"][-1] + .08
    observed = e.MEASURED["kawai"]["support_N"]
    assert rows[0]["sternum_proxy"][1]["support_N"] < observed + 5
    assert rows[1]["sternum_proxy"][1]["support_N"] > observed + 20
    assert rows[1]["harness"][0]["rise_m"] == pytest.approx(REPORT["primary"]["cap_rise_m"])
    assert rows[1]["harness"][1]["time_s"] == pytest.approx(REPORT["series"][-1]["shortened"]["time_s"])
    upright = REPORT["alternatives"]["more_upright"]
    assert upright["matches_highest_point"]
    assert upright["result"]["thrust_peak_N"] > REPORT["primary"]["thrust_peak_N"]


def test_goalkeeper_digitization_and_glide_regime():
    g = e.goalkeeper()
    assert g["speed_peak_m_s"] == pytest.approx(1.4, abs=.10)
    assert abs(g["rise_m"]-g["rise_integral_m"]) < .03
    assert g["duration_s"] == pytest.approx(40*3/221)
    for r in g["passive"]:
        assert r["duration_s"] > g["after_peak_speed_s"]
        assert r["rise_after_peak_speed_m"] < g["rise_after_peak_speed_m"]
    for a, b in zip(REPORT["coast"][:4], REPORT["coast"][4:], strict=True):
        assert a["Fr"] == pytest.approx(b["Fr"], rel=.001)
        assert a["coast_m_s"] > b["coast_m_s"]
