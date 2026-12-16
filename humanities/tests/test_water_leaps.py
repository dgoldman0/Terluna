"""Mechanics, empirical distinctions and product identity for the water study."""
import csv
from dataclasses import replace
import json
import math
from pathlib import Path

import pytest

from humanities.locomotion.water.model import (DATA, DRY, GLIDE, HEIGHT, MASS, State, Stroke,
                                               Water, advance, passive, pulse, push, rise, shape)
from humanities.locomotion.water.study import coast_threshold, producer, sha, support, swim_up

DOMAIN = Path(__file__).resolve().parents[1]/"locomotion/water"
PRODUCT = json.loads((DOMAIN/"water_leaps.json").read_text())
RUN = PRODUCT["runs"]


def test_product_identity():
    assert PRODUCT["schema"] == "terluna.humanities.water-leaps/1"
    assert PRODUCT["producer"] == producer()
    for file, expected in PRODUCT["tables"].items():
        assert sha(DOMAIN/file) == expected
    with (DOMAIN/"sensitivity.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len({r["case"] for r in rows}) == 22
    for r in rows:
        assert float(r["earth_head_m"]) == pytest.approx(float(r["target_m"]), abs=1.e-6)
    assert min(float(r["moon_feet_m"]) for r in rows) < 0 < max(float(r["moon_feet_m"]) for r in rows)


def test_geometry_and_flotation():
    pose = shape(HEIGHT)
    assert pose.crown - pose.foot == pytest.approx(HEIGHT)
    assert -pose.foot == pytest.approx(.909, abs=.0001)
    for p in (pose, Stroke().pose(HEIGHT, 0.), shape(1.869, .45, .75, .50)):
        assert sum(s for _, _, s in p.bands) == pytest.approx(1.)
        assert all(p.foot-1.e-12 <= lo < hi <= p.crown+1.e-12 for lo, hi, _ in p.bands)
        assert p.wet(-p.crown) == pytest.approx(1.)
        assert p.wet(-p.foot) == 0.
        assert 0. < p.wet(0.) < 1.
    w = Water()
    depth = PRODUCT["static"]["moon"]["floating_feet_depth_m"]
    assert support(w, depth) == pytest.approx(0., abs=1.e-8)
    assert support(replace(w, world="earth"), depth) == pytest.approx(0., abs=1.e-8)
    assert support(w, 1.13) > support(w, 1.13, .36) > 0.
    # The bottom cannot supply a downward reaction.
    assert support(replace(w, density=945.), 1.13, .36) < 0.


def test_no_launch_when_dry_or_after_the_pulse():
    stroke = Stroke(3.)
    for phase in (.2, .4, .65):
        t = stroke.duration*phase
        p = stroke.pose(HEIGHT, t)
        assert stroke.drive(t, -p.foot, 0., p) == (0., 0.)
        assert stroke.drive(t, -3., stroke.limit, p) == (0., 0.)
    assert stroke.drive(stroke.duration, -2., 0., shape(HEIGHT)) == (0., 0.)
    dt = stroke.duration/1000
    assert sum(pulse((i+.5)*dt, stroke.duration)*dt for i in range(1000)) == pytest.approx(1.)
    p = stroke.pose(HEIGHT, .20)
    arm, leg = stroke.drive(.20, -p.hand, 0., p)
    assert arm == 0. and leg > 0.


def test_glide_and_entry_preserve_momentum():
    w = Water(density=1000.)
    dt = .005
    # At neutral buoyancy, immersed decay has an exact rational solution.
    for sign in (-1., 1.):
        s = State(0., -5., 2.*sign)
        for _ in range(100):
            s, terms = advance(w, GLIDE, s, dt)
            assert terms[4] <= 0.
        assert s.v == pytest.approx(sign*2/(1+w.k*2*s.t/(1+w.added)), abs=2.e-6)
    # Even pressing during a fast entry cannot reset velocity.
    for stroke in (GLIDE, Stroke(RUN["tread"]["stroke"]["strength"])):
        before = State(.2, -.5, -6.)
        after, terms = advance(w, stroke, before, dt)
        assert before.v < after.v < -5.
        assert terms[2] <= 0. and terms[4] < 0. and terms[5] > 0.
        p0 = stroke.pose(w.height, before.t)
        p1 = stroke.pose(w.height, after.t)
        dp = after.v*(1+w.added*p1.wet(after.z))-before.v*(1+w.added*p0.wet(before.z))
        speed = .5*(after.v+before.v)
        assert dp == pytest.approx(sum(terms[2:5])/speed - dt*w.g, abs=1.e-8)


def test_separate_stroke_fit_and_extrapolation():
    fit = RUN["earth_fit"]
    assert fit["crown_rise_m"] == pytest.approx(DATA["boost"]["cap_rise_m"])
    assert fit["com_rise_m"] < fit["crown_rise_m"]
    assert fit["stroke"] == RUN["moon_same_body"]["stroke"] == RUN["tread"]["stroke"]
    assert RUN["tread"]["water"]["mass"] == MASS
    held = RUN["arms_held_fit"]
    assert held["arm_Ns_kg"] == 0.
    assert held["crown_rise_m"] == pytest.approx(DATA["arms_held"]["cap_rise_m"])
    assert held["crown_low_to_apex_s"] > DATA["arms_held"]["rise_s"]  # documented timing miss
    assert RUN["equal_work"]["drive_J_kg"] == pytest.approx(RUN["earth_lab"]["drive_J_kg"])
    assert RUN["same_work_game"]["drive_J_kg"] == pytest.approx(RUN["tread"]["drive_J_kg"])
    assert RUN["just_clear"]["feet_at_apex_m"] == 0.
    assert RUN["just_clear"]["exit_s"] is None


def test_matched_kick_impulse_and_just_clear_limits():
    k = DATA["game_kick"]
    budget = k["impulse_Ns"]/k["mass_kg"]
    for trial, boundary in (("tread_budget", "just_clear"), ("finish_budget", "finish_boundary")):
        r = RUN[trial]
        assert r["arm_Ns_kg"] + r["leg_Ns_kg"] == pytest.approx(budget)
        assert r["feet_at_apex_m"] < 0.
        limit = RUN[boundary]
        assert budget < limit["impulse_Ns_kg"]
        for delta in (-.01, .01):
            s = replace(Stroke(**limit["stroke"]), strength=limit["stroke"]["strength"] + delta)
            value = rise(Water(), s, start=limit["start"], speed=limit["initial_speed_m_s"])
            assert delta * value["feet_at_apex_m"] > 0.
    assert RUN["finish_boundary"]["impulse_Ns_kg"] < RUN["just_clear"]["impulse_Ns_kg"]


def test_recovery_changes_clearance_at_the_same_drive():
    extended, bent = RUN["tread_75"], RUN["fold_0.75_0.015"]
    assert extended["feet_at_apex_m"] < 0 < bent["feet_at_apex_m"]
    assert extended["com_rise_m"] > bent["com_rise_m"]
    assert extended["drive_J_kg"] == bent["drive_J_kg"]
    assert bent["fold_extra_work_J_kg"] > 0.
    assert RUN["surface_1.0"]["feet_at_apex_m"] < RUN["tread"]["feet_at_apex_m"]
    for name in ("tread", "tread_75", "fold_0.75_0.015", "surface_1.0"):
        r = RUN[name]
        new = rise(Water(**r["water"]), Stroke(**r["stroke"]), descent=True)
        for k in ("feet_at_apex_m", "crown_rise_m", "com_rise_m", "apex_s"):
            assert new[k] == pytest.approx(r[k], abs=1.e-7)


def test_reproduce_wet_and_dry_bottom_and_flight():
    for world in ("moon", "earth"):
        w = Water(world)
        key = "moon_force_velocity" if world == "moon" else "earth"
        assert push(w, 0.) == pytest.approx(DRY["jumps"][key]["take_off_m_s"], abs=.002)
        assert push(w, 0., instantaneous=True) == pytest.approx(
            DRY["jumps"]["ode_check"][world+"_m_s"], abs=.002)
    for row in PRODUCT["contact"]:
        v = push(Water(row["world"]), row["depth_m"], instantaneous=row["instantaneous"])
        assert v == pytest.approx(row["release_m_s"])
        assert row["rise_m"]-row["depth_m"] == pytest.approx(row["feet_m"])
    # Exact quadratic air resistance from take-off to apex.
    w = Water()
    k = -passive(w, 0., 1.)[1]
    v = push(w, 0.)
    expected = math.log1p(k*v*v/w.g)/(2*k)
    assert RUN["bottom_0.0"]["com_rise_m"] == pytest.approx(expected, abs=1.e-6)


def test_submerged_approach_and_independent_exit_threshold():
    w = Water()
    v = coast_threshold(w)
    assert v == pytest.approx(PRODUCT["coast"][1]["coast_m_s"], abs=1.e-7)
    assert rise(w, GLIDE, speed=v-.01, start="crown")["feet_at_apex_m"] < 0.
    assert rise(w, GLIDE, speed=v+.01, start="crown")["feet_at_apex_m"] > 0.
    up = swim_up(w, v, 1.78)
    net = up["mean_drive_N_kg"]-w.g*(1-w.rho/w.density)
    t = up["duration_s"]
    assert math.sqrt(net/w.k)*math.tanh(math.sqrt(net*w.k)*t/(1+w.added)) == pytest.approx(v)
    assert abs(PRODUCT["convergence"][-1]["glide_feet_m"]) < 1.e-6


def test_energy_and_airborne_interval():
    for case in RUN.values():
        assert abs(case["residual_J_kg"]) < 1.e-7
        assert case["drag_loss_J_kg"] >= 0.
        assert case["water_exchange_loss_J_kg"] >= 0.
        dry = case["feet_at_apex_m"] > 0.
        assert dry == (case["exit_s"] is not None) == ("airtime_s" in case)
        if dry:
            assert case["exit_s"] < case["apex_s"] < case["exit_s"] + case["airtime_s"]
            # The feet may finish rising relative to the mass centre in air.
            # Compare energies at the actual crossing heights. The posture
            # is fixed from the apex through re-entry for every saved arc.
            w, s = Water(**case["water"]), Stroke(**case["stroke"])
            start = s.pose(w.height, case["exit_s"])
            end = s.pose(w.height, case["apex_s"])
            assert .5*case["entry_speed_m_s"]**2 - w.g*end.foot <= (
                .5*case["exit_speed_m_s"]**2 - w.g*start.foot)
            k = -passive(w, 0., 1.)[1]
            fall = math.sqrt(-w.g/k*math.expm1(-2*k*case["feet_at_apex_m"]))
            assert -case["entry_speed_m_s"] == pytest.approx(fall, abs=1.e-6)


def test_archived_observations_and_approach():
    game = json.loads((DOMAIN/"game.json").read_text())
    assert game["lake_still"] == game["lake_hold"] == game["coast_still"]
    assert game["lake_rise"] == game["coast_rise"]
    assert game["lake_still"]["kicks"] == 1 and game["lake_still"]["bottom_jumps"] == 0
    assert game["lake_rise"]["kicks"] == game["lake_rise"]["bottom_jumps"] == 0
    assert RUN["glide_game"]["initial_speed_m_s"] == game["lake_rise"]["crown"]["speed_m_s"]
    assert RUN["game_depth"]["initial_feet_m"] == pytest.approx(-DATA["game"]["depth_m"])
