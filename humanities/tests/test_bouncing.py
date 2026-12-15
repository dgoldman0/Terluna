"""Footfall topology, dynamical checks and product identities for the gait comparison."""
import csv
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest

from humanities.locomotion.bouncing.pattern import Pattern, Run, allowed, timeline
from shared.constants import MOON_SURFACE_GRAVITY

ROOT = Path(__file__).resolve().parents[2]
DOMAIN = ROOT/"humanities/locomotion/bouncing"


@pytest.mark.parametrize("family,sequence,flights,overlap", [
    ("walk", [(0, 0), (20, 1)], (0, 0), 4),
    ("lope", [(0, 0), (20, 1)], (10, 0), 0),
    ("hop", [(0, 0), (0, 1), (20, 0), (20, 1)], (10, 0), 10),
    ("skip", [(0, 0), (4, 1), (20, 1), (24, 0)], (10, 0), 2),
    ("gallop", [(0, 0), (4, 1), (20, 0), (24, 1)], (10, 0), 2),
    ("bound", [(0, 0), (7, 1), (20, 0), (27, 1)], (8, 2), 0),
])
def test_two_beat_timeline(family, sequence, flights, overlap):
    p = Pattern(family)
    assert [(e.time, e.leg) for k in range(2) for e in p.events(k)] == sequence
    assert (p.main_flight, p.short_flight) == flights
    assert p.overlap == overlap
    a = Run(p, 2.)
    result = dict(step=.6, b=.08, spacing=.4 if p.paired else 0)
    for j, legs in enumerate(timeline(p)):
        for leg, (prior, nxt) in enumerate(legs):
            assert prior.leg == leg == nxt.leg
            assert prior.time <= j < nxt.time and prior.time+p.m < nxt.time
            indices, anchor = a.placement(j, leg, result)
            assert bool(indices) == (j-prior.time <= p.m)
            assert anchor[1] == (.08 if leg == 0 else -.08)
            if j < p.n:
                indices2, next_anchor = a.placement(j+p.n, 1-leg if p.mirrored else leg, result)
                assert indices2 == indices
                assert next_anchor[0]-anchor[0] == pytest.approx(1.2)


def test_contact_validation():
    for bad in (dict(family="unknown"), dict(family="walk", n=18),
                dict(family="bound", stagger=.25), dict(family="skip", stagger=.05)):
        with pytest.raises(ValueError):
            Pattern(**bad)
    assert allowed(Pattern("hop", strike="toe"), 0) == (4,)
    assert allowed(Pattern("hop"), 0) == (0, 1)
    assert allowed(Pattern("hop"), 4) == tuple(range(5))
    assert allowed(Pattern("hop"), 10) == (4,)
    assert not allowed(Pattern("hop"), 11)


def rows():
    with (DOMAIN/"results.csv").open() as f:
        return list(csv.DictReader(f))


def test_inputs_attempts_and_motion_selection():
    src = json.loads((DOMAIN/"results.json").read_text())
    assert src["schema"] == "terluna.humanities.bouncing/1"
    assert src["model_sha256"] == sha256(json.dumps(src["inputs"], sort_keys=True).encode()).hexdigest()
    for key, digest in src["inputs"].items():
        assert sha256((ROOT/key).read_bytes()).hexdigest() == digest
    assert src["csv_sha256"] == sha256((DOMAIN/"results.csv").read_bytes()).hexdigest()
    table = rows()
    assert len(table) == src["attempts"]
    assert sum(bool(r["flags"]) for r in table) == src["solved"]
    assert sum(r["flags"] == "clear" for r in table) == src["clear"]
    grid = [r for r in table if r["group"] == "speed"]
    assert len(grid) == 30
    assert {float(r["speed"]) for r in grid} == {1.1, 1.42, 2., 2.5, 3.}
    assert {r["family"] for r in table if r["motion"]} >= {"lope", "hop", "skip", "bound", "gallop", "lead", "split"}


def test_timing_impulses_and_leg_symmetry():
    spec = json.loads((ROOT/"humanities/dance/body/body.json").read_text())
    mass = sum(s["mass_kg"] for s in spec["segments"])
    for r in rows():
        if not r["flags"]:
            assert not r["score"] and not r["motion"]
            continue
        if r["flags"] != "clear":
            assert not r["motion"]
            continue
        assert float(r["gravity"]) == pytest.approx(MOON_SURFACE_GRAVITY)
        assert float(r["balance_N"]) <= .002 and float(r["mean_force_error_N"]) <= .002
        assert float(r["anchor_error_mm"]) <= .01 and float(r["cone_error_N"]) <= .001
        assert float(r["minimum_supported_weight"]) >= .04999
        t = float(r["step_s"])
        long, short = float(r["main_flight_s"]), float(r["short_flight_s"])
        assert float(r["flight_s"]) == pytest.approx(long+short, abs=2e-9)
        assert long+short == pytest.approx(t*(1-float(r["support"])), abs=2e-9)
        assert float(r["mean_wait_s"]) == pytest.approx((long**2+short**2)/(2*t), abs=2e-9)
        assert sum(float(v) for k, v in r.items() if k.endswith("_score")) == pytest.approx(float(r["score"]), abs=4e-9)
        assert 0 <= float(r["leg_work_J_kg_m"]) <= float(r["work_J_kg_m"])
        if r["family"] in ("walk", "lope", "skip", "split"):
            assert float(r["left_work_share"]) == pytest.approx(.5)
            assert float(r["left_support_share"]) == pytest.approx(.5)
        leg = sum(float(r[f"{s}_{j}_J_kg_m"]) for s in "LR" for j in ("hip", "knee", "ankle"))
        assert leg == pytest.approx(float(r["leg_work_J_kg_m"]), abs=4e-9)
        if r["motion"]:
            assert float(r["left_work_share"]) == pytest.approx(float(r["pin_left_work_share"]), abs=.003)
        if r["family"] == "lead":
            assert float(r["min_ankle_lead_m"]) >= float(r["min_lead_m"])-1.e-6
        if r["first_forward_m_s"]:
            assert 0 < float(r["first_support_share"]) < 1
            target = float(r["drag"])*t/mass
            assert float(r["first_forward_m_s"])+float(r["second_forward_m_s"]) == pytest.approx(target, abs=5e-6)


def test_effect_of_changing_which_leg_lands_first():
    table = rows()
    for n in ("40", "60", "80"):
        matched = {r["family"]: r for r in table if r["group"] == "resolution" and r["n"] == n}
        skip, gallop = matched["skip"], matched["gallop"]
        assert skip["flags"] == gallop["flags"] == "clear"
        assert float(skip["score"]) == pytest.approx(float(gallop["score"]), rel=.01)
        assert float(gallop["left_work_share"]) < .25
        assert float(gallop["left_support_share"]) > .35
        assert float(gallop["min_ankle_lead_m"]) < 0


def test_live_two_flights_and_support_checks():
    for name in ("casadi", "pinocchio", "crocoddyl"):
        pytest.importorskip(name)
    from humanities.locomotion.bouncing.duration import trials
    from humanities.locomotion.bouncing.report import contacts, row
    from humanities.locomotion.bouncing.solve import solve
    from humanities.locomotion.bouncing.study import SplitSkip
    from humanities.locomotion.dynamics import MASS

    assert len(list(trials())) == len(rows())
    p = SplitSkip("bound")
    assert [e.leg for k in range(2) for e in p.events(k)] == [0, 1, 1, 0]
    a = Run(p, 2.)
    r = solve(a)
    check = row("split", a, r, "")
    assert check["flags"] == "clear" and check["left_work_share"] == pytest.approx(.5)
    assert check["short_flight_s"]*4 == pytest.approx(check["main_flight_s"])
    force = r["force"].reshape(40, 2, 5, 3).sum(axis=2)
    weight = MASS*a.gravity
    force[6, 0, 2] = 1.
    with pytest.raises(ValueError, match="unplanned"):
        contacts(p, force, weight)
    force[6, 0, 2] = force[0, 0, 2] = 0.
    with pytest.raises(ValueError, match="missing"):
        contacts(p, force, weight)
