"""Balance, contact and steering-cost checks for a controlled water visit."""
import json
import math

import pytest
from scipy.integrate import quad

from shared.constants import CM1_WATER_DENSITY, JULIAN_DAY
from research.studies.sky_reef_fins import drinking, visit

CFG, PARENTS, _ = visit.inputs()
SAVED = (visit.HERE/'results/visit.json').read_text()
DATA = json.loads(SAVED)
INPUT = CFG['intake']
FLIGHT = DATA['flight']
CELL = DATA['cell']
LOW = DATA['intake']['low']
LINE = LOW['reference']
SEA = DATA['south_sea']['density_kg_m3']


def test_exact_regeneration():
    assert visit.rendered() == SAVED


def test_air_ballast_and_refinement():
    air = PARENTS['../aerophytes/results/aerophytes.json']
    ref = PARENTS['results/fin_motion.json']['reference']
    host = next(m for m in air['size_limits']['10_km']['rows']['colony_module']
                if m['diameter_m']==ref['depth_m'] and m['all_gates'])
    payload = sum(DATA['payload_kg_m2'].values())
    fine = visit.flight(air, ref, host, payload, CFG['flight'], 1600)
    for key in ('down_s', 'up_s', 'pump_j_m2'):
        assert FLIGHT[key] == pytest.approx(fine[key], rel=1.e-7)
    k = FLIGHT['sea_air_per_pa_kg_m2']
    assert k*(FLIGHT['bottom_sea_pa']-FLIGHT['sea_neutral_pa']) == pytest.approx(CFG['flight']['down_kg_m2'])
    assert FLIGHT['lift_kg_m2']-k*FLIGHT['sea_neutral_pa'] == pytest.approx(payload)
    assert FLIGHT['pressure_feasible'] and FLIGHT['within_fill_reserve']
    assert not visit.flight(air, ref, host, payload, dict(CFG['flight'], down_kg_m2=.1))['pressure_feasible']


def test_suspended_line_matches_arc_integral():
    length, h, w = 22.5, 15., 1.2
    for drag in (20., 120.):
        end = drinking.end_load(h, length, w, drag)
        v = end['tip_down_n']
        reach = quad(lambda s: (v+w*s)/math.hypot(v+w*s, drag), 0, length)[0]
        assert reach == pytest.approx(h)
    assert drinking.end_load(h, length, w, 0.)['tip_down_n'] == 0.
    with pytest.raises(ValueError):
        drinking.end_load(length, h, w, 0.)


def test_hydraulic_work_and_laminar_control():
    flow = LINE['flow_l_min']/60000
    pipe = LINE['hydraulics']
    assert pipe['input_w']*INPUT['pump_efficiency'] == pytest.approx(flow*(pipe['lift_pa']+pipe['loss_pa']))
    no_bends = dict(INPUT, minor_loss=0.)
    laminar = drinking.hydraulic(15., 25., .01, 1.e-6, no_bends, CELL['g'])
    assert laminar['loss_pa'] == pytest.approx(128*INPUT['viscosity_pa_s']*25.e-6/(math.pi*.01**4))
    assert pipe['input_w'] == pytest.approx(DATA['intake']['delivery'][0]['lift_input_w']/CELL['count'])


def test_vane_and_drag_equilibrium():
    d = LINE['vane']
    v = d['speed_m_s']
    q = .5*SEA*v**2
    assert q*d['area_m2']*INPUT['diver']['normal'] == pytest.approx(d['tip_down_n'])
    momentum = CM1_WATER_DENSITY*LINE['flow_l_min']/60000*v
    wet = LINE['immersed_m']*(LINE['bore_mm']+2*INPUT['wall_mm'])/1000
    water = q*(INPUT['section_cd']*wet+INPUT['diver']['drag']*d['area_m2'])+momentum
    rho = PARENTS['../aerophytes/results/aerophytes.json']['environment']['air'][0]['density_kg_m3']
    cd_area = PARENTS['results/fin_motion.json']['shapes']['low']['drag_area_m2']/CELL['count']
    assert water == pytest.approx(.5*rho*cd_area*(LINE['wind_water_m_s']-v)**2)
    nominal = LINE['passive'][0]['wet_length_m']
    windy = next(x for x in LOW['sensitivity'] if x['changed']=='wind_water_m_s' and x['value']==7)
    assert windy['bare_wet_length_m'] < nominal < LINE['immersed_m']
    assert windy['vane']['remaining_kg_m2'] < 0


def test_drink_schedule_and_power():
    rate = DATA['intake']['daily_kg_m2']
    duration = LINE['hours']/24
    for row in LOW['visits']:
        n = row['drinks_day']
        assert n*row['peak_gain_kg_m2']+duration*rate == pytest.approx(rate)
        assert row['stays_aloft'] == (row['required_bottom_pa'] >= CFG['contact']['reference_bottom_pa'])
        assert row['fresh_daily_fraction'] < min(row['salt_daily_fraction'])
    assert not LOW['visits'][0]['stays_aloft'] and LOW['visits'][-1]['stays_aloft']
    per_day = LINE['flow_l_min']/60000*duration*JULIAN_DAY*CM1_WATER_DENSITY
    assert per_day == pytest.approx(CELL['area_m2']*rate)
    assert DATA['travel']['water_use_over_trim_band'] > 4


def test_air_release_and_emergency_budget():
    reserve = DATA['recovery']
    rim = PARENTS['results/perfusion.json']['cases']['rim']
    assert reserve['available_water_kg_m2'] == pytest.approx(4.-rim['water_commitment_kg_m2'])
    for case in DATA['contact']['release']:
        assert case['unassisted_margin_kg_m2']+case['pad_kg_m2'] == pytest.approx(FLIGHT['max_extra_at_sea_kg_m2'])
    for r in reserve['cases']:
        if r['cooling_k'] == 0:
            assert r['positive_after_draining'] == (r['gas_lost'] < reserve['isothermal_loss_limit'])
    assert reserve['isothermal_loss_limit'] < 4/24.499
    assert not DATA['contact']['entry'][0]['belly_within_pressure']
    assert DATA['contact']['entry'][0]['pads_within_stroke']
    assert not DATA['contact']['entry'][-1]['pads_within_stroke']


def test_priming_and_initial_crossflow():
    d = LINE['vane']
    assert d['entry_load_n'] > d['top_n']
    schedule = LOW['visits'][-1]
    capacity = LINE['length_m']*math.pi*(LINE['bore_mm']/2000)**2
    volume = DATA['intake']['delivery'][0]['volume_m3']
    assert schedule['additional_priming_fraction']*volume == pytest.approx(capacity*CELL['count']*24)
    assert schedule['fresh_primed_daily_fraction'] > schedule['fresh_daily_fraction']
    assert 0 < schedule['conservative_margin_kg_m2'] < schedule['margin_kg_m2']
    assert LOW['visits'][-2]['conservative_margin_kg_m2'] < 0
