"""Controls for rigid immersion and wet release. All geometry is illustrative."""
import json
import math

import pytest
from scipy.integrate import quad

from shared.constants import MOON_GM, MOON_RADIUS
from research.studies.sky_reef_fins import contact

R = 30.
A = 2*math.sqrt(3)*R**2
G = MOON_GM/MOON_RADIUS**2
AIR, SEA, GAMMA = 1.4, 1025., .07349
DR = SEA-AIR
CFG = dict(reference_bottom_pa=20, pad_count=4, pad_radius_m=1., pad_stroke_m=1.,
           standoff_m=2., water_rise_m_s=[0., .15, .35, .75], pad_seal_pa=[0., 100.],
           retained_film_mm=[0., 1.])


def trial(speed=.152, down=.01, cfg=CFG):
    return contact.study(A, 2*R, SEA, AIR, G, GAMMA, 79., down, speed, cfg)


def test_belly_draft_and_first_plunge_from_integrated_disk_slices():
    result = trial()
    json.dumps(result, allow_nan=False)
    draft = result['belly']['draft_m']

    def slice_mass(z):
        return DR*math.pi*z*(2*R-z)/A

    assert quad(slice_mass, 0, draft)[0] == pytest.approx(.01)
    for row in result['entry']:
        z = row['belly_m']
        energy = quad(lambda d: G*(z-d)*slice_mass(d), 0, z)[0]-.01*G*z
        assert energy == pytest.approx(row['energy_j_m2'])
        assert row['belly_head_pa'] == pytest.approx(DR*G*z)
        assert z > draft and not row['belly_within_pressure']
    low, high = result['belly']['pressure_limits']
    assert not low['from_rest_within_limit'] and high['from_rest_within_limit']
    at_limit = trial(speed=high['max_relative_m_s'])['entry'][0]
    assert at_limit['belly_head_pa'] == pytest.approx(high['bottom_pa'])


def test_cylindrical_floats_stop_or_exhaust_stroke():
    result = trial()
    assert [r['pads_within_stroke'] for r in result['entry']] == [True, True, False, False]
    for row in result['entry']:
        z = min(row['unlimited_pad_m'], CFG['pad_stroke_m'])
        rise = row['water_rise_m_s']
        kinetic = .5*(AIR*4*math.pi*R**3/3+.01*A)*(.152+rise)**2
        work = .5*CFG['pad_count']*row['force_n_each_at_used_stroke']*z
        assert kinetic+.01*A*G*z == pytest.approx(work+A*row['excess_j_m2'])
        assert (row['gap_remaining_if_supported_m'] is None) == (row['excess_j_m2'] > 0)
    at_limit = trial(speed=result['pads']['max_relative_m_s'])
    assert at_limit['entry'][0]['unlimited_pad_m'] == pytest.approx(CFG['pad_stroke_m'])


def test_zero_speed_and_neutral_contact():
    result = trial(speed=0.)
    assert result['entry'][0]['unlimited_pad_m'] == pytest.approx(2*result['pads']['draft_m'])
    assert result['entry'][0]['belly_m'] > result['belly']['draft_m']
    neutral = trial(speed=0., down=0.)
    assert neutral['entry'][0]['belly_m'] == neutral['entry'][0]['unlimited_pad_m'] == 0.
    assert trial(speed=1.)['release'][0]['pad_drain_kg_m2'] is None


def test_meniscus_pressure_and_distinct_release_stages():
    result = trial()
    belly = result['belly']
    a = belly['contact_radius_m']
    pull = quad(lambda r: DR*(R-math.sqrt(R*R-r*r))*2*math.pi*r, 0., a)[0]
    assert pull/A == pytest.approx(belly['cap_pressure_kg_m2'])
    dry, sealed, wet, both = result['release']
    fraction = result['pads']['area_fraction']
    assert sealed['pad_kg_m2']-dry['pad_kg_m2'] == pytest.approx(fraction*100/G)
    side = fraction*2*result['entry'][0]['unlimited_pad_m']/CFG['pad_radius_m']
    assert wet['pad_kg_m2'] == pytest.approx((fraction+side)*DR*.001)
    assert both['pad_kg_m2'] == pytest.approx(sealed['pad_kg_m2']+side*DR*.001)
    assert wet['belly_kg_m2'] == both['belly_kg_m2'] > dry['belly_kg_m2']
    assert both['pad_drain_kg_m2'] == pytest.approx(.01+both['pad_kg_m2'])


def test_invalid_geometry():
    with pytest.raises(ValueError):
        trial(speed=-1.)
    with pytest.raises(ValueError):
        trial(cfg=dict(CFG, standoff_m=.1))
    with pytest.raises(ValueError):
        trial(cfg=dict(CFG, pad_radius_m=100.))
