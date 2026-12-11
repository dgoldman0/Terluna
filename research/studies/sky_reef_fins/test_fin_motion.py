"""Numerical verification of the comparison, independent of organism viability."""
import hashlib
import math

import pytest
from scipy.integrate import quad
from scipy.special import jv, yv

from research.studies.sky_reef_fins import fin_motion as m


@pytest.fixture(scope='module')
def result():
    return m.calc()


def test_exact_product_and_identity():
    assert (m.HERE/'results/fin_motion.json').read_text() == m.rendered()
    record = m.calc()['producer']
    for path, digest in [(record['path'], record['sha256']), *record['inputs'].items()]:
        assert hashlib.sha256((m.ROOT/path).read_bytes()).hexdigest() == digest


@pytest.mark.parametrize('dw,cl', [(0., 1.), (.23, -1.), (-1., .2), (.73, 0.)])
def test_passive_velocity_closes_vector_forces(dw, cl):
    area, drag = 300., 1450.
    x, y = m.drift(dw, drag, area, cl)
    wx, wy = dw-x, -y
    force = drag*math.hypot(x, y)
    q = area*math.hypot(wx, wy)
    assert force*x == pytest.approx(q*(.1*wx-cl*wy), abs=1e-10)
    assert force*y == pytest.approx(q*(.1*wy+cl*wx), abs=1e-10)
    assert m.drift(dw, drag, area, -cl) == pytest.approx((x, -y))
    assert m.drift(dw, drag, 0.) == (0., 0.)


def test_passive_and_suspended_cases(result):
    for shape, small, large, hanging in [('low', 226.4, 441., .458), ('high', 90.7, 362.6, .390)]:
        a, b = result['shapes'][shape]['passive']
        assert a['across_m_day'] == pytest.approx(small, abs=.1)
        assert b['across_m_day'] == pytest.approx(large, abs=.1)
        assert result['reference']['suspended_across_m_s'][shape] == pytest.approx(hanging, abs=.0005)


@pytest.mark.parametrize('ar', [1., 1.5, 2.])
def test_pitch_against_bessel_and_direct_angular_integrals(ar):
    # The preprint puts minus signs inside phi2 and phi3. Use its positive
    # fitted constants and integrate the two elliptic terms independently.
    scenario = m.read_inputs()[0]['pitch']
    for k, a in [(1/6, .2), (5/6, .5), (4/3, .3)]:
        x, st = math.pi*k, a*k
        j0, j1, y0, y1 = jv(0,x), jv(1,x), yv(0,x), yv(1,x)
        den = (j1+y0)**2 + (j0-y1)**2
        f = (j1*(j1+y0)-y1*(j0-y1))/den
        g = -(y1*y0+j1*j0)/den
        phi = ((f*f+g*g)*(x**-2+2.25)+g/(2*x)-f*(1.5+x**-2))
        ks = k/(1+4*st**2)
        ratio = 2*ar*math.sqrt(ks*k)

        def ellipse(r):
            return quad(lambda z: math.hypot(math.cos(z), r*math.sin(z)), 0., math.pi/2)[0]

        wake = ks*(ellipse(1/ratio)+ellipse(ratio)/ratio)/2
        t = 3.91*ar/(ar+1)+10.90*phi*ar/(ar+2)-.97*a
        p = 7.02*ar/(ar+1)+st**2*ar/(ar+2)*wake*(75.97-64.31/(k*(1+wake)))
        assert m.pitching(k, a, ar, scenario['water_fit']) == pytest.approx(
            (2*st*st*t, 2*st*st*p), abs=2e-10)


def test_pitch_grid_range_and_force_scaling(result):
    for row in result['pitching']:
        assert row['queries'] == 27 and row['st'] <= .45
        assert row['k'] <= 4/3+1e-12
        assert row['fraction_of_required']['low'] < 1
        lo, hi = row['at_speed']
        assert hi['force_n'] == pytest.approx(16*lo['force_n'])
        assert hi['fluid_w'] == pytest.approx(64*lo['fluid_w'])
    assert result['pitching'][0]['fraction_of_required']['low'] == pytest.approx(.05979, abs=.00001)


def test_glide_force_triangle_and_displacement(result):
    for shape in result['shapes'].values():
        for case in shape['glide']:
            b = case['net_buoyancy_n']
            assert b**2 == pytest.approx(case['glide_drag_n']**2+case['required_lift_n']**2)
            assert b*case['vertical_m_s'] == pytest.approx(
                math.hypot(case['horizontal_m_s'], case['vertical_m_s'])*case['glide_drag_n'])
            assert case['leg_seconds']*case['horizontal_m_s'] == pytest.approx(250.)
            assert case['reversal_kg']*result['reference']['gravity_m_s2'] == pytest.approx(2*b)


def test_no_rowing_on_reciprocal_stroke_or_quarter_period_lag():
    assert m.cycle(1., 1.16, 1., 1.) is None
    assert m.cycle(1., 1.16, .5, .1, .25) is None
    assert m.cycle(1., 1.16, .1, .5) is None
    z, *_ = m.cycle(0., 1.16, 1., .1)
    assert z*math.pi*6/20 == pytest.approx(.383797, abs=1e-6)


@pytest.mark.parametrize('lag', [0., .0933, .2])
def test_mean_thrust_against_continuous_time_quadrature(lag):
    # Integrate in the unshifted frame. Split at velocity zeros and valve changes.
    loading, speedup = 10., 1.7
    z, *_ = m.cycle(loading, 1.16, .5, .1, lag, inflow=speedup)
    t0 = math.acos(-z*speedup)/math.tau

    def force(t):
        c = .5 if math.cos(math.tau*(t-lag)) < 0 else .1
        v = z*speedup+math.cos(math.tau*t)
        return -1.16*c*abs(v)*v

    avg = quad(force, 0., 1., points=[.25+lag, .75+lag, t0, 1-t0])[0]
    assert avg == pytest.approx(loading*z*z, abs=2e-8)


def test_power_cost_scales_with_frequency_cubed_and_includes_return(result):
    for shape, cases in result['rowing'].items():
        for case in cases.values():
            lo, hi = case['targets']
            for row, required in zip(case['targets'], result['shapes'][shape]['required']):
                assert row['total_thrust_n'] == pytest.approx(required['required_n'])
                assert row['wet']['positive_w_each'] >= row['signed_fluid_work_w_each']
                assert row['signed_fluid_work_w_each'] > row['useful_w_each']
                assert row['period_s']*row['peak_stroke_m_s'] == pytest.approx(6*math.pi)
            assert hi['period_s'] == pytest.approx(lo['period_s']/4)
            assert hi['wet_and_air']['chemical_w'] == pytest.approx(64*lo['wet_and_air']['chemical_w'])


def test_direction_and_bank_overlap(result):
    side, fore = (result['shared_air']['low'][k] for k in ('sides', 'forward'))
    assert side['count'] == fore['count'] == 156
    assert side['area_m2'] < fore['area_m2'] < 15600
    assert side['mean_lever_m'] > fore['mean_lever_m']
    assert side['test_speed_m_s'] < fore['test_speed_m_s']
    # Shifting to the forward half adds 39 separated strips on either side.
    assert fore['area_m2']-side['area_m2'] == pytest.approx(78*100)
    row = result['rowing']['low']['paired']
    moment = .2*row['targets'][0]['mean_forward_n_each']*sum(
        1000*math.sin(math.tau*i/314) for i in range(40,118))
    assert row['yaw']['moment_n_m'][0] == pytest.approx(moment)


def test_disk_thrust_induced_work_and_inverse_drag(result):
    rho = result['reference']['density_kg_m3']
    for placement in ['forward', 'sides']:
        for shape, pair in result['shared_air'].items():
            bank = pair[placement]
            for row in bank['targets']:
                u, ud = row['air_speed_m_s'], row['disk_speed_m_s']
                assert row['thrust_n'] == pytest.approx(rho*bank['area_m2']*ud*2*(ud-u))
                assert row['induced_w'] == pytest.approx(row['thrust_n']*(ud-u))
                limit = row['max_drag_area_at_test_period_m2']
                if u == .4:
                    assert limit is None and bank['unloaded_speed_m_s'] < u
                    continue
                assert (result['shapes'][shape]['drag_area_m2'] <= limit) == (u <= bank['test_speed_m_s'])
                motion = m.cycle(limit/15600, 1.16, 1., .1,
                                 inflow=m.disk_ratio(limit, bank['area_m2']))
                assert math.pi*6/20*motion[0] == pytest.approx(u)


def test_spacing_scale_and_lag(result):
    rows = result['scale_at_test_period']
    assert [row['working'] for row in rows] == [18, 38, 78, 156, 314]
    assert rows[2]['speed_m_s']['edge_only'] == pytest.approx(rows[3]['speed_m_s']['edge_only'])
    assert rows[2]['speed_m_s']['low'] > rows[3]['speed_m_s']['low']
    for delays in result['timing_at_test_period'].values():
        speeds = [r['speed_m_s'] for r in delays]
        assert speeds[-1] == 0 and all(a > b for a, b in zip(speeds, speeds[1:]))


def test_numerical_refinement(result):
    fine = m.calc(samples=16000)
    for shape, cases in result['rowing'].items():
        for name, case in cases.items():
            other = fine['rowing'][shape][name]
            assert case['test_speed_m_s'] == pytest.approx(other['test_speed_m_s'], rel=2e-7)
            for row, refined in zip(case['targets'], other['targets']):
                for label in ['wet', 'wet_and_air']:
                    assert row[label]['chemical_w'] == pytest.approx(refined[label]['chemical_w'], rel=2e-6)
                    for key in ['peak_drive_n_each', 'peak_drive_w_each']:
                        assert row[label][key] == pytest.approx(refined[label][key], rel=2e-6)


def test_travelling_wave_spreads_load_without_adding_mean_thrust(result):
    for runs in result['rowing'].values():
        ref = runs['paired']
        groups = ref['phase_groups_at_first_target']
        for case in groups.values():
            assert case['mean_n'] == pytest.approx(ref['targets'][0]['total_thrust_n'], rel=1e-7)
        assert groups['1']['minimum_n'] < 0 < groups['6']['minimum_n']
        assert groups['1']['rms_about_mean_n'] > groups['2']['rms_about_mean_n'] > groups['6']['rms_about_mean_n']
        assert groups['6']['propagation_m_s'] == pytest.approx(3*groups['2']['propagation_m_s'])


def test_peak_includes_one_sided_loads_at_reversal():
    inputs = m.read_inputs()[0]['conditions']
    motion = m.cycle(5., 1.16, 1., .1)
    r = m.drive(motion, .1, 1.204, 10., 314, inputs, 60., 3.52e6)
    # High inertia puts the peak on the accelerating side of the closed stroke.
    inertia = (60+1.204*500)*r['peak_acceleration_m_s2']
    reversal = .5*1.204*100*1.16*.1**2
    assert r['wet_and_air']['peak_drive_n_each'] == pytest.approx(inertia+reversal, rel=1e-11)


def test_invalid_geometry_and_fractions():
    source, _, _ = m.read_inputs()
    with pytest.raises(ValueError):
        m.layout(2000., dict(source['conditions'], spacing_m=10), source['rowing']['paired'], 10.)
    with pytest.raises(ValueError):
        m.cycle(1., 1.16, .8, -.2)
    with pytest.raises(ValueError):
        m.cycle(1., 1.16, .8, .2, samples=9)
    with pytest.raises(ValueError):
        m.pitching(1., 2.2, 1., source['pitch']['water_fit'])
    with pytest.raises(ValueError):
        m.disk_ratio(10., 0.)
