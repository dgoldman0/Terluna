"""The motion engine's body agrees with MuJoCo's, its shapes point limbs where their names say, and its timeline
carries the grammar's contact schedule. Runs in the dance environment (Pinocchio, Crocoddyl, MuJoCo); elsewhere it
skips."""
import math
import pickle

import numpy as np
import pytest

pin = pytest.importorskip('pinocchio')
pytest.importorskip('crocoddyl')
mujoco = pytest.importorskip('mujoco')

from humanities.dance import grammar as gr
from humanities.dance.body.model import MJCF_OUT
from humanities.dance.motion import realise as rz
from humanities.dance.motion.pinmodel import MujocoMap, build, neutral
from humanities.dance.motion.replay import actuator_map
import crocoddyl


@pytest.fixture(scope='module')
def models():
    m, b = build()
    mj = mujoco.MjModel.from_xml_path(str(MJCF_OUT))
    mj.dof_armature[:] = 0.0
    mj.dof_damping[:] = 0.0
    mj.jnt_limited[:] = 0
    mj.opt.density = 0.0          # no air: the optimiser's dynamics carry none
    mj.opt.viscosity = 0.0
    mj.opt.disableflags |= mujoco.mjtDisableBit.mjDSBL_CONTACT    # random poses can touch limb to limb
    return m, mj


def random_state(m, rng):
    q = neutral(m)
    q[:3] = rng.normal(size=3)
    q[2] = 5.0                    # well above the floor, so no contact enters the comparison
    for j in range(1, m.njoints):
        iq = m.idx_qs[j]
        if m.nqs[j] >= 4:
            o = 3 if m.nqs[j] == 7 else 0
            qq = rng.normal(size=4)
            q[iq + o:iq + o + 4] = qq / np.linalg.norm(qq)
        else:
            q[iq] = rng.uniform(-0.8, 0.8)
    return q, rng.normal(size=m.nv)


def test_pinocchio_and_mujoco_agree_on_kinematics_and_dynamics(models):
    m, mj = models
    d, md = m.createData(), mujoco.MjData(mj)
    mp, amap = MujocoMap(m, mj), actuator_map(m, mj)
    rng = np.random.default_rng(7)
    for _ in range(5):
        q, v = random_state(m, rng)
        pin.forwardKinematics(m, d, q, v)
        pin.updateFramePlacements(m, d)
        qpos, qvel = mp.to_mujoco(q, v)
        md.qpos[:], md.qvel[:] = qpos, qvel
        mujoco.mj_forward(mj, md)
        for name in ('pelvis', 'L_hand', 'R_toes', 'head'):
            bid = mujoco.mj_name2id(mj, mujoco.mjtObj.mjOBJ_XBODY, name)
            assert np.allclose(d.oMf[m.getFrameId(name)].translation, md.xpos[bid], atol=1e-9)
        ke = pin.computeKineticEnergy(m, d, q, v)
        M = np.zeros((mj.nv, mj.nv))
        mujoco.mj_fullM(mj, md, M)
        assert 0.5 * qvel @ M @ qvel == pytest.approx(ke, rel=1e-6)
        # The same torques give the same joint accelerations in free fall without gravity.
        m.gravity.linear[:] = 0.0
        mj.opt.gravity[:] = 0.0
        tau = np.zeros(m.nv)
        tau[6:] = rng.normal(size=m.nv - 6)
        a = pin.aba(m, d, q, v, tau)
        md.ctrl[:] = 0.0
        md.ctrl[amap] = tau[6:]
        mujoco.mj_forward(mj, md)
        _, a_mj = mp.from_mujoco(md.qpos, md.qacc)
        assert np.allclose(a[6:], a_mj[6:], rtol=1e-6, atol=1e-6 * np.abs(a[6:]).max())


def test_ball_targets_point_limbs_where_named():
    down = np.array([0.0, 0.0, -1.0])
    fwd = rz.ball_target(dict(elev=90, az=0), 1).toRotationMatrix() @ down
    assert np.allclose(fwd, [1, 0, 0], atol=1e-9)
    out_left = rz.ball_target(dict(elev=90, az=90), 1).toRotationMatrix() @ down
    out_right = rz.ball_target(dict(elev=90, az=90), -1).toRotationMatrix() @ down
    assert np.allclose(out_left, [0, 1, 0], atol=1e-9) and np.allclose(out_right, [0, -1, 0], atol=1e-9)
    up = rz.ball_target(dict(elev=180, az=0), 1).toRotationMatrix() @ down
    assert np.allclose(up, [0, 0, 1], atol=1e-9)
    # Turnout turns the left foot's toes outward, to the left.
    toes = rz.ball_target(dict(twist=45), 1).toRotationMatrix() @ np.array([1.0, 0, 0])
    assert toes[1] > 0.7


def test_shapes_mirror_between_sides():
    right = rz.shape_targets({'legs': 'arabesque_90'}, 'R')
    left = rz.shape_targets({'legs': 'arabesque_90'}, 'L')
    assert 'R_hip' in right and 'L_hip' in left
    r = right['R_hip'][1].toRotationMatrix() @ np.array([0, 0, -1.0])
    l_ = left['L_hip'][1].toRotationMatrix() @ np.array([0, 0, -1.0])
    assert r[0] < -0.9 and l_[0] < -0.9 and r[1] == pytest.approx(-l_[1], abs=1e-9)


def test_timeline_carries_the_contact_schedule():
    ph = gr.build('t', gr.motif(('plie_rise', 'R', {'depth_m': 0.12}), ('saute', 'R', {'rise_m': 0.5})))
    nodes = rz.timeline(ph.placed)
    flight = [n for n in nodes if not n.contacts]
    assert flight and len(flight) * rz.DT == pytest.approx(gr.flight_s(0.5), abs=2 * rz.DT)
    # One landing from the air, on both feet; the heels coming down from the rise are landings of their own.
    from_air = [n for k, n in enumerate(nodes) if n.landing and k > 0 and not nodes[k - 1].contacts]
    assert len(from_air) == 1 and set(from_air[0].landing) == {'L', 'R'}
    heels = [n for k, n in enumerate(nodes) if n.landing and k > 0 and nodes[k - 1].contacts]
    assert all(set(nodes[nodes.index(n) - 1].contacts.values()) == {'ball'} for n in heels)


def test_the_whole_phrase_is_scheduled_on_contacts_that_can_do_it():
    ph = gr.first_phrase()
    nodes = rz.timeline(ph.placed, finish_s=1.0)
    for n in nodes:
        if n.phase == 'turn':
            # A turn stands on one pivoting foot; the other foot touches down only to push.
            assert 'pivot' in n.contacts.values(), n.t
    # Two feet held without swivel never turn the body more than the hips can twist between them.
    run, yaw0 = False, 0.0
    for n in nodes:
        held = len(n.contacts) == 2 and all(k in ('flat', 'ball') for k in n.contacts.values())
        if held and not run:
            yaw0 = n.yaw
        if held:
            assert abs(n.yaw - yaw0) < math.radians(70), n.t
        run = held
    fall = [n for n in nodes if n.unit == 'long_fall' and n.phase == 'fall']
    assert fall[0].contacts == {'L': 'flat'} and fall[-1].contacts == {'L': 'ball'}
    whirl = [n for n in nodes if n.unit == 'whirl' and n.phase == 'turn']
    assert sum(1 for n in whirl if n.landing) == 3          # a push each revolution
    last = nodes[-1]
    assert last.phase == 'hold' and set(last.contacts.values()) == {'flat', 'knee'} and not last.com_vel.any()


def test_footholds_are_planned_for_the_whole_phrase():
    ph = gr.first_phrase()
    nodes = rz.timeline(ph.placed, finish_s=1.0)
    prob = rz.Problem(nodes)
    prob.plan()
    for i, n in enumerate(nodes):
        for fid, M in prob.node_targets[i].items():
            p = M.translation if isinstance(M, pin.SE3) else M
            assert abs(p[2]) < 1e-9 and np.linalg.norm(p[:2] - n.com) < 0.8, (n.t, prob.model.frames[fid].name)
    # The whirl's pivot sits under the centre of mass it turns about.
    i = next(k for k, n in enumerate(nodes) if n.unit == 'whirl' and n.phase == 'turn')
    pivot = next(M for f, M in prob.node_targets[i].items())
    assert np.linalg.norm(pivot[:2] - nodes[i].com) < 0.02


def _planned(ph, finish_s=0.0):
    nodes = rz.timeline(ph.placed, finish_s=finish_s)
    prob = rz.Problem(nodes)
    prob.plan()
    return nodes, prob


def _ball(prob, i, side):
    """The planned place of a foot's ball at node i, whatever kind of contact holds it."""
    kind = prob.nodes[i].contacts[side]
    M = prob.placed_at[i][(side, kind)]
    return (M * pin.SE3(np.eye(3), prob.toes_ahead[side]) if kind == 'flat' else M).translation[:2]


def _facing(M):
    return math.atan2(M.rotation[1, 0], M.rotation[0, 0])


def _turned(angle):
    """An angle's size with whole revolutions taken out."""
    return abs((angle + math.pi) % (2 * math.pi) - math.pi)


def test_a_turn_begun_from_a_foot_already_down_is_prepared_in_fourth_over_its_pivot():
    """Until 3 December only a turn landed into from the air was prepared: begun from a foot on the floor, a whirl
    was planned with its centre of mass 19 to 34 cm from its pivot, the free foot across the standing leg, and the
    turning foot facing where the dancer would face mid-turn. Such whirls gave no solution or a turn that failed its
    checks (humanities/dance/veil/README.md)."""
    pdb = ('pas_de_bourree', 'L', {'step_s': 0.35})
    whirl = lambda side, revs: ('whirl', side, dict(revolutions=revs, rev_per_s=0.45))
    carry = ('port_de_bras', 'R', {'seconds': 2.0, 'path': ['second', 'first']})
    cases = {'two revolutions from a pas de bourree': [pdb, whirl('R', 2)],
             'three revolutions from a pas de bourree': [pdb, whirl('R', 3)],
             'from standing on both feet': [whirl('R', 3)],
             'a turn back': [pdb, whirl('R', 3), carry, whirl('L', 3)]}
    for name, items in cases.items():
        nodes, prob = _planned(gr.build(name, gr.motif(*items)))
        starts = [k for k in range(1, len(nodes)) if nodes[k].phase == 'turn' and nodes[k - 1].phase != 'turn']
        assert len(starts) == sum(1 for u, _, _ in items if u == 'whirl'), name
        for k in starts:
            side = next(sd for sd, kind in nodes[k].contacts.items() if kind == 'pivot')
            free = gr.other(side)
            # the turn begins with the centre of mass over its pivot
            assert np.linalg.norm(nodes[k].com - prob.placed_at[k][(side, 'pivot')].translation[:2]) < 1e-3, name
            prep = [j for j in range(k) if nodes[j].phase_id == nodes[k - 1].phase_id]
            stepped = [j for j in prep if nodes[j].landing]
            if stepped:
                # a foot stepped into the preparation: the feet stand in fourth, the free foot's ball behind and
                # beside the turning foot's, on the free foot's own side
                j, yaw = stepped[0], nodes[stepped[0]].yaw
                d = rz.rz(-yaw)[:2, :2] @ (_ball(prob, j, free) - _ball(prob, j, side))
                assert np.allclose(d, [rz.FOURTH_M[0], (1 if free == 'L' else -1) * rz.FOURTH_M[1]], atol=1e-6), name
                step = nodes[j].landing[0]
                assert _turned(_facing(prob.placed_at[j][(step, nodes[j].contacts[step])]) - yaw) < 1e-6, name
            # the turning foot, if it landed on its own before the turn, faces as the dancer faced then
            landed = [j for j in range(k) if nodes[j].landing == [side] and len(nodes[j].contacts) == 1]
            if landed:
                j = landed[-1]
                assert _turned(_facing(prob.placed_at[j][(side, nodes[j].contacts[side])]) - nodes[j].yaw) < 1e-6, name


def test_the_composed_whirl_is_prepared_as_it_was_and_the_air_studys_last_landing_is_set_under_the_dancer():
    # The composed phrase lands into its whirl from the air on both feet: that plan is the one its solved motion has.
    nodes, prob = _planned(gr.canopy_and_salto(), finish_s=1.0)
    k = next(i for i, n in enumerate(nodes) if n.unit == 'whirl')
    feet = {sd: prob.placed_at[k][(sd, 'flat')] for sd in 'LR'}
    assert np.allclose(feet['L'].translation[:2], [9.402, 5.163], atol=1e-3)
    assert np.allclose(feet['R'].translation[:2], [9.615, 4.836], atol=1e-3)
    assert round(math.degrees(_facing(feet['L']))) == round(math.degrees(_facing(feet['R']))) == 83
    t = next(i for i, n in enumerate(nodes) if n.unit == 'whirl' and n.phase == 'turn')
    assert np.allclose(prob.placed_at[t][('L', 'pivot')].translation[:2], [9.415, 5.275], atol=1e-3)
    # The air study's flat spin lands on one foot that then pivots through the spiral descent. That foot was planned
    # half a metre from her and facing backward (the middle of its stay falls mid-turn); it is set under her now.
    nodes, prob = _planned(gr.air_study(), finish_s=1.0)
    k = next(i for i, n in enumerate(nodes) if n.unit == 'spiral_descent' and n.phase == 'turn')
    side = next(sd for sd, kind in nodes[k].contacts.items() if kind == 'pivot')
    j = max(i for i in range(k) if side in nodes[i].landing)
    M = prob.placed_at[j][(side, nodes[j].contacts[side])]
    assert np.linalg.norm(M.translation[:2] - nodes[j].com) < 0.15
    assert _turned(_facing(M) - nodes[j].yaw) < math.radians(1.0)
    assert np.linalg.norm(nodes[k].com - prob.placed_at[k][(side, 'pivot')].translation[:2]) < 1e-3


def test_a_sketch_carries_the_body_through_the_plan_without_solving(tmp_path):
    import json
    from humanities.dance.motion import sketch as sk
    ph = gr.build('a sketch', gr.motif(('port_de_bras', 'R', {'seconds': 2.0, 'path': ['bras_bas', 'second']}),
                                       ('whirl', 'R', dict(revolutions=3, rev_per_s=0.45))))
    r = sk.sketch(ph, tmp_path / 'whole.npz', finish_s=1.0)
    M = np.load(tmp_path / 'whole.npz', allow_pickle=True)
    meta = json.loads(str(M['meta']))
    assert meta['kind'] == 'sketch' and 'No dynamics' in meta['evidence'] and r['frames'] == len(M['time'])
    assert M['time'][0] == 0.0 and M['time'][-1] == pytest.approx(ph.duration + 1.0, abs=0.05)
    names = [str(n) for n in M['segments']]
    w, x, y, z = M['seg_quat'][:, names.index('pelvis')].T
    turned = np.unwrap(np.arctan2(2 * (w * z + x * y), 1 - 2 * (y * y + z * z))) / (2 * math.pi)
    assert abs(turned[-1] - turned[0]) == pytest.approx(3.0, abs=0.05)              # the plan's three revolutions
    assert np.abs(np.diff(M['seg_pos'], axis=0)).max() < 0.12                      # no segment snaps between frames
    nodes, prob = _planned(ph, finish_s=1.0)
    k = next(i for i, n in enumerate(nodes) if n.phase == 'turn')
    pivot = prob.placed_at[k][(next(iter(nodes[k].contacts)), 'pivot')].translation[:2]
    turning = (M['time'] > nodes[k].t + 0.5) & (M['time'] < nodes[k].t + 5.0)
    assert np.linalg.norm(M['com'][turning][:, :2] - pivot, axis=1).max() < 0.03   # she turns over her pivot
    # cut with a run-in before a unit, the file's time starts at the cut
    c = sk.sketch(ph, tmp_path / 'cut.npz', finish_s=1.0, cut=('whirl', 1.0))
    start = next(p.t0 for p in ph.placed if p.unit == 'whirl') - 1.0
    assert c['span_s'][0] == pytest.approx(start, abs=0.02) and c['seconds'] == pytest.approx(r['seconds'] - start, abs=0.05)


def test_pivot_friction_opposes_the_swivel_with_exact_velocity_derivatives():
    m, _ = build()
    state = crocoddyl.StateMultibody(m)
    fid = m.getFrameId('R_toesole')
    act = rz.PivotFriction(state, [fid])
    rng = np.random.default_rng(5)
    q, v = neutral(m), rng.normal(size=m.nv) * 0.5
    x, u = np.concatenate([q, v]), np.zeros(m.nv - 6)
    d = act.createData()
    act.calc(d, x, u)
    act.calcDiff(d, x, u)
    jz = pin.computeFrameJacobian(m, m.createData(), q, fid, pin.LOCAL_WORLD_ALIGNED)[5]
    w = jz @ v
    assert np.sign(jz @ d.tau) == -np.sign(w)                # the floor's moment works against the swivel
    eps, num = 1e-6, np.zeros((m.nv, m.nv))
    for k in range(m.nv):
        v2 = v.copy()
        v2[k] += eps
        d2 = act.createData()
        act.calc(d2, np.concatenate([q, v2]), u)
        num[:, k] = (d2.tau - d.tau) / eps
    assert np.allclose(d.dtau_dx[:, m.nv:], num, atol=1e-4)


def test_the_posed_body_places_its_joints_as_the_engine_does():
    from humanities.dance.body import pose
    m, _ = build()
    d = m.createData()
    shape = dict(legs='star_air', arms='high_v', torso='spiral', head='lifted')
    node = rz.Node(t=0.0, contacts={}, targets=rz.shape_targets({**rz.CARRIAGE, **shape}, 'R'), com=np.zeros(2))
    q = rz.Problem.__new__(rz.Problem)
    q.model, q.q0 = m, neutral(m)
    qq = rz.Problem.reference_q(q, node)
    qq[:3] = 0.0
    pin.framesForwardKinematics(m, d, qq)
    fr = pose.frames(pose.joint_values(shape, 'R'))
    for seg in ('L_hand', 'R_toes', 'head', 'L_shank'):
        R, p = fr[seg]
        assert np.allclose(d.oMf[m.getFrameId(seg)].translation, p, atol=1e-9), seg
        assert np.allclose(d.oMf[m.getFrameId(seg)].rotation, R, atol=1e-9), seg


def _aerial(sequence):
    nodes = rz.timeline(gr.build('figure', gr.motif(*sequence)).placed, finish_s=1.0)
    return nodes, rz.Problem(nodes)


def test_aerial_figures_plan_one_whole_turn_on_the_momentum_their_shapes_need():
    # A backward hanging salto: the pelvis turns once backward about its lateral axis and lands upright; the planned
    # angular momentum is the whole turn over the integral of dt / I through the figure's shapes.
    nodes, prob = _aerial([('hanging_salto', 'R', {'rise_m': 1.6})])
    (plan,) = prob.air_plans
    flight = [n for n in nodes if n.R_air is not None]
    assert plan['air']['somersault'] == -1.0
    first, last = flight[0].R_air, flight[-1].R_air
    assert np.allclose(first, rz.rz(flight[0].yaw), atol=1e-9)
    assert math.degrees(np.linalg.norm(pin.log3(last.T @ rz.rz(flight[-1].yaw)))) < 10.0
    mid = flight[len(flight) // 2].R_air
    assert mid[2, 2] < -0.9                                     # upside down at the middle of the flight
    data = prob.model.createData()
    integral = 0.0
    for n in flight:
        q = prob.reference_q(n)
        q[:3], q[3:7] = 0.0, [0.0, 0.0, 0.0, 1.0]
        pin.ccrba(prob.model, data, q, np.zeros(prob.model.nv))
        integral += rz.DT / data.Ig.inertia[1, 1]
    L = np.array(plan['angular_momentum_N_m_s'])
    assert L[1] == pytest.approx(-2 * math.pi / integral, abs=0.01) and abs(L[0]) < 1e-9 and abs(L[2]) < 1e-9
    # Within what the envelope says a lunar take-off can give (37 N m s), and the take-off may lean into it.
    assert 5.0 < abs(L[1]) < 37.0
    k = nodes.index(flight[0])
    assert all(n.lean_free for n in nodes[k - int(round(rz.LEAN_FREE_S / rz.DT)):k])


def test_the_corkscrew_twists_once_and_the_flat_spin_lies_flat_about_the_vertical():
    nodes, prob = _aerial([('corkscrew', 'R', {'rise_m': 1.6, 'twists': 1})])
    flight = [n for n in nodes if n.R_air is not None]
    assert prob.air_plans[0]['air']['twist'] == -1.0
    assert math.degrees(np.linalg.norm(pin.log3(flight[-1].R_air.T @ rz.rz(flight[-1].yaw)))) < 10.0
    nodes, prob = _aerial([('flat_spin', 'R', {'rise_m': 2.3, 'speed_m_s': 0.5})])
    (plan,) = prob.air_plans
    L = np.array(plan['angular_momentum_N_m_s'])
    assert abs(L[0]) < 1e-9 and abs(L[1]) < 1e-9 and 10.0 < abs(L[2]) < 25.0     # the grip's 25 N m s at most
    flight = [n for n in nodes if n.R_air is not None]
    mid = flight[len(flight) // 2]
    assert math.degrees(math.acos(mid.R_air[2, 2])) == pytest.approx(rz.FLAT_PITCH_DEG, abs=0.5)
    assert flight[0].R_air[2, 2] > 0.99 and flight[-1].R_air[2, 2] > 0.99


def test_phrases_without_aerial_figures_plan_no_attitude_and_start_each_flight_on_its_arc():
    nodes = rz.timeline(gr.first_phrase().placed, finish_s=1.0)
    prob = rz.Problem(nodes)
    assert prob.air_plans == [] and not any(n.lean_free or n.R_air is not None for n in nodes)
    # Every flight node, and only a flight node, carries its height on the ballistic arc for the warm start: it rises
    # from the take-off, peaks at the middle of the flight and comes back down.
    assert all((n.z_rel is not None) == (n.phase == 'flight') for n in nodes)
    flight = [n for n in nodes if n.phase == 'flight']
    assert flight
    for n in flight:
        tau = n.air_frac * n.flight_s
        assert n.z_rel == pytest.approx(0.5 * gr.G * tau * (n.flight_s - tau)) and n.z_rel >= 0.0


def test_self_distance_measures_the_capsules_it_keeps_apart():
    """The pairs kept apart (the legs, the arms, each arm and the head) are measured as the distance between their
    capsules' surfaces, here at rest against the capsules placed from body.json directly."""
    from humanities.dance.motion.apart import SelfDistance, capsules, closest
    from humanities.dance.motion_io import body_spec
    m, _ = build()
    sd = SelfDistance(m)
    d = sd.distances(neutral(m))[0]
    spec = body_spec()
    origin = {s['name']: np.array(s['origin'], float) for s in spec['segments']}
    caps = capsules(spec)
    for (g, s1, s2), dk in zip(sd.prs, d):
        (a1, b1, r1), (a2, b2, r2) = caps[s1], caps[s2]
        P1, Q1, P2, Q2 = (np.array([v]) for v in (origin[s1] + a1, origin[s1] + b1, origin[s2] + a2, origin[s2] + b2))
        s, t = closest(P1, Q1, P2, Q2)
        ref = np.linalg.norm(P1 + s[:, None] * (Q1 - P1) - P2 - t[:, None] * (Q2 - P2)) - r1 - r2
        assert dk == pytest.approx(ref, abs=1e-9)
    assert len(sd.prs) == 24 and d.min() > 0.0                       # at rest no pair touches


def test_self_distance_derivatives_match_finite_differences():
    """In a random pose the analytic derivative of every pair's distance (each closest point's velocity Jacobian
    along the unit vector between the points) matches finite differences in the configuration's tangent space."""
    from humanities.dance.motion.apart import SelfDistance
    m, _ = build()
    sd = SelfDistance(m)
    rng = np.random.default_rng(11)
    q = pin.integrate(m, neutral(m), rng.normal(size=m.nv) * 0.4)
    d, J = sd.jacobian(q)
    eps, num = 1e-7, np.zeros_like(J)
    for k in range(m.nv):
        e = np.zeros(m.nv)
        e[k] = eps
        num[:, k] = (sd.distances(pin.integrate(m, q, e))[0] - sd.distances(pin.integrate(m, q, -e))[0]) / (2 * eps)
    assert np.allclose(J, num, atol=1e-5)


def test_the_barrier_follows_the_body_between_nodes():
    """With an interval T between nodes the residual also measures each distance on the path from the node before,
    which the integrator's step and the motion file's interpolation both take along the node's velocity: q integrated
    back along v for T/4, T/2 and 3T/4 (a fast shin can slide through a standing one between two nodes). Those are the
    configurations pin.interpolate gives between the node before and this one, and the derivatives in the
    configuration and the velocity match finite differences."""
    from humanities.dance.motion.apart import ResidualApart, SelfDistance
    m, _ = build()
    state = crocoddyl.StateMultibody(m)
    T = 0.025
    res = ResidualApart(state, m.nv - 6, interval=T)
    rng = np.random.default_rng(3)
    q = pin.integrate(m, neutral(m), rng.normal(size=m.nv) * 0.4)
    v = rng.normal(size=m.nv)
    x = np.concatenate([q, v])

    def r(x):
        d = res.createData(crocoddyl.DataCollectorMultibody(m.createData()))
        res.calc(d, x)
        return d.r.copy(), d

    r0, data = r(x)
    res.calcDiff(data, x)
    sd, n = SelfDistance(m), res.n
    q_before = pin.integrate(m, q, -T * v)                       # the node before, which the step took here along v
    assert np.allclose(r0[:n], sd.distances(q)[0])
    assert np.allclose(r0[2 * n:3 * n], sd.distances(pin.interpolate(m, q_before, q, 0.5))[0], atol=1e-9)
    eps, num = 1e-6, np.zeros((len(r0), 2 * m.nv))
    for k in range(2 * m.nv):
        dx = np.zeros(2 * m.nv)
        dx[k] = eps
        num[:, k] = (r(state.integrate(x, dx))[0] - r(state.integrate(x, -dx))[0]) / (2 * eps)
    assert np.allclose(data.Rx, num, atol=1e-5)



def test_landing_impulses_keep_the_cone_and_cost_the_centre_of_mass_only_with_exact_flights():
    ph = gr.build('Hanging Salto', gr.motif(('hanging_salto', 'R', {'rise_m': 1.6})))
    nodes = rz.timeline(ph.placed, finish_s=0.5)
    # The salto lands on the balls of both feet, sinks on them into its deep bend and rises on them, then lowers its
    # heels: two landings, from the air and from the ball.
    i = next(k for k, n in enumerate(nodes) if n.landing and k > 0 and not nodes[k - 1].contacts)
    assert set(nodes[i].contacts.values()) == {'ball'} and set(nodes[i].landing) == {'L', 'R'}
    heels = next(k for k in range(i + 1, len(nodes)) if nodes[k].landing)
    on_balls = gr.absorb_s(gr.takeoff(1.6), 0.35) + gr.rise_s(0.37)
    assert set(nodes[heels].contacts.values()) == {'flat'} and (heels - i) * rz.DT == pytest.approx(on_balls, abs=rz.DT)
    assert rz.RK4_ON == ('flight',)                       # flights integrate with Runge-Kutta by default
    old = rz.RK4_ON
    try:
        for on, with_com in (((), False), (('flight',), True)):
            rz.RK4_ON = on
            prob = rz.Problem(nodes)
            prob.plan()
            ms = prob.running(i, i + 1)
            imp = ms[0][1]
            assert isinstance(imp, crocoddyl.ActionModelImpulseFwdDynamics)
            names = set(imp.costs.costs.todict())
            assert {'L_impulse_cone', 'R_impulse_cone'} <= names
            assert ('impulse_com' in names) == with_com
            flights = [k for k, n in enumerate(nodes) if not n.contacts]
            assert all(prob.rk4_node(k) == bool(on) for k in flights)
            assert not prob.rk4_node(heels + 5)                  # a stance node stays Euler unless 'landing' is named
    finally:
        rz.RK4_ON = old


def test_the_flight_integrators_order_is_a_switch_with_fourth_order_by_default():
    ph = gr.build('Hanging Salto', gr.motif(('hanging_salto', 'R', {'rise_m': 1.6})))
    nodes = rz.timeline(ph.placed, finish_s=0.5)
    k = next(i for i, n in enumerate(nodes) if not n.contacts)
    assert rz.RK_ORDER == 4
    old = rz.RK_ORDER
    try:
        for order in (2, 3, 4):
            rz.RK_ORDER = order
            prob = rz.Problem(nodes)
            prob.plan()
            (i, m), = prob.running(k, k + 1)
            assert isinstance(m, crocoddyl.IntegratedActionModelRK) and m.ni == order
    finally:
        rz.RK_ORDER = old


def test_landing_loads_are_costed_from_touchdown_through_the_stroke_in_earth_weights():
    ph = gr.build('Hanging Salto', gr.motif(('hanging_salto', 'R', {'rise_m': 1.6})))
    nodes = rz.timeline(ph.placed, finish_s=0.5)
    i = next(k for k, n in enumerate(nodes) if n.landing and k > 0 and not nodes[k - 1].contacts)
    last = i + round(rz.LANDING_LOAD_S / rz.DT) - 1
    old = rz.RK4_ON, rz.LANDING_FORCE_WEIGHT
    try:
        rz.LANDING_FORCE_WEIGHT = old[1] or 1.0
        prob = rz.Problem(nodes)
        # From the touchdown through LANDING_LOAD_S, never in the take-off's stance or in the air.
        loaded = [k for k in range(len(nodes)) if prob.landing_load(k)]
        assert loaded == list(range(i, last + 1)) and last + 1 < len(nodes)
        prob.plan()
        ms = [(k, m) for k, m in prob.running(i, i + 1) if not isinstance(m, crocoddyl.ActionModelImpulseFwdDynamics)]
        k, m = ms[0]
        costs = m.differential.costs.costs.todict()
        assert {'L_load', 'R_load'} <= set(costs)
        assert costs['L_load'].weight == rz.LANDING_FORCE_WEIGHT
        assert not any('load' in c for c in prob.terminal(i).differential.costs.costs.todict())
        # Each foot's cost is half the square of its push on the floor in the body's Earth weights.
        d = m.createData()
        m.calc(d, prob.state_at(i), np.zeros(m.nu))
        forces = d.differential.multibody.contacts.contacts.todict()
        for side in 'LR':
            fz = next(c.f.linear[2] for name, c in forces.items() if name.startswith(side))
            assert d.differential.costs.costs.todict()[f'{side}_load'].cost == pytest.approx(
                0.5 * (fz / (rz.env.MASS_KG * rz.env.G_E)) ** 2, rel=1e-9)
        # The touchdown's impulse carries the same load, as its push spread over one node, with exact derivatives: the
        # impulse model computes its forces' derivatives, without which its costs on them carry no gradient.
        imp = prob.running(i, i + 1)[0][1]
        assert isinstance(imp, crocoddyl.ActionModelImpulseFwdDynamics)
        assert imp.costs.costs.todict()['L_impulse_load'].weight == pytest.approx(rz.LANDING_FORCE_WEIGHT / rz.DT)
        x = prob.state_at(i)
        x[prob.model.nq + 2] = -2.0                          # arriving downward
        di = imp.createData()
        imp.calc(di, x, np.zeros(0))
        imp.calcDiff(di, x, np.zeros(0))

        def load(xx):
            dd = imp.createData()
            imp.calc(dd, xx, np.zeros(0))
            return dd.costs.costs.todict()['L_impulse_load'].cost

        dx = np.zeros(prob.state.ndx)
        dx[prob.model.nv + 2] = 1e-6
        numeric = (load(prob.state.integrate(x, dx)) - load(prob.state.integrate(x, -dx))) / 2e-6
        analytic = di.costs.costs.todict()['L_impulse_load'].Lx[prob.model.nv + 2]
        assert abs(numeric) > 1e-9 and analytic == pytest.approx(numeric, rel=1e-4)    # (0.6 N s / 539 N)^2 is small
        rz.RK4_ON = ()                                       # on Euler's step a landing could float down instead
        assert not any(prob.landing_load(k) for k in range(len(nodes)))
    finally:
        rz.RK4_ON, rz.LANDING_FORCE_WEIGHT = old


def test_a_windowed_solve_stopped_and_resumed_from_its_checkpoint_matches_one_never_stopped(tmp_path):
    ph = gr.build('t', gr.motif(('plie_rise', 'R', {'depth_m': 0.12})))

    def solve(log=None, checkpoint=None):
        prob = rz.Problem(rz.timeline(ph.placed))
        return rz.solve_windows(prob, window_s=0.75, step_s=0.5, maxiter=1, log=log, checkpoint=checkpoint)

    class Stop(Exception):
        pass

    def stop_after_two(report, seen=[]):
        seen.append(report)
        if len(seen) == 2:
            raise Stop

    whole = solve()
    path = tmp_path / 'windows.pkl'
    with pytest.raises(Stop):
        solve(log=stop_after_two, checkpoint=path)
    resumed = solve(checkpoint=path)
    assert len(resumed.records) == len(whole.records) > 0
    for p, q in zip(whole.records, resumed.records):
        assert p['node'] == q['node'] and np.allclose(p['x'], q['x'], rtol=1e-9, atol=1e-12)
        assert np.allclose(p['u'], q['u'], rtol=1e-9, atol=1e-9)
    assert resumed.cost == pytest.approx(whole.cost, rel=1e-9)
    # A checkpoint made under other settings is not taken up: the solve starts afresh.
    old = rz.LANDING_FORCE_WEIGHT
    try:
        rz.LANDING_FORCE_WEIGHT = old + 1.0
        prob = rz.Problem(rz.timeline(ph.placed))
        assert rz.window_key(prob, 0.75, 0.5, 1) != pickle.loads(path.read_bytes())['key']
    finally:
        rz.LANDING_FORCE_WEIGHT = old
