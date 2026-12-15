"""Check a saved trajectory and export it in the movement lab's motion format."""
import numpy as np
import pinocchio as pin
from scipy.spatial.transform import Rotation

from humanities.dance import motion_io
from humanities.dance.motion import apart, pinmodel
from .dynamics import BODY, CONTACTS, MASS, PARTS, equations
from .stride import contact


def pose(model, q):
    """Embed the searched subspace in the full body, including locked joints."""
    z = pinmodel.neutral(model)
    z[:3] = q[:3]
    z[3:7] = Rotation.from_euler("y", q[3]).as_quat()

    def put(name, coord):
        j = model.getJointId(name)
        start = model.idx_qs[j]
        z[start:start+model.nqs[j]] = coord

    put("lumbar_rot", q[4])
    for i, side in enumerate("LR"):
        a, t, k, f = q[7+4*i:11+4*i]
        put(side+"_shoulder", Rotation.from_euler("y", q[5+i]).as_quat())
        put(side+"_hip", Rotation.from_euler("YXY", [f-q[3], a, t-f]).as_quat())
        put(side+"_knee", k)
        put(side+"_ankle", f-t-k)
        put(side+"_subtalar", a if side == "L" else -a)
    return z


def audit(a, result, path=None, provenance=None):
    if "q" not in result:
        return dict(status=result["status"])
    t, q, force = result["step"], result["q"], result["force"]
    dt = t/a.n
    n = len(q)
    assert n == 2*a.n and force.shape == (n, 10, 3)
    shift = np.zeros(q.shape[1])
    shift[int(a.side)] = 2*a.speed*t
    full = np.vstack((q[-1]-shift, q, q[0]+shift))
    m, limits = pinmodel.build(a.gravity)
    d = m.createData()
    distance = apart.SelfDistance(m)
    z = np.array([pose(m, k) for k in full])
    eq, joints = equations()
    loads = force.sum(axis=1)
    weight = MASS*a.gravity
    residuals, torque, work, centres, gaps, feet = [], [], [], [], [], []
    pin_errors, pin_strength, pin_positions, pin_rotations = [], [], [], []
    pattern = getattr(a, "pattern", None)
    if pattern is not None:
        # Combine the ankle and subtalar axes at their shared joint centre.
        # Match the segment-level power convention of the discrete equations.
        def axes(segment):
            ids = [m.getJointId(j["name"]) for j in PARTS[segment]["joints"]]
            return [i for jid in ids for i in range(m.idx_vs[jid], m.idx_vs[jid]+m.nvs[jid])]
        groups = [[axes(s+"_"+part) for part in ("thigh", "shank", "foot", "toes")] for s in "LR"]
        pin_leg_work = np.zeros(2)
    for i in range(n):
        err, share, points, c, watts, _ = eq(*full[i:i+3], dt, a.gravity, a.drag, force[i].T)
        residuals.append(np.array(err).ravel())
        torque.append(np.array(share).ravel())
        work.append(np.maximum(np.array(watts), 0).sum())
        prev, current, nxt = z[i:i+3]
        # Independent continuous-equation estimate using centred local tangent
        # velocities. Its disagreement measures sensitivity to time sampling.
        vp = pin.difference(m, current, prev)/dt
        vn = pin.difference(m, current, nxt)/dt
        velocity = (vn-vp)/2
        acceleration = (vp+vn)/dt
        # Local SE(3) log coordinates mix linear and angular velocities.
        # Use the actual translational differences at the free root.
        R = Rotation.from_quat(current[3:7]).as_matrix()
        velocity[:3] = R.T @ (nxt[:3]-prev[:3])/(2*dt)
        acceleration[:3] = R.T @ (nxt[:3]-2*current[:3]+prev[:3])/dt**2
        acceleration[:3] -= np.cross(velocity[3:6], velocity[:3])
        tau = pin.rnea(m, d, current, velocity, acceleration).copy()
        tau[:3] += R.T @ np.array([a.drag, 0., 0.])
        pin.computeJointJacobians(m, d, current)
        pin.updateFramePlacements(m, d)
        foot = []
        for key, load in zip(CONTACTS, force[i]):
            fid = m.getFrameId(key)
            foot.append(d.oMf[fid].translation.copy())
            jac = pin.getFrameJacobian(m, d, fid, pin.LOCAL_WORLD_ALIGNED)
            tau -= jac[:3].T @ load
        if pattern is not None:
            for side, leg in enumerate(groups):
                pin_leg_work[side] += sum(max(0., tau[j] @ velocity[j]) for j in leg)*dt
        pin_errors.append(np.r_[R @ tau[:3], R @ tau[3:6]])
        pin_strength.append(np.maximum(tau[6:]/limits["effort_lower"][6:],
                                       tau[6:]/limits["effort_upper"][6:]).max())
        centres.append(pin.centerOfMass(m, d, current).copy())
        gaps.append(distance.distances(current)[0].min())
        pin_positions.append([d.oMf[m.getFrameId(k)].translation.copy() for k in PARTS])
        pin_rotations.append([d.oMf[m.getFrameId(k)].rotation.copy() for k in PARTS])
        feet.append(foot)
        np.testing.assert_allclose(foot, np.array(points).T, atol=1e-9)
        np.testing.assert_allclose(centres[-1], np.array(c).ravel(), atol=1e-9)

    # The entire footprint, including unloading at one end and touchdown at
    # the other, must agree with its stationary floor anchors.
    feet = np.array(feet)
    anchor_error = 0.
    for i in range(n):
        for leg in (0, 1):
            sign = 1-2*leg
            if pattern is None:
                age = (i-leg*a.n) % n
                allowed = contact(a.family, age, a.m)
                origin = (i-age)*shift[:3]/n + [0, sign*result["b"], 0]
            else:
                allowed, origin = a.placement(i, leg, result)
            for pt in range(5):
                idx = 5*leg+pt
                if pt not in allowed:
                    assert np.linalg.norm(force[i, idx]) < 1e-6
                    continue
                p = BODY["contacts"][CONTACTS[idx]]
                local = np.array(p["pos"])+PARTS[p["segment"]]["origin"]
                local[1] -= sign*.082
                anchor_error = max(anchor_error, np.linalg.norm(feet[i, idx]-origin-local))
    fz = force[:, :, 2]
    shear = np.linalg.norm(force[:, :, :2], axis=2)
    active = fz > .01
    centres = np.array(centres)
    pin_errors = np.array(pin_errors)
    residuals = np.array(residuals)
    torque = np.abs(torque)
    r = dict(status=result["status"], step_s=t, step_m=t*a.speed, cadence_per_min=60/t,
             score=result["score"], work_J_kg_m=np.mean(work)/MASS/a.speed,
             flight_s=max(0, a.n-a.m)*dt, overlap_s=max(0, a.m-a.n)*dt,
             low_load_nodes=int(np.sum(loads[:, 2] < .05*weight-1e-4)),
             peak_weight=loads[:, 2].max()/weight, min_weight=loads[:, 2].min()/weight,
             vertical_cm=100*np.ptp(centres[:, 2]),
             com_height_m=centres[:, 2].mean(), lean_deg=np.degrees(q[:, 3].mean()),
             heel_deg=-np.degrees(q[0, 10]), toe_deg=np.degrees(q[a.m, 10]),
             torque_fraction=torque.max(), peak_joint=joints[np.argmax(torque.max(axis=0))],
             separation_mm=min(gaps)*1000, floor_min_mm=feet[:, :, 2].min()*1000,
             anchor_error_mm=anchor_error*1000, min_normal_N=fz.min(),
             friction=(shear[active]/fz[active]).max(),
             cone_error_N=np.maximum(0, shear-a.grip*fz).max(),
             balance_N=np.abs(residuals[:, :3]).max(),
             moment_Nm=np.abs(residuals[:, 3:]).max(),
             mean_force_error_N=np.max(np.abs(loads.mean(axis=0)-[a.drag, 0, weight])),
             pin_force_fraction=np.linalg.norm(pin_errors[:, :3], axis=1).max()/weight,
             pin_min_weight=(loads[:, 2]+pin_errors[:, 2]).min()/weight,
             pin_moment_Nm=np.linalg.norm(pin_errors[:, 3:], axis=1).max(),
             pin_torque_fraction=max(pin_strength))
    if pattern is not None:
        r["flight_s"] = (pattern.main_flight+pattern.short_flight)*dt
        r["overlap_s"] = pattern.overlap*dt
        r["pin_left_work_share"] = pin_leg_work[0]/pin_leg_work.sum()
        r["pin_leg_work_J_kg_m"] = pin_leg_work.sum()/(2*t*MASS*a.speed)
    errors = dict(balance=max(r["balance_N"], r["moment_Nm"], r["mean_force_error_N"]) > .002,
                  placement=max(r["anchor_error_mm"], -r["floor_min_mm"]) > .01,
                  friction=max(-r["min_normal_N"], r["cone_error_N"]) > .001,
                  strength=r["torque_fraction"] >= 1.-1e-6 or max(pin_strength) >= 1.,
                  overlap=min(gaps) < -.005,
                  support=a.m >= a.n and bool(r["low_load_nodes"]),
                  pin_support=a.m >= a.n and r["pin_min_weight"] <= 0)
    r["flags"] = [name for name, bad in errors.items() if bad]
    if path:
        import mujoco
        mj = mujoco.MjModel.from_xml_path(str(motion_io.BODY.with_name("dancer.xml")))
        convert = pinmodel.MujocoMap(m, mj)
        positions = np.array(pin_positions)
        rotations = np.array(pin_rotations)
        quat = Rotation.from_matrix(rotations.reshape(-1, 3, 3)).as_quat()[:, [3, 0, 1, 2]]
        mj_q = np.array([convert.to_mujoco(p) for p in z[1:-1]])
        forces = np.zeros((n, len(BODY["contacts"]), 3))
        for j, key in enumerate(CONTACTS):
            forces[:, list(BODY["contacts"]).index(key)] = force[:, j]
        motion_io.save_motion(path, np.arange(n)*dt, positions, quat.reshape(n, -1, 4),
                              centres, mj_q, dict(provenance or {}, **r),
                              forces[:, :, 2] > .01, forces)
    return r
