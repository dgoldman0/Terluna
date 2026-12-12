"""Discrete inverse dynamics of strides on the motion lab's articulated body.

Each link is a collection of masses with second moment C about its centre.
The discrete acceleration of each mass is its centred second difference.
Taking moments gives the rotational term below, including gyroscopic torque.
"""
from functools import lru_cache

import casadi as ca
import numpy as np

from humanities.dance.motion_io import body_spec

BODY = body_spec()
PARTS = {s["name"]: s for s in BODY["segments"]}
MASS = sum(s["mass_kg"] for s in PARTS.values())
POINTS = ("heel_m", "heel_l", "ball_m", "ball_l", "toe")
CONTACTS = [side + "_" + p for side in "LR" for p in POINTS]
NQ = 15


def rot(axis, angle):
    a = ca.skew(ca.DM(axis))
    return ca.DM.eye(3) + ca.sin(angle) * a + (1 - ca.cos(angle)) * (a @ a)


def pitch(angle):
    return rot([0, 1, 0], angle)


def frame(q):
    """Pelvis xyz, forward lean, lumbar yaw, two shoulder pitches, then
    abduction, thigh pitch, knee flexion and absolute sole pitch on each side.
    The abduction axis turns with sole pitch so the foot never banks or yaws.
    """
    torso = pitch(q[3])
    twisted = torso @ rot([0, 0, 1], q[4])
    orientations = {"pelvis": torso, "abdomen": twisted}
    for i, side in enumerate("LR"):
        a, t, k, f = ca.vertsplit(q[7+4*i:11+4*i])
        leg = pitch(f) @ rot([1, 0, 0], a) @ pitch(t-f)
        orientations.update({side+"_upper_arm": twisted @ pitch(q[5+i]),
                             side+"_thigh": leg, side+"_shank": leg @ pitch(k),
                             side+"_foot": pitch(f)})
    xyz, r, com = {}, {}, {}
    for name, s in PARTS.items():
        parent = s["parent"]
        xyz[name] = q[:3] if parent is None else xyz[parent] + r[parent] @ ca.DM(s["offset"])
        r[name] = orientations[name] if name in orientations else r[parent]
        com[name] = xyz[name] + r[name] @ ca.DM(s["com"])
    return xyz, r, com


def vee(m):
    return ca.vertcat(m[2, 1]-m[1, 2], m[0, 2]-m[2, 0], m[1, 0]-m[0, 1])


@lru_cache(maxsize=1)
def equations():
    p, q, u = [ca.SX.sym(key, NQ) for key in ("previous", "pose", "next")]
    dt, gravity, drag = [ca.SX.sym(k) for k in ("dt", "g", "resistance")]
    loads = ca.SX.sym("loads", 3, len(CONTACTS))
    _, rp, cp = frame(p)
    x, r, c = frame(q)
    _, ru, cu = frame(u)
    forces, moments, centres = {}, {}, []
    for name, s in PARTS.items():
        mass = s["mass_kg"]
        centres.append(c[name] * mass / MASS)
        force = mass * ((cu[name]-2*c[name]+cp[name])/dt**2 + ca.vertcat(0, 0, gravity))
        inertia = np.array(s["inertia_kg_m2"])
        second = ca.diag(ca.DM(inertia.sum()/2-inertia))
        moment = vee((ru[name]+rp[name]) @ second @ r[name].T) / dt**2
        forces[name] = force
        moments[name] = moment + ca.cross(c[name]-x[name], force)
    # Constant resistance at the pelvis, along x. Zero in the gravity controls.
    forces["pelvis"] += ca.vertcat(drag, 0, 0)
    points = []
    for i, key in enumerate(CONTACTS):
        pt = BODY["contacts"][key]
        name = pt["segment"]
        arm = r[name] @ ca.DM(pt["pos"])
        points.append(x[name]+arm)
        forces[name] -= loads[:, i]
        moments[name] -= ca.cross(arm, loads[:, i])

    # Accumulate distal loads toward the root, including at locked joints.
    ratios, watts, names = [], [], []
    for name, s in reversed(list(PARTS.items())):
        parent = s["parent"]
        if parent is None:
            continue
        local = r[name].T @ moments[name]
        # All joints here have one moving axis or are balls except the ankle.
        # Resolve each hinge about its own axis, including the subtalar tilt.
        for j in s["joints"]:
            key = j["name"]
            if j["kind"] == "ball":
                tau = ca.vertsplit(local)
                limits = [(a, a) for a in j["torque_nm"]]
            else:
                axis = ca.DM(j["axis"])
                if key.endswith("_ankle"):
                    i = 0 if key.startswith("L") else 1
                    axis = rot([1, 0, 0], q[7+4*i]) @ axis
                tau = [ca.dot(axis, local)]
                limits = [j["torque_nm"]]
            for k, (t, (lo, hi)) in enumerate(zip(tau, limits)):
                ratios.append(ca.if_else(t > 0, t/hi, t/lo))
                names.append(key + ("_xyz"[1+k] if len(tau) == 3 else ""))
        # Power of the resultant moment at the connection, summed across axes.
        def omega(link):
            return vee((ru[link]-rp[link]) @ r[link].T)/(4*dt)
        watts.append(ca.dot(moments[name], omega(name)-omega(parent)))
        forces[parent] += forces[name]
        moments[parent] += moments[name]+ca.cross(x[name]-x[parent], forces[name])
    residual = ca.vertcat(forces["pelvis"], moments["pelvis"])
    func = ca.Function("balance", [p, q, u, dt, gravity, drag, loads],
                       [residual, ca.vertcat(*ratios), ca.horzcat(*points), sum(centres),
                        ca.vertcat(*watts), x["L_shank"][1]-x["R_shank"][1]])
    return func, names
