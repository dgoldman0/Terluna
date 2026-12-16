"""Vertical motion relative to a still free surface. Lengths in m, time in s.

The state is the centre of mass, never a moving anatomical landmark.
Each prescribed extension changes the submerged volume and marker positions.
"""
from dataclasses import dataclass
from functools import lru_cache
import json
from math import pi, sin, sqrt
from pathlib import Path

from shared.constants import MOON_SURFACE_GRAVITY, STANDARD_GRAVITY

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BODY = ROOT / "humanities/dance/body/body.json"
AIR = ROOT / "humanities/dance/worlds.json"
JUMP = ROOT / "humanities/dance/results/envelope.json"
INPUT = HERE / "water_inputs.json"
DATA = json.loads(INPUT.read_text())
SPEC = json.loads(BODY.read_text())
WORLDS = json.loads(AIR.read_text())
DRY = json.loads(JUMP.read_text())
assert SPEC["schema"] == "terluna.humanities.dance-body/1"
assert DRY["schema"] == "terluna.humanities.dance-envelope/1"
assert WORLDS["schema"] == "terluna.humanities.dance-worlds/1"

SEG = {s["name"]: s for s in SPEC["segments"]}
MASS = sum(s["mass_kg"] for s in SEG.values())
HEIGHT = SPEC["stature_m"]
HIP = SEG["pelvis"]["origin"][2]
SHOULDER = SEG["L_upper_arm"]["origin"][2]
NECK = SEG["neck"]["origin"][2]
PALM = SEG["L_hand"]["origin"][2] + SPEC["contacts"]["L_palm"]["pos"][2]
REFERENCE = DATA["tow"]
# D/m = k v |v| at full immersion. Scaling area with mass^(2/3) is assumed.
K_TOW = REFERENCE["drag_N"] / (REFERENCE["speed_m_s"]**2 * REFERENCE["mass_kg"])


def band(lo, hi, *parts):
    return lo, hi, sum(SEG[name]["mass_kg"] for name in parts) / MASS


def pair(lo, hi, *parts):
    return band(lo, hi, *(side + part for side in ("L_", "R_") for part in parts))


# Rest height intervals. Use segment masses for both volume shares and the
# moving centroid, keeping the body model's own centroids for the latter.
LEGS = (pair(0., SEG["L_foot"]["origin"][2], "foot", "toes"),
        pair(SEG["L_foot"]["origin"][2], SEG["L_shank"]["origin"][2], "shank"),
        pair(SEG["L_shank"]["origin"][2], HIP, "thigh"))
TRUNK = (band(HIP, SEG["abdomen"]["origin"][2], "pelvis"),
         band(SEG["abdomen"]["origin"][2], SEG["thorax"]["origin"][2], "abdomen"),
         band(SEG["thorax"]["origin"][2], NECK, "thorax", "L_clavicle", "R_clavicle"))
ARMS = (pair(PALM, SEG["L_forearm"]["origin"][2], "forearm", "hand"),
        pair(SEG["L_forearm"]["origin"][2], SHOULDER, "upper_arm"))
HEAD = (band(NECK, HEIGHT, "neck", "head"),)


@dataclass(frozen=True)
class Water:
    world: str = "moon"
    height: float = HEIGHT
    mass: float = MASS
    density: float = 980.             # assumed bulk body density, kg/m³
    drag: float = 1.5                 # multiplier on submerged tow
    exponent: float = 1.              # drag dependence on wet volume
    surface: float = 0.              # extra resistance near partial immersion
    added: float = DATA["inertia"]["fraction"]
    rho: float = DATA["freshwater_kg_m3"]

    @property
    def g(self):
        return {"moon": MOON_SURFACE_GRAVITY, "earth": STANDARD_GRAVITY}[self.world]

    @property
    def k(self):
        return self.drag * K_TOW * (REFERENCE["mass_kg"]/self.mass)**(1/3) * self.rho / DATA["freshwater_kg_m3"]


@dataclass(frozen=True)
class Shape:
    # Relative to the mass centre.
    foot: float
    shoulder: float
    crown: float
    hand: float
    bands: tuple

    def wet(self, z):
        fraction = 0.
        for lo, hi, share in self.bands:
            if z <= -hi:
                fraction += share
            elif z < -lo:
                fraction += share * (-z-lo) / (hi-lo)
        return min(1., fraction)


@lru_cache(maxsize=4096)
def shape(height, legs=1., torso=1., arms=1., thigh=None):
    """Vertical projections of the limb chains. The neck and head stay upright."""
    scale = height / HEIGHT
    shoulder = torso * (SHOULDER-HIP)
    neck = torso * (NECK-HIP)

    def project(z, group):
        if group is LEGS:
            if thigh is None:
                return legs * (z-HIP)
            knee = SEG["L_shank"]["origin"][2]
            return thigh*(max(z, knee)-HIP) + legs*min(0., z-knee)
        if group is ARMS:
            return shoulder + arms * (z-SHOULDER)
        if group is HEAD:
            return neck + z-NECK
        return torso * (z-HIP)

    centre = 0.
    for name, seg in SEG.items():
        part = name[2:] if name.startswith(("L_", "R_")) else name
        if part in ("thigh", "shank", "foot", "toes"):
            group = LEGS
        elif part in ("upper_arm", "forearm", "hand"):
            group = ARMS
        elif part in ("neck", "head"):
            group = HEAD
        else:
            group = TRUNK
        centre += seg["mass_kg"] / MASS * project(seg["origin"][2] + seg["com"][2], group)

    def offset(z, group):
        return scale * (project(z, group) - centre)

    bands = tuple((offset(lo, group), offset(hi, group), share)
                  for group in (LEGS, TRUNK, ARMS, HEAD) for lo, hi, share in group)
    if thigh is not None:
        # A nearly horizontal thigh still displaces a finite depth of water.
        # Projected end points can change order when the knees rise above the hips.
        lo, hi, share = bands[2]
        middle = (lo+hi)/2
        half = max(abs(hi-lo)/2, .05*scale)
        bands = bands[:2]+((middle-half, middle+half, share),)+bands[3:]
    return Shape(offset(0., LEGS), offset(SHOULDER, TRUNK), offset(HEIGHT, HEAD),
                 offset(PALM, ARMS), bands)


def clamp(x):
    return max(0., min(1., x))


def ease(t):
    x = clamp(t)
    return x*x*(3-2*x)


def pulse(t, duration):
    """Unit-area pulse with finite duration."""
    return 2. * sin(pi*t/duration)**2 / duration if 0 < t < duration else 0.


@dataclass(frozen=True)
class Stroke:
    strength: float = 0.       # integral of fully wet, zero-speed drive per kg, N s/kg
    duration: float = .45
    arm_share: float = .25
    limit: float | None = 4.          # speed at zero thrust, m/s. None gives fixed drive.
    legs: float = .55
    torso: float = .80
    arms: float = .30
    sweep: bool = True
    fold: float = 0.           # reduction in vertical leg projection after the kick
    fold_area: float = .015    # assumed extra drag area in m² for both lifted feet

    @property
    def pose_end(self):
        return self.duration + (.5 if self.fold else 0.)

    def pose(self, h, t):
        if t >= self.duration:
            q = 1 - self.fold*ease((t-self.duration-.05)/.45)
            return shape(h, legs=q, arms=1. if self.sweep else self.arms)
        s = ease((t/self.duration - .15) / .85)
        a = ease(t/(.65*self.duration)) if self.sweep else 0.
        return shape(h, self.legs+(1-self.legs)*s, self.torso+(1-self.torso)*s,
                     self.arms+(1-self.arms)*a)

    def drive(self, t, z, v, pose):
        if t >= self.duration:
            return 0., 0.
        factor = 1. if self.limit is None else clamp(1.-v/self.limit)
        arm = self.arm_share * pulse(t, .65*self.duration)
        leg = (1-self.arm_share) * pulse(t-.15*self.duration, .85*self.duration)
        return (self.strength * factor * arm * clamp(-(z+pose.hand)/.10),
                self.strength * factor * leg * clamp(-(z+pose.foot)/.10))


GLIDE = Stroke(legs=1., torso=1., arms=1.)


def passive(water, f, v):
    """Buoyancy and signed resistance per unit body mass."""
    air = WORLDS[water.world]["air_density_kg_m3"]
    k_air = .5 * air * DATA["air_drag_area_m2"] / water.mass
    k = water.k * (f**water.exponent + water.surface*4*f*(1-f))
    return water.g*f*water.rho/water.density, -(k + k_air*(1-f))*v*abs(v)


@dataclass(frozen=True)
class State:
    t: float
    z: float
    v: float


def advance(water, stroke, state, dt, *, load=None):
    """Implicit midpoint with water picked up at rest and shed at body speed.

    Optional load is (inertia/body mass, apparent weight/body mass,
    drag coefficient/body mass) for an immersed load moving with the centre.
    With positive mass change, momentum evolves as d(Mv) = F dt. With
    negative mass change, the departing water carries v dM, leaving M dv
    = F dt. Iterate only the scalar midpoint velocity.
    """
    t, z, v = state.t, state.z, state.v
    p0 = stroke.pose(water.height, t)
    pm = stroke.pose(water.height, t + .5*dt)
    p1 = stroke.pose(water.height, t + dt)
    f0 = p0.wet(z)
    # During a prescribed recovery the feet move faster than the body.
    # Charge only the excess load over translation at the centre's speed.
    lift = max(0., (p1.foot-p0.foot)/dt) if stroke.fold and t >= stroke.duration else 0.
    mid = v
    for _ in range(18):
        zm = z + mid*.5*dt
        f = pm.wet(zm)
        f1 = p1.wet(z + mid*dt)
        buoy, drag = passive(water, f, mid)
        extra = 0.
        if lift:
            wet = clamp(-(zm+pm.foot)/.10)
            extra = (.5*water.rho*stroke.fold_area/water.mass * wet
                     * ((mid+lift)*abs(mid+lift) - mid*abs(mid)))
            drag -= extra
        arm, leg = stroke.drive(t+.5*dt, zm, mid, pm)
        force = arm + leg + buoy + drag - water.g
        delta = water.added*(f1-f0)
        inertia = 1 + .5*water.added*(f0+f1)
        if load is not None:
            mass_ratio, weight, resistance = load
            inertia += mass_ratio
            brake = -resistance*mid*abs(mid)
            force += brake-weight
            drag += brake
        change = (dt*force - max(0., delta)*mid) / inertia
        if abs(v+.5*change-mid) < 1e-10:
            break
        mid = v+.5*change
    else:
        raise ArithmeticError("Water step failed to converge")
    end = State(t+dt, z+dt*mid, v+change)
    # Incoming water is accelerated from rest. Outgoing water leaves
    # carrying kinetic energy. Evaluate these independently of the work.
    loss = .5*abs(delta)*(v*end.v if delta > 0 else (v*v+end.v*end.v)*.5)
    return end, (arm*dt, leg*dt, (arm+leg)*dt*mid, buoy*dt*mid, drag*dt*mid, loss, extra*lift*dt)


def sample(s, water, stroke):
    p = stroke.pose(water.height, s.t)
    return (s.t, s.z, s.z+p.crown, s.z+p.shoulder, s.z+p.foot, s.v, p.wet(s.z))


def pinpoint(water, stroke, before, dt, past):
    lo, hi = 0., dt
    for _ in range(24):
        h = .5*(lo+hi)
        state, _ = advance(water, stroke, before, h)
        if past(state):
            hi = h
        else:
            lo = h
    return advance(water, stroke, before, hi)


def rise(water, stroke, *, speed=0., start="shoulder", dt=.005, trace=None, descent=False):
    """Follow one pulse and coast to the mass apex. Optionally track re-entry.

    Numeric start is the initial foot depth in metres. All outputs use
    still water as zero, except changes labelled 'rise'.
    """
    p = stroke.pose(water.height, 0.)
    if start == "shoulder":
        z0 = -p.shoulder
    elif start == "crown":
        z0 = -p.crown
    else:
        z0 = -p.foot-start
    state = State(0., z0, speed)
    f0 = p.wet(z0)
    if trace is not None:
        trace.append(sample(state, water, stroke))
    ledger = [0.]*7
    peak_v = speed
    exit_state = state if z0+p.foot == 0. and speed > 0. else None
    min_foot = z0+p.foot
    head_max = head_min = z0+p.crown
    head_min_t = 0.
    end = stroke.pose(water.height, stroke.pose_end)
    peak_drive = peak_power = 0.
    while state.t < 8.:
        prev = state
        state, terms = advance(water, stroke, prev, dt)
        apex = prev.v > 0. >= state.v
        if apex:
            state, terms = pinpoint(water, stroke, prev, dt, lambda s: s.v <= 0.)
        foot = state.z+stroke.pose(water.height, state.t).foot
        min_foot = min(min_foot, foot)
        if exit_state is None and foot >= 0. and prev.z + stroke.pose(water.height, prev.t).foot <= 0.:
            exit_state, _ = pinpoint(water, stroke, prev, state.t-prev.t,
                                     lambda s: s.z+stroke.pose(water.height, s.t).foot >= 0.)
        for i, x in enumerate(terms):
            ledger[i] += x
        peak_v = max(peak_v, state.v)
        drive = (terms[0]+terms[1]) / (state.t-prev.t)
        peak_drive = max(peak_drive, drive)
        peak_power = max(peak_power, drive*(state.v+prev.v)*.5)
        crown = state.z+stroke.pose(water.height, state.t).crown
        head_max = max(head_max, crown)
        if crown < head_min:
            head_min, head_min_t = crown, state.t
        if trace is not None:
            trace.append(sample(state, water, stroke))
        if apex:
            break
    else:
        raise ArithmeticError("No rising arc found")
    if state.t < stroke.pose_end and stroke != GLIDE:
        raise ArithmeticError("Pose or drive still changing at apex")
    arm, leg, work, buoy, drag, loss, lifting = ledger
    # Treat a numerical tangency (within a micrometre) as zero clearance.
    clearance = state.z+end.foot
    if abs(clearance) < 1e-6:
        clearance, exit_state = 0., None
    gain = water.g*(state.z-z0)
    initial = .5*(1+water.added*f0)*speed**2
    out = dict(initial_com_m=z0, initial_feet_m=z0+p.foot, min_feet_m=min_foot,
               initial_speed_m_s=speed, peak_speed_m_s=peak_v, com_rise_m=state.z-z0,
               crown_rise_m=head_max-(z0+p.crown), apex_s=state.t,
               crown_low_to_apex_s=state.t-head_min_t,
               peak_drive_N_kg=peak_drive, peak_drive_power_W_kg=peak_power,
               feet_at_apex_m=clearance, shoulder_at_apex_m=state.z+end.shoulder,
               exit_s=exit_state.t if exit_state else None,
               exit_speed_m_s=exit_state.v if exit_state else None,
               arm_Ns_kg=arm, leg_Ns_kg=leg, impulse_Ns_kg=arm+leg,
               drive_J_kg=work, initial_J_kg=initial,
               gravity_J_kg=gain, buoyancy_J_kg=buoy, drag_loss_J_kg=-drag,
               water_exchange_loss_J_kg=loss, fold_extra_work_J_kg=lifting,
               residual_J_kg=initial+work+buoy+drag-loss-gain)
    if descent:
        # Continue through re-entry until the initial mass height or a turn.
        while state.t < 12. and state.z > z0 and state.v <= 0.:
            prev = state
            state, _ = advance(water, stroke, prev, dt)
            if state.z < z0:
                state, _ = pinpoint(water, stroke, prev, dt, lambda s: s.z <= z0)
            if exit_state and prev.z+end.foot > 0 >= state.z+end.foot:
                entry, _ = pinpoint(water, stroke, prev, state.t-prev.t, lambda s: s.z+end.foot <= 0.)
                out.update(airtime_s=entry.t-exit_state.t, entry_speed_m_s=entry.v)
            if trace is not None:
                trace.append(sample(state, water, stroke))
    return out


def planted(height, remaining):
    """Soles level with a floor while the centre still has 'remaining' m to rise."""
    lever = shape(height, 0.).foot - shape(height).foot
    if not 0 <= remaining < lever:
        raise ValueError("Invalid extension")
    return shape(height, 1-remaining/lever)


def push(water, depth, n=200, *, instantaneous=False):
    """Bottom contact from crouch to extension with the soles fixed.

    Integrate d(v²)/dx over centre-of-mass travel. The lab's mean push
    keeps the dry work fixed. The alternative evaluates force at each speed.
    """
    h = water.height
    model = DRY["jumps"]["model"]
    stroke = model["push_off_m"] * h/HEIGHT
    if depth < 0:
        raise ValueError("Invalid depth or extension")
    f0, v0 = model["F0_N_kg"], model["V0_m_s"]
    b = f0*stroke/v0
    dry = .5*(sqrt(b*b + 8*stroke*(f0-water.g))-b)

    def slope(x, squared):
        speed = sqrt(max(0., squared))
        pose = planted(h, stroke-x)
        f = pose.wet(-depth-pose.foot)
        buoy, drag = passive(water, f, speed)
        support = f0 * (1-(speed if instantaneous else .5*dry)/v0)
        return 2*(support+buoy+drag-water.g)/(1+water.added*f)

    dx, squared = stroke/n, 0.
    for i in range(n):
        half = squared + .5*dx*slope(i*dx, squared)
        squared += dx*slope((i+.5)*dx, half)
    return sqrt(squared)
