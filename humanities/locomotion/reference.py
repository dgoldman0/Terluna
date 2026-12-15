"""Closed-form controls for level walking, braking and oxygen per distance."""
import math

from shared.constants import LEGACY_MOON_GRAVITY, MOON_SURFACE_GRAVITY


def level_step(speed, t, length=.55, height=.88, offset=.07, g=MOON_SURFACE_GRAVITY):
    """Linear inverted pendulum over one stationary foot with no vertical bounce.

    t=0 at midstance. The next foot is length ahead at the opposite offset.
    Positions are relative to midstance x and the path centreline y.
    """
    if min(speed, length, height, g) <= 0:
        raise ValueError("positive speed, length, height and gravity required")
    w = math.sqrt(g/height)
    end = length/(2*speed)
    if abs(t) > end+1e-10:
        raise ValueError("outside the stance")
    x = length*.5*math.sinh(w*t)/math.sinh(w*end)
    y = offset*(1-math.cosh(w*t)/math.cosh(w*end))
    return dict(x=x, y=y, vx=w*length*.5*math.cosh(w*t)/math.sinh(w*end),
                vy=-w*offset*math.sinh(w*t)/math.cosh(w*end), ax=w*w*x, ay=w*w*(y-offset),
                normal_per_kg=g, required_grip=math.hypot(x, y-offset)/height)


def references():
    # Norcross et al., NASA/TP-2009-214796, Tables 3, 4 and 5.
    oxygen = []
    for offset, rate in ((-.49, 8.8), (-.36, 9.1), (-.22, 9.4), (.22, 12.4), (.67, 14.), (1.12, 16.6)):
        v = 1.34+offset
        oxygen.append(dict(nominal_m_s=round(v, 2), ml_kg_min=rate, ml_kg_km=round(rate*1000/(60*v), 2)))
    controls = []
    for v in (.85, 1.2, 1.42, 1.7, 2., 4.5):
        for mu in (.2, .5, .8, 1.2):
            r = v*v/(mu*MOON_SURFACE_GRAVITY)
            controls.append(dict(speed_m_s=v, grip=mu, braking_m=round(r/2, 3), turn_radius_m=round(r, 3)))
    game_period = .2+2*math.sqrt(2*.05/LEGACY_MOON_GRAVITY)
    return dict(oxygen=oxygen, ideal_grip_limits=controls, game_step_s=game_period,
                game_at_4_5_m_s=dict(step_m=4.5*game_period, strafe_target_drift_m=.45*.2*4.5),
                flight_study_leg_m=.91,
                froude_half_m_s=math.sqrt(.5*.91*MOON_SURFACE_GRAVITY),
                rigid_leg_m_s=math.sqrt(.91*MOON_SURFACE_GRAVITY),
                constant_height_grip=level_step(1.7, .55/(2*1.7))["required_grip"])
