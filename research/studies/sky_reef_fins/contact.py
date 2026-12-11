"""Calm-water contact, first immersion and release of one rigid sky reef module."""
from __future__ import annotations

import math
from scipy.optimize import brentq


def study(cell_area, diameter, sea_density, air_density, gravity, gamma,
          bottom_pa, down_kg_m2, speed_m_s, cfg):
    """Compare a spherical underside with identical flat-ended cylindrical floats.

    Masses and energies per area refer to the projected hexagonal cell. The
    same mass arrives on either support. Added water inertia, slamming,
    damping, ties, waves and elastic deformation are outside this comparison.
    """
    r, count = cfg['pad_radius_m'], cfg['pad_count']
    stroke, gap = cfg['pad_stroke_m'], cfg['standoff_m']
    delta = sea_density-air_density
    if (min(cell_area, diameter, delta, air_density, gravity, gamma, bottom_pa,
            cfg['reference_bottom_pa'], r, count, stroke, gap) <= 0
            or min(down_kg_m2, speed_m_s, *cfg['water_rise_m_s'],
                   *cfg['pad_seal_pa'], *cfg['retained_film_mm']) < 0
            or int(count) != count or stroke > gap):
        raise ValueError('invalid touchdown conditions')
    radius = diameter/2
    area = math.pi*r*r*count
    fraction = area/cell_area
    inertia = air_density*math.pi*diameter**3/(6*cell_area)+down_kg_m2
    gradient = delta*gravity
    slope = delta*fraction

    def displaced(d):
        return delta*math.pi*d*d*(radius-d/3)/cell_area

    def work(d):
        # Integral of the hydrostatic restoring force from first contact.
        return gravity*(delta*math.pi*d**3*(radius/3-d/12)/cell_area-down_kg_m2*d)

    draft = brentq(lambda z: displaced(z)-down_kg_m2, 0., radius)
    pad_draft = down_kg_m2/slope
    limits = []
    for p in (cfg['reference_bottom_pa'], bottom_pa):
        d = p/gradient
        limits.append(dict(bottom_pa=p, immersion_m=d, static_load_kg_m2=displaced(d),
                           from_rest_within_limit=d >= draft and work(d) >= 0,
                           max_relative_m_s=math.sqrt(2*max(work(d), 0.)/inertia)))

    # At tangency the raised meniscus pulls on the cap above sea level.
    # A planar interface turned through angle psi obeys
    # delta*g*h^2/2 = gamma*(1-cos(psi)). Use its largest possible h.
    h = 2*math.sqrt(gamma/gradient)
    if max(h, bottom_pa/gradient, cfg['reference_bottom_pa']/gradient) >= radius or fraction >= 1:
        raise ValueError('outside shallow contact geometry')
    line_radius = math.sqrt(h*(diameter-h))
    cap_pressure = 2*math.pi*delta*(radius*h*h/2-h**3/3)/cell_area
    cap_line = 2*math.pi*gamma*line_radius/(gravity*cell_area)
    pad_line = 2*math.pi*gamma*count*r/(gravity*cell_area)

    def plunge(rise):
        v = speed_m_s+rise
        ke = inertia*v*v/2
        # Skip the zero-depth root of the energy equation on entry.
        belly = brentq(lambda z: work(z)-ke, draft, radius) if ke or draft else 0.
        pads = pad_draft+math.sqrt(pad_draft**2+2*ke/(gravity*slope))
        used = min(pads, stroke)
        return dict(water_rise_m_s=rise, relative_m_s=v, energy_j_m2=ke,
                    belly_m=belly, belly_head_pa=gradient*belly,
                    belly_within_pressure=gradient*belly <= bottom_pa,
                    unlimited_pad_m=pads, pads_within_stroke=pads <= stroke,
                    gap_remaining_if_supported_m=gap-pads if pads <= stroke else None,
                    pad_head_pa_at_used_stroke=gradient*used,
                    force_n_each_at_used_stroke=gradient*used*area/count,
                    excess_j_m2=(ke+gravity*used*(down_kg_m2-slope*used/2) if pads > stroke else 0.))

    nominal = plunge(0.)
    release = []
    # Film still on the wet face after separation and adhesion at the last
    # contact are successive loads. Count only exposed film during adhesion.
    belly_wet = 2*math.pi*radius*max(nominal['belly_m'], h)
    pad_side = 2*math.pi*count*r*nominal['unlimited_pad_m']
    for mm in cfg['retained_film_mm']:
        film = delta*mm/1000/cell_area
        cap_load = max(film*belly_wet,
                       cap_pressure+cap_line+film*(belly_wet-2*math.pi*radius*h))
        for seal in cfg['pad_seal_pa']:
            pad_load = max(film*(area+pad_side), pad_line+fraction*seal/gravity+film*pad_side)
            release.append(dict(film_mm=mm, seal_pa=seal, belly_kg_m2=cap_load,
                                belly_drain_kg_m2=down_kg_m2+cap_load,
                                pad_kg_m2=pad_load if nominal['pads_within_stroke'] else None,
                                pad_drain_kg_m2=down_kg_m2+pad_load if nominal['pads_within_stroke'] else None))
    return dict(inertia_kg_m2=inertia,
                belly=dict(draft_m=draft, static_head_pa=gradient*draft, pressure_limits=limits,
                           meniscus_m=h, contact_radius_m=line_radius,
                           cap_pressure_kg_m2=cap_pressure, line_kg_m2=cap_line),
                pads=dict(draft_m=pad_draft, area_fraction=fraction, line_kg_m2=pad_line,
                          static_capacity_kg_m2=slope*stroke,
                          max_relative_m_s=math.sqrt(max(0., gravity*stroke*(slope*stroke-2*down_kg_m2))/inertia)),
                entry=[plunge(rise) for rise in cfg['water_rise_m_s']], release=release)
