"""Count forces and replacement duties, without assigning a material lifetime."""
from __future__ import annotations

import numpy as np

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS
from . import stroke

YEAR = JULIAN_DAY*JULIAN_YEAR_DAYS


def reference_coupon(cf):
    """Historical wallaby regression in its own conditions, Wang et al. fig. 3."""
    seconds = cf['seconds_at_min']*10**(cf['log10_slope_per_mpa']*(cf['peak_mpa']-cf['min_mpa']))
    return dict(seconds=seconds, cycles=seconds*cf['frequency_hz'])


def traction(p, settings, r, extra, area_factor, marker_mpa, boost, samples=11520):
    """Two opposed, pull-only paths of equal area, with no pre-load.

    Use the actual force through the arc. A threshold crossing counts
    one excursion, not one failure or one rainflow-equivalent cycle.
    """
    if area_factor <= 0 or marker_mpa <= 0:
        raise ValueError('need positive area and load marker')

    def pulls(rate):
        h = stroke.stroke(p, r['period_s']/rate, r['through_flow_m_s'], samples)
        torque = (h['actuator_x']+extra*h['a'])*h['y']-h['actuator_y']*h['x']
        return torque/settings['lever_m']

    force = pulls(1.)
    area = float(np.max(abs(force)))*area_factor/settings['tendon_allowable_pa']
    backup = float(np.max(abs(pulls(1+boost))))/area/1e6
    stress = force/area/1e6
    paths = {}
    for label, sign in [('positive', 1), ('negative', -1)]:
        trial = np.maximum(0, sign*stress)
        above = trial > marker_mpa
        events = int((above & ~np.roll(above, 1)).sum())
        paths[label] = dict(peak_mpa=float(max(trial)), mean_mpa=float(trial.mean()),
                            seconds_above=r['period_s']*float(above.mean()),
                            excursions_per_beat=events, excursions_year=events*YEAR/r['period_s'])
    return dict(area_factor=area_factor, area_mm2_each=1e6*area, backup_peak_mpa=backup, **paths)


def flexure(thickness_mm, length_mm, angle_rad):
    """Outer fibre strain change under uniform curvature over the flexible length."""
    if min(thickness_mm, length_mm, angle_rad) <= 0:
        raise ValueError('invalid flexure')
    return thickness_mm*angle_rad/(2*length_mm)


def budget(period, active, installed, lifetime, duty, repair_days, one_set_share):
    """Annualised steady renewal when all prescribed work must be delivered."""
    if (min(period, lifetime, active) <= 0 or installed < active or not 0 < duty <= 1 or
            min(one_set_share, repair_days) < 0):
        raise ValueError('invalid service schedule')
    cycles = YEAR*duty/period
    starts = active*cycles/lifetime
    # Separate worn-site counts for a persistent heading and complete rotation.
    return dict(life_cycles=lifetime, duty=duty, hot_site_cycles_year=cycles,
                rotated_cycles_year=cycles*active/installed,
                hot_site_life_days=lifetime/cycles*JULIAN_YEAR_DAYS,
                rotated_life_days=lifetime/cycles*JULIAN_YEAR_DAYS*installed/active,
                blade_starts_year=starts, mean_concurrent=starts*repair_days/JULIAN_YEAR_DAYS,
                full_face_surplus_fraction=starts/installed*one_set_share)


def staggered(period, groups, boost, life, days):
    """An isolated outage transfers duty to its two neighbours at higher cadence.

    Count the extra cycles as well as the downtime. In a regular repeating
    schedule each group is the one down once and the backup twice per round.
    """
    if groups < 3 or boost < 0 or min(period, life, days) <= 0:
        raise ValueError('invalid group duty')
    # Per group, after a replacement interval R, total beats are
    # [R - D + 2 boost D] / period. Rearrange for R.
    slot = days*JULIAN_DAY
    interval = period*life+(1-2*boost)*slot
    return dict(life_cycles=life, minimum_for_serial=(groups-1+2*boost)*slot/period,
                interval_days=interval/JULIAN_DAY,
                max_serial_days=life*period/(groups-1+2*boost)/JULIAN_DAY,
                fits_one_at_a_time=interval >= groups*slot)


def study(p, settings, saved, old, cfg):
    ref = old['reference']
    result = dict(comparison_only=reference_coupon(cfg['coupon']),
                  bending=[dict(thickness_mm=t, length_mm=l, outer_strain_change=flexure(t, l, p.stop))
                           for t in cfg['hinge_thickness_mm'] for l in cfg['flexure_mm']])
    for name, b in saved['control'].items():
        item = saved['mechanics'][name]['correction']
        n, t = b['working_sites'], item['period_s']
        boost = b['boost_needed_one_gap']
        result[name] = dict(period_s=t, active=n, beats_year=YEAR/t,
                            open_and_close_events_year=2*YEAR/t, boost=boost,
                            ten_year_beats=10*YEAR/t, rate_hz=1/t,
                            paths={key: [traction(p, settings, item, extra, factor, cfg['load_marker_mpa'], boost)
                                         for factor in cfg['area_factors']]
                                   for key, extra in [('wet', 0.), ('wet_and_air', p.extra_air)]},
                            schedules=[budget(t, n, ref['sites'], life, duty, cfg['rebuild_days'],
                                                    ref['annual_one_tier_renewal_fraction'])
                                       for life in cfg['life_trials'] for duty in cfg['duty_trials']],
                            three_fin_service=[staggered(t, n//3, boost, life, cfg['rebuild_days'])
                                               for life in cfg['life_trials']])
    return result
