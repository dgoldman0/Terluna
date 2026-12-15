"""A vented water intake below a floating sky reef. SI units unless noted."""
import math
from scipy.optimize import brentq

from shared.constants import CM1_WATER_DENSITY, JULIAN_DAY


def hydraulic(head, length, bore, flow, cfg, gravity):
    """Bottom pump delivering fresh water, with the salt reject left at the foot."""
    if min(head, length, bore, flow, gravity) <= 0 or length < head:
        raise ValueError('invalid hydraulic path')
    speed = 4*flow/(math.pi*bore**2)
    re = CM1_WATER_DENSITY*speed*bore/cfg['viscosity_pa_s']
    f = 64/re if re < 2300 else cfg['friction_trial']
    lift = CM1_WATER_DENSITY*gravity*head
    loss = .5*CM1_WATER_DENSITY*speed**2*(cfg['minor_loss']+f*length/bore)
    return dict(speed_m_s=speed, reynolds=re, friction_factor=f, lift_pa=lift, loss_pa=loss,
                input_w=flow*(lift+loss)/cfg['pump_efficiency'])


def end_load(drop, length, weight_per_m, drag):
    """Least downward force at the end of a loaded flexible tube.

    For horizontal pull H, downward tip load V and line weight w,
    the vertical reach is [hypot(H, V+wL) - hypot(H, V)] / w.
    Solve for V or allow slack when a lighter pull already reaches.
    """
    if not 0 < drop < length or weight_per_m <= 0 or drag < 0:
        raise ValueError('invalid hanging line')
    w = weight_per_m
    reach = (math.hypot(drag, w*length)-drag)/w
    down = max(0., drop*math.hypot(drag/math.sqrt(length**2-drop**2), w/2)-w*length/2)
    return dict(free_reach_m=reach, tip_down_n=down, top_n=math.hypot(drag, down+w*length))


def wall(bore_mm, cfg):
    bore, t = bore_mm/1000, cfg['wall_mm']/1000
    return math.pi*t*(bore+t)*cfg['wet_wall_density_kg_m3']


def trial(cell, rho, area_ratio, up, rate, cfg, point, water_density):
    """One tube per cell. Equal horizontal drag at steady wind-relative slip."""
    a, g = cell['area_m2'], cell['g']
    h, d = point['height_m'], point['bore_mm']/1000
    length, wet = h*cfg['payout_ratio'], point['immersed_m']
    span = length+wet
    od = d+2*cfg['wall_mm']/1000
    wall_kg_m = wall(point['bore_mm'], cfg)
    contents = CM1_WATER_DENSITY*math.pi*d*d/4
    time = point['hours']*JULIAN_DAY/24
    flow = rate*a/(CM1_WATER_DENSITY*time)
    head = hydraulic(h, span, d, flow, cfg, g)
    # Ignore the slender tube's air drag in the whole-reef drift balance.
    # Bound its effect on the line by lumping the crossflow load at the end.
    water_term = water_density*cfg['section_cd']*od*wet
    air_term = rho*area_ratio*a
    wind = point['wind_water_m_s']

    def slip(term):
        # Newly captured product must acquire the speed of the reef.
        return brentq(lambda v: air_term*(wind-v)**2-term*v*v-2*CM1_WATER_DENSITY*flow*v,
                      0., wind) if wind else 0.

    drift = slip(water_term)
    drag = .5*water_term*drift**2+CM1_WATER_DENSITY*flow*drift
    along_line = .5*rho*cfg['section_cd']*od*length*(wind-drift)**2
    # Full normal projection, fixed immersion, no credit for hydrodynamic lift.
    force = end_load(h, length, g*(contents+wall_kg_m), drag+along_line)
    # How much tube can trail in the water without a downward device?
    # Use the entire payout, putting all wet length broadside to the flow.

    def excess(depth, face):
        term = water_density*cfg['section_cd']*(od*depth+face)
        v = slip(term)
        line = span-depth
        pull = (.5*term*v*v + CM1_WATER_DENSITY*flow*v +
                .5*rho*cfg['section_cd']*od*line*(wind-v)**2)
        w = g*(contents+wall_kg_m)
        return (math.hypot(pull, w*line)-pull)/w-h

    passive = []
    for face in cfg['extra_tip_area_m2']:
        max_wet = span-h
        depth = 0. if excess(0., face) <= 0 else brentq(excess, 0., max_wet, args=(face,), xtol=1e-10)
        passive.append(dict(face_m2=face, wet_length_m=depth))
    # An adjustable immersed vane adds both downforce and resistance.
    vane = cfg['diver']

    def hold(area, entering=False):
        v = wind if entering else slip(water_term+water_density*vane['drag']*area)
        q = .5*water_density*v*v
        tow = q*(cfg['section_cd']*od*wet+vane['drag']*area)+CM1_WATER_DENSITY*flow*v
        tow += .5*rho*cfg['section_cd']*od*length*(wind-v)**2
        line = end_load(h, length, g*(contents+wall_kg_m), tow)
        return q*area*vane['normal']-line['tip_down_n'], v, line

    limit = vane['limit_m2']
    diving = None
    if hold(limit)[0] >= 0:
        area = brentq(lambda s: hold(s)[0], 0., limit)
        _, speed, line = hold(area)
        burden = (contents*length+line['tip_down_n']/g)/a
        diving = dict(area_m2=area, speed_m_s=speed, **line, added_kg_m2=burden,
                      remaining_kg_m2=up-burden, path_km=speed*time/1000)
        # At first engagement the reef may still be moving with the air.
        # This is a second steady load at that speed, excluding shock.
        if hold(limit, True)[0] >= 0:
            face = brentq(lambda s: hold(s, True)[0], 0., limit)
            _, _, first = hold(face, True)
            diving.update(entry_area_m2=face, entry_load_n=first['top_n'],
                          entry_added_kg_m2=(contents*length+first['tip_down_n']/g)/a)
    annulus = math.pi*(od**2-d**2)/4
    axial = force['top_n']/annulus
    hoop = (head['lift_pa']+head['loss_pa'])*d/(2*cfg['wall_mm']/1000)
    # Dry tube already in flight mass. Extra pull is a trial hydrodynamic
    # downward force, not ballast already carried by the airborne colony.
    added = (contents*length+force['tip_down_n']/g)/a
    margin = up-added
    return dict(**point, length_m=span, passive=passive, vane=diving, flow_l_min=flow*60000,
                tube_wall_kg_m2=wall_kg_m*span/a, water_in_air_kg_m2=contents*length/a,
                hydraulics=head, drift_m_s=drift, drag_n=drag, line_air_drag_n=along_line,
                **force, nominal_axial_pa=axial, nominal_hoop_pa=hoop,
                extra_suspended_kg_m2=added, remaining_kg_m2=margin,
                can_balance_when_full=margin >= 0,
                net_if_day_collected_kg_m2=rate*(1-time/JULIAN_DAY),
                required_path_km=drift*time/1000)


def study(cell, air, sea, shapes, up, budget, surplus, cfg):
    ref = cfg['drinking_reference']
    rate = budget['daily_cost_per_m2'][0]/1000
    count = cell['count']
    result = {}
    for shape in ('low', 'high'):
        ratio = shapes[shape]['drag_area_m2']/(count*cell['area_m2'])

        def test(point):
            return trial(cell, air, ratio, up, rate, cfg, point, sea['density_kg_m3'])

        sample = test(ref)
        rows = []
        for key in ref:
            for value in cfg[key]:
                if value != ref[key]:
                    item = test({**ref, key: value})
                    rows.append(dict(changed=key, value=value, force_n=item['top_n'], vane=item['vane'],
                                     bare_wet_length_m=item['passive'][0]['wet_length_m'],
                                     required_tip_n=item['tip_down_n'], remaining_kg_m2=item['remaining_kg_m2'],
                                     input_w_each=item['hydraulics']['input_w'],
                                     pressure_pa=sum(item['hydraulics'][k] for k in ('lift_pa','loss_pa'))))
        # In the weight variant, the weight is part of the neutral payload.
        # Immersion relieves the airborne load by the displaced volume.
        water_density = sea['density_kg_m3']
        foot_rho = cfg['foot_density_kg_m3']
        mass = sample['tip_down_n']/cell['g']/(1-water_density/foot_rho)
        submerged = sample['water_in_air_kg_m2']-mass*water_density/(foot_rho*cell['area_m2'])
        drinks = []
        hours = ref['hours']
        for count_per_day in cfg['drinks_per_day']:
            net = rate*(1-hours/24)/count_per_day
            room = sample['vane']['remaining_kg_m2']-net if sample['vane'] else None
            # Priming variant. A full column is returned to the source on
            # every retrieval. Charge the lift of that entire column.
            bore = ref['bore_mm']/1000
            priming = math.pi*bore**2/4*sample['length_m']*count_per_day
            extra = priming*CM1_WATER_DENSITY/(rate*cell['area_m2'])
            primed = hydraulic(ref['height_m'], sample['length_m'], bore,
                               sample['flow_l_min']/60000*(1+extra), cfg, cell['g'])
            entry = (sample['vane'] or {}).get('entry_added_kg_m2')
            drinks.append(dict(drinks_day=count_per_day, minutes=60*hours/count_per_day,
                               conservative_margin_kg_m2=up-entry-net if entry is not None else None,
                               additional_priming_fraction=extra, priming_trial_w_each=primed['input_w'],
                               peak_gain_kg_m2=net, margin_kg_m2=room, stays_aloft=room is not None and room > 0))
        result[shape] = dict(reference=sample, sensitivity=rows, visits=drinks,
                             ideal_weight_kg_each=mass, weight_variant_added_kg_m2=submerged)

    def feed(hours, daily):
        t = hours*JULIAN_DAY/24
        volume = daily*count*cell['area_m2']/CM1_WATER_DENSITY
        pipe = hydraulic(ref['height_m'], result['low']['reference']['length_m'],
                         ref['bore_mm']/1000, volume/count/t, cfg, cell['g'])
        pump = pipe['input_w']*count
        salt = []
        for cost in cfg['desal_kwh_m3']:
            salt_w = volume*cost*1000*(JULIAN_DAY/24)/t
            salt.append(dict(kwh_m3=cost, separation_w=salt_w, total_share=(salt_w+pump)/surplus))
        return dict(hours=hours, volume_m3=volume, lift_input_w=pump, lift_share=pump/surplus,
                    intake_m3_if_salty=volume/cfg['recovery'], salt=salt)

    result['delivery'] = [feed(hours, rate) for hours in cfg['hours']]
    result['original_fixation'] = feed(24, budget['reference_water_g_m2_day']/1000)
    result['daily_kg_m2'] = rate
    result['daily_phosphorus_mg_m2'] = budget['daily_cost_per_m2'][2]
    result['phosphorus'] = []
    for c in cfg['phosphorus_mg_m3']:
        vol = budget['daily_cost_per_m2'][2]/c
        result['phosphorus'].append(dict(mg_m3=c, perfect_m3_day=vol*count*cell['area_m2'],
                                         screened_l_s_each=1000*vol*cell['area_m2']/
                                         (cfg['capture_fraction']*JULIAN_DAY)))
    return result
