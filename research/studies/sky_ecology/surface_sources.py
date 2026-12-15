"""Annual phosphorus entering a distant, mixed aerial habitat from Terluna's surface."""
from __future__ import annotations

import math

from shared.constants import JULIAN_DAY, JULIAN_YEAR_DAYS, SYNODIC_MONTH_DAYS, MOON_RADIUS

YEAR_S = JULIAN_DAY * JULIAN_YEAR_DAYS


def geography(products, s):
    """Forest floor and crown are two fluxes from the same land, never two land areas."""
    land = products['land_use']['inventory']
    cl = land['by_moisture_class']
    humid = cl['humid']['km2'] + cl['wet']['km2']
    forest = s['forest_fraction'] * humid
    eligible = humid - forest + cl['dry_subhumid']['km2'] + cl['semi_arid']['km2']
    ground = s['open_vegetation_fraction'] * eligible
    seas = products['sea_nutrients']['seas'].values()
    areas = dict(salt=sum(v['area_km2'] for v in seas if v['salt']),
                 fresh=sum(v['area_km2'] for v in seas if not v['salt']),
                 lakes=products['loads']['census']['lake_area_km2'],
                 forest=forest, open_vegetation=ground,
                 other_land=land['land_km2'] - forest - ground)
    moon = 4 * math.pi * (MOON_RADIUS / 1000)**2
    residual = sum(areas.values()) - moon
    if abs(residual) > 2 or min(areas.values()) < 0:
        raise ValueError('surface census no longer closes')
    return dict(moon_km2=moon, area_km2=areas, discrepancy_km2=residual)


def passage(speed, depth, travel_days, other_days):
    """Probability of leaving the source air before independent local removal."""
    return 1 / (1 + travel_days * (1 / other_days + speed * JULIAN_DAY / depth))


def escape(products, s, region, bins):
    """Average over equally emitting hours within the inherited day and night windows."""
    env = products['open_moon_aerosol']['regions'][region]['weather']
    day = env['day_hours'] / (24 * SYNODIC_MONTH_DAYS)
    if not 0 <= day <= 1:
        raise ValueError('invalid daylight weight')
    result = {}
    for phase in ('day', 'night'):
        h = env[phase]['mixed_layer_km'] * 1000
        result[phase] = sum(weight * passage(speed, h, s['transit_days'], s['local_other_loss_days'])
                            for weight, speed in bins)
    result['mean'] = day * result['day'] + (1 - day) * result['night']
    return result


def sources(data, s):
    """Annual amounts are mg P per m², local or normalized to the whole Moon as indicated."""
    geo = geography(data, s)
    areas = geo['area_km2']
    moon = geo['moon_km2']
    records = {}

    def enter(name, area, gross, region, bins, accessible=1., bypass=1.):
        transfer = escape(data, s, region, bins)
        emitted = gross * area / moon
        reached = emitted * bypass * transfer['mean']
        delivered = reached * accessible
        records[name] = dict(local_p=gross, area_km2=area, global_p=emitted,
                             bypass=bypass, transfer=transfer,
                             returned=emitted - reached, unavailable=reached - delivered,
                             delivered=delivered, tonnes_year=delivered * moon / 1000)

    spray = data['spray']
    salt = data['south_sea_ocean']['salt']['strengths']['ocean']
    water = spray['source'][s['spray_law']]['salt_g_m2_yr'] / (salt['salinity_g_kg'] * salt['density_kg_m3'])
    sizes = spray['sizes']
    sea_bins = list(zip(sizes['share_of_salt'], sizes['settling_m_s'], strict=True))
    if not math.isclose(sum(w for w, _ in sea_bins), 1):
        raise ValueError('incomplete salt partition')
    # The salt sea carries P on the salt mass spectrum. The fresh comparisons
    # borrow only the equivalent water flux, not the salt concentration.
    enter('salt', areas['salt'], water * s['salt_mg_m3'] * s['ocean_enrichment'], 'seas', sea_bins)
    fall = next(x['speed_m_s'] for x in data['aerial_ecology']['settling']
                if x['diameter_um'] == s['organic_carrier_um'])
    organic = [(1., fall)]
    enter('fresh', areas['fresh'], water * s['fresh_spray_ratio'] * s['fresh_mg_m3'], 'seas', organic)
    enter('lakes', areas['lakes'], water * s['lake_spray_ratio'] * s['lake_mg_m3'], 'lakes', organic)

    p_fraction = data['foraging']['nutrition']['biological_p_fraction']
    factor = YEAR_S * 1e6 * s['dry_fraction'] * p_fraction
    forest = factor * s['terrestrial_emission_kg_m2_s']['forest'][s['biology_grade']]
    open_ground = factor * s['terrestrial_emission_kg_m2_s']['open'][s['biology_grade']]
    crown = s['crown_share']
    enter('crowns', areas['forest'], forest * crown, 'wet_land', organic)
    enter('floor', areas['forest'], forest * (1 - crown), 'wet_land', organic, bypass=s['floor_escape'])
    enter('open', areas['open_vegetation'], open_ground, 'fog_desert', organic)
    lo, hi = (x['phosphorus_mg_m2_yr'] for x in data['dust']['natural']['central'])
    dust = lo + s['dust_share'] * (hi - lo)
    # The whole-Moon dust flux already includes its emitting area.
    mineral = next(x['speed_m_s'] for x in data['aerial_ecology']['settling']
                   if x['diameter_um'] == s['dust_carrier_um'])
    enter('dust', moon, dust, 'fog_desert', [(1., mineral * s['mineral_to_bio_speed'])],
          accessible=s['dust_available'])
    total = sum(r['delivered'] for r in records.values())
    # The fraction from water arriving as living material is unknown. Allow
    # the same trial colonist fraction as terrestrial biological sources.
    return dict(geography=geo, water_equivalent_l_m2_year=water * 1000, forest_emission=forest,
                donors=records, total_delivered=total, total_tonnes_year=total * moon / 1000,
                nonmineral_delivered=total - records['dust']['delivered'],
                before_losses=sum(r['global_p'] for r in records.values()))


def study(data, cfg):
    s = cfg['surface']
    reference = sources(data, s)
    sensitivity = []
    for name, values in s['changes'].items():
        for value in values:
            row = sources(data, {**s, name: value})
            sensitivity.append(dict(changed=name, value=value, total_delivered=row['total_delivered'],
                                    donors={k: v['delivered'] for k, v in row['donors'].items()}))
    # Invert the source-area accounting without claiming an actual local patch.
    marine = reference['donors']['salt']
    crown = reference['donors']['crowns']
    equal = s['ocean_enrichment'] * crown['delivered'] / marine['delivered']
    return dict(units='mg P/m²/year. local_p per donor area, global_p and delivered per lunar surface area. '
                      'For dust the input is global. A tonne is 10^9 mg.',
                reference=reference, equivalent_ocean_enrichment_for_crown_supply=equal,
                sensitivity=sensitivity)
