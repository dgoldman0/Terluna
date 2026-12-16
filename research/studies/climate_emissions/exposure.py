"""Apply climate perturbations to the same land cells and the same water masses."""
import argparse
import json
from pathlib import Path

import numpy as np

from biosphere.ecology.lake import oxygen_saturation
from shared.constants import BOLTZMANN, ELEMENTARY_CHARGE, MOON_RADIUS, STANDARD_ATMOSPHERE
from .extract import HERE, PAIR, COVER, checked, digest, read
from .warm_water import LAKES, ROOT, SOUTH, WATER_SIG, partition

OXYGEN = HERE.parent/'sea_oxygen/results/sea_oxygen.json'
NUTRIENTS = HERE.parent/'sea_nutrients/results/sea_nutrients.json'
FINGERPRINTS = {
    OXYGEN: '144e7f663d526180f5802afbdaee0681762d46b3d3ab5309686048075d3666f5',
    NUTRIENTS: 'f4f467647424fd768e6e43884de459d6e8230c2d79c2024d8564b8946978d73b',
    LAKES: WATER_SIG,
}
AREA = 4*np.pi*MOON_RADIUS**2/1e12  # million square km. g/m2 times this area gives Tg.
SCENARIOS = dict(poor=('oligotrophic', 'earth'), high_bed=('oligotrophic', 'share/high'),
                 moderate=('mesotrophic', 'earth'))
OFFSETS = (0, 2, 3)
SHARES = (.013, .026, .053)


def mean(field, w):
    return float(np.average(np.asarray(field).reshape(-1, len(w)).mean(0), weights=w))


def shares_by_cell(area, scores, share):
    """Allocate an assumed area, without letting a cell become more than 100% wetland."""
    if not 0 < share < area[scores > 0].sum():
        raise ValueError('Wet margin area outside available land')
    lo, hi = 0., 1.
    while area @ np.minimum(1., hi*scores) < share:
        hi *= 2
    for _ in range(60):
        m = (lo+hi)/2
        if area @ np.minimum(1., m*scores) > share:
            hi = m
        else:
            lo = m
    f = np.minimum(1., (lo+hi)*.5*scores)
    np.testing.assert_allclose(area @ f, share, rtol=1.e-9)
    return f


def adjacent(water):
    # Longitude wraps. Meridional neighbours stop at the poles.
    edge = np.roll(water, 1, axis=1) | np.roll(water, -1, axis=1)
    edge[1:] |= water[:-1]
    edge[:-1] |= water[1:]
    return edge


def wetland_rate(air):
    # Approximate reading of FLUXNET-CH4 Fig. 5 at 0 C, g C/m²/yr -> g CH4/m²/yr.
    return 7.5*16.04/12.01 * 2.57**(air/10.)


def land_summary(fields, offsets=OFFSETS):
    # dwatc is a bucket depth in m, not a volumetric water content.
    basin = fields['basin']
    area = fields['area'][basin == 0]
    wet = fields['water_store_m'].astype(float)/.5
    score = wet.mean(0)*adjacent(basin > 0)[basin == 0]
    coast = adjacent(basin == 143)[basin == 0]
    margin = {f: shares_by_cell(area, score, f) for f in SHARES}
    air = fields['air_C']
    dry, full = wet < .01, wet >= .9
    extreme = dry | full
    monthly_air = air.reshape(12, 10, -1).mean(1)
    results = []
    for offset in offsets:
        mat = air.mean(0)+offset
        # MeMo's thermal slope, limited to its 0-15 C fit. Soil water is a separate stress test.
        soil = fields['soil_C']+offset
        thermal = 1.95**((soil.clip(0, 15)-10)/10)
        n = 2.99**((monthly_air+offset-15)/10)
        n_clipped = 2.99**(((monthly_air+offset).clip(10, 20)-15)/10)
        dry_month = dry.reshape(12, 10, -1).mean(1)
        wet_month = full.reshape(12, 10, -1).mean(1)
        parts = []
        for fraction, f in margin.items():
            upland = area*(1-f)
            marsh = area*f
            parts.append(dict(share=fraction, margin_air_C=mean(mat, marsh),
                              wetland_Tg=AREA*float(wetland_rate(mat) @ marsh),
                              saline_edge_area=AREA*float(marsh[coast].sum()),
                              if_saline_Tg=AREA*float(np.where(coast, 1.12, wetland_rate(mat)) @ marsh),
                              upland_area=AREA*float(upland.sum()),
                              upland_thermal=mean(thermal, upland),
                              upland_exposed=mean(thermal*extreme, upland),
                              tighter=mean(thermal*((wet < .002) | (wet >= .98)), upland),
                              wider=mean(thermal*((wet < .05) | (wet >= .8)), upland),
                              upland_dry=mean(dry, upland), upland_full=mean(full, upland)))
        results.append(dict(offset=offset, land_area=AREA*float(area.sum()),
                            air_C=mean(mat, area), soil_C=mean(soil, area),
                            margin=parts, uniform_wetland_Tg=mean(wetland_rate(mat), area)*AREA*.026,
                            n_index=mean(n, area), n_clipped=mean(n_clipped, area),
                            n_dry=mean(n*dry_month, area), n_full=mean(n*wet_month, area),
                            n_outside_fit=mean((monthly_air+offset < 10) | (monthly_air+offset > 20), area),
                            dry=mean(dry, area), full=mean(full, area), frozen=mean(soil < 0, area)))
    return results


def arrhenius(celsius):
    """Relative to 15 C. Only ratios between the old and present temperature enter the result."""
    return np.exp(.96*ELEMENTARY_CHARGE/BOLTZMANN*(1/288.15 - 1/(celsius+273.15)))


def old_depths(doc, bed):
    # Combine cases sharing an effective depth. These weights conserve the earlier
    # thermal contribution at each depth without assigning a climate cell to a lake.
    result = {}
    for key, args in SCENARIOS.items():
        parts = partition(doc, bed, *args)
        result[key] = {}
        for zone, rows in parts['rows'].items():
            group = {}
            for depth, temp, flux in rows:
                group[depth] = group.get(depth, 0.)+flux/arrhenius(temp)
            result[key][zone] = dict(weights=group, total=sum(row[2] for row in rows))
    return result


def at_depth(depth, centres, fraction, t, floor):
    """Interpolate each wet column at a representative depth. Hold endpoints constant."""
    if depth == -1:
        return floor
    # Profile endpoint values are annual means. Do not extrapolate below a shallow bottom.
    count = (fraction > 0).sum(axis=0)
    i = np.arange(len(count))
    below = np.minimum(np.sum(centres < depth, axis=0), count-1)
    above = np.maximum(0, below-1)
    delta = centres[below, i]-centres[above, i]
    alpha = np.divide(depth-centres[above, i], delta, out=np.zeros_like(delta), where=delta > 0)
    return t[above, i]+alpha.clip(0, 1)*(t[below, i]-t[above, i])


def water_summary(fields, old, fraction_o2, offsets=OFFSETS):
    basin = fields['basin']
    water = basin > 0
    b, body = basin[water], fields['body'][water]
    zones = dict(lake=body < 0, fresh=(body > 0) & (b != 143), saline=b == 143)
    assert np.all(sum(zones.values()) == 1)
    edge = fields['edge_m']
    out = []
    for label, mask in zones.items():
        saline = label == 'saline'
        salinity = float(fields['salt_sp']) if saline else 0.
        w = fields['area'][water][mask]
        p = fields['pressure_Pa'][mask]/STANDARD_ATMOSPHERE
        surface = fields['water_C'][:, mask]
        bed = fields['bed_C'][:, mask]
        profile = fields['profile_C'][:, mask]
        fraction = fields['fraction'][:, mask]
        depth = fields['depth_m'][mask]
        centres = edge[:-1, None]+.5*np.diff(edge)[:, None]*fraction
        ice = fields['ice'][:, mask] >= .5
        temp, depth_area = {}, {}
        for z in old['poor'][label]['weights']:
            match = depth >= (200 if z == -1 else z)
            if not match.any():
                # The deepest 3,500 m lake class exceeds this grid's maximum.
                match = depth == depth.max()
            layer = at_depth(z, centres, fraction, profile, bed.mean(0))
            temp[z] = (layer[match], w[match])
            depth_area[z] = int(match.sum())
        for offset in offsets:
            s = surface+offset
            # Local pressures and the old design oxygen mole fraction. This is a boundary condition.
            assert s.min() > -2.2 and s.max() < 40
            oxygen = oxygen_saturation(np.maximum(0., s), p, salinity, fraction_o2)
            fresh = oxygen_saturation(np.maximum(0., s), p, 0., fraction_o2)
            coeff = {z: mean(arrhenius(x+offset), weights) for z, (x, weights) in temp.items()}
            no_deep = {z: mean(arrhenius(x+(offset if 0 < z <= 100 else 0)), weights)
                       for z, (x, weights) in temp.items()}

            def totals(factors):
                return {k: sum(rate*factors[z] for z, rate in d[label]['weights'].items())
                        for k, d in old.items()}

            out.append(dict(zone=label, offset=offset, area=AREA*float(w.sum()), salt=salinity,
                            surface_C=mean(s, w), bed_C=mean(bed, w)+offset,
                            ice_share_held=mean(ice, w), saturation_mg_L=mean(oxygen, w),
                            if_fresh_mg_L=mean(fresh, w), n_index=mean(2.2**((s-15)/10), w),
                            methane_Tg=totals(coeff), shallow_only_Tg=totals(no_deep),
                            depth_counts=depth_area if not offset else {}))
    return out

def build(archive):
    record = read(HERE/'climate_inputs.json')
    assert record['parents'][0] == PAIR and record['producer'] == digest(HERE/'extract.py')
    parent = read(checked(COVER/'paired_sources.json', PAIR))
    warm = read(HERE/'warm_beds.json')
    assert warm['producer'] == digest(HERE/'warm_water.py') and warm['methane'] == WATER_SIG
    oxygen, nutrients, lakes = [read(checked(p, sig)) for p, sig in FINGERPRINTS.items()]
    old = old_depths(lakes, warm['bed_C'])
    o2 = oxygen['setting']['o2_fraction']
    records = []
    for y, y0 in zip(record['years'], parent['cases']['natural'], strict=True):
        assert (y['year']+60, y['weather'], y['ocean'], y['salt']) == (
            y0['year'], y0['raw'], y0['series'], y0['salt'])
        with np.load(checked(archive/y['file'], y['sha256'])) as data:
            fields = dict(data)
        land = land_summary(fields)
        water = water_summary(fields, old, o2)
        records.append(dict(year=y['year'], surface_C=y['surface_K']-273.15, land=land, water=water))
    sea = nutrients['seas']['south_pole_aitken']
    assert sea['salt']
    # Each old representative basin can include disconnected regions. Match only its own area.
    saline = sum(lakes['seas']['columns'][s+'_typical']['stands_for']['own_km2'] for s in SOUTH)
    area = dict(lake=lakes['kinds']['lake_area_km2']/1.e6,
                fresh=(lakes['seas']['totals']['area_km2']-saline)/1.e6, saline=saline/1.e6)
    sources = [HERE/'climate_inputs.json', HERE/'warm_beds.json', HERE/'extract.py', HERE/'warm_water.py',
               COVER/'paired_sources.json', *FINGERPRINTS, ROOT/'shared/constants.json',
               ROOT/'shared/constants.py', ROOT/'biosphere/ecology/lake.py']
    return dict(schema='terluna.research.gas-exposures/1', producer={'exposure.py': digest(Path(__file__))},
                inputs={str(p.relative_to(ROOT)): digest(p) for p in sources},
                reading_rule='Million km², degrees C and Tg per year. Positive offset warms every sample. '
                             'Depth -1 is the bed in seas deeper than 200 m.',
                evidence='Reweighted model output. Bucket water constrains scenarios for wet margins. '
                         'Saturation is potential oxygen at the surface. Deep oxygen is unresolved.',
                old_area=area, old_water_Tg={k: {z: r['total'] for z, r in row.items()} for k, row in old.items()},
                old_salt_saturation=sea['saturation_mg_l'], oxygen_fraction=o2, years=records)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive', type=Path)
    cli.add_argument('dest', type=Path)
    a = cli.parse_args()
    if not __debug__:
        raise ValueError('Enable numerical checks')
    result = build(a.archive)
    with a.dest.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    print(len(result['years']), 'years', result['old_area'], digest(a.dest))
