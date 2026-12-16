"""Rain timing on temperate land and local weather along the six shared mild shores."""
import argparse
import json
from pathlib import Path

import numpy as np

from research.studies.mediterranean import run


HOURS = 71.5
INTERVALS = run.ARCHIVE / 'shore/intervals.npz'
PHASES = {
    'morning': (-.25, 0), 'afternoon': (0, .25), 'night': (.25, .75),
    'early_morning': (-.25, -.125), 'late_morning': (-.125, 0),
    'early_afternoon': (0, .125), 'late_afternoon': (.125, .25),
    'evening': (.25, .5), 'predawn': (.5, .75),
}


def timing(rain, first, weights, xyz):
    """Use the same six slots every year at a location. Compare like calendars."""
    p = np.where(first, rain[:, :6], rain[:, 6:])
    driest = p.argmin(1)
    assert np.all((p == p.min(1, keepdims=True)).sum(1) == 1)
    distance = run.MOON_RADIUS / 1000 * np.arccos(np.clip(xyz @ xyz.T, -1, 1))
    like = np.triu(first[:, None] == first[None, :], 1)
    same = (driest[:, :, None] == driest[:, None, :]).mean(0)
    counts = np.eye(6)[driest].sum(0)
    # Preserve each cell's distribution of dry dates, but pair different years.
    baseline = (counts @ counts.T - same * len(p)) / (len(p)*(len(p)-1))

    def pairs(selection):
        mask = selection & like
        w = (weights[:, None]*weights[None, :])[mask]
        return dict(pairs=int(mask.sum()), same_year_pct=float(100*np.average(same[mask], weights=w)),
                    different_years_pct=float(100*np.average(baseline[mask], weights=w)))

    return dict(cells=len(first), change_pct=float(100*(driest[1:] != driest[:-1]).mean(0)@weights),
                within_300_km=pairs(distance < 300), beyond_1000_km=pairs(distance > 1000))


def solar_time(angle):
    """Local noon is an integer. Each saved hour angle represents an interval centre."""
    t = np.unwrap(angle.astype(float))/(2*np.pi)
    if not np.all((np.diff(t) > .09) & (np.diff(t) < .11)):
        raise ValueError('Gap in local solar phase')
    return t


def fractions(t, noons, lo, hi):
    """Share of each interior 71.5 h bin in the requested part of each solar day."""
    edge = (t[1:]+t[:-1])/2
    a = np.maximum(edge[:-1], noons[:, None]+lo)
    b = np.minimum(edge[1:], noons[:, None]+hi)
    return np.maximum(0, b-a)/np.diff(edge)


def coast(fields):
    """Averages for one cell, keeping only complete sunrise-to-sunrise days for rain timing."""
    t = solar_time(fields['phase'])
    noons = np.arange(np.ceil((t[0]+t[1])/2+.25), np.floor((t[-2]+t[-1])/2-.75)+1)
    amounts, phases = {}, {}
    for name, (lo, hi) in PHASES.items():
        parts = fractions(t, noons, lo, hi)
        amounts[name] = parts @ fields['p'][1:-1]
        w = parts.sum(0)
        stats = {k: float(np.average(fields[k][1:-1], weights=w))
                 for k in ('air_C', 'wind_m_s', 'cloud_pct')}
        phases[name] = dict(**stats, precipitation_mm=float(amounts[name].mean()))
    a, m, n = (amounts[k] for k in ('afternoon', 'morning', 'night'))
    whole = fractions(t, noons, -.25, .75) @ fields['p'][1:-1]
    np.testing.assert_allclose(m+a+n, whole, atol=1e-8)
    day = np.cos(fields['phase']) > 0
    summary = dict(annual_mm=float(fields['p'].sum()/20),
                   daylight_C=float(fields['air_C'][day].mean()),
                   darkness_C=float(fields['air_C'][~day].mean()),
                   cloud_pct=float(fields['cloud_pct'].mean()),
                   cycle_high_C=float(fields['high'].reshape(240, 10).max(1).mean()-273.15),
                   cycle_low_C=float(fields['low'].reshape(240, 10).min(1).mean()-273.15),
                   afternoon_wetter_than_rest_pct=float(100*np.mean(a > m+n)),
                   afternoon_over_10_mm_pct=float(100*np.mean(a > 10)))
    return dict(complete_days=len(a), lowest_air_C=float(fields['low'].min()-273.15),
                summary=summary, phases=phases)


def dry_months(fields, months):
    """Within years 2–19 compare the driest local solar day with its five peers.

    Match to the noon nearest each 715 h bin centre. Leave room at both ends
    to interpolate vapour around midnight without using an incomplete day.
    """
    t = solar_time(fields['phase'])
    base = np.arange(1, 19)[:, None]*120 + months[1:-1]*10
    noons = np.rint((t[base+4]+t[base+5])/2).ravel()
    assert len(np.unique(noons)) == len(noons)
    all_day = fractions(t, noons, -.5, .5)
    afternoon = fractions(t, noons, 0, .25)
    assert np.all((all_day.sum(1) > 9) & (all_day.sum(1) < 11))
    p = all_day @ fields['p'][1:-1]

    def vapour(when):
        return np.interp(noons+when, t, fields['vapour'])

    values = dict(precipitation_mm=p, afternoon_mm=afternoon @ fields['p'][1:-1],
                  convective_mm=all_day @ fields['convective'][1:-1],
                  evaporation_mm=all_day @ fields['evaporation'][1:-1],
                  dawn_vapour_kg_m2=vapour(-.25), storage_change_mm=vapour(.5)-vapour(-.5))
    driest = p.reshape(-1, 6).argmin(1)
    mask = (driest[:, None] == np.arange(6)).ravel()
    result = {key: float(v[~mask].mean()-v[mask].mean()) for key, v in values.items()}
    result['change_pct'] = float(100*np.mean(driest[:-1] != driest[1:]))
    return result


def aggregate(items, w):
    return {k: float(np.average([v[k] for v in items], weights=w)) for k in items[0]}


def analyse(label, data, monthly, climate, common, area, xyz):
    mask, first, order, rain, props = climate
    select = mask['temperate'] & (area > 0)
    w = area[select]/area[select].sum()
    ids = np.flatnonzero(select)
    stored = data[label+'_cells']
    idx = np.searchsorted(stored, ids)
    np.testing.assert_array_equal(stored[idx], ids)
    raw = {k.removeprefix(label+'_'): data[k][:, idx].astype(float)
           for k in data.files if k.startswith(label+'_') and not k.endswith('_cells')}
    for key in ('large', 'convective', 'evaporation'):
        raw[key] *= HOURS*3600*1000  # metres per second to mm per record
    raw['evaporation'] *= -1
    raw['p'] = raw.pop('large')+raw['convective']
    raw['air_C'] = raw.pop('air')-273.15
    raw['cloud_pct'] = 100*raw.pop('cloud')
    raw['wind_m_s'] = np.hypot(raw.pop('u'), raw.pop('v'))
    for key, values in raw.items():
        if values.shape != (2400, len(w)) or not np.isfinite(values).all():
            raise ValueError(f'Incomplete {key}')
    np.testing.assert_allclose(raw['p'].reshape(20, 12, 10, -1).sum(2),
                               monthly[label+'_rain_mm'][:, :, select], rtol=2e-7, atol=2e-6)
    np.testing.assert_allclose(raw['air_C'].reshape(20, 12, 10, -1).mean(2),
                               monthly[label+'_air_K'][:, :, select]-273.15, atol=1e-8)
    warm_first = first[select]
    stats = timing(rain[:, :, select], warm_first, w, xyz[select])
    stats['half_year_gap_C'] = float(props['half_year_gap_C'][select]@w)
    contrasts, sites = [], {}
    for j, cell in enumerate(ids):
        series = {key: value[:, j] for key, value in raw.items()}
        slots = slice(0, 6) if warm_first[j] else slice(6, 12)
        contrasts.append(dry_months(series, order[:, slots]))
        if common.flat[cell]:
            sites[str(cell)] = coast(series)
    sites_w = area[common]/area[common].sum()
    phases = {k: aggregate([site['phases'][k] for site in sites.values()], sites_w) for k in PHASES}
    total = sum(phases[k]['precipitation_mm'] for k in ('morning', 'afternoon', 'night'))
    overview = aggregate([site['summary'] for site in sites.values()], sites_w)
    overview.update(afternoon_rain_pct=100*phases['afternoon']['precipitation_mm']/total,
                    half_year_gap_C=float(props['half_year_gap_C'][common]@sites_w),
                    warm_half_mm=float(props['warm_half_mm'][common]@sites_w),
                    cool_half_mm=float(props['cool_half_mm'][common]@sites_w))
    return dict(temperate=stats, temperate_dry_contrast=aggregate(contrasts, w),
                shared_shores=overview, phases=phases, sites=sites)


def calculate(intervals=INTERVALS, archive=run.ARCHIVE):
    manifest = run.HERE / 'coupled_seasons.json'
    meta = json.loads(manifest.read_text())
    monthly = archive / 'monthly.npz'
    if run.digest(monthly) != meta['sha256']:
        raise ValueError('Monthly archive changed')
    with np.load(intervals) as data, np.load(monthly) as months:
        if str(data['manifest']) != run.digest(manifest):
            raise ValueError('Interval archive comes from a different experiment')
        basin = months['basin']
        mu, weights = np.polynomial.legendre.leggauss(32)
        area = weights[::-1, None]*(basin == 0)/128
        lat = np.arcsin(mu[::-1, None])
        lon = 2*np.pi*np.arange(64)/64
        xyz = np.stack(np.broadcast_arrays(np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon),
                                           np.sin(lat)), axis=-1)
        climates = {}
        common = basin == 0
        for label in run.LABELS:
            t, p, starts = run.align(months[label+'_air_K']-273.15, months[label+'_rain_mm'],
                                     months[label+'_north_minus_south_W_m2'])
            np.testing.assert_array_equal(starts+1, [y['first_cycle'] for y in meta['cases'][label]['years']])
            masks, first, props = run.classify(t.mean(0), p.mean(0))
            common &= masks['mild_drier_summer']
            climates[label] = (masks, first, (starts[:, None]+np.arange(12)) % 12, p, props)
        cells = {}
        for i, j in np.argwhere(common):
            neighbours = basin[[i-1, i+1, i, i], [j, j, (j-1) % 64, (j+1) % 64]]
            cells[str(i*64+j)] = dict(lat=float(np.degrees(lat[i, 0])), lon=float((j*360/64+180)%360-180),
                                     water_ids=[int(k) for k in np.unique(neighbours) if k])
        cases = {label: analyse(label, data, months, climates[label], common, area, xyz)
                 for label in run.LABELS}
        return run.rounded(dict(schema='terluna.research.shore-weather/1',
            producer={p.name: run.digest(p) for p in [run.HERE/'intervals.py', run.HERE/'shore_weather.py',
                      run.HERE/'run.py', manifest, monthly, intervals]},
            reader=str(data['reader']), moon_radius_m=run.MOON_RADIUS,
            evidence='Two adjusting coupled runs. Each treatment supplies one weather history.',
            reading_rule='Temperate land uses each case separately. Shared mild shores use their intersection '
                         'after the broader drier-summer test. Dry contrasts are other five minus driest, '
                         'years 2–19. Phase totals integrate 71.5 h averages. Cell IDs use row*64+column.',
            cells=cells, shared_land_pct=run.fraction(common, area), cases=cases))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--archive', type=Path, default=run.ARCHIVE)
    archive = parser.parse_args().archive
    result = calculate(archive/'shore/intervals.npz', archive)
    (run.HERE/'shore_weather.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
