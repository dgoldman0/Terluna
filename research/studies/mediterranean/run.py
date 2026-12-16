"""Compare complete lunar days as months, aligned by the model's solar seasons."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from shared.constants import MOON_RADIUS

HERE = Path(__file__).resolve().parent
ARCHIVE = Path('/media/projectspace/terluna-research/mediterranean-20261216')
SITE = (13, 56)  # 13.84° N, 45° W on the rotated climate grid, selected in years 1–2
LABELS = ('reference', 'ascent')
WINDOWS = {'first_two': (1, 2), 'all': (1, 20), 'first_decade': (1, 10),
           'second_decade': (11, 20), 'years_4_8': (4, 8), 'last_five': (16, 20)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def classify(t, p):
    """Peel et al. (2007), Table 1 and the overlap rule on p. 1637.

    t and p hold twelve cycle means (°C) and precipitation totals (mm).
    Each of the two six-cycle halves is contiguous in the seasonal calendar.
    """
    if t.shape != p.shape or t.shape[0] != 12 or not (np.isfinite(t).all() and np.isfinite(p).all()):
        raise ValueError('Expected twelve complete months of air temperature and precipitation')
    if p.min() < 0:
        raise ValueError('Negative precipitation')
    first = t[:6].mean(0) >= t[6:].mean(0)
    summer = np.where(first, p[:6], p[6:])
    winter = np.where(first, p[6:], p[:6])
    ps, pw = summer.sum(0), winter.sum(0)
    total = p.sum(0)
    # Annual aridity takes precedence over temperature.
    limit = 20 * t.mean(0) + np.where(pw >= .7 * total, 0, np.where(ps >= .7 * total, 280, 140))
    arid = total < limit
    hot, cold = t.max(0), t.min(0)
    mild = (cold > 0) & (cold < 18) & (hot > 10)
    temperate = mild & ~arid
    smin, wmax = summer.min(0), winter.max(0)
    dry_summer = (smin < 40) & (3*smin < wmax)
    dry_winter = 10*winter.min(0) < summer.max(0)
    cs = temperate & dry_summer & ~(dry_winter & (ps > pw))
    cw = temperate & dry_winter & ~cs
    warm = (hot < 22) & ((t > 10).sum(0) >= 4)
    csb = cs & warm
    masks = dict(thermal=mild, temperate=temperate, arid=arid, warm_temperate=temperate & warm,
                 Cs=cs, Csa=cs & (hot >= 22), Csb=csb, Csc=cs & (hot < 22) & ~warm,
                 Csb_wetter_winter=csb & (pw > ps), Cw=cw, Cf=temperate & ~cs & ~cw,
                 warm_dry_enough=temperate & warm & (smin < 40),
                 mild_drier_summer=temperate & warm & (smin < 40) & (ps < pw),
                 warm_contrast=temperate & warm & (3*smin < wmax))
    return masks, first, dict(warmest_C=hot, coolest_C=cold, warm_half_mm=ps, cool_half_mm=pw,
                              warm_driest_mm=smin, cool_wettest_mm=wmax,
                              half_year_gap_C=abs(t[:6].mean(0)-t[6:].mean(0)))


def align(air, rain, solar):
    """Keep each long day intact despite drift between the output and orbital years."""
    if air.shape != rain.shape or air.shape[:2] != solar.shape or air.shape[1] != 12:
        raise ValueError('Weather and solar record dimensions differ')
    scores = np.stack([np.roll(solar, -k, 1)[:, :6].sum(1) for k in range(12)], axis=1)
    start = scores.argmax(1)
    order = (start[:, None] + np.arange(12)) % 12
    years = np.arange(len(air))[:, None]
    return air[years, order], rain[years, order], start


def fraction(mask, weights):
    return float(weights[mask].sum() / weights.sum() * 100)


def describe(t, p, weights):
    masks, first, properties = classify(t, p)
    share = {key: fraction(a, weights) for key, a in masks.items()}
    site = {name: float(field[SITE]) for name, field in properties.items()}
    site.update(Csb=bool(masks['Csb'][SITE]), north_lit_half_warmer=bool(first[SITE]))
    places = np.flatnonzero(masks['Cs'] & (weights > 0))
    codes = ('Csa', 'Csb', 'Csc')
    result = dict(land_pct=share, site=site, warmest_cycle_C=float(t[:, weights > 0].max()),
                  cells={str(i): next(c for c in codes if masks[c].flat[i]) for i in places})
    return result, masks


def warmest_half(t, p):
    """Sensitivity to placing the local warmest six consecutive cycles first."""
    halves = np.stack([np.roll(t, -i, axis=0)[:6].mean(0) for i in range(12)])
    index = (halves.argmax(0) + np.arange(12)[:, None, None]) % 12
    return classify(np.take_along_axis(t, index, axis=0), np.take_along_axis(p, index, axis=0))[0]


def analyze(t, p, solar, rows, weights):
    air, rain, first = align(t, p, solar)
    np.testing.assert_array_equal(first+1, [r['first_cycle'] for r in rows])
    annual, windows, members = [], {}, {}
    for i, (a, b) in enumerate(zip(air, rain, strict=True)):
        r, _ = describe(a, b, weights)
        # Keep the same six calendar slots for this diagnostic even if
        # the warmer and cooler halves swap in an individual year.
        coastal_rain = b[:, SITE[0], SITE[1]]
        r['site']['driest_cycle_by_half'] = [int(i + coastal_rain[i:i+6].argmin() + 1)
                                              for i in (0, 6)]
        annual.append(dict(year=i+1, land_pct=r['land_pct'], site=r['site']))
    for name, (lo, hi) in WINDOWS.items():
        if hi > len(air):
            continue
        period = slice(lo-1, hi)
        m, n = air[period].mean(0), rain[period].mean(0)
        result, masks = describe(m, n, weights)
        # Averaging single-year areas asks a different question than
        # classifying a location's long-term monthly weather.
        result['mean_annual_land_pct'] = {
            key: float(np.mean([y['land_pct'][key] for y in annual[period]]))
            for key in ('Cs', 'Csb', 'Csb_wetter_winter', 'temperate')}
        members[name] = masks
        alt = warmest_half(m, n)
        result['warmest_half_pct'] = {key: fraction(alt[key], weights) for key in ('Cs', 'Csb')}
        result['shift_pct'] = {}
        for shift in (-1, 1):
            altered = classify(np.roll(m, shift, 0), np.roll(n, shift, 0))[0]
            result['shift_pct'][str(shift)] = {key: fraction(altered[key], weights)
                                                for key in ('Cs', 'Csb', 'Csb_wetter_winter')}
        for key in ('global_surface_K', 'net_W_m2', 'deep_storage_W_m2', 'water_storage_W_m2',
                    'site_day_K', 'site_night_K'):
            result[key] = float(np.mean([r[key] for r in rows[period]]))
        windows[name] = result
    return dict(annual=annual, windows=windows), members, (air, rain)


def cell_history(air, rain, cell):
    """Follow any twenty-year dry-summer cell across the same time windows in both treatments."""
    i, j = divmod(cell, 64)
    values = {}
    for name, (lo, hi) in WINDOWS.items():
        t = air[lo-1:hi, :, i, j].mean(0)
        p = rain[lo-1:hi, :, i, j].mean(0)
        masks, first, properties = classify(t, p)
        values[name] = dict(**{k: float(v) for k, v in properties.items()},
                            Csb=bool(masks['Csb']), Cs=bool(masks['Cs']),
                            north_lit_half_warmer=bool(first), cycles_over_10=int((t > 10).sum()))
    return values


def calendar_check(air, rain, own_start, other_start, weights):
    """Apply the other run's light calendar to this run's complete cycles."""
    difference = other_start - own_start
    t, p = [np.stack([np.roll(year, -delta, axis=0)
                      for year, delta in zip(data, difference, strict=True)]).mean(0)
            for data in (air, rain)]
    masks = classify(t, p)[0]
    return {key: fraction(masks[key], weights) for key in ('Cs', 'Csb')}


def rounded(value):
    if isinstance(value, dict):
        return {k: rounded(v) for k, v in value.items()}
    if isinstance(value, list):
        return [rounded(v) for v in value]
    if isinstance(value, float):
        return round(value, 8)
    return value


def calculate(manifest, monthly):
    meta = json.loads(manifest.read_text())
    if meta['schema'] != 'terluna.research.coupled-seasons/1' or digest(monthly) != meta['sha256']:
        raise ValueError('Monthly records differ from the archived extraction')
    if digest(HERE / 'recover.py') != meta['producer']['sha256']:
        raise ValueError('Extractor identity changed')
    result, members, aligned = {}, {}, {}
    with np.load(monthly) as data:
        land = data['basin'] == 0
        mu, weights = np.polynomial.legendre.leggauss(32)
        weight = weights[::-1, None]*land/128
        if land.shape != (32, 64) or land.sum() != 1381 or not land[SITE]:
            raise ValueError('Unexpected land mask')
        for label in LABELS:
            case = meta['cases'][label]
            rows = case['years']
            if case['driver'] != digest(HERE / 'extend.py') or [r['year'] for r in rows] != list(range(61, 81)):
                raise ValueError('Expected 20 coupled years with the recorded driver')
            a, p, s = [data[label+'_'+key] for key in ('air_K','rain_mm','north_minus_south_W_m2')]
            result[label], members[label], aligned[label] = analyze(a-273.15, p, s, rows, weight)
    cells = np.flatnonzero(land & np.logical_or.reduce([members[k]['all']['Cs'] for k in LABELS]))
    starts = {label: np.array([r['first_cycle'] for r in meta['cases'][label]['years']])
              for label in LABELS}
    for label, other in zip(LABELS, reversed(LABELS)):
        result[label]['candidate_history'] = {str(i): cell_history(*aligned[label], int(i)) for i in cells}
        result[label]['other_calendar_pct'] = calendar_check(*aligned[label], starts[label],
                                                             starts[other], weight)
    overlap = {name: {key: fraction(members['reference'][name][key] & members['ascent'][name][key], weight)
                      for key in ('Cs', 'Csb', 'Csb_wetter_winter', 'mild_drier_summer')} for name in WINDOWS}
    return dict(schema='terluna.research.mediterranean/1',
                producer=dict(file='run.py', sha256=digest(Path(__file__)), manifest=digest(manifest),
                              monthly=meta['sha256'], moon_radius_m=MOON_RADIUS),
                evidence='Dry-summer climate analogues during coupled adjustment. One trajectory per cloud treatment.',
                reading_rule='Area percentages refer to all grid land. Classify after averaging aligned 715 h '
                             'cycles within each window. Years count from coupling. Cells use row*64+column.',
                windows=WINDOWS, land_km2=float(weight.sum()*4*np.pi*(MOON_RADIUS/1000)**2),
                lat_deg=np.degrees(np.arcsin(mu[::-1])).tolist(), site=SITE,
                cases=rounded(result), overlap_pct=rounded(overlap))


if __name__ == '__main__':
    args = argparse.ArgumentParser()
    args.add_argument('--monthly', type=Path, default=ARCHIVE / 'monthly.npz')
    ns = args.parse_args()
    output = calculate(HERE / 'coupled_seasons.json', ns.monthly)
    (HERE / 'mediterranean.json').write_text(json.dumps(output, indent=2, allow_nan=False)+'\n')
