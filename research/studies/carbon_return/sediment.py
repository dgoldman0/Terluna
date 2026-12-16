"""Organic matter reaching the beds, burial and the return through decomposition.

All annual carbon fluxes here are in millions of tonnes of elemental carbon.
"""
from math import exp, log
from statistics import fmean

import numpy as np

from research.studies.carbon_cycle import run as old
from .beds import HERE, ROOT, read, check, sha

BEDS = HERE/'beds.json'
BUDGET = HERE.parent/'climate_emissions/emission_budget.json'
PARENT = HERE.parent/'carbon_cycle/results/carbon_cycle.json'
RADIATION = HERE.parent/'greenhouse_gases/greenhouse_gases.json'
PINS = {BEDS: '1490e1da5ce25da53c817fb575ff71011f22731e0d8dec7ca3405e575d069368',
        BUDGET: 'c3c4137903cc10306bf23bce242b5c488e08930694ab4bde3edda08704779af1',
        PARENT: 'ff2167a488f67c5a6eb48aa52561104362a8ffc230a0b769f636f34892830844',
        RADIATION: '85e066f1604debe7061b2f81dbe06186c955712b072cf6b2b1f94f4dcc483680'}
# Mendonça et al. (2017) supplementary Table 1, already including the negative lake term.
FITS = ((1.307-.310, .105, -.330, -.142, .134, .027),
        (1.040-.275, .065, -.307, -.124, .146, .069))
LOG_RATE = .0362     # per degree. Only the slope from Gudasz et al. (2010) Figure 1a enters
EFFICIENCY = .48     # Sobek et al. (2009), reference partition, sensitivity only


def sources():
    for path, h in PINS.items():
        check(path, h)
    beds = read(BEDS)
    check(HERE/'beds.py', beds['producer'])
    for name, h in beds['inputs'].items():
        check(ROOT/name, h)
    for kind in ('files', 'inputs'):
        for name, h in read(PARENT)['producer'][kind].items():
            check(ROOT/name, h)
    assert beds['exponents'] == [-row[3] for row in FITS]
    assert [y['year'] for y in beds['years']] == list(range(20, 30))
    data = {k: old.load(k, schema) for k, schema in old.INPUTS.items() if schema}
    return beds, data, read(BUDGET)['decadal']


def physical(beds, st, p, data, record):
    """Compute common predictors and scale the old spring calculation once by land runoff."""
    years, geo = beds['years'], beds['census']
    mean = lambda field: fmean(y[field] for y in years)
    assert abs(mean('land_C')-record['land']['air_C']) < 1.e-7
    assert abs(mean('surplus_mm')-mean('runoff_mm')) < 2.
    a = record['land']['land_area']        # million km²
    original = data[old.SPRINGS]['cases']['central']['states']['mature']['variants']['central']['moon']
    flow = mean('runoff_mm')*a             # mm times million km² = km³
    weight = flow/original['land_runoff_km3_yr']
    slope = next(x['loss_W_m2_K'] for x in read(RADIATION)['adjustment']['windows']
                 if x['first'] == 10 and x['last'] == 29)
    z = np.array(geo['depth_m'])
    area = sum(np.array(g['area_km2']) for g in geo['groups'])
    deepest = min(y['deepest_m'] for y in years)
    return dict(land_C=mean('land_C'), cropland_pct=p['uses_m2']['fields']*100/(a*1.e12),
                runoff_mm=mean('runoff_mm'), surplus_mm=mean('surplus_mm'), flow_km3=flow,
                old_flow_km3=original['land_runoff_km3_yr'], flow_factor=weight,
                bed_C=np.mean([y['bed_C'] for y in years], axis=0).tolist(),
                area_km2=geo['area_km2'], slope_deg=geo['slope_deg'], heat_loss_per_K=slope,
                deepest_m=deepest, beyond_fraction=float(area[z > deepest].sum()/area.sum()),
                old_atlas_km2=st['lake_m2']/1.e6)


def empirical(groups, x, shift=0., fit=0):
    """Sum the fitted rates over individual lakes. Input moments retain size within groups."""
    const, crop, slope, _, runoff, t = FITS[fit]
    air = x['land_C']+shift
    if fit == 1 and air >= 15:
        raise ValueError('Cool-region fit above its temperature cut')
    unit = (10**(const+t*air)*x['cropland_pct']**crop*x['slope_deg']**slope*x['runoff_mm']**runoff)
    return np.array([g['moments'][fit] for g in groups])*unit/1.e6


def fraction(temp, rate=1., efficiency=EFFICIENCY, slope=LOG_RATE):
    """Competing rates of permanent burial and decay. Calibrate only at 10 °C."""
    ratio = (1-efficiency)/efficiency*10**(slope*(np.asarray(temp)-10))
    return 1/(1+rate*ratio)


def split(deposition, f):
    buried = deposition*f
    recycled = deposition-buried
    return dict(delivered=float(deposition.sum()), buried=float(buried.sum()),
                recycled=float(recycled.sum()), efficiency=float(buried.sum()/deposition.sum()))


def sediment(beds, x, shift):
    geo = beds['census']
    groups = geo['groups']
    t = np.array(x['bed_C'])
    z = np.array(geo['depth_m'])
    base = empirical(groups, x)
    # Infer the delivered load just once from today's fitted NET burial. Never subtract
    # the full respiration a second time from an already net measurement.
    def trial(rate=1., eff=EFFICIENCY, supply=1., depth_shift=shift, slope=LOG_RATE):
        load = base/fraction(t, efficiency=eff, slope=slope)*supply
        return split(load, fraction(t+depth_shift, rate, eff, slope))

    result = dict(fixed=trial(), faster=trial(2.), slower=trial(.5), no_decay=trial(0.),
                  slow_deep=trial(np.where(z >= 200., .5, 1.)),
                  fast_shallow=trial(np.where(z < 200., 2., 1.)),
                  warm_shallow=trial(depth_shift=np.where(z < 200., shift, 0.)),
                  low_efficiency=trial(eff=.25), terrestrial=trial(eff=.67),
                  less_sensitive=trial(slope=.02), more_sensitive=trial(slope=.05),
                  half_supply=trial(supply=.5), double_supply=trial(supply=2.))
    # End members. Total aerobic return and zero oxidation are different limits.
    result['complete'] = split(base/fraction(t), 0.)
    geographic = empirical(groups, x, shift)
    empirical_cool = empirical(groups, x, shift, 1)
    result['spatial_fit'] = split(geographic/fraction(t+shift), fraction(t+shift))
    result['cool_fit'] = split(empirical_cool/fraction(t+shift), fraction(t+shift))
    # Resolution / catchment sensitivities and lognormal mean if residuals were independent.
    for name, field, factor in [('gentler', 'slope_deg', .5), ('steeper', 'slope_deg', 2.),
                                ('less_crop', 'cropland_pct', .5), ('more_crop', 'cropland_pct', 2.)]:
        result[name] = trial(supply=factor**FITS[0][{'slope_deg': 2, 'cropland_pct': 1}[field]])
    result['log_spread'] = trial(supply=exp(.5*(.40*log(10))**2))
    result['cold_beds'] = trial(depth_shift=shift+np.minimum(0., 5.-t))
    for value in result.values():
        value['extra_recycled'] = value['recycled']-result['fixed']['recycled']
    loads = base/fraction(t)
    net = loads*fraction(t+shift)
    def line(a, v, buried):
        return dict(km2=float(a), delivered=float(v), buried=float(buried),
                    recycled=float(v-buried), g_m2=float(buried*1e6/a))
    sizes = [dict(min_km2=g['min_km2'], n=g['n'], **line(sum(g['area_km2']), loads[i].sum(), net[i].sum()))
             for i,g in enumerate(groups)]
    area = np.array([g['area_km2'] for g in groups]).sum(0)
    by_depth = []
    for low, high in [(0, 100), (100, 250), (250, 1000), (1000, 10000)]:
        m = (z >= low) & (z < high)
        by_depth.append(dict(min_m=low, bed_C=float(np.average(t[m]+shift, weights=area[m])),
                             **line(area[m].sum(), loads[:, m].sum(), net[:, m].sum())))
    return dict(offset=shift, cases=result, sizes=sizes, depths=by_depth)
