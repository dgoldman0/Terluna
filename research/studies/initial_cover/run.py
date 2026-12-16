"""Measure the temperature response to initial cover from the saved regional data."""
import json
from pathlib import Path

import numpy as np

from research.studies.initial_cover.experiment import CASES, MANIFEST, check, digest, masks, read
from shared.constants import MOON_RADIUS

HERE = Path(__file__).resolve().parent
# Each tuple compares the cooler candidate with a matched run lacking that cover.
PAIRS = [('natural', 'bare'), ('ice_deep', 'bare'),
         ('ice', 'bare'), ('natural', 'snow'), ('ice_deep', 'deep'),
         ('snow', 'bare'), ('natural', 'ice'), ('deep', 'bare'), ('ice_deep', 'ice')]
WINDOWS = dict(year=slice(None), first_cycle=slice(0, 10), last_three=slice(90, 120),
               fourth_interval=slice(3, 4))
TEMPERATURES = ('lake_surface_C', 'shore_surface_C', 'lake_air_C', 'shore_air_C',
                'region_surface_C', 'region_air_C', 'distant_air_C', 'liquid_C',
                'poleward_surface_C', 'equatorward_surface_C')


def mean(x, weights):
    return np.average(x, weights=weights, axis=-1)


def original(data, basin):
    """The adopted 20-year runs inherited some land snow from the slab model."""
    land = basin == 0
    _, shore = masks(basin)
    area = np.broadcast_to(np.polynomial.legendre.leggauss(32)[1][::-1, None], basin.shape)
    return dict(global_surface_C=mean(data['original_surface_K'].ravel(), area.ravel())-273.15,
                max_ice_m=data['original_ice_m'][~land].max(),
                land_snow_pct=100*mean(data['original_snow_m'][land] > 0, area[land]),
                shore_snow_mm=1000*mean(data['original_snow_m'][shore], area[shore]))


def first_below(z, limit=1.):
    """One-based interval containing the first sub-threshold average, if sampled."""
    return [int(hit[0])+1 if len(hit) else None
            for hit in (np.flatnonzero(column < limit) for column in z.T)]


def snow_history(data, ground, weights):
    """Use interval means to test local persistence without tracing individual crystals."""
    z = data['snow'][:, ground]*1000
    assert np.min(z) >= 0
    trajectory = np.vstack((data['initial_snow_m']*1000, z, data['final_snow_m']*1000))
    keep = trajectory.min(0) >= 1.
    clear = np.flatnonzero(np.all(z == 0, axis=1))
    return dict(fourth_interval_mm=mean(z[3], weights),
                fourth_interval_1mm_pct=100*mean(z[3] >= 1., weights),
                fourth_interval_max_mm=z[3].max(),
                first_interval_below_1mm=first_below(z),
                first_snow_free_interval=int(clear[0])+1 if len(clear) else None,
                all_year_1mm_cells=int(keep.sum()),
                all_year_1mm_pct=100*mean(keep, weights),
                first_month_minimum_by_cell_mm=z[:10].min(0).tolist(),
                year_minimum_by_cell_mm=trajectory.min(0).tolist(),
                first_month_mm=mean(z[:10], weights).tolist())


def regional(data, basin):
    lake, shore = masks(basin)
    area = np.broadcast_to(np.polynomial.legendre.leggauss(32)[1][::-1, None]/128, basin.shape)
    region = lake | shore
    water, ground = lake[region], shore[region]
    w, l, r = area[lake], area[shore], area[region]
    # Reweight the distant reference by the same latitude shares as the region.
    rows = np.where(region, area, 0).sum(1)
    assert not rows[2:].any()
    values = dict(distant_air_C=mean(data['far_air'], rows[:2])-273.15,
                  liquid_C=mean(data['water_C'], w),
                  ice_m=mean(data['ice'][:, water], w),
                  ice_mask_pct=100*mean(data['cover'][:, water], w),
                  snow_mm=1000*mean(data['snow'][:, ground], l),
                  snow_1mm_pct=100*mean(data['snow'][:, ground] >= .001, l))
    for name, idx, weights in [('lake', water, w), ('shore', ground, l),
                               ('region', slice(None), r)]:
        for field, key in [('surface', 'ts'), ('air', 'tas'), ('lowest', 'air')]:
            values[name+'_'+field+'_C'] = mean(data[key][:, idx], weights)-273.15
        values[name+'_solar_W_m2'] = mean(data['sun'][:, idx], weights)
        values[name+'_albedo'] = mean(data['albedo'][:, idx], weights)
    for row, label in enumerate(('poleward', 'equatorward')):
        selected = ground & (np.nonzero(region)[0] == row)
        values[label+'_snow_mm'] = 1000*mean(data['snow'][:, selected], r[selected])
        values[label+'_surface_C'] = mean(data['ts'][:, selected], r[selected])-273.15
    assert all(x.shape == (120,) and np.isfinite(x).all() for x in values.values())
    thickness = data['ice_m']
    hours = data['ice_hours']
    assert hours[0] == 0 and hours[-1] == 8580
    assert np.all((np.diff(hours) > 0) & (np.diff(hours) <= 16))
    assert thickness.shape == (len(hours), len(w))
    samples = mean(thickness, w)
    start = dict(ice_m=samples[0], mask_pct=100*mean(data['initial_mask'], w),
                 fraction_pct=100*mean(data['initial_fraction'], w),
                 snow_on_ice_mm=1000*mean(data['initial_ice_snow_m'], w),
                 shore_snow_mm=1000*mean(data['initial_snow_m'], l),
                 lake_surface_C=mean(data['initial_surface_K'][water], w)-273.15,
                 shore_surface_C=mean(data['initial_surface_K'][ground], l)-273.15)
    end = dict(ice_m=samples[-1], ice_change_m=samples[-1]-samples[0],
               shore_snow_mm=1000*mean(data['final_snow_m'], l),
               sampled_min_ice_m=samples.min(), sampled_max_ice_m=samples.max(),
               always_icy_cells=int((thickness.min(0) > 0).sum()),
               snow_free_shore_intervals=int((values['snow_mm'] == 0).sum()))
    return start, end, values, snow_history(data, ground, l)


def contrast(treatment, baseline):
    """Positive differences denote cooling. Combine equal-duration means before rounding."""
    difference = {k: baseline[k]-treatment[k] for k in TEMPERATURES}
    result = {period: {k: v[sl].mean() for k, v in difference.items()}
              for period, sl in WINDOWS.items()}
    result['cycles'] = {k: v.reshape(12, 10).mean(1).tolist() for k, v in difference.items()}
    return result


def rounded(v):
    if isinstance(v, dict):
        return {k: rounded(x) for k, x in v.items()}
    if isinstance(v, list):
        return [rounded(x) for x in v]
    if isinstance(v, (float, np.floating)):
        return round(float(v), 6)
    return v


def build(folder=HERE):
    meta = read(folder/'cover_inputs.json')
    if meta['schema'] != 'terluna.research.initial-cover-fields/1' or meta['manifest'] != MANIFEST:
        raise ValueError('Unexpected archive or schema')
    for key in ('experiment.py', 'extract.py', 'launch.sh'):
        check(HERE/key, meta['producer'][key])
    manifest = read(check(HERE.parent/'mediterranean/coupled_seasons.json', MANIFEST))
    if meta['original_start'] != manifest['cases']['ascent']['years'][0]['start']:
        raise ValueError('Changed original start')
    cases, history = {}, {}
    with np.load(check(folder/'regional.npz', meta['sha256'])) as data:
        basin = data['basin']
        inherited = original(data, basin)
        lake, shore = masks(basin)
        assert lake.sum() == 11 and shore.sum() == 10
        keys = [key.removeprefix('bare_') for key in data.files if key.startswith('bare_')]
        for case in CASES:
            fields = {k: data[case+'_'+k].astype(float) for k in keys}
            start, end, values, snow = regional(fields, basin)
            history[case] = values
            annual = {k: v.mean() for k, v in values.items()}
            cycles = {k: values[k].reshape(12, 10).mean(1).tolist()
                      for k in ('ice_m', 'snow_mm', 'ice_mask_pct', 'shore_surface_C', 'lake_surface_C',
                                'poleward_snow_mm', 'equatorward_snow_mm')}
            cases[case] = dict(start=start, end=end, annual=annual, cycles=cycles, snow=snow)
    contrasts = {a+'_vs_'+b: contrast(history[a], history[b]) for a, b in PAIRS}
    area = np.polynomial.legendre.leggauss(32)[1][::-1, None]*(4*np.pi*(MOON_RADIUS/1000)**2/128)
    return rounded(dict(schema='terluna.research.initial-cover/1',
        producer={name: digest(HERE/name) for name in ('run.py', 'experiment.py', 'extract.py')},
        inputs_sha256=digest(folder/'cover_inputs.json'), regional_sha256=meta['sha256'],
        evidence='Six one-year continuations of one coupled state. Each has a single weather history.',
        reading_rule='Cooling in C is the second case minus the first. Cycles are ten consecutive '
                     '71.5-hour means. Air is diagnostic 167. Surface includes exposed ice. '
                     'Liquid is the upper 4 m. Snow is in water equivalent.',
        lake_km2=(lake*area).sum(), shore_km2=(shore*area).sum(),
        shore_cell_ids=np.flatnonzero(shore).tolist(), poleward_shore_pct=100*(shore*area)[0].sum()/(shore*area).sum(),
        original_coupled_start=inherited, cases=cases, cooling=contrasts))


if __name__ == '__main__':
    (HERE/'initial_cover.json').write_text(json.dumps(build(), indent=2, allow_nan=False)+'\n')
