"""Annual energy terms, methane histories and water over a fixed set of land cells."""
import argparse
import json
from pathlib import Path
import numpy as np

from research.studies.water_lock import combine


def build(root, last):
    product = root/f'full_light{last}.json'
    data = combine.read(product)
    audit = combine.read(root/f'audit{last}.json', data['audit'])
    biology = combine.read(root/f'local{last}.json', data['biology'])
    control = root/'reduced/control.00089.npz'
    control_record = combine.read(root/'runs/control/year.00089.json')
    assert control_record['sha256']['MOST'] == audit['years'][0]['raw_weather']
    assert combine.digest(control) == control_record['reduction']
    with np.load(control) as f:
        reference = dict(year=29, weather=control_record['reduction'],
                         vapour=float(np.average(f['m_prw'], weights=f['weight'])))
    rows = []
    for row, alt in zip(audit['years'][1:], biology['rows'], strict=True):
        y = row['year']
        k = f'{y+60:05d}'
        rec = combine.read(root/f'runs/warm/year.{k}.json')
        assert rec['sha256']['MOST'] == row['raw_weather'] == alt['source_weather']
        name = root/f'reduced/warm.{k}.npz'
        assert combine.digest(name) == rec['reduction']
        with np.load(name) as f:
            def avg(key):
                return float(np.average(f['m_'+key], weights=f['weight']))
            sw, lw = avg('top_sw'), -avg('top_lw')
            clear_sw, clear_lw = avg('clear_top_sw'), -avg('clear_top_lw')
            np.testing.assert_allclose([rec['absorbed'], rec['outgoing'], row['net_W_m2']],
                                       [sw, lw, sw-lw], atol=1.e-8, rtol=0)
            rows.append(dict(year=y, K=row['temperature_K'], absorbed=sw, outgoing=lw, net=sw-lw,
                             clear_absorbed=clear_sw, clear_outgoing=clear_lw, cover=avg('clt'),
                             cloud_solar=sw-clear_sw, cloud_thermal=clear_lw-lw, vapour=avg('prw'),
                             gas_increment=row['trace_W_m2'], rain=avg('rain'), ocean=row['ocean_W_m2'],
                             deep=row['deep_W_m2'], ppm=row['end_ppm'], local_ppm=alt['local_ppm'],
                             weather=rec['reduction']))
    assert len(rows) % 20 == 0 and rows[-1]['year'] == last
    decades = []
    for start in range(0, len(rows), 10):
        chunk = rows[start:start+10]
        d = {k: float(np.mean([r[k] for r in chunk])) for k in rows[0] if k not in ('year', 'weather')}
        decades.append(dict(first=chunk[0]['year'], last=chunk[-1]['year'], **d))
    record, dry = [], []
    for window in data['windows']:
        a, b = window['first'], window['last']
        p = root/f'altitudes_{a}_{b}.json'
        h = combine.read(p, window['water']['receipt'])
        assert combine.digest(p.with_suffix('.npz')) == h['sha256']
        with np.load(p.with_suffix('.npz')) as f:
            record.append(dict(f))
            dry.append(f['dryland'])
    w = record[0]['weight']
    land = record[0]['land']
    same = np.logical_and.reduce(dry)
    assert same.any()
    fixed, regions = [], []
    for r, window in zip(record, data['windows'], strict=True):
        np.testing.assert_array_equal(r['land'], land)
        np.testing.assert_array_equal(r['weight'], w)
        selected = r['dryland']
        fall = r['snow_dry'] + r['rain_dry']
        def fraction(mask):
            return np.average(mask[:, selected], weights=w[selected], axis=1).tolist()
        regions.append(dict(last=window['last'], cells=int(selected.sum()),
                            above_ground=fraction(fall > r['ground']),
                            above_point_one=fraction(fall >= .1)))
        def weighted(x):
            return np.average(x[..., same], weights=w[same], axis=-1)
        fixed.append(dict(last=window['last'], ground=float(weighted(r['ground'])), **{
            k: weighted(r[k]).tolist() for k in ('rain_out', 'snow_out', 'rain_dry', 'snow_dry')}))
    return dict(schema='terluna.water-lock.series/1',
                producer=dict(model=data['producer'], exporter=combine.digest(Path(__file__))),
                full_light=combine.digest(product), reference=reference, years=rows, decades=decades,
                common_dry=fixed, regions=regions,
                dry_cells=int(same.sum()), dry_land_share=float(w[same].sum()/w[land].sum()),
                km=record[0]['height_km'].tolist(),
                evidence='The clear-sky fluxes are diagnostics on the same meteorology. '
                         'Differences identify energy terms without identifying causes.',
                reading_rule='Global surface in K. Downward net flux and ocean uptake positive in W/m2. '
                             'Ocean and deep fluxes use wet area. Vapour in kg/m2. Cloud fraction from 0 to 1. '
                             'Rain includes snow as water equivalent. Common dry profiles use only land below '
                             '0.1 mm/24 h in every twenty-year group, with area weights. Fluxes in mm/24 h. '
                             'Regions use dry land in each period. At each altitude they give the fraction of '
                             'dry land area where falling water in intervals with zero surface arrival, averaged '
                             'over all time, exceeds total ground precipitation or reaches 0.1 mm/24 h.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path)
    p.add_argument('last', type=int)
    a = p.parse_args()
    print(json.dumps(build(a.archive, a.last), indent=2, allow_nan=False))
