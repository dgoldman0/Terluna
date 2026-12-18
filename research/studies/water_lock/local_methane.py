"""Recalculate methane sources and sinks from saved weather, without changing the GCM."""
import argparse
import json
from pathlib import Path

import numpy as np

from research.studies.climate_emissions import budget, exposure
from research.studies.water_lock import combine, methane_forcing

HERE = Path(__file__).resolve().parent


def budget_terms(land, water, inputs, gases, nutrients):
    rows = budget.compare(dict(land=land, water=water, surface_C=0.), inputs, gases, nutrients)
    result = []
    for row in rows:
        m = row['methane']
        food = float(np.mean(m['food_Tg']))
        wetland = m['margin_Tg']
        aquatic = m['cases']['temperature']['water_Tg']
        uptake = m['cases']['half_activity']['uptake_Tg_ppm']
        result.append(dict(wetland=wetland, food=food, aquatic=aquatic,
                           source=wetland+food+aquatic, uptake=uptake))
    return result


def follow(terms, inventory, inputs, temperature, seconds):
    rates = dict(inputs, source_Mt_per_year=[terms['source']]*3,
                 uptake_Mt_per_year_ppm=[terms['uptake']]*3)
    return methane_forcing.advance(inventory, temperature, rates, seconds)


def calculate(root, last):
    inputs, gases, nutrients = budget.verify()
    e = exposure
    saved = e.read(e.HERE/'warm_beds.json')
    old = e.old_depths(e.read(e.LAKES), saved['bed_C'])
    q = combine.read(HERE/'rates.json')
    reference = inputs['years'][-1]
    assert reference['year'] == 29
    previous = budget_terms([reference['land'][0]], [r for r in reference['water'] if r['offset'] == 0],
                            inputs, gases, nutrients)[0]
    assert combine.digest(root/'biology/extract.py') == combine.digest(e.HERE/'extract.py')
    assert combine.digest(root/'biology/annual_fields.py') == combine.digest(HERE/'annual_fields.py')
    rows = []
    direct = capped = q['initial_ppm']
    for year in range(29, last+1):
        case = 'control' if year == 29 else 'warm'
        k = f'{year+60:05d}'
        folder = root/'runs'/case
        raw = root/f'biology/climate_{year}.npz'
        annual = combine.read(folder/f'year.{k}.json')
        marine = combine.read(folder/f'ocean.{k}.json')
        with np.load(raw) as f:
            fields = dict(f)
        assert fields['weather'] == annual['sha256']['MOST'] and fields['ocean'] == marine['series']
        assert fields['temperature'] == annual['temperature']
        t = annual['temperature']
        shift = min(0., q['start_K']+3.-t)
        offsets = (0., shift) if shift < 0. else (0.,)
        land = e.land_summary(fields, offsets=offsets)
        water = e.water_summary(fields, old, inputs['oxygen_fraction'], offsets=offsets)
        terms = budget_terms(land, water, inputs, gases, nutrients)
        if year == 29:
            for key, value in previous.items():
                np.testing.assert_allclose(terms[0][key], value, rtol=1.e-12)
            continue
        running = combine.read(folder/f'methane.{k}.json')
        seconds = 17160*1800/running['earth_years']
        a = follow(terms[0], direct, q, t, seconds)
        b = follow(terms[-1], capped, q, t, seconds)
        direct, capped = a['end_ppm'], b['end_ppm']
        rows.append(dict(year=year, temperature_K=t, recorded_ppm=running['end_ppm'],
                         local_ppm=direct, normalized_ppm=capped, change_ppm=a['change_ppm'],
                         local_minus_recorded_ppm=direct-running['end_ppm'],
                         effect_above_3K_ppm=direct-capped, reference_shift_K=shift,
                         emitted_Mt=a['emitted_Mt'], removed_Mt=a['removed_Mt'],
                         source_terms=terms[0], source_weather=annual['sha256']['MOST'],
                         series=marine['series'], fields=combine.digest(raw)))
    return dict(schema='terluna.water-lock.local-methane/1', rows=rows,
                producer={p.name: combine.digest(p) for p in
                          (Path(__file__), HERE/'annual_fields.py', HERE/'methane_forcing.py',
                           e.HERE/'budget.py', e.HERE/'extract.py', e.HERE/'exposure.py', HERE/'rates.json')},
                parent=budget.PINS[budget.INPUT], control_year_29=previous,
                evidence='Offline inventories on the same weather. Neither recalculation feeds back on the run.',
                reading_rule='Dry ppm. Source terms in million tonnes CH4 per Earth year, uptake per ppm. '
                             'Normalized series cools air, soil and water equally for the rate calculation only '
                             'when the global temperature exceeds the year 29 mean by more than 3 K.')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path)
    p.add_argument('last', type=int)
    a = p.parse_args()
    print(json.dumps(calculate(a.archive, a.last), indent=2, allow_nan=False))
