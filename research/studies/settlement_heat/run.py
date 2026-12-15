"""Algebraic heat requirements on saved weather. No atmosphere or ocean time stepping."""
import hashlib
import json
from pathlib import Path

import numpy as np

from shared.constants import STEFAN_BOLTZMANN

HERE = Path(__file__).resolve().parent
WEATHER = HERE / 'weather.json'
HOMES = HERE.parent / 'ways_of_living/results/ways_of_living.json'
INPUTS = {WEATHER: ('terluna.research.settlement-weather/1',
                    'df480478ea83bd99fec95426103472b268b9daf9ba29420e4b3690cd3dab22b9'),
          HOMES: ('terluna.research.ways-of-living/1',
                  '9ef2b91e2d80edf9703036d011045f83655d10d4fccc39968fafa738c0d38148')}
BANDS = ('efficient', 'european', 'high_income')
# Test assumptions, not inferred from the weather.
AIR_CAPACITY = 1500.0  # J m^-3 K^-1
VENTILATION = (100, 500, 2000)  # speed times equivalent mixed depth, m²/s
CITY_KM, TARGET_KM = 50, 20
SHARE = 0.5  # fraction of the existing heat reaching the target outdoors
LATENT_J_KG = 2.501e6  # climate/crm/gcm_site.py, LV
# kg/m³ and J/(kg K), Heisler and Brazel, Table 2-3.
MATERIALS = {'asphalt': (2114, 920), 'concrete': (2307, 670)}


def read(path):
    schema, expected = INPUTS[path]
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f'Inputs changed: {path}')
    data = json.loads(path.read_text())
    if data['schema'] != schema:
        raise ValueError(path)
    return data


def loss(width_km, ventilation, ground_C):
    """W/(m² K), well-mixed square plus a black surface under fixed downwelling light."""
    return (AIR_CAPACITY * ventilation / (1000 * width_km)
            + 4 * STEFAN_BOLTZMANN * (ground_C + 273.15)**3)


def ideal_store(demand, supply, hours):
    """Minimum kWh/m² for a repeated year. Allow curtailment and lossless charging."""
    deficit = (np.asarray(demand, dtype=float) - supply) * hours / 1000
    if deficit.sum() > 1e-9:
        return None  # no finite repeating store can cover a net annual deficit
    # Worst cumulative shortfall over all intervals, including those crossing New Year.
    sums = np.cumsum(np.r_[0., deficit, deficit])
    # Include the empty interval when supply always exceeds demand.
    return max(float(sums[i:i+1+len(deficit)].max() - sums[i]) for i in range(len(deficit)))


def heat_fluxes(settings):
    fluxes = {}
    for name in ('nearside_towns', 'summit_metropolis', 'elevated_districts'):
        src = settings[name]['per_billion']
        fluxes[name] = dict(people_km2=src['people_per_km2_of_town'][0],
                            heat_W_m2=[src['heat_over_town_w_m2'][b][0] for b in BANDS])
    return fluxes


def storage(half_cycle_h):
    # A quarter of the plan in each material, all 20 cm participating over 10 K.
    heat = {k: rho * cp * 0.2 * 10 / 3.6e6 for k, (rho, cp) in MATERIALS.items()}
    district = 0.25 * sum(heat.values())
    return dict(per_material_m2_kWh=heat, per_district_m2_kWh=district,
                over_half_cycle_W_m2=district * 1000 / half_cycle_h)


def requirements(t, threshold, slope, hours, available):
    """Required heat with constant forcing for a mean, or controlled heat for a floor."""
    cycles = t.reshape(12, 10).mean(axis=1)
    power = np.maximum(threshold - t, 0) * slope
    constant = max(0., threshold - cycles.min()) * slope
    return dict(loss_W_m2_K=slope, cycle_target_W_m2=constant,
                coldest_interval_at_cycle_target_C=t.min() + constant / slope,
                floor_peak_W_m2=power.max(), floor_mean_W_m2=power.mean(),
                floor_intervals_short=int(np.sum(power > available)),
                floor_storage_kWh_m2=ideal_store(power, available, hours),
                available_W_m2=available)


def evaluate(case, threshold, hours, fluxes):
    air = np.array(case['air_C'])
    ground = case['surface_mean_C']
    sun = np.array(case['absorbed_sun_W_m2'])
    night = np.array(case['night'], dtype=bool)
    # First-order radiative change at unchanged incoming sunlight. No credit in the city tests.
    dark = sun / (1 - .20) * (.20 - .10) * .5
    garden = -sun / (1 - .20) * .05 - .5 * LATENT_J_KG / 86400
    cycles = air.reshape(12, 10).mean(1)
    city = fluxes['summit_metropolis']['heat_W_m2'][1]
    power_GW = city * CITY_KM**2 / 1000
    gap = threshold - cycles.min()
    # A null loss limit means the baseline already meets the cycle criterion.
    limit_city = city * SHARE / gap if gap > 0 else None
    limit_focus = limit_city * (CITY_KM / TARGET_KM)**2 if gap > 0 else None
    result = dict(coolest_cycle_C=cycles.min(), coldest_interval_C=air.min(),
                  coldest_night_interval_C=air[night].min(), night_mean_C=air[night].mean(),
                  annual_air_C=air.mean(), annual_absorbed_sun_W_m2=sun.mean(),
                  unchanged_W_m2=0, managed_garden_change_W_m2=garden.mean(),
                  darker_paving_change_W_m2=dark.mean(), dark_gain_min_cycle_W_m2=dark.reshape(12,10).mean(1).min(),
                  city_heat_GW=power_GW, loss_limit_whole_city_W_m2_K=limit_city,
                  loss_limit_target_W_m2_K=limit_focus)
    tests = {}
    for name, width, source in [('town', 10, 'nearside_towns'), ('towers', 10, 'elevated_districts'),
                                ('city', CITY_KM, 'summit_metropolis'), ('focus', TARGET_KM, 'summit_metropolis')]:
        # The focus redirects the same heat. Never add it to a preheated city.
        area_ratio = (CITY_KM / width)**2 if name == 'focus' else 1.
        available = fluxes[source]['heat_W_m2'][1] * SHARE * area_ratio
        tests[name] = {}
        for v in VENTILATION:
            slope = loss(width, v, ground)
            budget = requirements(air, threshold, slope, hours, available)
            budget['cycle_target_GW'] = budget['cycle_target_W_m2'] * width**2 / 1000
            budget['floor_peak_GW'] = budget['floor_peak_W_m2'] * width**2 / 1000
            budget['floor_mean_GW'] = budget['floor_mean_W_m2'] * width**2 / 1000
            store = budget['floor_storage_kWh_m2']
            budget['floor_storage_TWh'] = None if store is None else store * width**2 / 1000
            tests[name][str(v)] = budget
    target = tests['focus']['500']
    rad = loss(TARGET_KM, 0, ground)
    limit = (limit_focus - rad) * TARGET_KM * 1000 / AIR_CAPACITY if gap > 0 else None
    heat_share = {name: target[name + '_GW'] / power_GW
                  for name in ('cycle_target', 'floor_peak', 'floor_mean')}
    return {**result, 'width_and_ventilation': tests, 'focus_city_heat_share_at_500': heat_share,
            'focus_max_ventilation_cycle_m2_s': limit}


def rounded(value):
    if isinstance(value, dict):
        return {key: rounded(item) for key, item in value.items()}
    if isinstance(value, (float, np.floating)):
        return float(format(value, '.10g'))
    return value


def calculate():
    weather = read(WEATHER)
    fluxes = heat_fluxes(read(HOMES)['settings'])
    cases = {label: evaluate(case, weather['threshold_C'], weather['interval_h'], fluxes)
             for label, case in weather['cases'].items()}
    return rounded(dict(
        schema='terluna.research.settlement-heat/1',
        producer=dict(file='research/studies/settlement_heat/run.py',
                      sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      inputs={p.name: val[1] for p, val in INPUTS.items()},
                      stefan_boltzmann_W_m2_K4=STEFAN_BOLTZMANN),
        evidence='Conditional outdoor heat requirements at a coarse reference coast. No simulated city climate.',
        reading_rule='Power per plan area. Compare alternatives separately. Null storage means annual deficit. '
                     'Cycle target uses the coolest complete cycle. Floor uses every 71.5-hour mean.',
        parameters=dict(bands=BANDS, useful_fraction=SHARE, city_km=CITY_KM, focus_km=TARGET_KM,
                        ventilation_m2_s=VENTILATION, air_J_m3_K=AIR_CAPACITY, threshold_C=weather['threshold_C'],
                        latent_J_kg=LATENT_J_KG, bulk_material_density_kg_m3_and_cp_J_kg_K=MATERIALS),
        people=fluxes, pavement=storage(weather['interval_h']*5), weather=cases))


if __name__ == '__main__':
    (HERE / 'results.json').write_text(json.dumps(calculate(), indent=2, allow_nan=False) + '\n')
