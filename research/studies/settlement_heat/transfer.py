"""Heat anomalies on a saved weather sequence. Run the numerical experiment on GEEKOM."""
from bisect import bisect_right
from dataclasses import asdict, dataclass
import hashlib
import json
from math import exp
from pathlib import Path

import numpy as np

from shared.constants import MOON_SURFACE_GRAVITY as G, STEFAN_BOLTZMANN as SB

HERE = Path(__file__).resolve().parent
PINS = {
    'results.json': 'e4bb7bd515a247fb92c30bdbd98c6dda1ff82ce2b741bbd8292166d60f946784',
    'profiles.json': 'a476297e279f3811a57934feaa20410c5280eb21d25c54a0e1bd5ed7405dbd48',
}
# The atmosphere run's gas constant and exponent. Reservoirs follow the
# lab's land model and Terluna's storm-water calculation (see transfer.md).
R, KAPPA = 288.37672091990595, .286
WATER_C, WATER_EMISSIVITY = 4.186e6, .97
SOIL_C, SOIL_K, TOP = 2.4e6, 1.8, .2
WATER_CP, AIR_CP = 4186., 1005.7
HOUR = 3600.


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs():
    def load(name, expected):
        path = HERE / name
        if digest(path) != expected:
            raise ValueError('Changed heat study input: ' + name)
        return path
    budget = json.loads(load('results.json', PINS['results.json']).read_text())
    manifest = json.loads(load('profiles.json', PINS['profiles.json']).read_text())
    load('profiles.py', manifest['producer']['sha256'])
    if manifest['producer']['weather'] != budget['producer']['inputs']['weather.json']:
        raise ValueError('Profile and heat budget weather records differ')
    weather = json.loads(load('weather.json', manifest['producer']['weather']).read_text())
    with np.load(load('profiles.npz', manifest['sha256'])) as raw:
        profiles = dict(raw)
    return budget, weather, profiles


@dataclass(frozen=True)
class Trial:
    route: str
    supply_fraction: float = 1.
    daylight_only: bool = False
    lake_m: float = 5.
    lake_fraction: float = .25
    ground_W_m2_K: float = 10.
    subsoil_m: float = .8
    water_mm_s: float = 3.
    local_condensation: float = 0.
    cap_m: float | None = None  # zero keeps only the layer below the first level
    wind_factor: float = 1.
    store_swing_K: float = 0.  # separate closed tank, ideal delivery back to air

    def __post_init__(self):
        if self.route not in ('air', 'ground', 'lake') or not 0 < self.lake_fraction < 1:
            raise ValueError('Invalid receiver or area')
        if not 0 <= self.local_condensation <= 1 or min(self.lake_m, self.subsoil_m, self.wind_factor) <= 0:
            raise ValueError('Invalid condensation fraction, thickness or wind')


@dataclass
class Column:
    """Piecewise linear air storage and export as functions of surface warming."""
    energy: list
    temperature: list
    export: list
    capacity: list
    conductance: list
    heights: list

    def read(self, energy):
        if energy < 0:
            raise ValueError('Only nonnegative anomalies are defined')
        if energy == 0:
            return 0., 0., 0.
        k = bisect_right(self.energy, energy) - 1
        dx = (energy - self.energy[k]) / self.capacity[k]
        return self.temperature[k] + dx, self.export[k] + dx * self.conductance[k], self.heights[k]


def column(z, speed, barrier, capacity, width, cap=None, slices=20):
    """Integrate from 0 to the top of the profile, using midpoint strips aloft.

    Each strip contributes C dz max(x - barrier, 0) J/m². The layer below
    the first reported level takes the entire increment x.
    """
    top = z[-1] if cap is None else max(z[0], min(cap, z[-1]))
    edges = np.linspace(z[:-1], z[1:], slices, endpoint=False).T.ravel()
    edges = np.r_[edges[edges < top], top]
    mid = (edges[1:] + edges[:-1]) / 2
    dz = np.r_[z[0], np.diff(edges)]
    b = np.r_[0., np.interp(mid, z, barrier)]
    u = np.r_[speed[0], np.interp(mid, z, speed[1:])]
    c = np.cumsum(dz * capacity)
    k = np.cumsum(dz * capacity * u / width)
    return Column(np.r_[0., np.cumsum(c[:-1] * np.diff(b))].tolist(), b.tolist(),
                  np.r_[0., np.cumsum(k[:-1] * np.diff(b))].tolist(), c.tolist(),
                  k.tolist(), edges.tolist())


def atmosphere(p):
    t = p['ta']
    sigma = p['sigma']
    tv = t * (1 + .61 * p['hus'])
    z = np.cumsum(R / G * .5 * (tv + np.c_[tv[:, 0], tv[:, :-1]])
                  * -np.diff(np.log(np.r_[1., sigma])), axis=1)
    theta = tv * sigma**-KAPPA
    barrier = np.maximum.accumulate(theta - theta[:, :1], axis=1)
    v = np.hypot(p['ua'], p['va'])
    v10 = np.hypot(p['u10'], p['v10'])
    speed = np.c_[.5 * (v10 + v[:, 0]), v]
    return z, speed, barrier


def qsat(t, ps):
    """Specific humidity above liquid water, following the lab's year reduction."""
    e = 610.78 * exp(17.2693882 * (t - 273.16) / (t - 35.86))
    eps = R / 461.51
    return eps * e / (ps - (1 - eps) * e)


def forcing(row, p):
    sw = np.asarray(row['absorbed_sun_W_m2']) * .93 / .80
    lw = p['net_lw'] + SB * p['surface']**4
    return np.column_stack([np.asarray(row['air_C']) + 273.15, p['surface'], sw,
                            lw, p['ps'], p['hus'][:, 0], row['night']]).tolist()


def delivery(night, trial, supply, hours):
    """Power delivered per district m² in a periodic year. The tank is
    separate from the exposed lake. Fill by day and empty the following night.
    """
    power = np.full(len(night), supply * trial.supply_fraction, dtype=float)
    if trial.daylight_only:
        power[night] = 0.
    if trial.store_swing_K:
        if trial.route != 'air' or trial.daylight_only:
            raise ValueError('The store shifts a continuous supply to air outlets')
        stored = WATER_C * trial.lake_m * trial.lake_fraction * trial.store_swing_K
        for dark in (False, True):
            starts = np.flatnonzero((night == dark) & (np.roll(night, 1) != dark))
            if not len(starts):
                raise ValueError('No alternating light and dark periods')
            for start in starts:
                n = 1
                while night[(start + n) % len(night)] == dark:
                    n += 1
                power[np.arange(start, start + n) % len(night)] += (
                    (1 if dark else -1) * stored / (hours * HOUR * n))
        if min(power) < 0 or not np.isclose(power.mean(), supply * trial.supply_fraction):
            raise ValueError('Insufficient heat to cycle tank')
    return power.tolist()


def integrate(weather, columns, trial, capacity, latent, supply, hours, steps):
    """Pair the heated lake with a free-running control. Ground and air track anomalies.

    Air energy per plan area is carried across changes in the sounding.
    Heat added to the reservoirs is divided by their respective area fractions.
    """
    dt = hours * HOUR / steps
    f = trial.lake_fraction
    land = 1. - f
    cg, cb, cw = SOIL_C * TOP, SOIL_C * trial.subsoil_m, WATER_C * trial.lake_m
    kg = SOIL_K / (.5 * (TOP + trial.subsoil_m))
    hw = capacity * trial.water_mm_s / 1000
    mass = hw / AIR_CP
    eps = WATER_EMISSIVITY
    air = ground = below = 0.
    control = water = sum(r[0] for r in weather) / len(weather)
    night_flags = np.asarray([w[-1] for w in weather], bool)
    schedule = delivery(night_flags, trial, supply, hours)

    def stored():
        return air + land * (cg * ground + cb * below) + f * cw * (water - control)

    for year in range(10):
        start = (air / capacity / 300, ground, below, water, control)
        initial = stored()
        stats = []
        dusk, half_time = None, np.nan
        dark_steps = 0
        for (ambient, soil, sw, lw, ps, qa, night), col, power in zip(weather, columns, schedule, strict=True):
            if not night:
                dusk = None
            elif dusk is None:
                dusk, dark_steps, half_time = stored(), 0, np.nan
            qa_in = power if trial.route == 'air' else 0.
            qg = power / land if trial.route == 'ground' else 0.
            qw = power / f if trial.route == 'lake' else 0.
            xsum = flow = rad = vapour = makeup = lake_air = land_air = hsum = esum = 0.
            peak_g = peak_w = -1e6
            min_w = 1e6
            for _ in range(steps):
                x, out, h = col.read(air)
                hg = trial.ground_W_m2_K * (ground - x)
                through = kg * (ground - below)
                rg = SB * ((soil + ground)**4 - soil**4)
                # Balance both water bodies with the same sunlight, sky,
                # vapour and background wind. Supply make-up at control T.
                dw = water - control
                sensible = hw * (dw - x)
                rw = eps * SB * (water**4 - control**4)
                q0 = qsat(control, ps)
                dm = mass * (qsat(water, ps) - q0)
                le = latent * dm
                heat_inflow = WATER_CP * max(0., mass * (q0 - qa) + dm) * dw
                net0 = (sw + eps * (lw - SB * control**4) - hw * (control - ambient)
                        - latent * mass * (q0 - qa))
                xsum += x
                hsum += h
                esum += air
                flow += out
                rad += land * rg + f * rw
                vapour += f * le
                makeup += f * heat_inflow
                lake_air += f * sensible
                land_air += land * hg
                peak_g = max(peak_g, soil + ground)
                peak_w, min_w = max(peak_w, water), min(min_w, control)
                air += dt * (qa_in + land * hg + f * (sensible + trial.local_condensation * le) - out)
                ground += dt / cg * (qg - hg - through - rg)
                below += dt / cb * through
                control += dt / cw * net0
                water += dt / cw * (net0 + qw - sensible - rw - le - heat_inflow)
                if trial.daylight_only and night:
                    dark_steps += 1
                    if np.isnan(half_time) and stored() <= .5 * dusk:
                        half_time = dark_steps * dt / HOUR
                if air < 0. or control < 273.15 or water > 373.15:
                    raise ValueError((trial, air, control, water))
            stats.append([power, xsum / steps, flow / steps, rad / steps, vapour / steps,
                          makeup / steps, lake_air / steps, land_air / steps, hsum / steps,
                          esum / steps, peak_g - 273.15, peak_w - 273.15, min_w - 273.15,
                          stored(), f * cw * (water - control), land * (cg * ground + cb * below),
                          half_time if night else np.nan])
        end = (air / capacity / 300, ground, below, water, control)
        drift = max(abs(a - b) for a, b in zip(start, end))
        if drift < 1e-6:
            return np.array(stats).T, (stored() - initial) / (len(stats) * hours * HOUR), year + 1
    raise ValueError('Repeated year failed to close')


def summarize(row, trial, stats, drift, years, latent, capacity):
    (power, x, flow, rad, le, makeup, lake_air, land_air, h, e, tg, tw, t0,
     stored, in_lake, in_ground, half_time) = stats
    t = np.asarray(row['air_C']) + x
    night = np.asarray(row['night'], bool)
    # Only compare nights with exactly five dark intervals and five light
    # intervals before them. Allow the year boundary on the repeated sequence.
    dawns = [j for j in range(len(t)) if
             np.array_equal(night.take(np.arange(j-10, j+1), mode='wrap'),
                            [1] + [0]*5 + [1]*5) and not night[(j+1) % len(t)]]
    dusk = np.asarray(dawns) - 5
    # Exclude nights that start in the previous repetition for the stopwatch.
    times = half_time[[j for j in dawns if j >= 4]]
    half = np.median(np.where(np.isfinite(times), times, np.inf))
    residence = e / flow / HOUR
    returned = le * trial.local_condensation
    heating = land_air + lake_air + returned + (power if trial.route == 'air' else 0.)
    positive = heating > 0
    turnover = (h[positive]**2 * (t[positive]+273.15)*capacity/(G*heating[positive]))**(1/3) / HOUR
    balance = np.mean(power - flow - rad - le + returned - makeup) - drift
    if abs(balance) > 1e-7:
        raise ValueError(('budget failed', balance))
    return dict(coolest_cycle_C=t.reshape(12, 10).mean(1).min(), coldest_interval_C=t.min(),
                hottest_interval_C=t.max(), intervals_below_18_C=int(np.sum(t < 18.)),
                mean_rise_K=x.mean(), night_rise_K=x[night].mean(),
                last_dark_interval_rise_K=x[dawns].mean(),
                first_dark_interval_rise_K=x[dusk+1].mean(),
                dusk_storage_MJ_m2=stored[dusk].mean() / 1e6,
                dusk_lake_MJ_m2=in_lake[dusk].mean() / 1e6,
                dusk_ground_MJ_m2=in_ground[dusk].mean() / 1e6,
                dawn_storage_MJ_m2=stored[dawns].mean() / 1e6,
                median_half_time_h=half if np.isfinite(half) else None,
                complete_nights=len(dawns), peak_ground_C=tg.max(), peak_lake_C=tw.max(),
                min_control_lake_C=t0.min(), additional_evaporation_mm_24h=le.mean()*86400/latent/trial.lake_fraction,
                export_W_m2=flow.mean(), supply_W_m2=power.mean(), radiation_W_m2=rad.mean(),
                peak_delivery_W_m2=power.max(),
                evaporation_W_m2=le.mean(), local_return_W_m2=returned.mean(), makeup_W_m2=makeup.mean(),
                lake_to_air_W_m2=lake_air.mean(), ground_to_air_W_m2=land_air.mean(),
                night_surface_to_air_W_m2=(land_air + lake_air)[night].mean(),
                median_reach_m=np.median(h), median_air_residence_h=np.median(residence),
                median_turnover_h=np.median(turnover), heating_intervals=int(positive.sum()),
                turnovers_ge_one=int(np.sum(residence[positive] >= turnover)),
                turnovers_ge_three=int(np.sum(residence[positive] >= 3*turnover)),
                storage_W_m2=drift, error_W_m2=balance, years_to_repeat=years)


def experiments():
    tests = {}
    for route in ('air', 'ground', 'lake'):
        tests[route] = Trial(route)
        tests[route + '_day'] = Trial(route, daylight_only=True)
        tests[route + '_tenth'] = Trial(route, supply_fraction=.1)
        tests[route + '_shallow'] = Trial(route, cap_m=0.)
    for cap in (350, 400, 425, 450, 475, 500, 1000):
        tests[f'air_{cap}m'] = Trial('air', cap_m=float(cap))
    tests.update(air_store=Trial('air', lake_m=20., store_swing_K=10.),
                 air_deep_lake=Trial('air', lake_m=20.),
                 air_half_wind=Trial('air', wind_factor=.5), air_double_wind=Trial('air', wind_factor=2.),
                 ground_thin_day=Trial('ground', daylight_only=True, subsoil_m=.4),
                 ground_slow=Trial('ground', ground_W_m2_K=5.), ground_fast=Trial('ground', ground_W_m2_K=20.),
                 lake_slow=Trial('lake', water_mm_s=1.5), lake_fast=Trial('lake', water_mm_s=6.),
                 lake_deep=Trial('lake', lake_m=20.), lake_deep_day=Trial('lake', lake_m=20., daylight_only=True),
                 lake_condense=Trial('lake', local_condensation=1.),
                 lake_wide=Trial('lake', lake_fraction=.5))
    return tests


def run_case(budget, weather, profiles, key, tests):
    row = weather['cases'][key]
    p = {k.removeprefix(key+'_'): v for k, v in profiles.items() if k.startswith(key+'_')}
    z, speed, barrier = atmosphere(p)
    params = budget['parameters']
    capacity, latent = params['air_J_m3_K'], params['latent_J_kg']
    width = params['focus_km'] * 1000
    supply = budget['weather'][key]['width_and_ventilation']['focus']['500']['available_W_m2']
    hours = weather['interval_h']
    forcing_year = forcing(row, p)
    cache = {}

    def columns(trial, slices=20):
        config = trial.cap_m, trial.wind_factor, slices
        if config not in cache:
            cache[config] = [column(a, b * trial.wind_factor, c, capacity, width, trial.cap_m, slices)
                             for a, b, c in zip(z, speed, barrier)]
        return cache[config]

    def solve(trial, steps=286, slices=20):
        series, drift, years = integrate(forcing_year, columns(trial, slices), trial,
                                         capacity, latent, supply, hours, steps)
        return summarize(row, trial, series, drift, years, latent, capacity)

    control = Trial('air', supply_fraction=0.)
    unheated, _, _ = integrate(forcing_year, columns(control), control, capacity, latent, supply, hours, 286)
    np.testing.assert_array_equal(unheated[:10], 0.)
    rows, checks = {}, {}
    for name, trial in tests.items():
        rows[name] = r = solve(trial)
        if name in ('air', 'ground', 'lake', 'lake_day', 'ground_day', 'air_day', 'air_400m', 'air_store'):
            fine = solve(trial, steps=572, slices=40)
            checks[name] = {k: abs(r[k] - fine[k]) for k in
                            ('coolest_cycle_C', 'coldest_interval_C', 'last_dark_interval_rise_K', 'export_W_m2')}
            if trial.daylight_only:
                checks[name]['median_half_time_h'] = abs(r['median_half_time_h'] - fine['median_half_time_h'])
        print(key, name, *(round(r[k], 4) for k in
              ('coolest_cycle_C', 'coldest_interval_C', 'night_rise_K', 'last_dark_interval_rise_K',
               'export_W_m2', 'peak_lake_C', 'peak_ground_C')), flush=True)
    return dict(site=dict(median_wind10_m_s=np.median(np.hypot(p['u10'], p['v10'])),
                          median_wind_first_m_s=np.median(speed[:, 1]), median_first_m=np.median(z[:, 0]),
                          median_last_m=np.median(z[:, -1]), median_barrier_second_K=np.median(barrier[:, 1])),
                max_unheated_rise_K=np.max(np.abs(unheated[1])),
                trials=rows, refinement_absolute_difference=checks)


def rounded(obj):
    if isinstance(obj, dict):
        return {k: rounded(v) for k, v in obj.items()}
    if isinstance(obj, float):
        return float(f'{obj:.9g}')
    return obj


def main():
    budget, weather, profiles = inputs()
    tests = experiments()
    out = dict(schema='terluna.research.settlement-transfer/1',
               producer=dict(file='transfer.py', sha256=digest(Path(__file__)), inputs=PINS,
                             gravity_m_s2=G, stefan_boltzmann_W_m2_K4=SB),
               evidence='Conditional district heat budgets on saved profiles. No resolved plumes or local weather.',
               reading_rule='Compare routes at the same power and footprint unless varied. Fluxes per district '
                            'area, evaporation depth per lake area. Air rises relative to output 167. The repeated '
                            'year is a storage boundary condition. See transfer.md for assumptions and limits.',
               parameters={k: asdict(v) for k, v in tests.items()},
               cases={key: rounded(run_case(budget, weather, profiles, key, tests)) for key in weather['cases']})
    (HERE / 'transfer.json').write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
