"""Light and humidity along short routes through archived, simultaneous atmospheric fields."""
from __future__ import annotations

import numpy as np

from shared.constants import JULIAN_DAY, MOON_GM, MOON_RADIUS, SYNODIC_MONTH_DAYS
from atmosphere.radiative_convective.thermodynamics import R_VAPOUR, TRIPLE_POINT_K, saturation_pressure
from climate.gcm.site_winds import layer_heights
from climate.gcm.zonal_winds import ground_heights

OMEGA = 2 * np.pi / (SYNODIC_MONTH_DAYS * JULIAN_DAY)
U, V, TEMP, VAPOUR, PRESSURE, CLOUD, GROUND = range(7)


def saturated(kelvin):
    """Interpolate the atmosphere model's liquid branch to avoid millions of scalar calls.

    Colder samples are excluded from the liquid-active trials before use.
    """
    return np.interp(kelvin, _TEMPS, _PA)


_TEMPS = np.linspace(TRIPLE_POINT_K, 350., 4001)
_PA = np.array([saturation_pressure(t) for t in _TEMPS])


def clock(czen, longitude, seconds):
    """Phase of the first longitudinal harmonic, from the solar field of each record."""
    phase = np.unwrap(np.angle(czen.mean(axis=1) @ np.exp(1j * np.deg2rad(longitude))))
    error = float(np.max(np.abs(np.rad2deg(np.diff(phase) + OMEGA * seconds))))
    if error > .01:
        raise ValueError('solar phase and physical interval disagree')
    return phase, error


def weather(path, wind, cfg):
    """One year of pressure-level output interpolated to three geometric heights."""
    from netCDF4 import Dataset

    with Dataset(path) as d:
        def read(name):
            a = d[name][:]
            if np.ma.is_masked(a) or not np.isfinite(a).all():
                raise ValueError(f'incomplete field {name}')
            return np.asarray(a, dtype=float)

        seconds = wind['sun']['output_interval_s']
        lat, lon = read('lat'), read('lon')
        steps = read('time')
        dt = wind['configuration']['model']['timestep_min'] * 60
        if not (len(steps) == 120 and np.all(np.diff(steps) * dt == seconds)
                and np.all(np.diff(lat) < 0) and np.allclose(lon, np.arange(len(lon))*360/len(lon))):
            raise ValueError('unexpected output grid')
        phases, error = clock(read('czen'), lon, seconds)
        sigma = read('lev')[::-1]
        gas = wind['air_gas_constant_j_kg_k']
        ps = read('ps').ravel() * 100
        psl = read('psl').ravel()  # archive in Pa despite hPa label, as in zonal_winds
        if not 0.9 < np.median(psl / ps) < 1.2:
            raise ValueError('pressure scale')

        def columns(name):
            return np.moveaxis(read(name)[:, ::-1], 1, -1).reshape(-1, sigma.size)

        t, q = columns('ta'), columns('hus')
        ground = ground_heights(ps, psl, t[:, 0], q[:, 0], gas)
        above, _ = layer_heights(sigma, ps, t, q, gas, MOON_GM, MOON_RADIUS)
        z = above + ground[:, None]
        eps = gas / R_VAPOUR
        p = ps[:, None] * sigma
        e = p * q / (eps + (1 - eps) * q)
        fields = [columns('ua'), columns('va'), t, e, p, columns('cl')]
        levels = []
        idx = np.arange(len(z))
        for km in cfg['heights_km']:
            target = 1000 * km
            below = np.clip((z <= target).sum(axis=1) - 1, 0, len(sigma) - 2)
            z0, z1 = z[idx, below], z[idx, below+1]
            w = np.clip((target-z0)/(z1-z0), 0., 1.)
            row = [(1-w)*a[idx, below] + w*a[idx, below+1] for a in fields]
            levels.append(np.stack([*row, ground], axis=-1).reshape(len(steps), len(lat), len(lon), -1))
    grid = np.stack(levels)
    if grid[..., CLOUD].min() < -1e-5 or grid[..., CLOUD].max() > 1+1e-5:
        raise ValueError('cloud fraction')
    return dict(grid=grid, lat=lat, lon=lon, phases=phases, seconds=seconds, phase_error_deg=error)


def sky(w, cfg):
    """Area-time occupancy, not the weather experienced by an individual cell."""
    lat = np.deg2rad(w['lat'])[None, :, None]
    hour = (np.deg2rad(w['lon'])[None, None, :] - w['phases'][:, None, None] + np.pi) % (2*np.pi) - np.pi
    bright = np.abs(hour) < np.pi/2
    rows = []
    for km, grid in zip(cfg['heights_km'], w['grid'], strict=True):
        t = grid[..., TEMP]
        valid = grid[..., GROUND] + cfg['clearance_m'] < 1000*km
        warm = t >= TRIPLE_POINT_K
        rh = grid[..., VAPOUR] / saturated(t)
        rate = grid[..., U] + OMEGA * (MOON_RADIUS + 1000*km) * np.cos(lat)
        for name, mask in [('low', np.abs(lat) <= np.deg2rad(30)),
                           ('high', (np.abs(lat) >= np.deg2rad(55)) & (np.abs(lat) <= np.deg2rad(75)))]:
            weight = np.cos(lat)*valid*mask
            afternoon = weight * (hour >= np.deg2rad(60)) * (hour <= np.deg2rad(120))
            day = weight * bright

            def mean(x, weights=weight):
                return np.sum(x*weights) / weights.sum()

            def active(x):
                return mean(warm * bright * x)

            rows.append(dict(height_km=km, band=name, daylight=mean(bright),
                             warm_daylight=active(1.), cloud_active=active(grid[..., CLOUD]),
                             rh_active=[active(rh >= level) for level in cfg['activation_rh']],
                             rh_day=mean(np.minimum(1., rh), day*warm),
                             reversed_near_sunset=mean(rate < 0, afternoon)))
    # Compare both levels at the same places and times. Require clearance at the lower level.
    high = (np.abs(lat) >= np.deg2rad(55)) & (np.abs(lat) <= np.deg2rad(75))
    near = (hour >= np.deg2rad(60)) & (hour <= np.deg2rad(120))
    clear = w['grid'][0, ..., GROUND] + cfg['clearance_m'] < 1000*cfg['heights_km'][0]
    weights = np.cos(lat)*high*near*clear
    rates = [level[..., U]+OMEGA*(MOON_RADIUS+1000*km)*np.cos(lat)
             for level, km in zip(w['grid'][:2], cfg['heights_km'][:2], strict=True)]
    return dict(occupancy=rows, high_evening_back_below_forward_above=
                np.sum((rates[0] < 0) * (rates[1] > 0) * weights)/weights.sum())


def sample(w, record, altitude_index, lat, lon):
    """Bilinear interpolation on the non-uniform latitude grid, cyclic in longitude."""
    y = np.interp(lat, w['lat'][::-1], np.arange(len(w['lat']))[::-1])
    x = (lon % 360) * len(w['lon']) / 360
    j, i = np.minimum(y.astype(int), len(w['lat'])-2), x.astype(int)
    i0, i1 = i % len(w['lon']), (i+1) % len(w['lon'])
    fx, fy = (x-i)[:, None], (y-j)[:, None]
    t0, h0 = int(record), np.floor(altitude_index).astype(int)
    h0 = np.minimum(h0, len(w['grid'])-2)
    ft, fh = record - t0, (altitude_index - h0)[:, None]

    def field(h, t):
        g = w['grid'][:, t]
        a = (1-fx)*g[h, j, i0] + fx*g[h, j, i1]
        b = (1-fx)*g[h, j+1, i0] + fx*g[h, j+1, i1]
        return (1-fy)*a + fy*b

    def pair(t):
        return (1-fh)*field(h0, t) + fh*field(h0+1, t)

    return (1-ft)*pair(t0) + ft*pair(t0+1)


def itinerary(hour, targets, cfg, flight):
    """Round trips start and finish at 10 km. No instantaneous jumps."""
    base = cfg['start_km']
    up, down = (flight[k] / (3600 * base) for k in ('up_s', 'down_s'))
    height = np.where(targets > base, 1., -1.)
    going = np.where(height > 0, up, down)
    returning = np.where(height > 0, down, up)
    room = np.minimum(hour / going, (cfg['duration_h']-hour) / returning)
    return base + height*np.minimum(np.abs(targets-base), room)


def tracks(w, cfg, flight, speed, record):
    """Paired launches with a common location and clock. Midpoint stepping in ground coordinates."""
    lat0, ha = np.meshgrid(cfg['latitudes_deg'], cfg['hours_deg'], indexing='ij')
    names = ['drift', 'east', 'west', 'lower', 'higher']
    base = cfg['start_km']
    lo, middle, hi = cfg['heights_km']
    assert middle == base
    targets = np.repeat([base, base, base, lo, hi], ha.size)
    slip = np.repeat([0., speed, -speed, 0., 0.], ha.size)
    lat = np.tile(lat0.ravel(), len(names)).astype(float)
    lon = np.tile(ha.ravel(), len(names)) + np.rad2deg(w['phases'][record])
    dt = cfg['step_hours']
    n = round(cfg['duration_h'] / dt)
    assert n*dt == cfg['duration_h']
    ok = np.ones(len(lat), dtype=bool)
    history = []

    def evaluate(h, la, ln):
        km = itinerary(h, targets, cfg, flight)
        z = np.interp(km, cfg['heights_km'], np.arange(3))
        tile = sample(w, record + h*3600/w['seconds'], z, la, ln)
        ok[:] &= (np.abs(la) <= w['lat'][0]) & (tile[:, GROUND] + cfg['clearance_m'] < km*1000)
        factor = np.rad2deg(3600 / (MOON_RADIUS + km*1000))
        return tile[:, V]*factor, (tile[:, U]+slip)*factor/np.cos(np.deg2rad(la)), tile

    for step in range(n):
        h = dt * step
        dy, dx, _ = evaluate(h, lat, lon)
        my, mx = lat + dy*dt/2, lon + dx*dt/2
        dy, dx, tile = evaluate(h+dt/2, my, mx)
        hour = mx - np.rad2deg(w['phases'][record]-OMEGA*(h+dt/2)*3600)
        beam = np.maximum(0., np.cos(np.deg2rad(my))*np.cos(np.deg2rad(hour)))
        history.append(np.column_stack((hour, beam, tile[:, TEMP:PRESSURE+1], my)))
        lat += dt * dy
        lon += dt * dx
    evaluate(cfg['duration_h'], lat, lon)
    final_hour = lon - np.rad2deg(w['phases'][record]-OMEGA*cfg['duration_h']*3600)
    return dict(names=names, final_hour=final_hour.reshape(len(names), -1), start_lat=lat0.ravel(), start_hour=ha.ravel(),
                ok=ok.reshape(len(names), -1), history=np.array(history).reshape(n, len(names), -1, 6))
