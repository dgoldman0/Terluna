"""Read two pairs of existing full-light weather archives. No model execution."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LAB_SHA = 'fe553e6fb74b5df17a75c64677003fde4de833e5d41605befc06a363800262cb'
LABELS = ('reference', 'ascent')


def check(path, expected):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != expected:
        raise ValueError(f'{path} has unexpected SHA-256 {digest}')


def extract(record, agents):
    check(record, LAB_SHA)
    study = json.loads(record.read_text())
    cfg = study['setup']
    basin = np.asarray(cfg['basin'])
    rows = []
    for label in LABELS:
        for year in (1, 2):
            ref = study['annual'][label + '/basin'][year - 1]
            src = ref['source']
            number = cfg['first_year'] + year - 1
            if src['case'] != 'basin' or src['year'] != number:
                raise ValueError('Wrong ocean coupling or time window')
            base = agents / study['sources']['archive'] / 'reduced' / label / 'basin'
            thermal = base / f'{number:05d}.npz'
            weather = agents / src['source'] / 'weather' / f'basin.{number:05d}.npz'
            check(thermal, src['file'])
            check(weather, src['weather'])
            with np.load(thermal) as z, np.load(weather) as w:
                np.testing.assert_array_equal(z['ts'], w['ts'])
                air = z['air'].astype(float)  # Code 167. The weather file's air is a different level.
                if air.shape != (120, 32, 64) or not np.isfinite(air).all():
                    raise ValueError('Incomplete year')
                cold = air.reshape(12, 10, 32, 64).mean(1).min(0)
                best = int(np.where(basin == 0, cold, -np.inf).argmax())
                if best != ref['peak_cells']['coolest']:
                    raise ValueError('Land maximum moved')
                np.testing.assert_allclose(cold.flat[best], ref['max_land_and_water']['coolest_K'],
                                           rtol=0, atol=1e-5)
                rows.append((label, year, src, cold, air, z['lo'], w['sun'], w['phase'],
                             w['albedo'], w['snow'], w['ts']))

    # Pick a single land cell that performs well in BOTH second years.
    score = np.minimum.reduce([r[3] for r in rows if r[1] == 2])
    i, j = map(int, np.unravel_index(np.where(basin == 0, score, -np.inf).argmax(), basin.shape))
    cases = {}
    for label, year, src, cold, air, lo, sun, phase, albedo, snow, surface in rows:
        np.testing.assert_allclose(albedo[:, i, j], 0.20, atol=1e-6, rtol=0)
        np.testing.assert_array_equal(snow[:, i, j], 0)
        night = np.cos(phase[:, j]) < 0
        cases[f'{label}_{year}'] = dict(
            weather_sha256=src['weather'], temperature_sha256=src['file'],
            atmosphere_sha256=src['air'], experiment=src['source'],
            best_land_cool_cycle_C=round(float(cold[basin == 0].max()) - 273.15, 5),
            surface_mean_C=round(float(surface[:, i, j].astype(float).mean()) - 273.15, 5),
            lowest_reported_air_C=round(float(lo[:, i, j].min()) - 273.15, 5),
            night=[int(x) for x in night],
            air_C=np.round(air[:, i, j] - 273.15, 5).tolist(),
            absorbed_sun_W_m2=np.round(sun[:, i, j].astype(float), 4).tolist())
    return dict(schema='terluna.research.settlement-weather/1',
                producer=dict(file='extract.py', sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                              archive=study['sources']['archive'], regional_record_sha256=LAB_SHA),
                evidence='Saved, adjusting oceans with currents and southern seawater. One coarse land cell.',
                reading_rule='Each row holds 120 consecutive means. Night uses the longitude of solar noon. '
                             'Coordinates use the climate grid. Reference and ascent differ in cloud water.',
                cell=[i, j], latitude_deg=cfg['latitude_deg'][i], east_deg=cfg['longitude_deg'][j],
                neighbours=[int(basin[ii, jj % 64]) for ii, jj in [(i-1,j),(i+1,j),(i,j-1),(i,j+1)]
                            if 0 <= ii < 32],
                interval_h=cfg['step_seconds'] * cfg['weather_steps'] / 3600,
                threshold_C=round(cfg['threshold_K'] - 273.15, 5), cases=cases)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--record', type=Path, default=HERE.parents[3] /
                     'world-crafting/lab/validation/open_moon_regional_warmth.json')
    cli.add_argument('--agents', type=Path, default='/media/projectspace/world-crafting-research/agents')
    args = cli.parse_args()
    result = extract(args.record, args.agents)
    (HERE / 'weather.json').write_text(json.dumps(result, indent=2) + '\n')
