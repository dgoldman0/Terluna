"""Solar side of the three prescribed columns, normalized to the coupled run's full light."""
import argparse
import csv
from dataclasses import replace
import json
from pathlib import Path
import time

from atmosphere.radiative_convective import climate, optics, reduced_gases as gas, thermodynamics as th
from research.studies.greenhouse_gases import columns


def run(parent, dest, processes):
    sources, _ = columns.inputs()
    assert parent.name == sources['archive']
    planet = parent/'runs/natural/planet_namelist'
    sha = gas.digest(planet)
    assert sha == '486e2a39740d6a8e467fea9f30337690f4367ce6fc83af2b11d9f9bc20bf3289'
    values = [float(line.split('=')[1]) for line in planet.read_text().splitlines()
              if line.strip().startswith('GSOL0 ')]
    irradiance, = values
    dest.mkdir()
    assert gas.digest(climate.SHIELD_PRODUCT) == '0d05194e82f3e99f4d1c45e4f8ad549052b19d9c2e06a0cbefafa249d78f4886'
    for path in (Path(__file__).resolve(), climate.SHIELD_PRODUCT, gas.INVERSE):
        sources['files'][str(path.relative_to(columns.ROOT))] = gas.digest(path)
    sc = columns.SCENARIO
    cfg = replace(optics.SHORTWAVE, processes=processes)
    shield = climate.load_shield('titania_stack')
    result = dict(schema='terluna.research.annual-sunlight/1', sources=sources, processes=processes,
                  planet_sha256=sha, full_light_W_m2=irradiance, surface_albedo=sc.surface_albedo,
                  evidence='Two-stream clear-sky sunlight with background gases. CH4 and N2O affect '
                           'only the companion thermal calculation.', profiles=[])
    for offset in (*columns.OFFSETS, None):
        start = time.monotonic()
        t = sources['start_K']+offset if offset is not None else 290.
        col = sc.column(t, sc.shortwave_levels)
        values = climate.shortwave(col, sc.surface_albedo, cfg, n_mu0=sc.n_mu0, shield=shield)
        scale = irradiance/(values['incident']*4)
        assert abs(scale-1) < .001
        layers = sc.column(t, sc.longwave_levels)
        water = th.species_column(layers, 'H2O')*th.MOLAR_MASS['H2O']*1.e4/th.AVOGADRO
        row = dict(surface_K=t, offset_K=offset, water_kg_m2=float(water.sum()),
                   scale=float(scale), unscaled=values, seconds=time.monotonic()-start)
        print('Solar budget', row, flush=True)
        if offset is not None:
            result['profiles'].append(row)
        else:
            with gas.INVERSE.open() as f:
                old, = [r for r in csv.DictReader(f) if r['sweep'] == 'shields'
                        and r['scenario'] == sc.name and r['shield'] == 'titania_stack'
                        and r['humidity'] == sc.humidity and float(r['co2_ppm']) == sc.co2_ppm
                        and float(r['stratosphere_k']) == sc.stratosphere_k
                        and float(r['surface_albedo']) == sc.surface_albedo and float(r['ts_k']) == t]
            row['error_W_m2'] = abs(values['absorbed']-float(old['asr']))
            assert row['error_W_m2'] < 1.e-5
            result['control'] = row
    (dest/'sunlight.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--processes', type=int, default=6)
    args = parser.parse_args()
    if not __debug__ or not 1 <= args.processes <= 16:
        raise ValueError('Enable assertions and use 1 to 16 processes')
    run(args.archive, args.dest, args.processes)
