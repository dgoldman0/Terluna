"""Independently recover lake heat exchange from the ocean and atmosphere on GEEKOM."""
import argparse
from pathlib import Path

import numpy as np

from continue_pair import HERE, PAIR, inputs
from experiment import AGENTS, check, field, masks, read


def exchange(folder, year, lake, record):
    """Compute heat from the ocean two ways, without using the ice flux outputs."""
    name = folder.name
    tag = f'{year:05d}'
    data = np.memmap(check(folder/f'series.{tag}', record['series']), mode='r', dtype='>f8')
    sea = data.reshape(-1, 32, 64)
    means = sea[17:].reshape(120, 28, 32, 64)
    # All eleven cells have equal area. Lateral heat transfer is internal to the lake.
    storage = (sea[-17, lake]-sea[0, lake]).mean()/(1800*17160)
    from_storage = -storage + means[:, 6, lake].mean()
    from_boundary = -(means[:, 0, lake]+means[:, 7, lake]).mean()
    # The ocean records its freezing adjustment at the end of a step. The ice
    # code receives its negative on the following step. Shift the two endpoints.
    start = check(folder/f'MOST_REST.{year-1:05d}', record['start']).read_bytes()
    end = check(folder/f'MOST_REST.{tag}', record['end']).read_bytes()
    correction = (field(end, 'yiflux')[lake]-field(start, 'yiflux')[lake]).mean()/17160
    root = folder.parent.parent
    atm = read(folder/f'year.{tag}.json')
    with np.load(check(root/f'reduced/{name}.{tag}.npz', atm['reduction'])) as avg:
        upward = -sum(avg['m_'+key][lake].mean() for key in ('sfc_sw', 'sfc_lw', 'sensible', 'latent'))
    return np.array([from_storage+correction, from_boundary+correction, upward])


def verify(dest):
    meta = inputs()
    sources = read(dest/'paired_sources.json')
    assert sources['run'] == HERE.name
    with np.load(check(HERE/'map.npz', meta['producer']['map.npz'])) as grid:
        lake, _ = masks(grid['basin'])
    assert lake.sum() == 11 and lake[0].sum() == 11
    errors = []
    with np.load(check(dest/'paired_fields.npz', sources['sha256'])) as data:
        for name in PAIR:
            for row in sources['cases'][name]:
                year = row['year']
                root = AGENTS/meta['run'] if year == 80 else HERE
                got = exchange(root/'runs'/name, year, lake, row)
                water = data[f'{name}_{year}_ice_water'].mean()
                air = -data[f'{name}_{year}_ice_air'].mean()
                errors.append(np.abs(got-[water, water, air]))
    maximum = np.max(errors, axis=0)
    print('Annual records', len(errors), 'maximum errors in W/m2, storage, boundary, air', maximum)
    assert np.all(maximum < [1.e-4, 1.e-5, 1.e-4])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    args = parser.parse_args()
    if not __debug__ or Path.cwd() != HERE:
        raise RuntimeError('Check in the paired archive, with assertions enabled')
    verify(args.dest)
