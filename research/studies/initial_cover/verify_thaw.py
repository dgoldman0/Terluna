"""Check when open water first spans the lake against native ice observations."""
import argparse
from pathlib import Path

import numpy as np

from continue_pair import HERE, PAIR, inputs
from experiment import AGENTS, check, field, masks, read
from pair_fields import STEPS, ice_count


def verify(dest):
    meta = inputs()
    sources = read(dest/'paired_sources.json')
    assert sources['run'] == HERE.name
    with np.load(check(HERE/'map.npz', meta['producer']['map.npz'])) as grid:
        lake, _ = masks(grid['basin'])
    with np.load(check(dest/'paired_fields.npz', sources['sha256'])) as reduced:
        for name in PAIR:
            for row in sources['cases'][name]:
                year = row['year']
                root = AGENTS/meta['run'] if year == 80 else HERE
                directory = root/'runs'/name
                start = check(directory/f'MOST_REST.{year-1:05d}', row['start']).read_bytes()
                end = check(directory/f'MOST_REST.{year:05d}', row['end']).read_bytes()
                path = check(directory/f'MOST_ICE.{year:05d}', row['ice'])
                offset = ice_count(start)
                count, tail = divmod(offset+STEPS, 32)
                assert tail == ice_count(end)
                raw = np.memmap(path, mode='r', dtype='<i4').reshape(count, 24, 2060)
                code = np.flatnonzero(raw[0, :, 1] == 711).item()
                assert np.all(raw[:, code, 1] == 711)
                native = raw[:, code, 11:-1].view('<f4')[:, lake.ravel()]
                thickness = np.vstack((field(start, 'xiced')[lake], native, field(end, 'xiced')[lake]))
                hours = np.r_[0, (32*np.arange(1, count+1)-offset)/2, STEPS/2]
                prefix = f'{name}_{year}_'
                np.testing.assert_array_equal(thickness.min(0), reduced[prefix+'min_m'])
                np.testing.assert_array_equal(thickness.max(0), reduced[prefix+'max_m'])
                np.testing.assert_allclose(thickness.mean(1).min(), reduced[prefix+'lower_m'])
                clear = np.flatnonzero(thickness.max(1) == 0)
                if not len(clear):
                    print(name, year-60, 'ice at all observations')
                    continue
                i = clear[0]
                print(name, year-60, 'first clear hour', hours[i],
                      'previous maximum m', thickness[i-1].max() if i else None,
                      'largest cell depth thereafter m', thickness[i:].max(),
                      'peak mean thereafter m', thickness[i:].mean(1).max())


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('dest', type=Path)
    args = parser.parse_args()
    if not __debug__ or Path.cwd() != HERE:
        raise RuntimeError('Check in the paired archive, with assertions enabled')
    verify(args.dest)
