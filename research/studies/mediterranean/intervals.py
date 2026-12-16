"""Read the original GEEKOM fields, writing a compact archive to standard output."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def extract(root):
    # The pinned World-crafting reader used to produce the annual reductions.
    source = root.parent / 'clock_test/scripts'
    if digest(source / 'reduce_year.py') != '4d1d43f06007d0bbb50db54fd78ef02ddafeef06d7c74c27fca21f02a290249c':
        raise ValueError('Annual reader changed')
    sys.path.insert(0, str(source))
    import reduce_year as rr

    manifest = root / 'extract/coupled_seasons.json'
    monthly = root / 'extract/monthly.npz'
    meta = json.loads(manifest.read_text())
    assert digest(monthly) == meta['sha256']
    result = dict(manifest=digest(manifest), reader=digest(Path(rr.pc.__file__)))
    codes = dict(air=167, high=201, low=202, u=165, v=166, cloud=164,
                 large=142, convective=143, evaporation=182, vapour=230)
    with np.load(monthly) as data:
        for label, case in meta['cases'].items():
            folder = root.parent / case['archive']
            rows = case['years']
            assert [r['year'] for r in rows] == list(range(61, 81))
            # Keep all possible temperate cells. The analysis applies the full
            # criteria and takes the intersection only after loading both cases.
            start = np.array([r['first_cycle'] for r in rows]) - 1
            order = (start[:, None] + np.arange(12)) % 12
            air = data[label + '_air_K']
            peak = air[np.arange(20)[:, None], order].mean(0).max(0)
            keep = (peak > 283.15) & (data['basin'] == 0)
            result[label + '_cells'] = np.flatnonzero(keep)
            history = {key: [] for key in [*codes, 'phase']}
            for year, row in enumerate(rows):
                suffix = f"{row['year']:05d}"
                src = folder / f'runs/basin/MOST.{suffix}'
                weather = folder / f'weather/basin.{suffix}.npz'
                assert digest(src) == row['raw'] and digest(weather) == row['weather']
                receipt = json.loads(weather.with_suffix('.json').read_text())
                assert receipt['reader'] == result['reader'] and receipt['source'] == row['raw']
                raw = rr.pc.read_output(src, list(codes.values()))
                for key, code in codes.items():
                    np.testing.assert_array_equal(raw[code]['steps'], np.arange(1, 121)*143 - 1)
                    field = raw[code]['field'].reshape(120, 32, 64)[:, keep]
                    assert np.isfinite(field).all()
                    history[key].append(field.astype('f4'))
                with np.load(weather) as w:
                    history['phase'].append(w['phase'][:, np.where(keep)[1]])
                    np.testing.assert_array_equal(history['cloud'][-1], w['cloud'][:, keep])
                    rain = (history['convective'][-1].astype(float) + history['large'][-1])*rr.WATER
                    np.testing.assert_allclose(rain, w['rain'][:, keep], atol=1e-6, rtol=2e-7)
                t = history['air'][-1].astype(float).reshape(12, 10, -1).mean(1)
                np.testing.assert_allclose(t, air[year][:, keep], rtol=0, atol=1e-8)
            result.update({label + '_' + k: np.concatenate(v) for k, v in history.items()})
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Keep integrity checks enabled')
    np.savez_compressed(sys.stdout.buffer, **extract(Path.cwd()))
