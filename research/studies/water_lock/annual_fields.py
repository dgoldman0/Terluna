"""Recover local weather for a methane sensitivity test on the coupled model host."""
from pathlib import Path
import sys

import numpy as np


def render(root, first, last):
    import extract as e
    if not __debug__ or not root.name.startswith('terluna_lock_') or not 29 <= first <= last <= 129:
        raise ValueError('Use an existing GEEKOM water study directory with verified years')
    with np.load(e.checked(root/'map.npz', '62a2c910752403d7e889f606a28501148c0e308e72ae100957e7f7ca83c762c3')) as grid:
        basin, body = grid['basin'], grid['body']
    land = basin == 0
    weights = np.broadcast_to(np.polynomial.legendre.leggauss(32)[1][::-1, None]/128, e.SHAPE)
    for year in range(first, last+1):
        tag = f'{year+60:05d}'
        case = 'control' if year == 29 else 'warm'
        folder = root/'runs'/case
        info = e.read(root/f'water/{case}.{tag}.json')
        yr = e.read(e.checked(folder/f'year.{tag}.json', info['source']))
        a = e.read(folder/f'ocean.{tag}.json')
        assert a['atmosphere'] == yr['sha256']['MOST_REST']
        atm = e.land_fields(e.checked(folder/f'MOST.{tag}', yr['sha256']['MOST']))
        np.testing.assert_array_equal(atm[172], np.broadcast_to(land, atm[172].shape))
        with np.load(e.checked(root/f'reduced/{case}.{tag}.npz', yr['reduction'])) as data:
            np.testing.assert_allclose(atm[139].mean(0, dtype=float), data['m_ts'], atol=1.e-5, rtol=0)
            pressure = data['m_ps'][~land]
        rec = dict(salt=e.digest(folder/f'salt.{tag}.json'), series=a['series'])
        fields = dict(area=weights, body=body, basin=basin, pressure_Pa=pressure,
                      water_store_m=atm[140][:, land], air_C=atm[167][:, land].astype(float)-273.15,
                      soil_C=atm[183][:, land].astype(float)-273.15, ice=atm[210][:, ~land],
                      **e.water_fields(folder, tag, rec, basin))
        assert all(np.isfinite(v).all() for v in fields.values())
        dest = root/f'biology/climate_{year}.npz'
        fields.update(weather=yr['sha256']['MOST'], temperature=yr['temperature'], ocean=a['series'])
        if dest.exists():
            with np.load(dest) as old:
                assert set(old.files) == set(fields)
                for key, v in fields.items():
                    np.testing.assert_array_equal(old[key], v)
        else:
            with dest.open('xb') as f:
                np.savez_compressed(f, **fields)
        print(year, e.digest(dest))


if __name__ == '__main__':
    render(Path.cwd(), int(sys.argv[1]), int(sys.argv[2]))
