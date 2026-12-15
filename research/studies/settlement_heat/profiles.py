"""On GEEKOM, recover wind and thermodynamic profiles at the existing comparison site."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
AGENTS = Path('/media/projectspace/world-crafting-research/agents')


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def main():
    sys.path.insert(0, str(AGENTS / 'terrain_hourly/scripts'))
    import hourly_common as hc
    import twin_common as tc
    from climate.gcm import year_files

    weather = HERE / 'weather.json'
    if sha(weather) != 'df480478ea83bd99fec95426103472b268b9daf9ba29420e4b3690cd3dab22b9':
        raise ValueError('The settlement heat weather record changed')
    w = json.loads(weather.read_text())
    i, j = w['cell']
    data = {}
    checks = {}
    for key, row in w['cases'].items():
        experiment = AGENTS / row['experiment']
        year = f"0006{key[-1]}"
        path = experiment / 'runs' / 'basin' / ('MOST.' + year)
        if sha(path) != row['atmosphere_sha256']:
            raise ValueError(path)
        sigma = hc.sigma_of(path)
        fields = tc.grid_state(path, HERE / (key + '.log'))
        # Code 133 is held at interval start (A10). Only 118 means per year
        # enter the lab's reduction. Extend the nearest mean at either edge.
        q = year_files.interval_means(np.maximum(fields['hus'], 0.))
        fields['hus'] = np.concatenate((q[:1], q, q[-1:]))
        codes = tc.pc.read_output(path, [139, 165, 166, 167, 172, 176, 177])
        for field in codes.values():
            np.testing.assert_array_equal(field['steps'], 143 * np.arange(1, 121) - 1)
        def point(code):
            return codes[code]['field'].reshape(120, 32, 64)[:, i, j].astype(float)
        np.testing.assert_array_equal(point(172), 1)
        np.testing.assert_allclose(point(167) - 273.15, row['air_C'], atol=0.000006, rtol=0)
        np.testing.assert_allclose(point(176), row['absorbed_sun_W_m2'], atol=0.00006, rtol=0)
        reduced = experiment / 'reduced' / f'basin.{year}.npz'
        receipt = json.loads((experiment / 'weather' / f'basin.{year}.json').read_text())
        if receipt['file'] != row['weather_sha256'] or sha(reduced) != receipt['reduction']:
            raise ValueError(reduced)
        with np.load(reduced) as z:
            np.testing.assert_allclose(z['sigma'], sigma, atol=1e-7)
            np.testing.assert_allclose(point(177).mean(), z['m_sfc_lw'][i, j], atol=.0001)
            for name in ('ta', 'hus', 'ps'):
                series = q if name == 'hus' else fields[name]
                np.testing.assert_allclose(series.mean(0)[..., i, j],
                                           z['m_'+name][..., i, j], rtol=2e-4, atol=1e-6)
        # Bottom six full levels, near the ground first.
        profiles = {k: fields[k][:, -1:-7:-1, i, j] for k in ('ua', 'va', 'ta', 'hus')}
        profiles.update(ps=fields['ps'][:, i, j], u10=point(165), v10=point(166),
                        surface=point(139), net_lw=point(177), sigma=sigma[-1:-7:-1])
        data.update({key + '_' + k: v for k, v in profiles.items()})
        checks[key] = dict(raw=sha(path), reduction=sha(reduced))
        print(key, 'lowest-level wind, m/s', np.percentile(np.hypot(profiles['ua'][:,0],
              profiles['va'][:,0]), [10,50,90]), flush=True)
    out = HERE / 'profiles.npz'
    np.savez_compressed(out, **data)
    versions = {Path(m.__file__).name: sha(m.__file__) for m in (tc, hc, tc.pb, tc.pyfft, tc.pc, year_files)}
    record = dict(schema='terluna.research.settlement-profiles/1',
                  producer=dict(file='profiles.py', sha256=sha(__file__), weather=sha(weather), readers=versions),
                  evidence='Four saved ocean years, one coarse land cell. Humidity uses pairs of records '
                           'for indices 1 to 118 and repeats the nearest mean at each end.',
                  reading_rule='Bottom six levels in ascending height. Winds in m/s, T in K, ps in Pa, '
                               'specific humidity in kg/kg, net_lw in W/m² downward over land, '
                               'sigma is pressure divided by surface pressure.',
                  sha256=sha(out), inputs=checks)
    (HERE / 'profiles.json').write_text(json.dumps(record, indent=2) + '\n')


if __name__ == '__main__':
    main()
