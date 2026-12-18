"""Check the running infrared table on the control and final clear mean columns."""
from dataclasses import replace
from pathlib import Path
import numpy as np

from install import W, guard, check, read, save, sha
from methane_forcing import lookup
from spectral import annual, columns, evaluate, PARENT


def profile(case, k):
    record = read(W/f'runs/{case}/year.{k}.json')
    original = record['sha256']['MOST']
    check(W/f'runs/{case}/MOST.{k}', original)
    path = check(W/f'reduced/{case}.{k}.npz', record['reduction'])
    with np.load(path) as f:
        weights = np.polynomial.legendre.leggauss(32)[1][::-1, None]/128
        np.testing.assert_allclose(f['weight'], np.broadcast_to(weights, (32, 64)), rtol=1.e-6)
        def mean(key):
            return (f['m_'+key]*weights).sum(axis=(-2, -1))
        q = (f['m_ps']*f['m_hus']*weights).sum(axis=(-2, -1))/mean('ps')
        p = dict(half=f['half'].tolist(), sigma=f['sigma'].tolist(), ps=float(mean('ps')),
                 skin=float(mean('ts')), ta=mean('ta').tolist(), q=q.tolist(),
                 model_vapour_kg_m2=float(mean('prw')))
    assert abs(record['temperature']-p['skin']) < 1.e-6
    return p, original, record['reduction']


def resolved(p, methane):
    gas = columns.gas
    col, mass = annual.rebuild(p, 'power')
    cfg = replace(gas.optics.LONGWAVE, processes=3)
    nu, base = gas.optics.optical_depth(col, cfg)
    delta = np.zeros_like(base)
    for species, ppm in [('CH4', methane), ('N2O', .10)]:
        grid, tau = gas.per_ppm(col, species, cfg)
        np.testing.assert_array_equal(grid, nu)
        delta += tau*ppm
    assert np.isfinite(base+delta).all() and min(base.min(), delta.min()) >= 0

    def flux(tau):
        up, down = gas.lw.fluxes(nu, tau, col['t_k'], p['skin'])
        return np.array([-gas.lw.integrate(nu, up[-1]), gas.lw.integrate(nu, down[0])])
    return mass, flux(base+delta)-flux(base)


def compare():
    guard()
    columns.inputs()
    reference = read(check(W/'annual.json', PARENT))
    for key, h in reference['sources']['files'].items():
        check(W/key, h)
    spectra = read(W/'spectra.json')
    check(W/'spectral.py', spectra['script'])
    assert spectra['annual'] == PARENT
    columns.gas.register()
    rows = []
    for year in (29, 129):
        k = f'{year+60:05d}'
        weather, raw, reduction = profile('control' if year == 29 else 'warm', k)
        source = '00090' if year == 29 else k
        gas = read(W/f'runs/warm/methane.{source}.json')
        ppm = gas['start_ppm']
        table = np.loadtxt(check(W/f'runs/warm/trace.{source}.dat', gas['table']))[:, 2:]
        with np.load(check(W/'paths.npz', spectra['table'])) as f:
            np.testing.assert_array_equal(table, lookup(f['ppm'], f['table'], ppm))
        up, down = evaluate(table, weather)
        model = np.array([up[0], down[-1]])
        mass, direct = resolved(weather, ppm)
        if year == 29:
            for key in weather:
                np.testing.assert_allclose(weather[key], reference['profile'][key], rtol=1.e-10, atol=1.e-12)
            ref = spectra['rows'][str(ppm)]
            for key, v in [('full_W_m2', direct), ('reduced_W_m2', model)]:
                np.testing.assert_allclose(v, [ref[key][0][0], ref[key][1][-1]], rtol=0, atol=1.e-7)
        print(year, ppm, model, direct, model-direct, flush=True)
        rows.append(dict(year=year, weather=raw, reduction=reduction, table=gas['table'],
                         profile=weather, rebuilt_vapour_kg_m2=mass, ppm=ppm, model=model.tolist(),
                         direct=direct.tolist(), error=(model-direct).tolist()))
    save(W/'clear_columns.json', dict(schema='terluna.water-lock.clear-columns/1', rows=rows,
         producer={name: sha(W/name) for name in ('clear_columns.py', 'spectral.py', 'methane_forcing.py',
                                                   'spectra.json', 'annual.json')},
         reading_rule='Top heat retained and extra surface infrared in W/m2. Error is table minus direct. '
                      'Year 29 uses year 30 gases as a reference test. Year 129 uses its actual input.',
         evidence='Two clear annual mean columns. No cloud masking, global flux correction or climate response.'))


if __name__ == '__main__':
    compare()
