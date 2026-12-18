"""Integrate the change in thermal transmission along all 120 native paths."""
from dataclasses import replace
import numpy as np
from scipy.interpolate import CubicSpline

from install import W, check, guard, read, save, sha
from research.studies.greenhouse_gases import annual, columns

PARENT = 'b70571396f4ab5525444d0e0266014017b6089eb7c71065f26c00b9607b5d1d8'
CH4 = '5c86f9aa416740ec34145f2b4633c2892542e5431b06560f4d6bdc91c07502f2'
TEMPERATURE = np.arange(50., 401.)
PATHS = list(zip(*np.triu_indices(15)))


def group(tau):
    """Bottom fourteen levels have four pieces each, the top has eight."""
    assert len(tau) == 64
    return np.add.reduceat(tau, np.arange(0, 60, 4), axis=0)[::-1]


def evaluate(table, profile):
    """Mirror trace_flux for a cloudless test column."""
    t = np.r_[profile['ta'], profile['skin']]
    up, down = np.zeros(16), np.zeros(16)
    for (i, j), row in zip(PATHS, table, strict=True):
        b = np.interp(t, TEMPERATURE, row)
        up[i] += b[j+1]-b[j]
        down[j+1] += b[i]-(b[i-1] if i else 0.)
    return up, down


def build():
    guard()
    reference = read(check(W/'annual.json', PARENT))
    methane = read(check(W/'methane.json', CH4))['cases']['reference']['methane']
    sources, _ = columns.inputs()
    for key, h in reference['sources']['files'].items():
        check(W/key, h)
    assert sources['raw'] == reference['sources']['raw']
    gas = columns.gas
    gas.register()
    profile = reference['profile']
    col, _ = annual.rebuild(profile, 'power')
    cfg = replace(gas.optics.LONGWAVE, processes=3)
    nu, base = gas.optics.optical_depth(col, cfg)
    traces = []
    for name in ('CH4', 'N2O'):
        grid, tau = gas.per_ppm(col, name, cfg)
        np.testing.assert_array_equal(grid, nu)
        traces.append(tau)
    print('Prepared optical depths', base.shape, flush=True)
    mu, weights = gas.lw.angles()
    knots = TEMPERATURE[::5]
    B = gas.lw.planck(nu, knots[:, None])*(nu[1]-nu[0])
    B[:, [0, -1]] *= .5
    native = group(base)
    output = {}
    prior = reference['power']['cases'][0]
    levels = np.r_[0:57:4, 64][::-1]
    def exact(tau):
        up, down = gas.lw.fluxes(nu, tau, col['t_k'], profile['skin'])
        return np.array([gas.lw.integrate(nu, field[levels]) for field in (up, down)])
    direct = exact(base)
    np.testing.assert_allclose([direct[0, 0], direct[1, -1]],
                               [prior['outgoing'], prior['surface_down']], atol=1.e-7, rtol=0)
    tables = []
    nodes = [21.5, methane, 23.0]
    for concentration in nodes:
        delta = concentration*traces[0]+.10*traces[1]
        full = (exact(base+delta)-direct)*np.array([[-1.], [1.]])
        trace = group(delta)
        bands = []
        for i in range(15):
            background = np.zeros_like(nu)
            extra = np.zeros_like(nu)
            for j in range(i, 15):
                background += native[j]
                extra += trace[j]
                loss = np.zeros_like(nu)
                for m, weight in zip(mu, weights):
                    loss += (2*np.pi*m*weight)*np.exp(-background/m)*(-np.expm1(-extra/m))
                bands.append(B @ loss)
        table = CubicSpline(knots, bands, axis=1)(TEMPERATURE)
        assert np.isfinite(table).all() and table.min() >= 0
        approx = np.array(evaluate(table, profile))
        row = dict(methane_ppm=concentration, full_W_m2=full.tolist(), reduced_W_m2=approx.tolist(),
                   max_error_W_m2=float(abs(full-approx).max()),
                   top_error_W_m2=float(approx[0, 0]-full[0, 0]),
                   surface_error_W_m2=float(approx[1, -1]-full[1, -1]))
        output[str(concentration)] = row
        print(concentration, full[0, 0], approx[0, 0], full[1, -1], approx[1, -1],
              row['max_error_W_m2'], flush=True)
        tables.append(table)
    np.savez(W/'paths.npz', ppm=nodes, table=tables)
    save(W/'spectra.json', dict(schema='terluna.water-lock.paths/1', annual=PARENT, methane=CH4,
                                script=sha(W/'spectral.py'), table=sha(W/'paths.npz'), rows=output,
                                source_files=reference['sources']['files']))


if __name__ == '__main__':
    build()
