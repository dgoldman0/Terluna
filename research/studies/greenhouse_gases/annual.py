"""Test the present-day forcing on the mean vertical structure from coupled year 29."""
import argparse
from dataclasses import replace
import json
from pathlib import Path
import time

import numpy as np

from atmosphere.radiative_convective import thermodynamics as th, reduced_gases as gas
from research.studies.greenhouse_gases import columns
from shared.constants import AVOGADRO

RECEIPTS = {
    'runs/natural/input.json': 'a1e94aa5b356b3c53994f784b2326bd0e3e3fbdd4f24bb16100691231482fcd3',
    'runs/natural/year.00089.json': '7d1bb8e4c20e62c1fe2a4e82dcf0e5e6bb59a8c22b44eb7ab5cda3bc7b709f0a',
    'weather/natural.00089.json': 'ede4519b7d3a3d687e45abf4e3f61234d7683b813b65b8b2ec6d4091111e5af4',
}


def measured(parent, sources):
    """Area means from the annual reduction. Its humidity uses 118 pairs of held records."""
    receipts = {}
    for name, expected in RECEIPTS.items():
        assert gas.digest(parent/name) == expected
        receipts[name] = json.loads((parent/name).read_bytes())
    config, year, weather = receipts.values()
    assert config['case'] == weather['case'] == 'natural'
    assert year['year'] == weather['year'] == sources['year']+60
    assert year['sha256']['MOST'] == weather['source'] == sources['raw']
    assert gas.digest(parent/'runs/natural/MOST.00089') == sources['raw']
    path = parent/'reduced/natural.00089.npz'
    assert gas.digest(path) == year['reduction'] == weather['reduction']
    folder = parent/'runs/natural'
    for key in ('radmod_namelist', 'lwcorr.dat', 'planet_namelist'):
        assert gas.digest(folder/key) == config['inputs'][key]
    assert 'CO2 = 400.0' in (folder/'radmod_namelist').read_text()
    with np.load(path) as z:
        w = np.polynomial.legendre.leggauss(32)[1][::-1, None]/128
        np.testing.assert_allclose(z['weight'], np.broadcast_to(w, (32, 64)), rtol=1.e-6)
        np.testing.assert_array_equal(z['steps'], 143*np.arange(1, 121)-1)

        def mean(key):
            return (z['m_'+key]*w).sum(axis=(-2, -1))

        np.testing.assert_allclose([mean('ts'), mean('top_sw'), -mean('top_lw')],
                                   [sources['start_K'], year['absorbed'], year['outgoing']],
                                   rtol=0, atol=1.e-6)
        # Pressure weighting preserves mean water mass for the reduced fields.
        q = (z['m_ps']*z['m_hus']*w).sum(axis=(-2, -1))/mean('ps')
        profile = dict(half=z['half'].tolist(), sigma=z['sigma'].tolist(), ps=float(mean('ps')),
                       skin=float(mean('ts')), ta=mean('ta').tolist(), q=q.tolist(),
                       model_vapour_kg_m2=float(mean('prw')), cover=float(mean('clt')),
                       model_clear_olr=float(-mean('clear_top_lw')), model_olr=year['outgoing'],
                       model_absorbed=year['absorbed'], model_net=year['net'])
    return dict(receipts=RECEIPTS, reduction=year['reduction'], inputs=config['inputs'],
                executable=config['exe'], profile=profile)


def rebuild(profile, within, pieces=2):
    """Split each half-layer in ln(p). Preserve mass and specific humidity in each layer."""
    ps = profile['ps']
    centre = np.array(profile['sigma'])*ps
    edge = np.r_[0., profile['half']]*ps
    t = np.array(profile['ta'])
    q = np.array(profile['q'])
    assert len(q) == len(t) == len(centre) == 15 and (q >= 0).all()
    np.testing.assert_allclose(centre, (edge[1:]+edge[:-1])/2, atol=1.e-4)
    # World-crafting's lunar comparison uses a capped log-log slope and an
    # isothermal continuation of the top centre to 1 Pa. No ozone here.
    if within not in ('power', 'even'):
        raise ValueError(within)
    p, humidity = [ps], []
    for j in reversed(range(len(q))):
        slope = 0.
        if j and within == 'power':
            a, b = j-1, min(j+1, len(q)-1)
            if min(q[a], q[j], q[b]) > 1.e-9:
                slope = np.clip(np.log(q[b]/q[a])/np.log(centre[b]/centre[a]), 0., 8.)
        upper = edge[j] if j else 1.
        grid = np.r_[np.geomspace(edge[j+1], centre[j], pieces+1),
                     np.geomspace(centre[j], upper, (pieces if j else 6)+1)[1:]]
        ratio = grid/grid[0]
        mass = np.diff(ratio**(1+slope))
        local = q[j]*(mass/mass.sum())/(np.diff(ratio)/(ratio[-1]-1))
        np.testing.assert_allclose(np.average(local, weights=-np.diff(grid)), q[j], rtol=1.e-10)
        humidity.extend(local)
        p.extend(grid[1:])
    p, humidity = np.array(p), np.array(humidity)
    temp = np.interp(np.log(p), np.log(centre), t)
    temp[0] = t[-1]+(t[-1]-t[-2])*np.log(ps/centre[-1])/np.log(centre[-1]/centre[-2])
    air = columns.SCENARIO.air()
    water = th.MOLAR_MASS['H2O']
    molar = 1/(humidity/water+(1-humidity)/air.molar_mass)
    x = humidity*molar/water
    col = th.column_from_levels(th.MOON, air, p, temp, np.r_[x, x[-1]], constant_gravity=True)
    col['layer_x_h2o'] = x
    col['layer_column_cm2'] = col['layer_mass_kg_m2']/molar*AVOGADRO*1.e-4
    mass = float(col['layer_mass_kg_m2'] @ humidity)
    edge[0] = 1.
    np.testing.assert_allclose(mass, np.diff(edge) @ q/th.MOON.surface_gravity, rtol=1.e-10)
    return col, mass


def diagnostic(profile, within, processes):
    """Calculate only top and surface changes. Keep the skin separate from the lowest air."""
    col, vapour = rebuild(profile, within)
    cfg = replace(gas.optics.LONGWAVE, processes=processes)
    nu, base = gas.optics.optical_depth(col, cfg)
    ch4, n2o = [gas.per_ppm(col, species, cfg)[1] for species in ('CH4', 'N2O')]
    assert all(np.isfinite(tau).all() and tau.min() >= 0 for tau in (base, ch4, n2o))
    cases = []
    for methane, nitrous in columns.PAIRS:
        tau = base + ch4*methane + n2o*nitrous
        up, down = gas.lw.fluxes(nu, tau, col['t_k'], profile['skin'])
        cases.append(dict(ch4_ppm=methane, n2o_ppm=nitrous,
                          outgoing=float(gas.lw.integrate(nu, up[-1])),
                          surface_down=float(gas.lw.integrate(nu, down[0])),
                          surface_up=float(gas.lw.integrate(nu, up[0]))))
        print(within, methane, nitrous, cases[-1]['outgoing'], flush=True)
        del up, down
    return dict(vapour_kg_m2=vapour, layers=len(base), cases=cases)


def run(parent, dest, processes):
    sources, _ = columns.inputs()
    assert parent.name == sources['archive']
    data = measured(parent, sources)
    sources['files'][str(Path(__file__).resolve().relative_to(columns.ROOT))] = gas.digest(__file__)
    data.update(columns.metadata(sources, processes))
    data['schema'] = 'terluna.research.annual-gas-check/1'
    data['method'] = 'Global year-29 mean temperature and mass-weighted humidity. Constant gravity.'
    dest.mkdir()
    gas.register()
    for name in ('power', 'even'):
        start = time.monotonic()
        data[name] = diagnostic(data['profile'], name, processes)
        data[name]['seconds'] = time.monotonic()-start
    (dest/'annual.json').write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('dest', type=Path)
    parser.add_argument('--processes', type=int, default=6)
    args = parser.parse_args()
    if not __debug__ or not 1 <= args.processes <= 16:
        raise ValueError('Enable assertions and use 1 to 16 processes')
    run(args.archive, args.dest, args.processes)
