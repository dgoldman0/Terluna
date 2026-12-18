"""Annual coupling of the atmosphere, methane inventory and optical-depth tables."""
import math
from pathlib import Path
import numpy as np


def advance(methane, temperature, rates, earth_year_s):
    """Exact source minus first-order uptake over the simulated seconds."""
    delta = temperature-rates['start_K']
    def interp(k):
        return float(np.interp(delta, rates['offset_K'], rates[k]))
    source = interp('source_Mt_per_year')
    sink = interp('uptake_Mt_per_year_ppm')
    mass = rates['Mt_per_ppm']
    years = 17160*1800/earth_year_s
    dm = (source/sink-methane)*(-math.expm1(-sink*years/mass))
    return dict(start_ppm=methane, end_ppm=methane+dm, earth_years=years,
                change_ppm=dm, emitted_Mt=years*source, removed_Mt=years*source-mass*dm,
                temperature_K=temperature, offset_K=delta, clipped=not 0 <= delta <= 3,
                zero_flux_ppm=source/sink)


def lookup(nodes, tables, ppm):
    if not nodes[0] <= ppm <= nodes[-1]:
        raise ValueError('Methane outside the spectral grid')
    j = max(1, int(np.searchsorted(nodes, ppm)))
    fraction = (ppm-nodes[j-1])/(nodes[j]-nodes[j-1])
    return (1.-fraction)*tables[j-1]+fraction*tables[j]


def write_table(path, ppm, source):
    with np.load(source) as grid:
        table = lookup(grid['ppm'], grid['table'], ppm)
    assert table.shape == (120, 351) and np.isfinite(table).all() and table.min() >= 0
    names = np.stack(np.triu_indices(15), axis=1)+1
    with path.open('x') as f:
        np.savetxt(f, np.column_stack((names, table)), fmt=['%d', '%d']+['%.17g']*351)


def verify_spectrum(records):
    for x in records['rows'].values():
        if not (abs(x['top_error_W_m2']) < .1 and abs(x['surface_error_W_m2']) < .1
                and x['max_error_W_m2'] < 1.):
            raise ValueError('Spectral approximation failed the reference column comparison')


def verify_native():
    """Run the actual Fortran correction against independent clear and opaque columns."""
    import subprocess
    from install import W, check, read, save, sha, guard
    guard()
    spectrum = read(W/'spectra.json')
    verify_spectrum(spectrum)
    check(W/'paths.npz', spectrum['table'])
    rates = read(W/'rates.json')
    assert rates['parent'] == spectrum['methane']
    methane = rates['initial_ppm']
    a = read(check(W/'annual.json', spectrum['annual']))['profile']
    temperatures = np.r_[a['ta'], a['skin']]
    p = W/'test_native'
    p.mkdir()
    code = (W/'water.inc').read_text().split('end subroutine trace_flux')[0]
    src = """module radmod
implicit none
integer,parameter :: nhor=2,nlev=15,nlep=16
real :: dt(nhor,16),dftu(nhor,16),dftd(nhor,16),dlwfl(nhor,16)
end module
program test
use radmod
implicit none
real tr(2,15)
read(*,*) dt(1,:)
dt(2,:)=dt(1,:)
tr(1,:)=1.
tr(2,:)=0.
dftu=0.
dftd=0.
dlwfl=0.
call trace_flux(tr)
if(any(dftu(2,:)/=0.).or.any(dftd(2,:)/=0.)) error stop
if(any(dlwfl/=dftu+dftd)) error stop
print *,dftu(1,:)
print *,dftd(1,:)
end program
"""
    (p/'test.f90').write_text(src+code+'end subroutine trace_flux\n')
    subprocess.run(['mpif90', '-O3', '-fcheck=all', '-fdefault-real-8', 'test.f90', '-o', 'test'],
                   cwd=p, check=True)
    def run():
        out = subprocess.check_output(['./test'], cwd=p, input=' '.join(map(str, temperatures))+'\n', text=True)
        return np.fromstring(out, sep=' ').reshape(2, 16)
    np.testing.assert_array_equal(run(), np.zeros((2, 16)))
    write_table(p/'trace_table.dat', methane, W/'paths.npz')
    actual = run()
    reference = spectrum['rows'][str(methane)]['reduced_W_m2']
    np.testing.assert_allclose(actual, reference, atol=1.e-11, rtol=0)
    save(W/'native.json', dict(source=sha(W/'water.inc'), off=True, opaque=True,
                               max_error_W_m2=float(abs(actual-reference).max()),
                               rates=sha(W/'rates.json'), spectra=sha(W/'spectra.json'),
                               table=sha(p/'trace_table.dat')))
    print(read(W/'native.json'))


if __name__ == '__main__':
    verify_native()
