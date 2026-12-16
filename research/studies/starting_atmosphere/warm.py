"""Check the starting mixtures directly at the warmer temperature in a single column."""
from dataclasses import replace
import json
from pathlib import Path
from .balance import Case, Model, DESIGN, fixed_nitrous, load
from .spectrum import HERE, columns, baseline, ref


def build():
    x = load()
    parent = baseline()
    inputs, _ = columns.inputs()
    assert inputs == parent['inputs']
    columns.gas.register()
    t = inputs['start_K']+2.5
    groups = {}
    for basis in ('design','coupled'):
        groups.setdefault(400.,[]).append(Model(x,Case(basis=basis)).solve(2.5))
        row = fixed_nitrous(x,basis,2.5)
        groups[row['co2']] = [row]
        co2 = 43.e6/x['state']['dry_pa']
        groups.setdefault(co2,[]).append(Model(x,Case(co2=co2,basis=basis)).solve(2.5))
    results = []
    for co2,group in groups.items():
        column = replace(columns.SCENARIO,co2_ppm=co2).column(t,columns.SCENARIO.longwave_levels)
        pairs = [(0.,0.),DESIGN[1:]]+[(g['methane'],g['nitrous']) for g in group]
        records = columns.fluxes(column,pairs,4)['cases']
        clear,design,*tests = [r['outgoing'] for r in records]
        if co2 == 400.:
            ref_clear, ref_design = clear,design
        for g,flux in zip(group,tests,strict=True):
            m,n = g['methane'],g['nitrous']
            delta = ref_design-ref_clear if g['basis'] == 'design' else 0.
            pair = clear-flux+delta
            grid = ref.interpolate(x['grid'],m,n)
            if g['basis'] == 'design':
                grid -= ref.interpolate(x['grid'],*DESIGN[1:])
            # Retain the prior CO2 response. Replace just the pair's joint absorption.
            results.append(dict(basis=g['basis'],co2=co2,methane=m,nitrous=n,clear=clear,
                                design=design,outgoing=flux,direct_pair_W_m2=pair,grid_pair_W_m2=grid,
                                corrected_C=g['target']+(pair-grid)*x['factor']/x['loss']))
    return dict(schema='terluna.research.starting-warm-check/1',temperature_K=t, cases=results,
                producer={f:ref.sha(HERE/f) for f in ('balance.py','spectrum.py','warm.py')},
                inputs={str(f.relative_to(ref.ROOT)):ref.sha(f) for f in
                        (HERE/'extended.json',ref.HERE/'response.json')},
                evidence='Prescribed profile at year 29 plus 2.5 K. Same linewidths and spectral inputs. '
                         'Does not validate a temperature response or recompute CO2 forcing.',
                reading_rule='Gas levels in ppm. Clear is outgoing W/m² without the pair at this CO2. '
                             'Design uses 1.87 and 0.10. The difference tests the joint infrared contribution.')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable assertions')
    data = build()
    path = Path('warm.json')
    with path.open('x') as f:
        json.dump(data,f,indent=2,allow_nan=False)
        f.write('\n')
    print([r['corrected_C'] for r in data['cases']])
    print(ref.sha(path))
