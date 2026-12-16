"""Check whether methane alone settles when CO2 and N2O stay at their design values."""
from pathlib import Path
import json
from scipy.optimize import brentq
from .balance import Case, DESIGN, HERE, Model, YEARS, load, path, ref
from .intervention import PIN
from .inventory import coast
from .run import RESULT


def solve(x, case, initial):
    model = Model(x,case)
    nitrous = DESIGN[2]

    def margin(m):
        source,sink,*_ = model.rates(model.temp(m,nitrous))
        return source-m*model.slope(sink,m)

    lo,hi = x['grid']['methane'][0],x['grid']['methane'][-1]
    # Check for a single sign change, retaining cases whose balance lies outside the spectrum.
    knots = [lo+i*(hi-lo)/1000 for i in range(1001)]
    changes = [(a,b) for a,b in zip(knots,knots[1:]) if margin(a) > 0. >= margin(b)]
    result = dict(at_prepared_Mt=margin(initial), at_upper_Mt=margin(hi),
                  max_warming_in_table=model.temp(hi,nitrous))
    if not changes:
        assert margin(hi) > 0. and all(margin(t)>0. for t in knots)
        return dict(result, status='no balance through 80 ppm')
    assert len(changes) == 1
    root = brentq(margin,*changes[0])
    heat = model.temp(root,nitrous)
    source,_,nitrogen,*_ = model.rates(heat)
    assert abs(margin(root)) < 1.e-8
    # Apply zero methane controls. Full nitrogen balance isolates the methane response.
    evolved = path(model,(initial,nitrous),offset=1.)
    end = evolved['series'][YEARS]['methane']
    assert abs(end-root) < 1.e-6
    return dict(result,status='attracting in test', methane=root, source=source, nitrogen=nitrogen,
                vs_coupled=heat,vs_design=heat-model.design_heat, outside=heat>3.,
                end=end, residual=evolved['check']['methane'])


def build():
    parent = ref.read(ref.check(RESULT,PIN))
    for k,h in parent['producer'].items():
        ref.check(HERE/k,h)
    x = load()
    start = parent['comparisons']['coupled']['runs']['lower']['start']
    controls = dict(reference={}, low_food=dict(food=0.), high_food=dict(food=1.),
                    dry_or_wet=dict(soil='half_broad'), full_soil=dict(soil='temperature'),
                    slower_heat_loss=dict(loss=1.6),faster_heat_loss=dict(loss=3.27),
                    saturation_200=dict(half=200.),saturation_50=dict(half=50.),saturation_20=dict(half=20.))
    results = {}
    for k,c in controls.items():
        results[k] = dict(case=c,**solve(x,Case(basis='coupled',**c),start['methane']))
    assert abs(results['reference']['methane']-start['methane']) < 1.e-8
    central = Model(x,Case(basis='coupled'))
    waiting = path(central,DESIGN[1:],offset=1.)
    assert abs(waiting['series'][YEARS]['methane']-start['methane']) < 1.e-6
    free = [coast(central,(start['methane'],DESIGN[2]),d) for d in (2,1)]
    return dict(schema='terluna.research.methane-balance/1',producer=ref.sha(Path(__file__)),input=PIN,
                cases=results, starting_at_design=waiting, free_to_benchmark=free,
                evidence='Zero methane intervention at 400 ppm CO2 and 0.10 ppm N2O. The latter two '
                         'are kept constant except in the short control with all three gases free to the plant benchmark. '
                         'Soil capacities and the thermal response remain assumptions.',
                reading_rule='Methane in dry ppm, excess emissions in Mt CH4 per year, nitrogen in Mt N per year. '
                             'Temperature in degrees C. Beyond +3 biological rates are held fixed. '
                             'All complete paths run for 100,000 Earth years.')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable assertions')
    out = build()
    dest = Path('methane.json')
    with dest.open('x') as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write('\n')
    print(ref.sha(dest))
