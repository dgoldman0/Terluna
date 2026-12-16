"""Check how much nitrogen management a finite temperature band can actually save."""
import json
from math import floor
from pathlib import Path
from scipy.optimize import brentq

from .run import Case, RESULT, YEARS, Model, load, pair, path, ref

PIN = 'ee16c42137634dff08e0208eba3757be053f88acaf7539089a39d666f0c886d0'


def limit(x, row):
    """Bound mean avoided N with time-varying offsets from zero to the current source."""
    model = Model(x,Case(**row['case']))
    start = pair(row['start'])
    temp = row['start']['target']
    m,n = start
    # No net withdrawals. CH4 starts at its equilibrium. Below the ceiling,
    # maturity, temperature and the interpolated rates make this a lower bound
    # on methane, hence an upper bound on how much N2O the air can store.
    assert 2.-1.e-8 <= temp < 3.
    assert model.methane(2.) < model.methane(3.)
    assert model.rates(2.)[2] < model.rates(3.)[2]
    max_n = brentq(lambda value:model.temp(m,value)-3.,n,x['grid']['nitrous'][-1])
    source = row['start']['nitrogen']
    lower = max(0.,source-(max_n-n)*x['ppm_N']/YEARS)
    # Construct a schedule that spends the whole final interval drifting.
    # Check one-year steps and back off one extra year before the crossing.
    raw = row['policies']['no_control']['crossing']
    duration = int(raw)+20
    trial = path(model,start,duration=duration,dt=1)
    free = floor(trial['crossing'])-1
    coast = path(model,start,duration=free,dt=1)
    assert coast['high'] <= 3. and coast['low'] >= 2.-1.e-8
    feasible = source*(YEARS-free)/YEARS
    assert lower <= feasible
    # Bracket a practical constant offset or a split between land and water.
    all_90 = path(model,start,offset=.90)
    gap = source-.95*(source-row['start']['wet_N'])
    return dict(absolute_lower=lower, late_release=feasible, last_years_free=free,
                late_final_C=coast['high'], max_ppm_N2O=max_n,
                max_difference=feasible-lower, matched_N_offset=source,
                annual_N_after_95_land=gap, annual_N_after_95_all=.05*source,
                all_90_final_C=all_90['series'][YEARS]['change_C'],all_90_crossing=all_90['crossing'],
                all_90_mean_N=all_90['annual_offset_N'])


def build():
    result = ref.read(ref.check(RESULT,PIN))
    for file,h in result['producer'].items():
        ref.check(RESULT.parent/file,h)
    x = load()
    # The interpolator is monotone in each gas if its node values are monotone.
    g = x['grid']
    for m in g['methane']:
        values = [ref.interpolate(g,m,n) for n in g['nitrous']]
        assert all(a < b for a,b in zip(values,values[1:]))
    for n in g['nitrous']:
        values = [ref.interpolate(g,m,n) for m in g['methane']]
        assert all(a < b for a,b in zip(values,values[1:]))
    rows = {basis:{name:limit(x,row) for name,row in b['runs'].items()}
            for basis,b in result['comparisons'].items()}
    return dict(schema='terluna.research.starting-intervention/1',producer=ref.sha(Path(__file__)),
                input=PIN, cases=rows, evidence='Bound for each prepared mixture with constant CO2, soil '
                'oxidation only, no additional nitrogen sink and no net drawdown. Late release is a finite '
                'horizon comparison and would require subsequent control.',
                reading_rule='Nitrogen rates are million tonnes N per Earth year. Times in Earth years. '
                'The upper bound on stored N2O holds methane at its initial value only for the lower bound.')


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable assertions')
    out = build()
    dest = Path('intervention.json')
    with dest.open('x') as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write('\n')
    print(ref.sha(dest))
