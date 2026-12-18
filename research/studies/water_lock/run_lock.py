"""Start a prepared methane atmosphere and follow the freely changing inventory."""
import re
import sys
from install import W, guard, check, read, save, sha
from methane_forcing import advance, write_table, verify_spectrum
from segment import segment
from vertical_water import reduce

TARGET_K = 287.52
MAX_YEAR = 189
F = W/'runs/warm'


def review(y):
    from marine_driver import trend
    window = trend(F, y)
    rows = [read(F/f'year.{i:05d}.json') for i in range(y-19, y+1)]
    gases = [read(F/f'methane.{i:05d}.json') for i in range(y-19, y+1)]
    mean = sum(r['temperature'] for r in rows)/20
    net = sum(r['net'] for r in rows)/20
    delta = gases[-1]['end_ppm']-gases[0]['start_ppm']
    return dict(**window, target_K=TARGET_K, temperature_K=mean, net_W_m2=net, ch4_change_ppm=delta,
                near_target=abs(mean-TARGET_K) <= .1, small_imbalance=abs(net) <= 1.,
                eligible=window['passed'] and abs(net) <= 1. and abs(mean-TARGET_K) <= .1)


def year(y, rates, year_seconds):
    k = f'{y:05d}'
    prev = f'{y-1:05d}'
    assert 90 <= y <= MAX_YEAR and not (F/f'year.{k}.json').exists()
    table = F/'trace_table.dat'
    if y == 90:
        initial = rates['initial_ppm']
        check(table, read(W/'native.json')['table'])
    else:
        previous = read(F/f'methane.{prev}.json')
        check(W/f'water/warm.{prev}.json', previous['water'])
        initial = previous['end_ppm']
        assert not table.exists()
        write_table(table, initial, W/'paths.npz')
    trace = sha(table)
    print('Starting coupled year', y-60, 'methane ppm', initial, flush=True)
    segment('warm', y, trace)
    check(table, trace).rename(F/f'trace.{k}.dat')
    row = read(F/f'year.{k}.json')
    water = reduce('warm', y)
    info = advance(initial, row['temperature'], rates, year_seconds)
    save(F/f'methane.{k}.json', dict(**info, table=trace, water=sha(W/f'water/warm.{k}.json'),
                                    top_W_m2=water['top_W_m2'], year=y))
    print('Verified coupled year', y-60, 'methane change ppm', info['change_ppm'], flush=True)


def run(first, last):
    guard()
    assert 90 <= first <= last <= MAX_YEAR
    native = read(W/'native.json')
    check(W/'water.inc', native['source'])
    spectrum = read(check(W/'spectra.json', native['spectra']))
    verify_spectrum(spectrum)
    check(W/'paths.npz', spectrum['table'])
    rates = read(check(W/'rates.json', native['rates']))
    control = read(W/'replay.json')
    assert sha(W/'build.json') == control['build']
    assert read(W/'water/control.00089.json')['top_W_m2'] == 0.
    assert control['year']['temperature'] == rates['start_K']
    fixed = read(F/'input.json')
    assert fixed['start'] == control['files']['MOST_REST.00089']
    planet = (F/'planet_namelist').read_text()
    seconds = float(re.search(r'\bSIDEREAL_YEAR\s*=\s*([0-9.]+)', planet)[1])
    names = ['methane_forcing.py', 'segment.py', 'vertical_water.py', 'run_lock.py', 'water.inc', 'rates.json',
             'build.json', 'spectra.json', 'native.json', 'replay.json', 'runs/warm/input.json']
    pins = {name: sha(W/name) for name in names}
    save(W/f'start.{first}.json', dict(first=first, last=last, files=pins,
                                      target_K=TARGET_K, reference_K=rates['start_K']))
    for y in range(first, last+1):
        for name, h in pins.items():
            check(W/name, h)
        year(y, rates, seconds)
        if (y-89) % 20 == 0:
            result = review(y)
            save(W/f'review.{y}.json', result)
            print('Twenty-year review', result, flush=True)
            if result['eligible']:
                print('Candidate interval for independent verification')
                break


if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]))
