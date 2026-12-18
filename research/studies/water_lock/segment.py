"""Execute one year with the inherited coupled ocean and verify the restart chain."""
from install import W, PAIR, DRIVER, REPLAY, check, read, guard, save, sha


def segment(case, year, trace=None):
    guard()
    for name, h in (DRIVER | REPLAY).items():
        check(W/name, h)
    import marine_driver as driver
    f = W/'runs'/case
    cfg = read(f/'input.json')
    check(driver.atm, cfg['exe'])
    check(driver.ocean, '06dcd9b55c6cc2f44362c1e069b9c17c193c87d2ecce9af2732a9812fe9e83f2')
    expected = dict(cfg['inputs'])
    if trace is not None:
        assert case == 'warm'
        if year == 90:
            assert trace == expected['trace_table.dat']
        expected['trace_table.dat'] = trace
    assert driver.files(f, expected) == expected
    assert cfg['mode'] == 2 and cfg['freeze'] == 273.15
    assert not list(f.glob('fall_*.bin')) and not list(f.glob('sky_*.bin'))
    assert (f/'trace_table.dat').exists() == (case != 'control')
    previous = f'{year-1:05d}'
    k = f'{year:05d}'
    old = read(f/f'ocean.{previous}.json')
    check(f/f'MOST_REST.{previous}', old['atmosphere'])
    check(f/f'series.{previous}', old['series'])
    driver.run.modes[case] = 2
    driver.check_resources(9)
    assert driver.shutil.disk_usage(W).free > 112.e9
    driver.segment(f, year, 79)
    driver.check_year(f, year, 79)
    driver.check_salt(f, year, 79)
    driver.weather(case, year)
    assert read(f/f'salt.{k}.json')['salt_relative_max'] < 1.e-7
    dest = W/'water'/f'{case}.{k}'
    dest.mkdir()
    for rank in range(8):
        for family in ('fall', 'sky'):
            p = f/f'{family}_{rank}.bin'
            p.rename(dest/p.name)
    driver.run.msg(case, 'verified coupled exchange', year)


def control():
    guard()
    f = W/'runs/control'
    row = read(check(W/'paired_sources.json', PAIR))['cases']['natural'][-1]
    assert row['year'] == 89
    segment('control', 89)
    files = {'MOST.00089': row['raw'], 'MOST_REST.00089': row['end'],
             'series.00089': row['series'], 'MOST_ICE.00089': row['ice'], **row['ocean_at_end']}
    for name, h in files.items():
        check(f/name, h)
    save(W/'replay.json', dict(parent=PAIR, files=files, build=sha(W/'build.json'),
                               control=sha(f/'input.json'), year=read(f/'year.00089.json')))
    print('Reproduced weather, ice, sea exchange and both restarts byte for byte.')


if __name__ == '__main__':
    control()
