"""Read the coupled falling-water and atmospheric streams on the native grid."""
from pathlib import Path
import struct
import numpy as np

STEPS = 17160
INTERVAL = 13
BLOCKS = STEPS//INTERVAL
HOURS = 6.5
SHAPE = (15, 32, 64)
SKY = ('temperature_K', 'pressure_Pa', 'specific_humidity', 'vapour_g_m3', 'rh_water_pct',
       'deficit_water_Pa', 'liquid_g_m3', 'ice_g_m3', 'cloud_fraction',
       'east_m_s', 'north_m_s', 'omega_Pa_s')
FALL = ('rain_formed', 'snow_formed', 'melted', 'frozen', 'evaporated', 'sublimated',
        'rain_out', 'snow_out')
FIELDS = SKY + FALL + ('centre_agl_m', 'edge_agl_m', 'wet', 'heavy', 'rain_dry', 'snow_dry',
                        'liquid_dry', 'ice_dry', 'water_dry', 'surface_dry', 'cloudy')
THRESHOLD = .1
BINS = 24


def sky_maps(folder):
    """Validate the MPI rank order, dimensions, record count and common clock."""
    arrays = []
    shape = (BLOCKS, len(SKY)*15+3, 4, 64)
    for rank in range(8):
        path = folder/f'sky_{rank}.bin'
        if path.stat().st_size != 32+4*np.prod(shape):
            raise ValueError(f'Incomplete stream {path.name}')
        with path.open('rb') as f:
            magic, r, cells, levels, fields, length, first = struct.unpack('<8s6i', f.read(32))
        if (magic, r, cells, levels, fields, length) != (b'TLSKY001', rank, 256, 15, len(SKY), INTERVAL):
            raise ValueError('Inconsistent atmospheric grid or period')
        if rank == 0:
            start = first
        if first != start:
            raise ValueError('Different start steps on atmosphere ranks')
        arrays.append(np.memmap(path, '<f4', 'r', offset=32, shape=shape))
    return start, arrays


def reference(path):
    """Surface codes 142 and 143 include snow. Code 144 is the snow subset."""
    from plasim_column import iter_records
    fields = {142: [], 143: [], 144: []}
    stream = iter_records(path)
    assert struct.unpack('<8i', next(stream))[4:] == (64, 32, 15, 21)
    next(stream)
    for header in stream:
        n, k, _, _, _, _, step, _ = struct.unpack('<8i', header)
        record = next(stream)
        if n in fields:
            assert k == 0 and step == 143*(len(fields[n])+1)-1
            fields[n].append(np.frombuffer(record, '<f4').reshape(32, 64))
    large, conv, snow = [np.asarray(x, float)*86400000 for x in fields.values()]
    assert large.shape == conv.shape == snow.shape == (120, 32, 64)
    return large+conv, snow


def edges(sigma, half, centre):
    """Height of each outgoing flux. Interpolate height linearly in log pressure."""
    if not (np.all(sigma < half) and np.all(half[:-1] < sigma[1:]) and half[-1] == 1.):
        raise ValueError('Inconsistent vertical coordinates')
    weight = np.log(half[:-1]/sigma[:-1])/np.diff(np.log(sigma))
    edge = np.zeros_like(centre)
    edge[:-1] = centre[:-1] + weight[:, None, None]*np.diff(centre, axis=0)
    return edge


def solar_hour(cosine):
    """The model's untruncated cosine of zenith has a single longitude harmonic."""
    phase = np.angle(np.fft.rfft(cosine.mean(axis=0))[1])
    return (12. + phase*(12./np.pi) + np.arange(64)*(24./64)) % 24.


def update_spell(state, wet, index):
    """Count starts and retain both ends for joining adjacent years."""
    if index == 0:
        state['first_wet'] = wet.copy()
        state['last_wet'] = np.zeros_like(wet)
        for name in ('starts', 'prefix', 'suffix', 'longest'):
            state[name] = np.zeros(wet.shape, dtype='i4')
    state['starts'] += wet & ~state['last_wet']
    state['prefix'] += (~wet) & (state['prefix'] == index)
    state['suffix'] = np.where(wet, 0, state['suffix']+1)
    np.maximum(state['longest'], state['suffix'], out=state['longest'])
    state['last_wet'] = wet.copy()


def join_spells(a, b, na, nb):
    """Join runs including an event already in progress across the boundary."""
    return dict(first_wet=a['first_wet'], last_wet=b['last_wet'],
                starts=a['starts']+b['starts']-(a['last_wet'] & b['first_wet']),
                prefix=a['prefix']+(a['prefix'] == na)*b['prefix'],
                suffix=b['suffix']+(b['suffix'] == nb)*a['suffix'],
                longest=np.maximum(np.maximum(a['longest'], b['longest']), a['suffix']+b['prefix']))


def grid(folder, raw):
    import re
    p = (folder/'planet_namelist').read_text()
    gravity = float(re.search(r'\bGA\s*=\s*([0-9.]+)', p)[1])
    terrain = np.fromfile(folder/'N032_surf_0129.sra', sep=' ')[8:].reshape(32, 64)/gravity
    with np.load(raw) as f:
        return dict(sigma=f['sigma'], half=f['half'], land=f['land'] > .5, elevation_m=terrain,
                    weight=f['weight'], lat_deg=np.degrees(np.arcsin(np.polynomial.legendre.leggauss(32)[0][::-1])),
                    lon_deg=np.arange(64)*360./64)


def reduce(case, year):
    from install import W, check, read, save, sha, guard
    from checked_reader import intervals
    guard()
    k = f'{year:05d}'
    tag = f'{case}.{k}'
    folder = W/'runs'/case
    source = W/'water'/tag
    row = read(folder/f'year.{k}.json')
    origin = grid(folder, check(W/f'reduced/{tag}.npz', row['reduction']))
    ground, solid = reference(check(folder/f'MOST.{k}', row['sha256']['MOST']))
    start, arrays = sky_maps(source)
    phase = np.zeros((BINS, len(FIELDS), *SHAPE))
    n = np.zeros((BINS, 64), int)
    lon = np.arange(64)
    spells = {}
    totals = np.zeros((5, 32, 64))
    diagnostics = np.zeros((2, 32, 64))
    errs = dict(surface=0., snow=0., liquid=0., solid=0., column=0.)
    clock = []
    for m, b in enumerate(intervals(source, expected_steps=STEPS)):
        assert b.steps == INTERVAL and b.seconds_per_step == 1800
        assert b.first_step == start+m*INTERVAL
        if m == 0:
            np.testing.assert_allclose(b.sigma, origin['sigma'], atol=1.e-6, rtol=0)
            origin['sigma'] = b.sigma
        for name, error in b.residuals().items():
            errs[name] = max(errs[name], error)
        diagnostics += [b.surface, b.snow_out[-1]]
        if m % 11 == 10:
            for name, values, ref in zip(('surface', 'snow'), diagnostics/11,
                                         (ground[m//11], solid[m//11]), strict=True):
                errs[name] = max(errs[name], float(abs(values-ref).max()))
                np.testing.assert_allclose(values, ref, atol=1.e-7, rtol=2.e-6)
            diagnostics.fill(0.)
        raw = np.concatenate([x[m] for x in arrays], axis=1)
        if not np.isfinite(raw).all():
            raise ValueError('Nonfinite atmospheric field')
        sky = raw[:-3].reshape(len(SKY), *SHAPE)
        assert sky[:2].min() > 0 and sky[2:9].min() >= 0 and sky[8].max() <= 1.
        np.testing.assert_allclose(sky[1]/b.sigma[:, None, None], np.broadcast_to(
            sky[1, -1]/b.sigma[-1], SHAPE), rtol=2.e-7)
        hour = solar_hour(raw[-3])
        clock.append(hour[0])
        slot = np.floor(hour).astype(int) % BINS
        z = edges(b.sigma, origin['half'], b.height_m)
        total = b.rain_out+b.snow_out
        dry = b.surface == 0
        update_spell(spells, total >= THRESHOLD, m)
        values = np.stack([*sky, *(getattr(b, name) for name in FALL), b.height_m, z, total > 0,
                           total >= THRESHOLD, b.rain_out*dry, b.snow_out*dry, sky[6]*dry, sky[7]*dry,
                           (total > 0) & dry, np.broadcast_to(dry, SHAPE), sky[8] > 0])
        phase[slot, :, :, :, lon] += values.transpose(3, 0, 1, 2)
        n[slot, lon] += 1
        totals += [b.vanished, b.vanished_step_fraction, *raw[-2:], dry]
    assert m+1 == BLOCKS and n.min() > 0 and np.all(n.sum(0) == BLOCKS)
    rates = np.diff(np.unwrap(np.array(clock)*np.pi/12))
    assert rates.min() > .05 and rates.max() < .07
    mean = phase.sum(0)/BLOCKS
    phase /= n[:, None, None, None, :]
    totals /= BLOCKS
    lw = np.average(totals[2], weights=origin['weight'])
    if case == 'control':
        assert not totals[2:4].any()
    else:
        assert 0 < lw < 30.
    path = W/f'water/{tag}.npz'
    with path.open('xb') as stream:
        np.savez(stream, **origin, **spells, fields=FIELDS, hours=HOURS, n=n, blocks=BLOCKS,
                 phase=phase.astype('f4'), mean=mean, vanished=totals[0], vanished_time=totals[1],
                 trace_top=totals[2], trace_surface=totals[3], first_step=start, hour0=clock)
    record = dict(schema='terluna.water-lock.year/1', year=year, case=case, blocks=BLOCKS, first_step=start,
                  checks_mm_day=errs, top_W_m2=float(lw), surface_W_m2=float(np.average(totals[3], weights=origin['weight'])),
                  source=sha(folder/f'year.{k}.json'), streams={p.name: sha(p) for p in sorted(source.glob('*.bin'))},
                  atlas=sha(path), code=sha(W/'atlas.py'), fields=FIELDS, minimum_samples=int(n.min()))
    save(path.with_suffix('.json'), record)
    print(tag, 'water balance', errs, 'trace gases W/m2', lw, flush=True)
    return record


if __name__ == '__main__':
    import sys
    reduce(sys.argv[1], int(sys.argv[2]))
