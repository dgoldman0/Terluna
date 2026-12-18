"""Write an offline viewer from a checked Terluna water atlas."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import zlib

import numpy as np

HERE = Path(__file__).resolve().parent


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def pack(values):
    """Encode one array of little-endian floats and check exact decoding."""
    original = np.ascontiguousarray(values, dtype='<f4')
    encoded = base64.b64encode(zlib.compress(original.tobytes(), 2))
    decoded = np.frombuffer(zlib.decompress(base64.b64decode(encoded)), '<f4')
    np.testing.assert_array_equal(decoded, original.ravel())
    return encoded.decode('ascii')


def build(product, output):
    receipt = json.loads(product.with_suffix('.json').read_bytes())
    checksum = receipt.pop('sha256')
    if digest(product) != checksum or receipt['schema'] != 'terluna.water-lock.atlas/1':
        raise ValueError('Unexpected schema or changed atlas')
    with np.load(product, allow_pickle=False) as f:
        if json.loads(str(f['metadata'])) != receipt:
            raise ValueError('The embedded and external records differ')
        fields = f['fields'].tolist()
        phase = f['phase']
        assert phase.shape == (24, len(fields), 15, 32, 64)
        assert np.isfinite(phase).all() and np.isfinite(f['mean']).all()
        assert f['hours'] == 6.5 and np.all(f['n'].sum(0) == f['blocks'])
        frames = [pack(f['mean'])]+[pack(block) for block in phase]
        static = {key: pack(f[key]) for key in ('elevation_m', 'land', 'longest', 'starts', 'vanished',
                                               'vanished_time', 'trace_top', 'trace_surface')}
        info = dict(source=checksum, temperature=receipt['temperature_K'], years=receipt['coupled_years'],
                    case=receipt['case'], net=receipt['net_W_m2'], inputs=receipt['years'], fields=fields,
                    blocks=int(f['blocks']), counts=f['n'].tolist(), lat=f['lat_deg'].tolist(),
                    lon=f['lon_deg'].tolist(), static=static, frames=frames, clock=float(f['hours']),
                    viewer=digest(HERE/'atlas_view.html'), builder=digest(Path(__file__)))
    text = (HERE/'atlas_view.html').read_text()
    assert text.count('/*BUNDLE*/') == 1
    output.write_text(text.replace('/*BUNDLE*/', json.dumps(info, allow_nan=False, separators=(',', ':'))))
    print(output, output.stat().st_size, digest(output))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('input', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    build(a.input, a.output)
