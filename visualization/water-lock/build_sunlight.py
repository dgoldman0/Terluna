"""Build a small index of the full-light water maps and annual energy budgets."""
import argparse
import hashlib
import json
from pathlib import Path


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def build(root, last):
    here = Path(__file__).resolve().parent
    path = root/f'energy{last}.json'
    history = json.loads(path.read_bytes())
    assert history['schema'] == 'terluna.water-lock.series/1'
    runs = root/f'full_light{last}.json'
    assert digest(runs) == history['full_light']
    data = json.loads(runs.read_bytes())
    assert data['schema'] == 'terluna.water-lock.full-light/1'
    for group in data['windows']:
        end = group['last']
        assert digest(root/f'sky{end}.html') == group['viewer']
        assert digest(root/f'sky{end}.npz') == group['atlas']
    page = here/'full_sun_view.html'
    bundle = dict(data=data, history=history, history_sha=digest(path), template=digest(page),
                  builder=digest(Path(__file__)))
    if last == 129:
        check = root/'clear_columns.json'
        comparison = json.loads(check.read_bytes())
        assert comparison['schema'] == 'terluna.water-lock.clear-columns/1'
        row = comparison['rows'][-1]
        assert row['year'] == last and row['reduction'] == history['years'][-1]['weather']
        assert row['ppm'] == history['years'][-2]['ppm']
        assert abs(row['model'][0] - row['direct'][0] - row['error'][0]) < 1.e-9
        bundle.update(column=row, column_sha=digest(check))
    output = root/'sunlight.html'
    output.write_text(page.read_text().replace('/*RECORDS*/', json.dumps(bundle, allow_nan=False)))
    print(output, output.stat().st_size, digest(output))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path)
    p.add_argument('last', type=int)
    a = p.parse_args()
    build(a.archive, a.last)
