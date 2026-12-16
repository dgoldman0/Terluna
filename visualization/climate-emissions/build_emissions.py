"""Render the cooler climate emissions study as a self-contained page, offline."""
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = ROOT/'research/studies/climate_emissions'
PRODUCT = STUDY/'emission_budget.json'
TEMPLATE = HERE/'view.template'
PAGE = ROOT/'research/runs/climate_emissions/comparison.html'


def digest(file):
    return sha256(file.read_bytes()).hexdigest()


def render():
    raw = PRODUCT.read_bytes()
    data = json.loads(raw)
    if data['schema'] != 'terluna.research.climate-emissions/1':
        raise ValueError('Unknown study format')
    for folder, records in ((STUDY, data['producer']), (ROOT, data['inputs'])):
        for name, expected in records.items():
            if digest(folder/name) != expected:
                raise ValueError(f'Regenerate the study after reviewing changes to {name}')
    hashes = {str(f.relative_to(ROOT)): digest(f) for f in (Path(__file__).resolve(), TEMPLATE)}
    hashes[str(PRODUCT.relative_to(ROOT))] = sha256(raw).hexdigest()
    html = TEMPLATE.read_text().replace('%%HASHES%%', json.dumps(hashes, indent=2))
    return html.replace('%%DATA%%', raw.decode().replace('<', r'\u003c'))


if __name__ == '__main__':
    page = render()
    PAGE.parent.mkdir(parents=True, exist_ok=True)
    PAGE.write_text(page)
    print(PAGE)
