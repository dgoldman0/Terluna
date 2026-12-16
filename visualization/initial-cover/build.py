"""Build the offline initial cover and lake ice comparisons from study products."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = ROOT/'research/studies/initial_cover'
OUT = ROOT/'research/runs/initial_cover/comparison.html'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def page(name, schema, sources, template):
    source = STUDY/name
    result = json.loads(source.read_text())
    if result['schema'] != schema:
        raise ValueError(f'Unexpected product in {name}')
    for filename, expected in result['producer'].items():
        if sha(STUDY/filename) != expected:
            raise ValueError(f'Model source changed for {filename}')
    for filename, key in sources.items():
        if sha(STUDY/filename) != result[key]:
            raise ValueError(f'Input changed for {filename}')
    template = HERE/template
    provenance = {path.name: sha(path) for path in (source, Path(__file__), template)}
    data = json.dumps(dict(result=result, hashes=provenance), ensure_ascii=False).replace('<', r'\u003c')
    return template.read_text().replace('/*PRODUCT*/', data)


def render():
    return page('initial_cover.json', 'terluna.research.initial-cover/1',
                {'cover_inputs.json': 'inputs_sha256', 'regional.npz': 'regional_sha256'},
                'comparison.template')


def persistence():
    return page('persistence.json', 'terluna.research.ice-persistence/1',
                {'paired_sources.json': 'sources_sha256', 'paired_fields.npz': 'fields_sha256'},
                'persistence.template')


if __name__ == '__main__':
    OUT.parent.mkdir(parents=True, exist_ok=True)
    for path, html in [(OUT, render()), (OUT.with_name('persistence.html'), persistence())]:
        path.write_text(html)
        print(path)
