"""Render a self-contained explorer for the initial polar cover experiments."""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = ROOT/'research/studies/initial_cover'
OUT = ROOT/'research/runs/initial_cover/comparison.html'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def render():
    source = STUDY/'initial_cover.json'
    result = json.loads(source.read_text())
    if result['schema'] != 'terluna.research.initial-cover/1':
        raise ValueError('Unsupported initial cover product')
    for filename, expected in result['producer'].items():
        if sha(STUDY/filename) != expected:
            raise ValueError(f'Model source changed for {filename}')
    if sha(STUDY/'cover_inputs.json') != result['inputs_sha256'] or sha(STUDY/'regional.npz') != result['regional_sha256']:
        raise ValueError('Initial cover inputs changed')
    template = HERE/'comparison.template'
    provenance = {path.name: sha(path) for path in (source, Path(__file__), template)}
    data = json.dumps(dict(result=result, hashes=provenance), ensure_ascii=False).replace('<', r'\u003c')
    return template.read_text().replace('/*PRODUCT*/', data)


if __name__ == '__main__':
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(render())
    print(OUT)
