"""Build an offline view of the Terluna carbon calculations."""
from hashlib import sha256
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = ROOT/'research/studies/carbon_return'
TEMPLATE = HERE/'view.template'
DEST = ROOT/'research/runs/carbon_return/comparison.html'


def hash_of(path):
    return sha256(path.read_bytes()).hexdigest()


def render():
    docs = {}
    hashes = {}
    for name in ('return', 'response'):
        path = STUDY/(name+'.json')
        obj = json.loads(path.read_bytes())
        if obj['schema'] != 'terluna.research.carbon-'+('feedback' if name == 'response' else name)+'/1':
            raise ValueError('Check carbon product schema')
        for base, files in ((ROOT, obj['inputs']), (STUDY, obj['producer'])):
            for file, h in files.items():
                if hash_of(base/file) != h:
                    raise ValueError(f'Changed dependency {file}')
        docs[name] = obj
        hashes[str(path.relative_to(ROOT))] = hash_of(path)
    for f in (TEMPLATE, Path(__file__).resolve()):
        hashes[str(f.relative_to(ROOT))] = hash_of(f)
    return TEMPLATE.read_text().replace('%%SOURCE%%',json.dumps(hashes,indent=2)).replace(
        '%%MODEL%%',json.dumps(docs,separators=(',',':')).replace('<',r'\u003c'))


if __name__ == '__main__':
    DEST.parent.mkdir(parents=True,exist_ok=True)
    DEST.write_text(render())
    print(DEST)
