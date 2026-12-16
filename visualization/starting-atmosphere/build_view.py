"""Package the two verified study products and a self-contained comparison for local viewing."""
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
STUDY = ROOT/'research/studies/starting_atmosphere'
TEMPLATE = HERE/'view.template'
DEST = ROOT/'research/runs/starting_atmosphere/comparison.html'


def digest(f):
    return sha256(f.read_bytes()).hexdigest()


def page():
    research = STUDY/'starting.json'
    bound = STUDY/'intervention.json'
    data = json.loads(research.read_bytes())
    policy = json.loads(bound.read_bytes())
    if (data['schema'] != 'terluna.research.starting-atmosphere/1'
            or policy['schema'] != 'terluna.research.starting-intervention/1'
            or policy['input'] != digest(research)
            or policy['producer'] != digest(STUDY/'intervention.py')):
        raise ValueError('Mismatched policy and gas calculations')
    for folder, items in ((ROOT,data['inputs']),(STUDY,data['producer'])):
        for k,h in items.items():
            if digest(folder/k) != h:
                raise ValueError('Changed input '+k)
    hashes = {str(f.relative_to(ROOT)):digest(f) for f in (research,bound,TEMPLATE,Path(__file__).resolve())}
    embed = json.dumps([data,policy],separators=(',',':')).replace('<',r'\u003c')
    return TEMPLATE.read_text().replace('%%SOURCE%%',json.dumps(hashes,indent=2)).replace('%%DATA%%',embed)


if __name__ == '__main__':
    DEST.parent.mkdir(exist_ok=True,parents=True)
    DEST.write_text(page())
    print(DEST)
