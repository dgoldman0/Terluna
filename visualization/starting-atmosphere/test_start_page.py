"""Compare every embedded case and file identity with the study products."""
import importlib.util
import json
from pathlib import Path

build = Path(__file__).with_name('build_view.py')
spec = importlib.util.spec_from_file_location('starting_view',build)
viewer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(viewer)


def test_product_identity():
    html = viewer.page()
    records,_ = json.JSONDecoder().raw_decode(html.split('const [data,bound]=')[1])
    for name,obj in zip(('starting','intervention'),records,strict=True):
        file = viewer.STUDY/(name+'.json')
        assert obj == json.loads(file.read_bytes())
        assert viewer.digest(file) in html
    assert '%%' not in html and 'script src=' not in html
    for file in (build,viewer.TEMPLATE):
        assert viewer.digest(file) in html


def test_chart_range():
    data = json.loads((viewer.STUDY/'starting.json').read_bytes())
    for case in data['comparisons'].values():
        for row in case['runs'].values():
            for p in row['policies'].values():
                for end in (10000,100000):
                    last = p['series'][str(end)]
                    assert all(1.75 < v['change_C'] <= last['change_C']+1.e-10
                               for t,v in p['series'].items() if int(t) <= end)
