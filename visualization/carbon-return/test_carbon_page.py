"""Verify the offline comparison embeds the checked numerical records unchanged."""
import importlib.util
import json
from pathlib import Path

path = Path(__file__).with_name('build_carbon.py')
spec = importlib.util.spec_from_file_location('carbon_view', path)
page = importlib.util.module_from_spec(spec)
spec.loader.exec_module(page)


def test_data_and_fingerprints():
    html = page.render()
    rows, _ = json.JSONDecoder().raw_decode(html.split('const model=')[1])
    for key, data in rows.items():
        file = page.STUDY/(key+'.json')
        assert data == json.loads(file.read_bytes())
        assert page.hash_of(file) in html
    for f in path, page.TEMPLATE:
        assert page.hash_of(f) in html
    assert '%%' not in html
    assert 'script src=' not in html


def test_plotted_limits():
    cases = json.loads((page.STUDY/'response.json').read_bytes())['runs']
    for v in cases.values():
        for row in v.values():
            for p in row['series'].values():
                assert -1 <= p['change_C'] <= 5 and 0 <= p['co2'] <= 415
    for c in json.loads((page.STUDY/'return.json').read_bytes())['cases']:
        displayed = ('faster','slower','complete','fast_shallow','slow_deep','cool_fit','spatial_fit',
                     'half_supply','double_supply','no_burial')
        assert max(c['sensitivity'][key]['at_9000'] for key in displayed) <= 175
        assert c['paths']['supply']['series']['9000']['annual_Mt'] <= 175
