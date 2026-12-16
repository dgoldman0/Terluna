"""Check provenance, chart bounds and exact round trips through the page."""
import importlib.util
import json
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location('greenhouse_page', Path(__file__).with_name('build_comparison.py'))
view = importlib.util.module_from_spec(spec)
spec.loader.exec_module(view)


def test_product():
    page = view.render()
    raw = page.split('<script id="payload" type="application/json">')[1].split('</script>')[0]
    result = json.loads(raw)
    assert result == json.loads(view.PRODUCT.read_bytes())
    for source in (view.PRODUCT, view.TEMPLATE, Path(view.__file__)):
        assert view.digest(source) in page
    assert '%%' not in page
    scenarios = result['methane']['scenarios'] | result['methane']['other_soil_rates']
    limits = [v['ppm'] for v in scenarios['aggregate']['limits']]
    for scenario in scenarios.values():
        assert limits == [v['ppm'] for v in scenario['limits']]
    profiles = [r['cases'] for r in result['profiles']] + list(result['measured'].values())
    for cases in profiles:
        for ppm in limits + [1.01, 1.75]:
            item, = [r for r in cases if round(r['ch4_ppm'], 2) == ppm
                     and r['n2o_ppm'] == result['design_ppm'][1]]
            assert 0 <= item['recent_rate_K'] <= 5
            assert 0 <= min(item['equivalent_K']) <= max(item['equivalent_K']) <= 5


def test_changed_parent(tmp_path, monkeypatch):
    changed = json.loads(view.PRODUCT.read_bytes())
    changed['producer']['summarize.py'] = 'changed'
    path = tmp_path/'changed.json'
    path.write_text(json.dumps(changed))
    monkeypatch.setattr(view, 'PRODUCT', path)
    with pytest.raises(ValueError, match='summarize.py'):
        view.render()
