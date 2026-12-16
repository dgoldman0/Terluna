"""Validate the offline budget comparison against its source."""
import importlib.util
import json
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location('emissions_page', Path(__file__).with_name('build_emissions.py'))
view = importlib.util.module_from_spec(spec)
spec.loader.exec_module(view)


def test_product():
    page = view.render()
    text = page.split('<script id="payload" type="application/json">')[1].split('</script>')[0]
    result = json.loads(text)
    assert result == json.loads(view.PRODUCT.read_bytes())
    for source in (view.PRODUCT, view.TEMPLATE, Path(view.__file__)):
        assert view.digest(source) in page
    assert '%%' not in page
    code = page.split('</script>')[1]
    for r in result['decadal']:
        for gas in ('methane', 'nitrous'):
            for key in r[gas]['cases']:
                assert key+':"' in code


def test_changed_source(tmp_path, monkeypatch):
    record = json.loads(view.PRODUCT.read_bytes())
    record['producer']['budget.py'] = 'changed'
    p = tmp_path/'changed.json'
    p.write_text(json.dumps(record))
    monkeypatch.setattr(view, 'PRODUCT', p)
    with pytest.raises(ValueError, match='budget.py'):
        view.render()
