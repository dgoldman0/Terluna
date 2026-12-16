"""The offline viewer must carry the complete signed series and its provenance."""
import json
from pathlib import Path
import runpy


def test_data_round_trip():
    folder = Path(__file__).resolve().parent
    viewer = runpy.run_path(str(folder/'build.py'))
    html = viewer['render']()
    assert '/*PRODUCT*/' not in html
    payload = json.loads(html.split('const product=', 1)[1].split(';\nconst data=', 1)[0])
    source = viewer['STUDY']/'initial_cover.json'
    assert payload['result'] == json.loads(source.read_text())
    for path in (source, folder/'build.py', folder/'comparison.template'):
        assert payload['hashes'][path.name] == viewer['sha'](path)
    for key in payload['result']['cooling']:
        assert f"{key}:'" in html


def test_persistence_round_trip():
    folder = Path(__file__).resolve().parent
    viewer = runpy.run_path(str(folder/'build.py'))
    html = viewer['persistence']()
    assert '/*PRODUCT*/' not in html
    payload = json.loads(html.split('const product=', 1)[1].split(';\nconst data=', 1)[0])
    source = viewer['STUDY']/'persistence.json'
    assert payload['result'] == json.loads(source.read_text())
    for path in (source, folder/'build.py', folder/'persistence.template'):
        assert payload['hashes'][path.name] == viewer['sha'](path)
    for field in ('end_m', 'ice_m', 'lake_C', 'covered_pct', 'melt_W_m2', 'snow_mm', 'global_C',
                  'region_W_m2.net_to_space', 'region_W_m2.reflected'):
        assert f'value="{field}"' in html
