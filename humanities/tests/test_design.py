"""Design documents: a design is its operations, checked as they are added, replayed to build it, and comparable."""
import json

import pytest

import humanities.dance.design  # noqa: F401  (registers the kinds of design)
from humanities.dance import grammar as gr
from humanities.dance.design import __main__ as cli, document as dd
from humanities.dance.veil import figures as vf

WHIRL = dict(revolutions=3, rev_per_s=0.45)


def score(*ops):
    doc = dd.Document('choreography', 'a test dance')
    for op, values in ops:
        doc.add(op, **values)
    return doc


def test_the_application_describes_what_can_be_designed():
    kinds = dd.describe()['kinds']
    assert set(kinds['choreography']['operations']) >= {'lead_in', 'unit', 'shape'}
    unit = dd.describe('choreography', 'unit')
    assert unit['values']['id']['required'] and 'whirl' in unit['values']['id']['choices']
    assert unit['values']['side'] == dict(type='choice', about='the gesture side', default='R', choices=['R', 'L'])
    assert [o['operation'] for o in dd.describe('choreography')['operations']] == [
        'lead_in', 'shape', 'unit', 'gesture', 'hand_path']
    with pytest.raises(dd.DesignError, match='no kind of design called gown'):
        dd.describe('gown')


def test_an_operation_is_checked_when_it_is_added_and_a_refusal_says_what_is_allowed():
    doc = score()
    with pytest.raises(dd.DesignError, match="no operation 'leap'; it has lead_in, shape, unit"):
        doc.add('leap')
    with pytest.raises(dd.DesignError, match='unit needs a value for id'):
        doc.add('unit')
    with pytest.raises(dd.DesignError, match="'whril' is not one of the .* choices; nearest: whirl"):
        doc.add('unit', id='whril')
    with pytest.raises(dd.DesignError, match='takes no value named speed'):
        doc.add('unit', id='whirl', speed=2)
    with pytest.raises(dd.DesignError, match='an object of named values is wanted'):
        doc.add('unit', id='whirl', values=3)
    assert doc.ops == []                                             # nothing refused was kept
    doc.add('unit', id='whirl', values=dict(WHIRL))
    for values, why in ((dict(revolutions=1), 'whirl.revolutions: 1 is outside 2 to 30'),
                        (dict(turns=3), 'whirl takes no value named turns'),
                        (dict(arm_path=['veil_wide', 'veil_wings']), 'no arm shape called veil_wings')):
        doc.change(0, values=values)                                 # a unit's own values are checked when it is built
        with pytest.raises(dd.DesignError, match=why):
            doc.build()
    doc.change(0, values=dict(WHIRL))
    assert doc.build().items == [('whirl', 'R', WHIRL)]


def test_a_document_designs_its_own_shapes_for_the_units_after_it():
    reach = dict(G_shoulder=dict(elev=100, az=60, twist=0), S_shoulder=dict(elev=70, az=110, twist=0), G_elbow=0, S_elbow=0)
    doc = score(('shape', dict(region='arms', name='test_veil_reach', joints=reach, about='one arm ahead, one behind')),
                ('unit', dict(id='whirl', values=dict(WHIRL, arm_path=['test_veil_reach']))))
    state = doc.build()
    assert state.shapes['arms']['test_veil_reach']['joints'] == reach
    ph = state.phrase()
    turn = next(q for p in ph.placed if p.unit == 'whirl' for q in p.phases if q['kind'] == 'turn')
    assert [s['arms'] for s in turn['shapes']] == ['test_veil_reach']
    assert gr.POSES['regions']['arms']['test_veil_reach']['joints'] == reach       # the grammar has it now
    # used before it is designed, or designed with a joint the region has not, it is refused
    with pytest.raises(dd.DesignError, match='operation 0 .unit.: whirl.arm_path: no arm shape called test_veil_later'):
        score(('unit', dict(id='whirl', values=dict(WHIRL, arm_path=['test_veil_later'])))).build()
    with pytest.raises(dd.DesignError, match='arms has no joint named G_knee'):
        score(('shape', dict(region='arms', name='test_wrong', joints=dict(G_knee=20)))).build()
    with pytest.raises(dd.DesignError, match='already has a arms shape called second'):
        score(('shape', dict(region='arms', name='second', joints=dict(G_elbow=90)))).build()


def test_a_design_can_be_edited_at_any_step_undone_saved_and_compared(tmp_path):
    doc = score(('lead_in', dict(phrase='under_the_canopy')), ('unit', dict(id='whirl', values=dict(WHIRL))))
    doc.add('unit', id='port_de_bras', values=dict(seconds=2.0, path=['second', 'bras_bas']), note='the arms down')
    assert [u for u, _, _ in doc.build(upto=1).items] == [u for u, _, _ in gr.canopy_to_carve()]
    other = dd.Document(doc.kind, 'a second dance', ops=[dict(e) for e in doc.ops])
    other.change(1, values=dict(WHIRL, arm_path=['veil_wide']))
    other.add('unit', id='pirouette', at=2)
    changes = dd.diff(doc, other)
    assert changes[0] == dict(change='unit', at=[1, 1], values=dict(values=[WHIRL, dict(WHIRL, arm_path=['veil_wide'])]))
    assert changes[1] == dict(added=dict(op='unit', id='pirouette'), at=2) and len(changes) == 2
    assert dd.diff(doc, doc) == []
    assert other.remove(2)['id'] == 'pirouette' and other.remove()['id'] == 'port_de_bras' and len(other.ops) == 2
    doc.save(tmp_path / 'dance.json')
    again = dd.Document.load(tmp_path / 'dance.json')
    assert again.ops == doc.ops and again.name == doc.name
    assert again.listing().splitlines()[3].endswith('# the arms down')
    (tmp_path / 'not.json').write_text(json.dumps(dict(schema='something/1')))
    with pytest.raises(dd.DesignError, match='a design document has schema'):
        dd.Document.load(tmp_path / 'not.json')


def test_the_veil_figures_are_documents_and_place_as_the_composed_phrase_does():
    assert list(vf.FIGURES) == list(vf.ORDER)
    doc = vf.FIGURES['wide']['document']
    assert [e['op'] for e in doc.ops] == ['lead_in', 'unit', 'unit'] and doc.ops[1]['values']['arm_path'] == ['veil_wide']
    ph, composed = vf.phrase('as_composed'), gr.canopy_and_salto()
    k = next(i for i, p in enumerate(composed.placed) if p.unit == 'whirl')
    assert [(p.unit, p.side, round(p.t0, 3), round(p.duration, 3)) for p in ph.placed[:k + 1]] == \
        [(p.unit, p.side, round(p.t0, 3), round(p.duration, 3)) for p in composed.placed[:k + 1]]


def test_the_command_line_builds_a_document_step_by_step(tmp_path, capsys):
    f = str(tmp_path / 'dance.json')
    assert cli.main(['new', 'choreography', 'a dance made by commands', f]) == 0
    assert cli.main(['add', f, 'unit', 'id=whirl', 'values={"revolutions": 3, "rev_per_s": 0.45}']) == 0
    assert cli.main(['add', f, 'unit', 'id=port_de_bras', 'side=L', '--note', 'to finish']) == 0
    assert cli.main(['add', f, 'unit', 'id=whirl', 'values={"revolutions": 1}']) == 2          # refused, and not kept
    assert 'refused: operation 2 (unit): whirl.revolutions: 1 is outside 2 to 30' in capsys.readouterr().err
    assert cli.main(['change', f, '0', 'side=L']) == 0
    assert [e.get('side') for e in dd.Document.load(f).ops] == ['L', 'L']
    capsys.readouterr()
    assert cli.main(['check', f]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out['builds'] and [p['unit'] for p in out['placed'] if not p['link']] == ['whirl', 'port_de_bras']
    assert out['seconds'] == pytest.approx(sum(p['seconds'] for p in out['placed']), abs=0.05)
    assert cli.main(['remove', f]) == 0 and len(dd.Document.load(f).ops) == 1
    assert cli.main(['units', 'whirl']) == 0 and cli.main(['shapes', 'arms']) == 0 and cli.main(['describe']) == 0
    assert cli.main(['units', 'whril']) == 2


def test_gestures_and_hand_paths_ride_over_the_footwork_timed_from_the_unit_before_them():
    level = dict(elev=90, az=88)
    doc = score(('unit', dict(id='weight_shift')), ('unit', dict(id='plie_rise', values=dict(depth_m=0.12))),
                ('gesture', dict(keys=[[0.2, 'veil_wide'], [1.0, 'high_v']])),
                ('hand_path', dict(keys=[[0.1, dict(left=level, right=dict(elev=150, az=30, bend=20))],
                                         [0.9, dict(right=level)]], hold=True)),
                ('gesture', dict(region='head', keys=[[1.0, 'lifted']], count_from='phrase', side='L')))
    state = doc.build()
    ph = state.phrase()
    start = next(p.t0 for p in ph.placed if p.unit == 'plie_rise')
    arms, path, head = ph.tracks
    assert arms == dict(region='arms', side='R', keys=[(round(start + 0.2, 6), 'veil_wide'), (round(start + 1.0, 6), 'high_v')],
                        reach_s=0.4, release_s=0.6)
    assert [t for t, _ in path['keys']] == [round(start + 0.1, 6), round(start + 0.9, 6)] and path['release_s'] is None
    assert head['keys'] == [(round(ph.placed[0].t0 + 1.0, 6), 'lifted')] and head['side'] == 'L'
    # A hand path's keys are shapes of its own, the right arm the gesture side; an arm left out keeps its direction.
    first, second = (gr.POSES['regions']['arms'][name]['joints'] for _, name in path['keys'])
    assert first['G_shoulder'] == dict(elev=150.0, az=30.0, twist=0.0) and first['G_elbow'] == 20.0
    assert first['S_shoulder'] == second['S_shoulder'] == second['G_shoulder'] == dict(elev=90.0, az=88.0, twist=0.0)
    # Refusals say what is wrong.
    for op, values, why in (
            ('gesture', dict(keys=[[0.2, 'veil_wyde']]), 'no arms shape called veil_wyde'),
            ('gesture', dict(keys=[[0.5, 'second'], [0.5, 'high_v']]), 'in order of time'),
            ('gesture', dict(keys=[['soon', 'second']]), r'a key is \[seconds, shape name\]'),
            ('hand_path', dict(keys=[[0.0, dict(left=level)]]), 'the first key gives both arms'),
            ('hand_path', dict(keys=[[0.0, dict(left=level, right=dict(elev=200, az=0))]]), 'outside 0 to 180 degrees'),
            ('hand_path', dict(keys=[[0.0, dict(left=level, right=dict(az=0))]]), 'elev is needed')):
        bad = score(('unit', dict(id='weight_shift')), (op, values))
        with pytest.raises(dd.DesignError, match=why):
            bad.build()
    with pytest.raises(dd.DesignError, match='no unit is placed yet'):
        score(('gesture', dict(keys=[[0.2, 'second']]))).build()
    late = score(('unit', dict(id='weight_shift')), ('gesture', dict(keys=[[60.0, 'second']])))
    with pytest.raises(dd.DesignError, match="past the phrase's end"):
        late.build().phrase()


def test_the_scores_kept_with_the_dance_build_and_place():
    from pathlib import Path
    scores = sorted((Path(gr.__file__).parent / 'scores').glob('*.json'))
    assert {p.stem for p in scores} >= {'veil_solo', 'whirl_once', 'whirl_and_back'}
    for path in scores:
        ph = dd.Document.load(path).build().phrase()
        assert ph.placed and ph.duration > 5.0, path.name
    solo = dd.Document.load(scores[[p.stem for p in scores].index('veil_solo')]).build().phrase()
    (track,) = solo.tracks
    waltz = [p for p in solo.placed if p.unit == 'waltz_balance']
    whirl = next(p for p in solo.placed if p.unit == 'whirl')
    # The sweeps run over the waltz steps and end, arms wide, as the first whirl is prepared.
    assert track['keys'][0][0] == pytest.approx(waltz[0].t0, abs=1e-6)
    assert track['keys'][-1][0] == pytest.approx(whirl.t0, abs=1e-6) and len(track['keys']) == 7
