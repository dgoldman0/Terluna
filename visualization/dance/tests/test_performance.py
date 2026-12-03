"""The performance runner builds in order, knows what a change makes stale, and queues work for the graphics card.

    python -m pytest visualization/dance/tests

No unit's real command runs here: the commands are replaced by one that writes the unit's outputs.
"""
import hashlib
import subprocess
import sys
import json
import threading
import time
from pathlib import Path

import numpy as np
import pytest

from visualization.dance import performance as P


def describe(tmp, **changes):
    """A small performance and its input files under tmp; returns the performance file's path."""
    tmp.mkdir(parents=True, exist_ok=True)
    for name in ('motion.npz', 'setup.npz', 'dancer.blend', 'palette.json', 'form.json'):
        if not (tmp / name).exists():
            (tmp / name).write_text(name)
    if not (tmp / 'costume.json').exists():
        (tmp / 'costume.json').write_text(json.dumps(dict(name='gown', body=dict(form='form.json'))))
    d = dict(schema=P.SCHEMA, name='piece', world='moon', motion='motion.npz', out='out',
             dancer=dict(blend='dancer.blend', setup='setup.npz'), costume='costume.json',
             hair=dict(style='curls', length=0.8, half_up=True),
             look=dict(light='dusk', exposure=-0.8, leggings=True),
             playblast=dict(views=[[119, 6.5], [209, 6.5]]),
             shots=dict(wide=dict(still=2.0, az=119, dist=5.5),
                        bare=dict(still=4.0, az=30, hair=False),
                        clip=dict(frames=[61, 313], preset='draft', az=119)))
    d.update(changes)
    path = tmp / 'piece.json'
    path.write_text(json.dumps(d))
    return path


@pytest.fixture
def built(tmp_path, monkeypatch):
    """A performance with every unit built by a stand-in, and the order the stand-in was called in."""
    calls = []

    def build(self, u):
        calls.append(u.name)
        if u.clear is not None:
            u.clear.mkdir(parents=True, exist_ok=True)
            (u.clear / 'piece__gown__00_skirt.npz').write_text(u.name)
        for p in u.outputs():
            Path(p).parent.mkdir(parents=True, exist_ok=True)
            Path(p).touch()

    monkeypatch.setattr(P.Performance, 'build', build)
    monkeypatch.setenv('TERLUNA_GPU_QUEUE', str(tmp_path / 'queue'))
    path = describe(tmp_path)
    P.Performance(path).run(to='review', shots='all', log=lambda s: None)
    return path, calls


def states(path, code=False):
    perf = P.Performance(path)
    return {n: perf.status(n, code)[0] for n in perf.units}, perf


def test_builds_every_unit_after_what_it_needs_and_then_nothing(built):
    path, calls = built
    assert calls == ['preview', 'look', 'hair', 'cloth', 'review', 'shot:wide', 'shot:bare', 'shot:clip']
    st, perf = states(path)
    assert set(st.values()) == {'built'}
    assert perf.run(to='review', shots='all', log=lambda s: None) == []


def test_the_default_target_stops_at_the_previews_playback(tmp_path, monkeypatch):
    path, calls = describe(tmp_path), []
    monkeypatch.setenv('TERLUNA_GPU_QUEUE', str(tmp_path / 'queue'))

    def build(self, u):
        calls.append(u.name)
        if u.clear is not None:
            u.clear.mkdir(parents=True, exist_ok=True)
            (u.clear / 'a.npz').write_text('')
        for p in u.outputs():
            Path(p).parent.mkdir(parents=True, exist_ok=True)
            Path(p).touch()
    monkeypatch.setattr(P.Performance, 'build', build)
    assert P.Performance(path).run(log=lambda s: None) == ['preview', 'look'] == calls


def test_a_change_of_look_makes_only_the_shots_stale(built):
    path, _ = built
    d = json.loads(path.read_text())
    d['look']['exposure'] = -0.5
    path.write_text(json.dumps(d))
    st, perf = states(path)
    assert {n for n, s in st.items() if s == 'stale'} == {'shot:wide', 'shot:bare', 'shot:clip'}
    assert perf.status('shot:wide')[1] == ['look']


def test_a_change_of_one_shot_makes_that_shot_stale(built):
    path, _ = built
    d = json.loads(path.read_text())
    d['shots']['wide']['az'] = 95
    path.write_text(json.dumps(d))
    st, _ = states(path)
    assert {n for n, s in st.items() if s != 'built'} == {'shot:wide'}


def test_a_costume_edit_spares_the_hair_and_a_body_file_counts_as_the_costume(built):
    path, _ = built
    cloth_side = {'preview', 'look', 'cloth', 'review', 'shot:wide', 'shot:bare', 'shot:clip'}
    costume = path.parent / 'costume.json'
    costume.write_text(costume.read_text() + ' ')
    st, perf = states(path)
    assert {n for n, s in st.items() if s == 'stale'} == cloth_side and st['hair'] == 'built'
    assert perf.status('cloth')[1] == ['costume'] and perf.status('review')[1] == ['cloth changed']
    perf.run(to='review', shots='all', log=lambda s: None)
    (path.parent / 'form.json').write_text('another form')
    st, perf = states(path)
    assert {n for n, s in st.items() if s == 'stale'} == cloth_side
    assert perf.status('preview')[1] == ['costume body form.json']


def test_a_change_of_hair_spares_the_cloth_and_the_shot_without_hair(built):
    path, _ = built
    d = json.loads(path.read_text())
    d['hair']['length'] = 0.45
    path.write_text(json.dumps(d))
    st, _ = states(path)
    assert {n for n, s in st.items() if s == 'stale'} == {'hair', 'review', 'shot:wide', 'shot:clip'}


def test_a_new_motion_makes_everything_stale(built):
    path, _ = built
    (path.parent / 'motion.npz').write_text('another motion')
    st, _ = states(path)
    assert set(st.values()) == {'stale'}


def test_a_unit_rebuilt_makes_what_was_drawn_from_it_stale(built):
    path, calls = built
    perf = P.Performance(path)
    time.sleep(0.01)
    assert perf.run(only='cloth', force=True, log=lambda s: None) == ['cloth']
    st, perf = states(path)
    assert {n for n, s in st.items() if s == 'stale'} == {'review', 'shot:wide', 'shot:bare', 'shot:clip'}
    assert perf.status('review')[1] == ['cloth rebuilt since']


def test_outputs_removed_are_missing(built):
    path, _ = built
    (path.parent / 'out' / 'hair.npz').unlink()
    st, _ = states(path)
    assert st['hair'] == 'missing' and st['cloth'] == 'built' and st['review'] == 'stale'


def test_changed_source_is_reported_and_rebuilds_only_when_asked(built):
    path, _ = built
    perf = P.Performance(path)
    state = json.loads(perf.state_path.read_text())
    name = next(iter(state['cloth']['code']))
    state['cloth']['code'][name] = 'as it was before an edit'
    perf.state_path.write_text(json.dumps(state))
    st, perf = states(path)
    assert st['cloth'] == 'built' and perf.code_changed('cloth') == [name]
    assert Path(name).name in perf.table()
    st, perf = states(path, code=True)
    assert st['cloth'] == 'stale' and st['review'] == 'stale' and st['hair'] == 'built'


def cloth_file(folder, costume, preview=False, motion='motion.npz', world='moon'):
    folder.mkdir(parents=True, exist_ok=True)
    meta = dict(costume=dict(sha256=hashlib.sha256(costume.read_bytes()).hexdigest(), preview=preview),
                motion=f'/elsewhere/{motion}', world=dict(name=world))
    np.savez(folder / 'piece__gown__00_skirt.npz', meta=json.dumps(meta))


def test_adopt_takes_a_run_made_from_the_same_costume_and_refuses_another(tmp_path, monkeypatch):
    path = describe(tmp_path)
    costume = tmp_path / 'costume.json'
    cloth_file(tmp_path / 'earlier', costume)
    perf = P.Performance(path)
    perf.adopt('cloth', tmp_path / 'earlier')
    st, perf = states(path)
    assert st['cloth'] == 'built' and 'adopted' in perf.table()
    assert (tmp_path / 'out' / 'cloth' / 'piece__gown__00_skirt.npz').exists()
    with pytest.raises(SystemExit, match='another costume'):          # a full run is not a preview
        P.Performance(path).adopt('preview', tmp_path / 'earlier')
    cloth_file(tmp_path / 'earth', costume, world='earth')
    with pytest.raises(SystemExit, match='world'):
        P.Performance(path).adopt('cloth', tmp_path / 'earth')
    costume.write_text(costume.read_text() + ' ')
    with pytest.raises(SystemExit, match='another costume'):
        P.Performance(path).adopt('cloth', tmp_path / 'earlier')


def test_adopt_checks_the_hair_run_against_the_description(tmp_path):
    path = describe(tmp_path)
    meta = dict(style='curls', length_m=0.8, half_up=dict(tie_rest=[0, 0, 0]), world=dict(name='moon'),
                motion='/elsewhere/motion.npz')
    np.savez(tmp_path / 'sim.npz', meta=json.dumps(meta))
    P.Performance(path).adopt('hair', tmp_path / 'sim.npz')
    assert states(path)[0]['hair'] == 'built'
    np.savez(tmp_path / 'loose.npz', meta=json.dumps(dict(meta, half_up=None)))
    with pytest.raises(SystemExit, match='was made with'):
        P.Performance(path).adopt('hair', tmp_path / 'loose.npz')


def test_a_setting_makes_a_variant_with_its_own_name_and_outputs(tmp_path):
    path = describe(tmp_path)
    base = P.Performance(path)
    (tmp_path / 'other.npz').write_text('another motion')
    v = P.Performance(path, settings=['name=variant', 'motion=other.npz', 'hair.length=0.45', 'out=out_variant',
                                      'shots.clip.frames=[61, 424]'])
    assert v.name == 'variant' and v.out == tmp_path / 'out_variant'
    assert v.d['hair']['length'] == 0.45 and v.d['shots']['clip']['frames'] == [61, 424]
    assert v.motion == tmp_path / 'other.npz'
    for unit in ('preview', 'cloth', 'hair', 'shot:clip'):
        assert v.units[unit].key != base.units[unit].key
    assert json.loads(path.read_text())['name'] == 'piece'                 # the file itself is untouched


def test_renderer_options_become_flags():
    base = Path('/somewhere')
    assert P.flags(dict(light='dusk', exposure=-0.8, leggings=True, yoke_cap=False, _note='x', bodice_shell='a,b'),
                   base) == ['--light', 'dusk', '--exposure', '-0.8', '--leggings', '--bodice-shell', 'a,b']
    assert P.flags(dict(palette='repo:visualization/dance/palettes/wine_veil.json'), base) == [
        '--palette', str(P.ROOT / 'visualization/dance/palettes/wine_veil.json')]
    assert P.shot_flags(dict(still=2.0, az=119, dist=5.5, follow='head')) == [
        '--stills-only', '--stills', '2', '--cam-az', '119', '--cam-dist', '5.5', '--cam-follow', 'head']
    assert P.shot_flags(dict(frames=[61, 313], preset='draft')) == ['--frames', '61:313', '--preset', 'draft']


def test_a_shots_command_names_the_cloth_the_hair_and_the_look(built):
    path, _ = built
    perf = P.Performance(path)
    cmd = [str(x) for x in perf.units['shot:wide'].commands()[0]]
    out = path.parent / 'out'
    assert cmd[cmd.index('--garment') + 1] == str(out / 'cloth' / 'piece__gown__00_skirt.npz')
    assert cmd[cmd.index('--hair-sim') + 1] == str(out / 'hair.npz') and '--leggings' in cmd
    assert '--hair-sim' not in [str(x) for x in perf.units['shot:bare'].commands()[0]]
    assert [Path(p).name for p in perf.units['shot:wide'].outputs()] == ['wide_t02.00.png']
    assert [Path(p).name for p in perf.units['shot:clip'].outputs()] == ['clip.mp4']


def test_the_card_is_held_by_one_job_at_a_time_in_order_of_arrival(tmp_path):
    spans, lock = {}, threading.Lock()

    def job(name, hold):
        with P.Slot(name, tmp_path / 'queue', poll=0.02):
            t0 = time.time()
            time.sleep(hold)
            with lock:
                spans[name] = (t0, time.time())

    threads = []
    for name, hold in (('first', 0.30), ('second', 0.10), ('third', 0.10)):
        threads.append(threading.Thread(target=job, args=(name, hold)))
        threads[-1].start()
        time.sleep(0.05)
    assert 'first' in P.queue_report(tmp_path / 'queue') and 'waiting: second' in P.queue_report(tmp_path / 'queue')
    for t in threads:
        t.join()
    assert spans['first'][1] <= spans['second'][0] and spans['second'][1] <= spans['third'][0]
    assert P.queue_report(tmp_path / 'queue') == 'on the card: nothing from this queue'


def test_the_gowns_performance_file_plans(tmp_path):
    perf = P.Performance(P.HERE / 'performances' / 'veil_gown_whirl.json', out=tmp_path / 'out')
    assert list(perf.units)[:5] == ['preview', 'look', 'hair', 'cloth', 'review']
    assert perf.wanted('look') == ['preview', 'look']
    assert perf.wanted(shots='wide2') == ['preview', 'look', 'hair', 'cloth', 'review', 'shot:wide2']
    assert perf.wanted(only='shot:clip') == ['hair', 'cloth', 'shot:clip']


def test_a_motion_that_fails_its_checks_is_not_dressed_unless_the_failure_is_the_study(tmp_path, monkeypatch):
    monkeypatch.setenv('TERLUNA_GPU_QUEUE', str(tmp_path / 'queue'))
    calls = []

    def build(self, u):
        calls.append(u.name)
        if u.clear is not None:
            u.clear.mkdir(parents=True, exist_ok=True)
            (u.clear / 'a.npz').write_text('')
        for p in u.outputs():
            Path(p).parent.mkdir(parents=True, exist_ok=True)
            Path(p).touch()
    monkeypatch.setattr(P.Performance, 'build', build)
    path = describe(tmp_path)

    def motion(**meta):
        np.savez(tmp_path / 'motion.npz', time=np.zeros(2), meta=np.array(json.dumps(meta)))

    said = []
    motion(kind='dynamic', checks=dict(verdict='fails', failing=[dict(check='apart', legs_apart_m=-0.057)]))
    assert P.Performance(path).motion_checks()['verdict'] == 'fails'
    with pytest.raises(SystemExit, match=r'motion.npz fails its checks \(check apart, legs_apart_m -0.057\)'):
        P.Performance(path).run(log=said.append)
    assert calls == []
    assert P.Performance(path, settings=['allow_failed_motion=true']).run(log=said.append) == ['preview', 'look']
    # A marginal motion and a sketch are dressed, and the log says what they are.
    for meta, line in ((dict(kind='dynamic', checks=dict(verdict='marginal', failing=[])), 'motion: dynamic, checks marginal'),
                       (dict(kind='sketch'), 'motion: sketch, checks unchecked')):
        motion(**meta)
        said.clear()
        P.Performance(path).run(log=said.append)
        assert said[0] == line


def test_a_command_run_inside_the_slot_does_not_queue_for_it_again(tmp_path, monkeypatch):
    monkeypatch.setenv('TERLUNA_GPU_QUEUE', str(tmp_path / 'queue'))
    inner = ('import sys; sys.path.insert(0, sys.argv[1]); from visualization.dance import performance as P\n'
             'with P.Slot("inside") as s: print("held by", __import__("os").environ[P.HELD], "waited", s.waited)')
    out = subprocess.run([sys.executable, P.__file__, 'slot', 'a job', '--', sys.executable, '-c', inner,
                          str(Path(P.__file__).parents[2])], capture_output=True, text=True, timeout=60)
    assert out.returncode == 0 and out.stdout.strip() == 'held by a job waited 0.0', out.stderr
    assert not list((tmp_path / 'queue').glob('waiting_*')) and not (tmp_path / 'queue' / 'holder.json').exists()
