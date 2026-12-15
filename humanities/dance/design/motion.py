"""The motion toolkit's operations: a choreography for one dancer written as a score.

A choreography document builds a Score: the units of the dance in order, each from the vocabulary with its own
values, and the shapes the document designs for itself beyond the vocabulary's named ones. `Score.phrase()` hands the
score to the grammar, which places the units, adds the linking steps a dancer would use, and times everything by the
physics; the motion engine solves the phrase from there (humanities/dance/motion/realise.py).

Operations: `lead_in` (a composed phrase's opening, to enter from), `unit` (any unit of the vocabulary, with its
values checked against the vocabulary's own ranges), `shape` (a new shape of the arms, torso, head, legs or feet, by
joint angles, which units placed after it may name), and two that carry the upper body on its own track over
whatever the feet do: `gesture` (the arms, the torso or the head through named shapes at stated times) and
`hand_path` (each arm through directions in space given outright, with no shape named). A track's times count from
the start of the unit placed before it, so that an edit earlier in the score moves the gesture with its step.
"""
from __future__ import annotations

import copy
from dataclasses import dataclass, field

from humanities.dance import grammar as gr

from . import document as dd

REGIONS = ('arms', 'torso', 'head', 'legs', 'feet')
LEAD_INS = {'under_the_canopy': 'Under the Canopy up to its carve, the landing its whirl is entered from'}


@dataclass
class Score:
    name: str
    items: list = field(default_factory=list)                 # (unit id, side, values), as the grammar's motifs are
    shapes: dict = field(default_factory=lambda: {r: {} for r in REGIONS})
    tracks: list = field(default_factory=list)                # gestures over the footwork, timed from a unit's start

    def known(self, region):
        return set(gr.POSES['regions'][region]) | set(self.shapes[region])

    def install_shapes(self):
        """Give the grammar this score's own shapes. A name the vocabulary has may not be given a different shape."""
        for region, shapes in self.shapes.items():
            have = gr.POSES['regions'][region]
            for name, shape in shapes.items():
                if name in have and have[name]['joints'] != shape['joints']:
                    raise dd.DesignError(f'the shape {name} already exists with other joint angles')
                have[name] = copy.deepcopy(shape)

    def phrase(self):
        """The score placed by the grammar, with its tracks' times counted on from the units they are anchored to."""
        self.install_shapes()
        ph = gr.build(self.name, gr.motif(*[(u, s, dict(v)) for u, s, v in self.items]))
        own = [p for p in ph.placed if not p.connector]       # the grammar's linking steps are not the score's units
        if self.tracks and len(own) != len(self.items):
            raise dd.DesignError('the grammar placed the score in other units than it names, so its gestures '
                                 'cannot be timed from them')
        ph.tracks = []
        for tr in self.tracks:
            start = ph.placed[0].t0 if tr['unit'] is None else own[tr['unit']].t0
            keys = [(round(start + t, 6), name) for t, name in tr['keys']]
            if keys[-1][0] > ph.placed[-1].exit.t + 1e-6:
                raise dd.DesignError(f'a {tr["region"]} track runs to {keys[-1][0]:.2f} s, past the phrase\'s end at '
                                     f'{ph.placed[-1].exit.t:.2f} s')
            ph.tracks.append(dict(region=tr['region'], side=tr['side'], keys=keys, reach_s=tr['reach_s'],
                                  release_s=tr['release_s']))
        return ph


@dd.kind('choreography', 'A dance for one dancer, written as a score of units, shapes and gestures')
def new_score(doc):
    return Score(doc.name)


@dd.operation('choreography', 'lead_in', 'Begin with the opening of a composed phrase, to enter what follows as that phrase enters it.',
              phrase=dd.P('choice', 'the composed phrase whose opening is taken', choices=lambda: sorted(LEAD_INS)))
def lead_in(state, phrase):
    state.items += [(u, s, dict(v)) for u, s, v in gr.canopy_to_carve()]


def _joint_names(region):
    names = set()
    for shape in gr.POSES['regions'][region].values():
        names |= set(shape['joints'])
    return names


@dd.operation('choreography', 'shape',
              'Design a shape of one region of the body by joint angles, for units placed after it to name. Ball joints '
              '(shoulders, hips) take {"elev", "az", "twist"} in degrees; hinges take degrees. G is the gesture side '
              'and S the supporting side of the unit that uses the shape.',
              region=dd.P('choice', 'the region the shape belongs to', choices=list(REGIONS)),
              name=dd.P('text', 'the name units will use for it'),
              joints=dd.P('object', 'joint name to angle, as in vocabulary/poses.json'),
              about=dd.P('text', 'what the shape is for', default=''))
def shape(state, region, name, joints, about):
    allowed = _joint_names(region)
    wrong = sorted(set(joints) - allowed)
    if wrong:
        raise dd.DesignError(f'{region} has no joint named {", ".join(wrong)}; it has {", ".join(sorted(allowed))}')
    for joint, value in joints.items():
        if isinstance(value, dict):
            if set(value) - {'elev', 'az', 'twist'} or not all(isinstance(v, (int, float)) for v in value.values()):
                raise dd.DesignError(f'{joint}: a ball joint takes elev, az and twist in degrees')
        elif isinstance(value, bool) or not isinstance(value, (int, float)):
            raise dd.DesignError(f'{joint}: an angle in degrees is wanted, not {value!r}')
    if name in gr.POSES['regions'][region] and gr.POSES['regions'][region][name]['joints'] != joints:
        raise dd.DesignError(f'the vocabulary already has a {region} shape called {name}')
    state.shapes[region][name] = dict(origin=about or f'designed for {state.name}', joints=copy.deepcopy(joints))


def _check_unit_values(state, unit_id, values):
    spec = gr.UNITS[unit_id]['params']
    unknown = sorted(set(values) - set(spec))
    if unknown:
        raise dd.DesignError(f'{unit_id} takes no value named {", ".join(unknown)}; it takes {", ".join(spec) or "none"}')
    for k, v in values.items():
        s = spec[k]
        if 'min' in s and isinstance(v, (int, float)) and not isinstance(v, bool) and not s['min'] <= v <= s['max']:
            raise dd.DesignError(f'{unit_id}.{k}: {v} is outside {s["min"]} to {s["max"]}')
        if 'choices' in s and v not in s['choices']:
            raise dd.DesignError(f'{unit_id}.{k}: {v!r} is not one of {s["choices"]}')
        if k in ('path', 'arm_path') and v is not None:
            if not isinstance(v, list) or not v:
                raise dd.DesignError(f'{unit_id}.{k}: a list of arm shapes is wanted')
            missing = [a for a in v if a not in state.known('arms')]
            if missing:
                raise dd.DesignError(f'{unit_id}.{k}: no arm shape called {", ".join(missing)}; design it with a shape '
                                     f'operation first, or use one of the {len(state.known("arms"))} there are')


@dd.operation('choreography', 'unit',
              'Place a unit of the vocabulary next. The grammar adds whatever linking step the unit needs to be entered.',
              id=dd.P('choice', 'the unit (humanities/dance/vocabulary/units.json)', choices=lambda: sorted(gr.UNITS)),
              side=dd.P('choice', 'the gesture side', choices=['R', 'L'], default='R'),
              values=dd.P('object', "the unit's own values, by name; those left out take the vocabulary's defaults", default={}))
def unit(state, id, side, values):
    _check_unit_values(state, id, values)
    state.items.append((id, side, copy.deepcopy(values)))


def _add_track(state, region, side, keys, count_from, reach_s, release_s, hold):
    if count_from == 'unit' and not state.items:
        raise dd.DesignError("no unit is placed yet to count the times from; place one first, or count from the phrase's start")
    times = [t for t, _ in keys]
    if any(b <= a for a, b in zip(times, times[1:])):
        raise dd.DesignError('the keys are in order of time, each later than the one before')
    state.tracks.append(dict(region=region, side=side, keys=keys, reach_s=reach_s, release_s=None if hold else release_s,
                             unit=len(state.items) - 1 if count_from == 'unit' else None))


TRACK_VALUES = dict(
    count_from=dd.P('choice', "what the keys' seconds count from: the start of the unit placed last before this "
                    "operation, or the phrase's start", choices=['unit', 'phrase'], default='unit'),
    reach_s=dd.P('number', 'how long before the first key the region leaves what the footwork asks of it', unit='s',
                 default=0.4, least=0.0, most=3.0),
    release_s=dd.P('number', 'how long after the last key it takes to return to what the footwork asks', unit='s',
                   default=0.6, least=0.0, most=3.0),
    hold=dd.P('flag', "hold the last key to the phrase's end instead of returning", default=False))


@dd.operation('choreography', 'gesture',
              'Carry the arms, the torso or the head through named shapes at stated times, over whatever the feet do '
              'in the units those times fall in. Between keys the region blends from one shape to the next.',
              keys=dd.P('list', 'the keys in order, each [seconds, shape name]'),
              region=dd.P('choice', 'the region carried', choices=['arms', 'torso', 'head'], default='arms'),
              side=dd.P('choice', 'the gesture side the shapes are read with (their G)', choices=['R', 'L'], default='R'),
              **TRACK_VALUES)
def gesture(state, keys, region, side, count_from, reach_s, release_s, hold):
    for k, key in enumerate(keys):
        if not (isinstance(key, list) and len(key) == 2 and isinstance(key[0], (int, float))
                and not isinstance(key[0], bool) and isinstance(key[1], str)):
            raise dd.DesignError(f'keys[{k}]: a key is [seconds, shape name], not {key!r}')
        if key[1] not in state.known(region):
            raise dd.DesignError(f'keys[{k}]: no {region} shape called {key[1]}; design it with a shape operation '
                                 f'first, or use one of the {len(state.known(region))} there are')
    _add_track(state, region, side, [(float(t), name) for t, name in keys], count_from, reach_s, release_s, hold)


ARM_VALUES = dict(elev=(0.0, 180.0, None), az=(-90.0, 180.0, None), bend=(0.0, 150.0, 0.0), twist=(-90.0, 90.0, 0.0),
                  pronation=(-90.0, 90.0, 0.0))


@dd.operation('choreography', 'hand_path',
              'Carry each arm through directions in space at stated times, with no shape named. A key is [seconds, '
              '{"left": ARM, "right": ARM}]; an ARM is {"elev": degrees up from hanging (90 level, 180 overhead), '
              '"az": degrees round from straight ahead toward its own side (90 out to the side, negative across the '
              'body), "bend": elbow degrees, "twist", "pronation"}. An arm left out of a key keeps its last direction.',
              keys=dd.P('list', 'the keys in order, each [seconds, {"left": ARM, "right": ARM}]'),
              **TRACK_VALUES)
def hand_path(state, keys, count_from, reach_s, release_s, hold):
    last, named = {}, []
    for k, key in enumerate(keys):
        if not (isinstance(key, list) and len(key) == 2 and isinstance(key[0], (int, float))
                and not isinstance(key[0], bool) and isinstance(key[1], dict)):
            raise dd.DesignError(f'keys[{k}]: a key is [seconds, {{"left": ARM, "right": ARM}}], not {key!r}')
        if set(key[1]) - {'left', 'right'}:
            raise dd.DesignError(f'keys[{k}]: the arms are "left" and "right"')
        for arm, given in key[1].items():
            if not isinstance(given, dict) or set(given) - set(ARM_VALUES):
                raise dd.DesignError(f'keys[{k}].{arm}: an arm takes {", ".join(ARM_VALUES)}')
            full = {}
            for name, (least, most, default) in ARM_VALUES.items():
                v = given.get(name, default)
                if v is None:
                    raise dd.DesignError(f'keys[{k}].{arm}: {name} is needed, in degrees')
                if isinstance(v, bool) or not isinstance(v, (int, float)) or not least <= v <= most:
                    raise dd.DesignError(f'keys[{k}].{arm}.{name}: {v!r} is outside {least:g} to {most:g} degrees')
                full[name] = float(v)
            last[arm] = full
        if len(last) < 2:
            raise dd.DesignError(f'keys[{k}]: the first key gives both arms')
        # The gesture side is read as the right, so G is the right arm and S the left.
        joints = {}
        for letter, arm in (('G', 'right'), ('S', 'left')):
            a = last[arm]
            joints.update({f'{letter}_shoulder': dict(elev=a['elev'], az=a['az'], twist=a['twist']),
                           f'{letter}_elbow': a['bend'], f'{letter}_pronation': a['pronation']})
        name = f'path{len(state.tracks)}_{k}'
        state.shapes['arms'][name] = dict(origin=f'a hand path of {state.name}', joints=joints)
        named.append((float(key[0]), name))
    _add_track(state, 'arms', 'R', named, count_from, reach_s, release_s, hold)


def describe_unit(unit_id):
    """A unit of the vocabulary as the application describes it: what it is and the values it takes."""
    u = gr.UNITS[unit_id]
    return dict(unit=unit_id, name=u['name'], family=u['family'], about=u['description'], on_the_moon=u['lunar'],
                entered_from=u['entry'], left_in=u['exit'],
                values={k: {a: b for a, b in v.items()} for k, v in u['params'].items()})


def describe_shapes(region=None):
    regions = [region] if region else list(REGIONS)
    return {r: {name: s.get('origin', '') for name, s in sorted(gr.POSES['regions'][r].items())} for r in regions}


def solve(document, out_dir, maxiter=200, begin=None, begin_at=None, finish_s=1.0):
    """Solve a choreography document with the dancer's full dynamics (the dance environment; over two minutes for
    each second of dance on one core). Writes STEM.npz, STEM_report.json, a line for each window as it finishes
    (STEM_windows.jsonl) and a checkpoint a stopped solve resumes from, STEM being the document file's name. `begin`
    is the checkpoint of an earlier solve of a score that starts the same way: the solve then begins where the two
    part (or at or before `begin_at` seconds) and keeps the earlier motion before it. Returns what was written and
    the verdict of the motion's checks."""
    import json
    from pathlib import Path

    from humanities.dance.motion import realise as rl
    doc = dd.Document.load(document)
    if doc.kind != 'choreography':
        raise dd.DesignError(f'{document} is a {doc.kind}; a choreography is what is solved')
    ph = doc.build().phrase()
    out_dir, tag = Path(out_dir), Path(document).stem
    out_dir.mkdir(parents=True, exist_ok=True)
    log = out_dir / f'{tag}_windows.jsonl'
    if not (out_dir / f'{tag}_checkpoint.pkl').exists():
        log.write_text('')

    def hear(r):
        with open(log, 'a') as f:
            f.write(json.dumps(r) + '\n')
    prob, solver, _ = rl.realise(ph, out_dir=out_dir, tag=tag, windows=True, finish_s=finish_s, window_log=hear,
                                 maxiter=maxiter, checkpoint=out_dir / f'{tag}_checkpoint.pkl', begin=begin,
                                 begin_at=begin_at)
    meta = json.loads((out_dir / f'{tag}_report.json').read_text())['meta']
    return dict(document=doc.name, motion=str(out_dir / f'{tag}.npz'), seconds_of_dance=meta['span_s'][1],
                solve_s=round(prob.seconds, 1), iterations=int(solver.iter), begun_from=meta.get('begun_from'),
                checks=meta['checks'])
