"""The motion toolkit's operations: a choreography for one dancer written as a score.

A choreography document builds a Score: the units of the dance in order, each from the vocabulary with its own
values, and the shapes the document designs for itself beyond the vocabulary's named ones. `Score.phrase()` hands the
score to the grammar, which places the units, adds the linking steps a dancer would use, and times everything by the
physics; the motion engine solves the phrase from there (humanities/dance/motion/realise.py).

Operations so far: `lead_in` (a composed phrase's opening, to enter from), `unit` (any unit of the vocabulary, with
its values checked against the vocabulary's own ranges) and `shape` (a new shape of the arms, torso, head, legs or
feet, by joint angles, which units placed after it may name). To come, as the plan's first milestone has it: gestures
and hand paths carried over the footwork on their own track, and a quick sketch of a score before its long solve.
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
        self.install_shapes()
        return gr.build(self.name, gr.motif(*[(u, s, dict(v)) for u, s, v in self.items]))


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


def describe_unit(unit_id):
    """A unit of the vocabulary as the application describes it: what it is and the values it takes."""
    u = gr.UNITS[unit_id]
    return dict(unit=unit_id, name=u['name'], family=u['family'], about=u['description'], on_the_moon=u['lunar'],
                entered_from=u['entry'], left_in=u['exit'],
                values={k: {a: b for a, b in v.items()} for k, v in u['params'].items()})


def describe_shapes(region=None):
    regions = [region] if region else list(REGIONS)
    return {r: {name: s.get('origin', '') for name, s in sorted(gr.POSES['regions'][r].items())} for r in regions}
