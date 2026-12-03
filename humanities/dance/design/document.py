"""A design as the ordered list of operations that makes it.

The designer application's toolkits (fashion, figure, motion; humanities/dance/plan.md) each offer operations, and a
design of any kind is a document: a kind, a name, and the operations in order. Building a document replays its
operations on an empty state of its kind. Because the operations are the design, a design can be read line by line,
edited at any step, undone, and compared with another.

An operation is registered with a description of itself: what it does and, for each value it takes, the value's
type, unit, range, choices and default. `describe` returns those descriptions, so that an agent using the application
can ask what it may do without reading source. Adding an operation to a document checks its values against the
description and refuses a wrong one with the reason and what is allowed.

    from humanities.dance.design import document as dd

    @dd.operation('choreography', 'unit', 'Place a unit of the vocabulary.',
                  id=dd.P('choice', 'the unit', choices=lambda: sorted(UNITS)),
                  side=dd.P('choice', 'the gesture side', choices=['R', 'L'], default='R'))
    def unit(state, id, side): ...

    doc = dd.Document('choreography', 'a turn in veils')
    doc.add('unit', id='whirl')
    state = doc.build()
"""
from __future__ import annotations

import copy
import difflib
import json
from dataclasses import dataclass, field
from pathlib import Path

SCHEMA = 'terluna.humanities.dance-design/1'
REQUIRED = object()
TYPES = ('number', 'integer', 'text', 'choice', 'flag', 'list', 'object')


class DesignError(ValueError):
    """A document or an operation's values are not as the operation's description asks."""


@dataclass
class P:
    """One value an operation takes."""
    type: str
    about: str
    unit: str | None = None
    default: object = REQUIRED
    least: float | None = None
    most: float | None = None
    choices: object = None            # a list, or a function returning one (a vocabulary read when asked)
    each: 'P | None' = None           # a list's items

    def allowed(self):
        return list(self.choices()) if callable(self.choices) else (list(self.choices) if self.choices is not None else None)

    def describe(self):
        d = dict(type=self.type, about=self.about)
        if self.unit:
            d['unit'] = self.unit
        if self.default is REQUIRED:
            d['required'] = True
        else:
            d['default'] = self.default
        for k in ('least', 'most'):
            if getattr(self, k) is not None:
                d[k] = getattr(self, k)
        if self.choices is not None:
            d['choices'] = self.allowed()
        if self.each is not None:
            d['each'] = self.each.describe()
        return d

    def check(self, name, value):
        say = lambda why: DesignError(f'{name}: {why}')
        if self.type == 'number':
            if isinstance(value, bool) or not isinstance(value, (int, float)):
                raise say(f'a number is wanted, not {value!r}')
        elif self.type == 'integer':
            if isinstance(value, bool) or not isinstance(value, int):
                raise say(f'a whole number is wanted, not {value!r}')
        elif self.type in ('text', 'choice'):
            if not isinstance(value, str):
                raise say(f'text is wanted, not {value!r}')
        elif self.type == 'flag':
            if not isinstance(value, bool):
                raise say(f'true or false is wanted, not {value!r}')
        elif self.type == 'list':
            if not isinstance(value, list):
                raise say(f'a list is wanted, not {value!r}')
            if self.each is not None:
                for k, item in enumerate(value):
                    self.each.check(f'{name}[{k}]', item)
        elif self.type == 'object':
            if not isinstance(value, dict):
                raise say(f'an object of named values is wanted, not {value!r}')
        if self.type in ('number', 'integer'):
            unit = f' {self.unit}' if self.unit else ''
            if self.least is not None and value < self.least:
                raise say(f'{value}{unit} is below the least allowed, {self.least}{unit}')
            if self.most is not None and value > self.most:
                raise say(f'{value}{unit} is above the most allowed, {self.most}{unit}')
        if self.choices is not None and self.type != 'list':
            allowed = self.allowed()
            if value not in allowed:
                near = difflib.get_close_matches(str(value), [str(a) for a in allowed], n=3)
                hint = f'; nearest: {", ".join(near)}' if near else ''
                raise say(f'{value!r} is not one of the {len(allowed)} choices{hint}')


@dataclass
class Op:
    kind: str
    name: str
    about: str
    params: dict
    apply: object

    def describe(self):
        return dict(operation=self.name, about=self.about, values={k: p.describe() for k, p in self.params.items()})

    def resolve(self, given):
        """The operation's values with defaults filled in, checked."""
        unknown = sorted(set(given) - set(self.params))
        if unknown:
            raise DesignError(f'{self.name} takes no value named {", ".join(unknown)}; it takes {", ".join(self.params) or "none"}')
        out = {}
        for k, p in self.params.items():
            if k in given:
                p.check(f'{self.name}.{k}', given[k])
                out[k] = copy.deepcopy(given[k])
            elif p.default is REQUIRED:
                raise DesignError(f'{self.name} needs a value for {k}: {p.about}')
            else:
                out[k] = copy.deepcopy(p.default)
        return out


REGISTRY: dict = {}        # kind -> {operation name -> Op}
STATES: dict = {}          # kind -> a function making the kind's empty state


def kind(name, about, /):
    """Register a kind of design by the function that makes its empty state."""
    def register(make):
        STATES[name] = (make, about)
        REGISTRY.setdefault(name, {})
        return make
    return register


def operation(kind_name, name, about, /, **params):
    """Register an operation of a kind: a function (state, **values) that changes the state in place."""
    for k, p in params.items():
        if p.type not in TYPES:
            raise ValueError(f'{name}.{k}: no value type {p.type}')

    def register(fn):
        REGISTRY.setdefault(kind_name, {})[name] = Op(kind_name, name, about, params, fn)
        return fn
    return register


def describe(kind_name=None, op=None):
    """What can be designed: the kinds; a kind's operations; one operation's values."""
    if kind_name is None:
        return dict(schema=SCHEMA, kinds={k: dict(about=STATES[k][1], operations=sorted(REGISTRY.get(k, {}))) for k in sorted(STATES)})
    ops = _ops(kind_name)
    if op is None:
        return dict(kind=kind_name, about=STATES[kind_name][1], operations=[ops[k].describe() for k in ops])
    if op not in ops:
        raise DesignError(f'{kind_name} has no operation {op}; it has {", ".join(ops)}')
    return ops[op].describe()


def _ops(kind_name):
    if kind_name not in STATES:
        raise DesignError(f'no kind of design called {kind_name}; there are {", ".join(sorted(STATES)) or "none yet"}')
    return REGISTRY[kind_name]


@dataclass
class Document:
    kind: str
    name: str
    about: str = ''
    ops: list = field(default_factory=list)       # each {'op': name, value: ..., ...} and an optional 'note'

    def __post_init__(self):
        _ops(self.kind)
        for k, entry in enumerate(self.ops):
            self._check(entry, k)

    def _check(self, entry, k=None):
        ops = _ops(self.kind)
        where = f'operation {k}: ' if k is not None else ''
        if entry.get('op') not in ops:
            raise DesignError(f'{where}{self.kind} has no operation {entry.get("op")!r}; it has {", ".join(ops)}')
        try:
            return ops[entry['op']].resolve({a: b for a, b in entry.items() if a not in ('op', 'note')})
        except DesignError as e:
            raise DesignError(f'{where}{e}') from None

    # ---- editing ------------------------------------------------------------------------------------------------
    def add(self, op, at=None, note=None, **values):
        """Add an operation (at the end, or before index `at`). Returns its index."""
        entry = dict(op=op, **values)
        if note:
            entry['note'] = note
        self._check(entry)
        at = len(self.ops) if at is None else at
        self.ops.insert(at, entry)
        return at

    def change(self, index, **values):
        """Change values of the operation at an index; a value of None goes back to its default."""
        entry = dict(self.ops[index])
        for k, v in values.items():
            if v is None:
                entry.pop(k, None)
            else:
                entry[k] = v
        self._check(entry, index)
        self.ops[index] = entry

    def remove(self, index=-1):
        return self.ops.pop(index)

    # ---- reading ------------------------------------------------------------------------------------------------
    def build(self, upto=None):
        """Replay the operations (all, or the first `upto`) on the kind's empty state and return it."""
        state = STATES[self.kind][0](self)
        ops = _ops(self.kind)
        for k, entry in enumerate(self.ops[:upto]):
            values = self._check(entry, k)
            try:
                ops[entry['op']].apply(state, **values)
            except DesignError as e:
                raise DesignError(f'operation {k} ({entry["op"]}): {e}') from None
        return state

    def listing(self):
        lines = [f'{self.kind} "{self.name}"' + (f': {self.about}' if self.about else '')]
        for k, entry in enumerate(self.ops):
            values = ' '.join(f'{a}={json.dumps(b)}' for a, b in entry.items() if a not in ('op', 'note'))
            lines.append(f'{k:3d}  {entry["op"]}  {values}' + (f'   # {entry["note"]}' if entry.get('note') else ''))
        return '\n'.join(lines)

    def as_dict(self):
        return dict(schema=SCHEMA, kind=self.kind, name=self.name, about=self.about, operations=self.ops)

    def save(self, path):
        Path(path).write_text(json.dumps(self.as_dict(), indent=1) + '\n')

    @classmethod
    def load(cls, path):
        d = json.loads(Path(path).read_text())
        if d.get('schema') != SCHEMA:
            raise DesignError(f'{path}: a design document has schema {SCHEMA}')
        return cls(d['kind'], d['name'], d.get('about', ''), list(d.get('operations', [])))


def diff(a: Document, b: Document):
    """How document b differs from a, operation by operation: what was added, removed, or changed in its values."""
    key = lambda e: json.dumps({k: v for k, v in e.items() if k != 'note'}, sort_keys=True)
    ka, kb = [key(e) for e in a.ops], [key(e) for e in b.ops]
    out = []
    for tag, i0, i1, j0, j1 in difflib.SequenceMatcher(None, ka, kb, autojunk=False).get_opcodes():
        if tag == 'equal':
            continue
        i, j = i0, j0
        while tag == 'replace' and i < i1 and j < j1 and a.ops[i]['op'] == b.ops[j]['op']:
            # the same operation with other values, step for step from the start of the stretch that differs
            ea, eb = a.ops[i], b.ops[j]
            names = sorted((set(ea) | set(eb)) - {'op', 'note'})
            out.append(dict(change=ea['op'], at=[i, j], values={k: [ea.get(k), eb.get(k)] for k in names if ea.get(k) != eb.get(k)}))
            i, j = i + 1, j + 1
        out += [dict(removed=a.ops[n], at=n) for n in range(i, i1)]
        out += [dict(added=b.ops[n], at=n) for n in range(j, j1)]
    return out
