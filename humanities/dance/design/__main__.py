"""Design documents from the command line.

    python -m humanities.dance.design describe [KIND [OPERATION]]
    python -m humanities.dance.design units [UNIT]            # the motion vocabulary's units, or one in full
    python -m humanities.dance.design shapes [REGION]         # the named shapes of the body
    python -m humanities.dance.design new KIND NAME FILE [--about TEXT]
    python -m humanities.dance.design add FILE OPERATION [KEY=VALUE ...] [--at INDEX] [--note TEXT]
    python -m humanities.dance.design change FILE INDEX KEY=VALUE ...
    python -m humanities.dance.design remove FILE [INDEX]
    python -m humanities.dance.design show FILE
    python -m humanities.dance.design check FILE
    python -m humanities.dance.design solve FILE OUT_DIR [--begin CHECKPOINT [--begin-at S]] [--maxiter N]
    python -m humanities.dance.design diff FILE_A FILE_B

A VALUE is read as JSON where it parses (3, 0.45, true, ["veil_wide"], {"revolutions": 3}) and as text otherwise.
`check` builds the document and, for a choreography, places it with the grammar and prints the placed units with
their times. Every refusal says what was wrong and what is allowed.
"""
from __future__ import annotations

import argparse
import json
import sys

from humanities.dance import grammar as gr
from humanities.dance.design import document as dd, motion


def values(items):
    out = {}
    for item in items:
        key, eq, text = item.partition('=')
        if not eq:
            raise dd.DesignError(f'{item}: values are given as KEY=VALUE')
        try:
            out[key] = json.loads(text)
        except ValueError:
            out[key] = text
    return out


def placed(phrase):
    return [dict(t=round(p.t0, 2), seconds=round(p.duration, 2), unit=p.unit, side=p.side, link=bool(p.connector),
                 phases=[[q['kind'], round(q['duration'], 2)] for q in p.phases], note=p.note) for p in phrase.placed]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('describe'); p.add_argument('kind', nargs='?'); p.add_argument('operation', nargs='?')
    p = sub.add_parser('units'); p.add_argument('unit', nargs='?')
    p = sub.add_parser('shapes'); p.add_argument('region', nargs='?', choices=motion.REGIONS)
    p = sub.add_parser('new'); p.add_argument('kind'); p.add_argument('name'); p.add_argument('file'); p.add_argument('--about', default='')
    p = sub.add_parser('add'); p.add_argument('file'); p.add_argument('operation'); p.add_argument('values', nargs='*')
    p.add_argument('--at', type=int, default=None); p.add_argument('--note', default=None)
    p = sub.add_parser('change'); p.add_argument('file'); p.add_argument('index', type=int); p.add_argument('values', nargs='+')
    p = sub.add_parser('remove'); p.add_argument('file'); p.add_argument('index', type=int, nargs='?', default=-1)
    for name in ('show', 'check'):
        sub.add_parser(name).add_argument('file')
    p = sub.add_parser('diff'); p.add_argument('a'); p.add_argument('b')
    p = sub.add_parser('solve'); p.add_argument('file'); p.add_argument('out_dir')
    p.add_argument('--maxiter', type=int, default=200); p.add_argument('--begin', default=None)
    p.add_argument('--begin-at', type=float, default=None)
    a = ap.parse_args(argv)
    show = lambda obj: print(json.dumps(obj, indent=1))
    try:
        if a.cmd == 'describe':
            show(dd.describe(a.kind, a.operation))
        elif a.cmd == 'units':
            if a.unit:
                if a.unit not in gr.UNITS:
                    raise dd.DesignError(f'no unit {a.unit}; there are {", ".join(sorted(gr.UNITS))}')
                show(motion.describe_unit(a.unit))
            else:
                show({f: sorted(u for u in gr.UNITS if gr.UNITS[u]['family'] == f)
                      for f in sorted({u['family'] for u in gr.UNITS.values()})})
        elif a.cmd == 'shapes':
            show(motion.describe_shapes(a.region))
        elif a.cmd == 'new':
            dd.Document(a.kind, a.name, a.about).save(a.file)
            print(f'wrote {a.file}')
        elif a.cmd in ('add', 'change', 'remove'):
            doc = dd.Document.load(a.file)
            if a.cmd == 'add':
                doc.add(a.operation, at=a.at, note=a.note, **values(a.values))
            elif a.cmd == 'change':
                doc.change(a.index, **values(a.values))
            else:
                doc.remove(a.index)
            doc.build()
            doc.save(a.file)
            print(doc.listing())
        elif a.cmd == 'show':
            print(dd.Document.load(a.file).listing())
        elif a.cmd == 'check':
            doc = dd.Document.load(a.file)
            state = doc.build()
            out = dict(document=doc.name, kind=doc.kind, operations=len(doc.ops), builds=True)
            if doc.kind == 'choreography':
                ph = state.phrase()
                out.update(seconds=round(ph.duration, 2), placed=placed(ph),
                           tracks=[dict(region=t['region'], keys=[[round(k[0], 2), k[1]] for k in t['keys']],
                                        reach_s=t['reach_s'], release_s=t['release_s']) for t in ph.tracks])
            show(out)
        elif a.cmd == 'solve':
            show(motion.solve(a.file, a.out_dir, a.maxiter, a.begin, a.begin_at))
        elif a.cmd == 'diff':
            show(dd.diff(dd.Document.load(a.a), dd.Document.load(a.b)))
    except dd.DesignError as e:
        print(f'refused: {e}', file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
