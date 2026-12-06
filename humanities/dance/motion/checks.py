"""The checks a solved motion passes before it is dressed or drawn.

The motion engine closes the dynamics of a phrase and costs what the floor and the body can give; a solve can still
end asking more than they give at some instants, and a motion that does is not evidence of what a dancer can do. The
checks are read from the solve's report, one row for each node, with no dynamics library:

- friction: no node asks more of the floor than its friction of 0.5;
- press: no contact pulls on the floor;
- strength: no joint is at the whole of its strength;
- floor: every point that bears weight is on the floor, within 1 cm (a contact holds a foot where it lands, so a
  foot that lands short of the floor would push on air);
- apart: the legs are not inside each other (5 mm of overlap is allowed, the capsules' own tolerance);
- dynamics: the solve closed its dynamics (no gap left between one node and the next).

The verdict is `passes` when all hold; `marginal` when the only fault is friction and no node asks more than 0.55
(the foot would slip a little at those instants); `fails` otherwise. The engine writes the verdict into every motion
file's record (realise.py), a section cut from a phrase is checked over its own span (veil/figures.py), and the
performance runner refuses to dress a motion that fails (visualization/dance/performance.py).
"""
FLOOR_FRICTION = 0.5
MARGINAL_FRICTION = 0.55
OVERLAP_ALLOWED_M = 0.005
OFF_FLOOR_ALLOWED_M = 0.01
GAP_CLOSED = 1e-6


def check(rows, legs_apart_m=None, dynamic_gap=None, span=None):
    """The checks over the report's rows that stand on the floor (within span = (t0, t1) seconds if given), with the
    least distance between the legs' surfaces and the solve's dynamic gap where they are known. Returns the measures,
    the verdict and the first instants at which each check fails."""
    rows = [r for r in rows if r['contacts'] and (span is None or span[0] <= r['t'] <= span[1])]
    if not rows:
        return dict(nodes=0, verdict='unchecked', failing=[])
    # Plain numbers throughout: the rows of a fresh solve hold numpy's, and the result is written as JSON.
    out = dict(nodes=len(rows), friction_most=round(float(max(r['friction_used'] for r in rows)), 3),
               friction_nodes_over=int(sum(bool(r['friction_used'] > FLOOR_FRICTION + 1e-3) for r in rows)),
               least_press_N=round(float(max(min(r['least_press_N'] for r in rows), -1e6)), 1),
               strength_share_most=round(float(min(max(r['torque_share_max'] for r in rows), 1e6)), 3))
    if span is not None:
        out['span_s'] = [round(float(span[0]), 3), round(float(span[1]), 3)]
    failing = []
    if all('off_floor_m' in r for r in rows):                 # reports from before 3 December do not record it
        out['off_floor_most_m'] = float(max((r['off_floor_m'] for r in rows), key=abs))
    for what, bad in (('friction', lambda r: r['friction_used'] > FLOOR_FRICTION + 1e-3),
                      ('press', lambda r: r['least_press_N'] < -1e-6),
                      ('strength', lambda r: r['torque_share_max'] >= 1.0 - 1e-6),
                      ('floor', lambda r: abs(r.get('off_floor_m', 0.0)) > OFF_FLOOR_ALLOWED_M)):
        at = [r for r in rows if bad(r)]
        if at:
            failing.append(dict(check=what, nodes=len(at), first_s=round(float(at[0]['t']), 3),
                                last_s=round(float(at[-1]['t']), 3), unit=at[0].get('unit')))
            if what == 'strength' and any(r.get('torque_joint') for r in at):
                failing[-1]['joints'] = sorted({r['torque_joint'] for r in at if r.get('torque_joint')})
    rest = (out['least_press_N'] >= -1e-6 and out['strength_share_most'] < 1.0 - 1e-6
            and abs(out.get('off_floor_most_m', 0.0)) <= OFF_FLOOR_ALLOWED_M)
    if legs_apart_m is not None:
        out['legs_apart_m'] = round(float(legs_apart_m), 4)
        if legs_apart_m < -OVERLAP_ALLOWED_M:
            rest = False
            failing.append(dict(check='apart', legs_apart_m=out['legs_apart_m']))
    if dynamic_gap is not None:
        out['dynamic_gap'] = float(dynamic_gap)
        if dynamic_gap >= GAP_CLOSED:
            rest = False
            failing.append(dict(check='dynamics', gap=float(dynamic_gap)))
    out['verdict'] = ('passes' if rest and out['friction_nodes_over'] == 0 else
                      'marginal' if rest and out['friction_most'] <= MARGINAL_FRICTION else 'fails')
    out['failing'] = failing
    return out
