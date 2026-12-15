# Design documents

**3 December 2026.** The first part of the designer application ([the dance's plan](../plan.md), "The designer application and the duet"): the form every design takes, and the motion toolkit's first operations. Fashion and figure operations join it as that plan's first milestone proceeds.

A design is a document: a kind, a name, and the ordered list of operations that makes it ([document.py](document.py)). Building a document replays its operations on an empty state of its kind. Because the operations are the design, it can be read line by line, edited at any step, undone, saved, and compared with another design operation by operation. Each operation carries a description of itself (what it does; for each value its type, unit, range, choices and default), which `describe` returns, so that an agent using the application can ask what it may do. An operation is checked when it is added, and a refusal says what was wrong and what is allowed, with the nearest valid names.

```
python -m humanities.dance.design describe [KIND [OPERATION]]     # what can be designed
python -m humanities.dance.design units [UNIT]                    # the motion vocabulary, or one unit in full
python -m humanities.dance.design shapes [REGION]                 # the body's named shapes
python -m humanities.dance.design new choreography "A turn in veils" dance.json
python -m humanities.dance.design add dance.json unit id=whirl 'values={"revolutions": 3, "arm_path": ["veil_wide"]}'
python -m humanities.dance.design change dance.json 0 side=L
python -m humanities.dance.design remove dance.json               # undo the last operation
python -m humanities.dance.design check dance.json                # build it; a choreography is placed and timed
python -m humanities.dance.design diff a.json b.json
```

## Motion: a choreography as a score

A choreography document builds a score ([motion.py](motion.py)), which the grammar places and times and the motion engine solves. Its operations:

| Operation | What it does |
|---|---|
| `lead_in` | Begins with the opening of a composed phrase (*Under the Canopy* up to its carve), so that what follows is entered as that phrase enters it |
| `unit` | Places any unit of the vocabulary next, with its own values checked against the vocabulary's ranges; the grammar adds the linking steps |
| `shape` | Designs a new shape of the arms, torso, head, legs or feet by joint angles, which units placed after it may name |
| `gesture` | Carries the arms, the torso or the head through named shapes at stated times, over whatever the feet do in the units those times fall in |
| `hand_path` | Carries each arm through directions in space given outright (how far up from hanging, how far round from straight ahead, the elbow's bend), with no shape named |

**Gestures on their own track.** A unit's phases give the whole body its shapes, so until 3 December the arms could change only where the feet did. `gesture` and `hand_path` lay a track over the footwork: the region leaves what the footwork asks of it a little before the track's first key (`reach_s`), blends from key to key, and returns after the last (`release_s`), or holds the last key to the phrase's end. A track's seconds count from the start of the unit placed before it in the score, so an edit earlier in the score moves the gesture with its step; `check` prints each placed unit's time and phases and each track's keys in the phrase's seconds, which is what the keys are timed against. The motion engine reads the tracks when it lays out the phrase ([realise.py](../motion/realise.py), `lay_tracks`), so the sketch and the solve both carry them. The first score written with them is the veil solo ([scores/veil_solo.json](../scores/veil_solo.json)).

**The sketch.** `python -m humanities.dance.motion.sketch DOCUMENT.json OUT.npz` writes a motion file from a score in about a second, where the solve takes over two minutes for each second of dance ([motion/sketch.py](../motion/sketch.py)): the body takes each node's planned shape with its feet at the planned footholds and its centre of mass over the planned point, and the joint paths are smoothed over 0.12 s. Nothing in it answers to forces, and the file says so. It serves for looking at a figure's shapes, timing and floor path in the rough playback. It does not serve for judging veils: run on the sketches of the whirl as composed and with the arms held wide, the gown's veils came out alike (a worst-veil winding of 0.61 and 0.64 turns, 28% and 27% of their cloth on her), where on the solved motions they differ plainly (0.82 and 0.58 turns, 36% and 18%). What the veils do depends on what the dynamics make of the shapes, so a figure's veils are judged on a solve; a shorter solve for a variant, begun where it parts from a phrase already solved, is the next thing the motion toolkit needs.

The veil study's seven figures are such documents ([veil/figures/](../veil/figures)), and their plans in the motion engine are the same as when they were written in code. A variant of a solved phrase is solved from where the two part (`python -m humanities.dance.veil.figures solve NAME OUT --begin EARLIER_checkpoint.pkl`; the engine's `begin_from`), and every solve records its checks in the motion file, which the performance runner reads before it dresses a motion ([motion/checks.py](../motion/checks.py)). Still to come in the motion toolkit, as the plan lists: two scores related as a duet.

Tests: [test_design.py](../../tests/test_design.py).
