# Arm work for a turn in veils

**3 December 2026.** The phrase's whirl was composed for a gown without veils. In the veil gown ([garment/costume.md](../garment/costume.md)) each arm carries a veil whose tail runs 2 m past the hand, and through the whirl's three revolutions the tails wound round the dancer: over a turn at the worst, with half to four fifths of each veil's cloth lying on her by the end. Cutting the tails from 3.0 m to 2.0 m did not change that. This study asks what the arms should do in a turn so that the veils stay clear of her, and answers it with motions solved by the dance's motion engine and cloth runs of the gown on them. Its direction is in the decisions register.

## What was tried

Seven figures, each the phrase's whirl (three revolutions at 0.45 a second) with other arm work ([figures.py](figures.py)). The arm shapes are new entries in the vocabulary ([veil_poses.json](../vocabulary/veil_poses.json), which the grammar adds to its shapes): arms straight out to the side and level, raised (the hands above head height) or lowered (the hands at hip height), and a diagonal with one arm raised and one lowered. The whirl takes them through a new option, `arm_path`, which names the arm shapes its turn passes through; without it the whirl is as composed.

| Figure | Arms through the turn |
|---|---|
| as composed | open in second, rising to a high V |
| wide | straight out and level throughout, lowered only after the braking step |
| wide high | wide and raised |
| wide low | wide and lowered |
| diagonal | one arm raised, the other lowered, held |
| exchange | the diagonal tipped the other way and back about once a revolution |
| returning | three revolutions with the arms wide, a braking step and a lift of the arms, three revolutions back |

Each figure is the whole of *Under the Canopy* up to the landing its whirl is entered from, then the figure, the braking step the grammar adds, and the arms carried down. The motion engine solves the whole phrase with the dancer's full dynamics ([motion/realise.py](../motion/realise.py)), 78 to 88 minutes on one core, so the spin, the pivot's friction and the pushes answer to where the arms are. The whirl's section is then cut with the composed section's run-in (14.2 s), and the veil gown is run on it as a coarse preview (16,135 vertices, 4.2 to 4.5 minutes on the Radeon) through the performance runner ([the renderer's notes](../../../visualization/dance/README.md)), which also reads each run into numbers and draws its rough playback.

## What the cloth did

For each frame the review ([garment/review.py](../garment/review.py)) gives how many turns each veil has wound round the dancer and the share of its cloth within 0.35 m of the vertical through her pelvis, which is cloth lying on her. The table takes the worse veil's winding and the two veils' mean share on her, over the frames in which she turns, and the last second after the arms are down.

| Figure | Hands from her axis while turning, mean (least) | Winding, turns: mean / most | Cloth on her: mean / most | Last second: winding, on her | The turn's checks |
|---|---|---|---|---|---|
| as composed | 0.50 m (0.04) | 0.82 / 1.13 | 36% / 64% | 0.51, 34% | marginal |
| **wide** | 0.60 m (0.43) | **0.58 / 0.65** | **18% / 26%** | 0.45, 25% | marginal |
| wide high | 0.51 m (0.28) | 0.62 / 0.76 | 30% / 41% | 0.38, 43% | marginal |
| wide low | 0.48 m (0.34) | 0.64 / 0.75 | 24% / 38% | 0.48, 28% | marginal |
| diagonal | 0.46 m (0.30) | 0.67 / 0.85 | 33% / 59% | 0.47, 23% | passes |
| exchange | 0.52 m (0.34) | 0.59 / 0.70 | 23% / 40% | 0.39, 18% | fails |
| returning | | | | | fails: the turn back did not solve |

**Arms held wide and level keep the veils clearest.** In these preview runs the cloth on her halves (18% of the veils' cloth on average against 36%, 26% at the worst against 64%) and the worst winding falls from 1.13 turns to 0.65; the full run below confirms the direction and less of the size. In the preview's playback the difference is plain: as composed, the arms rise two thirds of the way through the turn, the hands come within 4 cm of her axis, and the veils wrap her as a column of cloth; held wide, the veils stand out as a level ring at arm's height, with her head, waist and skirts clear above and below it. Raising or lowering the wide arms, or setting them on a diagonal, brings the hands closer to the axis in the motions as solved and the cloth closer to her.

**What the wide arms cannot do is unwind a sustained turn.** A tail lies roughly along the path its hand has just drawn. A hand circling at 0.60 m draws a circle 3.8 m round, so a 2 m tail spans 0.53 of a turn of it however the arms are held, and the wide figure's 0.58 is that. Through three revolutions the veil is therefore a half ring trailing each hand, the two together a ring round her. A veil that streams clear in a sustained turn has a tail shorter than about half the hand's circle (1.9 m at this reach), and the long ribbons of the dance's visual goal, 3 to 4 m, belong to sweeps and changes of direction, which this study could not test (below).

**After the turn the veils come to rest on her in every figure.** In the last second, with the arms carried down, a fifth to two fifths of the veils' cloth lies on her whatever the arms did in the turn. The arms' path down after a turn is its own question.

**The preview's numbers are the judge; the hands' path alone is not.** The turns a hand's own path makes round her over the last 2 m it travelled can be read from a motion with no cloth run ([figures.py](figures.py), `hands`). On the composed section it follows each veil's winding as it grows through the section (correlation 0.93 to 0.98 frame by frame), which is what suggested it. Across the six solved figures it does not rank them: over the frames of turning its correlation with the cloth's winding is 0.31, because a veil hanging from a raised arm lies on her without winding. It is kept as a description of a motion and not used to choose.

## The full run

The wide figure was then run in full through the same performance file: hair, the full cloth (60,807 vertices), its review and a 480p clip (`dance-runs/performances/veil_fig_wide` on the research drive).

Hair took 18.8 minutes and the full cloth 26.5. Set beside the composed section's full run (the recut gown's first, on the phrase as composed):

| Full runs, while she turns | Winding, turns: mean / most | Cloth on her: mean / most |
|---|---|---|
| as composed | 0.80 / 1.22 | 35% / 73% |
| wide | 0.54 / 0.80 | 28% / 41% |

The full run confirms the direction and less of the size. The worst moments improve most: the wrap at the end of the composed turn, with three quarters of the veils' cloth on her, is gone, and the worst winding falls from 1.22 turns to 0.80. On average over the turn the cloth on her falls by a fifth (35% to 28%), where the preview gave a half. The preview drew a level ring; the full run's finer cloth sags from the arms onto the skirts, and at moments one tail trails down to the floor by her feet (3.4% of all the cloth on the floor at most). In the last second, with the arms down, 44% of the veils' cloth lies on her.

So the preview ranks the figures and under-reads the cloth on her, here by ten points. The other five figures have preview runs only, and the order among the three best of them (wide, exchange, wide low) is within that uncertainty.

## How far the motions can be trusted

The composed phrase's turn passes the checks that gate a render: no node asks more of the floor than its friction of 0.5, no contact pulls, no joint is at its strength, and no leg is inside the other. The figures were held to the same checks over their turns (`figures.py`, `gate`):

| Figure | Friction asked, most (nodes over 0.5, of 267) | Least press | Largest share of a joint's strength | Legs apart, least |
|---|---|---|---|---|
| as composed | 0.537 (3) | 0.1 N | 0.79 | 5 mm inside |
| wide | 0.538 (6) | 0.9 N | 0.85 | 2 mm |
| wide high | 0.510 (3) | 0.9 N | 0.78 | 2 mm |
| wide low | 0.503 (1) | 1.0 N | 0.70 | 2 mm |
| diagonal | 0.500 (0) | 0.9 N | 0.79 | 2 mm |
| exchange | 0.864 (19) | 0.2 N | 0.80 | 0 mm |
| returning, the turn back | 3.2 (17) | pulls | 1.00 | 96 mm inside |

"Marginal" in the first table means a few nodes ask up to 8% more friction than the floor gives and everything else holds; the foot would slip a little at those instants. The figure as composed is marginal here although the composed phrase is clean, so the excess comes with the solve (most of the whirl's windows stop at the engine's 200 iterations) and not with the arms. The wide figure's excess falls in the last third of a second of the turn. It is to be removed before the figure enters the phrase for good. A re-solve of the wide figure with 400 iterations a window (168 minutes on one core; `wide_it400` beside the other motions) brought the excess from 0.538 at six nodes to 0.504 at two, under 1% over the floor's friction, with everything else holding and the hands a little wider (0.61 m on average). So most of the excess comes from windows that stop at the iteration limit, and 19 of the 31 windows still stop at 400. The cloth runs here are on the first solve.

Three things the engine could not do, found here and open:

- **A short phrase that begins with a whirl.** Three openings were tried before the figures were set inside the composed phrase. A phrase that began on the whirl's preparation, or stood for two seconds first, gave no solution (a dynamic gap above 1 in every window): the grammar lets a whirl be entered from both feet, and nothing then moves the feet from side by side into the preparation's fourth. An opening of a weight shift and a pas de bourrée onto the turning foot closed the dynamics, and its turns failed the checks in every figure (the legs 8 to 9 cm inside each other, friction to 0.5 to 2.0, joints at their strength).
- **A whirl of two revolutions** gave no solution (a gap above 1 as the turn begins); three revolutions solve.
- **A turn back.** The returning figure's first three revolutions solve as the others do. Its second whirl, entered from standing still on one foot, did not: the solution asks six times the floor's friction and absurd forces. Its cloth run exists and is not evidence. Turns that unwind what they wind, and the sweeps the long veils need, wait on this.

## Evidence and limits

These are simulations: motions from whole-body optimal control at lunar gravity (air drag on the body left out) and cloth runs with stated fabric values, the net's bending stiffness a chosen one. The comparison of figures rests on coarse preview runs, which on the composed section gave the full run's winding frame by frame (correlation 0.96 and 0.99) and read its worst value low (0.9 turns against 1.2), and which on the wide figure read the cloth on her ten points low; the wide figure alone has a full run. One costume, one dancer, one turn rate and one tail length were tried. Nothing was compared with a filmed dancer, on Earth or elsewhere. Hair is not in the preview runs and does not touch the cloth in any run.

## Reproduction

```
python -m humanities.dance.veil.figures list
OMP_NUM_THREADS=1 python -m humanities.dance.veil.figures solve wide OUT_DIR        # the dance environment; about 80 minutes
python -m humanities.dance.veil.figures section wide OUT_DIR
python visualization/dance/performance.py run visualization/dance/performances/veil_gown_whirl.json \
    --set name=veil_fig_wide --set motion=OUT_DIR/wide_section.npz --to look
python -m humanities.dance.veil.figures collect PERFORMANCES_DIR results.json
```

The runs are in `dance-runs/veil_study` (motions, reports, window logs, the two sets of short-phrase attempts) and `dance-runs/performances/veil_fig_*` (cloth previews, reviews, playbacks) on the research drive; [results.json](results.json) is the previews' table as collected, with each motion's hash and its turn's checks, and [results_full.json](results_full.json) the wide figure's full run. Tests: [test_veil.py](../../tests/test_veil.py).
