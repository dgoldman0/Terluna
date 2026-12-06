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

| Figure | Hands from her axis while turning, mean (least) | Winding, turns: mean / most | Cloth on her: mean / most | Last second: winding, on her | The turn's checks, as first applied |
|---|---|---|---|---|---|
| as composed | 0.50 m (0.04) | 0.82 / 1.13 | 36% / 64% | 0.51, 34% | marginal |
| **wide** | 0.60 m (0.43) | **0.58 / 0.65** | **18% / 26%** | 0.45, 25% | marginal |
| wide high | 0.51 m (0.28) | 0.62 / 0.76 | 30% / 41% | 0.38, 43% | marginal |
| wide low | 0.48 m (0.34) | 0.64 / 0.75 | 24% / 38% | 0.48, 28% | marginal |
| diagonal | 0.46 m (0.30) | 0.67 / 0.85 | 33% / 59% | 0.47, 23% | passes |
| exchange | 0.52 m (0.34) | 0.59 / 0.70 | 23% / 40% | 0.39, 18% | fails |
| returning | 0.60 m (0.44) | 0.65 / 1.01 | 25% / 41% | 0.46, 30% | fails at one instant of the turn back |

**Arms held wide and level keep the veils clearest.** In these preview runs the cloth on her halves (18% of the veils' cloth on average against 36%, 26% at the worst against 64%) and the worst winding falls from 1.13 turns to 0.65; the full run below confirms the direction and less of the size. In the preview's playback the difference is plain: as composed, the arms rise two thirds of the way through the turn, the hands come within 4 cm of her axis, and the veils wrap her as a column of cloth; held wide, the veils stand out as a level ring at arm's height, with her head, waist and skirts clear above and below it. Raising or lowering the wide arms, or setting them on a diagonal, brings the hands closer to the axis in the motions as solved and the cloth closer to her.

**What the wide arms cannot do is unwind a sustained turn.** A tail lies roughly along the path its hand has just drawn. A hand circling at 0.60 m draws a circle 3.8 m round, so a 2 m tail spans 0.53 of a turn of it however the arms are held, and the wide figure's 0.58 is that. Through three revolutions the veil is therefore a half ring trailing each hand, the two together a ring round her. A veil that streams clear in a sustained turn has a tail shorter than about half the hand's circle (1.9 m at this reach), and the long ribbons of the dance's visual goal, 3 to 4 m, belong to sweeps and changes of direction, which this study could not test (below).

**A turn back unwinds the veils for about one revolution and then winds them the other way.** The returning figure (three revolutions, a braking step and a lift of the arms, three revolutions back) was solved after the engine's planner was mended (below). Through its first turn the veils behave as in the wide figure: winding 0.69 of a turn on average, 23% of their cloth on her. In the first revolution of the turn back they are the clearest of the whole study, 15% of the cloth on her and half a turn of winding, as the hands draw the tails off her the way they went on. Over the next two revolutions they wind as far the other way as they had the first (winding 0.68 on average and 1.01 at the worst, 32% of the cloth on her). So a turn's return is worth about one revolution: a phrase for long veils changes direction at least that often, and gains nothing by turning back further. The solved motion fails its checks at one instant of the turn back, and all the study's turns fail a check added since (below), so these numbers describe the arm work at this spin and are not yet evidence of a turn a dancer could make.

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
| returning, the turn back | 0.501 (0) | 0.9 N | 1.00 at one node | 57 mm inside, for under half a second |

These are the four checks as the study first applied them; a fifth added since, that every point bearing weight is on the floor, fails in every figure (below). "Marginal" in the first table means a few nodes ask up to 8% more friction than the floor gives and everything else holds; the foot would slip a little at those instants. The figure as composed is marginal here although the composed phrase is clean, so the excess comes with the solve (most of the whirl's windows stop at the engine's 200 iterations) and not with the arms. The wide figure's excess falls in the last third of a second of the turn. It is to be removed before the figure enters the phrase for good. A re-solve of the wide figure with 400 iterations a window (168 minutes on one core; `wide_it400` beside the other motions) brought the excess from 0.538 at six nodes to 0.504 at two, under 1% over the floor's friction, with everything else holding and the hands a little wider (0.61 m on average). So most of the excess comes from windows that stop at the iteration limit, and 19 of the 31 windows still stop at 400. The cloth runs here are on the first solve.

## What the study found wrong in the motion engine

Five faults, all in how the engine plans or holds the feet and legs, and all older than the study. All are mended; the first is confirmed by a whole solve, the next three by short trials, and the last by the solo's second solve.

- **A turn begun from a foot already on the floor.** The composed phrases land into their whirl from the air, and the planner set a turn's preparation correctly only there. Begun from standing, a turn was planned with its centre of mass 19 to 34 cm from its pivot, the free foot across the standing leg and the turning foot facing where the dancer would face mid-turn. That is why a short phrase beginning with a whirl, a whirl of two revolutions after a pas de bourree, and the returning figure's second whirl gave no solution or failed their checks. Mended on 3 December ([the engine's notes](../README.md)): the free foot steps back into fourth and the centre of mass is carried over the pivot before the turn begins.
- **The whirl's push crossed the legs.** Each revolution the free foot touches down to push. The planner set it down behind the pivot, in the preparation's fourth, and the body then turned a sixth of a revolution over it, which carried the free leg across behind the standing leg: in the plan's own pose the two legs were 1 cm inside each other when the foot came down and 4 cm by the end of the push. The solve's barrier kept the legs apart only by landing the foot short of its foothold, by 9 cm in the first whirl and 16 cm in the turn back, where the leg then passed through the standing leg as it left the floor (the one failing instant above). The foot is now set down beside the pivot on its own side as the body faces at the middle of the push, so it passes from ahead of the pivot to behind it without crossing; the plan's pose then keeps the legs 1 to 3 cm apart.
- **The pushing foot never reached the floor.** A contact in the engine holds a foot wherever it is when the contact begins, and only a cost at the one node before said where that should be. Beside a pivot on demi-pointe the floor is out of a straight leg's reach, and the solve left the pushing foot 5 to 8 cm in the air through every push of every whirl solved to date, counting its push as the floor's. The composed phrase's own solve has it (6 to 8 cm at each of its three pushes), and several of its landings stand 1 to 4 cm above the floor; the figures solved here, which stop at 200 iterations a window, have a third of their floor nodes more than 1 cm off it, the carve's landing by 13 cm. The checks did not look at this. Every point that bears weight is now costed to the floor at every node of its contact, and its height is recorded and checked ([motion/checks.py](../motion/checks.py)).
- **What the two mends give together.** A whirl of two revolutions solved alone ([scores/whirl_once.json](../scores/whirl_once.json), 16.5 minutes), with the push beside the pivot and contacts costed to within 5 mm of the floor: the pushing foot is within 9 mm of the floor through every push, nothing pulls, the joints use 34% of their strength, the legs stay apart through the turn, and three nodes as the turn ends ask 1.4% more than the floor's friction. With the push behind the pivot as before, the same whirl fails every check (friction to 0.57, a pull, the legs 7 cm inside each other). Two things outside the turn still failed in that trial: two nodes of the braking step stand 11.5 mm off the floor, and the standing start had the thighs' capsules 5.7 mm deep, 0.7 mm past the allowance. The start is mended since (each foot of a standing start is moved to its own side until the legs touch, 8 mm here). The same whirl with its return ([scores/whirl_and_back.json](../scores/whirl_and_back.json), 36 minutes) then solved both turns: nothing pulls, the joints use 49% of their strength and the legs stay apart through both turns, where before the mends the turn back had the legs 6 to 10 cm inside each other. Three small faults remain in it: eight nodes ask up to 6% more than the floor's friction, six nodes of the braking steps stand 12 mm off the floor (2 mm past the allowance), and the first frame carried the standing start's overlap, mended since.
- **A step's free leg had no place.** The veil solo's first solve (53 minutes) failed in its waltz steps, a unit never solved before: a hip at the whole of its strength at sixteen nodes and the legs 9 cm inside each other. The waltz names shapes for two feet (a soft knee, a rise) and stands on one; the engine posed the free leg as it posed the standing one, which put it inside the standing leg and, in the bend, 6 cm under the floor. To keep it out, the solve flung the free foot up to 60 cm into the air and whipped it back for each change of weight. A foot reached from the floor now gives the free leg a place of its own beside the standing one, and a stepping foot is set down a stance's width from the other ([the engine's notes](../README.md)). The solo solved with these (43 minutes) passes every check through its waltz steps; what still fails is in its whirls, small except for the legs 4.7 cm inside each other for a moment as the first turn begins out of the waltz ([the engine's notes](../README.md)).

None of the motions in the tables above was solved with the last two mends, so each of them fails the floor check, and the composed phrase's solve fails it too. The comparison of arm work stands as a comparison of the hands' paths at one spin; the turns themselves are to be solved again.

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

The runs are in `dance-runs/veil_study` (motions, reports, window logs, the two sets of short-phrase attempts, the returning figure before and after the planner's mend, and the trials of the push and the floor cost) and `dance-runs/performances/veil_fig_*` (cloth previews, reviews, playbacks) on the research drive; [results.json](results.json) is the previews' table as collected, with each motion's hash and its turn's checks, and [results_full.json](results_full.json) the wide figure's full run. Tests: [test_veil.py](../../tests/test_veil.py).
