# Loose hair on the Moon

**2 December 2026.** A study of hair that is not tied up, moving as the dancer moves: what lunar gravity and air do to a hair and to a head of hair, a strand solver built on that and checked against it, and samples on the dancer's whirl section in three hair types, with one run under Earth's gravity for contrast. The dancer is the MakeHuman figure adopted the same day ([the renderer's notes](../../../visualization/dance/README.md)); the direction is in the decisions register.

## What gravity and air do to hair

A hair is a keratin fibre about 80 micrometres across: a rod that bends, with almost no weight, in air that is thick for something so thin. Three quantities set how loose hair behaves, and gravity changes each ([physics.py](physics.py); inputs and their sources in [sources.json](sources.json)).

| | Moon | Earth |
|---|---|---|
| Length over which a hair holds its shape against its own weight, (EI / λg)^(1/3) | 10.4 cm | 5.7 cm |
| Settling speed in still air: one hair | 0.12 m/s | 0.44 m/s |
| a lock of 100 hairs, 4 mm wide | 0.59 m/s | 1.60 m/s |
| a lock of 1,000 hairs, 12 mm wide | 1.05 m/s | 2.79 m/s |
| the whole head of hair as one sheet 30 cm wide | 2.07 m/s | 5.45 m/s |
| A 45 cm ringlet (12 mm radius, 25 mm pitch) hanging from its root: tip below root | 16 cm | 25 cm |

The first row is the fibre's bending stiffness against its weight per length. Hair holds its root direction and its curl over a few of these lengths, so on the Moon it stands off the head nearly twice as far before it hangs, and curls are pulled out far less: the ringlet of the last row, 14 cm long along its coil with no load, lengthens to 16 cm on the Moon and to 25 cm on Earth ([reference.py](reference.py), the rod energy's minimum).

The settling speeds are the weight of hair against air drag. One hair is a cylinder at a Reynolds number near one, where drag is large; hairs in a lock shield one another and share the drag of the lock's face, so a lock falls faster than a hair and the whole sheet faster than a lock. The drag law is White's fit for a cylinder; the shielding joins the single hair's drag and the face's drag as resistances in series, which is exact at both ends and a model between them. A dancer's head and arms move at 1 to 5 m/s. On Earth the hair's sheet falls faster than that; on the Moon it falls at about 2 m/s and its locks at 0.5 to 1 m/s, so the hair cannot keep up with her and trails, floats and arrives late, and stray hairs hang in the air for seconds.

Hair packed against hair resists as a mass of crimped fibres does (van Wyk's law, p = K E (φ³ − φ0³)). The law is stiff: a 3 cm layer's own weight presses it less than 1% beyond its unloaded packing in either world. How full hair sits is therefore set by the fibres holding their shape, the first row, and the law's part in the solver is to keep locks from passing through one another.

## The solver

[strands.py](strands.py) moves 3,000 strands, each standing for a lock of about 33 hairs and moving as one hair of it, so that its fall, swing and droop are a hair's own. A strand is an inextensible rod pinned at the scalp with its root direction clamped:

- **Bending, twisting and natural shape** are a Cosserat rod in positions and orientations (Kugelstadt and Schoemer 2016): each segment carries an orientation held to its direction, and neighbouring orientations are held to their natural relation with stiffness EI in bending and 0.4 EI in twisting (the ratio is an estimate). Straight, wavy and curly hair differ only in the natural shape.
- **Air** acts on every point as a cylinder's drag at its own speed, times the shielding of the hair around it, found from the hair's projected area on a grid that moves with the head.
- **Hair on hair**: the packing pressure above, and a relaxation of each point's velocity toward the hair around it (friction between hairs; its time, 0.06 s at the unloaded packing, is an estimate).
- **The body** is the rendered dancer's own skin as signed-distance grids, one per body segment and moving with it ([hair_setup.py](../../../visualization/dance/hair_setup.py)): 13 segments from the head to the hands, 3 mm cells on the head and 5 mm elsewhere, with Coulomb friction of 0.4.

Checks ([test_hair.py](../../tests/test_hair.py), seven tests): a clamped hair droops as the chain's cantilever does (within 10%; within 1% at the settings used); one free hair falls at its settling speed (within 15%); a ringlet rests in its natural shape without gravity; a ringlet under Earth's gravity hangs as the energy's minimum says (0.253 m against 0.254 m); a swung strand keeps its length; and the table's values. Two forms were tried and dropped on these checks: holding each point's second difference to a target carried in a twist-free frame exerted a false torque on curls (ringlets wound tighter as the step was refined), and a rod with the segments' true rotational inertia traded corrections too slowly (a clamped hair drooped 1.3 to 3.3 times too far).

## Hair in the dance

[run.py](run.py) lays the hair on the dancer and carries it through a motion. The hair starts standing straight out from the scalp, where no strand crosses the body, with its roots set to sweep from a centre parting to the sides and back; it is combed down, hangs in the run's gravity, and the body is then brought up to the motion's first velocity over one second, so the hair meets the motion already moving. A first run from a standing start jolted every strand.

Four runs on the whirl section with its run-in (10.4 s; `dance-runs/hair_study` on the research drive, stills at 0, 3, 4, 6 and 9 s and 480p clips):

| Run | Tips below the head joint at the start | Spread at the start | In the dance |
|---|---|---|---|
| Straight, 45 cm, Moon | 0.25 m | 0.18 m | streams behind her as a sheet that breaks into locks; her face stays clear in these views |
| Wavy, 45 cm, Moon | 0.25 m | 0.16 m | fuller, with wisps floating above the head at 3 and 4 s |
| Curly (ringlets), 45 cm, Moon | 0.07 m | 0.12 m | a round cloud about the head; half of its tips are above the head joint at moments, and at 3 s its front curls cover her eyes |
| Wavy, 45 cm, Earth's gravity | 0.34 m | 0.11 m | hangs closer and heavier, and at 3 s falls across her face where the lunar hair has floated back |

Spread is the mean distance of the strands' points from the vertical through the head joint. The same wavy hair stands half again as wide on the Moon as under Earth's gravity (0.16 m against 0.11 m) and its tips hang 8 cm higher. Strands keep their length through the dance: 0.002% of segments or fewer are off by more than 5% in any run.

Each strand is drawn as the hairs it stands for (90,000 in all): a hair starts at its own root, follows its three nearest strands where they run together and its nearest alone where they part, and keeps a place of its own round the strand, so a lock is round (`render.py`, `--hair-sim`). A first drawing that offset every hair in the scalp's plane made each lock a flat ribbon.

## Hair worn half up

The loose runs showed fully loose hair crossing the dancer's face at moments, and the dance's visual goal (2 December) shows long curls with the front taken back and pinned. `run.py --half-up` ties the hair so: strands rooted on the top and front of the head (the scalp's upper cap, and the front above the temples; 1,424 of the 3,000 here) run back over the scalp to a tie at the back of the crown and are free from there, and the rest hang loose. A tied strand's path is marched from its root toward its own place in the tie, one segment at a time, each point put back at its height above the scalp (8 to 16 mm, so the gathered hair has some body), which is read from the head's distance grid. The solver holds those points where the path puts them as the head moves, holds their segments' frames with them, and limits the free hair's length from the tie as it limits loose hair's from the root ([test_hair.py](../../tests/test_hair.py): the held points keep their path as the head moves, the strand keeps its length within 1% and droops from the tie).

The style `curls` is a loose curl: a helix 27 mm in radius with an 84 mm pitch. A run of 80 cm curls worn half up on the whirl section took 14.7 minutes on the Radeon. In its stills the curls fall to the waist (their tips hang 0.35 to 0.38 m below the head joint through most of the section), the front of the head is smooth and her face stays clear; the tied hair lies over the crown as a low roll. In its worst frame 0.12% of the segments are off their length by more than 5%. Its packing constants are the wavy style's, an estimate as before.

## Evidence and limits

This is a simulation. The fibre's diameter, density and modulus are measured values from the literature (the modulus taken at 6 GPa between tensile and bending measurements of 3.8 and 10 GPa; the lengths above go with its cube root); the drag of one hair is a standard law; the shielding between hairs is this study's model; the packing constants for straight and wavy hair, the friction between hairs and the twisting stiffness are estimates. Nothing here has been compared with filmed hair, on Earth or elsewhere. Static charge, humidity and hair products are left out. Hair does not touch the gown's cloth: it collides with the skin under it, so it can pass through a sleeve. Known faults of the samples: a few locks cross untidily at the crown in close views; the hairline and parting are the scalp region's as it came with the figure; all strands are one length.

## Reproduction

```
python -m humanities.dance.hair.physics                       # the table
python -m humanities.dance.hair.reference                     # the hanging ringlet and wave, by energy
blender -b --python visualization/dance/build_mpfb.py -- --src SOURCE.blend --blend DANCER.blend --hair loose
blender -b --python visualization/dance/hair_setup.py -- --dancer DANCER.blend --out SETUP.npz
python -m humanities.dance.hair.run SETUP.npz MOTION.npz HAIR.npz --style wavy --length 0.45 [--world earth]
python visualization/dance/run_render.py MOTION.npz --dancer DANCER.blend --hair-sim HAIR.npz ...
```

On the GEEKOM's Radeon a run of the 10.4 s section takes 4.4 minutes for straight hair (1 cm segments, 1,200 steps a second) and 11 minutes for wavy or curly (7.5 mm segments, 2,400 steps a second); a 1080p still with the hair takes 50 to 130 s and a 480p frame about 9 s.
