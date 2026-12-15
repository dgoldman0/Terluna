# Garments: cloth with real aerodynamics for dance at lunar gravity

Ordinary flowing garments, a full circle skirt and a pair of Chinese water sleeves, simulated on any motion file
(`humanities/dance/motion_io.py`) for the Moon (1.6242 m/s², air 1.40 kg/m³) and an Earth control (9.80665 m/s²,
1.225 kg/m³). Nothing else changes between the two worlds. At a sixth of Earth's gravity the air's force on cloth
counts about six times more against the cloth's weight, so the aerodynamics carry the result. Measured validation
numbers and the plain list of shortcomings are in
`/media/projectspace/terluna-research/humanities/agents/garment/report.md`.

## Running

    python -m humanities.dance.garment.drive skirt moon MOTION.npz OUT.npz [--fabric silk_chiffon] [--h 0.02]
    python -m humanities.dance.garment.drive sleeves earth MOTION.npz OUT.npz [--fabric silk_georgette]
    python -m humanities.dance.garment.validate OUTDIR [--only terminal,cantilever,spin,convergence,spin_convergence]
    python -m humanities.dance.garment.screen          # the fabric and cut study's screen: results/garments.json
    python -m humanities.dance.garment.trials OUTDIR [--only drape,satin,turn,stream] [--fast]
    python -m humanities.dance.garment.figures OUTDIR
    python -m humanities.dance.garment.costume COSTUME.json MOTION.npz OUT_DIR     # a whole costume from its file
    python -m humanities.dance.garment.costume COSTUME.json MOTION.npz OUT_DIR --preview   # the same, coarsely, to look at first
    python -m humanities.dance.garment.review CLOTH_DIR MOTION.npz [--skin SETUP.npz]     # a run's numbers
    python -m humanities.dance.garment.fit_body FORM.json SKIN.npz OUT_DIR         # the cloth's body for a dancer
    python -m pytest humanities/tests/test_garment.py humanities/tests/test_garment_study.py

Use the dance venv from the worktree root. A sequence writes `faces` (F, 3) int32, `verts` (N, V, 3) float32 at the
motion's fps in the motion's world frame, `time`, `uv` (pattern coordinates in metres, for texturing), `pinned` and
`meta`. `meta` is a JSON string carrying the garment's dimensions, the fabric, gravity, air density, the solver
settings, the dressing sequence, timing and peak GPU memory, and the evidence statement (schema
`terluna.humanities.dance-garment/1`).

**Two GPU back ends.** The solver runs on an NVIDIA GPU through CUDA and on an AMD GPU through ROCm's HIP (PyTorch 2.12.1 built for ROCm 7.2, on the GEEKOM's Radeon 8060S). HIP differs in two ways, and the solver allows for both there while its CUDA path stays as it was. HIP refuses a sparse product inside a captured graph, so there the bending operator is held as padded rows and multiplied by a gather and a sum (`_padded_rows`, checked against the sparse product in test_garment.py). HIP also crashes when many graph replays wait unfinished (a 32-vertex strip crashed between its 64th and 128th replay), so there the solver lets the device catch up every 16 replays. The two back ends round differently in float32, so the cloth of one comparison comes from one machine. The whole phrase in round 7's gown (40,239 vertices, 36.7 s of dance) took 1,052 s on the Radeon on 1 December, beside a one-core motion solve, and 1,164 s on the laptop's RTX 3080 on 6 November; the longest tier's worst stretched share is 0.32% at 7.5 s in both.

## Costumes as data

The dance's tools are being built toward a general lab for bodies, dress and movement under any stated gravity and air ([research/decisions.md](../../../research/decisions.md), 2 December 2026), so a costume is described as data and built by general machinery. A costume file (`costumes/*.json`, schema `terluna.humanities.dance-costume/1`) names its world (`../worlds.json`, by name or inline: gravity and air density), the cloth's body (a dress form and the fitted pieces `fit_body.py` writes) and its pieces inside out, each with a kind, that kind's measurements, a fabric, an optional flounce along its hem, the dressing stage it joins at and its look. `costume.py` builds every piece, dresses them in stages (cloth must start clear of other cloth: a full-circle tier falls before the next lies over it, veils start once the skirts hang), carries the cloth through the motion and writes one sequence per piece, with each face corner's pattern coordinates and each vertex's distance from the free edge and place along it.

Two costumes are described so far. `veil_gown_cut1.json` is the veil gown's first cut exactly as design round 9's script on the research drive built it; the runner assembles from it the same cloth as that script, array for array at every stage (pieces, starting positions, pins, sewn-on mass, tethers, fabrics per triangle, contact groups), which is the check that the port from the patched scripts changed nothing. `veil_gown.json` is the gown recut with `construct.py`: flounced tiers and gathered, flounced veils ([costume.md](costume.md), "The veil gown").

A run can be looked at before it is paid for. `--preview` runs the same costume with cells twice as large and half the substeps, a quarter of the vertices (16,100 against 60,800 for the veil gown), which shows the cloth's large motions and none of its gathers or ruffles. `review.py` then reads any run into numbers per frame; on the veil gown's two cuts it gives the winding the stills showed (the first cut's 3 m tails 0.8 to 1.2 turns round her from 6 s, the recut's 2 m tails over half a turn from 6 s and 1.2 at most) and takes under a minute. On the recut gown the preview takes 3.5 minutes against the full run's 21.9 and gives the same winding frame by frame (correlation 0.96 and 0.99 for the two veils), reading its worst value low (0.9 turns against 1.2). Both runs are drawn as a rough playback, and the whole sequence from costume file to stills is one performance file with its runner ([the renderer's notes](../../../visualization/dance/README.md), "A performance as one file"). `--world NAME` runs a costume under another world of `worlds.json` than the one its file names.

What the construction tools cover and what they do not yet: any outline, a flounce along any run of an edge (open, or closed as a hem is), gathering onto short seams on the body, and sewing two pieces whose seam edges have the same number of vertices (an outline's segments can be given a vertex count for that). They do not yet sew a gathered edge to another piece's edge at different vertex spacings within one call, cut darts, or fold pleats pressed flat; the skirts' waists and the bodice keep their own builders.

## What is in here

| File | Content |
|---|---|
| `cloth.py` | The solver: XPBD in small steps on the GPU (float32, one CUDA graph per substep), strain constraints in the fabric's grain, isometric bending, air, contact |
| `patterns.py` | Flat pattern pieces as triangle meshes: rectangles, tubes, the circle skirt's ring, ring sectors sewn at a seam that turns the pattern (skirts cut from part of a circle or from more than one), pieces cut to a structured grid of points in space (`grid`, `develop`), and slits cut along a chain of mesh edges (`slit`) |
| `garments.py` | The full circle skirt, circle skirts of any cut up to a full circle with or without a weighted or bound hem or slits, the water sleeves and the outfit's other pieces: patterns, grain, attachment, starting placement |
| `body.py` | Capsules and attachment frames from `body.json`, posed per frame and interpolated per substep; the dressing sequence; the steady-turn pose |
| `materials.py`, `sources.json` | Thirteen fabrics (nine silks, a wool, a cotton, a nylon tulle, a viscose jersey) and every outside number with its basis and standing; each fabric's bending is marked measured, inferred (from a measured drape), bracket or chosen |
| `drive.py` | Dress a garment on a motion and write its sequence |
| `construct.py` | Costume construction on the same pattern pieces: a piece cut to any closed outline of straight and curved segments, two pieces sewn along an edge (their vertices welded, the turn between their patterns recorded at the seam), a flounce (a strip cut from a ring, fuller than the edge it is sewn to), a long edge gathered into a short seam, and every vertex's distance from the nearest free edge and place along it, from which the renderer draws trims |
| `costume.py`, `costumes/` | A costume as one data file (its world, the cloth's body, the dressing stages, the pieces with their fabrics, flounces and looks) and the one runner that dresses and simulates it; see "Costumes as data" below |
| `fit_body.py` | The cloth's body where a dancer's dress form is not close enough: spheres over the bodice, pieces for the hands, slim clavicles |
| `review.py` | Numbers to read a cloth run by before its pictures: how far each veil has wound round the dancer, the share of its cloth lying on her, cloth at her head, on the floor, lifted above the waist, inside the rendered skin, and the solver's strain log |
| `validate.py` | Terminal speed, Peirce bending length, steady-turn flare and convergence, with plots |
| `screen.py` | The fabric and cut study's closed-form screen of every fabric on the Moon and on Earth: `results/garments.json` |
| `trials.py` | The study's trial runs: Cusick's drape test, circle skirts in steady turns (weighted hems tethered to the waistband), a panel trailing in travel; findings in the dance README, "Fabrics and cuts on the Moon" |
| `costume.md` | The first full costume's design brief: the petal gown, its screen against the phrase and the solver work it needs (a proposal of 2 November) |
| `figures.py` | The study's figures from the screen and the trials |

## The physics, briefly

**Integration.** The solver is extended position-based dynamics in its small-steps form: 40 substeps per 60 Hz frame
(dt = 1/2400 s), with one constraint pass per substep, or two for stretch. Constraints run in parallel (Jacobi) with
mass splitting, so a stiff constraint converges like an average and a soft one keeps its true stiffness. The solver
updates velocity from the projections' increments (v + D/dt) rather than from position differences. A position
difference in float32 carries an error of ulp/dt, about 1 mm/s near 1–10 m, which is larger than lunar gravity's
gain per substep (0.7 mm/s); computed that way, a falling lunar sheet never moved.

**Fabric.** Each triangle carries warp and weft stretch, |F d| − 1, and the shear between the threads. Stretch meets the
fabric's full tensile stiffness, but compression along warp or weft meets only 1% of it (`Settings.compression`), since
woven cloth buckles under a small fraction of the load it carries in tension. Until 3 November the stretch was two-sided:
a tube cut from a ring sector and gathered into a ring then held the row below the seam stretched by about half (68%
median at the sleeve tiers' size; a rectangle-cut tube happened to hang within 4%), and at 1% it hangs within 2%; 5%
still left 15%. The grain lies
in the flat pattern, so a circle skirt hangs on the straight grain at centre front and on the bias between. Bending
is the isometric quadratic energy written per vertex with the cotangent Laplacian of the flat pattern and Voronoi
(mixed) areas: E = Σ B/(2A_i) |(M x)_i|². At a boundary vertex the pattern's own in-plane Laplacian is carried
along by the local deformation gradient, so every flat placement of the piece is free of bending, edges included.
Cylinder tests reproduce (B/2)∫κ² dA within 2% on ring meshes and 6% on narrow grids, with the deficit at
boundaries. There is no fabric damping; the air does the damping.

**Air.** Each triangle feels pressure along its normal, −½ρC_N|v_n|v_n A (C_N = 1.17), and skin friction along its
plane, −½ρC_T|v_t|v_t A (C_T = 0.01, both faces), relative to still air. Both act semi-implicitly. Layers lying in
contact with parallel normals (folds, a flattened sleeve) share one face to the air. An open weave or net takes a
share of the normal pressure (the fabric's normal_factor: 0.6 for tulle, from porous-plate drag).
Mass sewn to the cloth, such as a weighted hem, adds to its vertices' inertia and weight but not to the air's push. Optional long-range tethers (Kim, Chentanez & Müller 2012) hold chosen vertices within a set distance of a pinned anchor; the weighted-hem trials tether every vertex to the waistband at 105% of its distance in the pattern, because one stretch pass cannot carry a heavy hem's pull up light cloth. The distance is measured the short way round the sewn piece, across its seam where that is shorter; until 2 November it was found by turning the band's pattern by the whole cut, which for cuts between a half and a full circle laid the turned band over the band itself and tethered cloth to the far side of the waist, tearing a three-quarter circle at its seam from the first second (half and full circles were unaffected). Shear does not lock as a weave jams, so a heavy hem can still shear light cloth further than a woven fabric allows.

**Contact.** Contact covers the body's 23 capsules with Coulomb friction relative to the moving surface, the floor,
and self-contact between non-adjacent vertices through a sorted spatial hash rebuilt every 4 substeps; the contact
distance is 0.75 of the mean edge. Contacts are inelastic. Penetration made within a substep is removed at once;
older penetration, such as cloth caught where the mannequin's forearm capsule overlaps its hip by 3.8 cm, is removed
at 0.5 m/s, in position only. Since 3 November friction comes from a contact's approach within the substep alone (`Settings.press_friction`): undoing older penetration corrects the solver's own overlap and presses nothing, and counted as a press it gripped trapped cloth to a moving limb. Cloth within reach of two body parts whose surfaces face each other, as between passing shins or an arm closing on the head, is held where it reaches equally into both and rides on their mean motion, and squeezed layers lie together (`Settings.squeeze_between`); pushed out of the deeper part alone it was carried with one part into the other. In the costume's leap these halve the longest skirt tier's catch in the run-up and nearly clear it from the rise (costume.md). Where a solved motion passes one body part through another, as the legs do in the leap's stride and the whirl and the arms in the hanging salto's tuck (humanities/dance/README.md), no contact rule can keep the cloth between them outside the body. For dressed renders the driver's `--form` replaces the capsules with a dress form measured from the rendered dancer
(visualization/dance/dress_form.py): 78 tapered pieces whose radius runs linearly along each, reaching the skin the
renderer shows, and a waist outline on which a skirt's waistband is placed, its points spaced by arc length as the
pattern's inner edge is. The study's runs and checks keep the capsules. Layers gathered into one seam may be given a
contact group (`contact_skip`, a group number per vertex): vertices of one group do not repel one another, so the tops
of skirts gathered into a waistband, or of tiers at a cuff, lie a few millimetres apart as gathered layers do, while
below the group the self-contact keeps the layers apart as before.

**Several fabrics in one cloth.** A Cloth may take a list of fabrics and `tri_material`, one index per triangle (cloth.merged_tri_material builds it for merged pieces): masses, air forces and stretch compliances are per triangle, bending and friction per vertex (the area-weighted mean where fabrics meet). With one fabric it computes exactly as before. Layers so simulated collide through self-contact, at one contact distance apart (0.75 of the mean edge), and slide on one another without friction; a light layer in a heavy layer's lee takes half its air force while stacked (tests: humanities/tests/test_garment_layers.py). garments.combine merges garments built on one body into one cloth, turning each pattern so its own grain is kept and carrying sewn seams over; garments.petals hangs open gores (patterns.gore) from an elliptical line at the high hip, cut on the bias or the straight grain, with tethers to their top edges. For a whole outfit, garments.arm_sleeves hangs full sleeves from the armhole to the wrist, their fullness gathered into both rings (a bishop sleeve); cuff_flounces sets small circle-cut flounces round the wrist, which graded in length make tiers; sleeve_tier hangs one tier of a tiered sleeve end at each wrist, a tube gathered into a ring at the wrist and widening by a stated fraction toward its hem (a cone cut from a narrow ring sector), its hem level or cut on a slant (patterns.sector takes a hem function), with the hem's last strip of triangles listed for a bound edge in another fabric (skirt binds its hem the same way, adding the binding's weight, and can cut slits up from the hem at stated angles, each along the line of the pattern that hangs from its point on the waistband, splitting the cloth along a chain of mesh edges with patterns.slit so its two lips, bound like the hem, start closed and can part); tiers that lie one inside another need each to be rounder than the one inside it by more than 2π times the self-contact distance (about 7 cm at a 1.5 cm mesh), or the solver stretches the outer ones round the inner; butterfly_shoulders gathers crisp panels into an arch over the shoulder, after the Philippine terno's standing sleeves, starting each folded as its gathers hold it (laid flat and squeezed, the solver fans a gathered panel out in its own plane and overstretches it), the folds opening as the panel rises; and sash holds a band round the waist outside the skirts' bands, on a dress form's waist outline when there is one, with two tails free at the back. draped_sash replaces it with a band of soft satin gathered into folds of unequal depth (cut 1.9 times the 6-14 cm it covers), held along both edges 2 cm off the body on a slant that falls toward a knot at the left hip, a held knot of wrapped satin over the band's two ends, and two free tails hanging from the knot, cut on a slant at their ends; the band is laid out on its gathered start and its pattern developed from it (patterns.develop), cut to its longest rows, since a band gathered round a body cannot be flat: its folds' crests run up to a tenth further round than their hollows, and a pattern with each row at its own length slanted the columns between them (strains of -80% to +200% at the start). Cut to the longest rows it starts compressed where the folds' hollows run shorter, with the shear its taper gives (a median of 10 degrees), and nowhere stretched along its rows or columns. The band's edges are placed straight out from the waist outline (in the rest pose the arms hang beside the waist, and clearing the body along a piece's normal turned points up or down near the ends of the trunk's pieces). A sash knotted at the hip must go on after the skirts hang: the skirts start as cones and the full circle as a flat disc at the waist, which falls over anything hanging below it, so dressed with them from the start the knot and tails ended up under the tiers. With hold='top' the band is held along its top edge only and tacked along its bottom edge at intervals (8 cm in the sixth round), so the gathered cloth between the tacks can settle into its own folds, and share sets one pelvis share for every held part, so that a twist of the torso turns the sash as one piece. Round 5's runner (costume.md) dresses the skirts and sleeves alone first, presses their cloth under the band's reach in under it, ties the sash on with its tails tilted out over the dressed skirts (radial_envelope gives how far their cloth reaches round the body) and dresses on with everything. The design runs that use them, with their stills, are in dance-runs/costume_design on the drive (costume.md).

**Garments.** The skirt is a full circle 0.85 m long on a waistband at the natural waist (2 cm above the omphalion)
that follows the pelvis and abdomen equally. Skirts of other cuts (a half circle, three quarters) are ring sectors sewn
at centre back with the straight grain at centre front; each starts as the cone it makes when laid smooth, and its
bending reproduces that cone's analytic energy within 1-2%. On a dress form's waist outline, which is not a circle, no
cone fits the pattern exactly: the skirt starts out along the outline's normal and turns within 6 cm into its pattern's
own cone about the outline's centre, and any starting point inside the body is moved out of it (garments.clear_of_body).
Laid out instead from the abdomen capsule's axis, the start carried a median strain of 17-20% and the dressed skirt
bunched (dance README, "The cloth against the rendered body"). The water sleeves are tubes of silk georgette 1.5 m long and 0.50 m
round, sewn to each forearm's cuff at the wrist. Each garment starts flat (the skirt as its own pattern, a horizontal
disc) or straight (the sleeves) in the first frame's pose with the arms raised 80° to the side. It settles for 6 s
with numerical damping of 2/s; the arms then come down over 1.5 s and hold for 1.5 s with damping of 0.5/s; the
motion runs with no numerical damping.
