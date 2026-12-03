# Dance renderer

Renders a dance motion (the segment poses of `humanities/dance/motion_io.py`) as a skinned dancer on a lit stage,
in Blender 4.0.2 with EEVEE (legacy). The body mesh is Blender Studio's CC0 realistic female base mesh (Human Base
Meshes v1.4.1); the skeleton is `humanities/dance/body/body.json`, which the physics owns.

## Running it

From the worktree root (any Python 3 works; the launcher only calls Blender):

    python visualization/dance/run_render.py MOTION.npz --out OUT.mp4 \
        [--garment CLOTH.npz ...] [--preset draft|test|detail|video|final] [--stills 2.0,4.4,6.5] [--stills-preset final] [--stills-only] \
        [--frames 1:120] [--cam-az DEG] [--cam-dist M] [--cam-aim M] [--cam-fstop N] [--rebuild] [--save-scene SCENE.blend] \
        [--bodice R,G,B] [--bodice-look matte|satin] [--yoke R,G,B,A] [--sheer hashed|blend] [--samples N] \
        [--bodice-shell STYLE[,NECKLINE]] [--trim R,G,B] [--waist-band obi] [--waist-band-rgb R,G,B] [--light stage|soft]

- Presets: `draft` is 854x480 with 24 samples and sampled soft shadows, the default for whole videos until a complete
  video is near (from the per-pixel cost below, about 45% of the 720p frame time; not yet timed); check stills render
  at `final` by default (`--stills-preset`), so detail is judged at full size while videos stay small, and the
  1080p presets are kept for a final draft. `test` is 1280x720 with 24 samples and sampled soft shadows; `video` is
  1920x1080 with 32 samples and filtered shadows; `final` is 1920x1080 with 80 samples and soft shadows, meant for
  stills. `--samples` overrides a preset's sample count. Motion blur is off because EEVEE's motion blur and an 8-pixel
  volumetric tile both returned black frames in background renders with Blender 4.0.2, on the integrated GPU (below).
- The GPU. On a laptop with hybrid graphics Blender renders through Mesa on the integrated GPU unless OpenGL is
  offloaded to the NVIDIA GPU, which run_render.py does whenever the NVIDIA driver is loaded
  (`__NV_PRIME_RENDER_OFFLOAD=1`, `__GLX_VENDOR_LIBRARY_NAME=nvidia`). Until 2 November every render here ran on the
  integrated GPU (an Intel UHD GT1): stills at 1080p or at 80 samples came back black or striped, frames took 5 to 10 s,
  and blended transparency crashed in the Mesa driver. On the NVIDIA GPU a 1080p still at 80 samples renders cleanly
  in about 6 s after 8 s of scene setup, and 512 samples at 720p in about 20 s in all. The frame timings in this
  README before that date are the integrated GPU's.
- Sheer cloth is drawn with hashed transparency (`--sheer hashed`, the default), which is dithered and smooths out only
  with many samples: at 24 samples it read as grain; at 200-256 samples it is smooth (a measure of pixel noise in the
  skirt fell from 0.032 at 24 samples to 0.023 at 200 and 0.022 at 512, the rest being the folds' own detail).
  `--sheer blend` alpha-blends instead, smooth at any sample count, but layers sort by object, the folds lose their
  shading and the body shows through every layer, so the design stills use hashed transparency at 256 samples.
- `--stills` writes PNGs beside the video as `<stem>_tSS.SS.png`; `--stills-only` skips the video. `detail` is the
  final quality at 720p.
- The camera stands at a fixed bearing (`--cam-az`) and follows the smoothed centre of mass. Without `--cam-dist` it
  keeps its default distance and pulls back while the body would reach past the frame (below); `--cam-dist` fixes it. `--cam-aim` sets how far above the centre of mass it aims (0.06 m by default) and raises the camera with its
  aim, so a close still is taken level; `--cam-fstop` sets the aperture (2.8 by default). The bodice stills of
  3 November used `--cam-aim 0.36 --cam-dist 2.1 --cam-fstop 8`, which frames the standing dancer from the hips to the
  head with the whole torso in focus.
- A garment file may carry its own render settings (meta `render`: look, sRGB colour, alpha), which the design
  stills use for provisional colours; cloth gets one level of subdivision smoothing at render time. Opaque cloth
  (satin, silk, wool, velvet, jersey) is given 1.5 mm of thickness with a Solidify modifier. A sheer layer stays a
  single surface seen from both sides: solidified, it was two veils 1.5 mm apart, and stacked sheer layers read as
  opaque white. Satin has a silk satin's soft sheen (roughness 0.38, specular 0.45, anisotropy 0.3); until
  2 November it was glossier (0.22, 0.7, 0.6) and read as rubber or plastic.
- Design stills can dress the leotard zone and the skin above it. `--bodice r,g,b` makes the leotard a bodice of that
  sRGB colour, in the look `--bodice-look` names: `matte` (the default), a matte silk with a soft sheen in its own
  colour that sits with chiffon skirts, or `satin`, the glossy satin of the first design stills, which read as a
  rubber catsuit beside chiffon. `--yoke r,g,b,a` lays a sheer chiffon yoke of that sRGB colour over the skin from
  the bodice's neckline to a jewel neckline at the base of the neck, front and back, and over the shoulders to the
  shoulder point. Its strength `a` (0 to 1) is the share of the skin the chiffon veils seen face on. The veil
  thickens toward the silhouette, where light crosses the sheet obliquely (transmission `(1 - a) ** (1 / cos)`), and
  doubles in the hems at its neckline and armholes. Ivory chiffon over this dancer's skin reads as a pale grey veil
  at 0.5 and shows the skin clearly at 0.3. Without `--yoke` the skin is bare as before. The build stores the
  yoke's zone as the vertex fields `yoke` and `yoke_hem`, and the render adds the chiffon to the body material
  (`set_yoke`), so its look can change without a rebuild; a dancer built before 2 November lacks the zone and needs
  `--rebuild`.
- `--bodice-shell STYLE[,NECKLINE]` builds the bodice as a garment over the torso instead of a colour on the leotard
  zone, which follows every contour of the skin and reads as moulded on the body. The shell is a copy of the body's
  torso from 1.00 m up to just above the neckline (arm, head and neck weights under 0.3), skinned by the body's own
  armature, so it moves as the body does and costs no simulation. It spans the body's hollows as boning and a lined
  shell do: Taubin's smoothing (steps of 0.5 and -0.53) takes out relief a few centimetres across without shrinking
  the torso or the bust, the shell lies at most 1.5 mm inside that smoothed torso and up to 15 mm outside the body,
  an outward-only fill then closes any hollow left, such as the cleavage and the spine's groove, and the whole is
  lifted 3 mm and given 1.5 mm of thickness and one level of subdivision. The copy's custom split normals are
  cleared: the first shells kept them and shaded as the body itself, the abdominal muscles showing whatever the
  shell's shape. NECKLINE is `sweetheart` (the default: 1.212 m between the breasts, arching to 1.252 m over each),
  `vee` (from 1.165 m at the centre front) or `straight` (level at 1.235 m), each 1.205 m across the back; the shader
  cuts it by alpha clipping from a per-vertex field and pipes it with 8 mm of satin in the `--trim` colour (gold by
  default), and the body's leotard is cleared above it so the skin or the yoke shows there. STYLE sets the surface
  as a bump on the rest position: `structured`, princess seams curving from the bust to the waist and down the back;
  `ruched`, soft gathers rising from the centre front's waist to the sides, about 17 mm apart, their spacing and
  depth varied by two noise fields (a regular 11 mm sine read as stripes); `pleated`, knife pleats fanning from 7 cm
  below the waist. The colour is `--bodice`'s (ivory without it). The shell does not crease or slide as cloth would.
- `--waist-band obi` draws a stiff waist band over the gown, for cloth runs dressed without a sash (6 November): a
  copy of the body's torso from 1.00 to 1.13 m, smoothed further than the bodice shell (150 Taubin steps) so it
  spans the navel and the spine's groove as a nearly straight-sided ring, lifted 20 mm clear of the bodice shell and
  the skirts' gathered waistbands, 3 mm thick, in satin of `--waist-band-rgb` (the sash's gold by default) with a
  fine weave, piped edges 6 mm deep and a round cord 7 mm wide at mid-height, without tassels. It moves with the body
  and cannot press the skirts' tops in as a tied band would.
- `--garment` takes a cloth sequence: `faces` (F, 3) int and `verts` (N, V, 3) in the dance world frame at the motion's
  rate (or at the file's own `fps`). The renderer resamples it to 30 fps, writes a PC2 cache into `pc2/` beside the
  output and plays it with a Mesh Cache modifier. `test_sheet.py MOTION.npz OUT.npz` makes a kinematic test skirt for
  checking this path.
- The rigged dancer is built once into `/media/projectspace/terluna-research/humanities/dance-runs/renders/dancer_rigged.blend`
  (about 40 s) and reused; `--rebuild` remakes it and rewrites `landmark_check.json` (and `proposal_landmarks.json`
  when a landmark differs from body.json by more than 2 cm) in the render agent's folder.
- Blender runs with `--threads 3`; EEVEE renders on the GPU (about 0.3 GB). The frame time is mostly GPU work per pixel
  and sample (subsurface, reflections, haze, shadow maps), so 1080p costs about 2.2 times 720p. A virtual-memory limit
  (`ulimit -v`) fails under the NVIDIA driver, which reserves far more address space than it uses (a 14 GB limit
  stopped a three-still render with std::bad_alloc while Blender held about 0.3 GB); cap real memory instead, above
  the scene's peak and without swap, for example with `systemd-run --user --scope -p MemoryMax=10G -p MemorySwapMax=0`.
  With the fourth costume round's fourteen garment files (each tier's bound hem a file of its own) Blender's resident
  memory peaked at 7.7-8.5 GB for a still at 720p or 1080p, and a 480p video of the salto held 12.2 GB from its second
  frame. On 6 November a still built up in steps found the cause: the dancer alone peaks at 0.71 GB, with the bodice
  shell and yoke at 0.98 GB, with the gown's seven sheer parts at 8.57 GB and with their seven bindings at 8.73 GB.
  The cloth is triangles, and the smoothing level's subdivision pushed its points to the limit surface, whose tables
  for triangles are large; set to leave the points where the one level puts them (`use_limit_surface` off), the same
  still peaks at 1.27 GB and differs from the other by 0.4 of 255 per pixel on average, the sheer cloth's dither.
  Rendering on the GPU's subdivision or not made no difference.

**Path tracing and the gown's construction (2 December).** `--engine cycles` renders with Blender's path tracer in place of EEVEE: sheer cloth is transparent in truth, so the dither's net pattern goes, layers of chiffon pass light to one another, and shadows are soft. `TERLUNA_CYCLES_DEVICE=HIP` runs it on an AMD GPU. On the GEEKOM's Radeon a 1080p still of the gown takes 50 to 55 s (131 to 156 s on 16 CPU threads) and a 480p frame 4.1 s (9.5 s), and the two devices' pictures agree to 0.01 of 255 per pixel; Blender 4.0.2 compiles its kernel for that chip on first use and needs HIP's headers on `CPATH` (unpacked there from AMD's `amdrocm-runtime-dev10.2` package). `--haze` scales the stage haze. The yoke is a garment by default (`--yoke-form shell`: a sheer shell off the skin with bound edges and a centre-back seam; `paint` keeps the tint on the skin), `--yoke-cap` extends it over each shoulder to the seam of sleeves sewn there, `--bodice-shell soft` is the gathered stretch bodice with a buttoned back, and `--waist-band seam` ends the bodice shell in the piped seam the skirt's tiers are sewn to, its lower edge turned out over their gathered tops. `--light form` turns the soft rig's key 54 degrees off the camera's bearing and cuts its fill, so that light crosses the gown from one side and its folds show, `--exposure` adds stops to the picture, and `--palette FILE.json` recolours garment files at render time by a part of their names (an sRGB colour, or a colour with an alpha), which is how a colour sheet is made from one cloth run; a palette's `_leggings` entry colours the leggings and slippers that `--leggings` draws, and `--bodice-shell lining` is the plain shell under a bodice whose outer layer is simulated cloth ([costume.md](../../humanities/dance/garment/costume.md), "The gown's construction").

**Face, hair, hands and feet on the base-mesh dancer (2 December).** The build paints fuller brows, a longer liner, a lid shadow and a blush, darkens the irises, and gives the base mesh's splayed hands a soft dance shape before anything else is built on them (`shape_hands`: the fingers together and gently curved, the thumb turned in). The hair is 60,000 strands combed over a thinner cap with 8,000 more round the bun. At render time `--cam-follow SEGMENT` holds the camera level with one segment (the head for a portrait, a hand or a foot for a close view), `--cam-height` sets its height, and a palette's `_bodice` and `_yoke` entries take the place of `--bodice`'s and `--yoke`'s colours, so one file holds the gown's colours. `--leggings` also draws a slipper over each foot as a shell that spans the toes. That shell is a known fault: it renders as a grey, half-clear sock with a ragged top edge. The hair still reads as a cap, because its strands are short pieces laid on a shell whose edge is the hairline, and the face is still the sculpting mesh's with features painted on. Those two limits led to the trial below.

**A MakeHuman dancer (2 December).** The base mesh is a sculptor's starting point: it has no skin texture, lashes, nails or finished face, so everything seen on the dancer was painted by this renderer. The figure now comes from MakeHuman instead, through its Blender plug-in MPFB; the renderer, the gown, the cloth and the motion are kept. It began as a trial beside the base-mesh dancer and was adopted on its stills the same day (register). Still owed for it: the cloth's body shapes fitted to this body and the cloth re-run, the slipper shells, and a check of the EEVEE drafts with textures and strands.

- `mpfb_source.py` runs in Blender 4.2 with MPFB (on the GEEKOM: `tools/blender-4.2` under the research folder, with MPFB's files kept there by `BLENDER_USER_RESOURCES`, and MakeHuman's CC0 asset packs for skins, eyes, brows, lashes and teeth). It makes a woman of a dancer's build from MakeHuman's shape sliders, with a skin texture, textured eyes, brows and lashes of strand geometry, teeth and a tongue, bends the fingers into the soft dance hand with MakeHuman's own finger bones, and saves the figure.
- `build_mpfb.py` runs in the renderer's Blender 4.0.2, which reads that file, and writes a dancer that `--dancer` takes like the other: the same 21 bones and vertex groups from body.json, the same costume fields. MakeHuman's weights for its 163 bones are summed onto the 21 segments; the arm's share of the skin on the trunk's side of the shoulder joint goes to the clavicle, where the costume's armhole rules expect it. The figure is scaled so that hip joint to crown is body.json's (1.05 for the default figure) and its limbs are carried into body.json's rest pose and lengths (upper arm 0.244 to 0.260 m, forearm 0.223 to 0.250 m, thigh 0.387 to 0.348 m).
- The skin's colour is the texture times a gain per channel that carries its median to a chosen tone (`--skin-tone`, the base-mesh dancer's medium brown by default), so the tone is a setting and the texture's detail stays.
- The hair is strands alone: 110,000 run from roots on the scalp over the head to a bun at the back of the crown, each lying on the strands rooted behind it, with 3,000 finer short hairs along the hairline, a few flyaways and 30,000 strands coiled round the bun. The scalp under them takes the hair's colour, and no shell is involved, so the hairline is hair leaving skin. Blender's hair shader turned black hair grey under the stage key, so the strands keep the plain dark surface the earlier strands had.
- The gown's shells and the cloth simulated round the base-mesh body fit this body without change at the shoulders, bust and waist in the stills taken; the cloth has not been re-run round it.

**Simulated loose hair (2 December).** `build_mpfb.py --hair loose` builds the dancer with the scalp's field and colour and no strands; `hair_setup.py` writes what a hair simulation needs from her (100,000 roots on the scalp with their normals, 3,000 of them chosen as simulated strands, and the skin as signed-distance grids for 13 body segments); the simulation is [humanities/dance/hair](../../humanities/dance/hair/README.md); and `--hair-sim HAIR.npz` draws its strands as 90,000 hairs (`--hair-children`), set again at every frame, in stills and in videos. Each hair follows its three nearest strands where they run together and its nearest alone where they part, with a place of its own round the strand, and a strand is drawn no longer than its true length.

On the Radeon a 1080p still of this dancer in the gown takes 58 to 109 s. Image textures first failed there with "Invalid value in hipDrvMemcpy2DUnaligned": Blender 4.0.2 was built against ROCm 5, and ROCm 10.2 numbers the memory types in a copy's descriptor differently (host 1, device 2, where they were 0 and 1). `tools/hip-shim-blender40` on the GEEKOM holds a small library under the name Blender loads (`libamdhip64.so.5`) that translates those two copy calls and passes everything else to the real runtime; put its folder first on `LD_LIBRARY_PATH` for a textured render (`make_hip_shim.py` beside it writes and builds it). On 16 processor threads the same stills took 194 to 293 s. Known faults of the trial's stills: the face is MakeHuman's neutral one, smooth and without expression; the skin is glossy on the lit side; the bun's coil reads smoother than the hair on the head; the slipper shell's fault above is unchanged.

**Another machine.** The launcher takes three settings from the environment: `TERLUNA_BLENDER`, Blender's path (the first `blender` on PATH by default); `TERLUNA_BLENDER_THREADS` (3 by default, the laptop's share); and `TERLUNA_RENDER_WRAP`, a command placed before Blender's own. EEVEE draws through a display, so the headless GEEKOM needs `TERLUNA_RENDER_WRAP="xwfb-run -c cage --"`, which gives Blender a display on its Radeon 8060S. There, on 1 December with 8 threads and the laptop's cloth files, the phrase's four 1080p stills at 256 samples took 3.4 to 4.1 s each after a first of 11.8 s, where the laptop took 5.3 to 8.8 s, and they differ from the laptop's by 0.13 to 0.15 of 255 per pixel on average. 121 frames of the 480p video took 1.86 s each, where the laptop took about 3.0 s, and the Radeon was 92 to 97% busy while they rendered.

**The veil gown's look (2 December).** The dance's visual goal is a picture of dancers in tiered net gowns with long veils whose edges carry light, on a mirror floor at dusk ([the costume's notes](../../humanities/dance/garment/costume.md), "The veil gown"). What the renderer draws for it:

- `--light dusk`: the form rig on a polished black floor under a sky graded from a low orange horizon through rose to violet, with far lamps along the horizon, a rose and a violet back light so that net lit from behind glows, clear air (in haze each lamp above her showed as a pale disc in the sky), AgX's punchy look (under the base look a lit red paled toward salmon) and a soft glow added in the compositor round whatever is brighter than the picture's white, since the path tracer has no bloom. Lamps are hidden from the camera.
- The `net` look, for garment files written by the costume runner. Such a file brings each face corner's pattern coordinates and each vertex's distance from the nearest free edge and place along it. From the first the look draws a diamond weave (3 mm across for the gown's net, which reads as sheer cloth except close up; a first weave 12 to 14 mm across with thick threads read as netting). From the others it lays a lace border along every free edge: `lace_tile` draws one repeat of the lace as an image (a scalloped edge, a fan of petals over a row of eyelets and a closing line, on a diamond ground), the trim's own coordinates count repeats along the edge, a whole number round a closed hem, and the scallop's line carries a thread that emits light. Files without those fields get a plain band and a straight thread.
- `--costume veil`: what lies on the body, as one shell cut from the body's rest mesh and skinned as she is: fitted net sleeves from a gold band on each upper arm to a gold cuff, a strap over each shoulder, a chain at the base of the neck. Each edge is cut in the material from a field stored on the vertices (height along the hanging arm, distance from the strap's line, distance from the chain's line), so the edges are clean whatever the mesh. A cord wound twice round the waist is drawn on a band shell; its knot, a drop at each ear, a pendant and a clip where the hair is tied follow one segment each. The slippers are low-cut gold shells over footed leggings, whose toe box takes each cross-section of the foot out to its own envelope so that the slipper spans the gaps between the toes (the earlier slipper covered the foot to the ankle, followed every toe, and read as a pale sock); the toe box is still lumpy in close views.
- Hair worn half up comes from the hair run (`--half-up`); the renderer adds the clip and two beads at the tie.

`cloth_body_mpfb/` holds the cloth's body for the MakeHuman dancer as the costume files read it: `dress_form.py`'s dress form with slim clavicles, and the bodice spheres and hand pieces that `humanities/dance/garment/fit_body.py` fits to the skin `export_cloth_body.py` writes.

## Pipeline

`render.py build` (Blender side):

1. Imports the collection "Body Female - Realistic" (body and both eyes), turns it to face +x with its left on +y,
   centres it and puts the soles on z = 0.
2. Measures the mesh's joint landmarks and compares them with body.json (rules in `measure_landmarks`).
3. Builds a fit armature at the mesh's own joints (A-pose), takes Blender's heat weights on the 10.6 k-vertex base mesh,
   and cleans them by rule (below), then applies two multires levels (169 k vertices; the subdivision interpolates the
   weights).
4. Reposes the mesh into body.json's rest pose: each limb bone is rotated onto body.json's rest direction, stretched
   along its axis to body.json's length and placed on its joint centre; the trunk, neck and head keep the mesh's shape.
5. Builds the render armature from body.json's joint centres alone (21 parentless bones, one per segment) and binds the
   reposed mesh to it with the same vertex groups.
6. Adds the costume zones (leotard, slippers, yoke), the face and hair, the eyes and the materials, and saves the
   rigged dancer.

`render.py render` opens the rigged dancer, keys every bone from the motion, builds the stage, lights and camera, adds
garments and renders.

Driving: each bone follows its segment's world pose. With the bone's rest matrix `[R_r | h]` and the segment's pose
`(q, p)`, the bone's basis is `rest^-1 [R(q) R_r | p]`, keyed every render frame (30 fps, linear interpolation between
the motion's 60 fps samples, normalised lerp for the orientations). The root moves with the pelvis segment.

## Designed by hand and generated by rule

Designed by hand (choices in the code, judged on renders):
- the costume: a camisole-cut leotard in deep wine as a smooth vertex-field zone of the body material (high-cut leg
  line, scoop neck and back, sleeveless), 1.8 mm proud of the skin, with the fabric bridging hollows (cleavage, navel,
  spine groove); pale pink satin slippers below 5.5 cm; a yoke zone for the sheer yoke of the design stills,
  running from under the leotard to a jewel neckline at the base of the neck and over the shoulders to the shoulder
  point, its armholes on the leotard's armhole line (summed arm weight 0.32), with a hem band 4 to 6 mm wide inside
  its neckline and armholes. The neckline follows the neck, taken as an elliptic cylinder of semi-axes 6.0 cm front
  to back and 7.0 cm across about an axis leaning forward with it (x = 0.012 + 0.4 (z - 1.36) m), so it meets the skin
  at the jugular notch (z 1.337 m), at the sides of the neck's base (1.39 m) and just below the seventh vertebra
  (1.39 m);
- the hair: a dark base cap 1.5 to 6 mm off the scalp that thins out at the hairline, about 13.7 k hair-curve strands
  combed over it to a classical bun at the crown, 2.6 k strands wound round the bun, all rigid with the head bone;
- the face: lips (the base mesh's lip face sets), brows (an arch above each eye, 2.5 mm lower and fuller at the inner
  end since 6 November) and a dark lash line along each lid's margin, dense above and light below, as colour fields.
  The base mesh's open eyes showed white all round each iris, a stare that read as uncanny; since 6 November the
  build turns each upper lid down about its eye's centre (13 degrees over the lid's middle, nothing at the corners) so
  it covers the top of the iris, raises each lower lid 4 degrees and lifts the corners of the mouth 1.2 mm
  (`soften_face`). The lids slide over the eyeball and stay outside it. The eyes' whites are softer (sRGB 0.80, 0.76,
  0.72 from 0.86, 0.83, 0.80) with a dark limbal ring at the iris's edge, the skin a little rougher with shallower
  scattering (roughness 0.6, specular 0.32, 3 mm, from 0.55, 0.38 and 3.5 mm, which read as wax), and the hair cap's
  combing broken by six times the noise with half the bump, so it no longer reads as a ribbed swim cap. The base
  mesh's fingers stay splayed: a curl about the knuckles' line, its palm direction taken from the hand's thinnest
  axis, creased a wrist and twisted the other hand on 6 November, and the mesh does not separate the fingers;
- materials: subsurface skin (warm medium brown, red-weighted scattering radius), knit leotard, satin slippers, hair,
  eyes with iris and pupil from the angle to the eye's axis; at render time, the bodice's matte silk and satin looks
  and the yoke's chiffon (a BSDF in 0.35 of the fabric's colour plus 0.25 of the skin's albedo, for light passed
  through the threads to the skin and back, with a soft sheen, mixed over the skin). The yoke has no weave bump: a
  0.5 mm weave, below a pixel at these framings, made 80-sample stills come back black on the integrated GPU;
- the stage: matte black Marley (roughness 0.52 to 0.68), a curved cyclorama with an emitted dusk wash (amber horizon
  to deep indigo), a black ground row at its foot, light haze;
- the lighting (`--light soft`, the default since 3 November): booms at shin, mid and head height on both sides (a pale
  warm tint stage left, a pale cool one stage right) at 0.8 of the stage rig's power, the shin-level pair at 0.4 so the
  legs light like the rest of her, a soft front key of 950 W, a soft fill from the camera's side, a high back rim of
  2.1 kW and a top pool that follows the dancer, graded with AgX's base contrast. `--light stage`, the earlier rig, has
  the booms in warm amber stage left and steel blue stage right (2.2-2.7 kW each), a key several times dimmer than a
  boom, a 4.2 kW rim and AgX's medium-high contrast; under it the skin turns orange or blue-grey with the side it faces
  and the face goes dark when it turns from the booms to the camera, which reads as jarring changes of skin tone between
  frames;
- the camera: 50 mm at f/2.8 following the smoothed centre of mass (across the floor with sigma 0.8 s, in height with
  sigma 0.35 s, aimed 6 cm above it). Phrases in place: 5.5 m away at a 30 deg bearing from the dancer's front, 1.1 m
  high. Travelling phrases (more than 1 m of travel): 6.8 m away, square to the travel so the line reads in profile.
  Since 6 November the distance is a floor: frame by frame the camera stands farther back while the body reaches past
  the frame's height above or below the aim (the segments' origins plus 22 cm for the crown, 20 cm for the fingertips,
  12 cm for the toes' tips and 10 cm for the feet, with 15% of the height spare), starting 0.7 s ahead and smoothed with sigma 0.35 s, so
  it dollies back to 7.5 m for a salto whose feet left the frame at the top at 5.5 m, and stands at
  6.1-6.3 m for the canopy, whose raised sleeves touched the top of the frame at 5.5 m, and 6.8-7.1 m for the leap.
  The lighting rig turns with the camera bearing and travels with the dancer; the cyclorama is centred on the path.

Generated by rule (repeatable from the scripts):
- landmarks and the landmark check;
- the weights: Blender's heat weights, then left/right masks at the midline, arm groups removed from the legs and lower
  trunk, the upper arm allowed onto the torso only at the deltoid cap, thigh, shank, foot, toes and clavicle bounded in
  height, then Blender's own smooth (4 passes), clean, limit to four and normalise. The head and neck are weighted by
  height up the neck, from its base (the notch in front, the seventh vertebra behind) to the jaw line and the skull's
  base: thorax to neck over the lower half, neck to head over the upper half, and everything above the jaw line (face,
  jaw, mouth) rigid with the head. The artist's head set also covers the neck, and the jaw and mouth are a set of their
  own; until 2 November the rules held the neck rigid with the head and left the jaw half on the neck, so the mouth
  opened and the throat creased at its base whenever the head moved on the trunk;
- the skinning stack: leotard thickness (Displace), linear-blend Armature, a dual-quaternion Armature mixed in over the
  hips and lower trunk (`dq_mix`), Corrective Smooth (length-weighted, 8 iterations, masked off the head, hands and toes);
- the hair strands' paths (each step toward the bun in the scalp's tangent plane, snapped back to the cap);
- the camera path (Gaussian-smoothed centre of mass, sigma 0.8 s) and the top pool's path.

## A performance as one file, and its rough playback (3 December)

Until this date a sample was made by hand: a cloth run started from one script, a hair run from another, stills from a third with the look's twelve options retyped, and nothing recorded which outputs a change had made out of date. Two tools replace that ([the dance's plan](../../humanities/dance/plan.md), tools 1 and 2).

**The rough playback** ([playblast.py](playblast.py)) draws a cloth run without Blender and without the graphics card: the cloth, each piece in its own colour with its free edges in gold, the body the cloth collided with (the costume's dress form, so the drawing shows what the cloth felt), the simulated hair's strands, and a floor grid, from two bearings side by side. Every surface is drawn as shaded points through a depth buffer, and the camera is the renderer's follow camera, so a bearing and distance frame here what they frame in a render. It writes a sheet of moments (every second, one row for each view) and an H.264 clip of the whole run with the time and the run's review numbers (`humanities/dance/garment/review.py`) written on each frame. Everything is opaque and unlit: it shows shape, timing, winding and collisions, and leaves colour, sheerness, light and the dancer's own skin to the renderer. The veil gown's 10.4 s run (60,807 vertices, 313 frames, two views of 640 by 360, with 3,000 hair strands) is read into numbers and drawn in 1.1 minutes together on 12 processes of the GEEKOM; the same section path traced as a 480p clip took 57 minutes on its Radeon. Beside the sheet it writes the same moments as pages (`OUT_STEM_pageN.png`): the first view cut to the dancer, twelve moments to a page 1,600 pixels wide, which an agent can read whole where a long run's sheet is several thousand pixels across.

**The performance file** ([performance.py](performance.py), schema `terluna.dance-performance/1`; the first is [performances/veil_gown_whirl.json](performances/veil_gown_whirl.json)) names everything one piece is made from: the world, the motion, the dancer, the costume file, the hair, the look's options, the playback's views and the camera shots. The runner turns it into units and builds, in order, whatever is missing or out of date:

| Unit | What it makes | Time for the veil gown on the whirl section (GEEKOM) |
|---|---|---|
| `preview` | a coarse cloth run, a quarter of the vertices | 3.5 minutes on the Radeon |
| `look` | the preview's numbers, sheet and rough clip | 0.9 minutes, processor only |
| `hair` | the hair run | 14.6 minutes on the Radeon |
| `cloth` | the full cloth run | 21.9 minutes on the Radeon |
| `review` | the full run's numbers, sheet and rough clip, with the hair | 1.1 minutes, processor only |
| `shot:NAME` | one path-traced still or clip | about 1 minute a still; 57 minutes for the 480p clip |

`run` stops by default at `look`, so the preview's playback is seen before the full run is paid for; `--to review` goes on through the hair and the full cloth; shots are rendered only when named (`--shots wide2,clip`). `status` lists each unit's state, the time it took, and the reason it is out of date.

A unit's key is the hash of what it is made from: its own entries in the file, the contents of the files it reads (a costume file together with the body files it names), and the keys of the units it needs. So a new exposure or camera bearing puts only shots out of date; a new hair length the hair, the review and the shots that show hair; a costume edit both cloth runs and all that is drawn from them, and not the hair. A unit rebuilt puts whatever was drawn from it out of date. The source files a unit ran are recorded with it; `status` says when they have changed since, and they count as a reason to rebuild only under `--code`, since otherwise a comment edited in the cloth solver would cost a full run. `adopt` records an existing run as a unit's output after checking that it was made from the same costume file, motion, world and settings; the veil gown's cloth and hair runs, made before the file existed, were adopted so. `--set KEY=VALUE` changes an entry for one call (`--set name=veil_fig_wide --set motion=...`), and the variant runs under its own name in a folder of its own, so one file serves a study of several motions; the veil figures were run so ([humanities/dance/veil](../../humanities/dance/veil/README.md)).

Units that use the graphics card wait for the machine's one slot in order of arrival (a lock and numbered tickets in a folder on the drive), so two runners never simulate or render on the card at once; `performance.py slot NAME -- COMMAND` puts a job started by hand in the same queue, and `performance.py queue` shows who holds the slot and who waits. The machine's own settings stay in its environment and out of the file; on the GEEKOM a wrapper on the drive (`dance-runs/performances/perf.sh`) sets them.

**How far the preview can be trusted.** On the veil gown the 3.5-minute preview gave the fault the 21.9-minute run showed. How far each veil has wound round the dancer follows the full run's value frame by frame (correlation 0.96 for the left veil and 0.99 for the right; root-mean-square difference 0.15 and 0.07 turns), and each veil passes half a turn at 5.4 s and 4.4 s against 5.3 s and 3.7 s. The preview reads the worst winding low (0.89 and 0.96 turns against 1.22 and 1.16), and it shows none of the gathers and ruffles, whose folds are smaller than its cells. On a second motion (the whirl with the arms held wide, [humanities/dance/veil](../../humanities/dance/veil/README.md)) the preview again read the worst winding low (0.65 turns against 0.80) and read the share of the veils' cloth lying on the dancer ten points low (18% against 28%): it ranks runs and under-reads how much cloth lies on her. One costume, two motions.

**The motion's checks.** Before it builds anything the runner reads what the motion file says of itself (`humanities/dance/motion/checks.py` writes it at the solve): a motion that fails its checks is refused with the failing checks named, since cloth on it would be evidence of nothing; `--set allow_failed_motion=true` dresses it as a study of the failure. A marginal motion and a sketch are dressed and the log says which they are. A command started inside the card's slot (`jobs.py run --card`, or `performance.py slot`) passes the queue when it asks for the slot itself; until 3 December it queued behind its own holder and waited for ever.

Checks ([tests/](tests), `python -m pytest visualization/dance/tests`, 32 tests): the runner builds every unit after what it needs and then nothing; each kind of change puts out of date the units named above and no others; adoption refuses a run made from another costume file, world or setting; three jobs take the card one at a time in order of arrival; the playback's camera frames as the renderer's lens does, the nearest surface wins each pixel whatever the order drawn, and a sheet held in front of a body hides it from the front and is hidden by it from behind.

## Files

- `render.py`: the Blender side (build and render).
- `run_render.py`: the launcher.
- `playblast.py`: the rough playback of a cloth run, drawn on the processor.
- `performance.py`, `performances/`: a performance as one file, its runner and the graphics card's queue.
- `tests/`: the runner's and the playback's tests.
- `test_sheet.py`: the kinematic test skirt for the garment path.
- `export_cloth_body.py`: the dancer's rest skin over the bodice and on the hands, for the cloth's body.
- `cloth_body_mpfb/`: the MakeHuman dancer's cloth body (dress form, bodice spheres, hand pieces).
- `palettes/wine_veil.json`: the veil gown's colours on the body.
- `dress_form.py`: measures the built dancer's skin against body.json's capsules and writes `dress_form.json`
  (schema `terluna.visualization.dance-dress-form/1`), the collision body for dressed renders' cloth. body.json's
  capsules lie inside the rendered skin by up to 5 cm at the thighs, and the rendered waist sits 5 cm forward of the
  abdomen capsule, so cloth simulated on them passed through the skin and the waistband sank into the waist. The
  form splits each limb capsule into three tapered pieces reaching the skin (95th percentile of its distance from the
  axis near each node, over skin within the capsule's span; the hands keep their capsules inside the sleeves' cuffs), turns the trunk's upright capsules
  into left and right pairs spanning its cross-section, and gives the waist's outline for the waistband. It is a
  stand-in until the body model and the rendered mesh are fitted as one body (question 1). Rebuild it after
  `--rebuild`: `blender -b DANCER.blend --python visualization/dance/dress_form.py -- --out visualization/dance/dress_form.json`.

The rigged dancer, renders, assembled scenes and PC2 caches live on the drive under `dance-runs/renders/`; the landmark
check and its proposal live in `agents/render/`.
