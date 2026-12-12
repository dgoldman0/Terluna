# Comparing footfall patterns

[Hopping, skipping and asymmetric bounds](README.md) asks how much difference the order of the two feet makes to the same traveller. The reference is a periodic stride of the [first study's body](../methods.md), a 1.64 m trained adult with a nominal mass of 55 kg. The [solver](solve.py) uses the same discrete segment equations, directional torque limits, angular bounds, friction diamond, foot landmarks and five terms of the smoother objective. The controlled change is how the feet may exchange support. An upper limit of 1.20 s per beat allows a pair to take longer than the 0.90 s allowed per single step in the first study.

## Reproduction

Use the [movement laboratory environment and CasADi setup](../methods.md#reproduction-and-inspection). From the worktree root run the following commands. Each calculation resumes from a cache under `research/runs/locomotion/bouncing/`. Starting from an empty directory there forces a fresh solve. Recompute after changing the numerical environment.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH="$PWD/research/runs/locomotion/packages:$PWD"
python -m humanities.locomotion.bouncing
python -m visualization.locomotion.build
python -m pytest -q humanities/tests/test_bouncing.py visualization/locomotion/test_viewer.py
```

The [entry point](__main__.py) runs both [the main comparisons](study.py) and [the shorter contacts](duration.py). The [report](report.py) repeats the checks and writes [one row per attempt](results.csv), [source identities and versions](results.json) and ten two-beat examples in the [movement laboratory format](../../dance/motion_io.py). The [viewer](../../../visualization/locomotion/build.py) reads either complete set of local examples or combines the two studies when both are available. Open `research/runs/locomotion/strides.html` locally. For both studies on a fresh checkout, also run `python -m humanities.locomotion` before building. A mismatched table, stale trajectory or incomplete set requires rebuilding the affected report and examples.

## Contacts and the period

The [schedule](pattern.py) specifies the interval from first touchdown to the next first touchdown as one beat of duration T. The beat advances D = vT along a hard level floor. Each foot moves on its own side of the midline at a lateral offset chosen between 0.055 and 0.19 m in stance. In a pair the second footprint is between 0.06 m and D − 0.06 m ahead of the first. A two-foot hop puts both feet at the same forward coordinate. The left foot lands first in the initial beat of the paired trials.

| Family in the table | Touchdowns in successive beats | Time on each foot | Delay to the second contact | Time with neither foot down |
|---|---|---:|---:|---:|
| walk | L then R on successive beats | 1.20 T | — | 0 |
| lope | L then R on successive beats | 0.50 T | — | 0.50 T |
| hop | LR together each beat | 0.50 T | 0 | 0.50 T |
| skip | LR then RL | 0.30 T | 0.20 T | 0.50 T |
| gallop, lead | LR then LR | 0.30 T | 0.20 T | 0.50 T |
| bound | LR then LR | 0.25 T | 0.35 T | 0.10 T and 0.40 T |
| split | LR then RL | 0.25 T | 0.35 T | 0.10 T and 0.40 T |

The table gives the principal trials. The two changes of order repeat a foot across the long flight. The body configuration and forces in the second beat follow by reflection and leg exchange in walk, lope, skip and split. The other four repeat by translation alone. The hop permits different forces on the two feet. The trial called `lead` also keeps the right ankle at least 5 cm ahead at every sample. That clearance is a modelling choice for testing a persistent lead. A foot that always lands second can otherwise move behind the other foot during swing.

The solver chooses T between 0.18 and 1.20 s, unless the trial supplies it, and searches the pose and ground reaction at each of n uniformly spaced nodes per beat. Initial timing is 0.60 s, with a flat-footed inverse kinematic guess. Support includes both endpoints. The allowed loaded landmarks are the heels during the first 15% of each contact, all sole points through 72%, then the toe. The forefoot control replaces the initial heel points with the toe. The unloaded sole clears a 3.5 cm sine-squared envelope over the swing. The sole can rotate about its loaded edge. Every scheduled foot must carry at least 5% of local weight on every contact node in the airborne patterns, including endpoints. For the walk the lower bound is on total support. The timing columns give interval lengths, while forces and work use the actual sampled values including the endpoints. This distinction particularly affects brief landings.

## Comparisons and checks

All rows use the shared lunar gravity of approximately 1.6242 m/s². The principal cases assume grip 0.8 and omit air resistance. The 20-interval grid compares the first six families at 1.10, 1.42, 2.00, 2.50 and 3.00 m/s. At 2 m/s the controls vary one assumption at a time. They set support to 40% or 60% of the beat, change the initial contact to the toe, lower grip to 0.5, apply constant resistance of 1.40 N from the [atmosphere scenario](../../dance/worlds.json) at 1.40 kg/m³ with an assumed drag area of 0.50 m², or fix T at 0.60 s. For paired landings, the difference between individual stance and delay stays at ±0.10 T as support varies. The spacing trial changes the two flights to 0.20 T and 0.30 T. The extra lope and hop comparisons try 30% support at 40 and 60 intervals, then 40% at 60. The finer speed trials and the 20–80 interval comparisons test how the answer depends on sampling. Two landings in a beat get less time resolution per landing at the same n.

The score adds squared joint torques relative to their directional limits, normalized squared angular rates weighted by 0.015, squared point forces in local weight units weighted by 0.004, squared rates of change of each foot's total normalized force weighted by 0.00001 and squared angular accelerations weighted by 0.0000002. Divide the sum by n and speed in m/s. Each term is recorded separately. The coefficients penalize abrupt motion. They have no calibration to oxygen uptake or muscle fatigue. Positive work is measured after solving.

The [audit](../audit.py) uses the first study's [discrete balance, friction, support, placement, strength and collision checks](../methods.md#numerical-checks). It also compares joint velocities, accelerations and torques in a second inverse dynamics calculation using the full body in Pinocchio. The report checks all scheduled loads against an independent expansion of the two beats. Its positive leg work sums positive net power separately at hip, knee, ankle and fixed toes, including swing. It combines rotations at a common centre before taking the positive part. The two calculations share the body, poses and external forces. Agreement checks the numerical calculation, leaving the contact model and human applicability open.

## Reading the recorded quantities

The [earlier column guide](../methods.md#how-to-read-the-table) describes the shared checks. Here `step_s`, `step_m` and `cadence_per_min` count beats. `landings_per_min` counts each foot separately, even in a simultaneous hop. The remaining quantities describe the following properties.

| Columns | Interpretation |
|---|---|
| support, stagger, strike, fixed_s, min_lead_m | Fraction of beat with any support, paired overlap or short flight as a fraction of T, initial point choice, imposed period in seconds and required forward ankle separation in metres. Zero period frees the timing. |
| contact_s, main_flight_s, short_flight_s, flight_s, overlap_s | Per-foot stance duration, long and short flights, their sum and double support in seconds. |
| mean_wait_s | Mean delay to any support for a uniformly timed cue, treating every grounded instant as immediately usable. For gaps of lengths dᵢ this is Σ dᵢ²/(2T). The chance of being in gap i is dᵢ/T and its mean remaining time is dᵢ/2. |
| offset_m, half_width_m, min_ankle_lead_m | Separation of the two paired footprints along the path, lateral distance to a footprint and minimum forward right-minus-left ankle position during beat one, in metres. |
| minimum_supported_weight, peak_one_foot_weight | Smallest required load observed on the prescribed support nodes and largest single-foot force, both vertical and divided by local weight. |
| first_support_share, first_forward_m_s, second_forward_m_s | For pairs only, first foot's share of vertical impulse in beat one and each foot's net forward impulse divided by body mass. Their signed sum recovers drag impulse per mass. |
| left_support_share, left_work_share, pin_left_work_share | Left fraction of vertical impulse and two estimates of the left fraction of positive leg work over the two beats. |
| leg_work_J_kg_m, pin_leg_work_J_kg_m, L and R joint columns | Positive leg work per kilogram and metre by each method, then the primary estimate by side and joint. The whole-body work column also includes the upper body. |

A clear row can have a large `pin_force_fraction`, the largest disagreement in resultant force divided by local weight. Use it alongside refinement and the flags. Failure to find a solution, a strength limit, a constraint violation and sensitivity to resolution have different meanings. No row establishes metabolic economy, how well a person could recover from a disturbance or the maximum speed attainable with a gait.
