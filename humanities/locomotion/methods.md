# Measuring a repeating stride

This is the technical companion to [Walking and loping on the Open Moon](README.md). It describes a discrete optimal-control calculation and a separate check of the resulting poses. Empirical observations, the sport convention and interpretations for daily life are in the study. The numerical body is the same one used in the dance prototype. The choreography engine fixes contact times in a score and works between prescribed states. The [stride solver](stride.py) searches over cyclic trajectories and multiple possible durations of support.

## Reproduction and inspection

The laboratory environment is described in [the dance dependency list](../dance/requirements.txt). The study used its Python 3.13 interpreter, with CasADi 3.7.2 and its IPOPT solver installed in an isolated directory. From the humanities worktree root, with the existing laboratory environment active, these commands build the motion products, check them and prepare the offline viewer. The local interpreter used for this run is `/media/projectspace/terluna-research/venvs/dance/bin/python`.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m pip install --no-deps --only-binary=:all: --target research/runs/locomotion/packages casadi==3.7.2
export PYTHONPATH="$PWD/research/runs/locomotion/packages:$PWD"
python -m humanities.locomotion
python -m visualization.locomotion.build
python -m pytest -q humanities/tests/test_locomotion.py visualization/locomotion/test_viewer.py
```

The [entry point](__main__.py) resumes from saved trajectories under `research/runs/locomotion/`. For a fresh run use an empty run directory apart from the optional packages. Caches depend on input parameters, the body and solver sources. Recompute if the numerical environment changes. The [report](report.py) audits each trajectory and records hashes in [results.json](results.json) together with the reference calculations. The [table](results.csv) has one row per attempt, including unsuccessful searches. The viewer at `research/runs/locomotion/strides.html` reads the generated examples at build time. It can be opened locally without a server. Each example is a standard [lab motion file](../dance/motion_io.py) with one complete two-step cycle, the duplicate endpoint omitted. The file includes the body's joint coordinates, sampled contact loads, world poses, centre of mass, actual sample rate and evidence statement. The viewer shows individual samples with a moving camera. Its paths and traces provide a way to inspect the source poses. They do not establish what happens between samples.

## Model and inputs

- [Body](../dance/body/model.py) and [sources](../dance/sources.json). The masses of the 21 links sum to 54.9945 kg, nominally 55 kg. Body dimensions, principal moments of inertia, allowed joint directions, torque scales and sole points come from the dance body's specification. Its strength assumptions describe a trained body. There is no explicit fatigue or muscle force–velocity law.
- [World inputs](study.py). Moon gravity is the shared gravitational parameter divided by squared radius. Earth uses shared standard gravity. Mars uses the shared DE440 gravitational parameter and the volumetric mean radius of 3,389,500 m from World-crafting Lab, `lab/worlds/mars/world.toml` at revision `69b6a10`, Git blob `6638c9adcc720cd44a7983ecb317def0f8e3efb2`. These are surface gravity controls. Mars excludes rotation. The main search sets air resistance to zero to isolate gravity. A separate resistance test takes density from [the lab worlds](../dance/worlds.json) and applies ½ρAv² at the pelvis using mean speed and an assumed drag area A.
- [Grip](../sport/state.py). Coefficients 0.5, 0.8 and 1.2 are the sport study cases. The extra 0.2 is a low-grip stress case. They are scenarios. The model assumes a rigid floor and rejects slip at a supporting point. A loose regolith surface could yield.
- [Level-height reference](reference.py). The point-mass solution checks the principle of continuous contact with variable leg length. The 1.62 m/s² for the game comparison is the controller's rounded gravity. The kinetic and oxygen comparisons use the input identities and conditions in the main study.

The search has 15 position coordinates per node. Three locate the pelvis, two control trunk pitch and lumbar yaw, two control shoulder pitch with extended arms and each leg has abduction, thigh pitch, knee flexion and absolute foot pitch. A coupled ankle and subtalar rotation keeps the sole from banking. The remaining joint angles stay fixed, including the toe joint. Their holding torques still count. The torso and pelvis pitch together, so the reported angle measures that segment group relative to vertical. It is neither a whole-body fall angle nor the angle of the resultant ground force.

In forward travel we solve one step with the other step obtained by leg exchange and reflection across the direction of travel. The shuffling body faces across the path. A complete two-step solution then permits different motions of the lead and trailing legs, with step times equal. The feet must stay in order and apart. All cases repeat after translation, including across the seam used for computing accelerations. Step time varies between 0.18 and 0.90 seconds unless a game timing is specified. The lower and upper bounds are modelling choices. Further bounds on angles and rates in [stride.py](stride.py) restrict the search to a subset of the possible motions. The independent capsule test checks the opposing limbs and arms against the head, following the dance study. It leaves other possible collisions open.

## Contacts, mechanics and objectives

Let T be the time between successive footfalls and n the number of intervals per step. In the table, `stance` gives the targeted contact duration divided by T. The solver sets m = round(n × stance) and uses the interval from node 0 through node m for each foot. Thus m/n = 1.2 permits 0.2 T of shared support per transfer, 1 gives an immediate exchange and 0.5 gives a flight of 0.5 T. The per-leg duty factor is m/(2n). Overlap and flight in seconds refer to the prescribed geometry. A permitted contact can unload early. The normal-force trace is essential for reading a transfer.

At a flat sole, two heel points, two points under the ball and one toe point can carry load. Rolling permits load only at the heels in the first 15% of contact and only at the toe beyond 72%, with a flat interval between. Each permitted pivot remains fixed to its footprint. Swing clearance rises to at least 35 mm at midswing with a squared sine profile. Tangential forces at each point obey |Fx| + |Fy| ≤ μFz. This diamond is inside the circular Coulomb cone and penalizes diagonal pushes more strongly. Grounded solutions require at least 5% of local body weight in total vertical force at every node, including support exchange. This is a numerical reserve chosen for the experiment.

[Discrete inverse dynamics](dynamics.py) sums forces and moments from each distal link back to the pelvis. With step size Δt, each segment centre contributes its mass times its centred second position difference divided by Δt², with gravity subtracted from acceleration. The intrinsic rotational moment follows from taking the same differences on material points. For inertia I, the matrix of second mass moments is C = tr(I)1/2 − I, where 1 denotes the identity matrix. With segment rotation R at the current node, sum the two neighboring rotations, multiply by C and by the transpose of R, then take the axial vector of the resulting matrix minus its transpose and divide by Δt². This includes the rotation of the inertia axes. The free pelvis must have zero unbalanced force and moment. Each joint's torque must remain within the applicable directional limits.

The base objective divides a time average by speed. Inside the average it sums squared torque fractions, 0.015 times the sum of squared joint rates normalized by the chosen rate scales and 0.004 times the sum of squared contact-point forces normalized by body weight. These are design weights for a comparison. In the [smoother variant](smooth.py), foot pitch stays between −0.35 and +0.80 radians. The objective adds 10⁻⁵ times squared rates of change of each foot's total force in body weights per second and 2 × 10⁻⁷ times squared angular accelerations in radians per second squared. The score has no metabolic calibration. Compare scores only within a common objective, speed and mesh.

Positive mechanical work integrates the positive part of net joint power at each segment connection using centred angular velocities. The sum can miss co-contraction, negative work, tendon storage, force maintenance and collision losses. The additional work sensitivity first tried a rounded positive part, which failed to solve within 100 iterations in four cases. The [second formulation](posture.py) represents the positive part by a variable constrained above both zero and joint power and starts from a solved motion. Minimizing with coefficient 0.05 on work per mass and distance solved all four. It can drive sampled joint work implausibly low. It tests the ranking, and provides no estimate of oxygen uptake.

## How to read the table

| Columns | Meaning |
|---|---|
| group, family, speed, gravity, grip, n, stance | Experiment, contact and posture family, m/s, m/s², friction coefficient, intervals per step and contact duration divided by step time |
| drag, work, step | Constant opposing force in N, rounded work weight and fixed step time in s. Zero step time frees the timing. The exact work variant is identified by its group. |
| status, flags, motion | Numerical solver status, subsequent screening verdict and example filename without extension. Blank metrics denote an unsuccessful solve. |
| step_s, step_m, cadence_per_min, flight_s, overlap_s | Timing, distance and step count from the solved period and contact schedule |
| score, work_J_kg_m, vertical_cm, com_height_m | Objective, positive mechanical work, full vertical excursion and mean height of the whole-body centre of mass |
| lean_deg, heel_deg, toe_deg | Mean trunk pitch, toe-up pitch at touchdown and heel-up pitch at release for the left foot |
| min_weight, peak_weight, low_load_nodes | Total vertical force extrema relative to local weight, and samples below the grounded reserve |
| peak_joint, torque_fraction, separation_mm | Most heavily used joint, directional peak fraction and minimum signed capsule clearance |
| floor_min_mm, anchor_error_mm, min_normal_N, friction, cone_error_N | Lowest sole point, maximum placement error, least normal force, largest shear-to-normal ratio above 0.01 N and maximum circular cone excess |
| balance_N, moment_Nm, mean_force_error_N | Largest absolute component of residual force or moment at the pelvis, and cycle-average force error |
| pin_force_fraction, pin_moment_Nm, pin_min_weight, pin_torque_fraction | Maximum resultant force disagreement as a fraction of body weight, maximum moment disagreement, re-estimated minimum support and maximum directional torque fraction |

The grid compares flat soles with flexion at most 40° during support (`walk`), flat soles with unrestricted trunk within the free bounds (`flat`), obligatory heel and toe rotation (`roll`), optional rotation within the rolling schedule (`free`), a lateral shuffle, a 20–30° lean, and flexion of at least 45° or 65° (`bend` or `crouch`). The game lope uses fixed timing. The cross-gravity comparison uses the common rolling schedules 1.2, 1.0, 0.8 and 0.5. The Moon sweep also includes 0.3, intermediate timing ratios and flat contacts. Tests with deep flexion or a lean retain the rolling option in groups ending in `_rolling`. The [arm comparison](arms.py) requires the two shoulder pitches to sum to minus twice the trunk pitch, which offsets the two arms around vertical at zero lumbar yaw. The [upright control](comparison.py) limits pitch to −0.10 through +0.14 radians. The optimizer searches locally and ranks discrete alternatives. It cannot discover a new sequence of contacts outside the alternatives.

## Numerical checks

The [audit](audit.py) embeds the solutions in the lab's full Pinocchio body with 48 velocity coordinates. It compares the centre of mass and all ten sole point positions with the independent kinematics. Pinocchio then computes inverse dynamics using centred joint velocities and accelerations, applying the saved ground forces at the actual points. This differentiates the joint trajectory instead of the segment centres. The two operations differ at finite resolution, especially when a heel lands or a foot rotates rapidly. A negative re-estimated minimum support invalidates a grounded candidate. In flight a small deviation from zero instead measures residual error.

Of 234 attempts, 226 reached a solution. The screen flagged 14 of these, including seven at their strength limit, nine with a sign disagreement on grounded support and one with excess overlap. Three have both strength and support flags. The remaining 212 passed the discrete checks. Limits are 0.002 N or N m on component residuals, 0.01 mm on placement, 0.001 N on tensile or excess shear force and 5 mm of limb overlap. The strength check rejects a discrete fraction within 10⁻⁶ of one or an independent fraction of at least one. A clear row can still have a large force discrepancy. In particular, it does not certify the path between samples or establish stability against disturbances.

| Intervals per step | 1.42 m/s grounded | 1.42 m/s lope | 2 m/s grounded | 2 m/s lope |
|---|---:|---:|---:|---:|
| 20 | 13.5% | 10.0% | 28.1% | 11.1% |
| 30 | 7.2% | 4.8% | 15.6% | 4.7% |
| 40 | 4.4% | 2.3% | 9.2% | 2.4% |
| 50 | 2.7% | 1.3% | 5.8% | 1.4% |

Entries are peak force disagreements relative to local body weight for the smoother pairs at grip 0.8. Separate optimizations at successive resolutions preserve the lower lope score for each pair. From 40 to 50 intervals, step times change by under 4% but scores change by about 7–10%, and the 2 m/s grounded peak torque fraction rises from 64% to 71%. Absolute costs and strength margins remain sensitive. These are neither convergence to an exact optimum nor a forward simulation of passive or controlled stability.

A discriminating next measurement would compare continuous total foot force and trunk and arm angles at fixed speed with and without an instruction to stay grounded. Pair it with oxygen uptake and preferred speed after adaptation. A persistent unloading gap would reject a strict grounded interpretation even if a coarse walking classification remained unchanged. Similar costs with opposing arm swing and with the arms held back would weaken any claim that the model's preferred arm posture is necessary.
