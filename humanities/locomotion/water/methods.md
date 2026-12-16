# Vertical motion through a free surface

The [water leap study](README.md) asks whether a swimmer can rise completely out of still water without a push from the bed. A second calculation starts with support from a level bed. The [mechanics](model.py) solve for the height and vertical speed of the centre of mass. Prescribed changes of posture move the limbs relative to it. The [experiments](study.py) vary the posture, stroke and water forces. These choices allow tests of specific mechanisms without solving joint torques or flow around a moving body.

## Reproduce the study

Use the [movement laboratory environment](../methods.md#reproduction-and-inspection) from the repository root. This calculation used Python 3.13.7, SciPy 1.16.2 and pytest 9.0.2. It needs neither a game installation nor a network connection.

```sh
python -m humanities.locomotion.water
python -m visualization.locomotion.water
python -m pytest -q humanities/tests/test_water_leaps.py visualization/locomotion/test_water.py
```

Open `research/runs/locomotion/water.html` locally. Choose **Finishing the ascent** for three identical starting states. Switch from feet to centre of mass in **Drawing the feet up** to see the two heights change in opposite directions. The [viewer builder](../../../visualization/locomotion/water.py) checks the trajectory hash before embedding the numbers and file identities. The cursor selects the nearest saved point. Each curve ends when the centre of mass descends to its starting height or turns upward again. A dash in the cursor column marks time beyond that trial.

The [result file](water_leaps.json) records the producer, source and input hashes, shared gravity values, evidence limits and reading rule for version 1 of the water leap product. The 51 cases include controls and threshold solutions. The [sampled trajectories](trajectories.csv) cover 30 cases with a nominal interval of 20 ms plus the exact computed apex and endpoint. Some are additional controls for the plotted comparisons. The [sensitivity table](sensitivity.csv) holds 22 Earth fits, each transferred both to the original body on the Moon and to the smaller laboratory swimmer. All heights use the undisturbed surface as zero, upwards positive. Rise is the change from the starting position. A whole exit requires positive foot clearance and a recorded crossing. A tangency within 1 μm counts as zero.

## Observations and their limits

[Input values, publications, game revision and archive identities](water_inputs.json) identify the extracted quantities. The studies had different tasks and landmarks. We retained their individual targets.

| Source | Quantity used | Interpretation |
|---|---|---|
| [Platanou (2006), video method and results](https://hrcak.srce.hr/en/file/6715) | Top of cap from flotation, 0.653 ± 0.059 m, 17 players | Main fit. The separate field estimate of 0.686 m subtracts arm length from reach. The initial posture, arm contribution and timing here are assumptions. |
| [Annino et al. (2021), sections 2.2–2.3 and Table 1](https://doi.org/10.3390/ijerph18052587) | Headgear marker, 0.69 ± 0.02 m in 0.258 ± 0.009 s, unloaded first day, 14 men | Separate fit with no arm drive and arms held high. The model takes 0.701 s from release or 0.616 s from its lowest head position. It fails this timing comparison. |
| [Băltean et al. (2025), procedure and Tables 2–3](https://www.sportmont.ucg.ac.me/clanci/SM_June_2025_Baltean.pdf#page=1) | Base of neck, 0.24 and 0.29 m, 14 men | The protocol describes both selecting across arm positions and holding the arms submerged. Use fixed arms, upright head, a 1.80 m, 80 kg example and no force data from the separate harness task. |
| [Bratuša et al. (2015), protocol and Table 1](https://scindeks-clanci.ceon.rs/data/pdf/0350-3828/2015/0350-38281502119B.pdf#page=14) | Breaststroke kick during 10 s in place, 29 juniors, 55.99 N s and 227.18 N | The game divides by 81.7 kg and uses a triangular pulse lasting 0.493 s. Here only the integrated impulse per kilogram constrains two comparisons. |
| [Lyttle et al. (1998), Tables 1 and 2](https://cdn.ymaws.com/swimmingcoach.org/resource/resmgr/swimresearch/jsr1998.pdf#page=19) | Streamlined horizontal tow, 40 men, mean 76.9 kg, 80.4 N at 1.9 m/s and 0.6 m depth, 93.2 N at the surface | The submerged result sets a resistance scale. Neither measurement gives vertical exit drag. |
| [Caspersen et al. (2010), abstract](https://pubmed.ncbi.nlm.nih.gov/20546755/) | Added mass about one quarter of body mass in extended gliding | Use that value at full immersion and vary it from zero to one half. |

The initial search at revision `bf91818a` covered the Markdown and Python files under `humanities/`, the [research index](../../../research/README.md), [plan](../../../research/plan.md), [decisions](../../../research/decisions.md) and [status register](../../../research/status.json). The case-insensitive search terms were `swim`, `wade`, `wading`, `treading water`, `water polo`, `water jump`, `buoyan`, `aquatic` and `hydrodynamic`. The [humanities index](../../README.md), [locomotion study](../README.md) and [stride methods](../methods.md) describe land motion. That search found no human swimming calculation in those records.

## Body and stroke

Scale the [21 body segments](../../dance/body/body.json) in length by stature and in mass by total mass. For each pose, project leg lengths up to the hip, trunk lengths above it and arm lengths below the shoulder onto the vertical. The head and neck stay upright. Recompute the mass centre from all segment centroids. Nine bands carry the displaced volume of the feet, shanks, thighs, pelvis, abdomen, thorax with clavicles, upper arms, forearms with hands, and head with neck. Each band's volume share equals its mass share and is uniform along its projected height. Clip every band at the waterline and sum to obtain the submerged fraction f. This is a vertical approximation to changing displacement. It leaves joint angles, pitch, balance and limb collisions unresolved.

From rest the shoulders begin at zero height. The projections for legs, trunk and arms begin at 0.55, 0.80 and 0.30 of their extended lengths. Each moves towards one by the cubic 3x² − 2x³ for progress x between zero and one. The arms sweep in the first 65% of the 0.45 s stroke. Leg and trunk extension run from 15% to 100%. The case starting with feet at 1.12 m depth uses trunk projection 0.95 and the leg projection required to maintain the shoulder height. A glide holds the extended shape throughout.

Each propulsive phase of duration D uses a pulse 2 sin²(πt/D)/D with unit integral on its own clock. The nominal impulse per mass J gives 25% to the arms and 75% to the legs. Multiply each contribution by the fraction of 10 cm depth reached by the palm or foot, and by 1 − v/(4 m/s) for upward body speed v. Clamp both factors between zero and one. The force drops to zero when the relevant limb leaves the water. There is no continuing treading support during the leap.

Fitting the Earth cap rise gives J = 3.568 N s/kg. The inferred peak thrust is about 1,081 N on the 87.3 kg Earth body and 649 N on the lunar laboratory body. That smaller body receives 0.780 N s/kg from the arms and 1.798 N s/kg from the legs in the strong trial. The separate work calculation integrates thrust times centre velocity. Repeating the same force rule on the Moon raises this work from 2.288 to 2.578 J/kg for that body. Matching work instead reduces J. Neither quantity measures total muscle work or metabolic expenditure.

For the recovery, start 0.05 s after the kick and draw the legs to 65% extension over 0.45 s. Add only the difference in quadratic resistance between the rising feet and the body speed, using 0.015 m² of drag area for both feet and the same depth factor. The extra work against this resistance at the relative foot speed is 0.065 J/kg for the reduced stroke. This omits internal work and a possible change of wake. The comparison uses 0 and 0.04 m² as alternatives.

## Water, air and momentum

With upward position z and velocity v, the model uses buoyancy per kilogram B = g f ρw/ρb for water density ρw = 1,000 kg/m³ and bulk body density ρb = 980 kg/m³. Gravity g comes from the [shared constants](../../../shared/constants.json), 1.62422 m/s² on the Moon and 9.80665 m/s² on Earth. The [air densities](../../dance/worlds.json) are 1.40 and 1.225 kg/m³ respectively. The assumed air drag area is 0.10 m². For mass m in kilograms and speed in metres per second, the resistance per kilogram excluding recovery is

```text
k = 1.5 × 80.4 / (76.9 × 1.9²) × (76.9 / m)^(1/3)
R = −[ k × (f^p + 4 b f (1 − f)) + ρair × 0.10 × (1 − f) / (2 m) ] v |v|
```

The multiplier 1.5 is an allowance for posture and the mass exponent assumes area scales with length squared. For the smaller body k = 0.486 m⁻¹. The main calculation takes p = 1 and b = 0. At b = 1, half immersion adds one full submerged drag coefficient. With stroke strength fixed, that change moves the feet from +35 cm to −1.5 cm. Fitting the Earth rise again with the modified drag gives +7 cm on the smaller lunar body. At b = 2 even the refit gives −10 cm. This term probes sensitivity to surface resistance. The model holds the surface flat and omits wave generation, spray, cavities, transient impact pressures and the changing flow around individual limbs.

For effective mass per kilogram M = 1 + 0.25 f and total external force per kilogram F including gravity, the momentum balance is

```text
M dv = F dt − v max(dM, 0)
```

Newly entrained water starts at rest. Departing water carries the current velocity. Applying the incoming rule in both directions would return momentum on exit. The implicit midpoint step solves for velocity and the change in immersion together. The ascent energy account includes the initial kinetic energy of body and entrained water, propulsive and buoyancy work, gravitational gain, resistance and kinetic energy spent on exchange. For the strong leap from rest, 2.578 J/kg from thrust and 0.566 J/kg from buoyancy supply 2.479 J/kg of potential energy, 0.408 J/kg of resistance losses and 0.257 J/kg of exchange losses.

## Approach, bottom contact and checks

The approach starts fully immersed, at rest, with the crown 1.78 m below the surface, close to the start of the game trial. Solve M dv/dt = a − k v² with constant a equal to thrust per kilogram plus buoyancy less gravity. The speed after distance d satisfies v² = (a/k)(1 − exp(−2kd/M)). This gives the mean thrust and work needed before the crown arrives. Arrival speed and posture are boundary conditions for the next calculation. The approach does not resolve the preceding sequence of kicks or the cost of gathering the limbs.

Independently, start with a straight body, feet at zero height and speed zero. Integrate d(v²)/dz = 2(B + R − g)/M backwards until the crown is at zero. The central result is 2.17438 m/s. Starting the time simulation at that speed places the feet within 3 μm of zero at the apex. Tests just above and below this speed reverse the sign of clearance.

For contact use the [dance jump force and speed parameters](../../dance/results/envelope.json), 29 N/kg and 3.05 m/s. The main calculation fixes push work within each world by evaluating the linear force law at half the dry release speed. The second evaluates the same law at each instantaneous speed. The soles remain fixed while the centre rises 0.36 m. Recompute immersion, drag and buoyancy along the push and integrate squared speed over distance in 200 midpoint steps. The leg model assumes a stable push can begin. The separate static check computes the upward bed force m(g − B) at each limiting posture. A negative value requires a hold or other downward force. The calculation does not model grip on a slope.

The time step is 5 ms. Bisection within a step locates the apex, exit and return. The final pose is held through descent. At 10, 5, 2.5 and 1.25 ms, fitting again at each resolution gives strong trial clearances of 345.30, 345.21, 345.19 and 345.18 mm. The reduced stroke with recovery gives 121.72, 121.67, 121.67 and 121.66 mm. The largest absolute residual in the 51 ascent energy accounts is below 8 × 10⁻¹¹ J/kg. These checks concern numerical consistency. The choice of posture and water forces matters much more than the time step.

## Comparing Explore

The [game revision](https://github.com/dgoldman0/terluna-games/tree/69f0f2608f025a8604f7b3e6aaaefa50bbb0d62b) and individual Git file identities are in the input record. To verify the [seven summaries](game.json) against the local 60 Hz Linux archive, run the optional [trace reader](game.py). It checks the SHA-256 digests of the probe and both files before comparison.

```sh
python -m humanities.locomotion.water.game /media/projectspace/terluna-game/water-jump-20261216 --check
```

The game measures the controller origin at the feet. Its animated limbs do not determine buoyancy. The game uses gravity 1.62 m/s², an upright uniform column of height 1.64 m and body density 945 kg/m³. We infer the first crown crossing from that height. At tick 68 in the lake and coastal ascent trials the feet are 1.6393 m deep and the speed is 1.0641 m/s. The model takes this speed alone into its own body and water calculation. It does not replay the controller.

The water routine in `common/core/swimming.gd` reduces upward propulsion within a body length of the eyes reaching the surface and applies extra damping under water. The tread routine slows an upward arrival. In `common/core/player.gd` a fresh press can start a surface kick only after recovery within 4 cm of treading depth and below 0.05 m/s vertical speed, clear of the floor. The test in `jura-explore/tools/check_water_jumps.gd` requires the feet to remain over 0.75 m deep in its swimming trials. It also checks against jumps from incoming downward motion. The latter check remains important for a deliberate leap. In the laboratory calculation a 6 m/s downward entry still moves down at over 5 m/s after a 5 ms step, even during a stroke.

There is also a separate contact case on a slope. In the archived `wading-controls.cC0EBZqe/trace.log` on the same drive, lines 14–15 record a 1.130 m water column, feet 1.108 m deep, contact and swimming both active. A 0.750 s hold generated neither push nor kick. This is evidence about the controller state alone. That log's SHA-256 is `d581123037dde9d6c716183d7ec8b19243e1e38cc265f8b666a9794152416cbe`.
