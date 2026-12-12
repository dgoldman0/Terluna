# Can a sky reef steer with fins along its edge?

A sky reef two kilometres across could plausibly **correct its drift by rowing** if it has a low drag and can open each blade to let air through on the return stroke. In the shared airflow calculation, 156 fins beneath the advancing half give 8.1 km of travel relative to the air per Earth day in the earlier low-drag case, or 2.8 km in the high-drag case. Starting neighbouring strokes in sequence can make that pull nearly steady. The speed of the valves, the mean force a wet blade actually develops in its neighbours’ wakes and the drag of the colony remain decisive unknowns.

There are two targets. At 0.1 m/s the colony could shift its track by 8.64 km per Earth day while the wind carries it along. At 0.4 m/s it would match the approximate sideways speed of the [suspended wing](../aerophytes/sailing.md#sailing-between-two-layers) in the 5–10 km comparison. The second target costs 64 times as much power at a fixed stroke length when the beat speeds up in proportion to travel. These are steady air-relative speeds. A current across the desired track can overwhelm either one.

## The blade and the colony

The [movement study](movement.md) replaces ideal translation with a wet shutter hanging from parallel arms. At 0.1 m/s in the low-drag case the guided blade needs an 18.52 s period. A free shutter can approach the same thrust, but very little force is available to release a leaf stuck open. The [coordination study](coordination.md) tests groups of three drives with independent local rhythms. It follows a cue to turn along the rim and tests how much of a failed group’s work two neighbours can take over.

Two further studies ask how a colony keeps moving and how it chooses a direction. The [renewal calculation](renewal.md) finds that taking one group at a time out of continuous service for seven days requires about 1.67–4.76 million beats of useful life. The groups covering the gap face higher peak stresses. In the [choice trials](preference.md), local responses steer towards a resource gradient. Passing a signal between neighbours also lets the non-rowing half influence the turn. Memory helps the reef ignore a short disturbance and delays its response to a lasting change. These are proposed mechanisms. Actual wet fatigue life remains open.

In the [circulation study](circulation.md), two model reefs with identical total reserves make different choices. When neighbouring groups share water across alternating bright and shaded patches, they can all favour moisture, then switch to light as water accumulates. When material returns to its source, the groups can remain divided. Broad patches slow the spread of a need. The [calculation](run_circulation.py) tests fixed sensory alternatives.

The [cost of circulation](perfusion.md) changes the decision. When water travels between groups in 90 minutes and sugars and phosphorus take 108 hours, the first strong command towards moisture survives with a six-minute delay. Giving all three a one-hour transit time suppresses that command in the active loading trial.

A [water visit](visit.md) could keep the colony airborne. Over smooth water, a tube per module with a small diving vane could supply the break-even demand in ten minutes each hour. The reef has little lift to spare during each drink. Direct contact with the gas cells risks collapse on entry, while landing pads would need to vent as they lift away. In [paired passages](../sky_ecology/foraging.md#following-water) steering extends the time spent in a humid band when its cross-flow is slow enough. The band lifetimes and real survival benefit remain open.

Run `python3 -m research.studies.sky_reef_fins.run_colony` to reproduce the new [wear and choice results](results/colony.json) in `research/runs/sky_reef_fins/`. The [scenario record](colony_scenarios.json) identifies the source readings, assumed needs, timing and material trials.

These calculations leave the original comparison below intact. The [organ calculation](run_organs.py) takes the original target loads and through-flow from the [saved fin comparison](results/fin_motion.json). The [input record](organ_scenarios.json) and [results](results/fin_organs.json) distinguish the mechanical and signalling assumptions. Run `python3 -m research.studies.sky_reef_fins.run_organs` from the repository root to reproduce the second calculation under `research/runs/sky_reef_fins/`.

## Which fins work on which part of the reef?

Give the [60 m gas modules](../aerophytes/structure.md#colonies-and-flat-bodies-escape-the-head) a ring of 314 sites, one every 20 m around the perimeter. Each site can lower a square blade 10 m on a side clear of the underside. A blade moves 6 m backwards with its surface spread, then opens slots between its ribs and moves 6 m forwards. The full cycle takes 20 seconds in the first comparison. This trial prescribes translation along the desired course, with the blade vertical. It leaves the moving supports, return valve and their supply tissues to be designed.

Use just 156 sites at a time. The colony could activate 78 on each flank, or the same number on each side of the bow, where “bow” means whichever part of the rim faces the intended direction of travel. The advancing half has room to push against more fresh air. Along the flanks, many fins lie behind other fins in the same current. The trial counts each strip of the blades’ combined outline once when looking along the direction of travel.

| Active region | Distinct area seen along the course | Mean distance from the centreline | Speed at low drag | Speed at high drag |
|---|---:|---:|---:|---:|
| Two side quarters | 5,346 m² | 902 m | 0.080 m/s | 0.028 m/s |
| Forward half, leaving the central site free | 13,146 m² | 641 m | 0.094 m/s | 0.033 m/s |

The speeds use a shared flow through that outline, described below. The geometry suggests a division of labour. **Fins towards the bow can drive the reef forward. Fins towards the sides have greater leverage for turning.** At 0.1 m/s in the low-drag case, reducing one flank’s mean thrust by a fifth gives a turning moment of 85 kN m and costs a tenth of the total forward thrust at that instant. The calculation assumes the opposite side holds its thrust. A turn rate would also need rotational inertia, damping and the reef’s flexibility. A pull below the centre of drag can pitch the body.

### Moving in waves

There is a separate benefit to starting neighbouring strokes at different times. Here the banks on opposite sides mirror one another. The 78 fins in each bank repeat a sequence of one, two or six equally spaced phases. At low drag and 0.1 m/s, the wet blades and the air pushing on them give these horizontal forces on the reef. This comparison uses the discounted thrust calculation below with a 16.65 s period.

| Timing | Minimum force | Greatest force | Mean force |
|---|---:|---:|---:|
| All together | −4,052 N | 6,430 N | 946 N |
| Alternating neighbours | −33 N | 2,074 N | 946 N |
| Six phases | 924 N | 976 N | 946 N |

Each blade still has to bear its own full cyclic load. The six-phase wave smooths the **combined** reaction because the acceleration of some blades offsets the deceleration of others. The model holds the airflow past each blade fixed across timings, so the mean is necessarily unchanged. An actual wave could also change the wakes. The phase pattern travels 7.2 m/s along the rim in this example and 19.4 m/s at high drag. Local rhythms could maintain phase offsets. A signal that starts each successive stroke by travelling from its neighbour would need those speeds. The [living-sail study](../aerophytes/sail_biology.md) distinguishes local responses from longer-distance control.

## How much work must the reef do?

A first estimate using the earlier [navigation calculation](../aerophytes/navigation.md#drag-work) used an assumed 25% conversion from chemical energy to useful work against body drag. In a rowing cycle the blade also accelerates air, resists drag on the forward stroke and repeatedly reverses its own motion. Here a separate, hypothetical 20% conversion takes chemical energy to **positive work at the moving blade**. Losses in the flow are calculated separately. This makes a substantial difference. For the low-drag reef at 0.1 m/s the earlier shortcut gives 0.011% of its available production. The forward fins in the shared flow require 0.26% even with only the wet tissue included in the moving mass.

The table charges continuous operation against a mature colony’s [reference surplus](../aerophytes/growth.md) of 2,780 tonnes of assimilated carbon each year, equivalent to 3.52 MW at 40 MJ per kg of carbon. Each pair of costs compares two inertia assumptions. The first accelerates a 60 kg wet fin. The second adds 602 kg, the mass of 500 m³ of air at 10 km, to test the cost of reversing a larger effective mass. In both cases the motor loses the work it absorbs on braking. Real elastic storage could recover some work. The two values are sensitivities, with no claim that the real cost lies between them.

| Body drag case | Period for 0.1 m/s | Surplus spent at 0.1 m/s | Period for 0.4 m/s | Surplus spent at 0.4 m/s |
|---|---:|---:|---:|---:|
| Thin raft | 24.1 s | 0.12% or 0.43% | 6.03 s | 7.7% or 27.6% |
| Earlier low drag | 18.7 s | 0.26% or 0.92% | 4.69 s | 16.8% or 59.0% |
| Earlier high drag | 6.58 s | 6.34% or 21.5% | 1.65 s | 406% or 1,375% |

These figures apply to the forward bank with shared air. The 0.4 m/s columns specify the motion that the equations demand, including motions that the reef cannot afford. Whether a living actuator can sustain the required speed and power remains open. **At the original 20 s cadence even an unloaded array runs out of forward thrust at 0.384 m/s** with the chosen return drag. Reaching 0.1 m/s at that cadence allows a body drag area up to 135,598 m² at the bow or 94,142 m² on the flanks. This is a threshold against which to test a model of airflow through the real colony.

### Drag and size

Drag area is the area multiplied by its drag coefficient. The two earlier cases use 0.05 and 0.47 times the horizontal footprint, giving 157,080 and 1,476,549 m². They preserve the earlier sailing comparison. A flat reef presents a much smaller face to horizontal flow. The thin trial uses 0.47 times width times thickness, plus a friction allowance of 0.005 times the footprint on each of two faces. It gives 87,816 m² at 2 km. All three are shape assumptions. Air passing through a porous raft, its rough skins, collectors, animals and folded fins could change the result greatly.

If only the leading edge contributes to drag, both drag and the number of available fins grow roughly in proportion to diameter. Drag on the broad faces grows with area. The following speeds in m/s use the same 20 s cadence and one working fin per two sites on average, with the discounted stroke below. The extreme diameters test scaling alone.

| Diameter | Working fins | Edge drag alone | Thin raft | Earlier low drag | Earlier high drag |
|---|---:|---:|---:|---:|---:|
| 250 m | 18 | 0.120 | 0.117 | 0.168 | 0.075 |
| 500 m | 38 | 0.122 | 0.116 | 0.138 | 0.057 |
| 1 km | 78 | 0.123 | 0.113 | 0.109 | 0.043 |
| 2 km | 156 | 0.123 | 0.105 | 0.083 | 0.031 |
| 4 km | 314 | 0.123 | 0.093 | 0.062 | 0.022 |

## What changes the answer?

### Closing and opening on time

For the first calculation, each fin encounters undisturbed air at the cruising speed. To test shielding, the backward stroke gets half the resistance of an isolated solid plate. The forward stroke retains 10% of that plate’s resistance. These discounts are independent. The fins change state as they reverse direction relative to the reef. A perfectly reciprocal stroke, with equal resistance on both passes, gives no sustained propulsion.

| Change to these assumptions at 2 km | Low-drag speed | High-drag speed |
|---|---:|---:|
| 156 active fins in two banks, 20 s period | 0.083 m/s | 0.031 m/s |
| Only 25% resistance on the push | 0.051 m/s | 0.019 m/s |
| Still 25% resistance on return | 0.058 m/s | 0.023 m/s |
| Full resistance on the push | 0.121 m/s | 0.046 m/s |
| All 314 working with full resistance on the push | 0.157 m/s | 0.063 m/s |
| Five independent rows stacked vertically, 780 active, original discounts | 0.150 m/s | 0.064 m/s |

All other inputs stay fixed. Five rows need five times the blade tissue plus their supporting structures. The last two trials grant each additional fin the same flow as its predecessors. A delay of two seconds after each reversal reduces the first row’s low-drag speed to 0.078 m/s. Four seconds gives 0.046 m/s. At a quarter cycle of delay the two passes cancel at rest. A passive flap opened by pressure would have a different timing law.

### Growing and maintaining the blades

Using the [suspension study’s trial tissue](../sky_reef_sails/README.md), each blade carries 0.5 kg/m² of finished tissue and 0.1 kg/m² of retained rain. All 314 together weigh 18.84 tonnes against 10,626 tonnes of spare lift before taking the reserve. Renewing 0.1 kg/m² dry each year costs 0.063% of the mature surplus. Hinges, motors, supports, supply tissues, folding, their extra lifting gas and their own upkeep remain to be charged. The surplus excludes demands of a growing reef. A year-average budget leaves open how the organism works through the night.

In the trial with half resistance on the backward stroke, one fin must deliver a mean of 6.06 N for 0.1 m/s at low drag. The calculated peak actuator force is 41 N with wet tissue alone or 283 N with the extra moving air. At high drag the mean is 57 N, the peaks 332 N or 2,054 N. Continuous use takes 1.90 million or 5.11 million cycles per working fin per year, respectively. The weight and growth of a nearby blade seem less restrictive than fatigue and the cost of the stroke. A separate 143 Pa overload from the earlier scenarios would put 14.3 kN on a closed 100 m² face. An organ able to open or fold under pressure could protect itself even if local control failed.

### Shared air

The placement comparison replaces the half-strength push with a fully spread blade and a moving stream of air. It keeps the 10% return drag. For a deliberately simple estimate, let the union of the projected working faces act as one ideal disk of area S. With reef speed U, density ρ, body drag area B and excess flow speed w at the disk, [momentum balance](https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/propeller-thrust/) gives

    thrust = 2ρ S w (U + w) = ρ B U² / 2
    (U + w)/U = (1 + √(1 + B/S)) / 2.

Each blade now encounters U + w. Its work already includes the induced power, thrust times w. This is an alternative test of how fins share air. The rows actually occupy different positions along the flow, and new air can enter from the sides. Neither treatment resolves those wakes. An array in a wind tunnel or a time-dependent flow calculation could distinguish them.

## Other ways to use the rim

**Catching the wind.** A reef drifting with uniform air eventually loses the steady flow past its fins. The old global wind profile changes by 1.083 m/s over the 5 km between reef and sail. Extending that gradient down just 35 m from the reef centre to the centres of the 10 m fins gives a difference of 0.0076 m/s. Giving all 314 fins the old wing’s lift and drag coefficients of 1 and 0.1 yields just 91–226 m of sideways travel per Earth day. Even 628 vertical fins 10 m wide and 50 m deep, almost the entire area of the old sail, give 363–441 m per day. These passive cases grant each blade a clear wind. The underlying profile has no resolution at these distances. A persistent wind difference of 0.29–0.72 m/s between the 314 fins and the body would give 0.1 m/s in this balance. Local wind differences across the reef, gust timing and selective deployment remain unmeasured. The revised climate has no assigned values here.

**Pitching the fins like wings.** Give all 314 sites a rigid 10 m square wing pivoting about its leading edge and grant every wing an unobstructed forward pull. Among 27 motions in the range of a [water-tunnel scaling study](https://bpb-us-w2.wpmucdn.com/wordpress.lehigh.edu/dist/a/171/files/2019/06/Ayancik_2019.pdf), the strongest fitted motion gives a thrust coefficient of 0.299. Its trailing edge travels 3 m from one extreme to the other, completing a cycle every 75 s at 0.1 m/s. Total thrust is 56.5 N against 946 N required at low drag. Doubling span at fixed chord gives 148 N. The same fractions apply at 0.4 m/s if frequency rises fourfold. The measured regime of simple pitching looks inadequate. A larger sweep, a flexible travelling wave on one blade or combined pitching and translation would require a different model.

The fit uses Ayancik and colleagues’ table 2 experimental coefficients, reported frequencies and stroke ratios within the reported Strouhal range. These are evaluations of the fit. The reference experiments used isolated rigid foils in water at a Reynolds number of 30,000. For a 10 m chord in air at 10 km the estimates are 67,000 and 269,000 at the two target speeds using the shared air viscosity approximation. Transfer between these cases and a living array is uncertain.

**Gliding as the reef rises and falls.** Prescribe five horizontal metres per vertical metre, a 50 m change of height and a reversal of lift between the ascending and descending legs. Each leg carries the reef 250 m horizontally in 42 minutes at 0.1 m/s. Lift must be five times drag, and net buoyancy must balance their resultant. At low drag the necessary lift coefficient is 25 if only the 314 fins lift, or 0.25 if the entire reef acts as a wing. At high drag it is 235 or 2.35. The latter case at 0.4 m/s would require 3.43 times the module’s reference pressure allowance expressed as a mass change on each side of neutral buoyancy. At low drag and 0.1 m/s the corresponding fraction is 2.3%. These are requirements with fixed drag area even on a slope. They omit induced drag, flight through a density gradient, start and reversal time, and work to change buoyancy. The promising question here is whether fins could control a lifting body.

## Reproduction and limits

The [calculation](fin_motion.py) reads the [scenarios and evidence](fin_scenarios.json) and three pinned inputs. The [product](results/fin_motion.json) records their identities, constants and model digest. Run `python3 -m research.studies.sky_reef_fins.fin_motion` from the repository root to write a copy under `research/runs/sky_reef_fins/`.

The rowing model prescribes sinusoidal translation. For a blade speed v relative to the reef, the through-air speed is V = U + w + v. The horizontal force is −ρ C A V |V| / 2 for blade area A. The coefficient C starts from [a square plate’s measured steady drag](https://www.imperial.ac.uk/media/imperial-college/research-centres-and-groups/turbulence-mixing-and-flow-control-group/FDR-Fractal_Plates.pdf) of about 1.16 and changes with the stroke. Solve the mean force balance for the ratio of cruising speed to peak stroke speed. The motor force is moving mass times acceleration less the air force. Average the positive part of motor force times v to charge work without credit for braking. Integrating signed work instead yields the useful, induced and dissipated terms. [Accelerating-plate experiments](https://pure.tudelft.nl/ws/portalfiles/portal/152424220/PhysRevLett.130.174001.pdf) show why a fixed extra mass cannot predict unsteady peaks.

The [numerical checks](test_fin_motion.py) include independent force integration, an independent evaluation of the pitching relations, the glide force triangle, actuator work, the no-thrust limit, bank geometry, phase timing and exact regeneration. For the prescribed stroke comparisons, refining 4,000 phase samples to 16,000 changed speeds by less than 0.00002% and positive work and peak drive forces by less than 0.0002%. These checks address numerical implementation.

The next useful measurements are the horizontal drag area of a porous 60 m deep raft and the force and work of one wet, opening blade beside its neighbours. At 0.1 m/s in the earlier low-drag case, each of the 156 active sites needs 6.06 N on average. Measuring a full stroke including its return and recording the switching delay would test that requirement directly.
