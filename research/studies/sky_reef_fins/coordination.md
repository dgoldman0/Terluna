# How a sky reef could coordinate its fins

The reef can divide the work by distance. A shutter can respond to local pressure and a pull from its support. A small patch of excitable tissue can set the rhythm for a group of three fins. A faster network through the raft can carry changes of course, warnings and requests for help. The simulations favour short connections for timing. They leave room for a colony with no neurons if it can couple the local drives mechanically and change course slowly.

The [moving blade](movement.md) takes 18.52 seconds for a full stroke at low drag and 6.51 seconds at high drag to sustain 0.1 m/s. The trials below use both cadences. The advancing bank contains 156 active sites 20 m apart around a 2 km reef. Three sites fit along the length of a 60 m flotation module, giving 52 groups. The habitat, control tissue and internal anatomy remain proposals.

## How much agreement is needed?

Starting every fin together concentrates the reaction on the whole reef. Starting the three fins of each module a third of a cycle apart spreads the reaction while leaving different modules free to start when ready. With neighbours linked in groups of six, the intervals shrink to a sixth of a cycle. The benefit depends on the precision of their timing.

The table gives the typical fluctuation in combined forward force as a fraction of its mean in the low-drag trial. Each entry is the median over 64 sets of random starting phases. Fluctuation is the root mean square deviation through a cycle. All fins in this comparison maintain the same cadence. Within a group, the timing errors are independent angular offsets with the stated standard deviation.

| Timing | Exact local spacing | 15° scatter | 30° scatter |
|---|---:|---:|---:|
| Every fin independent | 24.8% | — | — |
| Groups of three | 7.4% | 9.7% | 14.4% |
| Groups of six | 1.3% | 8.7% | 14.4% |

Six precise phases have real value. With imprecise timing their advantage shrinks, while three can share an [energy return mechanism](movement.md#can-several-fins-share-the-work) within one flotation module. The forces in this comparison include the inertia of the wet blade only. Each blade still experiences its own full load.

Because thrust acts far from the centre, even exact triplets with random starts give a typical fluctuating turning moment equal to 87% of the steady steering command below. This alternating moment averages to zero in the prescribed cycle. The reef’s inertia and flexibility will determine whether it causes appreciable motion or stress. Pairing opposite groups or linking six phases would be worth testing if that motion matters.

## Could the rhythm arise locally?

Consider three independently beating patches of contractile or excitable tissue. If two are about to contract together, a local signal tends to separate their phases. Three identical units with this tendency can space themselves equally around a cycle in either order. In the model each unit senses the other two after a delay. There is no master pulse, assigned order or prescribed one-third offset. A contrasting test makes the same interaction attract the phases.

For each connection pattern, 64 trials start from random phases with independent free rates within 2% of the requested cadence. After 16 periods one unit jumps half a cycle. The next 16 periods allow recovery. The comparison counts a success if all three gaps remain within 15° of 120° throughout the last period and each unit’s average rate is within 5% of the target over that period. These are chosen comparison thresholds.

| Links among the three units | Transit time | Successes at 18.52 s | Successes at 6.51 s |
|---|---:|---:|---:|
| No coupling | — | 0/64 | 0/64 |
| Immediate attraction | 0 s | 0/64 | 0/64 |
| Immediate separation | 0 s | 64/64 | 64/64 |
| 10 cm links at 0.3 m/s | 0.33 s | 64/64 | 42/64 |
| Same links with local rate adjustment | 0.33 s | 64/64 | 64/64 |
| 1 m links at 0.3 m/s | 3.33 s | 0/64 | 0/64 |
| Units at the fins, signals at 0.3 m/s | 67 or 133 s | 0/64 | 0/64 |
| Units at the fins, signals at 3 m/s | 6.67 or 13.34 s | 0/64 | 64/64 |
| Units at the fins, signals at 30 m/s | 0.67 or 1.33 s | 57/64 | 0/64 |

The 1 m case illustrates a hazard. At the slower cadence all 64 groups recovered their spacing, yet the median rate fell to 87% of target. Putting that rate back into the blade calculation gives only 59% of the required thrust at the original inflow. The compact group with the rate adjustment gives approximately the full thrust. The adjustment is computed for a known period and delay. A living controller would need a way to acquire that setting, for instance by adapting its pace to measured load.

Long delays can give surprising results when the message arrives almost exactly a cycle late. At 3 m/s the travel time to the adjacent fin is 1.024 times the fast period. At 30 m/s the more recent signals have a different phase on arrival. A separate trial over 10 cm at 0.005 m/s takes 20 s, giving 63 successes in the slower case and only two in the faster one. These coincidences are a poor basis for steering through changes of pace. A test at a period 10% longer is included for selected routes. Success counts describe this coupling law and initial conditions alone.

Keeping the rhythm cells close to one another still leaves a transmission problem. A common delay to all three actuators preserves the offsets. To stay within 15°, differences in path time must remain below 0.77 s or 0.27 s at the two cadences. At 0.3 m/s that allows just 23 or 8 cm of path mismatch. A mechanical link could impose the spacing directly. Long electrical connections would need matched paths or local compensation. The 10 cm trial describes the spacing of the rhythm cells, while the blades remain 20 m apart.

## Choosing and changing course

A turn requires a slow difference between sides. At low drag, lengthening the cycle on one side from 18.52 to 19.72 s cuts that side’s mean pull by 20%. At unchanged inflow the resulting moment is 60.6 kN m. A cue starting at the foremost point travels along the rim. Each group begins its change when the signal reaches its centre and completes it linearly over one original cycle. Farther groups have more leverage. A break immediately on the commanded side forces the message around the other way.

| Assumed speed through tissue | Time to reach 90% of commanded moment | With one break at the source |
|---|---:|---:|
| 0.005 m/s | 3.43 days | 13.48 days |
| 0.3 m/s | 82.4 min | 5.40 h |
| 3 m/s | 8.33 min | 32.6 min |
| 30 m/s | 59.7 s | 3.41 min |

The clock stops when the turning moment develops. It excludes the time to decide on a direction, rotate the reef or reassign the advancing bank. A network through the interior could shorten the detour. If modules can all sense a shared external reference, local rules could change their effort in parallel. A slowly changing preference for light or moisture is easier to share than the location of a transient gust. The model supplies the desired turn. It leaves the choice of heading, sensory reliability and correction of overshoot open.

### Losing a group

In a separate test a group midway along one side folds clear. The two groups beside the gap each supply half the missing thrust. At low drag this requires a 13.15% increase in cadence, or 14.38% at high drag. The near symmetry of their positions brings the residual turning moment below 0.04% of the example turn. With the increase capped at 20%, losing four adjacent groups leaves a turning moment equal to 52% of the example turn at low drag. The response would then need to spread farther or the other side would have to slow down. This calculation holds flow and speed fixed and grants immediate knowledge of the gap. A jammed, closed fin would add drag.

## Tissues worth comparing

- **A local mechanical rhythm.** A compliant member or a shared pressure chamber could link three drives, exchange braking work and provide stretch feedback. [Experiments on pairs of Volvox cells](https://pubmed.ncbi.nlm.nih.gov/25073925/) show that a shared fluid can couple beating structures in phase or in opposition. They provide no scale law for the reef. Whether flexure, pressure or the wakes of real fins produce the required sign and strength of coupling remains open.
- **Excitable tissue without specialised neurons.** A patch of electrically coupled cells could regulate local contractions. [Glass sponge impulses](https://pubmed.ncbi.nlm.nih.gov/10101111/) illustrate coordination without nerves. Their 29 s absolute refractory interval exceeds either stroke period. The faster 0.3 m/s comparison comes from the [excitable epithelium of Nanomia](https://doi.org/10.1242/jeb.233494), an animal that also has nerves. The 0.005 m/s case reflects one [Mimosa response](https://doi.org/10.1038/s41467-022-34106-x). Neither speed establishes a whole-colony design.
- **A distributed nervous system.** Small local circuits could sense strain, time the drives, request help and isolate a damaged organ. Faster fibres linking groups around and through the colony could carry broad instructions about direction and effort. The [medial giant fibre of an earthworm](https://pubmed.ncbi.nlm.nih.gov/624897/) gives a terrestrial comparison for 30 m/s. The distance, maintenance and relay costs on a kilometre-scale reef remain unknown.

The proposed division of tasks to investigate is a mechanically guided shutter, local groups of three with stretch feedback and a separate path for slower instructions. The case for specialised nerves is strongest when the reef needs to respond to a local observation elsewhere within minutes. A colony able to tolerate hours of drift could use slower communication. Both would benefit from an overload response at the blade itself.

## Calculation

In nominal cycles of time, each phase advances at its free angular rate plus K times the sum of sin(own phase − delayed neighbour phase) over the other two cells. K is 1 radian per nominal cycle for separation and −1 for attraction. The adjusted compact case adds K sin(2π delay / period) to each natural rate, cancelling the expected slowing in an equally spaced group at the target rate. Delayed phases use linear interpolation and free motion before the start. The [simulation](coordination.py) integrates with a midpoint step. Refining from 120 to 240 steps per period left the post-disturbance counts in the table unchanged. The [inputs](organ_scenarios.json) give the seed, reference readings and selected parameters. The [tests](test_organs.py) check free clocks, disturbance recovery, forces, timing, the steering moment, the bypass and exact regeneration.
