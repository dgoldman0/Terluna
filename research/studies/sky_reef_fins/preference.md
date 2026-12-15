# How could a sky reef choose a direction?

A moving reef could begin to turn before its modules agree. Suppose the air on one side brings more water. If the groups on that side reduce their pull as they take up water, the opposite fins keep pushing. The imbalance turns the reef towards the wetter air. This works only when the rowing groups can sense the difference and broadly share the same need.

On the two-kilometre reference reef, only half the rim rows at a time. A patch that first touches the other half can matter to the whole colony. **A signal travelling from neighbour to neighbour was sufficient to steer from information sensed entirely at the rear** in one numerical trial. The signal had to retain enough of what earlier groups had contributed. What each group should contribute depends on its own condition and how it exchanges resources with the colony.

## How a preference might arise

A connected plant offers a way to give scattered sensors a common interest. [Beach strawberry rosettes exchange water and photosynthetic products through their runners](https://pubmed.ncbi.nlm.nih.gov/28311662/). A shoot in sunlight can supply carbon to a shaded shoot with better access to water. In [two species of creeping cinquefoil](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0038288), the spacing of new shoots reflected both local soil conditions and the treatment of older, connected shoots. The growth response preserves information about the past. The experiment leaves its physical storage open.

On a reef, a photosynthetic module might register falling water pressure as other modules draw on its supply. The same humidity increase would then have a larger effect on its drive. A module receiving water but running low on carbohydrate would give light more weight. The contents of the connecting vessels would help set the value of a cue before an electrical impulse ever left the module. This proposal makes a testable distinction. Connecting or isolating the vessels should change the choice in a conflict between light and water even with the electrical connections intact. The trials below **assign** the shortages. The [circulation study](circulation.md) lets them develop through uptake, consumption and transfer. In its drier trial, connecting the water supplies changes which way the colony would steer while the electrical connections stay the same.

Several organisms illustrate different parts of the response.

- In the colonial alga [*Volvox*](https://pmc.ncbi.nlm.nih.gov/articles/PMC2895142/), local changes in flagellar beating work with body rotation to steer towards light. A large reef would need its own relation between sensing, propulsion and rotation.
- In the colonial animal [*Nanomia bijuga*](https://www.nature.com/articles/ncomms9158), swimming units at different stages of development contribute differently to forward thrust and turning. On the reef, the leverage of the outer fins gives a similar opportunity for specialisation. A strong mechanical influence need not imply better information.
- [Brittle star experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC6716452/) show that connected arms can coordinate movement while an arm isolated from the nerve ring fails to join in. A ring of local nerve centres could connect the reef's groups in both directions. The brittle star is a single animal. The proposed relay rule below belongs to the reef.
- In a [swarm of honeybees](https://pubmed.ncbi.nlm.nih.gov/22157081/), scouts inhibit dancers advertising competing nest sites. This suggests a means of suppressing incompatible commands. The reef calculation takes the difference between two signals. It leaves open whether excitable tissue could maintain the two competing activities.

## When the location of a shortage decides the turn

The [earlier steering test](coordination.md) supplied a command to reduce mean thrust by 20% on one flank. Call the resulting turning moment one unit. At 0.1 m/s through the air this is 60.6 kN m at low drag or 569 kN m at high drag. Both cases hold inflow fixed. The new test calculates a command from local observations. It gives the steady turning moment that each requested pattern of pulls would produce at fixed inflow. The motors' response time and the subsequent rotation remain outside the model.

The 314 sites make 104 groups of three with a free site at the bow and stern. The forward 52 groups row. The same side is wetter and dimmer along the length of the reef. Positive moments favour water, negative ones light. In the local trial each rowing group eases its pull in proportion to the benefit it senses. In the relay trial each group listens only to its immediate neighbours. The last column uses the settled signals with an initially neutral command.

| Distribution of needs or observations | Local moment | Neighbour relay, 99% passed on |
|---|---:|---:|
| All groups need water | +0.785 | +1 |
| Only the rear can sense the difference, all need water | 0 | +1 |
| 78 need water, the 26 rowing groups nearest the bow need light | +0.495 | +1 |
| 78 need water, the 26 rowing groups farthest out on the flanks need light | −0.495 | 0 |

Moving the same minority changes both its leverage and the strength of the gradient it samples. The stronger signals from the flanks almost cancel the rest. The relay withholds a turn in that case. The result depends on the threshold. A majority by number alone cannot predict which resource wins. Even in the unanimous trial the extra steering has a cost. Local easing removes 6.4% of forward thrust and the full turn removes 10%.

## What has to travel

Each group can send signals in both directions along the rim. For each direction separately it combines a fraction of the signal arriving from its upstream neighbour with the complementary fraction of its own report. It passes the result downstream. It uses the mean of the two streams to decide whether to relax its fins. A return around the rim carries a diminished copy of old evidence. There is no count of individual votes and no station that must hear from everyone first.

| Incoming fraction at each relay | Moment from rear observations alone | Time to reverse a settled command | Lowest command during or after a five-minute reversal |
|---|---:|---:|---:|
| 70% | +0.060 | 8 s | −0.969 |
| 97% | +0.462 | 87 s | −1 |
| 99% | +1 | 259 s | −1 |
| 99% with 15 min of local memory | +1 | 1,385 s | +1 |

The timing trials reverse the full water and light gradients everywhere at once. Time to reverse means reaching 90% of the reference moment in the opposite direction. All four rows assume 30 m/s conduction, negligible processing time and a stable indication of which side of the moving reef each module occupies. Typical links are 60 m long, with two 80 m links across the spare sites. Giving *every* link the longer delay pushed the third row to 344 s. That artificial delay alone stopped a five-minute reversal from producing an opposite command. With actual spacing, a separate memory keeps the reef on course through the disturbance at the price of taking about 23 minutes to respond to a lasting change. The memory is exponential smoothing with a 15-minute time constant. No plant measurement fixes that duration.

### When a neighbour is too close

A cue from another organism may require a response while food and moisture still favour the same course. In a separate trial five groups on the attractive flank signal a nearby obstacle for 20 minutes. Each receiving group requests a turn away while it hears at least three distinct warnings from that side. Simultaneous warnings on both sides cancel steering there. This more demanding circuit **assumes** a single delivery from each source along the shorter arc. The two streams of the simple relay cannot count independent witnesses. Local coincidence among adjacent sensory patches followed by a single propagated impulse is one possible alternative to test.

| Conduction speed | First 90% command away | Net time steering away after warnings cease at source |
|---|---:|---:|
| 0.005 m/s | Never | 0 |
| 0.3 m/s | Never | 0 |
| 3 m/s | 16 min 50 s | 8 min 25 s |
| 30 m/s | 1 min 45 s | 55 s |

At 0.3 m/s the original command falls to 59% of its strength and then recovers without ever changing sign. Different parts of the rim receive and lose it at different times. A single bad sensor cannot command a turn under this rule. Three correlated errors could. Neither the ability to detect another organism nor the distance required to avoid one has been established. The [earlier signal comparisons](coordination.md#tissues-worth-comparing) give the origins of the trial speeds. The fastest comes from the scale of a giant nerve fibre. The 0.3 m/s example comes from an excitable epithelium in an animal with nerves.

## Calculation and limits

The [model](choice.py) uses the signed lateral coordinate divided by radius, y. Water and light anomalies are +0.7y and −0.7y. A water shortage gives them weights of 0.65 and 0.15. Carbon shortage exchanges the weights. Each module adds 0.20 times the nutrient anomaly and subtracts 0.50 times excess heat. These dimensionless trials use no climate forecast. Nutrients alone in the same gradient cause a local turn of +0.314 but fall below the shared threshold. Imposing heat stress of twice the positive water anomaly cancels the shared attraction to the wetter side.

A positive score of 0.35 saturates local easing. The relays multiply the score by the sign of y so a bad site on one flank supports the same direction as a good site opposite. A signal of magnitude 0.10 engages a shared direction. That direction persists until its support drops to 0.04. Each rowing group acts only if its own flank should relax. The reported moment sums the force changes at all 156 actual lever arms. The circuit requires a reference for the advancing half, perhaps from strain and relative airflow. Maintaining that reference as the colony turns is an open problem.

A comparison gives each receiver the mean of all signed reports delayed by their shortest arcs. With no loss, none of 128 synthetic uniform fields with independent errors triggered a turn. The errors were Gaussian with a standard deviation of 0.10. Adding opposite calibration errors of 0.11 on the two sides triggered 109 false turns with the same random errors. With a real gradient and a signal falling to 37% every kilometre, no receiver reached the threshold from rest. Signal regeneration and reliable reference cues matter as much as speed.

The [scenarios and sources](colony_scenarios.json) and [results](results/colony.json) also cover ties, changes in need and a brief reversal at other speeds. The relay sums successive arrivals until omitted weights total less than 0.00001. Pulse length rounds up by less than one fin pitch of travel. The [tests](test_colony.py) compare that sum with direct neighbour updates, check symmetry and individual arrival times, and refine fast warning and gradient observations from 5 s to 1 s. The [resource balances](circulation.md) can change the weights during a simulated day. Showing that the colony reaches a better patch still requires a calculation in which the turn changes what the modules sense and collect.
