# Hopping, skipping and asymmetric bounds on the Open Moon

At 2 m/s the movement laboratory's simulated traveller can change which foot lands first after each long flight with little change in overall mechanical demand. The difference shows up in **which leg does the work**. Land left then right every time and the right leg does about three quarters to four fifths of the positive leg work in the finer calculations. Reverse the order on successive landings and the two legs take turns doing the harder job. This makes a change of lead worth looking for even in people travelling steadily down a straight path.

The [earlier study](../README.md) compared a walk with a low alternating lope. Here the same unsuited body can put down two feet together, land them in quick succession or take a second short flight between them. The evidence supports several ways of moving. The ranking depends on the timing allowed and on how finely the calculation resolves each landing.

## What people actually tried

The [Apollo Lunar Surface Journal](https://www.nasa.gov/wp-content/uploads/static/history/alsj/a11/a11.gaits.html) describes an alternating lope as common on the later missions. Ed Mitchell and Gene Cernan also travelled with one foot ahead, landing on the rear foot just before the front one. Two-foot hops appear in play and on a steep descent. These observations establish that several patterns occurred in lunar gravity. Suits, boots, terrain, visibility and a short opportunity to learn all mattered.

On a treadmill with partial body support, [Pavei, Biancardi and Minetti (2015)](https://doi.org/10.1152/japplphysiol.01021.2014) found little difference between the metabolic costs of skipping and running at simulated lunar weight. Both approached 2 joules per kilogram per metre. [Pavei and Minetti (2016)](https://doi.org/10.1152/japplphysiol.00839.2015) studied six adults hopping over a range of 0.56–2.50 m/s. Hopping was surprisingly economical under lunar unloading. Controlling the flight was sufficiently demanding that they excluded faster trials. The suspension reduces the weight carried by the stance leg while Earth gravity still acts on the legs in swing. The small differences in metabolic cost leave room for balance, familiarity and the need to change direction to influence a traveller's choice.

An independent [musculoskeletal simulation by Ackermann and van den Bogert (2012)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3327825/) selected skipping in lunar gravity at 1.1 and 2 m/s. At the higher speed a second flight separated the two contacts. Their symmetry assumption excluded a persistent lead. Here we can vary both the presence of that second flight and the order of the landings. We prescribe the sequences and search for a movement within each one.

## Listen for the pair

Count from one landing after a long flight to the next. In a lope this beat contains one footfall. In a hop both feet arrive together. In a skip two footfalls come close together, with a little time on both feet. In an asymmetric bound the first foot leaves the ground before the second one lands. In the example below the traveller spends about 115 milliseconds in the air between the left and right feet and 460 milliseconds between the right and left. An even lope has nearly the same number of footfalls per minute, with flight times close to 293 milliseconds each.

These are [calculated candidates](results.csv) at **2 m/s (4.47 mph)** on a hard, level surface with grip 0.8, lunar gravity, no air resistance and 60 intervals per beat. Each airborne pattern in this table spends half its time in flight. Rise and fall is the full vertical range of the centre of mass. Work is positive mechanical joint work for the whole body. The force check is the worst disagreement with a second inverse dynamics calculation as a percentage of lunar weight. High values weaken the result even when the solver succeeds.

| Movement | Flights in one beat | Rise and fall | Mean wait for contact | Work (J/kg/m) | Force check |
|---|---:|---:|---:|---:|---:|
| Rolling walk | None | 1.1 cm | 0 ms | 1.98 | 4.1% |
| Alternating lope | 293 ms | 4.4 cm | 73 ms | 0.37 | 0.9% |
| Two-foot hop | 404 ms | 5.4 cm | 101 ms | 0.97 | 33.3% |
| Skip, alternating order | 463 ms | 9.5 cm | 116 ms | 0.42 | 5.1% |
| Skip, repeated order | 476 ms | 10.0 cm | 119 ms | 0.43 | 5.5% |
| Skip, front ankle kept ahead | 437 ms | 8.2 cm | 109 ms | 0.39 | 4.4% |
| Bound, repeated order | 115 and 460 ms | 9.2 cm | 98 ms | 0.32 | 5.5% |
| Skip with two flights, alternating order | 113 and 451 ms | 8.6 cm | 96 ms | 0.32 | 5.2% |

Imagine seeing someone step out of a doorway. The mean wait counts only the time until a foot is available to push against the floor if the sighting comes at a random instant. A person already on the ground gets zero delay in this calculation. During flight the remaining time depends on when they notice. At a fixed total time aloft, splitting a long flight into smaller ones reduces the mean wait. A traveller who has just left the ground for the long flight of the bound will cover roughly 92 cm at the mean travel speed before getting a foot back. Actual braking requires perception, a suitable foot position, traction and enough time to change momentum. This calculation isolates the delay imposed by flight.

## Changing the order of the feet

The alternating skip goes **left, right, fly, right, left, fly**. The foot that finishes the push lands first after the flight. A repeated skip goes **left, right, fly, left, right, fly**. In the latter case the second foot lands farther along the path. It can still fall behind during swing. At 60 intervals the right ankle actually passes 25 cm behind the left at one point. To approximate the persistent lead described in the Apollo account we also require it to stay at least 5 cm ahead throughout.

Vertical impulse measures the upward force on each foot accumulated over time. Positive leg work counts the mechanical energy that the joints deliver when their torques help turn the limb. The search score combines joint demand with penalties for fast or abrupt movement. The distinction matters because a leg can carry weight with very little joint motion.

| At 2 m/s and 60 intervals per beat | Right share of vertical impulse over two beats | Right share of positive leg work | Search score |
|---|---:|---:|---:|
| Alternating skip | 50% | 50% | 0.04391 |
| Repeated skip | 61% | 80% | 0.04385 |
| Front ankle kept ahead | 57% | 76% | 0.04560 |
| Repeated asymmetric bound | 54% | 69% | 0.03370 |
| Alternating skip with two flights | 50% | 50% | 0.03473 |

The equal split follows from imposing a mirror image on the next beat. The result of the search is how little the **total** score changes when we do that. For the one-flight pair the difference stays below 1% at 40, 60 and 80 intervals. The second leg contributes 80%, 80% and 76% of positive leg work in the repeated order. At 20 intervals its share was only 65%. The largest difference in the 60-interval solution is at the hips, with 0.123 J/kg/m on the right and 0.026 on the left. A separate calculation of power from joint velocities and inverse dynamics gives the right leg 79.7% of the total leg work on the same trajectory. These fractions include swing. They say little by themselves about muscle fatigue, which also depends on forces held without motion, negative work and energy stored in tendons.

One caution about transferring a gait from Earth concerns the direction of the push. [Fiers and colleagues (2013)](https://doi.org/10.1242/jeb.074690) found that the rear leg drove a human gallop forward and the leading leg braked it. In the lunar calculation with a persistent lead the first foot gives a net forward impulse per mass of **−0.064 m/s** and the second **+0.064 m/s**. This reversal is a reason to measure both feet. The simulated timings, modelled body and rigid foot contacts differ from that Earth experiment. Attributing the change to gravity would require a matched comparison.

## Hopping depends on the time allowed for landing

Keeping both feet planted for too long makes a fast hop difficult in this model. While the feet stay put, the body continues down the path and both legs must be brought forward together for the next landing. At 2 m/s the half-contact hop keeps both feet down for about 0.40 s. Reducing that to 0.28 s changes the solution considerably.

| Fraction of each beat on the ground | Flight | Whole-body work | Largest joint demand relative to peak | Force check |
|---|---:|---:|---:|---:|
| 50% | 0.40 s | 0.97 J/kg/m | 71% | 33% |
| 40% | 0.63 s | 0.61 J/kg/m | 54% | 22% |
| 30% | 0.66 s | 0.43 J/kg/m | 41% | 9% |

At 30% support the centre of mass moves through 13 cm. A lope with that same support fraction spans 11 cm vertically, spends 0.59 s airborne, uses 0.32 J/kg/m and reaches 40% of peak joint demand. The hopping score exceeds this lope's by 5% at 40 intervals and 20% at 60 intervals. The mechanical calculation leaves the relative metabolic cost open. The shorter contact gives a more credible candidate for further study. Its long flight puts about 1.3 m of travel between takeoff and landing at the mean speed.

## How much confidence to put in the ranking

The [search score](methods.md) penalizes high fractions of peak joint torque, rapid movement and abrupt loading per metre. Smaller values identify easier solutions under those particular assumptions. At equal intervals per beat the two contacts of a bound have fewer samples each than the single contact of a lope. That matters enough to change the ranking.

| Intervals per beat at 2 m/s | Lope | Alternating skip | Repeated skip | Asymmetric bound |
|---|---:|---:|---:|---:|
| 20 | 0.02757 | 0.01898 | 0.01898 | 0.01608 |
| 40 | 0.03674 | 0.03465 | 0.03471 | 0.02801 |
| 60 | 0.04103 | 0.04391 | 0.04385 | 0.03370 |
| 80 | — | 0.05479 | 0.05457 | 0.03772 |

With 40 intervals per landing, the lope at 40 and bound at 80 have almost the same sampling interval, 15.1 and 14.0 ms. Their scores differ by only 2.7%, with the lope lower. The corresponding force disagreements are 2.4% and 2.9%. Even the smaller residuals give no warrant for declaring a winner. Moving the two flights closer to equal duration also reduces the imbalance. In the 40-interval bound, changing the short and long flights from 10% and 40% of a beat to 20% and 30% reduces the second leg's work share from 70% to 61%.

The 20-interval controls keep the two one-flight skips within 1% of one another under reduced grip, steady air resistance or toe-first contact taken separately. Fixing the beat to 0.60 s brings the lope, both skips and bound within 4% of one another. At 1.42 and 2.50 m/s the 40-interval skips put 79% and 72% of the work on the second leg in repeated order. At 2.50 m/s the force disagreement is already 22% for that pattern. Evidence for higher speeds is particularly weak. All 97 searches returned trajectories. The coarse walk and hop at 3 m/s reached their strength limits, and the walk also failed its independent support check. The other 95 passed the discrete screen. Some still have large force errors. The speed range tests the model and supplies no upper speed for human travel.

## Implications for everyday movement

The low lope remains a good reference for moving through a street at speed. Its vertical travel is small and it regularly brings a foot back within reach of the ground. On an open path one could plausibly hear two quick footfalls and a pause, or two unequal pauses. Someone who likes a fixed lead might occasionally switch sides. Whether a switch can be made comfortably mid-stride is a question for the next experiment. The periodic calculation only covers people who already repeat each pattern.

A useful test would cue a change of direction at different points in each flight and measure the first usable sideways impulse, the distance to clear a marked line and the number of steps to recover. Within each person's trials compare a persistent lead, changing every pair, and changing only after several pairs. Measure both feet separately and record oxygen uptake and freely chosen timing after practice. That would distinguish a habit driven by the next landing from one driven by sustained effort.

[Calculation, assumptions and reproduction](methods.md) · [All trials](results.csv) · [Input identities](results.json) · [Viewer builder](../../../visualization/locomotion/build.py)
