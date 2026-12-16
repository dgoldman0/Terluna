# Walking and loping on the Open Moon

A person can walk appreciably faster than 1.9 mph in lunar gravity. In brief treadmill trials during parabolic flight, the **fastest speed classified as walking averaged 1.36 m/s (3.04 mph)**. One of the eight people walked at 1.70 m/s (3.80 mph). The question for a person going across town is why to keep walking that fast. In the same experiment everyone ran when the belt was moving at about 2 m/s.

Our strongest mechanical candidate for fast grounded travel is a step that rolls from heel to toe while the knees flex and the trunk inclines. A low lope gives the legs considerably more time to return for the next step. The body can spend nearly three tenths of a second in flight at 2 m/s and still rise only a few centimetres. In the model that trade grows more attractive as speed increases. The first place to look for a distinctly lunar habit is the transition between the two movements, particularly when people leave a crowd and have room for a longer step.

This study concerns unsuited adults on level ground. It joins measurements, an exact calculation with massless legs and a numerical search with the [movement laboratory's articulated body](../dance/body/body.json). Each answers a different question. The numerical work ranks possible motions. The experiments are the evidence for human choices. Neither establishes the maximum strictly flightless speed or what a population raised on the Moon would prefer.

The [water study](water/README.md) follows the same body into still freshwater. It asks how far a swimmer can rise by kicking and sweeping the arms, how drawing up the feet affects clearance and what changes when the feet can push on the bed.

## What people did

[De Witt and colleagues (2014), Tables 1 and 2 and Methods](https://doi.org/10.1242/jeb.105684), used a force treadmill during lunar-gravity parabolas. Their mean leg length was 0.91 m. A bout counted as running when total vertical force was near zero for at least 2% of a stride. A shorter flight could therefore count as walking. Different speeds were tested on successive parabolas. The investigators bracketed the transition by the fastest observed walk and slowest run and took their midpoint. Short exposures and the 1.94 m overhead clearance matter when interpreting the result.

| Quantity | Mean ± sample standard deviation |
|---|---:|
| Fastest trial classified as a walk, individual range 0.98–1.70 m/s | 1.36 ± 0.24 m/s |
| Slowest trial classified as a run | 1.48 ± 0.24 m/s |
| Transition in lunar-gravity flight | 1.42 ± 0.24 m/s |
| Transition for the same eight people with overhead unloading on Earth | 1.27 ± 0.16 m/s |

[Norcross and colleagues, NASA/TP–2009–214796, Tables 3–5 and Fig. 12](https://www.lpi.usra.edu/lunar/artemis/NorcrossEtAl_NASA-TP-2009-214796_EVA%20Walkback%20Test.pdf) asked a different question. At the transition the participants could still walk but would have preferred to jog if they had to continue. Six unsuited adults transitioned at 1.34 ± 0.14 m/s with support simulating one sixth of Earth weight, 1.74 ± 0.14 m/s at three eighths and 2.10 ± 0.08 m/s on Earth. A hip harness reduces the load on the supporting leg while gravity still acts on the swinging limbs.

There is evidence for a reason to hurry. In the unsuited one-sixth-weight trials the investigators measured the highest one-minute oxygen uptake during each three-minute stage. At a nominal 1.12 m/s walk it was 9.4 mL/kg/min. At a nominal 2.01 m/s run it was 14.0 mL/kg/min. Dividing these mean rates by mean speed gives about **140 versus 116 mL of oxygen per kilogram per kilometre**. Covering the kilometre faster would raise the rate by 49% and lower the oxygen per distance by 17%. These are ratios of group means at different speeds. The 10 km part of the report concerns suited travel. Sustained unsuited performance and fatigue in open lunar air remain unmeasured here.

Other choices are plausible. [Pavei, Biancardi and Minetti (2015)](https://doi.org/10.1152/japplphysiol.01021.2014) compared walking, running and skipping during partial unloading. [Pavei and Minetti (2016)](https://doi.org/10.1152/japplphysiol.00839.2015) added six people hopping. Their combined cost curves suggest walking up to roughly 1.2 m/s, followed by hopping and then skipping around 2.5 m/s. Several bouncing gaits cost nearly the same in their lunar simulation. A person carrying a drink, crossing rough paving or following a friend may choose among them for reasons the oxygen measurements cannot resolve. The alternating lope below is one particular bouncing gait. The [comparison of hopping, skipping and asymmetric bounding](bouncing/README.md) follows the other candidates through two complete sets of footfalls. At 2 m/s the model can exchange the landing order each time it skips with little change in its overall score. Repeating the same order can concentrate most of the positive leg work on one side.

## Where the two apparent limits come from

The Froude number is speed squared divided by gravity times leg length. With a 0.91 m leg, setting it to 0.5 gives 0.860 m/s (1.92 mph), a conventional estimate of when people switch gaits. Setting it to 1 gives 1.216 m/s (2.72 mph). In a rigid vault of radius L, the mass at the crest must accelerate downward at v²/L. The upward ground force there is m(g − v²/L) and vanishes at this second speed. That argument specifies the curvature of the path. Flexing the leg, moving the point of pressure along a foot and moving the other limbs all change the path of the whole body's centre of mass.

There is a useful exact counterexample. Let a point mass travel at constant height h on telescoping legs with negligible inertia. Place the feet alternately at lateral offsets ±b, one step length D apart along the path. In the interval from −T/2 to T/2 over a stationary foot at (0,b), with T = D/v and ω = √(g/h), the [closed-form calculation](reference.py) gives

```
x(t) = (D/2) sinh(ωt) / sinh(ωT/2)
y(t) = b [1 − cosh(ωt) / cosh(ωT/2)].
```

The next step translates x by D and reverses b. Position and velocity match at exchange. The legs exert forces along their lengths, with vertical force mg at every instant and peak horizontal-to-vertical force ratio √[(D/2)²+b²]/h. With D = 0.55 m, b = 0.07 m and h = 0.88 m this requires a grip coefficient of 0.322 at **any** speed. The price is instantly switching forces and returning the unloaded leg fast enough. With no overlap its foot must travel two step lengths during one step, averaging twice body speed. Overlap shortens that time further. A human leg has mass, limited reach and finite muscle torque.

## How the articulated body travels

The [method and run guide](methods.md) describes the search and its checks. The model uses the laboratory's 21 segments, directional joint strengths and sole landmarks for one trained 1.64 m, 55 kg body. It solves repeating strides that finish in the starting state translated down the path. The principal comparisons vary gravity alone, then change grip, air resistance, posture and the cost assigned to movement. These are discrete motion candidates on a hard, level, stationary surface. The search varies step time, foot spacing, body motion and contact forces and compares alternative footfall schedules. This first search assumes alternating legs. The follow-up varies the order and spacing of footfalls. Both studies leave irregular steps, free foot yaw and a choice of terrain open.

### Staying grounded versus accepting a short flight

The following pairs use the smoother loading calculation, 50 intervals per step, lunar gravity of 1.6242 m/s² and grip 0.8. The grounded foot stays in place for 1.2 step times, including heel and toe pivots. The lope spends half a step in contact. The solver chooses the actual durations. Vertical travel is the full range of the centre of mass. The torque column gives the largest fraction of a model joint's directional peak. Positive work sums positive mechanical power at the joints per unit mass and distance. It omits much of what muscles cost to operate.

| Speed and motion | Steps/min | Step length | Overlap or flight per step | Vertical travel | Peak torque fraction | Positive work |
|---|---:|---:|---:|---:|---:|---:|
| 1.42 m/s grounded | 128 | 0.67 m | 94 ms overlap | 1.76 cm | 29% | 0.80 J/kg/m |
| 1.42 m/s lope | 86 | 0.99 m | 349 ms flight | 6.13 cm | 24% | 0.31 J/kg/m |
| 2.00 m/s grounded | 180 | 0.67 m | 67 ms overlap | 1.11 cm | 71% | 1.95 J/kg/m |
| 2.00 m/s lope | 103 | 1.17 m | 291 ms flight | 4.24 cm | 30% | 0.37 J/kg/m |

At 2 m/s the grounded traveller takes almost three steps each second. The model keeps the centre of mass level to within a little over a centimetre by moving the limbs rapidly underneath it. The lope allows longer, slower steps. It has a slightly **higher** peak vertical force, 2.92 versus 2.78 lunar body weights, even as its largest joint demand falls. A peak force on the floor alone tells us little about what the knee or ankle must do.

The 2 m/s grounded result is a **candidate at 4.47 mph**, with little room for error. The smallest total support reaches our imposed floor of 5% of weight, some contact points use essentially all the assigned grip, and the second estimate of the minimum support is 4.5%. The maximum force disagreement is 5.8% of weight. At 1.42 m/s the corresponding minimum supports are both about 14% and the disagreement is 2.7%. At 1.70 m/s, a separate 40-interval calculation found grounded steps at both grip 0.5 and 0.8, with 145–147 steps/min and 4.8–6.3% disagreement. The trials in people make this middle speed especially interesting. They do not tell us whether participants used these poses.

### The unusual proposals

**Crouching.** A low centre of mass and a level path are different requirements. In a matched coarse comparison at 1.42 m/s, keeping both the rolling contact option and an upright trunk, progressively asking for a flatter trajectory and bent stance knees changed the cadence from 140 steps/min to 249 with at least 45° flexion and 333 with at least 65°. The last case hit the shortest step time allowed, 0.18 s. The two flexed cases held the centre of mass within 5 mm of its mean. The deepest used 4.5 times the objective of the unrestricted-knee comparison. Both depth and the level-path requirement changed. A sliding foot would be a different mechanism.

**Moving sideways.** With the feet kept in order, the trailing foot has to catch up without passing the leading one. In the flat-footed shuffle the step stayed near 25 cm from 0.5 to 1.2 m/s. Cadence rose from 119 to 288 steps/min. By 1.2 m/s the hip used almost its full torque allowance and the independent force calculation required downward pull from the floor at one instant. The 1.42 m/s search reached its iteration limit. The lateral force uses the same traction as a forward push. There is no demonstrated speed advantage. A few steps to adjust one's position while facing somebody remain plausible.

**Leaning.** The most interesting part of the proposal survives. With a rolling foot, smoother loads and 40 intervals, the freely chosen mean trunk pitch was 24° at 1.42 m/s. Both arms swung back and remained there over much of the cycle. Requiring opposing shoulder pitches about vertical reduced the lean to 17° and increased the objective by only 4%. At 2 m/s both versions leaned about 26°. In another matched comparison at 30 intervals, keeping the trunk within about 8° of upright also worked at both speeds. The objective rose about 4% and 12% respectively. The coarse search sometimes favored an upright posture. The angle depends on the contact model, arm freedom and objective. At steady speed the total horizontal impulse per cycle must replace only external losses. Lean changes joint leverage and where a person can place a foot. A sustained forward force would accelerate the person.

**Rolling from heel to toe.** Rotating over successive support points lets the ankle keep moving while the contact point stays planted. At 1.42 m/s with the same overlap and 10 intervals per step, a flat sole and free trunk required 333 steps/min in the lowest-cost solution found, against 140 with a rolling foot. The second force estimate disagreed substantially on the flat-foot case. Ordinary human walking already uses foot roll. The flat sole is a deliberately restrictive control. The model uses a rigid foot with an end pivot and so cannot resolve the benefits of toe compliance or a particular shoe.

### What emerges across gravities

For the same body, grip 0.8 and rolling option, the lowest joint-demand score among comparable schedules switched from grounded to airborne between the following tested speeds. The comparison uses 10 intervals per step, the same four schedules in each gravity where tested and no harness. It is a coarse ranking. Differences between neighboring schedules sometimes fall below the sensitivity to the time mesh.

| Gravity | Last sampled grounded winner | First sampled airborne winner | Measured transition in the NASA study |
|---|---:|---:|---:|
| Moon, 1.624 m/s² | 0.85 m/s | 1.2 m/s | 1.34 m/s, harness |
| Mars, 3.728 m/s² | 1.2 m/s | 1.7 m/s | 1.74 m/s, harness |
| Earth, 9.807 m/s² | 2.1 m/s | 2.5 m/s | 2.10 m/s |

The order agrees with the experiments. The lunar and Martian changes come early and the Earth change comes late. Adding the flat-sole option still favored flight on the Moon at 1.2 m/s. Smoother 20-interval pairs also favored contact at 0.85 m/s and flight by 1.2 m/s. Putting an explicit cost on positive work retained the preference for flight at 1.42 and 2 m/s in the paired comparison. A mechanical objective that misses measured transitions is unsuitable for assigning a population's preferred pace.

### Choosing a pace in the street

For a short trip with stops, grip matters even if the person can maintain speed easily. For level motion neglecting air and delays, using the entire cycle-averaged friction budget gives braking distance v²/(2μg) and steady turn radius v²/(μg). At 2 m/s on the Moon these are 2.46 m and 4.93 m on grip 0.5, or 1.54 m and 3.08 m on 0.8. At 4.5 m/s even grip 0.8 gives 7.79 m and 15.58 m. A person already airborne must reach the ground before steering through the feet. At 2 m/s the example lope travels 58 cm during each flight. These ideal calculations leave out reaction, uneven ground, balance recovery and combined braking and turning.

Steady drag in still air has a smaller effect at walking speed. At the dance world's 1.40 kg/m³ with an assumed drag area of 0.50 m² it takes 0.71 N at 1.42 m/s, 1.40 N at 2 m/s and 7.09 N at 4.5 m/s. The last is about 8% of this body's lunar weight. These are approximate horizontal loads at the pelvis. Wind, clothing and side gusts would warrant their own trials.

A plausible everyday pattern is walking where people need precise timing, then moving into light bounds on an open path. For depictions of ordinary life, 1.2–1.4 m/s is a useful region to show different choices side by side. Sustained walking at 2 m/s is a much stronger claim than the evidence allows.

## The game comparison

The comparison fixes the Terluna game at commit `49b1c7ddcf0085cac0d59125db8febedfdd155af`. The controller in `common/core/movement.gd` targets 4.5 m/s on foot, and the visual gait in `common/core/body.gd` changes to a lope at 1.2 m/s. Jura's dry surface sets grip 0.8 in `common/world/jura/arena_03/arena_03.gd`, read in `jura-explore/game/play.gd`. The default arena grip is 1.2. The switch is defensible as an animation choice. The 1.9 mph estimate gives no reason to move it down.

For forward travel, the animation combines 0.20 s of stance with a 5 cm ballistic rise at 1.62 m/s². That gives 0.497 s airborne and 0.697 s between successive footfalls. The lab tests the same period with two sevenths in stance, about 0.199 s, using the research gravity. It solves fresh poses and loads. The animation's 5 cm rise refers to the flight alone.

At 2 m/s the 70-interval solve uses 48% of the most taxed joint's peak, with a 1.2% force disagreement. At **4.5 m/s each step spans 3.14 m**. A coarse solution used 91% of peak at 42 intervals, but at 70 the ankle reached its limit and the force disagreement was still 10.5%. That timing remains a game convention at the top end. Allowing cadence and flight height to vary together is the next comparison before adopting it as a human movement reference.

Pure strafing has a separate visual issue. The animation shortens the lateral stance sweep by a factor of 0.55. On a level floor at constant heading and full speed that leaves 0.45 × 4.5 × 0.20 = 0.405 m of uncompensated travel per stance in the horizontal foot target. Terrain grounding casts a vertical ray through that target. This is a code calculation. Measuring visible sliding would require tracking the final rendered foot. No game settings changed.

[Methods, numerical checks, outputs and reproduction](methods.md) · [All attempted strides](results.csv) · [Reference calculations and input identities](results.json) · [Motion viewer builder](../../visualization/locomotion/build.py)
