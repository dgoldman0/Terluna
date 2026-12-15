# How long would a rowing fin have to last?

A reef can replace a worn organ while its neighbours keep it moving. The central question is how long a replacement occupies a gap in the rowing bank. If a group of three takes seven Earth days to regrow and only one group can be out at a time under continuous duty, **each part must last at least 1.67 million beats at low drag or 4.76 million at high drag**. Those lives must include intervals of harder pulling while other groups recover. Seven days is a trial assumption. No growing tissue has been shown to meet either requirement.

## Service at 0.1 m/s through the air

The [wet blade calculation](movement.md) supplies the guided stroke and the [control calculation](coordination.md#losing-a-group) supplies the pace needed to cover a gap. The comparison uses a fixed advancing bank of 156 active fins around a reef two kilometres across. Each fin moves a wet blade of 100 m² through six metres and back. A beat includes one opening and one closing of its shutters.

| Continuous rowing | Low drag | High drag |
|---|---:|---:|
| Period of one beat | 18.52 s | 6.51 s |
| Beats per working fin per Earth year | 1.70 million | 4.85 million |
| Shutter movements per working fin per Earth year | 3.41 million | 9.69 million |
| Time to a million beats at the same site | 214 days | 75 days |
| Time to a million if shared evenly among 314 sites | 431 days | 152 days |
| Maximum outage per group for a million-beat life, one group at a time | 4.18 days | 1.47 days |

Rotation spreads wear. At the same total thrust and pace the colony still expends the same number of beats. Rowing for a quarter of the time gives a fixed site four times as long between replacements at the cost of three quarters of the active travel time. Rest can help repair. These counts give no credit for recovery and allow no deterioration during rest.

At a hypothetical million beats per blade, the fixed bank would consume about 266 or 756 blade lives per Earth year before downtime and extra work. Replacing the full faces at the [earlier dry material cost](results/fin_motion.json) would take 0.053% or 0.151% of the reference annual carbon surplus. This excludes muscle, suspension, vessels, nerves, growth time and the cost of recovering material. A small mass of tissue can still take too long to mature.

## How repairs raise the load on nearby tendons

In one possible schedule each of the 52 active groups rests once per round and takes an extra half share of thrust twice. The two groups beside a gap need 13.15% or 14.38% more beats per second to supply that thrust at unchanged inflow. Write the fractional increase as b, the time a group is out as D and the regular period as T. A group completes (51 + 2b)D/T beats in the shortest possible round. Inverting this expression gives the outage limits in the table. This assumes evenly staggered ages, a blade that folds clear and two available substitutes even at the ends of the bank. It covers the beat count only. End groups may need different substitutes to maintain the steering moment.

The [load calculation](renewal.py) resolves the signed drive torque over the stroke and divides it by the half-metre lever. One of two tendons pulls at a time. Both have the same section, sized so the larger peak reaches the earlier trial stress of 28 MPa at normal pace. Each row sizes the pair anew. The second inertia trial adds half the mass of a 10 m cube of local air to the horizontally accelerated mass. Neither trial resolves the surrounding flow.

| Drag and assumed inertia | Section of each tendon | Peak while covering a gap | Peak during cover at four times the section |
|---|---:|---:|---:|
| Low, wet blade | 31 mm² | 38.0 MPa | 9.50 MPa |
| Low, wet blade and air | 140 mm² | 37.0 MPa | 9.24 MPa |
| High, wet blade | 272 mm² | 39.0 MPa | 9.75 MPa |
| High, wet blade and air | 1,276 mm² | 36.7 MPa | 9.19 MPa |

Extra section reduces nominal tensile stress in direct proportion. It leaves the bearing torque and the required muscle force unchanged in this calculation. It adds tissue and may change bending stiffness and inertia. Actual tension can concentrate at attachments, and even a nominally unloaded tendon may need pretension. A spare blade growing alongside a working one could reduce both the gap and the need for extra peak force.

Duration matters as well. In the low-drag, wet-blade case the harder working path spends 4.82 s of every beat above a comparison level of 10 MPa. Doubled area brings that to 2.90 s and fourfold area to zero. The comparison level simply counts exposure. Neither 10 nor 28 MPa is a fatigue limit.

## What would have to survive

**The tensile fibres.** Even [tendons from the same wallaby limb](https://pubmed.ncbi.nlm.nih.gov/10729280/) varied substantially in time to rupture at a given stress. For scale, [Wang, Ker and Alexander, figure 3](https://www.researchgate.net/publication/13974727_Fatigue_rupture_of_wallaby_tail_tendons) give a regression for six tail tendon tests at 1.1 Hz. Its estimated time in seconds at a 28 MPa peak is 303,000 × 10^(−0.043 × (28 − 11.5)), about 59,100 s or 65,000 cycles. The authors caution that the intercept is extrapolated. Their minimum was 11.5 MPa and the load was sinusoidal. The proposed tendons go slack and the reef cycles at 0.054 or 0.154 Hz. The comparison shows the risk of choosing a section from peak strength alone. It supplies no reef lifetime.

**The hinges.** Bending a strip of thickness t through angle θ over length L changes outer fibre strain by approximately tθ/(2L) under uniform curvature. At 80°, a 1 mm strip bending over 5 mm gives 14%. A 0.2 mm strip spreading the bend over 20 mm gives 0.70%. The latter geometry deserves testing for folding, buckling, leakage and release after wet contact. A tight crease could erase the predicted reduction. Wider strips alone do little for this strain.

**The wet shutter and its seams.** Biological material can carry many cycles in some geometries. A [valve study](https://pmc.ncbi.nlm.nih.gov/articles/PMC11154630/) measured changed strains in chemically fixed pericardial leaflets after 200 million accelerated cycles. Those leaflets operate in very different conditions. Even [locust wings and legs](https://pubmed.ncbi.nlm.nih.gov/23393276/) differed in the stress associated with failure after 100,000 cycles, respectively 46% and 76% of single-load strength. The reef needs separate evidence for the tensile path, the bend, the wet contact and the attachment.

A candidate fin could keep the load-bearing frame and replace individual shutter strips and parallel fibre bundles. To assess it, compare a continuous bend with a crease, under repeated wetting and contact at both rowing rates. Record failure to release, increasing leakage, permanent extension, cracks and loss of thrust as well as rupture. The load history should include cover for neighbouring repairs. A strip that survives while sticking open has already failed as a propulsive surface.

The [inputs and reading record](colony_scenarios.json) distinguish literature examples from assumed lifetimes of 0.1, 1 and 10 million beats. The [results](results/colony.json) include both duty fractions and the two load directions. The [tests](test_colony.py) compare 11,520 and 46,080 samples per beat, check the earlier tendon sections and conserve total cycles under rotation. A measured lifetime under mixed loading and a growth or repair time are still needed together.
