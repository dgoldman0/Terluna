# What does circulation cost a sky reef?

A two-kilometre sky reef could move water quickly between neighbours while giving sugars and minerals days to travel. In the [circulation trial](circulation.md) that arrangement helped bright and shaded groups develop a common preference for moisture. **Charging the groups for transport delayed the first strong command towards water by six minutes, to 9 h 54 min.** The result depends on large, open conduits, concentrated cargo and an inexpensive way to exchange fluid at each end. Giving all three resources a one-hour transit time consumed enough carbon in the active loading trial to suppress that first command.

## What the reef must carry

Each of the 104 groups has a route to each immediate neighbour. The first calculation gives each route the mean rim spacing of 60.4 m and treats the group itself as well mixed. As in the earlier trial, one fifth of each capacity is assigned to material in transit. The three streams use separate tubes, with identical bundles for each direction. At maximum loading the following volumes are present **across the entire reef**.

| Cargo | Time between groups | Liquid in all tubes | Tubes per direction per group | Pressure lost per trip |
|---|---:|---:|---:|---:|
| Water | 90 min | 27.50 m³ | 112 | 1,044 Pa |
| Carbon in sucrose | 108 h | 34.79 m³ | 141 | 24 Pa |
| Phosphorus in solution | 108 h | 6.28 m³ | 26 | 15 Pa |

The reference tubes have bores just under 5 mm. Their wet walls add 5.50 g/m², or 17.3 tonnes across the reef. That takes 0.16% of the earlier spare lift if the colony adjusts its lifting gas to carry the extra tissue. Pump organs, valves, attachments, branches inside each group and repairs remain outside the estimate.

A reef keeping its conduits full during landing must retain the liquid they contain. After credit for the phosphorus and starch already aboard, the tubes commit **20.69 g/m² of the existing water allowance**, about 65 tonnes in all. Of that amount, 8.73 g/m² is the mobile water already counted by the transfer model. The remaining 11.96 g/m² covers carrier fluid, hydration of starch into sucrose and a mass allowance for other dissolved material. An inventory that already protects the mobile water must protect this remainder too. If the colony acquires the remainder separately, the extra carrier and walls together add 17.46 g/m². These are alternative accounts for the same inventory.

Phosphorus concentration matters for a reef using water as ballast. The 100 mg P/L case assumes substantial concentration relative to the [tenant pools](../sky_ecology/phosphorus.md). Directly carrying dilute pool water at the same nutrient throughput ties up much more of the 5 kg/m² free supply.

| Phosphorus concentration in its own stream | All wet walls | Total water committed | Free supply outside these commitments |
|---|---:|---:|---:|
| 100 mg/L | 0.0055 kg/m² | 0.0207 kg/m² | 4.979 kg/m² |
| 1 mg/L | 0.0554 kg/m² | 0.2181 kg/m² | 4.782 kg/m² |
| 0.05 mg/L | 1.013 kg/m² | 4.007 kg/m² | 0.993 kg/m² |

Additional reserves, including water needed for survival, further limit what the colony can release. The last case alone exceeds the four kilograms per square metre available above the [illustrative minimum](../aerophytes/trim_cycle.md#water-stores-and-repeated-venting).

## Which costs change the turn?

At full loading, pumping along the reference tubes takes 26.6 W across the colony. Repeatedly loading solutes across membranes could cost much more. The following comparison gives each transported sucrose molecule and each phosphorus atom a separate energy charge equivalent to one molecule of adenosine triphosphate. The rates are expressed using the same carbon-to-energy conversion as the earlier surplus of 3.52 MW.

| Route and time | Full pumping cost | Loading at capacity | Combined share of surplus | First strong water command with costs |
|---|---:|---:|---:|---:|
| 60 m, 90 min water and 108 h solutes | 26.6 W | 4.59 kW | 0.131% | 9 h 54 min |
| 725 m, same times | 4.10 kW | 4.59 kW | 0.247% | 10 h |
| 725 m, same speeds as the short route | 28.5 W | 0.382 kW | 0.0117% | None |
| 60 m, all cargo in 1 h | 199 W | 495 kW | 14.1% | None |
| 60 m, all cargo in 6 min | 20.0 kW | 4.95 MW | 141% | None |

The long route adds about 332 m at each end, roughly the mean radial distance to the rim for a uniform disc. It tests the cost of reaching representative interior stores via the edge. Holding time and inventory fixed requires moving fluid twelve times as fast through fewer channels. Holding speed and inventory fixed instead reduces throughput twelvefold. In that slower case all 104 groups still favour water at hour 24, but their pooled signal stays too weak to produce the strong command.

The final column replays the earlier 56-hour drier trial, including the cloud at hour 24. Each group pays the full pumping allowance at each step, plus the loading charge proportional to the solute it actually dispatches. Without charges, the short route first requests 90% of the reference steering moment after 9 h 48 min. With transport costs included, the reversal towards light still occurs 5 h 33 min after the cloud arrives. In the one-hour case the unpriced command at 8 h 9 min disappears once the groups spend carbon on loading and pumping. The six-minute case draws 2.43 g C/m² for transport during the trial. Its initial stores can cover a short run, even though continuous operation at full loading would exceed the annual surplus. A passive route could avoid some loading cost. Concentrating solutes, maintaining tissues and recovering leaks could add other costs.

## Physical assumptions and checks

The [inputs](perfusion_scenarios.json) set trial concentrations and material properties. The sugar stream carries 80 g C/L as sucrose at 1,080 kg/m³, about 17.6% sucrose by mass. A [survey of phloem sugar concentrations](https://pubmed.ncbi.nlm.nih.gov/23516065/) gives a mean of 18.2%. The [active loading estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC13353576/) costs 0.016 units of carbon oxidised per unit of carbon loaded. Extending the same molecular charge to phosphorus is an assumption. The calculation leaves out any additional synthesis cost.

For each stream, divide its required liquid volume by the total length of all 208 directed links to find the combined bore area per link. Divide this among the fewest equal tubes that respect the bore limit. Full flow is volume divided by transit time. The specified time represents mean travel. Real tubes disperse material, and partial loads would need variable delivery through the bundles while the model keeps timing fixed.

For speed u, length L, bore d, dynamic viscosity μ and fluid density ρ, the laminar pressure loss is 32 μLu/d² plus a [local loss](https://engineeringlibrary.org/reference/head-loss-fluid-flow-doe-handbook) of 5ρu²/2. Trial viscosities are 1.2 mPa s for water and mineral solution and 2 mPa s for sugar solution. Pump input is loss times flow divided by 20% efficiency. A five-metre water column adds to wall loading, with its gravitational work recovered in a closed loop. Reducing the maximum bore to 0.5 mm raises pump input to 2.64 kW. At 0.1 mm the water pressure exceeds the trial 2 MPa wall stress limit even before stress concentration.

Walls at 1,200 kg/m³ have at least 25 µm thickness and at least one tenth the bore radius. The [thick cylinder calculation](https://engineeringlibrary.org/reference/thick-pressure-vessels-air-force-stress-manual) increases that thickness where needed. A separate case puts the full ideal sucrose osmotic pressure against a solute-free exterior across a water-permeable wall at 14.2 °C. Sustaining that difference raises total wet wall mass to 177 tonnes. A living tube's permeability, surrounding solution and actual pressure difference are unknown.

The [calculation](perfusion.py) records parent hashes and [results](results/perfusion.json). Run `python3 -m research.studies.sky_reef_fins.perfusion` to reproduce them under `research/runs/sky_reef_fins/`. The [tests](test_perfusion.py) check the mass accounts, pressure, flow and loading equations, reproduce the earlier command with transport costs set to zero and halve the three-minute step. The two reference command times changed by at most one original step. Neither the physical conduits nor a survival benefit have been demonstrated.
