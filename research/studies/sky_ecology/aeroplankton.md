# Which organisms can stay in the sky?

An organism can reach the sky from a forest, a lake or the ocean and spend weeks there without leaving descendants. A resident population of aerial plankton must replace the cells that fall out, die or get eaten. How much food the population can provide for its grazers depends on how quickly nutrients return from below. Among those grazers could be the sky reefs, large colonies of the gas-borne photosynthetic organisms called aerophytes on Terluna.

**The model supports a sparse resident population under two favourable assumptions.** Its members remain active for 40% of daylight and physical removal takes 100 Earth days on average. At the earlier estimate of cloud occurrence alone, new arrivals have to sustain the population. The habitat that matters most is wherever organisms can remain wet in sunlight after leaving cloud.

In the resident case the [surface budget](#where-the-nutrients-come-from) supports about **0.022 µg of living dry matter per cubic metre** in the reference 20 km column. The [rich food layer](foraging.md#if-the-food-grows-in-the-sky) used to test the benefits of filter feeding contained 16.7 µg/m³ of 10 µm cells. It would take roughly 775 times the reference standing concentration to reach it. Both are scenarios. We lack measurements of water retention, nutrient delivery aloft and the abundance of the organisms that would actually live there.

The [hydration study](shade.md) tests the overlap of warmth, light and moisture in two earlier weather archives. Exposed drops evaporate rapidly in shade. Alternating between free flight and growth on a wet surface could meet the replacement requirement with relatively few days on the host if most of the population survives dispersal.

## Where the nutrients come from

Earth observations offer several mechanisms for carrying material into the air. Tree crowns support spores, leaf fragments and material from organisms living on branches. The ground sends up organic debris from low vegetation and litter as well as mineral particles. Breaking waves carry dissolved and particulate material away from surface waters. In each case phosphorus can enter the airborne food web even when the organism that carried it cannot live there.

The [source calculation](surface_sources.py) follows a year's phosphorus through emission, loss near the surface and entry into a receiving air column. The reference case transfers about 1,420 tonnes of potentially usable phosphorus a year over the Moon, or 0.0375 mg/m²/year. These figures indicate the scale under the specified choices. Only some of the sources have direct Terluna model estimates.

| Source | Emission in mg P per m² of source per year | Delivered tonnes P per year | Share delivered |
|---|---:|---:|---:|
| Tree crowns and their inhabitants | 0.141 | 586 | 41% |
| Forest floor | 0.0469 | 98 | 7% |
| Open vegetation and associated ground life | 0.159 | 413 | 29% |
| Mineral dust, per m² of the whole Moon | 0.195 | 324 | 23% |
| South Pole–Aitken salt ocean | 0.00142 | 1.56 | 0.11% |
| Six fresh seas | 0.000142 | 0.61 | 0.043% |
| Lakes together | 0.000142 | 0.61 | 0.043% |

### Tree crowns and the ground below

The [atlas inventory](../atlas_round/results/land_use.json) gives moisture classes. The example assigns forest to three quarters of the wet and humid land, 7.27 million km². Half the remaining wet and humid land and half the dry subhumid and semi-arid land supply the open-vegetation comparison, together 4.77 million km². The remaining 10.09 million km² of land has no assigned biological flux here. These areas are hypotheses about vegetation.

[Sesartic and Dallafior, Table 3](https://bg.copernicus.org/articles/8/1181/2011/bg-8-1181-2011.pdf#page=4) estimate Earth fungal emissions by biome. Their tropical forest and grassland mass fluxes give two reference fluxes, with low, central and high values for each. The calculation removes the 20% water fraction in their mass convention and adopts the [earlier biological phosphorus content](foraging.md#how-much-reaches-a-reef) of 0.116% of dry mass. Material from pollen, bark, low plants, epiphytes, animals and decaying wood remains poorly separated. Their emissions are possible additions. The terrestrial figures here use a fungal mass proxy alone.

Observations [above the Amazon canopy](https://doi.org/10.1038/s41612-022-00294-y) support a source in the crowns. A forest-wide estimate cannot tell us how much comes from that habitat. The trial assigns three quarters of the forest flux to the crowns and one quarter to the floor. It allows half the floor contribution through the canopy. This last loss is a sensitivity to additional local interception and could duplicate losses already embedded in Earth estimates. With no such interception, moving the source from floor to crown makes **no difference** to total supply. At half interception, putting all of it on the floor gives 0.0298 mg/m²/year over the Moon, compared with 0.0401 if all comes from the crowns. The effect depends on escape through the canopy. Height alone buys little once material has joined the same well-mixed air.

The [sand and dust calculation](../sea_nutrients/results/dust.json) gives 0.030–0.360 mg P/m²/year from naturally moving ground, spread over the whole Moon. Its midpoint serves as a trial. Counting 10% of the mineral phosphorus that reaches the distant air as available gives the table above. At 100% availability, dust alone contributes 0.0854 mg/m²/year and becomes the largest donor. Varying the two terrestrial biological fluxes instead, with dust held fixed, moves the total between 0.018 and 0.125 mg/m²/year. The order of the terrestrial sources is still open.

### Ocean films, fresh seas and lakes

The [south sea spray record](../south_sea_ocean/results/spray.json) gives 1.019 g of airborne salt per square metre of sea per year in its central case. At the [ocean's salinity and density](../south_sea_ocean/results/south_sea_ocean.json) that represents only **28 mL of seawater per square metre per year**. The record uses 6.5-hourly winds from year 10 of an earlier design climate. Its spray output is already annualised. Its 2.32 million km² model sea differs from the 2.41 million km² salt sea in the [nutrient census](../sea_nutrients/results/sea_nutrients.json). The calculation carries over the flux per unit area to that census, which also assigns 6.83 million km² to the other six seas. The [lake census](../sea_nutrients/results/loads.json) adds 6.56 million km².

Give surface water 5 mg P/m³ as an illustrative standing concentration. The initial nutrient-poor fill sets no present value. [Graham, Piotrowicz and Duce](https://doi.org/10.1016/0304-4203(79)90019-7) found enrichment factors of 4–170 for phosphorus in a coastal Earth study. A factor of ten represents preferential transfer from the ocean surface film. Even at 170, the salt ocean supplies only about 27 tonnes a year with the other reference assumptions. Sea spray as modelled here supplies little phosphorus relative to the forests. A biological slick, floating mat, tidal margin or large roost could be an important local source through a different route.

[Freshwater spray has a different composition](https://pubmed.ncbi.nlm.nih.gov/27548099/). The fresh seas and lakes borrow only the salt ocean's water-equivalent flux per area, with no enrichment, varied independently from a tenth to three times that flux. The lake estimate combines fresh and closed waters for scale. It cannot describe shore versus open water, sheltered versus wave-exposed lakes, or the seasonal contribution of blooms.

Sea-feeding animals that fly to a reef bypass the losses along the spray route. In the [earlier roost estimate](phosphorus.md), one 1.7-tonne flyer eating 36 kg of fish a day leaves a host with 12–42 kg of phosphorus per year after deposition and retention losses. **Roughly 40–130 such flyers roosting year-round would deliver as much phosphorus to their hosts as salt-ocean spray supplies to the entire receiving sky** in the reference case (1,560 kg/year divided by the amount per flyer). The animals deliver nutrients directly to the reef. Free cells in the surrounding air would benefit only if some of that phosphorus escaped the reef and became available to them. Food availability, occupancy and the fraction of droppings retained all remain uncertain.

### From surface air to the receiving column

The [earlier aerosol cases](../open_moon_aerosol/README.md) give day and night mixing depths. For a source layer of depth H, effective settling speed v and competing exponential times T to reach the receiving air and W for other removal, the fraction reaching it first is 1 / (1 + T(v/H + 1/W)). The trial gives T ten days and W thirty, with day and night evaluated separately and weighted by the earlier source hours. Forests use the wet-land mixing depths. Open vegetation and dust borrow the fog desert depths, an uncertain choice for moist grasslands. At 10 µm, 57% of biological material escapes the wet-land air and 54% escapes the open-land air. Interception within a forest cuts the floor contribution to 29% of its emission. Local escape and subsequent life aloft are consecutive stages in the material budget. They do not resolve the height or trajectory of a particular parcel.

Salt follows the eight salt mass fractions and speeds in the spray study. The biological transfer uses the [10 µm dry sphere](../aerial_ecology/results/aerial_ecology.json) as a carrier, with 1 and 25 µm alternatives. Dust falls 2.6 times as fast in the equal-diameter density approximation. Reducing T to one day gives 0.0635 mg/m²/year overall. Increasing it to thirty days gives 0.0213. These trial residence times and the estimates of cloud cover below come from different comparisons. A resolved vertical transport calculation would have to treat the lifting, rain removal and subsequent drying in the same weather.

## Can a population replace itself?

To test whether a population can sustain itself, the model starts with living cells and then supplies the same total phosphorus entirely as nutrients. If the organisms disappear, regular samples of living material from that air could still reflect a stream of visitors from below. If they survive, their descendants can form a resident population.

The [seasonal calculation](aeroplankton.py) follows the light cycle of an air parcel drifting at the mean equatorial wind speed at 10 km in the [earlier aerophyte study](../aerophytes/README.md). It sees about 252 hours of daylight followed by as much darkness every 21.01 Earth days. As a trial, take the earlier daylight cloud fraction at that height, 3.4%, as the fraction of daylight a cell can spend growing in cloud. A spatial cloud fraction gives little information about the sequence of wet and dry intervals a cell experiences or whether rain carries it down during the first wet spell.

With ample nutrients and little shading, the [earlier assumed division time](../aerial_productivity/README.md#suspended-microbes) is 3.6 Earth days of active growth. It comes from a cloud-water comparison involving other organisms. With 1% of the area covered by rowing reefs, the following thresholds apply to a rare population.

| Mean time to physical removal | Surviving one night | Population after one whole cycle with growth only in cloud, relative to its start | Minimum active fraction of daylight for replacement | Extra wet daylight needed beyond cloud per cycle |
|---|---:|---:|---:|---:|
| 30 days | 63% | 43% | 45.1% | 105 hours |
| 100 days | 81% | 70% | 20.8% | 44 hours |

**In the slower removal case about four cells in five survive each long night.** They still need about 53 active hours across each bright interval to replace their losses. The cloud assumption gives them fewer than nine. Those extra hours might come from retained droplets, water stored in a colony or a wet surface on a larger organism. The last habitat would move production onto the reef and change how the organisms disperse.

The 40% daylight comparison reproduces the earlier assumption of activity for 20% of all hours. The following concentrations are cycle means for 10 µm cells, expressed as µg of dry matter per m³. For the trials with arrivals, take 1% of the incoming non-mineral phosphorus to be in viable photosynthetic cells. They replace that much of the assumed incoming material. This is a test of the supply of founders. The fungal flux gives no evidence for their abundance. At a ratio of 106 carbon atoms per phosphorus atom, the [living plankton](foraging.md#if-the-food-grows-in-the-sky) contain 1.095% phosphorus by dry mass. Thus a given mass of phosphorus represents much less mass in these cells than in the average terrestrial debris assumed above.

| Active daylight | 30 days, with arrivals | 30 days, founders only | 100 days, with arrivals | 100 days, founders only |
|---|---:|---:|---:|---:|
| 3.4% | 0.000090 | Fades | 0.000216 | Fades |
| 40% | 0.000569 | Fades | 0.02151 | 0.02133 |
| All | 0.00752 | 0.00745 | 0.03391 | 0.03386 |

Where the founders come from matters most when they cannot replace themselves. At 100 days and with growth confined to cloud, allowing only water surfaces to send viable cells gives 0.00000054 µg/m³. Allowing only tree crowns to send them gives 0.000115 µg/m³, over two hundred times as much. At 40% active daylight the two populations reach **0.02133 and 0.02143 µg/m³**. Both receive the same total phosphorus from every source. An organism from an ocean film could establish a population that lives largely on material from the land. The model compares alternative origins for one organism and says nothing about competition between lineages.

## Does low gravity keep the food together?

The [settling estimates](../aerial_ecology/README.md) for dry spheres of density 1,000 kg/m³ are about 0.51 m per Earth day for a 1 µm cell and 44 m for a 10 µm cell. The latter can fall through a 500 m band in eleven days. To narrow the layer from H = 20 km to depth h, the calculation increases physical loss from 1/T to 1/T + v(1/h − 1/H), where v is settling speed and T the original removal time. Horizontal feeding also removes a larger share of the cells if all the reefs stay inside the narrower layer.

With the same supply per square metre, activity through 40% of daylight and a 100-day reference removal time, the minimum depth for replacement is about **90 m for 1 µm cells and 2.2 km for 10 µm cells**. At 500 m their respective concentrations are 0.608 and 0.00208 µg/m³ with arrivals. The larger cells do better in a 5 km layer at 0.0344 µg/m³. At 30 days neither size can replace itself at 40% activity even in the full column. These trials count cells leaving the layer as lost to it. Recirculating updraughts, aggregation, moisture-dependent size and return in another air mass would change the comparison.

## What a feeding reef could find

The richer 10 µm column would contain 3.65 mg P/m². Even a whole year's reference supply arriving at once could furnish just 1.03% of that stock. Keeping it in place costs 13.3–44.4 mg P/m²/year in physical losses. At 100 days, even if every atom delivered went into living cells, **one square kilometre of rich sky would need the supply from at least 355 square kilometres** at the mean rate. This would cover at most 0.28% of the Moon. Giving the sky every emission before any losses or limits on mineral availability raises this upper bound to 1.88%.

Concentrating the annual supply from a wide area into a small one for many cycles changes both the food supply and the light below. These cases use 40% active daylight, 100 days, 10 µm cells and rowing reefs covering 1% of the receiving area. The last column compares phosphorus retained by a reef with the lower estimated loss of 12.6 mg per square metre of reef per year.

| Local supply relative to mean | Living dry mass in µg/m³ | Direct beam removed in daylight | Reef phosphorus loss replaced |
|---|---:|---:|---:|
| 1 | 0.0215 | 0.013% | 0.047% |
| 100 | 2.14 | 1.28% | 4.70% |
| 1,000 | 20.18 | 11.43% | 44.38% |

Even keeping the forest contribution directly over the forest at the same transfer efficiency gives only 0.054 µg/m³ from that source. The corresponding open ground and salt ocean cases give 0.050 and 0.00037 µg/m³. Finding the large concentrations in the table would require a process that gathers and holds material, or a much stronger source.

Repeated vertical feeding also depletes the food. If every reef crosses 20 km of fresh air per 32 hours and collectively they cover 1% of the area, the retained catch at mean supply replaces **1.83%** of the lower loss. At 10% cover the population of cells can no longer replace itself and the share falls to **0.023%** per reef. These are sustained feeding trials. The [earlier single passage](foraging.md) asks how much one individual could gain from a layer already present. A brief bloom might attract many reefs despite supporting few for long.

## Nutrient and light accounts

For each square metre of receiving area, B is phosphorus in living cells and X is available phosphorus, both in mg. S is the daily supply, I the part arriving alive, λ the physical loss rate including settling and rain, m the other mortality rate of 0.01 per day, r the fraction of dead material recovered immediately (0.9 here), and k the additional loss rate to reefs.

```
dB/dt = I + G − (λ + m + k)B
dX/dt = S − I + rmB − λX − G
```

In light, growth G equals B times the active fraction of daylight, ln(2)/3.6 per day, the available fraction X/(B + X) and mean direct transmission (1 − exp(−τ))/τ. In darkness G is zero. The latter two growth factors assume a particular nutrient response and uniform mixing. Optical depth τ scales with living mass at fixed dry diameter and extinction efficiency two. At mean supply, the smaller cells remove about 0.13% of the direct beam in the resident trial. Extinction of direct light includes scattering. Diffuse light, clouds, climate response, other aerosols and human exposure require separate calculations.

The rate k is reef cover times capture probability (half) times the effective distance swept per day divided by depth. The distance includes the small frontal area in rowing, giving 233 m per day per unit plan area, compared with nearly 15 km per day in vertical passage. Rowing reefs also collect some cells that would settle out anyway. That catch redirects part of the physical loss. Each reef retains half the phosphorus caught. The model treats the rest of its catch as exported from the plankton habitat.

In the resident 10 µm reference trial, annual inputs of 0.03753 mg P/m² balance 0.03571 in physical loss from both pools, 0.00172 in unrecovered remains and 0.00010 in extra catch. The cells synthesise 0.00141 g of carbon per m² per year, equivalent to about 53,000 tonnes of carbon if extended over the Moon. Gross incorporation of nitrogen is 0.248 mg/m²/year before recycling. Available nitrogen, trace nutrients, exchange between separate droplets and the assumed rapid recovery of dead cells all need independent tests.

## How to reproduce the calculation

Run `python3 -m research.studies.sky_ecology.aeroplankton` from the repository root. The [scenario file](aeroplankton_scenarios.json) pins twelve parent products. The runner writes `research/runs/sky_ecology/aeroplankton.json` for comparison with the [recorded result](results/aeroplankton.json). The [tests](test_aeroplankton.py) cover surface area and transfers, replacement thresholds, controls without new arrivals, stock and flow limits, layer depth, shading and numerical reproduction. The 100 scenarios converge to successive cycles differing by less than 10⁻¹⁰ of the input accumulated over one physical lifetime. The largest phosphorus imbalance relative to supply is below 2 × 10⁻¹⁴. Doubling the fourth-order Runge–Kutta steps per cycle from 48 to 96 changes mean dry concentration by less than 3 × 10⁻⁹ µg/m³.

The next physical test needs the histories of wetting, sunlight and removal along the same air paths from forest crowns, open land and surface waters. In parallel, organisms that feed at the surface and excrete or die aloft could move phosphorus past the losses in the spray and dust routes. Measuring how often such travellers visit particular reefs would test whether they can sustain productive patches even when the intervening air is poor.
