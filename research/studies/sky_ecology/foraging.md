# What can a sky reef eat from the air?

**The best opportunity for filter feeding comes when a broad reef changes height.** The two-kilometre reef exposes 26 times as much area to flow from above or below as it does when rowing edge first. If a ten-kilometre climb takes it through a rich layer of aerial plankton, catching about 5% of the organisms it passes and retaining half their phosphorus would meet the lower estimate of its phosphorus losses for the entire 32-hour round trip. The earlier estimate of particles near the ground would leave it short even if that concentration extended all the way up.

That contrast suggests two different ways a reef could use its fins. It could stay within moist air long enough to keep photosynthesising. It could also position itself to cross a productive layer during a climb or descent it already needs to make. The [passage trials](#following-water) give an immediate advantage to finding moisture. The case for feeding on the climb depends on the existence of that living layer, on the air passing close enough to the reef for it to capture particles, and on replenishment of the water it uses in flight. These are conditional calculations for Terluna's gas-borne photosynthetic organisms, called aerophytes here.

The [aeroplankton calculation](aeroplankton.md) tests how much of that food could grow on nutrients from surface waters, tree crowns and the ground. At the mean supply in the favourable resident trial, repeated vertical passages replace only 1.83% of the lower phosphorus loss at 1% reef cover. The rich layer below tests what a reef could gain where food has accumulated.

## What is suspended in the air?

The [near-ground aerosol study](../open_moon_aerosol/README.md) estimated the numbers and sizes of several types of particle for an earlier climate. From those distributions the [calculation](foraging.py) obtains the following **dry masses at two metres**, with biological material divided into coarse particles and very small fungal fragments. Only the coarse biological mode enters the feeding trial. Its assumed abundance includes all material in the mode, even though some could be indigestible. A missing component means the earlier calculation did not assign it a separate population.

| Region, central case | Total by day, µg/m³ | Total at night, µg/m³ |
|---|---:|---:|
| Seas | 1.45 | 0.56 |
| Lakes | 2.50 | 2.28 |
| Wet land | 2.50 | 1.54 |
| Fog desert | 4.78 | 1.99 |
| Dry polar land | 1.28 | 0.22 |

Over wet land, night raises the number from 195 to 224 particles per cubic centimetre even as the mass falls. The extra 30 nm fungal fragments contribute only 0.0031 µg/m³. The coarse biological particles alone contribute 1.74 µg/m³ by day and 1.07 at night. Weighting the day by 95/180 of the cycle gives **1.42 µg/m³**. The earlier [food web](food_web.md) used a separate illustration of resident aeroplankton at 0.01–0.1 µg/m³. Its one-picogram cell represents wet mass. These populations may overlap.

For a lognormal mode with number density N, dry median diameter d, geometric standard deviation σ and particle density ρ, volume weighting gives mass concentration Nπρd³ exp(4.5 ln²σ)/6 in consistent units. The median of the resulting mass distribution is d exp(3 ln²σ). The [input record](foraging_scenarios.json) assigns 1,000 kg/m³ to the two biological modes and 2,600 kg/m³ to dust, drawing on the [Earth comparison of biological and mineral particles](https://doi.org/10.1029/2023JD039236). Other modes keep the aerosol study's mixed value of 1,700 kg/m³. The tails of broad distributions matter disproportionately.

### Gravity and residence

Hold the source per square metre fixed. In a layer of depth H with uniform concentration C, particles fall out at speed v and other processes remove them over a time T. At steady state the supply is C(v + H/T). The [dry sphere calculations](../aerial_ecology/results/aerial_ecology.json) give the lunar fall speeds. Scaling gravity alone in the same air reduces them to 16.5% of the Earth values. Retaining rain and other removal mechanisms as separate losses changes how this slower settling affects abundance.

| Dry diameter | Lunar fall time through 1 km | Lunar concentration divided by Earth's, both layers 1 km deep, other losses in 3 days | Same, 30 days | Lunar layer 5 km deep, Earth layer 1 km, 30 days |
|---|---:|---:|---:|---:|
| 1 µm | 1,974 days | 1.01 | 1.08 | 0.22 |
| 10 µm | 22.6 days | 1.59 | 3.88 | 1.43 |
| 25 µm | 3.65 days | 3.27 | 5.49 | 3.83 |

Slower settling can enrich the air in large particles while reducing the flux onto a reef. For example, at 10 µm with 30-day losses and equal depths the concentration increases 3.88 times but the downward flux reaches only 64% of the Earth value. More material is removed by other routes before it falls. The [dry deposition review by Farmer, Boedicker and DeBolt](https://repository.library.noaa.gov/view/noaa/65867/noaa_65867_DS1.pdf) describes further effects of turbulence, particle size and surface properties. The examples isolate gravity. Actual emission, mixing depth and scavenging also change. The earlier lunar particle estimates already include gravitational assumptions, so they receive no second multiplier.

### What to carry into the air quality study

The [results](results/foraging.json) retain 30 combinations of region, particle loading and phase in `spectra`, including number, mass by source mode, mixing depth and mass below 1 µm, from 1 to 2.5 µm, from 2.5 to 10 µm and above 10 µm. The bins describe **dry physical diameter**. Comparing exposure across habitats will require aerodynamic size, hydration, composition, duration and local activity. Keep the original modes available for that conversion.

The old desert assumptions are particularly uncertain. Its high daytime case assigns 173 µg/m³ to a single dust mode. The [aerosol study's caveats](../open_moon_aerosol/README.md#open-questions) document changed information on dew and salts. Both coarse dust and spray tails need better resolution. Preserve the high case as a sensitivity test until the surface emissions and weather can be recomputed together. The feeding trials supply no health thresholds or exposure frequencies.

## How much reaches a reef?

A mature reef that recovers litter as effectively as a forest floor needs **12.6–138.8 mg of phosphorus per square metre each year** to replace losses, before any atmospheric input. Its [carbon account](../sky_reef_fins/circulation.md) spends 1,115 g of carbon per square metre each year. The two needs differ enough that a catch can matter for phosphorus while contributing almost nothing to energy.

For the first trial the wet-land biological concentration extends to the collectors wherever they fly. [Myriokefalitakis and colleagues](https://bg.copernicus.org/articles/13/6519/2016/bg-13-6519-2016.pdf#page=7) assumed one phosphorus atom per thousand carbon atoms in primary biological aerosol. With the earlier dry carbon fraction of 45%, that gives 0.116% phosphorus by mass. The reef captures half of the particles incident on its collecting areas, assimilates 60% of their carbon and keeps half their phosphorus. All three fractions are trial assumptions.

| Motion in the lower drag case | Air speed relative to reef while collecting | Phosphorus retained, mg/m²/year | Share of lower need |
|---|---:|---:|---:|
| Free drift, particles settling onto the top | 0 m/s horizontally | 0.00098 | 0.0078% |
| Rowing with a filter over the full leading edge | 0.071 m/s | 0.036 | 0.29% |
| Tubes in the water ten minutes each hour | 0.462 m/s during tow | 0.039 | 0.31% |
| Continuous slow drinking | 0.461 m/s | 0.230 | 1.83% |

The 60 m deep, 2 km wide leading edge offers 120,000 m² against 3.14 million m² of plan area. The swept volume per second is the product of edge area and air-relative speed. The top also intercepts falling particles. A uniform wind carries both the reef and its food. Rowing past the air or slowing down by trailing [water intakes](../sky_reef_fins/visit.md) creates the relative flow. The tow examples grant the earlier slip speed despite any additional wind drag on the filter. At the same rowing speed a **one-kilometre round giant** with its whole face collecting could obtain 5.7% of its own lower requirement. Whether it can maintain that speed with the filter open is unknown.

The [fin study](../sky_reef_fins/README.md) gives 0.094 and 0.033 m/s with a 20-second stroke. At fixed thrust, adding drag area equal to the entire leading face reduces these to 0.071 and 0.032 m/s. The rowing charge uses the earlier allowance for wet tissue and accelerated air, scaled with the cube of the original speed. It takes 0.76% of the reference carbon surplus. Flow and thrust through an actual porous collector remain coupled.

The upper surface receives a mass-weighted settling flux calculated with Stokes drag in the earlier air. A separate check extends the [fog collector approximation](../aerophytes/water_sources.json) to dry spheres and 0.1 mm fibres. With Stokes number ρd²v/(9μD), for particle diameter d, fibre diameter D, air viscosity μ and relative speed v, the fraction striking an isolated fibre is estimated as St/(St + π/2). Integrating through the mass distribution gives only 3.8% for rowing and 18% in continuous tow. Actual filters divert air around the fibres and the reef. Sticking, escape, blockage and maintenance remain open.

Even at the generous half capture, rowing yields just 0.017 g C/m²/year, about **0.0015%** of annual carbon expenditure. At this composition it would take 497 µg/m³ of biological material to meet the lower phosphorus requirement, or 94 mg/m³ to cover the whole carbon bill at fixed speed. These values are extrapolated requirements. Light extinction and the cost of maintaining the filter would change long before a uniform column reached the latter value.

## If the food grows in the sky

The [aerial productivity study](../aerial_productivity/README.md#suspended-microbes) asks what a population of compact cells could weigh at a given optical depth. Here it replaces the ordinary background. Give the cells the phosphorus-rich C:P ratio of 106:1 by atoms used in the earlier plankton comparison, about 1.095% phosphorus by dry mass. Distribute them through 20 km of air at optical depth 0.1. With the same extinction efficiency, a 10 µm sphere carries ten times the mass per unit optical area of a 1 µm sphere.

| Cell diameter | Dry material | Phosphorus retained by drifting reef | Retained by rowing reef | Share of lower and higher annual needs while rowing |
|---|---:|---:|---:|---:|
| 1 µm | 1.67 µg/m³ | 0.00084 mg/m²/year | 0.389 mg/m²/year | 3.1% and 0.28% |
| 10 µm | 16.67 µg/m³ | 0.738 mg/m²/year | 4.62 mg/m²/year | 37% and 3.3% |

Continuous rowing through the larger cells yields 0.228 g C/m²/year against 6.72 g C/m²/year spent rowing. Even the rich case favours feeding during useful movement. Raising the optical depth to 0.273 would supply the lower phosphorus requirement in the same geometry. That column takes 24% of the light out of a direct beam. The direct-beam comparison scales carbon fixation with transmitted light for a reef below the column. Scattered light, depth within the layer, cloud effects and physiological saturation would all alter the trade.

### Feeding on a climb or descent

A 10 km crossing through those 10 µm cells presents 167 mg of dry food per square metre of reef. With the trial capture and retention it delivers **0.456 mg of phosphorus**. The [return journey](../sky_reef_fins/visit.md#getting-down-and-back) takes 32 hours, costing 0.046–0.507 mg of phosphorus per square metre over both legs. The relevant capture fraction is the fraction of everything in the geometric path that ultimately sticks, including losses as air diverts round the body.

| Food available through the full 10 km | Capture needed for lower losses over the round trip | Capture needed for higher losses |
|---|---:|---:|
| Coarse biological material at the wet-land concentration, one useful leg | 558% | 6,149% |
| 1 µm plankton, one useful leg | 50% | 556% |
| 10 µm plankton, one useful leg | 5.0% | 56% |
| 10 µm plankton, fresh air on both legs | 2.5% | 28% |

Values over 100% rule the case out. A thin patch supplies only the column actually crossed. At 50% capture the larger cells give the lower-loss reef 13.2 Earth days of phosphorus on one passage. The higher-loss reef gets 1.2 days. These are amounts relative to mean consumption, conditional on storage. A full return through fresh air gives 0.045 g C/m², still below the 0.062 g C/m² equivalent spent pumping air, with another 4.07 g C/m² in ordinary costs. The trip must also replace at least 77% of its nominal water use en route to stay within the earlier pressure allowance. The vertical calculation assumes an unchanged flight profile and ignores the much smaller particle fall speed. Gas cells may divert nearly all the flow around a reef. The interception fraction is the biological and aerodynamic question to resolve.

### Can the food replace itself?

The earlier example grants cells 20% of the time in favourable conditions, division in 3.6 days of favourable exposure and other mortality of 1% a day. A **30-day physical removal time** gives decline even before grazing. A **100-day removal time** leaves growth of 1.85% a day before grazing. These are exponential rates in a model with ample resources. Both times include sedimentation. In the horizontal calculation, the reef intercepts part of the falling flux that would otherwise leave the layer. Only the lateral catch adds to that loss.

Let f be the sum of reef areas divided by the area under the food layer. Reefs continuously crossing fresh air remove a fraction per day equal to f times the captured air volume per unit reef area per day divided by the layer depth. At 50% capture and an uninterrupted 32-hour round trip through 20 km altogether, the 100-day case can replace the catch up to **4.94% simultaneous cover**. A population at 1% could fit that limit. At 10% it would have to feed less often, find another source or deplete the layer. This assumes rapid mixing throughout the 20 km, including the upper half the reefs never reach. Local depletion could occur sooner.

Maintaining the 10 µm column requires another transport system. Physical removal exports **13.3–44.4 mg P/m²/year** from it, before any further loss to grazers. The [natural dust supply](../sea_nutrients/results/dust.json) on the central moving-ground scenario contains only 0.030–0.360 mg P/m²/year averaged over the Moon. Even sending every grain to plankton leaves a worldwide layer far short. A regional bloom could concentrate imports from a much larger catchment. Biological transport from land or water, recycling of sinking material and the actual loss time would set its extent. The ground spectra, the suspended population and this annual dust supply are separate comparisons. Adding them as independent sources would risk counting the same phosphorus several times.

## Following water

The [paired passage calculation](encounters.py) follows the area of a circular reef overlapping a two-kilometre-wide strip for 12, 48 or 72 hours. Each comparison starts at the centre and at ±0.5, 1, 1.5, 1.9, 2 and 2.5 km from it. One colony drifts, one rows towards greater overlap and a control rows the other way. The reef senses the direction only while an edge intersects the strip. A half-hour delay separates sensing from action and a 120 m central zone suppresses new turns. A strip that lasts the entire encounter and instantaneous changes in speed once a command arrives favour steering. The model prescribes the response to a local cue. Whether the [distributed control system](../sky_reef_fins/perfusion.md) produces that response in flight remains open.

The table counts starting positions that kept up with fixed expenses for **48 hours** in the lower drag case. A reef spends its working carbon if water limits photosynthesis. It fails the test as soon as it cannot pay its carbon or phosphorus costs from intake and working stores. Actual death, dormancy and tissue damage would require additional evidence.

| Supply | Cross-flow relative to strip | Drift | Seek moisture | Reversed response |
|---|---:|---:|---:|---:|
| Fresh water below | 0.05 m/s | 0 of 13 | 11 of 13 | 0 of 13 |
| Humid air at 10 km | 0 m/s | 5 of 13 | 9 of 13 | 1 of 13 |
| Humid air at 10 km | 0.05 m/s | 6 of 13 | 11 of 13 | 0 of 13 |
| Humid air at 10 km | 0.15 m/s | 0 of 13 | 0 of 13 | 0 of 13 |
| Humid air with 10 µm plankton | 0.05 m/s | 6 of 13 | 11 of 13 | 1 of 13 |

In the 0.05 m/s humid-air comparison, the reef's mean time in moisture, weighted by area, rises from 5.6 to 37.7 hours. The mean carbon it fixes rises from 2.54 to 7.98 g/m² while costs rise from 6.59 to 7.10 g/m². The higher drag body can row at only 0.033 m/s and improves the count from six to seven. With the plankton and full frontal filter, steering raises mean captured phosphorus from 0.00047 to 0.0149 mg/m². Even there the moving reef averages only 0.00074 g/m² of assimilated food carbon against 7.51 g/m² from light.

The following assumptions set the scope of the counts.

- **Air.** The strip has 90% relative humidity and the surroundings 63.8%. In the [cool-leaf trial](../aerophytes/water.md) those two environments cost 69 and 252 g of water per square metre per Earth day at full photosynthesis. A hypothetical vapour collector with area 8% of the footprint provides 50 and 17 g respectively. The assumed surface has water activity 0.5 and heat transfer coefficient 2 W/m²/K. Restoring the collected water to tissue activity 0.99 costs five times the reversible chemical work, charged as 0.0113 g C per gram of water. The product also tests no collector and 20% area. Heat rejection, plumbing and mass remain unpriced.
- **Water below.** The trial substitutes continuous collection over smooth fresh water, at the inherited break-even flow, for vapour uptake. Modules raise their tubes while rowing. The calculation charges for lifting the water and allows 9 g/m² of working water within the earlier entry margin. It carries over the dry air leaf cost, without resolving local temperature and humidity. The strip must persist along the drift. Deployment, priming at each restart, altitude transients, waves and failures would make this test harder.
- **Stores and control.** The earlier [circulation calculation](../sky_reef_fins/circulation.md) supplies the full starting stores of 43.6 g water per square metre aloft, 4.43 g carbon and 1 mg phosphorus. The calculation pools them across the whole colony, charges full rim circulation and pays for each active stroke at the unfiltered trial power. It prorates fixation with water use and caps stored carbon, recording later unpaid costs as a deficit. Negative balances quantify unmet demand. Solar and metabolic rates are cycle means. A real dark interval needs its own carbon history.
- **Food.** The basic trials credit falling biological particles at the wet-land estimate for phosphorus only, adding lateral catch during tow. The alternative rich strip replaces this background on the overlapping area. It charges the filter drag, assigns the same overlap to the face, and reduces potential fixation and transpiration with the transmitted direct light. All tests use the higher mature phosphorus demand. A separate count gives the result with continuous external replacement of that phosphorus.

At 72 hours the 1 mg mobile pool runs out even for the rich strip. With external phosphorus replacement, eleven of the thirteen starting positions still cover carbon costs by steering through that strip at 0.05 m/s, against none by drifting. The reserves in this experiment are working allocations from the control study. The [whole community](phosphorus.md) holds grams of phosphorus per square metre, most of it in tissues. How rapidly the colony can mobilise that stock matters far more than the imposed 63-hour working supply once a journey lasts several days.

## Where the rest of the food comes from

**A reef's most valuable catch may be its own litter.** In the [community phosphorus account](phosphorus.md), moving from bare surfaces to pools and decomposers that retain litter as a forest floor does cuts the lower-loss reef's annual requirement from 157 to 12.6 mg/m². At higher losses the reduction is from 1,042 to 139 mg/m². The pools also give grazers and decomposers a continuously accessible source of food. The larger flyers can bring in nutrients when they roost after feeding elsewhere. These exchanges link the aerial population to the productivity of the seas and land.

- **Grazers.** Giving all the unprocessed catch from continuous rowing in the rich 10 µm layer to resident grazers would cover only 1.3–2.3% of the extra phosphorus in food they would need to grow as fast as their carbon supply allows. This alternative spends the catch once. The same material cannot also count as an independent import for the host.
- **Flyers.** With ordinary biological fallout and rowing, the remaining phosphorus deficit would take the equivalent of roughly 0.94–3.4 of the earlier giant flyers modelled on the albatross roosting on a two-kilometre reef all year at the low end, or 10–37 at the high end. These equivalents use the [previously estimated deposition per visitor](phosphorus.md), before separate rain or mineral inputs. The rich plankton alternative reduces the figures to 0.6–2.1 and 10–36. The actual supply depends on the flyers' diets, roosting time and abundance. A roost redistributes nutrients across habitats and can deplete the donor.
- **Other reefs.** At 1% random cover a falling piece of litter has about a 0.5% chance of passing a lower reef in a simple ordering by height. Catching half that material returns just 0.021–0.075 mg P/m²/year averaged over the reefs. If two equal reefs stay aligned with the falling material, the lower one could receive 4.25–15.0 mg/m²/year. The upper one still loses it. Across the pair, the gain per square metre is half the gain on the lower body. The [sky snow calculation](food_web.md) puts fine flakes kilometres downwind of their source. Any repeated association would have to follow that displacement and pay for shade.

The useful comparison for a population is now between residents that follow moisture, reefs tracking falling litter and occasional vertical migrants that encounter plankton. A route with an independently supplied humid layer could sustain residents even where grazing makes little difference. A nutrient-rich crossing could justify keeping collectors on a migrant already changing height. The next discriminating measurements are the biological mass and phosphorus profiles during wet and dry periods, the fraction of particles that actually strike a porous reef, and the duration and cross-flow of humid patches along reachable paths. Following cohorts through those fields would also require heat, gas leakage, control delays, the wet survival of their tenants, recruitment and losses during storms.

## Reproduction and scope

The [scenario record](foraging_scenarios.json) identifies the ten parent products by schema and SHA-256, including the earlier climates, designs and Earth comparisons. Run `python3 -m research.studies.sky_ecology.foraging` from the repository root for an independent copy in `research/runs/sky_ecology/foraging.json`. The [numerical controls](test_foraging.py) cover mass integration, gravity, steering, the filter and light budgets, phosphorus allocation, paired controls and exact regeneration. They test arithmetic and behaviour under specified conditions. Neither the standing concentrations aloft nor physiological survival have been measured.
