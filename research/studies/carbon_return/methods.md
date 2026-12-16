# Carbon return calculation

[Findings](README.md) · [Lake records](beds.json) · [Carbon flows](return.json) · [Joint infrared grid](radiation.json) · [Gas response](response.json)

## What counts as a return

The [earlier carbon solver](../carbon_cycle/run.py) follows the carbon in air, plants, soils, living and built stocks, lakes, seas, sediment, peat and the crust. This study calls that solver. Changes in the living and soil stocks are net of respiration and decay. The food system cycles roughly 1.0–1.2 billion tonnes of carbon per year through production and consumption in the earlier account. Counting exhalation a second time as an independent source would add carbon for which the model had already paid when the food grew. The oxidation of methane returns its carbon to CO₂. Only the change in atmospheric methane inventory moves carbon out of that cycle.

Each case grows its biosphere at 400 ppm CO₂ for 1,000 years. We then start the comparison at 1.87 ppm methane, charging the initial difference to the starting inventory, and take 0.10 ppm nitrous oxide as given. All cases use the same old regional stocks, plant response, crop area and eight billion people. The free runs allow plant and soil carbon to fall with the earlier model’s production response to CO₂, which releases some carbon. The comparison maintains food emissions even in the late, carbon-poor years. Changes in the viability of agriculture, adaptation of vegetation and fertilization by nitrogen are unresolved.

The [driver](run.py) starts its clocks at this common age, 68 years later than the old central case’s 95% growth criterion. It advances by two Earth years through the next millennium, then five years per step. An annual supply in a table is the mean rate in the step ending at that date. The crossing times interpolate between steps. The fixed supply case holds 400 ppm and balances dissolved carbon at each step. The floor case first lets the system evolve. If the partial pressure falls below 43 Pa it restores both atmospheric and dissolved carbon at the limiting pressure. The comparison with earlier management returns carbon in dredged sediment and processes newly precipitated carbonate. All other paths cease those activities. The study assumes whatever water replacement the earlier model requires to preserve the lakes and seas.

## How much carbon stays in lake beds?

### Area and terrain

[The lake extractor](beds.py) verifies the [published lake inventory](../lake_oxygen/results/lakes.json) and its inputs. It reuses the drainage mask and eight-neighbour labelling at 16 pixels per degree, the lunar altimetry and the gravity-derived geoid. The 27,865 bodies occupy 3,922,470 km². Lakes with at least one point deeper than a kilometre occupy 2,742,675 km². Actual beds at least a kilometre down occupy 1,105,604 km². These two areas answer different questions.

For a lake of area A, every cell contributes its area times A raised to the fitted exponent. Sums within seven lake size groups and 22 local depth intervals preserve each individual lake’s area contribution. The largest lake is 200,051 km², a substantial extrapolation for a regression on Earth lakes. Topographic slope averages 5.72° on the grid above common water level outside the rain-fed lakes. We take local gradients in both directions using the latitude-dependent spacing. Slope here depends on spatial resolution. The cropped share is 5.43% of the climate grid’s dry area. The land temperature, cropland, runoff and slope are shared proxies for catchment conditions. No matching of individual lake inlets to individual farms or soil types is implied.

The [natural lake study by Mendonça and colleagues](https://www.nature.com/articles/s41467-017-01789-6) gives four global lake averages of 37, 20, 19 and 14 grams of carbon per square metre per year in Table 1. Its mixed lake and reservoir row gives 48, 39, 26 and 19. The [supplementary equations, Table 1](https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs41467-017-01789-6/MediaObjects/41467_2017_1789_MOESM1_ESM.pdf#page=7) allow the [burial calculation](sediment.py) to distinguish the two. We inspected the paper’s methods, Table 1 and the supplement. The earlier global value was a reasonable first comparison, but its reservoir contribution and size distribution differ from this census.

With decimal logarithms, cropland P in percent, slope S in degrees, lake area A in km², runoff R in mm per year and mean annual air temperature T in °C, the two regressions for natural lakes give burial B in g C/m² per year.

```text
Model 1    log B = 0.997 + 0.105 log P − 0.330 log S − 0.142 log A + 0.134 log R + 0.027 T
Model 2    log B = 0.765 + 0.065 log P − 0.307 log S − 0.124 log A + 0.146 log R + 0.069 T
```

The lake adjustments of −0.310 and −0.275 are already in the intercepts. Model 1 includes all climates and has a residual error of 0.40 decimal log units. Model 2 uses catchments below 15 °C and has an error of 0.38. The mean land air temperature is 9.85 °C, rising to 12.85 °C at +3 °C. This condition for the mean does not place every catchment within the cool subset. We invert the fitted log rates directly. Treating the 0.40 residual as Gaussian scatter in log space and estimating an arithmetic mean would move the 30.58 million tonnes to 46.73. Halving or doubling mean slope gives 38.44 and 24.33. The rates transferred to lunar conditions are scenarios without probabilities.

### Delivery, temperature and oxygen

We use the [ten unmodified coupled years](../climate_emissions/climate_inputs.json). For each local depth interval we take its area-weighted depth, interpolate the 15-level annual temperature profile of each lake column that reaches it, then weight those temperatures by area. The upper and lower endpoints hold their temperatures out to the boundaries. Beyond the deepest available column at about 3,369 m we use that column’s bed. Groups representing about 3% of the area need this extension. These estimates sample water at comparable depths. Temperature near a water body’s shore could differ from water at the same depth in a larger lake.

| Local depth | Area (km²) | Temperature (°C) | Annual carbon reaching bed | Recycled | Buried |
|---|---:|---:|---:|---:|---:|
| Under 100 m | 833,601 | 15.24 | 22.95 | 14.41 | 8.54 |
| 100 to under 250 m | 674,629 | 12.26 | 13.16 | 7.49 | 5.67 |
| 250 to under 1,000 m | 1,308,636 | 6.68 | 17.41 | 7.90 | 9.51 |
| 1,000 m and deeper | 1,105,604 | 4.45 | 11.54 | 4.69 | 6.85 |

The last three columns are million tonnes of carbon per Earth year. The annual burial calculation already includes decomposition. To separate the two flows we infer what delivery would be consistent with that net rate under a simple competition between permanent burial and decay.

[The lake sediment study by Sobek and colleagues](https://doi.org/10.4319/lo.2009.54.6.2243) reports 48% mean burial efficiency across 27 sediments in 11 lakes, 67% with high terrestrial input, and lower preservation with longer oxygen exposure. We used the published abstract. We assign the 48% reference to 10 °C as an explicit scenario. We also test 25% and 67%. The relative rate of decay comes from the 0.0362 slope in [Figure 1a of Gudasz and colleagues](https://www.nature.com/articles/nature09186/figures/1), checked on the publisher’s figure. Only the ratio of rates enters, so the intercept is irrelevant. A 10 °C increase multiplies the rate by about 2.30.

For reference efficiency e, bed temperature t and relative decay rate k, the fraction preserved is

```text
f(t,k) = 1 / (1 + k × (1−e)/e × 10^[0.0362 × (t−10)])
```

We infer delivery as B divided by f(t,1) in each depth group. We hold this delivery per unit of established plant stock fixed and recompute burial as delivery times f at the new temperature and rate. This construction reproduces the empirical starting estimate exactly. It cannot independently establish the amount decomposed. The alternative spatial fits instead recompute net B from the air temperature, allowing changes in delivery. The temperature terms are never both applied to the same net rate.

Doubling decay only at depths under 200 m leaves 25.93 million tonnes buried. Halving it in the deeper groups leaves 35.83 million. These tests classify each group by its representative depth. The archive provides temperatures, without measured oxygen exposure times. Assuming all additional recycling went through aerobic oxidation of carbohydrate, the extra 10.28 million tonnes of carbon recycled under doubled decay would consume about 27.4 million tonnes of oxygen annually, from one O₂ per carbon. The experiment does not establish this supply. Oxygen depletion, release of nutrients and changes in methane production could all change the result. Peat and marine burial retain the earlier independent rates, with separate peat and zero-burial tests.

## Water and rock

The extractor verifies the raw weather files and annual reductions for years 20–29. It checks all 120 records per year and reproduces precipitation and evaporation from native fields 142, 143 and 182. It integrates diagnostic 160 over the whole grid and divides by land area. The diagnostic includes routing, so summing only over land would miss the discharge to water. The result is **105.41 mm per Earth year**, compared with 105.49 mm from the independent land precipitation minus evaporation calculation. Both use 365.25 days of the sampled mean flux. Each archive year contains 357.5 days.

The [old springs accounting](../springs/README.md) distinguishes 3,751 km³ a year of runoff from land from 7,240 km³ of total river discharge, including water falling on lakes. The new land runoff is 2,463 km³ a year. We scale the earlier delivery and rock calcite rates by 2,463/3,751 and by the old weathering law’s exponential temperature response, exp(0.0642 × change in land air temperature in °C). The previous delivery fractions already discount rain on lakes. We scale the carbon that enters the filling crust from land with flow alone. The old lake and sea seepage schedules remain. This is a sensitivity to the amount of water available. The calculation retains the original drainage map, groundwater structure and mineral reactions. A rerouting of the cooler world could change the lake area as well.

The single sea in the original chemistry solver cannot distinguish the saline South Pole–Aitken Sea from the other seas. We use the fresh sea surface temperature and chemistry as the main comparison with that earlier work. Treating all seas as saline at the southern sea temperature moves the central annual requirement at world age 10,000 from 97.3 to 103.7 million tonnes and the time to 43 Pa from 653 to 687 years. These cases cannot establish the answer for partially connected water bodies. The methane and nitrous oxide products already separate saline and fresh water. A separate test treats the 2.11 million km² of smaller common-level waters as rain-fed lakes for organic burial, replacing their share of marine burial. It raises the requirement to 113.2 million tonnes.

The decline in supply after world age 10,000 reflects a change in the older model’s prescribed rate of crustal filling between its 1,000–10,000 and 10,000–100,000 year intervals. Compare cases at the same age. The simulated ten-year temperature record cannot resolve this transition.

## The gas feedback calculation

The [trace gas study](../climate_emissions/README.md) supplies the 0, +2 and +3 °C cases. We use the midpoint food estimates, nutrient-poor waters and half methane uptake in soil below 5 or at least 450 mm of water in the 500 mm store. Emissions from food remain constant. Wild methane scales with the development of land plants in the earlier carbon model. Soil uptake is proportional to atmospheric methane. Nitrous oxide accumulates at the temperature-dependent annual rate, with negligible loss behind the shield. Its sources do not follow the falling biomass in this calculation. This could overstate the later warming.

[The new radiation calculation](radiation.py) uses the [previously verified spectroscopy](../greenhouse_gases/columns.py) to compute joint absorption at 110 pairs of concentrations and four intermediate checks in the prescribed year 29 column with a 200 K upper atmosphere. We interpolate retained infrared flux bilinearly in the logarithms of both concentrations. The two matching published cases and the no-gas flux agree within 0.000001 W/m². The largest absolute error on the four withheld pairs is 0.039 W/m². No methane or nitrous oxide value leaves this grid.

[The temperature estimate](response.py) takes the difference from the 1.87 and 0.10 ppm starting pair. We multiply by 0.6135, the mean of the [earlier Earth scaling factors](../greenhouse_gases/README.md). We add the change in net flux from the older CO₂ calculation at 290 K and divide by the heat loss of 2.78 W/m² per degree fitted over coupled years 10–29. This adds two changes from different profiles. The interaction of CO₂ with the other bands, solar absorption, real cloud changes and equilibration of the ocean remain uncertain. This calculation does not add the unmodified climate’s remaining heat imbalance to the gas effect.

At each step we interpolate the wild methane source, soil uptake, nitrous oxide emission and annual lake burial between the three climate cases. Outside their range the nearest biological endpoint holds, including the last 1,135 years of the central free run. The older solver already applies the CO₂ response to weathering. We add only the methane and nitrous oxide increment there. The feedback test leaves dissolution constants at the original cooler temperatures. It estimates an immediate response to changing gases without solving how circulation or rainfall evolves. Its prescribed temperature response cannot diagnose a self-sustaining greenhouse instability.

## Reproduction

For the retained results and the offline page, run these commands in the climate worktree.

```sh
python3 -m pytest -q research/studies/carbon_return visualization/carbon-return
python3 visualization/carbon-return/build_carbon.py
```

Open `research/runs/carbon_return/comparison.html`. The [builder](../../../visualization/carbon-return/build_carbon.py) embeds both results and records the hashes of the data files, template and builder. The upper controls select gas responses. The lower controls compare decomposition and replenishment at fixed weather independently.

To repeat the full calculations, use a fresh GEEKOM directory with the same relative repository paths. The [original lake extractor](../lake_oxygen/lakes.py) and [radiation study](../greenhouse_gases/README.md#reproduction) require the recorded geography and spectroscopy inputs. The verified [climate arrays](../climate_emissions/README.md#climate-records) go in `fields/`. The raw climate jobs named by [the manifest](../climate_emissions/climate_inputs.json) sit beside the study directory. Use the lab environment and an empty output directory. The example assumes the climate repository and fields are in the job root.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD"
py=/media/projectspace/world-crafting-research/venv/bin/python3
mkdir reproduce
cd reproduce
src=../research/studies/carbon_return
nice -n 10 "$py" -m research.studies.carbon_return.beds ../fields ../.. beds.json
cmp beds.json "$src/beds.json"
nice -n 10 "$py" -m research.studies.carbon_return.radiation
cmp radiation.json "$src/radiation.json"
nice -n 10 "$py" -m research.studies.carbon_return.run
cmp return.json "$src/return.json"
nice -n 10 "$py" -m research.studies.carbon_return.response
cmp response.json "$src/response.json"
```

Each step reads verified retained parents. For an independent regeneration, compare each output before using it as the parent of the next calculation. The study ran in `/media/projectspace/world-crafting-research/agents/terluna_carbon_20261216_mO5vuQu9` with four workers for the infrared grid and one worker for each carbon calculation. The local archive is `/media/projectspace/terluna-research/carbon-return-20261216-mO5vuQu9`. It retains the derived results and logs. Original third-party files stay outside the repository.

| Source checked | SHA-256 of the bytes read |
|---|---|
| [Mendonça et al. main paper](https://www.nature.com/articles/s41467-017-01789-6.pdf) | `fd1768ea36264797a66354673b2d0e0a133ccd824e85e2d5b3df36fd91c285af` |
| Supplementary information, Table 1 above | `5b32d154e7c83e4f105eef6478f84e05e61a2d48fb263acf1607b3a949153d68` |
| [Gudasz et al. Figure 1](https://media.springernature.com/lw1200/springer-static/image/art%3A10.1038%2Fnature09186/MediaObjects/41586_2010_Article_BFnature09186_Fig1_HTML.jpg) | `c9427def9dabe1696839586e56c1c3675f79903023c51adeb486e92c619368d0` |

The Gudasz publisher PDF endpoint returned an HTML article page. We used the figure itself for its slope. The source review covers the selected relationships described here. It does not establish their validity in lunar habitats.

## Verification

The earlier model reproduced all four central pressure crossing times within the precision of its tables and the annual carbon import of 220.55 million tonnes at age 10,000. The three new fixed climates each include 28 alternatives. Eleven feedback cases each compare three management paths. Halving the step changed the central sampled CO₂ by less than 0.035 ppm and threshold times by less than 1.8 years. The largest relative accounting residual across carbon, cations, alkalinity and recovered minerals was below 0.00000000001. Separate GEEKOM calculations reproduced `beds.json`, `return.json` and `response.json` byte for byte. Spectral checks used the earlier references and four withheld combinations.

`make check CHECK_ARGS='--include research/studies/carbon_cycle/test_run.py research/studies/climate_emissions/test_emissions.py research/studies/greenhouse_gases/test_greenhouse.py'` passed 45 tests across the four studies. The layer check found no violations in 2,134 files. Two separate viewer tests passed. A Chromium check compared all three policies in 121 combinations of assumptions, year and chart span and checked 30 combinations of temperature and lake bed assumptions. The desktop and phone views were inspected. All 30 local links in the findings and methods resolved. These checks cover the selected calculations and display. They do not validate terrestrial rates on Terluna.
