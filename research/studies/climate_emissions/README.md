# Methane and nitrous oxide in the cooler climate

The [carbon return study](../carbon_return/README.md) follows these gases together with changing CO₂ and plant stocks after deliberate methane and nitrous oxide controls cease. It also estimates how much decomposition can reduce carbon replenishment.

16 December 2026 · [Annual and ten-year budgets](emission_budget.json) · [Rebuild the comparison](#reproduction)

**A cooler world gives us less methane from open water, but it does not guarantee less work removing methane from the air.** The nutrient-poor lake and sea calculation falls from 0.57 to about 0.12 million tonnes a year. Wetlands matter more. At the assumed extent of 986,000 km² they supply 26.33 million tonnes a year before prevention. The old accounts allowed 19.7 million tonnes. That increase comes from changing the estimate of wetland emissions. Cooling itself reduces the flux in this calculation.

**At a methane ceiling of 2.90 parts per million (ppm), the warmer design could dispense with active removal if the soils work well enough.** In the +3 °C case, the higher food estimate requires soil uptake of 2.15 million tonnes per year per ppm. The soil calculation gives 2.92 with temperature alone and 2.19 if uptake halves at the extremes of soil moisture. A wider definition of those extremes brings uptake down to 1.77. That leaves **1.10 million tonnes a year** to remove. All three estimates assume that 90% of wetland and food emissions are already prevented. None establishes that such a cut can be sustained.

For nitrous oxide, the main calculation gives a smaller source in the present climate. At +3 °C the upper estimate reaches almost exactly the old upper estimate. The result depends on how we interpret the earlier Earth-wide rates and which sources can be controlled.

## What changes with temperature

The [natural run](../initial_cover/persistence.md) averaged **11.19 °C** over coupled years 20–29 and reached **11.37 °C** in year 29. We compare each of 1,200 intervals with the same cells and weather 2 °C and 3 °C warmer. These increments are additional to the unmodified run at the same time. We give no credit for further warming as the ocean adjusts. Rain, available water, currents, ice history, lighting and food production stay fixed. The calculation cannot predict changes in the area of wetlands or the circulation of warmer seas.

All fluxes below are in **million tonnes per Earth year**. The 357.5-day model years supply the temperature and moisture distributions for those annual rates. Methane uses the mass of CH₄. Nitrous oxide uses the mass of nitrogen released as N₂O. Ranges pair the lower and higher source assumptions. They have no assigned probabilities.

| Annual flux | 11.19 °C | +2 °C | +3 °C |
|---|---:|---:|---:|
| Wetland methane before controls | 26.33 | 31.80 | 34.95 |
| Methane from nutrient-poor lakes and seas | 0.118 | 0.154 | 0.176 |
| Food and cattle methane before controls | 4.11–25.71 | 4.11–25.71 | 4.11–25.71 |
| **Methane before controls** | **30.56–52.16** | **36.06–57.66** | **39.23–60.83** |
| **Methane after 90% cuts on land, open water uncut** | **3.16–5.32** | **3.75–5.91** | **4.08–6.24** |
| Natural soil nitrogen as N₂O | 0.51–0.68 | 0.64–0.84 | 0.71–0.94 |
| Freshwater nitrogen as N₂O | 0.060–0.262 | 0.071–0.307 | 0.077–0.332 |
| Saline sea nitrogen as N₂O | 0.018–0.031 | 0.018–0.031 | 0.018–0.031 |
| Food nitrogen as N₂O | 0.134–0.380 | 0.134–0.380 | 0.134–0.380 |
| **Nitrogen as N₂O before controls** | **0.73–1.35** | **0.86–1.56** | **0.94–1.68** |
| **After a 95% cut everywhere** | **0.036–0.068** | **0.043–0.078** | **0.047–0.084** |
| **After a 95% cut on land, water uncut** | **0.111–0.346** | **0.128–0.399** | **0.137–0.429** |

The [older global account](../domain_synthesis/README.md) gave 63.0–84.6 million tonnes of methane before controls and applied the same cut to all sources. It assigned 39.22 million tonnes to lakes using one rate per unit area. The [later water study](../lake_methane/README.md) replaced this term with the depth-dependent flux from lakes **and** seas. That study's nutrient-poor case left **2.95–5.11** million tonnes a year after 90% cuts elsewhere. The new estimate of **3.16–5.32** under the same rule is slightly higher. Most of the difference from the older global account comes from how open water was treated.

For comparison across climates, the food terms retain the [same eight billion people, food mix and cattle allowance](../domain_synthesis/ledgers.py). The model has estimates per unit of food and livestock, with no site-specific relationship between those emissions and outdoor temperature. It retains the earlier omission of heritage manure from nitrous oxide. If food emissions escape in full while wetland emissions fall by 90%, the higher food estimate leaves **20.91 million tonnes of methane per year** to remove at +3 °C and 2.90 ppm even if soil uptake follows temperature alone.

## How much methane the soils can take up

The [soil model](exposure.py) applies the temperature response to each interval, excluding the assumed wetland area from upland uptake. We compare the response with and without a further reduction in uptake in very dry and very wet soil. These moisture cases test the consequence of limited water or poor aeration. The model's 500 mm store represents available water. It cannot tell us how much pore space is filled with water or how much oxygen reaches the soil.

| Soil assumption | Uptake per ppm now | At +2 °C | At +3 °C | Removal at +3 °C and 1.87 ppm | Removal at +3 °C and 2.90 ppm |
|---|---:|---:|---:|---:|---:|
| Temperature response alone | 2.53 | 2.80 | 2.92 | 0–0.78 | 0 |
| Half uptake below 5 mm or at least 450 mm | 1.90 | 2.09 | 2.19 | 0–2.15 | 0 |
| Half uptake below 25 mm or at least 400 mm | 1.53 | 1.69 | 1.77 | 0.77–2.93 | 0–1.10 |
| No uptake below 5 mm or at least 450 mm | 1.26 | 1.39 | 1.45 | 1.37–3.53 | 0–2.04 |

Uptake is in million tonnes per year per ppm and active removal in million tonnes per year. The 5 and 450 mm limits affect 39.5% and 11.4% of upland area and time respectively. In the higher food case at +3 °C, halving uptake there leaves just **0.097 million tonnes a year** of spare capacity at 2.90 ppm. The ten individual annual estimates leave 0.064–0.131 million tonnes. Switching to the old warm water flux exhausts that allowance and leaves 0.30 million tonnes to remove. A high methane share at the bed in the cooler calculation leaves 0.82 million tonnes to remove.

In the same half-uptake case, the minimum cut needed at +3 °C to avoid atmospheric removal falls from **93.6% at 1.87 ppm to 89.8% at 2.90 ppm** for the higher food estimate. Allowing methane to accumulate to the higher ceiling could save work. The warming from that accumulation would come slowly. Ending active removal from 1.87 ppm gives **1.87–1.99 ppm after a century**, approaching **1.87–2.86 ppm** in the long run. The [radiation study](../greenhouse_gases/README.md) gives a temperature effect for reaching a specified concentration. A ceiling alone cannot produce that warming.

For a steady annual source S after prevention, uptake k per ppm and ceiling C, active removal is the larger of zero and S − kC. With no active removal, concentration approaches S/k with time constant 1,760/k years. The code averages annual rates before solving for the balance. It does not treat the ten years as independent realizations of a settled climate.

## Nitrous oxide accumulates independently

The earlier aggregate estimate was **1.09–1.68 million tonnes of nitrogen a year**. The reference test assigns the old natural-soil rates to air at 15 °C. Assigning them instead to 10 °C gives **1.10–1.84 today and 1.46–2.37 at +3 °C**. The direction of the revision depends on that choice. At +3 °C, cutting soil emissions in half during the driest intervals gives 0.82–1.52 in total. Doubling them during the wettest gives 1.04–1.81. These cases express uncertainty in soil emissions under different water and oxygen conditions.

The inventory is 3.07 million tonnes of nitrogen per part per billion. With a 95% cut across every source, filling an initially empty atmosphere to 0.10 ppm would take about **4,550–8,440 years** today and **3,650–6,510 years** at +3 °C. An atmosphere already at the design level must offset the whole remaining flux to stay there under the earlier assumption of negligible chemical loss. Applying a 95% cut only to land leaves as much as 0.43 million tonnes per year at +3 °C. These figures describe nitrous oxide (N₂O). Nitric oxide (NO) is a separate gas.

## What the temperature and moisture records support

**Wet margins.** The [earlier ecological calculation](../../../biosphere/ecology/screen.py) assigned 2.6% of the Moon to wetlands, with alternatives of 1.3% and 5.3%. We keep those areas as scenarios and distribute them among land cells beside lakes and seas in proportion to annual mean soil water. No cell can contribute more than its area. The climate grid is 64 by 32. A wet cell margin indicates a candidate location, with no measured water table. Spreading the same central area uniformly across land changes today's estimate from 26.33 to 25.38 million tonnes. Increasing it to 5.3% requires up to 1.78 million tonnes of active removal a year at +3 °C and 2.90 ppm with the temperature response alone.

The [FLUXNET-CH₄ freshwater wetland comparison, section 3.1.2 and Figure 5](https://essd.copernicus.org/articles/13/3607/2021/) gives a multiplier of 2.57 per 10 °C and describes 51% of between-site variance. We read about 7.5 g of carbon per square metre per year at 0 °C from the [fitted line](https://essd.copernicus.org/articles/13/3607/2021/essd-13-3607-2021-f05-web.png). We multiply by 16.04/12.01 for methane mass and by 2.57 raised to the local annual air temperature in °C divided by ten. Halving and doubling the flux tests transfer uncertainty. The fit across different Earth sites includes differences in vegetation and hydrology. It cannot establish a warming response within a given wetland.

We also assign the high-salinity marsh rate of 1.12 g CH₄/m² per year from [Poffenbarger and colleagues, Table 2](https://repository.si.edu/bitstream/handle/10088/17519/serc_Poffenbarger_Needelman_Megonigal_2011_Wetlands_.pdf#page=7) to all selected margins adjoining South Pole–Aitken. Only about 2,100 km² qualify under this placement rule, lowering annual methane by about 0.07 million tonnes at +3 °C. Coastline and soil salinity below the grid scale could change that result.

**Soil uptake.** The terrestrial reference is 30 million tonnes per year on 130 million km² at 1.85 ppm, with alternatives of 11 and 49 million tonnes from the original ecological calculation. We use 10 °C as a reference and the [MeMo soil model's thermal multiplier](https://gmd.copernicus.org/articles/11/2009/2018/) of 1.95 per 10 °C, holding the multiplier at its endpoint values outside the 0–15 °C fit. The global uptake total has no single measured reference temperature. We also test normalization at 15 °C. The half-uptake tests use selected water thresholds because the soil water variable cannot be converted to MeMo's volumetric moisture with the available inputs. These choices are sensitivities. The comparison does not calibrate soil uptake on Terluna.

**Open water.** The [earlier methane product](../lake_methane/results/lake_methane.json) and [warm temperature summaries](warm_beds.json) supply three cases, all using the nutrient-poor thermal reference for the lake depths. They preserve the mixture of lake depths, the division between lakes that turn over and those that remain stratified, and the sea shelves and basins. Before normalizing the rounded parts to their reported totals, the maximum mismatch is below 0.03%. We allocate the original areas of Ingenii, Schrödinger and Drygalski to salt water. Any other regions represented by those columns remain fresh. The original totals represent 3.92 million km² of lakes, 8.43 million km² of fresh seas and 2.19 million km² of those southern basins. Each class's flux per unit area is applied to the climate grid's respective 4.08, 7.92 and 2.57 million km².

The [depth comparison](exposure.py) uses the mean temperature at each source depth, interpolating between the 15 water levels in cells deep enough to reach it. The deep sea component uses the bed at depths of at least 200 m. The deepest model lake cell, at 3,369 m, stands in for the 3,500 m class. Shallow shelves use temperatures at their depth in larger cells. Small warm coves could behave differently.

We scale each previous net flux by the ratio of thermal factors at the new and old temperatures. The factor is exp(−E/kT), with T in kelvin, k the Boltzmann constant and E the [cross-ecosystem estimate of 0.96 eV](https://www.nature.com/articles/nature13164). We average the new factors over area. The earlier methane tracer supplies the depth-dependent source and oxidation history. We have not simulated changes in deep renewal, sediment chemistry, gas production or oxidation. Keeping deeper water at baseline and warming only classes down to 100 m gives 0.173 instead of 0.176 million tonnes per year at +3 °C. With moderate nutrients and warming at all depths, the +3 °C estimate rises to 1.70 million tonnes per year. The separate high-production case raises the warmest nutrient-poor estimate to 1.09 million tonnes.

**Oxygen and salt.** The [dissolved oxygen calculation](../../../biosphere/ecology/lake.py) uses each cell's annual surface pressure, surface temperature in each interval, the [design oxygen fraction](../sea_oxygen/results/sea_oxygen.json) of 0.17458 and the archived annual mean surface salinity of approximately 35 in South Pole–Aitken. It uses zero salinity elsewhere. The pressure correction extends above the original fit's 1.1 atmospheres as in the lake model. Oxygen is calculated at equilibrium with local air. Liquid temperatures below 0 °C use the 0 °C solubility.

| Water | Surface now (°C) | Bed now (°C) | Surface saturation now (mg/L) | At +2 °C | At +3 °C |
|---|---:|---:|---:|---:|---:|
| Lakes | 16.45 | 5.58 | 8.92 | 8.56 | 8.39 |
| Fresh seas | 17.37 | 13.86 | 9.63 | 9.25 | 9.06 |
| South Pole–Aitken | 14.01 | 6.27 | 8.32 | 7.99 | 7.84 |
| South Pole–Aitken at zero salinity | 14.01 | 6.27 | 10.33 | 9.89 | 9.69 |

The [nutrient study](../sea_nutrients/README.md) estimated oxygen available above 2 mg/L between 250 and 900 m. Scaling that inventory with the new surface saturation minus 2 mg/L gives **34% more potential oxygen** in the southern sea at +3 °C than under the earlier warm conditions. That assumes the deep layer fills to the new saturation. A similar check using the mean of fresh seas for the main Near-side basin gives 25% more. Real deep oxygen depends on renewal and consumption. The archived coupled temperature and salinity records cannot establish either gas's response to deep oxygen. The high bed share and moderate nutrient cases test larger methane sources separately. Setting the saline sea's methane flux to zero removes only 0.0055 million tonnes per year at +3 °C. [Salinity effects measured in smaller waters](https://www.nature.com/articles/s41467-024-44715-3) do not justify assigning that benefit to a whole sea.

**Nitrous oxide.** We retain the natural soil rates of 0.038–0.050 g N/m² per year across land. We scale each cell's 12 successive ten-interval air temperature means from the assumed 15 °C reference using 2.99 per 10 °C from the [monthly relationship for natural vegetation in China](https://link.springer.com/article/10.1007/s11104-018-3856-6). We are extrapolating that relationship to another environment. About 49% of the baseline land area and time falls outside the 10–20 °C range used for the reported multiplier. Limiting the response to that range changes the total to 0.77–1.40 today and 0.95–1.69 at +3 °C. The [soil moisture literature](https://pmc.ncbi.nlm.nih.gov/articles/PMC3682742/) motivates testing wet and dry extremes separately.

The earlier nitrogen account counted seas at ocean rates and omitted a separate lake flux. Fresh water here uses the [natural-lake estimate of 0.8 ± 0.5 mmol N/m² per year](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2019GB006261) and the [in-situ freshwater emissions multiplier of 2.2 per 10 °C](https://agupubs.onlinelibrary.wiley.com/doi/10.1029/2022GB007339). We multiply by 0.014007 to convert mmol to grams of nitrogen and apply the temperature factor to the local surface water relative to 15 °C. Both transfer to large fresh seas and the reference temperature are assumptions. We include a zero net freshwater case. For the saline sea we keep 0.007–0.012 g N/m² per year and test twice that rate. [Marine N₂O yields depend on dissolved oxygen](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1029/2018GB005887). A surface saturation change alone supplies no reliable yield correction.

## Reproduction

The [budget calculation](budget.py) reads the archived [land and water results](gas_exposures.json) and verifies the hashes of their producers and inputs. From the root of the climate worktree, the following commands rebuild the budget and the [interactive comparison](../../../visualization/climate-emissions/build_emissions.py), then run the two sets of tests.

```sh
python3 -m research.studies.climate_emissions.budget
python3 visualization/climate-emissions/build_emissions.py
python3 -m pytest -q research/studies/climate_emissions/test_emissions.py visualization/climate-emissions/test_emissions_page.py
```

Open `research/runs/climate_emissions/comparison.html`. It works offline. Each control selects a previously computed case. The page gives both the annual removal at a ceiling and the concentration reached without removal.

To recover [the earlier bed temperatures](warm_beds.json), run `python3 -m research.studies.climate_emissions.warm_water` with the archived lake and sea runs available under `research/runs/`. The [reader](warm_water.py) verifies the two indices and the 68 temperature summaries it uses. The [published wetland figure](https://essd.copernicus.org/articles/13/3607/2021/essd-13-3607-2021-f05-web.png) used for the visual estimate has SHA-256 `f23730bd1874157a468a96646361e9ed743e1de1b2e53272790ffb2eb6f491d9`. The external sources support the individual comparisons above. Their applicability to Terluna remains an assumption.

### Climate records

The [input manifest](climate_inputs.json) identifies the source files, map, grid and reduced arrays for each year. The [extractor](extract.py) follows the unmodified case in the [initial year](../initial_cover/cover_inputs.json) and [nine subsequent years](../initial_cover/paired_sources.json). Archive years 80–89 correspond to coupled years 20–29. It checks both atmosphere and ocean continuity and recovers the recorded global mean surface temperature within 0.000001 °C each year.

Each year contains 120 intervals of 71.5 hours. The atmosphere records provide surface temperature (139), soil water (140), near-surface air temperature (167), the land mask (172), soil temperature (183) and ice cover (210). The annual reduction supplies surface pressure. Water record 9, counting from zero, averages the upper four metres over each interval. Records 13–27 sample the 15 levels at the end of the interval. The grid reader removes the two extra polar rows and reverses the latitude order of the ocean grid before finding the deepest wet level in each column. The signed water body identifier follows the map convention in `world-crafting-lab` revision `456f8db`, `lab/worldlab/seas.py`. Basin 143 is the saline South Pole–Aitken Sea.

To reproduce the climate reduction on GEEKOM, use a fresh directory under `/media/projectspace/world-crafting-research/agents/` containing the same relative paths for the study, its parent products, the shared constants and the ecological lake model. The two parent run directories must be siblings of that directory. Run one worker from the directory root.

```sh
py=/media/projectspace/world-crafting-research/venv/bin/python3
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
nice -n 10 "$py" -B -m research.studies.climate_emissions.extract .. fields
cmp fields/climate_inputs.json research/studies/climate_emissions/climate_inputs.json
nice -n 10 "$py" -B -m research.studies.climate_emissions.exposure fields coastal.json
cmp coastal.json research/studies/climate_emissions/gas_exposures.json
```

The GEEKOM job is `terluna_emissions_20261216_Y7mo6k0F`. The local evidence archive is `/media/projectspace/terluna-research/emissions-20261216-Y7mo6k0F`. Its `fields/` directory holds the ten reduced years. The two GEEKOM evaluations of the final calculation produced identical bytes. Use `coastal.json` for this study. The earlier `exposure.json` predates the salinity and soil moisture alternatives.

### Verification on 16 December 2026

`make check CHECK_ARGS='--include research/studies/greenhouse_gases/test_greenhouse.py research/studies/domain_synthesis/test_ledgers.py research/studies/initial_cover/test_persistence.py'` found no layer violations in 2,126 files. All 37 tests passed across the emissions, earlier gas accounts, radiation and climate history studies. Both separate comparison page tests passed. The full repository suite was outside this study.

The archived temperatures reproduced from the two warm water indices and all 68 summaries. All 23 local links in this study resolved. A Chromium check compared the three displayed methane quantities and the relative bar lengths against 207 combinations of climate, source, uptake and ceiling. It checked the nitrous oxide totals in all 24 combinations. The desktop and phone views were also inspected. These checks cover the calculation and display. Empirical evidence for soil uptake, wetland area and deep oxygen on Terluna remains unavailable.
