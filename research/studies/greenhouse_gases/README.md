# How much warmth would the planned methane and nitrous oxide add?

16 December 2026 · [Numerical comparison](greenhouse_gases.json) · [How to rebuild the interactive comparison](#reproduction)

**The planned gases could get Terluna much of the way to a world 2–3 °C warmer than year 29.** The distinction is where we start counting. Year 29 averaged **11.37 °C** and the world still absorbed **3.96 W/m²** more than it radiated. If heat loss continues to rise at the rate seen over years 10–29, that imbalance alone corresponds to another **1.42 °C**. The planned gases add **1.32–1.45 °C** under the same assumption. Together those terms give **2.75–2.88 °C** above year 29, or roughly **14.1–14.2 °C** globally. The ocean was still taking up heat. Extrapolating that rate gives a sensitivity test, with no date or guarantee that the climate will settle there.

A goal of 2–3 °C **above the eventual temperature of the same world without these gases** would require 5.56–8.34 W/m² at that rate. The gases give an estimated 3.67–4.04 W/m². Letting methane reach 2.90 parts per million (ppm) adds only another **0.14–0.15 °C** compared with the design. The stronger argument for testing that ceiling is the work it could save in removing methane from the air.

## What the circulating ocean run already includes

We use the [uninterrupted climate](../initial_cover/persistence.md) with the original ice left in place. The coupled atmosphere and ocean ran under fixed full light through the shield, with 1,236.12 W/m² incident perpendicular to the beam, 400 ppm of carbon dioxide, a reference dry pressure of 121,590 Pa and bare land reflectance of 0.20. The shortwave gas correction accounts for carbon dioxide and oxygen. The longwave correction was calibrated against a column with water vapour and carbon dioxide. The radiation setup omits the added methane and nitrous oxide absorption tested here. Imposed infrared illumination was zero day and night.

This matters because an [older climate experiment](../gases_glow_dimming/README.md) represented the gas pair with 755 ppm of carbon dioxide and added 1.69% dimming to compensate. Applying this study's warming to that experiment would count the gases twice. We change neither the light nor the atmosphere in the coupled run. We make no inference about the persistence of seasonal snow or lake ice from these global calculations.

The [13 October design](../../decisions.md) specifies about 1.9 ppm methane and 0.10 ppm nitrous oxide in dry air. We preserve its two numerical conventions, 1.8663 ppm methane in the [radiation model](../../../atmosphere/radiative_convective/reduced_gases.py) and 1.87 ppm in the [emissions accounts](../domain_synthesis/README.md). All higher ceilings here are alternatives.

## What the radiation calculation measures

At each temperature we hold the profile fixed and subtract the infrared flux escaping with the pair from that escaping without it. We use the same background water vapour and carbon dioxide in each subtraction. At 11.37 °C methane alone retains 4.22 W/m² and nitrous oxide alone 2.89 W/m². They absorb some of the same radiation. Adding those two answers would overstate the joint effect by 1.13 W/m².

The first three flux columns give the clear-sky budget without the pair. The change in net loss is relative to the 11.37 °C column. The last two columns give the reduction in outgoing infrared at each temperature, with 0.10 ppm nitrous oxide in both cases. All fluxes are in W/m² at the top of the atmosphere.

| Surface temperature | Absorbed sunlight | Outgoing infrared | Change in net loss | Pair at 1.87 ppm methane | Pair at 2.90 ppm methane |
|---|---:|---:|---:|---:|---:|
| 11.37 °C | 229.165 | 219.598 | 0 | 5.987 | 6.606 |
| 13.37 °C | 229.596 | 222.599 | 2.569 | 5.980 | 6.605 |
| 14.37 °C | 229.816 | 224.094 | 3.845 | 5.972 | 6.601 |

The planned pair retains almost the same amount across all three temperatures. Even at +3 °C, the clear column gains 2.13 W/m² more than the starting column without either gas. Its background net loss increases by only 1.28 W/m² per degree. That calculation omits changes in cloud cover, circulation and surface properties. It also omits solar absorption by the two trace gases, changes in their chemistry and any thermal adjustment to their presence.

The [infrared calculations](gas_columns.json) reuse the 91-layer atmospheric model, its moist temperature profile, Manabe–Wetherald relative humidity, 200 K stratosphere and HITRAN line data over 1–3,000 cm⁻¹ at 0.01 cm⁻¹ spacing. The [solar calculations](sunlight.json) retain that model's uniform 0.13 surface reflectance for comparison with earlier columns. We scale the incident mean from 309.0954 W/m² to one quarter of the coupled run's irradiance, a factor of 0.9997885. The uniform reflectance and prescribed atmospheric structure make these idealized comparisons.

### Does the vertical structure change the answer?

We repeated the infrared calculation on the [mean year 29 atmosphere](annual.json). Its mean surface pressure was 117,490 Pa. The lowest air level was at 283.30 K, the surface at 284.52 K and the highest air level at 134.35 K. We kept the surface temperature separate. The mean profile carried 67.28 kg/m² of water vapour, close to the coupled model's 67.26 kg/m² and below the prescribed column's 85.68 kg/m².

We averaged the 15 model levels by area, weighting specific humidity by surface pressure as well. The model saves humidity at the start of each interval. The annual reduction uses the means of 118 adjacent pairs of those records. We split each half-layer in two in log pressure, extending the top centre isothermally to 1 Pa in six steps, for 64 layers at constant gravity. In one calculation humidity followed a local power of pressure with exponent limited to 0–8. In the other it was uniform within each original layer. Both preserved the layer mean.

The pair retained **6.58 and 6.48 W/m²** respectively. The difference from the idealized column matters more than the difference between these two ways of filling each layer. Without either gas, the two reconstructions radiated 212.88 and 210.83 W/m², compared with the coupled model's global mean clear-sky flux of 226.57 W/m². Radiation from a mean profile can differ from the mean radiation over different places and times. The radiation schemes also differ. We therefore use these profiles to test sensitivity to vertical structure and compare gases within each calculation. We cannot attribute the absolute flux discrepancy to the gases.

## Why the estimate in degrees changed

The [earlier calculation](../heat_levers/README.md) gave 5.83 W/m² of clear-sky retention at 295 K. Repeating it at the cooler temperature makes the gas effect slightly stronger. The largest uncertainty comes when converting retained energy to temperature.

First, the earlier study compared Earth's effective forcing with its own clear-sky Earth calculation. Applying the same average of the methane and nitrous oxide factors (0.5757 and 0.6512) gives 0.6135 times the joint infrared effect. That is an assumption about how clouds and other adjustments affect the result on Terluna. Then we divide that flux by the increase in net heat loss per degree. The earlier study assumed 1.0032–1.6104 W/m² per degree. The recent coupled run gives a steeper slope.

| Comparison at the year 29 temperature | Clear infrared retained (W/m²) | After Earth scaling (W/m²) | Earlier response (°C) | Recent rate (°C) |
|---|---:|---:|---:|---:|
| Design pair, idealized profile | 5.99 | 3.67 | 2.28–3.66 | 1.32 |
| Design pair, year 29 graded humidity | 6.58 | 4.04 | 2.51–4.02 | 1.45 |
| Design pair, year 29 uniform within layers | 6.48 | 3.98 | 2.47–3.97 | 1.43 |
| Methane increase alone, 1.87 to 2.90 ppm, idealized | 0.62 | 0.38 | 0.24–0.38 | 0.14 |
| Methane increase alone, 1.87 to 3.40 ppm, idealized | 0.86 | 0.53 | 0.33–0.53 | 0.19 |

The last two rows keep nitrous oxide at 0.10 ppm and use the same joint scaling so that differences add up. The [numerical comparison](greenhouse_gases.json) also gives the increments using the methane factor alone. Each range compares specified assumptions and carries no probability.

We joined [years 1–20](../mediterranean/coupled_seasons.json) to [years 20–29](../initial_cover/paired_sources.json) after matching the shared year's atmospheric, ocean and salt records. We counted year 20 once. Over years 10–29, global annual net heat gain fell by **2.78 W/m² per degree** of surface warming in a linear fit spanning 1.40 °C (R² = 0.950). The slope was 2.77 over years 1–20, 2.84 over 1–29, 2.86 over 6–29, 2.91 over 15–29 and 3.27 over 20–29. That last window spanned only 0.45 °C. The alternative cloud treatment gave 3.07 over years 1–20.

The world absorbed 220.38 W/m² and radiated 216.42 W/m² in year 29. Dividing the residual by 2.78 gives the illustrative 1.42 °C of remaining warming. The fit includes evolving oceans, clouds and weather under fixed illumination. It cannot tell us how those processes would respond to adding the gases. A paired climate experiment with matched restarts and a gas treatment checked against the infrared calculations would test that response.

## What a higher methane ceiling would save

The [aggregate source estimates](../domain_synthesis/results/ledgers.json) assume eight billion residents. A 90% cut leaves 6.30–8.46 million tonnes of methane entering the air each year. Under the central assumption, soils take up 2.92 million tonnes per year for every ppm in the air. At 1.87 ppm they remove 5.46 million tonnes a year. The published source account gives 0.85–3.01 million tonnes of active removal per year. Recomputing with its rounded 1.87 ppm and the tabulated uptake rate gives 0.84–3.00 million tonnes. At 2.90 ppm the soils can remove 8.47 million tonnes. That just covers the upper estimate. Raising the ceiling to 3.40 ppm would save no more work in this case. At the low end of the emissions range methane would reach only 2.16 ppm, worth about 0.04 °C beyond the design at the recent rate.

The two right-hand columns give **million tonnes of methane removed from the air per year** at steady state. They exclude the work of preventing emissions. The water scenarios replace the aggregate emissions estimate with the [lake and sea study](../lake_methane/README.md) and keep 90% cuts elsewhere. That study assumed 301 K and fresh seas. The [follow-up emissions study](../climate_emissions/README.md) recalculates methane and nitrous oxide for the cooler climate, distinguishes saline South Pole–Aitken from the fresh seas and tests additional warming of 2 °C and 3 °C. Use its removal estimates for those cases. The tables here retain the earlier source assumptions for comparison.

| Source and soil assumptions | Eventual ppm without active removal | Removal at 1.87 ppm ceiling | Removal at 2.90 ppm ceiling |
|---|---:|---:|---:|
| Aggregate, 90% cuts | 2.16–2.90 | 0.84–3.00 | 0 |
| Nutrient-poor waters, central estimate | 1.01–1.75 | 0 | 0 |
| Nutrient-poor, high methane share at the bed | 2.04–2.78 | 0.49–2.65 | 0 |
| Nutrient-poor, alternative deep mixing | 1.39–2.13 | 0–0.77 | 0 |
| Moderate nutrients | 3.49–4.23 | 4.72–6.88 | 1.71–3.87 |
| Aggregate, 90% cuts, weak soil uptake | 5.89–7.91 | 4.30–6.46 | 3.20–5.36 |
| Aggregate, only 50% cuts | 10.79–14.49 | 26.04–36.84 | 23.03–33.83 |

**A ceiling does not fill the atmosphere.** With 90% aggregate cuts, starting from 1.87 ppm and ending active removal gives only **1.91–2.03 ppm after 100 years**. The atmosphere holds 1,760 million tonnes per ppm. With a constant annual source S, uptake per ppm k and atmospheric concentration C, the annual change in C is (S − kC) / 1,760 in these units. The time constant is 603 years. Closing 90% of the gap to S/k takes about 1,388 years. If S/k lies below the ceiling, the air tends to that lower concentration. Otherwise active removal must eventually take up S minus k times the ceiling each year.

The 2.90 ppm case still requires preventing 86.6–90.0% of the original aggregate emissions to dispense with active removal at the central uptake rate. At the weak soil rate of 1.07 million tonnes per year per ppm, even a 90% cut leaves substantial work. Nitrous oxide also needs separate management. With a 95% source cut, the earlier accounts still give 0.0547–0.084 million tonnes of nitrogen per year as nitrous oxide, enough to reach 0.10 ppm from zero in 3,650–5,610 years under their assumptions.

## Reproduction

The [comparison script](summarize.py) verifies the parent records, producer files and both spectral manifests. It reconstructs the two temperature conversions, fits over several periods of the coupled history and the source and removal estimates from saved records. From the climate worktree root, the following commands rebuild the comparison and the self-contained interactive page without the original model output.

```sh
python3 -m research.studies.greenhouse_gases.summarize
python3 visualization/greenhouse-gases/build_comparison.py
python3 -m pytest -q research/studies/greenhouse_gases visualization/greenhouse-gases
```

Open `research/runs/greenhouse_gases/comparison.html`. The [builder](../../../visualization/greenhouse-gases/build_comparison.py) embeds the numerical product and the hashes of the product, template and builder. Its two panels separate a concentration actually reached from an upper limit enforced by removal.

### Radiation inputs and controls

The [year 29 record](annual.json) gives the executable, namelist, reduction and raw weather hashes. File year 89 follows 60 years before ocean coupling. The SHA-256 hashes begin with `33f6ece3` for the radiation namelist and `2552a2e0` for the longwave correction. To check the gas treatment we traced those inputs through world-crafting-lab at `456f8db`, patches 08, 09 and 27 under `models/exoplasim/patches`, `lab/validation/correction_form_runs.json`, `lab/validation/lunar_longwave_layout.json` and the Terluna [correlated-k model](../../../atmosphere/radiative_convective/ck.py). Search terms included `CO2`, `NGASBANDS`, `CH4`, `methane`, `N2O`, `nitrous oxide`, `lwcorr.dat`, `IRTOPDAY` and `IRTOPNIGHT`. The vertical reconstruction follows the pressure subdivision and humidity treatment in the lab's `agents/clear_sky_infrared/scripts/refmodel.py`. The year file's humidity convention is in [interval_means](../../../climate/gcm/year_files.py).

For a new spectral calculation, stage the source tree and the original 62 checked [spectral inputs](../../../atmosphere/radiative_convective/README.md) in a fresh GEEKOM job directory. Use the saved natural climate run below. Each command creates a new output directory. The runs used six workers in sequence, with a single thread per numerical library.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1
lab=/media/projectspace/world-crafting-research
python="$lab/venv/bin/python3"
parent="$lab/agents/terluna_persistence_20261216_FYbdzQBn"
nice -n 10 "$python" -Bu -m research.studies.greenhouse_gases.columns ladder
nice -n 10 "$python" -Bu -m research.studies.greenhouse_gases.annual "$parent" measured
nice -n 10 "$python" -Bu -m research.studies.greenhouse_gases.sunlight "$parent" replay
```

Compare `ladder/columns.json`, `measured/annual.json` and `replay/sunlight.json` to `gas_columns.json`, `annual.json` and `sunlight.json` here, allowing for elapsed time and numerical roundoff. The 290 K infrared control matched the archived top and tropopause fluxes to within 3 × 10⁻¹³ W/m². The first solar comparison found two 290 K reference rows with different humidities. The corrected comparison matches humidity, carbon dioxide, upper temperature and reflectance. All four repeated solar budgets were identical apart from timing, and absorbed solar flux at 290 K agreed with the corresponding archived value to within 3 × 10⁻¹⁴ W/m².

The GEEKOM jobs took about nine minutes including both solar passes. The job directory is `terluna_gases_20261216_STBnWl3x` under the lab's `agents/`. The project drive holds the logs, scripts, outputs and a verified 23-file SHA-256 manifest at `/media/projectspace/terluna-research/greenhouse-gases-20261216-STBnWl3x`, including the original ambiguous solar comparison.

### Verification

On 16 December 2026, `make check CHECK_ARGS='--include research/studies/initial_cover/test_persistence.py research/studies/domain_synthesis/test_ledgers.py'` found no layer violations in 2,119 files. All 28 selected tests passed, including the eight gas study tests. The two page tests passed separately. In Chromium we checked numerical labels and plotted positions for 25 radiation comparisons, checked 40 methane budgets against the product and checked page width at 1,110, 390 and 360 pixels. We inspected the desktop and 390-pixel views. These checks cover the saved calculations and their presentation. The climate response to the gases remains untested in a coupled run.
