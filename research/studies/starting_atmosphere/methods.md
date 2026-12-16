# Starting atmospheres, assumptions and reproduction

[Findings](README.md) · [Numerical products](starting.json) · [Checks](test_starting.py)

## Two temperature references

We use the [year 29 atmosphere and radiation calculation](../greenhouse_gases/README.md), the [cooler emissions estimates](../climate_emissions/README.md) and the [carbon balance](../carbon_return/methods.md). The coupled run has a circulating ocean, a saline South Pole–Aitken Sea and fresh water elsewhere. Its radiation included CO₂ and omitted the additional absorption by the two trace gases. The planned atmosphere contains 400 ppm CO₂, 1.87 ppm methane and 0.10 ppm N₂O in dry air. The baseline pressure is 121,590 Pa. All increments here compare gases at a common stage of ocean adjustment.

Let F(m,n) be the reduction of outgoing infrared in a prescribed column when adding methane and N₂O at m and n ppm. The increase over the coupled reference is

    T = [0.613456 × F(m,n) + G(c)] / 2.779981 .

G(c) is the change from 400 ppm CO₂, interpolated in the logarithm of concentration from the older 290 K calculation. The factor 0.613456 is the mean of the earlier Earth adjustments. The denominator is the increase in global heat loss in W/m² per degree fitted over coupled years 10–29. To count from the planned atmosphere we subtract 1.32182°C, the result of this equation for its mixture. There is no additional allowance for the ocean’s residual heat uptake. The positive heat loss is imposed, so these calculations cannot establish physical stability.

For a given composition the difference between the two temperature readings is exactly that subtraction. Designing a starting atmosphere also requires a choice about biological rates. The coupled comparison uses T to look up the rates for the original weather and offsets of +2°C and +3°C. The planned-air comparison continues the earlier carbon study, counting biological changes from the planned mixture. Interpolating from a common weather record under those two conventions introduces a small difference in methane equilibrium. At 400 ppm CO₂ and 0.10 ppm N₂O it gives 22.56 or 22.11 ppm. The main uncapped comparison uses the former, since the archived climate omitted both gases. The planned-air midpoint also has a sensitivity test using T for biological rates.

[The spectral extension](spectrum.py) keeps the [parent infrared table](../carbon_return/radiation.json) and adds 80 pairs of gas concentrations, reaching 115 ppm N₂O at the same ten methane levels. [The new data](extended.json) include two repeated nodes and twelve withheld pairs. The largest interpolation discrepancy on those twelve was 0.0241 W/m² or less. We reject values outside the table. The no-loss runs reach tens of ppm of N₂O. Those are conditional calculations of infrared absorption and accumulated mass.

[Four additional profiles](warm.py) check six +2.5°C mixtures at the actual candidate CO₂ values and a surface 2.5 K above year 29. We replace only the trace gas term with the [direct result](warm.json), keeping the earlier CO₂ response and heat loss. The six estimates range from +2.477 to +2.585°C. The profiles test overlap with CO₂ and temperature dependence of the infrared treatment. They leave the clouds, solar response to trace gases and circulation unresolved.

## Solving the gas balance

[The solver](balance.py) averages the lower and higher food cases for eight billion people, uses nutrient-poor waters and halves soil methane uptake where moisture is below 5 or at least 450 mm in the 500 mm soil store. It interpolates emissions, soil uptake and lake sediment burial at fixed geography and rainfall. Outside 0–3°C it uses the nearest end value for these rates. The weathering response remains exponential. The records count the time spent beyond the emissions range.

At a specified temperature and CO₂ level, S is the methane source in million tonnes per Earth year and k is annual uptake per ppm. Mature wild sources follow the [leaf response](../atmospheric_co2/README.md) relative to 400 ppm. The proposed food system stays fixed. In the linear case m = S/k. The [uncapped comparison](methane.py) solves for zero excess emissions while temperature varies with methane, then follows the air for 100,000 Earth years. It tests whether the concentration approaches that solution from the central prepared atmosphere. A second central path starts at 1.87 ppm.

The alternative uptake curve is k × m × (K + 1.85)/(K + m). It agrees with the earlier soil estimate at 1.85 ppm. Its maximum rate is k × (K + 1.85), so at a fixed temperature K must exceed S/k − 1.85 for a finite balance. [Dunfield and Knowles (1995), abstract](https://pmc.ncbi.nlm.nih.gov/articles/PMC1388563/) report half-saturation at 50–200 ppm in a soil slurry. We use the endpoints as sensitivities to curvature and add 20 ppm to test failure near the critical value. A slurry does not determine the response of intact, diverse soils to high atmospheric methane. A 90% cut on land in an alternative removes that share of wetland and food sources, leaving water uncut.

For a target temperature, we first calculate methane at equilibrium and then solve for N₂O by bracketing the joint radiation response. We also solve for CO₂ while retaining 0.10 ppm N₂O. The nine reference CO₂ pressures span 43–60 Pa, including the design value. A solution outside the interval is retained as a separate comparison. The leaf response is held at its 80 Pa value above the last point of the leaf calculation.

The atmospheric inventories are 1,755.1 million tonnes of methane and 3,070 million tonnes of nitrogen in N₂O per ppm, from the parent studies. The shield suppresses the dominant atmospheric destruction route for N₂O. We allow no additional net sink in the central case. The emission terms already represent net fluxes. [Schlesinger (2013), pp. 2929–2931](https://doi.org/10.1111/gcb.12239) estimated a small global soil sink on Earth. This does not constrain net exchange under sustained elevated N₂O on Terluna.

The [runs](run.py) integrate methane with an exponential update at the current source and uptake coefficient. For the saturating curve we evaluate the coefficient at the start of each step. N₂O rises with emissions left after offsets. A separate test asks what additional sink proportional to the atmospheric inventory would maintain the starting concentration. Its required lifetime equals inventory divided by residual source. For the +2.5°C midpoint above planned air, this is about 8,017 years at full emissions or 160,334 years after 95% prevention. Raising or lowering both starting gases by 20% under the first assumed sink brings temperature back within 0.001°C of the midpoint by year 100,000. The longer lifetime leaves +2.42 to +2.57°C. An available sink with that response has yet to be established.

## Comparing the work

The search first excludes deliberate methane removal and prevention in the main comparisons. It then minimizes the constant fraction of all N₂O sources offset to stay in the chosen 2–3°C band through year 100,000. Bisection retains the feasible endpoint within one part per million of the fraction. The search uses 10-year steps for twelve starting mixtures, 20 years for the wider pressure scan and five years for the refinement tests. The [nitrogen comparison](intervention.py) also evaluates a 90% offset. Mean nitrogen handled, carbon supply and initial stocks are reported separately. There is no common conversion from mass to cost or power.

For a fixed start, consider any offset between zero and the full instantaneous N₂O source. The N₂O stock cannot decrease. Methane starts at equilibrium and its equilibrium concentration increases with temperature in the band. Since both gases increase infrared absorption, neither methane nor temperature falls below the starting value in these cases. The annual N₂O source is at least its initial value R. Holding methane at the starting value gives an upper limit n* on N₂O at +3°C. With B million tonnes of nitrogen per ppm and initial nitrous oxide n₀, the mean mass any such schedule must handle is at least

    R − B × (n* − n₀) / 100,000 .

We bound the attainable minimum from above by offsetting everything first, then stopping for the longest whole-year interval that fits, with a year in reserve. We verify that last interval at one-year steps. The [bounds](intervention.json) hold for each prepared atmosphere separately. A temperature policy that ends at the limit would need to change immediately afterward. No permanent sink or financing of the intervention is implied.

## Carbon and other stocks

[The inventory calculation](inventory.py) uses the earlier carbon model with the revised flow, temperature, burial and groundwater estimates. Each comparison starts after a millennium of establishment at the chosen CO₂ and thermal conditions. We set the initial methane inventory explicitly and account for the carbon it contains separately from the subsequent supply. Land and sky stocks, organic burial and land carbon entering groundwater follow the leaf multiplier. The weathering law also responds to CO₂ and temperature. We retain the earlier fixed dissolution constants, single fresh sea in the carbon chemistry, exchange rates, soil ageing and replenishment of water. The final 1,000 years beyond world age 100,000 continue the preceding groundwater uptake rate. The change at age 10,000 reflects the older schedule for filling the crust.

The short all-gases-free controls end at 43 Pa CO₂. Long runs maintain the selected CO₂ level. Atmospheric methane stock changes count once in the carbon budget. The main runs omit dredging and carbonate processing. At the +2.5°C midpoint above planned air the required mean supply is 79.86 million tonnes of carbon per year. The previous dredging and kiln assumptions lower this to 66.83 million, and doubling lake decomposition alone gives 70.10 million. Together they give 57.07 million. The alternative cool-region burial fit raises the requirement without recovery to 133.78 million. These cases hold the methane and N₂O sources fixed at a given temperature, so they cannot establish how intensified recycling would affect the gases.

The oxygen account for the +2.32°C start adds about 2.28% of the initial oxygen inventory in 100,000 years if supplied carbon arrives as CO₂ and the assumed oxidation and burial apply. Pressure and atmospheric composition outside the three gases stay fixed in the radiation and emissions calculations. Nutrient exhaustion, changes in population and ecosystems, losses to space, water and rock supply, and the reactions used to recover carbon or remove N₂O could change these balances. The exercise tests the consequences of persistent rates over a long horizon.

## Reproduction and checks

The [carbon study](../carbon_return/methods.md#reproduction) identifies the parent studies and [spectroscopy inputs](../greenhouse_gases/README.md#reproduction). On GEEKOM, use a fresh folder containing the same repository paths and verified external data. The versions and hashes of the inherited products, the new code and the numerical results follow the links in the JSON files. The scripts require assertions enabled. Run from that folder with a new output directory.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD"
py=/media/projectspace/world-crafting-research/venv/bin/python3
mkdir reproduce
cd reproduce
src=../research/studies/starting_atmosphere
for pair in spectrum:extended warm:warm run:starting intervention:intervention methane:methane
do
    module=${pair%:*}
    file=${pair#*:}.json
    nice -n 10 "$py" -B -m research.studies.starting_atmosphere."$module"
    cmp "$file" "$src/$file"
done
```

The producers read their checked parents from the repository. Compare each regenerated result before proceeding. The calculations ran in `/media/projectspace/world-crafting-research/agents/terluna_bootstrap_20261216_GqVjzUFP`, using four workers for the spectra and one for the remaining calculations. All five outputs repeated byte for byte. The local archive is `/media/projectspace/terluna-research/starting-atmosphere-20261216-GqVjzUFP`.

Halving the step in the four refined comparisons changed temperatures at the saved dates by less than 0.00004°C, the time to +3°C by less than 0.23 years, and the mean carbon requirement by less than 0.0006 million tonnes a year. The minimum constant offset changed by less than 0.0001 percentage points. The carbon and ion accounts closed to better than one part in ten billion. The 10,000-year comparison from the October mixture reproduced the earlier temperature series within 0.00011°C despite assuming mature gas sources immediately. Numerical agreement cannot resolve the biological or climate uncertainties.

From the climate repository, build the [interactive comparison](../../../visualization/starting-atmosphere/build_view.py) and check its data with

```sh
python3 visualization/starting-atmosphere/build_view.py
python3 -m pytest -q research/studies/starting_atmosphere visualization/starting-atmosphere
```

Open `research/runs/starting_atmosphere/comparison.html` in a browser. The offline page defaults to soil-balanced methane with 400 ppm CO₂ and 0.10 ppm N₂O. The baseline selector changes the target reference, the starting composition and the emissions temperature convention. The page also shows both temperature readings for the selected air. Chromium checks compared all 200 displayed rows and plotted trajectories at two widths, two time spans and both baselines. The phone and desktop pages were inspected. Generated pages stay outside Git.

The project check `make check CHECK_ARGS='--include research/studies/carbon_return/test_return.py research/studies/carbon_cycle/test_run.py research/studies/climate_emissions/test_emissions.py research/studies/greenhouse_gases/test_greenhouse.py visualization/starting-atmosphere/test_start_page.py'` passed 54 tests in five studies. The layer check found no violations in 2,144 files. Two separate viewer tests passed and all 30 local links in the findings and methods resolved. These checks cover the affected studies and their display.
