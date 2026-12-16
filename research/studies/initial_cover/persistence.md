# How long did established ice delay the thaw of Lake Rozhdestvenskiy?

16 December 2026 · [Starting conditions](README.md) · [Study plan](persistence_plan.md) · [Annual results](persistence.json) · [How to rebuild the interactive comparison](#repeat-the-calculation)

**The lake with established ice kept one patch through year 27. It cleared early in year 28, about 2.8 model years after the lake that had to rebuild its ice.** In year 29 both lakes still froze at times. Their peak basin averages were almost identical at 2.10 and 2.11 cm, and both ended the year ice-free. Snow still accumulated on shore.

The two lakes shared the same external conditions. Over the ten years, the lake that started with ice had a surface 0.34 °C colder on average. The air over the lake and adjoining land was 0.02 °C warmer. The runs give no evidence of sustained regional air cooling. This freshwater basin lost its year-round ice while the coupled climate was still warming, with no additional heating imposed.

## One pocket outlasted the rest

Under the [staged plan](persistence_plan.md), we followed the two cases that began year 20 with the natural 2.20 mm of snow water equivalent on shore. In the **icy start** the lake retained its ice and dusting of snow. In the **open start** we removed that cover once, exposing the same water at freezing. The [original intervention](README.md#how-the-comparison-works) changed frozen mass and energy. From then on the same model physics and external light governed both lakes.

The difference in lake mean ice thickness at year end fell from 1.032 m in year 20 to 0.145 m in year 23. That closed **86% in three years**. The icy start lost 83.2 cm of basin mean thickness, while the open start gained 5.5 cm. By year 23 the open start had more cells with continuous ice, yet the icy start still held nearly three times as much ice in total. One of the eleven cells accounted for all the remaining ice in that lake at year end.

In the table, paired counts give the icy start first. The thickness gap is the difference in annual means, including open water. A cell counts as persistent if ice remained at every observation. Each year has 120 intervals of 71.5 hours. A clear interval requires the whole lake to be ice-free throughout.

| Year | Icy start at end (cm) | Open start at end (cm) | Annual mean gap (cm) | Persistent cells | Clear intervals |
|---|---:|---:|---:|---:|---:|
| 20 | 105.30 | 2.09 | +115.77 | 5 / 0 | 0 / 2 |
| 21 | 82.94 | 7.81 | +85.05 | 5 / 0 | 0 / 1 |
| 22 | 51.05 | 21.17 | +48.41 | 4 / 3 | 0 / 0 |
| 23 | 22.12 | 7.61 | +17.95 | 1 / 2 | 0 / 0 |
| 24 | 15.53 | 2.39 | +12.49 | 1 / 1 | 0 / 0 |
| 25 | 10.35 | 0 | +13.13 | 1 / 0 | 0 / 28 |
| 26 | 7.02 | 0 | +9.50 | 1 / 0 | 0 / 88 |
| 27 | 1.47 | 0 | +5.38 | 1 / 0 | 0 / 98 |
| 28 | 0.02 | 0 | +0.06 | 0 / 0 | 76 / 99 |
| 29 | 0 | 0 | −0.05 | 0 / 0 | 87 / 77 |

The open start rebuilt ice that persisted in parts of the lake through years 22–24. Its first completely clear observation after that stretch came about 79 Earth days into year 25. In the icy start, a 7 mm remnant was still present 288.5 hours into year 28. The [next ice observation](verify_thaw.py), at 304.5 hours, showed open water throughout. The two clearings were about **1,006 Earth days apart**, or 2.8 model years. This difference applies to the two histories here. The model can miss shorter openings between observations.

### How the thickest ice melted

In the icy start, the thickest cell, number 4, held 3.75 m at the start of year 20, 2.43 m at the end of year 23 and just 15 cm at the end of year 27. Averaged over years 24–27, **water supplied 5.92 W/m² from below** in that cell. Its upper surface lost a net 0.18 W/m², snow melt consumed 0.16 W/m² and surface heat storage changed by less than 0.01 W/m². The remaining 5.58 W/m² went into net ice melt, accounting for the loss of 2.29 m over four years.

Atmospheric conditions still mattered. In year 23 the same pocket received 2.39 W/m² through the surface as well as 3.72 W/m² from the water. Warming at the upper boundary helped the melt that year. The subsequent losses show how the pocket could keep thinning even while the surface was losing heat. The calculation measures what crossed each boundary. It cannot distinguish heat carried in by currents from local mixing below the ice or identify how much energy winds brought to the region.

## Did extra reflection keep the region cool?

The [first year](README.md#how-far-did-the-cooling-extend) compared several starting conditions. Relative to the bare start, the region with natural ice and snow lost an extra **0.85 W/m²** to space. With ice and an imposed 50 mm of shore snow water equivalent the extra loss was **1.03 W/m²**. Both comparisons also changed shore snow. With shore snow held fixed, the extra loss in year 20 was **0.93 W/m²**.

The first four measurements in each row compare the two runs. Positive cooling means the icy start was colder. Positive radiation differences mean more energy left the top of the atmosphere above the lake and shore in the icy start. The last three columns give the heat budget of the lake alone in the icy start. All energy fluxes are in W/m². Surface loss includes radiation and turbulent exchange. A negative value means a net gain. Snow melt and changes in surface temperature account for the difference between the energy supplied at the two boundaries and net ice melt.

| Year | Lake cooling (°C) | Regional air cooling (°C) | Extra reflection | Extra net loss to space | From water | Surface loss | Net ice melt |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20 | +1.24 | +0.02 | +0.88 | +0.93 | 5.00 | 2.33 | 2.40 |
| 21 | +0.91 | −0.09 | +0.79 | +0.28 | 4.92 | 2.48 | 2.18 |
| 22 | −0.04 | −0.53 | +0.16 | −0.69 | 3.50 | 0.22 | 3.12 |
| 23 | −0.14 | −0.12 | +0.09 | +0.83 | 2.32 | −0.66 | 2.83 |
| 24 | +0.01 | +0.01 | −0.22 | +0.13 | 2.28 | 1.57 | 0.64 |
| 25 | +0.25 | +0.07 | +0.08 | +0.93 | 2.28 | 1.68 | 0.51 |
| 26 | +0.50 | +0.38 | +0.07 | +2.18 | 3.58 | 3.14 | 0.32 |
| 27 | +0.49 | +0.19 | −0.22 | −0.64 | 0.81 | 0.13 | 0.54 |
| 28 | +0.18 | −0.01 | −0.26 | +2.20 | −0.99 | −1.14 | 0.14 |
| 29 | +0.01 | −0.10 | −0.06 | −0.34 | 0.11 | 0.09 | 0.00 |

In year 22 the icy start reflected 0.16 W/m² more sunlight over the region. It also received 0.46 W/m² more sunlight and emitted 0.39 W/m² less infrared. Together these changes **reduced** net energy loss to space by 0.69 W/m². Extra reflection alone gives no assurance of a lasting increase in net cooling.

Across years 20–29, the region with the icy start lost an extra **0.58 W/m²** to space on average. The annual difference was positive in seven years. The mean comprised 0.132 W/m² more reflected sunlight and 0.604 W/m² more outgoing infrared, offset by 0.156 W/m² more incoming sunlight. Weather and clouds differed between runs, even after the last pocket melted. These two histories do not establish how much of the extra loss the ice caused.

The lake surface itself released **0.99 W/m² less heat** in the icy start, while the water beneath supplied **0.30 W/m² more**. After snow melt and surface heat storage, the extra 1.27 W/m² of net melting accounted for the disappearance of the initial 1.30 m gap in ten years. The region could lose more energy to space at the same time as the ice absorbed heat. To assign a share to horizontal atmospheric transport we would also need the change in energy stored in the air.

## Why the comparison ended at year 29

In years 26 and 27 the annual means and endpoints differed by less than the 10 cm threshold in the study plan. The persistent cells still differed. **Years 28 and 29 were the first consecutive years to satisfy all three conditions.** Neither run retained ice year-round in any lake cell. The annual means differed by 0.57 mm and 0.52 mm respectively, and the year-end gaps were 0.24 mm and zero. This met the stopping rule during the second stage, so we ended the pair there.

The lake still froze intermittently. After the first complete thaw in year 28, ice reached 3.17 cm in one cell of the icy start. In year 29 the largest sampled depths were 4.98 cm in the icy start and 6.88 cm in the open start. Neither lake met the model’s ice-cover threshold in any cell that year. In both runs the shore averaged 0.69 mm of snow water equivalent during year 29. Its peak over a 71.5-hour interval was 3.63 mm with the icy start and 3.05 mm with the open start. The shore also cleared completely in both runs.

**The ocean was still taking up heat.** In the uninterrupted case the global surface mean rose from 10.93 °C in year 20 to 11.37 °C in year 29. Over years 10–29 the [twenty-year climate check](../mediterranean/README.md) gave a global temperature trend of +0.075 °C per year and a trend in net radiation of −0.213 W/m² per year. Both exceed the limits on absolute trends of 0.005 °C and 0.02 W/m² per year. Heat uptake averaged 15.05 W/m² of water area over the full depth and 11.83 W/m² below 243 m. Both exceeded the 1 W/m² limit. The open start has only ten years of data since the intervention at the beginning of year 20.

The 0.44 °C rise between the two annual global means gives no general temperature threshold for ice loss. This experiment concerns one freshwater lake, with one weather history for each start. It cannot settle whether other basins keep ice or how much snow accumulates after an additional 2–3 °C of warming. Testing equilibrium would require following the wider climate separately.

## Reading and reproducing the records

ExoPlaSim and MITgcm exchanged data every 1,800 seconds for 17,160 steps each year (357.5 Earth days). Both cases retained the [original settings](README.md#how-the-comparison-works), including full shield light of 1,236.12 W/m², cloud water calculated from rising air, ocean circulation and seawater salinity in South Pole–Aitken. There was no array modulation, settlement heating or other imposed warming. The same weather at the start developed differently in each run.

The 64 × 32 model grid represents the lake with eleven equal cells totalling 22,879 km², compared with 14,126 km² on the finer basin map. The ten adjoining land cells add 42,743 km². Ice stays in its own cell as currents move water underneath. This grid cannot resolve individual coves or shore settlements. A cell with some ice can fall below the model’s 50% threshold for classifying it as covered. Persistence requires positive thickness at both annual boundaries and at every observation roughly 16 hours apart. Brief openings between samples can escape detection.

Annual weather means use Gaussian latitude weights and 120 equal 71.5-hour intervals. An ice-free interval requires zero mean thickness across all eleven cells. The corresponding shore measure uses water equivalent of stored snow on all ten land cells. We distinguish the exposed surface, the top four metres of liquid and the air extrapolated to surface pressure. The [first study](README.md#how-the-comparison-works) describes the distant land comparison.

### Energy accounting

Following World-crafting’s `lab/design/open_moon_freshwater_ice.md` at `456f8db`, the [reader](pair_fields.py) uses restart accumulators to split the flux records that span year boundaries. The lake receives heat from water below (702 minus 706) and across its surface (701). That heat changes surface temperature (703), melts snow (704) and melts ice (705). The reported surface loss is minus 701. Internal conduction would count heat twice if added to these boundary fluxes. At 920 kg/m³ and 328,000 J/kg, melting one metre of ice over a year requires an average 9.77 W/m².

At the top of the atmosphere, net loss to space is minus the sum of the downward solar and infrared balances (178 and 179). Reflected sunlight is minus 203. Incoming sunlight is 178 minus 203. The model’s treatment of twilight depends on cloud cover, allowing small differences in incoming radiation at fixed external light. The [exchange check](verify_exchange.py) reconstructs the surface balance from solar and infrared radiation, sensible and latent heat. It also recovers heat from the water independently from the ocean boundary fluxes and the change in stored heat, allowing for one model step between the ocean’s freezing correction and its application in the ice model.

### Repeat the calculation

The [source record](paired_sources.json) identifies the atmosphere and ocean states, executables through the [parent record](cover_inputs.json), drivers, weather, ice and salt files. The [compact data](paired_fields.npz) preserve the interval means, ice changes, cell budgets and annual radiation. The [analysis](persistence.py) also reads the [original twenty years](../mediterranean/coupled_seasons.json) for the uninterrupted climate check. Rebuild the [results](persistence.json) and both offline comparison pages from the Terluna root.

```sh
python3 -m research.studies.initial_cover.persistence
python3 visualization/initial-cover/build.py
```

Open `research/runs/initial_cover/persistence.html` to select a year, inspect ice in each cell and compare the temperatures and heat budgets. Generated pages stay outside Git.

The raw continuation is on GEEKOM in `/media/projectspace/world-crafting-research/agents/terluna_persistence_20261216_FYbdzQBn`. For a physical replay, copy `experiment.py`, `cover_inputs.json`, `continue_pair.py`, `continue_pair.sh`, `pair_fields.py`, `persistence_plan.md`, `verify_exchange.py` and `verify_thaw.py` into a new `terluna_persistence_*` directory alongside it. The [driver](continue_pair.py) checks both original year-20 states and copies the required inputs. The [launcher](continue_pair.sh) accepts inclusive atmospheric output years, 60 above the coupled year. Run these commands in the new directory, checking each block before continuing.

```sh
bash continue_pair.sh 81 83
bash continue_pair.sh 84 85
bash continue_pair.sh 86 87
bash continue_pair.sh 88 89
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python=/media/projectspace/world-crafting-research/venv/bin/python3
"$python" -B pair_fields.py audit89 89
"$python" -B verify_exchange.py audit89
"$python" -B verify_thaw.py audit89
```

The study uses `audit89/paired_fields.npz` and `audit89/paired_sources.json` byte for byte. A fresh run has its own directory and timing records. Compare the physical quantities across replays. A copy of the reduced fields, scripts, run receipts and checksums is at `/media/projectspace/terluna-research/ice-persistence-20261216-FYbdzQBn` on the local research drive.

### Checks

The first three additional years took 13 minutes 31 seconds on GEEKOM. The two cases ran in parallel for nine additional years in 42 minutes 24 seconds including the pauses between blocks. All 18 additional model years completed with verified atmospheric and ocean restarts, including salt. Across all 20 annual histories, absolute ocean heat residuals stayed below 0.000101 W/m², water residuals below 9.2 × 10⁻²⁰ m/s and relative salt errors below 1.2 × 10⁻¹¹.

The annual heat budgets of individual ice cells closed within 9 × 10⁻⁸ W/m². Converting net phase-change heat to thickness recovered annual changes within 6 × 10⁻⁹ m. The independent lake boundary checks agreed within 4 × 10⁻⁷ W/m². Separate readings of ten annual measures from the atmosphere, water and restart files agreed with the stored results within one unit in the sixth decimal place. These checks establish numerical consistency within the model.

The climate worktree passed `make check CHECK_ARGS='--include research/studies/mediterranean/test_seasons.py research/studies/mediterranean/test_shore_weather.py'` with 24 tests and no layer violations in 2,112 files. Both tests in `python3 -m pytest -q visualization/initial-cover/test_initial_cover_viewer.py` passed. Chromium checks at widths of 390 and 1,030 pixels compared all 302 chart values at each width, as well as cell depths, persistence markers and selected readings for every year. The fifteen chart options and year controls worked at both widths. The two pages also linked back to each other.
