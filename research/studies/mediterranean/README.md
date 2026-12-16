# How much of the unheated Open Moon has dry summers?

16 December 2026 · [Land areas and seasonal comparisons](mediterranean.json) · [Forty annual records](coupled_seasons.json)

**Almost none of the land had a Mediterranean climate in the twenty-year averages.** The reference cloud treatment gave no qualifying land. Estimating cloud water from rising air gave one coastal cell, about 21,400 km² or 0.09% of land. Its two half-years differed in mean air temperature by only 0.0035 °C. Which half counted as summer changed between decades.

Mild land was much more common. Under the warmer cloud treatment, about one fifth of the land had a temperate climate with precipitation in both seasons. The warmest monthly mean air temperature anywhere on land was 13.2 °C in that experiment and 11.9 °C in the reference experiment. Neither produced a hot Mediterranean summer.

| Share of all land | Reference cloud water | Cloud water from rising air |
|---|---:|---:|
| Mediterranean, first two years | 6.08% | 9.77% |
| Mediterranean, years 1–10 | 0.34% | 0.62% |
| Mediterranean, years 11–20 | 0.34% | 0.51% |
| **Mediterranean, all twenty years** | **0%** | **0.09%** |
| Mild with a drier warm half, broader comparison over twenty years | 1.07% | 4.20% |
| All temperate climates over twenty years, excluding arid land | 6.35% | 22.51% |

The rows describe overlapping areas. The broad comparison asks where the warmer half receives less precipitation in total and has at least one month below 40 mm. It keeps the warm-summer temperature and aridity tests below and relaxes the required contrast between the driest and wettest months. About 0.72% of land meets this broader description in both experiments. The two treatments represent separate model assumptions. Their spread gives no probability for a particular outcome.

All six grid cells in that shared area border water. On [these mild shores](shore_weather.md), the time of day gives a better guide to the rain than the time of year. The week from sunrise to noon averages about 1 mm of precipitation. The week from noon to sunset averages 34–38 mm.

## Why the first two years were misleading

Classifying each year's weather separately gives an average Mediterranean share of **5.00% or 12.75%**. For the climate of a particular place, the question is whether the same part of the year usually dries out. We therefore averaged the weather for each month at each location before classifying it.

A shore of the Near-side Sea at 13.84° N, 45° W on the rotated climate grid met the warm-summer Mediterranean criteria in both initial two-year averages. It qualified in 13 of 20 individual years with reference clouds and 18 of 20 with the ascent estimate. In the latter case, every one of the six months of the long-term warmer half was the driest at least once. No single month was driest more than six times.

That shore still averaged **203 mm** of precipitation in the warmer half and **301 mm** in the cooler half under the ascent estimate. But after averaging corresponding months, the driest warm month received 28.2 mm. The wettest cool month received 55.5 mm, so the dry-summer rule required less than 18.5 mm. Mean air temperatures during daylight and darkness were 15.4 °C and 8.1 °C respectively. These long days and nights matter for what the climate would feel like.

The lone qualifying twenty-year cell lies on a different shore at **41.53° S, 22.5° W** on the same grid. Its monthly means ranged from 9.92 to 10.33 °C. The warmer half coincided with the brighter northern half of the year, during local astronomical winter. In the first decade only two months averaged above 10 °C, qualifying it for the cold-summer subtype. In the second decade the wetter half was slightly warmer and the dry-summer classification disappeared. A cell of this size cannot resolve sheltered sites along the shore.

## Seasons and thresholds

The calculation adapts the [Köppen–Geiger rules in Peel, Finlayson and McMahon (2007), Table 1 and p. 1637](https://hess.copernicus.org/articles/11/1633/2007/hess-11-1633-2007.pdf#page=4). A month here is one full 715-hour model day and night, about 29.8 Earth days. Each month combines ten 71.5-hour means. ExoPlaSim output 167 estimates air temperature at surface pressure from the lowest atmospheric layer. Outputs 142 and 143 together supply total precipitation in millimetres of water equivalent. The model's ground temperature serves a separate check. Gaussian latitude weights give the 1,381 land cells of the 64 × 32 grid a total area of 23.37 million km². All percentages use that area.

Twelve model months span 357.5 Earth days, so the output calendar drifts against the orbit. For each year we begin with the six consecutive months that maximize northern minus southern incident sunlight, weighted by area. We preserve whole months and wrap around the output year. The sunlight estimate uses fields 178 minus 203 and includes a cloud-dependent twilight correction. After aligning years and averaging each month, we call the locally warmer of the two halves summer.

* Arid land takes precedence. Its annual precipitation in millimetres falls below 20 times mean annual temperature in °C, plus 0 mm if at least 70% falls in winter, 280 mm if at least 70% falls in summer, or 140 mm otherwise.
* Temperate land has a coldest month above 0 °C and below 18 °C and a warmest month above 10 °C. The Mediterranean group (Cs) requires a driest summer month below 40 mm and below one third of the wettest winter month. Where the driest winter month also gets less than one tenth of the wettest summer month, a wetter summer by total gives the dry-winter class.
* Hot summers (Csa) reach a monthly mean of 22 °C. Below that, warm summers (Csb) have at least four months above 10 °C and cold summers (Csc) have one to three. These names describe terrestrial classification thresholds.

The two light calendars differ by one month in year 3 alone. Applying either calendar to both experiments leaves the twenty-year warm-summer result unchanged. The ascent calendar adds one cold-summer cell to the reference case. Shifting the half-year boundary by one month either way gives Mediterranean shares from 0 to 0.11% with reference clouds and 0 to 0.49% with the ascent estimate. Choosing the warmest six consecutive months at each location gives 0% and 0.37%. The precise cell count depends on seasonal timing. All these tests show very little area.

## What the coupled runs establish

Both experiments used full shield light of 1,236.12 W/m², 400 ppm carbon dioxide, bare land reflectance 0.20, revised cloud phase and particle size, and unit cloud ice multipliers. They started from the same atmosphere after year 60 and the same warmer deep profile in the Near-side Sea. South Pole–Aitken began at practical salinity 35 and the other basins used fresh water. ExoPlaSim and the circulating MITgcm ocean exchanged fields every 1,800 seconds. The only experimental difference was the amount of cloud water used in radiation. No settlement heating or seasonal array modulation entered either run.

**Both oceans were still gaining heat.** The annual global surface temperature trends were +0.017 and +0.072 °C per model year. Mean deep heat uptake was 17.0 and 17.6 W/m² of water area, still 9.9 and 11.2 W/m² in year 20. The lab requires absolute trends at most 0.005 °C per year in temperature and 0.02 W/m² per year in net radiation, and full-depth and deep heat uptake within 1 W/m² of zero. Neither run passed. The areas describe one adjusting trajectory per treatment. The atlas and design climate remain unchanged.

## Evidence and reproduction

World-crafting's lab at `456f8db` documents the source experiments in `lab/design/open_moon_regional_warmth.md`, `open_moon_deep_water.md` and `open_moon_cloud_seas.md`. The annual records in `lab/validation/open_moon_regional_warmth.json` identify the two circulating cases as `reference/basin` and `ascent/basin`. Branch history and the laptop and GEEKOM research archives were checked for longer records using `sea.json`, `ocean.00063.json`, `ocean.00080.json`, `basin.00063.npz` and `basin.00080.npz`. The earlier twenty-year circulating run in `seas_20261213_ZrEZyxH9/runs/motion` used fresh water throughout, an earlier ocean executable and a colder start. The two matching archives ended after coupled year 2.

On GEEKOM, [staging](stage.sh) copied the two original cases into independent directories. The [launcher](launch.sh) ran the [continuation](extend.py) for years 63–80 using the archived drivers and executables. Each case used eight atmosphere ranks and one ocean process. The two runs finished in parallel in 80 minutes 44 seconds. The original years 61–62 supply coupled years 1–2. Both cases completed with zero exit status.

The control directory is `/media/projectspace/world-crafting-research/agents/terluna_seasons_20261216_1HZV0aVC` on GEEKOM. Its siblings with suffixes `_reference` and `_ascent` hold native fields, restarts and annual checks. [Extraction](recover.py) reads those saved runs with `python3 recover.py --dest <new-directory>` from the control directory. A fresh simulation requires a new `terluna_seasons_*` directory under the same parent, the four scripts, the pinned source archives and the lab runtime. Run `bash stage.sh` then `bash launch.sh` there and pass the new directory name to the extractor with `--tag`.

The [extraction manifest](coupled_seasons.json) binds each year to its saved fields, atmosphere and ocean records, and the monthly archive. The checks covered all 40 years, including restart continuity, radiation and land fields, precipitation, and 17,160 exchanges per year. The largest absolute ocean heat residual was below 0.00021 W/m² and the largest relative salt inventory error was below 9 × 10⁻¹². The lowest sampled saline surface temperature was 4.38 °C.

The laptop archive at `/media/projectspace/terluna-research/mediterranean-20261216` holds the checksummed monthly fields, scripts, manifest and run logs. From the Terluna root, `python3 -m research.studies.mediterranean.run` reads that archive and rebuilds the [area estimates](mediterranean.json). Use `--monthly` to point to a copy of the same file. The [tests](test_seasons.py) reproduce the first two years' percentages, exercise the thresholds and calendar, check the annual records and rebuild the full result when the monthly fields are present.

On 16 December, `make check` found no layer violations in 2,097 files and all seven study tests passed, including reconstruction from the archived monthly fields. A separate calculation from those fields reproduced both twenty-year Mediterranean areas.
