# Dry mornings and rainy afternoons on the mild shores

16 December 2026 · [Climate comparison](README.md) · [Weather and locations](shore_weather.json)

**The most dependable dry spell on these coasts is the lunar morning.** In both twenty-year runs, about 95% of afternoons received more precipitation than the rest of the local day and night combined. An afternoon lasts about seven Earth days. A place that seldom has a dry summer can still offer several mild, generally dry days in succession before local noon.

The six coarse land cells that meet the [broader mild, drier-summer criteria](README.md#seasons-and-thresholds) under both cloud treatments cover 0.72% of the model's land. All share a grid edge with water and five border the Near-side Sea. The strict Mediterranean classification holds in none of the six across both experiments. Average air temperatures in their warmer and cooler halves of the year differ by only 0.10–0.13 °C.

## A month on the coast

The air warms through the morning as a light breeze develops. In the three to four Earth days leading up to noon, the air averages 14–16 °C and the wind about 2 m/s. Much of the sky can be cloudy even during this dry interval. Temperatures peak after noon. As the afternoon advances, precipitation increases, the air cools and the wind eases. Rainfall tapers after sunset and much of the long night is quiet.

| Local time | Earth days since sunrise | Air, °C | Precipitation over the interval, mm | Cloud cover | Wind at 10 m, m/s |
|---|---:|---:|---:|---:|---:|
| Early morning | 0–3.7 | 8.9 / 10.3 | 0.54 / 0.60 | 79% / 78% | 0.8 / 0.8 |
| Late morning | 3.7–7.4 | 14.4 / 15.5 | 0.55 / 0.40 | 78% / 76% | 2.0 / 2.0 |
| Early afternoon | 7.4–11.1 | 16.7 / 17.8 | 11.56 / 13.67 | 87% / 88% | 1.8 / 1.6 |
| Late afternoon | 11.1–14.8 | 13.9 / 15.2 | 22.52 / 24.11 | 91% / 92% | 1.0 / 0.9 |
| Sunset to midnight | 14.8–22.1 | 8.8 / 10.4 | 4.53 / 4.50 | 80% / 79% | 0.6 / 0.6 |
| Midnight to sunrise | 22.1–29.5 | 6.1 / 7.7 | 1.24 / 1.13 | 78% / 77% | 0.4 / 0.5 |

Each pair gives the reference clouds first and cloud water estimated from rising air second. These area-weighted means cover all seasons. The annual precipitation totals are 497 and 541 mm, of which 83% and 85% fall between noon and sunset. About 91% of afternoons exceed 10 mm. The averages leave the number and duration of individual showers unresolved.

Mean highs and lows over the study's 715-hour cycles are 18.2 / 19.3 °C and 4.9 / 6.6 °C. The lowest recorded air temperatures in these cells are 1.9 / 3.6 °C. Air temperature comes from the lowest atmospheric layer extrapolated to surface pressure. Local frost, street winds and conditions in sheltered bays remain unresolved. Wind is the magnitude of each interval's mean horizontal wind vector, which can understate speeds when direction changes. Cloud fraction alone cannot establish sky brightness.

Late morning consequently looks promising for outdoor gatherings, field work and journeys. Those uses are possibilities for settlement design. Both oceans were still adjusting, and each cloud treatment supplies one simulated weather history.

## Why the driest month changes

This comparison uses **all temperate land** in each run, 53 and 195 cells respectively. Each location keeps its own six long-term warmer months. The driest of those six changed between successive years 84% and 83% of the time. Among pairs with the same warm half, places within 300 km agreed on the driest month in 29% and 28% of years. Beyond 1,000 km agreement fell to about 17% in both runs. Pairing different years at the same locations also yields about 17%. Nearby regions share some weather, while the driest month has little predictability across long distances.

The difference between the driest month and the mean of its other five peers averaged 39.8 / 41.4 mm on a local solar clock. Of this gap, **35.8 / 36.9 mm opened from noon to sunset**. The model assigned 23.7 / 28.1 mm of the full gap to convective precipitation. The timing and process figures overlap. Local evaporation differed by only 3.3 / 3.5 mm. The water vapour overhead at dawn differed by less than 0.2 kg/m² in either run.

These results suggest that variation in afternoon convection and the redistribution of moisture can outweigh a weak annual cycle. One lunar month contains only one long afternoon. A weak spell of afternoon rain can determine which month is driest. The saved fields cannot separate wind transport from numerical mixing and the model's treatment of small spatial scales. That attribution would require measuring moisture transport and the other water terms at each model step.

## Measurement and reproduction

The climate calendar uses twelve 715-hour bins per output year. The Sun's recorded motion gives a mean local day of about 709 hours. The [analysis](shore_weather.py) unwraps local solar angle, sets noon at zero and takes the midpoint between consecutive angles as the edge of each 71.5-hour record. It allocates the precipitation in a record uniformly across its duration. The table uses complete sunrise-to-sunrise cycles, 1,445 across the six cells per treatment. Local sunrise and sunset here denote quarter turns from noon. Terrain and twilight can shift actual illumination. Annual totals use all records.

For the temperate comparison, pair weights are the products of the two cell areas. The local solar check takes the midnight-to-midnight cycle whose noon is closest to each warm month's centre in years 2–19, leaving complete records on either side. It interpolates column water vapour from interval means. Under this clock the driest month changes in 85% / 82% of consecutive years.

On GEEKOM the [interval reader](intervals.py) reads the [original archives](README.md#evidence-and-reproduction) from their control directory. It verifies the hashes of the raw and weather files for all 40 years and checks field timing, precipitation, cloud cover and air temperature. It retains potential temperate cells. Run it with the World-crafting environment and redirect its binary standard output to a new file. The verified copy and checksum are under `shore/` in the laptop's monthly archive. From the Terluna root, `OPENBLAS_NUM_THREADS=1 python3 -m research.studies.mediterranean.shore_weather` rebuilds the result. The [tests](test_shore_weather.py) check solar boundaries, totals, area, input identities and reconstruction from the saved fields.

On 16 December, `make check` found no layer violations in 2,100 files and passed the three weather tests. All ten tests in `research/studies/mediterranean` passed together, including both reconstructions from the archive.
