# How much water reaches the sky above dry ground?

The [coupled climate experiment](methods.md) measures how warm the world gets under full sunlight with methane free to change from its estimated biological balance. It records the entire vertical water budget as the ocean adjusts. An ecological comparison can then distinguish a place with little surface precipitation from a dry air column.

## Full sunlight and changing methane

**After 100 years of full sunlight, the climate was still warming.** The global surface averaged **295.62 K (22.47°C)** in coupled year 129, up 11.11 K from year 29. It passed the 287.52 K comparison temperature between years 35 and 36. The seas were already gaining heat in year 29. Their continued adjustment and the addition of methane and nitrous oxide together mean that the whole temperature rise cannot be attributed to methane.

The [five 20-year reviews](full_light.json) cover the full experiment. Each row gives period means and the fitted temperature trend. Energy gained by the world is per square metre of the whole surface. Heat stored by the seas is per square metre of water, and the deep layers below 243 m are part of that total. Surface precipitation includes snow as liquid water and averages over the whole world. Dry land receives less than 0.1 mm per Earth day on average within a period.

| Coupled years | Surface (K) | Trend (K/year) | Global gain (W/m²) | Seas (W/m²) | Deep (W/m²) | Precipitation (mm/day) | Dry share of land |
|---|---:|---:|---:|---:|---:|---:|---:|
| 30–49 | 288.25 | 0.204 | 7.36 | 15.92 | 10.33 | 1.660 | 21.6% |
| 50–69 | 290.73 | 0.073 | 4.49 | 10.91 | 8.57 | 1.753 | 18.8% |
| 70–89 | 291.76 | 0.042 | 3.58 | 8.49 | 6.98 | 1.802 | 18.0% |
| 90–109 | 292.67 | 0.083 | 3.38 | 7.78 | 5.95 | 1.824 | 17.0% |
| 110–129 | 294.65 | 0.076 | 3.75 | 8.10 | 5.74 | 1.862 | 15.6% |

None of the five periods passed the [settlement tests](methods.md#acceptance). The surface warmed at 0.76 K per decade in the final period, against a stability threshold of 0.05 K per decade. The global gain and each measure of ocean heat storage still exceeded 1 W/m². The eventual temperature remains unknown.

The [annual energy record](energy_history.json) shows why the early slowdown in warming is a poor guide to the eventual temperature. Between years 90–99 and 120–129, the world absorbed 3.54 W/m² less sunlight but emitted 4.30 W/m² less infrared energy. Its net gain therefore increased by 0.76 W/m². The global mean water vapour column grew from 67.3 kg/m² in year 29 to 174.5 kg/m² in year 129. Water vapour absorbs some of the same infrared radiation as methane and nitrous oxide. The calculation of the additional absorption by those two gases continued to use the year 29 background profile.

**The radiation approximation overestimated heat retention on the final clear mean profile.** In a [check using the two annual mean atmospheres](clear_columns.json), the original table and a detailed calculation agreed within 0.04 W/m² at the top of the year 29 atmosphere. In year 129, the table gave 14.76 W/m² of additional heat retention and the detailed calculation gave 10.49 W/m². The difference was **4.27 W/m²** at the top and 2.04 W/m² for the extra downward infrared at the surface. Both calculations used the same input gases and the same temperatures for each year. The detailed calculation recomputed absorption for each atmosphere.

This [test](methods.md#checking-the-greenhouse-calculation-after-warming) uses a single clear column for each year. The model applies the extra heating locally with cloud cover. The global error in the presence of clouds remains unknown, so subtracting 4.27 W/m² from the global imbalance would be unjustified. The maps describe the weather the model produced under this approximation.

### What changed in the methane budget

Methane started at 22.56193 parts per million (ppm) and reached 22.59732 ppm at year 129. The experiment kept sunlight at the full design level. Methane had no prescribed ceiling. In 94 of the 100 years, warming exceeded 3 K and the model used the last tabulated emission rate and soil uptake per ppm. Total uptake continued to change with methane abundance. This limited how much biology could respond to further warming.

A [separate calculation using the saved local weather](methods.md#how-much-does-the-biological-temperature-range-matter) ended at **23.02621 ppm**, 0.42888 ppm above the coupled result. Limiting the warmth supplied to that same calculation to 3 K above the reference by subtracting the excess from each local temperature gave 22.52230 ppm. Both estimates used weather saved from the original run. Neither affected the simulated climate. The first passed 23 ppm in year 127, beyond the current radiation table. A coupled test of this feedback would need a wider table.

### How much snow falls while the surface is dry?

In years 110–129 the 478 dry land cells averaged 0.05682 mm of surface precipitation per Earth day. At 60 km above sea level, counting only the snow that fell while the surface received nothing gives **0.08622 mm per day**. On 81.7% of this dry land, that amount exceeded all the precipitation reaching the ground in the same cell over the full 20 years. At 10 km every interval with rain also brought water to the surface.

Each row follows a fixed altitude above sea level through all 26,400 intervals of 6.5 hours. Rain, snow and the portion with no ground arrival are averages over the entire period. The last two columns use a threshold of 0.1 mm per day at altitude. The longest gap measures the longest spell below that threshold in each cell, averaged over area. Weaker precipitation can occur during these gaps.

| Altitude | Rain (mm/day) | Snow as water (mm/day) | With zero surface arrival (mm/day) | Time at or above threshold | Mean longest gap (Earth days) |
|---|---:|---:|---:|---:|---:|
| 10 km | 0.06613 | 0 | 0 | 2.85% | 147.2 |
| 15 km | 0.04575 | 0.00005 | 0 | 2.17% | 192.2 |
| 20 km | 0.02187 | 0.01383 | Below 0.000005 | 1.69% | 285.5 |
| 30 km | 0 | 0.05575 | 0.00538 | 3.68% | 134.7 |
| 45 km | 0 | 0.12375 | 0.05343 | 13.79% | 28.9 |
| 60 km | 0 | 0.11559 | 0.08622 | 19.34% | 20.8 |

The set of dry cells changed as the climate warmed. The 406 cells that met the dry criterion in every period cover 12.0% of land. Over those same places, the contribution at 60 km during intervals without surface arrival rose from 0.04969 to 0.09018 mm per Earth day between the first and last periods. This comparison holds geography fixed.

To supply a garden with 0.5 mm per day from that snow while the ground stays dry, a perfect collector would need **5.8 km² of horizontal area at 60 km per km² watered**. This estimate uses the final period’s mean across all 478 dry cells. The calculation assumes storage between events, transport, melting and delivery without loss. The same snow can cross several heights. Adding the rows would count it several times. The climate run includes no interception or irrigation. Regional effects on humidity, clouds and rainfall downwind remain open.

## First comparison in years 30 and 31

**The first two years with methane and nitrous oxide show a substantial supply of falling snow high above dry land.** At 45 km above sea level, the mean falling flux was 0.0591 mm of water equivalent per Earth day over the dry land in this sample. Of that, 0.0500 mm per day crossed this height during intervals when the ground received nothing. In the same regions, nearly all the precipitation at 10 km fell during intervals that also delivered water to the ground.

These are measurements of the adjustment, before climate settlement. The [replay](reference.json) reproduced the weather, ice, ocean exchange and atmosphere and ocean restarts of year 29 byte for byte. The [first warm comparison](warming.json) covers coupled years 30 and 31. The [annual audit](pilot_audit.json) follows the energy, salt and water records across both restarts.

| Coupled year | Surface mean (K) | Net energy into the world (W/m²) | Heat into the seas (W/m² of water) | Methane at year end (ppm) |
|---|---:|---:|---:|---:|
| 29, control | 284.52 | 3.96 | 9.73 | Omitted from radiation |
| 30 | 285.47 | 13.19 | 19.16 | 22.56141 |
| 31 | 286.30 | 10.62 | 20.91 | 22.56116 |

The new atmosphere starts at 22.56193 parts per million (ppm) methane, 400 ppm carbon dioxide and 0.10 ppm nitrous oxide. Methane changes with the modelled emissions and soil uptake. The other two concentrations stay fixed. The estimated methane balance depends on mature biological activity and a soil sink that continues increasing with concentration. This experiment tests a candidate atmosphere and leaves the design reference unchanged.

### A water budget for flyers and gardens in those two years

Here dry land means a mean surface precipitation rate below 0.1 mm per 24 hours. It covers 21.27% of land area in the first warm comparison, with 552 cells receiving a mean of 0.03435 mm per 24 hours. Those cells had no surface precipitation in 96.10% of their 6.5-hour intervals after weighting by area. The table uses the same land for all three heights. Each rate divides by the entire observation time. Heights interpolate between the mean lower boundaries of model layers.

| Height above sea level | Liquid rain (mm/day) | Snow as water (mm/day) | Either phase during intervals with no surface arrival (mm/day) |
|---|---:|---:|---:|
| 10 km | 0.02378 | 0.00057 | Below 0.000001 |
| 20 km | 0 | 0.00898 | 0.00178 |
| 45 km | 0 | 0.05910 | 0.05005 |

A flyer at 10 km could encounter rain even in a region classed as dry. The high snow offers another possibility during dry spells at the ground. A horizontal square metre at 45 km would intercept about 0.050 litres per day from those spells at perfect efficiency, averaged over this land and time. Suspended cloud droplets, ice crystals and vapour need separate capture estimates. Winds, the hours spent in cloud, the weight of stored water and the distance to the next supply all matter.

For a garden needing 0.5 mm per day, that high snow alone implies about **10 km² of perfect collection per km² watered**. This assumes interception, transport, melting and delivery without losses. A collector could encounter different conditions along its route. Moisture falling through successive heights remains the same water until it changes phase, evaporates or reaches the ground.

A regional irrigation experiment would need to remove intercepted water from the source levels, track its storage, transport and release, and return it to the receiving column or soil. The comparison should count the lost evaporation and sublimation aloft, the heat needed to melt snow, evaporation of released rain, soil moisture, evapotranspiration, clouds and precipitation downwind. The unmanaged experiment provides a comparison for such work. It contains no imposed garden rainfall.

## Passing the comparison temperature in year 35

Coupled year 35 averaged **287.5038 K**, within 0.02 K of the comparison temperature. The world gained 7.82 W/m² that year and the seas stored 17.33 W/m² of water area. Year 36 rose to 287.73 K. The [year 35 map](crossing35.json) therefore describes a passage through the temperature range. The viewer is `crossing35.html` in the same research archive as the first comparison.

To check what a collector at a fixed altitude might encounter, [a second calculation](flight_heights.py) follows the moving layer heights through all 1,320 intervals before averaging the fluxes. It uses the 565 land cells below 0.1 mm of mean surface precipitation per Earth day in this year. They cover 22.96% of the land. The [six-height record](altitudes_35_35.json) keeps the mean flux separate from how often a substantial event occurred.

| Altitude above sea level | Falling water (mm/day) | During intervals with no surface arrival (mm/day over all time) | Time at or above 0.1 mm/day | Mean longest gap below 0.1 mm/day (Earth days) |
|---|---:|---:|---:|---:|
| 10 km | 0.02500 | 0 | 0.89% | 185 |
| 20 km | 0.00869 | 0.00083 | 0.66% | 200 |
| 45 km | 0.04940 | 0.03787 | 8.77% | 26.7 |
| 60 km | 0.05021 | 0.04579 | 12.88% | 17.4 |

At 45 km, **77% of the snow** crossed that height during intervals with no ground arrival. Interpolation through the mean heights gave a dry-interval contribution of 0.037873 mm/day. Following the level heights at each interval gave 0.037866 mm/day. The difference is small in this regional average. A flyer could experience much larger differences over a particular route. The last column takes the longest observed gap separately at each cell, then averages those durations over area. Weaker precipitation may still occur in a gap. The high snow would require capture, descent and melting before the water could reach a garden.

## Reading the maps

Open `sunlight.html` in the research archive for the annual timeline, methane comparison and links to all five 20-year maps. Each offline atlas opens on falling water during intervals with no surface arrival. Select a cell to see its rain and snow profile. Choose local height, sea-level altitude or a model level and a solar bin. The [methods and file guide](methods.md) give the altitude convention, evidence limits, convergence tests and reproduction commands. The portable products and viewers are in `/media/projectspace/terluna-research/water-lock-20261218-fp5vEqTC/` with the names `sky49`, `sky69`, `sky89`, `sky109` and `sky129` for the five periods. The files labelled `reference`, `warming` and `crossing35` give the replay, the first two years and year 35. Open the HTML files for the maps and use the NPZ files for numerical work. The adjacent JSON receipts pin the data and their producers. Generated maps stay on the research drive.
