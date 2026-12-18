# How much water reaches the sky above dry ground?

The [coupled climate experiment](methods.md) measures how warm the world gets under full sunlight with methane free to change from its estimated biological balance. It records the entire vertical water budget as the ocean adjusts. An ecological comparison can then distinguish a place with little surface precipitation from a dry air column.

## Full sunlight and changing methane

**The surface warmed past 287.52 K under full sunlight.** The first 20 years averaged 288.25 K. By year 49 the global surface was at **289.84 K (16.69°C)** and the deep ocean was still gaining heat. The experiment keeps full light and measures the warming as it develops. The annual temperature at year 49 was 5.33 K above the year 29 control. Part of that change includes continuing ocean adjustment. A full attribution to methane would require a parallel climate with the other conditions held equal.

The [full-light record](full_light.json) contains the first 20-year review. Over coupled years 30–49 the temperature rose at 0.204 K per model year. The planet gained 7.36 W/m². The seas stored 15.92 W/m² of wet area, including 10.33 W/m² in deep water. The global ground precipitation rate was 1.660 mm per Earth day. These years failed the settlement tests.

Methane reached 22.56736 ppm by year 49. In the running climate, the biological rates cease responding to further warming above the upper temperature in the source table. The atmospheric inventory continues to evolve. A [separate calculation with the saved local weather](methods.md#how-much-does-the-biological-temperature-range-matter) reached 22.57667 ppm. The difference was 0.00931 ppm after the first 20 years. That calculation measures sensitivity without changing the climate run.

In those years, dry land covered 21.59% of land by area. At 45 km above sea level the mean falling flux there was 0.05087 mm per Earth day, all snow. Intervals without surface arrival accounted for 0.03964 mm per day, or **78%**. At 10 km the corresponding contribution was below 0.000001 mm per day. The longest gap below 0.1 mm per day averaged 44 Earth days at 45 km and 951 Earth days at 10 km over the 20-year record. The viewer `sky49.html` in the research archive displays the entire first window.

## First comparison

**The first two years with methane and nitrous oxide show a substantial supply of falling snow high above dry land.** At 45 km above sea level, the mean falling flux was 0.0591 mm of water equivalent per Earth day over the dry land in this sample. Of that, 0.0500 mm per day crossed this height during intervals when the ground received nothing. In the same regions, nearly all the precipitation at 10 km fell during intervals that also delivered water to the ground.

These are measurements of the adjustment, before climate settlement. The [replay](reference.json) reproduced the weather, ice, ocean exchange and atmosphere and ocean restarts of year 29 byte for byte. The [first warm comparison](warming.json) covers coupled years 30 and 31. The [annual audit](pilot_audit.json) follows the energy, salt and water records across both restarts.

| Coupled year | Surface mean (K) | Net energy into the world (W/m²) | Heat into the seas (W/m² of water) | Methane at year end (ppm) |
|---|---:|---:|---:|---:|
| 29, control | 284.52 | 3.96 | 9.73 | Omitted from radiation |
| 30 | 285.47 | 13.19 | 19.16 | 22.56141 |
| 31 | 286.30 | 10.62 | 20.91 | 22.56116 |

The new atmosphere starts at 22.56193 parts per million (ppm) methane, 400 ppm carbon dioxide and 0.10 ppm nitrous oxide. Methane changes with the modelled emissions and soil uptake. The other two concentrations stay fixed. The estimated methane balance depends on mature biological activity and a soil sink that continues increasing with concentration. This experiment tests a candidate atmosphere and leaves the design reference unchanged.

## A water budget for flyers and gardens

Here dry land means a mean surface precipitation rate below 0.1 mm per 24 hours. It covers 21.27% of land area in the first warm comparison, with 552 cells receiving a mean of 0.03435 mm per 24 hours. Those cells had no surface precipitation in 96.10% of their 6.5-hour intervals after weighting by area. The table uses the same land for all three heights. Each rate divides by the entire observation time. Heights interpolate between the mean lower boundaries of model layers.

| Height above sea level | Liquid rain (mm/day) | Snow as water (mm/day) | Either phase during intervals with no surface arrival (mm/day) |
|---|---:|---:|---:|
| 10 km | 0.02378 | 0.00057 | Below 0.000001 |
| 20 km | 0 | 0.00898 | 0.00178 |
| 45 km | 0 | 0.05910 | 0.05005 |

A flyer at 10 km could encounter rain even in a region classed as dry. The high snow offers another possibility during dry spells at the ground. A horizontal square metre at 45 km would intercept about 0.050 litres per day from those spells at perfect efficiency, averaged over this land and time. Suspended cloud droplets, ice crystals and vapour need separate capture estimates. Winds, the hours spent in cloud, the weight of stored water and the distance to the next supply all matter.

For a garden needing 0.5 mm per day, that high snow alone implies about **10 km² of perfect collection per km² watered**. This assumes interception, transport, melting and delivery without losses. A collector could encounter different conditions along its route. Moisture falling through successive heights remains the same water until it changes phase, evaporates or reaches the ground.

A regional irrigation experiment would need to remove intercepted water from the source levels, track its storage, transport and release, and return it to the receiving column or soil. The comparison should count the lost evaporation and sublimation aloft, the heat needed to melt snow, evaporation of released rain, soil moisture, evapotranspiration, clouds and precipitation downwind. The unmanaged experiment provides a comparison for such work. It contains no imposed garden rainfall.

## At the target temperature during year 35

Coupled year 35 averaged **287.5038 K**, within 0.02 K of the target. The world gained 7.82 W/m² that year and the seas stored 17.33 W/m² of water area. Year 36 rose to 287.73 K. The [year 35 map](crossing35.json) therefore describes a passage through the temperature range. The viewer is `crossing35.html` in the same research archive as the first comparison.

To check what a collector at a fixed altitude might encounter, [a second calculation](flight_heights.py) follows the moving layer heights through all 1,320 intervals before averaging the fluxes. It uses the 565 land cells below 0.1 mm of mean surface precipitation per Earth day in this year. They cover 22.96% of the land. The [six-height record](altitudes_35_35.json) keeps the mean flux separate from how often a substantial event occurred.

| Altitude above sea level | Falling water (mm/day) | During intervals with no surface arrival (mm/day over all time) | Time at or above 0.1 mm/day | Mean longest gap below 0.1 mm/day (Earth days) |
|---|---:|---:|---:|---:|
| 10 km | 0.02500 | 0 | 0.89% | 185 |
| 20 km | 0.00869 | 0.00083 | 0.66% | 200 |
| 45 km | 0.04940 | 0.03787 | 8.77% | 26.7 |
| 60 km | 0.05021 | 0.04579 | 12.88% | 17.4 |

At 45 km, **77% of the snow** crossed that height during intervals with no ground arrival. Interpolation through the mean heights gave a dry-interval contribution of 0.037873 mm/day. Following the level heights at each interval gave 0.037866 mm/day. The difference is small in this regional average. A flyer could experience much larger differences over a particular route. The last column takes the longest observed gap separately at each cell, then averages those durations over area. Weaker precipitation may still occur in a gap. The high snow would require capture, descent and melting before the water could reach a garden.

## Reading the maps

The offline viewer opens on falling water during intervals with no surface arrival. Select a cell to see its rain and snow profile. Choose local height, sea-level altitude or a model level and a solar bin. The [methods and file guide](methods.md) give the altitude convention, evidence limits, convergence tests and reproduction commands. The portable products and viewers are in `/media/projectspace/terluna-research/water-lock-20261218-fp5vEqTC/` as `reference.npz`, `reference.html`, `warming.npz` and `warming.html`. The adjacent JSON receipts pin the data and their producers. Generated maps stay on the research drive.
