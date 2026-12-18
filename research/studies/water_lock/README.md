# How much water reaches the sky above dry ground?

The [coupled climate experiment](methods.md) tests whether an atmosphere prepared near the estimated methane balance can sustain a global surface temperature of **287.52 K**. It records the entire vertical water budget as the ocean adjusts. An ecological comparison can then distinguish a place with little surface precipitation from a dry air column.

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

## Reading the maps

The offline viewer opens on falling water during intervals with no surface arrival. Select a cell to see its rain and snow profile. Choose local height, sea-level altitude or a model level and a solar bin. The [methods and file guide](methods.md) give the altitude convention, evidence limits, convergence tests and reproduction commands. The portable products and viewers are in `/media/projectspace/terluna-research/water-lock-20261218-fp5vEqTC/` as `reference.npz`, `reference.html`, `warming.npz` and `warming.html`. The adjacent JSON receipts pin the data and their producers. Generated maps stay on the research drive.
