# Can a sky reef find shade?

A sky reef can reach evening sooner by climbing into a faster eastward wind. Late in the day, descending can have the opposite effect. In two earlier climate simulations some descending reefs saw the Sun come back up in the west. A reef short of light could benefit from that extra evening. A reef short of water at noon has a more immediate problem. **In 943 of 944 near-noon pairs that could meet the carbon target, the climb alone required more water than the working allowance** under the assumed feeding schedule.

The strongest candidate for immediate relief is a change the reef can make where it is. Its photosynthetic surfaces could tilt away from strong sunlight and turn back as the light fades. A separate test of that response reduced water use around noon while preserving enough light for the same carbon gain. Whether the tissue can stay cool, and whether shading one module merely heats another, need a heat balance for the whole colony.

The comparison uses the two-kilometre [sky reef](../sky_reef_fins/visit.md) made of 60 m lifting cells. For [free-living aerial plankton](aeroplankton.md), losing direct sunlight leaves another problem. An exposed drop evaporates even in shade. Episodes on a wet leaf or reef could supply much of the growing time a dispersed population needs.

## When the Sun goes backwards

Let H be solar hour angle, zero at noon and increasing towards sunset. Eastward air velocity u and the organism's eastward speed through the air s advance H at the rate

```
dH/dt = 2π/T + (u + s) / [(R + z) cos φ]
```

Here T is the 29.53 Earth days of the lunar solar cycle, R the lunar radius, z height and φ latitude. The westward speed over the ground that holds the Sun still at 10 km is 4.30 m/s at the equator, 2.15 m/s at 60° and 1.47 m/s at 70°. A stronger westward flow reverses the apparent motion. A reversal gives a western sunrise only if H crosses back through sunset.

The [older ten-year wind calculation](../../../climate/gcm/zonal_winds.md) gives median local cycle estimates of 21.8 days at 10 km and 17.1 at 20 km near the equator. Estimating a period this way assumes a wind that lasts. The wind changes with place and hour, particularly near the surface. The same study followed fixed-height routes, which all eventually ran through the hours in the usual direction.

For the new calculation the two archives are **A**, year 29 of the ten-level design simulation used in that study, and **B**, year 59 of a later fifteen-level simulation with different forcing and a different surface. Neither includes the subsequent world-crafting climate corrections. They give two separate tests of the mechanism. They cannot establish how commonly it operates on the revised Moon.

At 55–75° latitude in either hemisphere, from 30° before sunset to 30° after it, the Sun moved backwards at 5 km and forwards at 10 km **at the same place and time** in 37% of the sampled area and time in A and 41% in B. The comparison uses the velocity at each height in the same three-day record. A moving reef still has to cross between the two layers.

## Three days in the life of a reef

The [route calculation](sun_paths.py) releases 1,584 sets of five reefs per archive, each set together at 10 km. One drifts with the wind, two row due east or west, and two descend or climb 5 km, stay in the new layer and return to 10 km by hour 72. These are preset choices. The model gives the organism no advance knowledge of weather along a path.

The [fin calculation](results/foraging.json) gives an unfiltered rowing speed of 0.033–0.094 m/s through the air. The faster case changes solar hour by a median of about one degree relative to drift over 72 hours. In the [working water allowance](../sky_reef_fins/circulation.md) of 7.46 hours at the original break-even rate, rowing covers only 0.88–2.52 km relative to the air. A single kilometre to the edge of a cloud shadow travelling with the air would take 3.0–8.4 hours. Shading an entire two-kilometre colony would require a sufficiently wide shadow and enough time to move under it. A different wind at cloud height could sweep the shadow over the reef or take it away much sooner. The archives cannot resolve such a shadow.

Changing layers gives far more control over solar time. Among launches at 60° and 70° north and south, starting at H = 60°, 80° or 100°, the lower route fell behind drift by a median of 62° in A and 32° in B over 72 hours. The Sun rose in the west on **19 of 285** valid descents in A and **27 of 271** in B. Staying at 10 km gave one western sunrise in A and none in B. These are counts from the selected locations and hours. They are sensitive to how the model smooths the low evening flow and where it places sunset.

There are two useful definitions of sunset here. The counts above use the Sun crossing the local horizontal, where direct illumination of a horizontal leaf ends. At 5 km the unobstructed lunar horizon lies another 4.34° lower. A [separate check](test_shade.py) counts the Sun's centre rising above that horizon while solar hour runs backwards, with both samples at the same cruising height. This excludes reappearances due to climbing. At 5 km there were 22 such routes in A and 17 in B (18 on the finer time step), against zero in both samples at 10 km. Clouds, hills and refraction could change what an observer sees.

The upper route advances the clock around noon. For H initially −15° or +15°, it advanced by a median of 14.9° in A and 12.7° in B compared with drift. The warmer or drier air a reef encounters along the way can matter more to the water budget than the change of hour.

### Water at the same carbon gain

Each route has to fix enough carbon in 72 hours to cover 3.05 g per square metre of reef per Earth day plus movement. In this first test the surface works at a constant fraction of its available capacity, set in hindsight to meet that target. The calculation therefore compares water costs even where the colony would have to replenish its stores in flight. The [second test](#what-the-stores-can-cover) requires the organism to pay as it goes.

| Near-noon launch | Archive A | Archive B |
|---|---:|---:|
| Valid drifts meeting the carbon target | 495 of 519 | 502 of 513 |
| Climb and drift both meet it | 453 pairs | 491 pairs |
| Median water saving on those climbs | 17.5% | 6.2% |
| Median absolute effect of changing solar hour alone on the upper route | 0.94% | 1.12% |
| Median water used on the first 5 km of ascent | 100 g/m² | 87 g/m² |
| Ascents within the 43.6 g/m² working allowance | 0 of 453 | 1 of 491 |
| Median increase in water use on feasible descent pairs | 20.7% | 42.6% |

To isolate the change of hour, a second calculation gives the climbing reef the drifting reef's solar hour at every step. It retains the climbing reef's latitude, temperature, pressure and vapour pressure. The table gives the median absolute fractional change relative to this artificial control where both are feasible (453 and 490 pairs). With leaves held at air temperature, the upper route still saves 17.3% in A but the median saving vanishes in B. **A shorter day alone is a poor guide to which air is easiest to live in.**

The [visit model](../sky_reef_fins/visit.md#getting-down-and-back) gives 7.2 hours up and 8.8 down for 5 km by scaling each leg of the original flight by distance. The upper route extrapolates those speeds. At the original cycle-average rate the ascent would use 42.1 g/m². A midday leaf facing a large vapour pressure deficit can spend that much well before arrival. Closing the exchange surfaces during transit saves water at the cost of drawing down carbon.

With a fixed gas inventory the earlier buoyancy profile gives approximately 62% fill at 10 km, 67% at 15 km by logarithmic interpolation and 73% at 20 km. The chosen limit is 70%. This is why the upper test stops at 15 km. Temperature differences between lifting gas and air, gust loads, adjustments of air pressure during water loss, clearance of individual ridges and the ability to hold an altitude in vertical currents remain open.

### Making shade on the reef

[Field experiments with bean leaves](https://pubmed.ncbi.nlm.nih.gov/15596474/) give a biological precedent for turning away from sunlight under water stress. The reef comparison takes the incident direct beam on a horizontal surface as a fraction of the overhead value. An adjustable surface limits that fraction to 0.5 in strong light and admits the full beam at lower intensities. A fixed screen always passes half. A separate ideal limit holds photosynthetic tissue at air temperature with full light.

| Near-noon strategy on the drift route | Archive A, feasible trials and median water saved | Archive B, feasible trials and median water saved |
|---|---:|---:|
| Fixed half shade | 385 of 495, 20.2% | 414 of 502, 26.8% |
| Turn only in strong light | 495 of 495, 9.3% | 502 of 502, 16.5% |
| Keep the leaf at air temperature | 495 of 495, 33.2% | 502 of 502, 48.2% |

The fixed screen sacrifices some of the dimmer hours needed for carbon. The adjustable surface kept every previously feasible near-noon carbon target in this sample. Savings are medians over the feasible pairs in each row. These trials assume that reducing light reduces leaf heating in proportion, with up to 5 K of warming under the overhead Sun. They charge no cost for moving the surface. Cooling by extra evaporation would spend some of the very water the reef needs to save.

### What the stores can cover

A second calculation starts with the full 43.6 g of working water and 4.43 g of working carbon per square metre. Each hour the reef fixes what it can to replenish its carbon, subject to available light and water. It stops drawing water for photosynthesis once the carbon store is full. One trial has no intake. Another supplies a steady 140.3 g/m² per Earth day, the earlier requirement at carbon break-even. That quantity is a comparison supply. No weather field in this test guarantees it.

| Near-noon strategy with steady supply | Pay every hour in A | Pay every hour in B |
|---|---:|---:|
| Drift at 10 km | 416 of 519 | 391 of 513 |
| Climb and return | 455 of 517 | 461 of 513 |
| Turn only in strong light while drifting | 475 of 519 | 483 of 513 |
| Keep the leaf at air temperature while drifting | 503 of 519 | 503 of 513 |

A working carbon reserve allows the reef to postpone some photosynthesis during transit. The climb rescued 71 near-noon starts in A and 75 in B, and lost 30 and five respectively that would have succeeded by drifting. With adjustable surfaces, 59 and 92 additional drifts paid their costs and none lost that ability. **Only four of 519 adjustable-surface trials in A and 36 of 513 in B ended with both stores full.** Surviving three days by spending reserves leaves a need to replenish them. With no intake, neither the warm exposed nor the adjustable surfaces covered all 72 hours on any of those drifts.

The same accounting shows why a reef might seek light late in the day. Among the high-latitude evening starts, descending rescued 77 and 64 that drift alone could not sustain. It cost zero and four successful drifts. None of the successful descents in this group ended with its starting carbon reserve restored. A longer evening can buy time to reach a water source or a better light regime.

## How could the smallest organisms stay wet?

A cell with no lifting structure follows the moving air and can settle relative to it. At the [earlier dry settling speeds](aeroplankton.md#does-low-gravity-keep-the-food-together), a 1 µm cell takes about 27 years to fall 5 km in still air and a 10 µm cell about 113 Earth days. Both can be carried between layers much faster by vertical air currents. Neither can count on choosing a favourable layer within hours by settling.

Even in complete shade a drop loses water to unsaturated air. At the reference 10 km temperature of 14.2 °C and pressure of 100.1 kPa, a pure 20 µm drop disappears in about 1.25 seconds at 64% relative humidity, 4.7 seconds at 90% and 48 seconds at 99%. These are the [diffusion and cooling estimates](shade.py) for a free drop in still air. A living cell can seal its surface, retain bound water, tolerate drying or suspend growth. Its survival time cannot be read from these drop lifetimes.

[A study of cloud and clear air](https://bg.copernicus.org/articles/22/1257/2025/bg-22-1257-2025.html) found changes in microbial activity associated with cloud conditions. On a solid surface something else becomes possible. In [Grinberg and colleagues' experiments](https://elifesciences.org/articles/48508), dissolved material that attracts moisture and the pinning of water at surface irregularities sustained microscopic droplets around bacterial aggregates. These observations concern surface survival. They leave open the rate of photosynthesis and division in concentrated solutions.

### How much wet habitat would suffice?

The [earlier replacement calculation](aeroplankton.md#can-a-population-replace-itself) requires active growth for 10.4% of all hours at a 100-day removal time or 22.5% at 30 days. Those values assume the equivalent of 3.6 active Earth days per division, ample nutrients and light while active, and 1% cover by rowing reefs. The table uses the same denominator of **all hours**, and samples the air within 30° of the equator at 10 km. Each row tests a separate condition for activity.

| Warm daylight with this condition | Archive A | Archive B |
|---|---:|---:|
| Local model cloud fraction | 2.15% | 2.84% |
| Relative humidity of at least 95% | 0.54% | 1.88% |
| At least 90% | 1.73% | 4.76% |
| At least 80% | 6.76% | 14.19% |

The model cloud fraction can include cloud inside a grid cell whose mean humidity is below any of these thresholds. Humidity from three-day averages loses short wet spells and can also conceal dry interruptions. The table estimates available habitat by area and time. It cannot establish residence along a particular path. A lineage able to grow at 80% humidity could pass the slower replacement threshold in B and miss it in A. That ability, and the nutrient supply at those times, are unknown.

Consider a life cycle with airborne dispersal between periods growing on wet tree crowns, floating vegetation or sky reefs. Airborne cells grow only in the warm sunlit cloud fraction above. On a host, assume half the hours have light and all those hours allow growth. For an organism that retains the same physical losses in both habitats, the following are minimum fractions of total time on the host, averaged over many cycles.

| Mean removal time | Survival through one round trip per 21-day reference cycle | Time on host in A | Time on host in B |
|---|---:|---:|---:|
| 100 days | 100% | 17% | 16% |
| 100 days | 90% | 23% | 22% |
| 100 days | 50% | 53% | 52% |
| 30 days | 90% | 48% | 47% |

For example, if 90% survive the round trip and removal takes 100 days, about **five days on a reliably wet, lit host per 21-day cycle** could suffice. If that host only permits activity through 40% of its daylight, the requirement rises to 59–61% of the cycle. At the faster removal rate even living on such a host continuously would be insufficient. Actual surface residence could reduce removal or increase grazing. A lineage growing in one place and releasing descendants from it need not make a round trip as an individual.

This suggests a division of habitat worth testing. The sunlit upper surfaces of a reef could fold during the hottest hours. Moist, partly lit recesses around water collectors could support attached communities. Dry dispersal stages might reach the next wet surface in the wind. Whether those sites receive enough light, remain wet, escape consumption and return enough descendants to the air will decide how much of the aerial food web such communities can support.

## Calculation and checks

The [scenario record](shade_scenarios.json) pins the two weather files and seven earlier products. A is `A28_dim5_moon`, B is `A28D_301k_design_l15_snow_s936_settled`. Each contains 120 means at 71.5-hour spacing on a 32 by 64 grid. The [weather reader](sun_paths.py) recovers solar longitude from the first longitudinal harmonic of the cosine of the solar zenith angle and checks the advance against the shared synodic period. The pressure profiles give heights above model sea level using the same hydrostatic calculation as the wind product. Local vapour pressure follows from pressure, specific humidity and the ratio of gas constants. The code interpolates those fields and both wind components to 5, 10 and 15 km, then between heights, grid centres and times during flight.

Launches every fifth record sample eleven latitudes from 70° south to 70° north at H = −60°, −15°, +15°, +60°, +80° and +100°. Paired trials require both paths to stay within the model's latitude grid and 100 m above the interpolated ground at the integration points. The lowest atmospheric level supplies values below its centre. Filtering by terrain changes the counts, especially for descents. Linear interpolation over roughly three Earth days and grid cells of order 170 km cannot restore unresolved weather. The water calculation neglects vertical winds, uses a geometric equinox horizon and omits refraction, depression of the horizon at height, diffuse light, attenuation by clouds and the long [twilight](../aerophytes/photoperiod.md). Sunset here is a change of geometric angle. It need not mean darkness for an organism.

For a horizontal surface let L = max(0, cos φ cos H) before shading. At or above the water triple point the trial gross carbon capacity is πL times 5.48 g/m²/day, giving the earlier mean at a stationary equatorial site. The water cost per gram of carbon scales from 45.96 g at the earlier [cool-leaf reference](../aerophytes/water.md) in proportion to the positive difference between leaf saturation and ambient vapour pressures divided by total pressure. This assumes the same internal carbon dioxide ratio throughout. The calculation neglects closed-surface losses, effects of temperature on carbon chemistry and light saturation. Each vertical trip carries the full earlier 10 km pumping charge of 0.0617 g C/m² as a trial allowance. Rowing costs 0.0184 g C/m²/day. The stores trial spreads the costs evenly, permits water use as it arrives and discards excess. Phosphorus, gas renewal transients and thermal control are unresolved.

The drop comparison balances latent heat against conduction at the surface temperature using the [rain model's transport properties](../../../atmosphere/rain/drops.py). With vapour density difference Δρ at the cooled surface and diffusivity D, the time is ρ_water d² / (8 D Δρ) for diameter d. No dissolved substances, surface barrier or ambient ventilation are present. For the life cycle, weight the two active fractions by time in each habitat. Multiply by the active growth rate, subtract the inherited daily losses and add ln(survival) divided by the cycle length. The reported fraction is where this net rate reaches zero. Uniform sampling of light in each habitat is a trial assumption.

Run `python3 -m research.studies.sky_ecology.shade` with NumPy, SciPy, netCDF4 and the named archives under `/media/projectspace/terluna-research/gcm-runs`. The output in `research/runs/sky_ecology/shade.json` can be compared with the [recorded result](results/shade.json). The [tests](test_shade.py) include a synthetic reversing wind, terrain rejection, storage exhaustion, full and partial light, an independent check of low-density replacement and optional regeneration with `TERLUNA_SHADE_REBUILD=1`. Halving the one-hour step changed the all-launch median final angle differences by at most 0.011°, median paired savings by less than 0.005 percentage points and the all-launch counts covering costs at the reference intake by at most one. This checks integration of smooth interpolated fields. The largest physical uncertainty remains the weather along reachable paths, particularly wetting and removal in the same cloud.
