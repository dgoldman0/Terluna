# How long does a coastal district keep the heat?

15 December 2026 · [Heat supply and site](README.md) · [Calculation](transfer.py) · [Results](transfer.json)

**Direct air heating gives the largest temperature rise while the supply continues. A deep lake gives the longest delay after it stops.** On a favourable shore of the Near-side Sea, the air above the district can carry most of the heat away in a few hours. When warming spreads upward according to the saved atmospheric profiles, even direct delivery raises the coolest lunar day and night together by about **1.4 °C**. The district needs 5.9–6.7 °C to reach a mean of 18 °C in that cycle.

The calculation asks how sensitive that conclusion is to mixing. A fixed upper limit of 400 m on the heated layer lets both later model years reach 18 °C. At 450 m both fall short. The lowest two atmospheric levels in the model lie around 300 and 1,150 m, so the weather record alone cannot decide whether a real district could confine the heat that closely.

## A common heat supply

The hypothetical metropolis supplies **138.75 GW of heat** outdoors, half the total for 100 million inhabitants at the middle consumption level. All three routes serve the same 400 km² square, including 300 km² of dry land and a 100 km² freshwater lake. The lake is isolated from the sea and has a 5 m mixed depth unless varied. Heat goes directly into low air across the square, into the upper 20 cm of land, or into the mixed water. This concentrates 347 W/m² of district heat into 463 W/m² of heated land or 1,388 W/m² of heated lake. Each route assumes heat of sufficient temperature at the destination. The cost and feasibility of delivery remain open.

The weather comes from one coastal land cell about 170 km across. The hypothetical lake occupies a small part of that cell. Its influence on the background weather is unknown. The calculation follows changes from an unheated district under identical forcing. It preserves the existing sunlight and the planned location of the summit metropolis. It offers no estimate of changes to regional winter, sea ice or the global climate.

| Continuous supply | Coolest 715-hour cycle | Coldest 71.5 hours | Mean warming during darkness |
|---|---:|---:|---:|
| None | 11.27 / 12.08 °C | 5.45 / 6.31 °C | 0 °C |
| Low air | 12.66 / 13.50 °C | 8.73 / 9.82 °C | 1.75 / 1.74 °C |
| Ground | 12.36 / 13.16 °C | 8.11 / 9.08 °C | 1.35 / 1.34 °C |
| Lake | 11.71 / 12.50 °C | 6.48 / 7.30 °C | 0.53 / 0.51 °C |

Each pair gives the reference cloud treatment first and cloud water estimated from rising air second. Both use the second year after coupling to circulating oceans. The first years, earlier in the adjustment, give coolest cycles of 13.56 / 14.20 °C for direct air heating, 13.25 / 13.88 °C for ground and 12.62 / 13.24 °C for the lake. These alternative weather sequences give a sense of variability. They cannot establish a settled climate. Temperatures apply to the model's estimate of air at surface pressure, with street conditions, comfort and plant requirements unresolved.

## How quickly can the wind remove the heat?

In year 2 the median wind speeds from interval-mean vectors are 0.60 / 0.65 m/s at 10 m and 2.38 / 2.56 m/s at the lowest atmospheric level. Warm air often encounters little resistance as it rises to the next level. The median difference in virtual potential temperature, a measure of buoyancy at a common pressure, is just 0.14 / 0.16 °C between the first two levels. As the district supplies more heat, the calculation allows air at more heights to carry it away.

With direct air heating, the median vertical extent of the temperature increase in that calculation is **3.2 / 3.1 km**. The heat stored in the air divided by its horizontal export gives a residence time of **2.43 / 2.17 hours**. A separate estimate gives about **0.56 / 0.54 hours** for one convective overturn. Three such overturns fit within the residence time in 91 of the 120 reference intervals and 88 of the 120 intervals with cloud water estimated from ascent. There appears to be time for considerable vertical exchange. This comparison cannot establish how far a plume actually rises or how much surrounding air joins it.

| Assumption for direct air heating | Coolest cycle, year 2 |
|---|---:|
| Stop at the lowest model level, about 300 m | 21.26 / 22.07 °C |
| Stop at 400 m | 18.08 / 18.87 °C |
| Stop at 425 m | 17.61 / 18.39 °C |
| Stop at 450 m | 17.21 / 17.98 °C |
| Stop at 500 m | 16.54 / 17.30 °C |
| Stop at 1 km | 13.83 / 14.64 °C |
| Allow warming through the profile, halve every wind speed | 13.28 / 14.19 °C |
| Allow warming through the profile, use the saved winds | 12.66 / 13.50 °C |

The 400 m case also shows the risk of relying on a mean. With constant power and an imposed ceiling, calm periods can become very hot. The highest 71.5-hour means reach 46 / 33 °C, while 50 / 42 intervals still average below 18 °C. A real atmosphere could respond to such heating by breaking through a stable layer or drawing in more air. The 400–450 m comparison identifies the scale to investigate, with very little margin for the reference case. The [earlier 8.1 °C rise](README.md#what-controls-the-result) assumed a fixed product of wind speed and depth of 500 m²/s. Even a 500 m limit allows faster exchange with these winds.

## Where the power goes

Over a repeated year the air, land and lake return to their starting energy. The table accounts for the additional power leaving the district, averaged over the full 400 km². Changes in downward infrared radiation and local condensation are held at zero here.

| Receiver | Carried out in warm air | Extra upward infrared | Carried in water vapour | Heating replacement water |
|---|---:|---:|---:|---:|
| Low air | 342 W/m² | 4 W/m² | 0.7 W/m² | <0.1 W/m² |
| Ground | 211–212 W/m² | 134–135 W/m² | 0.5 W/m² | <0.1 W/m² |
| Lake | 41 W/m² | 63–64 W/m² | 226–227 W/m² | 15–16 W/m² |

The ground reaches about 50 °C at the surface. Heat transferred to passing air competes with infrared emission from the warm surface. Halving or doubling the assumed rate of ground-to-air heat transfer gives coolest cycles spanning 12.18–12.49 °C in the reference year and 12.96–13.30 °C in the other.

The lake reaches **61–62 °C** and loses an extra **31 mm of water per 24 hours**, about **3.1 million m³ per 24 hours** across 100 km². Even in isolation from the sea, the lake loses about 65% of the added heat through evaporation. These temperatures and replacement flows make full delivery a severe test for an open lake. At one tenth of the power, 13.875 GW, peak water temperature falls to 33 °C and extra evaporation to 2.3 mm per 24 hours. The coolest cycle warms by only 0.12–0.14 °C.

The atmosphere's humidity is prescribed. Moistening could change evaporation, buoyancy, condensation and clouds. As an extreme energy test, return all the extra latent heat immediately to the local air and remove the condensate. The coolest cycle then reaches **12.46 / 13.28 °C**. Doubling lake area to 200 km² instead, with the original assumption that vapour escapes, gives **11.79 / 12.57 °C**. Varying the exchange velocity from 1.5 to 6 mm/s changes peak water temperatures from about 74 to 49 °C. The precise lake temperatures are particularly uncertain.

## What lasts until dawn?

A second comparison supplies 138.75 GW only during daylight. All routes receive the same energy for any given weather sequence. The supply stops at dusk for about 357.5 hours. For each cloud treatment the timing below uses the ten complete sequences in year 2 with five light intervals followed by five dark ones. The clock starts at dusk and stops when the district has lost **half the extra heat present at dusk** in the air, soil and water together. The final column averages the last 71.5 hours of those nights.

| Daylight receiver | Median time to lose half | Outdoor warming near dawn |
|---|---:|---:|
| Low air | 3.6–3.8 h | 0.01 °C |
| Ground, 20 cm over 80 cm | 94–98 h | 0.28 °C |
| Lake, 5 m mixed | 132–135 h | 0.35–0.36 °C |
| Lake, 20 m mixed | Over 357.5 h | 0.66–0.67 °C |

The participating depth matters. Reducing the lower soil layer from 80 to 40 cm cuts the time to lose half the stored heat to 32–34 hours. The deep lake carries heat over from earlier cycles. It continues to warm the air late in the night, but much of the stored energy still leaves through evaporation and infrared emission. Actual wind mixing and stratification would determine how much of a lake participates.

**Controlled storage can change the timing independently of the open surface.** In a separate ideal example, a closed store containing the equivalent of 100 km² × 20 m of water cycles over 10 °C. This additional 2 km³ stores 23.26 TWh of heat. It takes heat from the continuous supply by day and returns it evenly to air outlets at night. The remaining heat goes directly into the air throughout. The same 20 m open lake is present in both the shifted and unshifted comparisons. Total heat is unchanged. The ideal store has no losses and the outlets can deliver up to 220 GW.

Nighttime warming increases from 1.75 / 1.74 °C to **2.17 / 2.16 °C**. The coolest cycle gains only 0.05 / 0.08 °C. The coldest interval falls from 8.73 / 9.82 °C to 8.00 / 8.97 °C. Some cold intervals coincide with reduced delivery. If protecting plants is the aim, the local temperature and wind would make better candidates for controlling release than darkness alone.

## Calculation and evidence

The [atmospheric reader](profiles.py) checks all four raw file hashes against [the site record](weather.json), checks the reduction receipts and reproduces the local air temperature and absorbed sunlight at all 480 intervals. It checks annual temperature, pressure, humidity and net infrared against the archived reductions. The lab's A10 correction averages adjacent start-of-interval humidities on records 1–118, counting from zero. The two ends repeat the nearest valid mean for this calculation. [Reader and source identities](profiles.json) accompany the [six-level profiles](profiles.npz).

The [heat calculation](transfer.py) uses the [original supply and air heat capacity](results.json) and the following approximations.

* **Air.** Integrate hydrostatic height from surface pressure using virtual temperature. Compute virtual potential temperature as T(1 + 0.61q) times the pressure fraction raised to −0.286, with T in kelvins and specific humidity q in kg/kg. Let B be the largest increase in this quantity encountered between the lowest level and a given height. For near-surface warming x, the increment at height is max(x − B, 0) in kelvins. Below the first level the increment is x. The profile ends near 7.8 km. This prescribed redistribution conserves added heat when the background changes. It assumes rapid adjustment and approximates temperature increments aloft by their values at surface pressure.
* **Storage and wind.** Each strip of thickness dz adds 1,500 × dz × max(x − B, 0) J/m² to stored air energy. Multiply by local wind speed and divide by the 20,000 m fetch to obtain export in W/m². Use the average of the 10 m and first-level wind speeds throughout the bottom layer. Interpolate speeds aloft. Invert the summed energy to recover x. The magnitude of a 71.5-hour mean wind vector can miss reversals and gusts. Flow through the square sees unheated inflow. The model omits feedback on winds, street geometry and the variation from shore to downwind edge.
* **Overturn time.** Following the velocity scale in [Stull, Practical Meteorology, equation 3.39](https://www.eoas.ubc.ca/books/Practical_Meteorology/prmet102/Ch03-thermo-v102.pdf#page=17), estimate vertical speed as the cube root of g H Q / (1,500 T). Use lunar gravity, the affected height H, positive net added heating Q in W/m² and warmed air temperature T in kelvins. Divide H by that speed. This treats distributed low-level heating as a surface flux and uses the added heat alone. The estimate checks timing independently of the energy integration. Neither a mixing depth nor an entrainment rate was measured.
* **Land.** The dry upper and lower slabs use 2.4 MJ/(m³ K) and 1.8 W/(m K), the snow-free soil values in ExoPlaSim 3.4.2, `plasim/src/landmod.f90`. Conductance between their centres is 3.6 W/(m² K) with an insulated base. Multiply the difference between ground and air warming by 10 W/(m² K) to get the additional heat flux into the air. Calculate the change in blackbody emission relative to the saved surface temperature. The layers and air exchange coefficient are trial choices. Wet soil and vegetation could divert more heat into evaporation.
* **Water.** Use the [storm-water study's bulk flux equations](../storm_water/phase2b.py) with prescribed 3 mm/s exchange velocity for heat and moisture, volumetric heat capacity 4.186 MJ/(m³ K), emissivity 0.97 and albedo 0.07. Recover incident sunlight using land albedo 0.20 and downward infrared from net land infrared plus land emission. A freely evolving unheated lake and its heated counterpart share those inputs, background humidity and pressure. The difference between their sensible heat fluxes enters the air calculation. Extra evaporation removes energy at 2.501 MJ/kg. Replacement water arrives at the unheated lake temperature. The bottom and sides exchange no heat. The calculation assumes a liquid, well-mixed layer maintained at fixed depth.
* **Time.** Each saved year repeats separately until the two lake temperatures, soil anomalies and air energy expressed as warming of 300 m change by less than 0.000001 °C across a year. The input weather stays fixed for 71.5 hours at a time. A 15-minute forward step follows heat exchange. The 20 strips between each pair of atmospheric levels integrate the profile. The inferred response over a few hours reflects the model assumptions within each interval.

### Reproduction

On GEEKOM under the World-crafting research Python environment, run `python -m research.studies.settlement_heat.transfer` from the Terluna root. To rebuild the input from the archived ocean runs, run `python -m research.studies.settlement_heat.profiles` first in a scratch copy with access to the lab readers and compiled wind transform. The [results](transfer.json) contain all 32 trials for each weather year. A null half time denotes continuous supply or a median beyond the night in the daylight-only tests.

Two independent directory copies on GEEKOM reproduced the profiles, manifest and results byte for byte. The final heat calculations took 13–14 seconds each on one CPU thread. Zero input gave zero added warming. The annual energy imbalance was below 0.0000001 W/m² in every trial. Halving the time step and doubling the vertical subdivisions in eight trials per year changed the coolest-cycle and coldest-interval results by less than 0.002 °C and the measured median half times by at most 0.125 hours. [Analytic and record checks](test_transfer.py) cover the wind and storage equations, the source chain and the heat balances.

On 15 December, `make check CHECK_ARGS="--include research/studies/settlement_heat/test_run.py"` passed the layer check, two JavaScript tests and 57 Python tests, including the original heat budget. The research drive holds the two matching calculation logs and the compact inputs and results under `settlement-heat-20261215/`.

## What would change the conclusion?

The principal uncertainty is the amount of air that mixes with heat released near the ground. A local three-dimensional comparison of heated and unheated districts under the same incoming weather could measure the air temperature at human height and the heat passing through the sides and above 400 m. Strong upward transport even during calm periods would weaken the case for an open tropical district. Persistent warmth confined near the surface in both calm and windy conditions would justify testing a complete lunar cycle.

A pilot with one calm and one windy 24-hour period, each with and without direct heating, would take roughly 1.6 hours of machine time on four threads if it matched the [earlier 2 km grid timing](../../../climate/crm/README.md#boxes-on-the-design-climate-the-near-side-sea-and-0-e) of 49 minutes per 48 simulated hours. This estimate excludes implementing the local heat source, preparing the new atmospheric conditions and testing resolution. Ten grid cells across the district would give a first estimate of heat export. Streets and individual outlets would require finer grids.
