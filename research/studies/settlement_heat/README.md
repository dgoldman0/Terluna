# Could a coastal city sustain a tropical district?

15 December 2026 · [Heat budgets](results.json) · [Local weather](weather.json) · [Calculation](run.py)

**The depth of the warmed air changes the answer.** The [comparison of air, ground and lake heating](transfer.md) uses wind and temperature profiles from the same four model years. When heat can spread upward through those profiles, directing half a metropolis's heat into the outdoor air of a 20 km by 20 km coastal district raises its coolest cycle by about 1.4 °C in year 2 under both cloud treatments. Reaching 18 °C in both takes unusually shallow mixing in this calculation. Ground and water can delay heat release, with the longest delay in a deep, isolated lake.

The simpler budget below shows where the possibility comes from. Under the middle of three assumed rates of air exchange, a city of 100 million people could supply enough heat for the district to average 18 °C through its coolest lunar day and night. That result requires delivering 36–41% of the city's entire heat output to the district outdoors. The same budget falls short across the whole city. Stronger exchange rules out even the district.

The calculation tests energy requirements. The air exchange, the fraction of heat available at a useful temperature and its delivery over kilometres remain unknown. The example borrows the summit metropolis's population and density for a coastal comparison. The planned city stays on its summit. Sunlight stays at full available light through the shield. Neither the atlas nor the array changes.

## The coast and the two meanings of warmth

The World-crafting regional comparison of 13 December uses air temperature estimated from the lowest model layer at surface pressure, output 167. Its thermal benchmark follows the coldest-month criterion in [Peel, Finlayson and McMahon, Table 1](https://doi.org/10.5194/hess-11-1633-2007). Here each of twelve complete 715-hour cycles lasts nearly a terrestrial month. We also ask what it would take to keep **every 71.5-hour mean** at or above 18 °C. Shorter cold spells can still occur. Humidity, rainfall, comfort and the needs of particular plants require separate tests.

Both experiments used 1,236.12 W/m² incident flux, 400 ppm carbon dioxide, circulating seas, seawater in South Pole–Aitken and the same warmer deep start in the Near-side Sea. They differ in the amount of cloud water supplied to radiation. The reference retains the original amount and the other estimates it from rising air. The oceans were still adjusting. Each experiment supplies two years from the end of atmosphere year 60.

For each land cell, take the colder of the two second-year coolest cycles, then choose the cell with the highest such temperature. The same cell borders the Near-side Sea on two sides, at 13.84° N, 33.75° W on the rotated climate grid. It spans roughly 170 km. Local shelter and a place to build remain unresolved. Selecting on both second years favours warmth. The first years provide an earlier comparison.

| Cloud water | Year after coupling | Coolest cycle | Mean at night | Coldest 71.5 hours |
|---|---:|---:|---:|---:|
| Reference | 1 | 12.21 °C | 10.98 °C | 6.95 °C |
| Reference | 2 | 11.27 °C | 9.57 °C | 5.45 °C |
| From ascent | 1 | 12.83 °C | 11.49 °C | 7.74 °C |
| From ascent | 2 | 12.08 °C | 10.43 °C | 6.31 °C |

The earlier 5.79 °C shortfall used the warmest location in the ascent experiment alone. Holding the site fixed gives shortfalls of **5.92–6.73 °C** in year 2. A constant temperature increase just large enough to reach the cycle target would leave the coldest interval near **12.2 °C** in both experiments.

## Heat already present and heat redirected

The [settlement estimates](../ways_of_living/README.md) put energy-intensive industry in orbit and assign 1.51–4.52 kW of heat per resident to the Moon. The table uses their middle consumption case and tests a 50% share released usefully into the local surface and air. The rest can leave through water, exhaust above the district or other locations. This is a delivery assumption. The reported heating power refers to thermal energy at the destination.

| Example square | Population per km² | Gross heat from residents' loads | Available at half delivery | Required for the cycle target at middle air exchange, year 2 |
|---|---:|---:|---:|---:|
| Town, 10 km across | 10,000 | 27.8 W/m² | 13.9 W/m² | 475–540 W/m² |
| Tower district, 10 km across | 85,700 | 238 W/m² | 119 W/m² | 475–540 W/m² |
| Metropolis, 50 km across | 40,000 | 111 W/m² | 55.5 W/m² | 120–136 W/m² |
| Receiving district, 20 km across | Within that metropolis | Draws on the whole city | 347 W/m² | 253–287 W/m² |

The metropolis releases 277.5 GW in total. Directing the same 138.75 GW available locally into 400 km² concentrates the heat 6.25 times. The district includes its own sources in that allowance. Heat diverted from the surrounding city ceases to warm the donor area in this accounting. Increasing the routed share might involve grouping heat users, heat exchangers and outlets near the intended district. The exercise sizes no distribution network. Across the low, middle and high consumption cases the half shares would be 75.5, 138.75 and 226.25 GW. The low case falls short at middle air exchange.

### What controls the result

Air flowing through a square of width L metres, at speed U through a mixed depth H, removes heat at a rate per square metre and kelvin of ρ cₚ U H / L. Use a rounded air heat capacity per volume of 1,500 J/(m³ K), appropriate to about 120 kPa and 283 K with the [project air properties](../../../climate/crm/gcm_site.py). For a black surface warming equally with the air under fixed downward infrared radiation, add 4σT³ at the annual ground temperature, about 5.2 W/(m² K). Multiply the sum by the temperature shortfall for the required heat flux.

The three values of U H are sensitivity tests. At 1 m/s they correspond to depths of 100, 500 and 2,000 m. The [older atlas winds](../atlas_round/sand.md) provide a scale for wind speed only. The middle value carries no probability assignment.

Dividing the available heat flux by the middle loss rate gives an equivalent steady rise of 0.17 °C in the town, 1.48 °C in the tower district and 2.74–2.75 °C across the metropolis. Concentrating the same metropolitan supply in the receiving district gives 8.1 °C. These comparisons show how the area and concentration of heat affect the calculation. They hold the surrounding air temperature fixed even where the city would alter its own wind.

| U H | Heat for the whole 50 km city | Heat for the 20 km district | Available from the same source |
|---|---:|---:|---:|
| 100 m²/s | 122–138 GW | 30–34 GW | 139 GW |
| 500 m²/s | 300–340 GW | 101–115 GW | 139 GW |
| 2,000 m²/s | 966–1,097 GW | 368–418 GW | 139 GW |

For the district, **about 618 m²/s** is the largest throughflow that fits the assumed budget in both second years. The quantity to measure is how quickly the warmed air is replaced, including mixing from above. Heating itself may deepen the circulating layer. Excess heat carried upward, changes in evaporation, changed cloud and infrared return, shadows, street geometry, wind direction and the time required for air and soil to warm could all change the answer. The square treats the outflow as fully warmed and omits any warming of inflowing air. The calculation holds these relationships fixed across day and night. It gives no prediction of effects on other regions, snow or freshwater ice.

### Keeping the cold intervals warm

At the middle exchange rate the district needs **94–109 GW on average and 200–214 GW at peak** to lift every 71.5-hour mean to at least 18 °C. It needs no heating in intervals already above 18 °C. The 138.75 GW supply falls short in 31–40 of 120 intervals. With perfect storage, each second year repeated separately, the largest cumulative deficit requires **9.5–13.8 TWh of usable heat**. This assumes unlimited charge and discharge rates, including delivering up to 76 GW above the steady supply, and allows unused heat to leave elsewhere. The [tests](test_run.py) check that a store just below the calculated capacity empties and one just above it covers two repetitions.

## What gardens and paving change

These separate estimates hold incident sunlight and weather fixed. They receive no credit in the city calculations above. The [urban energy balance described by Grimmond](https://centaur.reading.ac.uk/95946/1/Grimmond%20Climate%20of%20cities2021.pdf#page=4) distinguishes incoming energy, evaporation, heating of the air and storage.

* **Untreated ground** supplies the reference. It reflected 20% of sunlight and had no snow in the selected cell. It absorbed 163–164 W/m² on average in year 2.
* **A watered garden** reflecting five percentage points more sunlight and evaporating an extra 0.5 mm per 24 hours would leave about 25 W/m² less for sensible heating and storage. About 14.5 W/m² goes into water vapour. That energy can return where the vapour condenses. The garden assumptions illustrate a possible cooling effect.
* **Darker paving** reflecting 10% instead of 20% over half the area would add about 10 W/m² averaged over the year. It gains energy during daylight. This estimate omits any change in evaporation.
* **Pavement storage** shifts heat in time. Give asphalt and concrete a quarter of the district each, a thickness of 20 cm and a uniform 10 °C usable swing. Using [Heisler and Brazel, Table 2–3](https://www.nrs.fs.usda.gov/pubs/jrnl/2010/nrs_2010_heisler_001rv.pdf#page=8), their combined gross capacity is 0.485 kWh per square metre of district, or 0.194 TWh across 400 km². Released evenly through 357.5 hours of darkness, that gives 1.36 W/m². The material must recharge by day. Soil also stores heat, so only part of this gross capacity could count as an improvement. Walls, foundations and dedicated stores remain separate possibilities.

## Reproduction

Run `python3 -m research.studies.settlement_heat.run` and `python3 -m pytest research/studies/settlement_heat` from the Terluna root. The calculation reads the committed [weather extract](weather.json) and [settlement product](../ways_of_living/results/ways_of_living.json). The [results](results.json) identify the code, shared radiation constant, inputs and units.

To check the extract, run `python3 -m research.studies.settlement_heat.extract` first with the research drive mounted. [The reader](extract.py) takes World-crafting revision `bb1abdd`'s `lab/validation/open_moon_regional_warmth.json` from the neighbouring checkout and checks all eight source arrays against its SHA-256 records. It compares the ground fields between readers and reproduces each independent land maximum before selecting a common cell. Sun direction defines nighttime within 90° of local midnight. The model's shorter extrema are retained separately from the interval means.

Both JSON files reproduced byte for byte on 15 December. `make check` passed the layer and historical provenance checks and all nine selected tests, including seven for this study. These checks cover the inputs and arithmetic. No urban atmosphere or heat network was simulated.
