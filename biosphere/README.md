# Biosphere

The [accepted companion seed](../ensemble/papers/74a946e2-8f98/seed-02.md) owns biological viability, human biological requirements, ecology and biogeochemical persistence across the whole Moon.

## Executable requirements models

[long_night.py](long_night.py) now provides two bounded calculations:

- Periodic carbon reserves: cycle-integrated surplus and the maximum cumulative deficit determine the minimum reservoir capacity for a prescribed production/demand cycle. The necessary-and-sufficient condition is proved under its model assumptions in [findings](../research/findings.md), with an O(N) implementation tested against exhaustive searches.
- Mixed aquatic oxygen: production, respiration, exchange and a finite concentration ceiling are balanced exactly for each interval. Outgassing and unmet aerobic demand are reported explicitly. A mathematical periodic state can still fail the selected concentration or demand criteria.

Trait rates, suppression, Q10, exchange coefficients, dissolved-oxygen ceiling and thresholds are hypothetical inputs. Units and every parameter are recorded. The models identify requirements; their outputs are not survival, health, reproduction, nutrient-cycle or ecosystem evidence. Excess carbon is unallocated surplus, not proven growth. The temperature/irradiance interface demonstrates how a climate trace alters these requirements; tissue injury remains unmodelled there, and light saturation is in the canopy model below.

[Results](../research/studies/environment_screens/results/) include 180 carbon cases, 20 oxygen cases and 18 climate-to-carbon demonstrations. Species-level calibration and long-night experiments are the next evidence step.

## Canopy photosynthesis

[canopy/](canopy/README.md) follows the illumination domain's clear-sky light at the
ground into a plant canopy by wavelength: PROSPECT-D leaves, sunlit and shaded leaves
layer by layer, and the C3 leaf model of the CO₂ study with light-limited electron
transport. At the equator, with a leaf area index of 5, the Moon's canopy absorbs 35%
fewer photons over the cycle than the same canopy under Earth's clear sky and fixes 18%
more carbon (11% more at equal CO₂): its diffuse sky spreads the light over leaves that
can use it. Through the 354-hour night the leaves alone need a store of 33 g C per m² of
ground, thirty times an Earth night's. [plant.py](canopy/plant.py) follows the whole plant
through the cycle, with the chosen climate's temperatures and the long twilight of the
Moon's tall sky, which leaves only 254 of the 354 night hours dark at the equator and 120
at 60°. Every evergreen way through the night closes its carbon budget; idling at a
quarter of the daytime upkeep cuts the store from 49 to 11 g C per m² of ground, while
regrowing the canopy every cycle leaves a tenth of the growth or none. With water ample,
each 1% of light taken costs 0.46–0.65% of its photosynthesis and 0.56–1.1% of its growth
([light_response.py](canopy/light_response.py)). Stomata, water,
acclimation to continuous light, full sugar stores and whether leaves survive weeks of
darkness are not yet in it. [fruit.py](canopy/fruit.py) designs fruit for the lunar
day on that plant, with the fruit's developmental program as the design variable. A
7.5 kg fruit whose program fits one sunlit half (about 200 degree-days at the equator,
a third of today's watermelon's) is set at sunrise and ripe at sunset. It fills at up
to 0.9 kg a day on the daylight surplus and never draws on the night store. With 60%
of the plant's new tissue going to fruit, the stand yields 3.6 kg per m² every lunar
cycle, 47% more than the same stand on Earth. The plant keeps enough growth to rebuild
its canopy every 2.4 cycles, and its store stays at 49 g C per m². Today's watermelon
takes 45 days, lives through a night, and needs a store of 122 g C per m² to reach
full size.

## Ecology of the lunar cycle

The [ecology register](../research/studies/lunar_cycle_ecology/README.md) collects the
design ideas built on these models: plants for the long night and the long day, the
day fruit, the warm night's food web, plains of storage organs and forests of fruit,
and the nutrient and mineral cycles, including a sea-to-forest migrant cycle. Each idea
is set against the models and the literature, and the register recommends which to
carry forward.

## Ecology of the Open Moon

[ecology/](ecology/README.md) gathers what the project's results already imply for the Open Moon's living world,
with a first screen of the committed products and a reading of the literature. Under the titania stack no vertebrate
makes vitamin D from sunlight, a bee's UV receptor catches 7% of Earth's light and sunlight disinfects at 1–6% of
Earth's rate. With no OH in the air, methane lives for centuries and settles near 20 ppm at central rates, and N2O
has no sink. Pollen stays aloft for weeks at lunar gravity. Molybdenum may limit nitrogen fixation before nitrogen
does. The variety of biomes comes from water and light, since no natural ground freezes.

The [sky-ecology study](../research/studies/sky_ecology/README.md) gives a sky of aerophytes its food web, tenants
and phosphorus: what the sky's production feeds, how much life a body carries and how fast a load may land, and how
the sky's phosphorus cycles and reaches the land. Its [guards and symbioses
analysis](../research/studies/sky_ecology/symbioses.md) gives a sky reef's defence to several species sharing the
work, with the response distances and the shared food each needs. Which mixtures persist is open.

The [foraging study](../research/studies/sky_ecology/foraging.md) compares drifting and steering across humid air and surface water. A reef can preserve its carbon by following moisture. Particle collection could supply phosphorus in a dense plankton layer if the reef's broad face can collect during a climb. The [air quality inputs](../research/studies/sky_ecology/foraging.md#what-to-carry-into-the-air-quality-study) preserve dry physical sizes and concentrations for later exposure work.

The [living-sail note](../research/studies/aerophytes/sail_biology.md) gives a sky reef excitable and contractile
tissue with its photosynthetic colonial growth, as the author allowed: a lasting support system carries replaceable
sails, each with its own sensing and control. It compares permanent and seasonal sails and partners, and computes
signal times, fluid pressure and renewal; one sail tested for stability decides how far a reef steers.

## Remaining biological work

[A heavy, feather-footed lunar chicken](ecology/lunar_chicken.md) preserves a
proposed hybrid and the open questions about mobility, comfort, laying and
hatching under lunar gravity.

The wider portfolio retains soils, aquatic communities, detrital/subsurface habitats, varied plant architectures, aerial exchange and human developmental requirements. Nutrient compartments, ecological interactions, plant hydraulics, structural support and complete life cycles still need separate models and empirical tests. Megaforests remain one candidate within this scope.

For aquatic communities, the food study's [aquatic foods](../research/studies/food_systems/aquatic_novelty.md) set out founders bred from Earth stock for the waters, with the breeding and trials that would test them.

Run `python -m pytest biosphere` and `python -m research.studies.environment_screens.run` from the root. Provisional research sources and their actual access status are in [environment_sources.json](../research/studies/environment_screens/sources.json); older sources and archives remain linked through [archive_status.md](../research/archive_status.md).

## Living water

[living_water/waters.json](living_water/waters.json) holds design guesses of what
the Open Moon's seas carry, for optical studies, labelled as guesses with a best
value and a range each: chlorophyll, coloured dissolved organic matter and
suspended fines for a nutrient-poor open sea, a productive coast and a river
mouth, and how much greener a sea is at dusk than at dawn after the 15-day day.
The fines are developed soils' weathered and biologically worked particles, with
the optics of Earth's coastal non-algal particles; the Apollo soils stay as
raw-regolith comparisons. Earth's waters are the reference and engineered life a
design variable. The
[sea appearance study](../research/studies/sea_appearance/README.md#the-waters-colour)
gives their colours.

