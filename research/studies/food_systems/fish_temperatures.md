# Unagi and sturgeon in the cooler seas

16 December 2026 · Food systems · [Water temperatures](results/fish_temperatures.json)

**The cooler Moon favours freshwater sturgeon farms. Japanese eels for unagi would benefit from a separate supply of warm water.** A farm on a mild shore could use ambient water for sturgeon and recover heat from a nearby settlement for closed eel tanks. This is a proposal. The available heat, water exchange, oxygen demand and cost at a particular site remain open.

The two coupled climate experiments differ in how much cloud water affects radiation. Both used full shield light, a saline South Pole–Aitken Sea and fresh water elsewhere, with no settlement heating or artificial seasons. Both oceans were still gaining heat. These runs change the assessment of the cooler cases while the adopted atlas and the November food accounts retain their original assumptions.

## Water available to a farm

The table gives area and time means in °C over coupled years 11–20. Surface values average the top 4 m. Six land cells had a mild climate with drier summers under both cloud treatments. Nine distinct freshwater cells share an edge with them.

| Water | Reference clouds | Warmer cloud treatment |
|---|---:|---:|
| All modelled freshwater surfaces | 14.59 | 16.32 |
| Near-side Sea surface | 15.83 | 17.21 |
| Fresh water beside the mild shores | 16.77 | 18.12 |
| Near-side Sea at 98–153 m | 15.00 | 16.22 |
| South Pole–Aitken surface | 11.81 | 13.37 |
| South Pole–Aitken at 623–1,003 m | 6.38 | 6.30 |
| South Pole–Aitken at 1,003–1,618 m | 5.70 | 5.45 |

### Japanese eel

Juveniles grew more slowly at 15 °C than at 20 or 25 °C in a [laboratory comparison](https://doi.org/10.1111/j.1095-8649.2003.00211.x). Near the mild shores, only **3.2% and 12.0%** of area-weighted surface intervals reached 20 °C. A [recirculating tank experiment](https://doi.org/10.3390/ani15162420) held water at 24.4–24.7 °C. Even these relatively warm shores averaged about 6–8 °C below that example. Heating power also depends on water replacement and heat loss. The [food accounts](eel_habitat_hatchery.md#scope-and-evidence) still require nutrient recovery and a reliable supply of captive-bred juveniles called glass eels. The earlier electricity allowance comes from a different farm and cannot price lunar heating.

A warm freshwater tank addresses growth. Replacing each generation also requires a saline hatchery or a working migration route. In the [Japanese eel egg experiment](https://doi.org/10.1111/j.1444-2906.2007.01461.x), eggs hatched at the tested temperatures from 19 to 28 °C and did best at 25–28 °C. Lunar depths of roughly 0.91–1.21 km match the water pressure at the species' Earth spawning depths. Whether the eels need that cue remains open. In the two layers spanning those depths the warmest sampled water was below 8 °C in both runs. The [earlier southern circulation study](../south_sea_ocean/README.md) still had its initial 27 °C at 1,030 m after 50 years. Deep water in the new runs also depends on the assumed starting profiles. Neither estimate establishes the eventual deep temperature.

The southern sea consequently offers little prospect for unassisted spawning at those depths in these runs. The proposed [held seawater lake in hollow 547](eel_habitat_hatchery.md) is a separate, much shallower system. Its thermal profile remains unresolved on this grid. Keep the lake route conditional and retain the saline hatchery as the reference for food production.

### Sturgeon

The [November assessment](sturgeon_habitat_foods.md) placed adult sturgeon in highland lakes and favoured bester, the beluga × sterlet hybrid, for its performance in warm water. In both cooler cases the Near-side Sea itself offers cool fresh water. That removes the thermal reason to restrict farms to highland lakes or to rank bester first across the Moon.

**Siberian sturgeon** are strong candidates for meat and caviar. A [husbandry review](https://journal30.magtechjournal.com/xmysl/CN/10.12160/j.issn.1672-5190.2011.05.032) gives 18–22 °C for best growth. The warmer case brings the mild shores to the lower edge of that range on average. The [Food and Agriculture Organization (FAO) species account](https://www.fao.org/fishery/docs/DOCUMENT/aquaculture/CulturedSpecies/file/en/en_acipenser.htm) describes female maturity at about seven years on temperate farms, irregular maturation across a cohort, cold conditioning for breeding and embryo development at 13–14 °C. That incubation example is one successful regime. Neither age at first harvest nor annual roe yield follows from lunar water temperature alone.

**Sterlet** merit a fresh look in rivers feeding the Near-side Sea. The [Middle Danube action plan, p. 23](https://waterquality.danube-region.eu/wp-content/uploads/sites/13/2023/10/Sterlet-Action-Plan-EN-2023.10.05.pdf#page=23) identifies 12–17 °C as favourable for spawning. Across the Near-side Sea surface, **79.5% and 43.9%** of area-weighted intervals fell in that range. In year 20 alone the shares fell to 70.5% and 28.6%. The sea provides a temperature comparison only. Natural reproduction still depends on a sustained window in an actual river, suitable flow, clean gravel, oxygen, maturation cues and survival of the young. Retain captive stock and hatchery support while those conditions remain untested.

## What a few degrees might change

If local water at the mild shores warmed by 2–3 °C, the two mean temperatures would rise to about 18.8–19.8 °C and 20.1–21.1 °C. This would bring both means within the Siberian sturgeon growth range and reduce the temperature gap for eel farms. If rivers warmed too, some could lose cool spawning periods. This arithmetic assumes a change in **local water**. A given rise in global air temperature need not produce the same change at a shore, in a river or at depth. The comparison leaves the global temperature choice open.

## Evidence and reproduction

The climate study in `research/studies/mediterranean` supplied the coupled archive manifest (`375d5deb`) and the shared shore cells (`4c986908`). The [reader](fish_temperatures.py) verifies both SHA-256 digests, the grid and configuration, each annual ocean series and its salinity diagnostic. The [result](results/fish_temperatures.json) records the digests, cell counts and coastal cell identifiers. Biological sources supplement the [eel](eel_sources.json) and [sturgeon](sturgeon_sources.json) registers. The temperature comparisons use the experimental abstracts, the growth review abstract, the FAO culture profile and the action plan's spawning account.

On GEEKOM, run the following with the reader and the climate study's `shore_weather.json` in the current directory. The control directory names both sibling archives through its manifest.

```sh
python3 fish_temperatures.py /media/projectspace/world-crafting-research/agents/terluna_seasons_20261216_1HZV0aVC shore_weather.json
```

Each case contributes 1,200 intervals of 71.5 hours per cell, archived years 71–80. Surface records are interval means and deeper records are end-of-interval samples. Gaussian latitude weights give each wet cell its share of the selected area. Percentages count time and area together. At depth the Near-side comparison uses 232 full-layer cells, and both southern layers use the same 122 columns reaching at least 1,210 m, including partially filled lower layers. The coarse grid resolves neither individual farm intakes nor river spawning grounds.

On 16 December two reductions on GEEKOM produced byte-identical JSON. The chapter links resolved locally. From the repository root, `make check CHECK_ARGS='--include research/studies/food_systems/test_eel_budget.py research/studies/food_systems/test_blend.py research/studies/food_systems/test_run.py'` passed all 63 food-system tests and the layer check. These checks cover the calculation and its records. Fish performance under lunar gravity remains untested.
