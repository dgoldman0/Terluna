# How long does initial ice or snow keep a northern basin cool?

16 December 2026 · [Paired temperatures](initial_cover.json) · [Run records](cover_inputs.json) · [Starting climate](../mediterranean/README.md)

**The ice kept the surface of Lake Rozhdestvenskiy colder for the whole model year. Very little of that cooling reached the surrounding air.** In six continuations of the same warm climate state, we kept or removed the lake ice and varied the snow on the shore. With the same starting snow in each pair, ice cooled the lake surface by **1.22–1.24 °C** on the annual average. The effect remained visible in every model month. The top four metres of water cooled by just **0.03–0.05 °C**.

Compared with the run that began bare, keeping the existing ice and shore snow cooled the combined surface by **0.37 °C** over the year. This average covers 65,622 km², about 35% of it lake. The lake surface was 1.21 °C cooler, the shore surface 0.08 °C warmer and the air over the whole area 0.01 °C warmer. At that scale the air difference is hard to distinguish from weather variability.

**[The ten-year follow-up](persistence.md) found a temporary advantage.** The lake that retained its original ice kept a patch through year 27. When both shores began with the same snow, that lake cleared completely about 2.8 model years after the one that rebuilt its ice from open water. Both ended year 29 ice-free, though thin ice still formed and snow accumulated on shore. The six starting conditions below cover year 20 alone.

## How much ice survived?

The existing ice averaged **1.30 m** across the lake. At the end of the year the three runs that kept it averaged **1.05–1.09 m**. Five of eleven cells met the ice-cover threshold at the start. Five cells retained some ice at every observation in all three runs. The runs that began with open water also formed ice. Their lake means peaked at 12.6–13.7 cm and ended at **1.8–2.5 cm**. None of their cells reached the model’s ice-cover threshold in the interval records. The same climate could therefore sustain much of the existing ice for a year while rebuilding very little from open water.

The exposed surface began at −2.82 °C with ice and 0 °C without. A solid surface can cool below the freezing point while the water underneath stays near it. The ice also changed how much sunlight the lake absorbed. With the shore initially bare, mean surface reflectivity rose from 0.069 to 0.309 and net absorbed sunlight fell from 17.22 to 14.97 W/m². Across the three pairs with matched shore snow, the surface cooling averaged 1.49–1.70 °C in the first month and **0.86–1.16 °C in the final three months**.

## How far did the cooling extend?

Annual differences are in °C. **Positive numbers mean cooler with the indicated cover.** Each single-cover comparison holds the other starting cover fixed. The combined surface and regional air include the lake and the neighbouring land.

| Starting cover changed | Lake surface | Liquid water | Shore surface | Combined surface | Regional air |
|---|---:|---:|---:|---:|---:|
| Existing ice and snow together, against a bare start | +1.21 | +0.03 | −0.08 | +0.37 | −0.01 |
| Keep ice, bare shore | +1.22 | +0.03 | +0.02 | +0.44 | +0.03 |
| Keep ice, existing shore snow | +1.24 | +0.03 | −0.06 | +0.39 | +0.02 |
| Keep ice, deep shore snow | +1.22 | +0.05 | +0.25 | +0.59 | +0.16 |
| Keep shore snow, open lake | −0.03 | −0.01 | −0.02 | −0.03 | −0.03 |
| Keep shore snow, icy lake | −0.01 | −0.01 | −0.11 | −0.07 | −0.04 |
| Set deep snow, open lake | −0.01 | −0.01 | −0.02 | −0.02 | −0.06 |
| Set deep snow, icy lake | −0.01 | 0.00 | +0.21 | +0.13 | +0.07 |
| Ice and deep shore snow together, against a bare start | +1.21 | +0.03 | +0.23 | +0.57 | +0.10 |

The largest annual air cooling from keeping the ice was 0.16 °C with a deep snowpack. In the same pair the air over distant land at matching latitudes cooled by 0.18 °C. With the bare shore or the existing snow the regional air cooled by 0.02–0.03 °C. Weather evolved differently around the world in each run. The distant comparison illustrates its scale and cannot isolate the local contribution. Each case follows one weather history.

## Where the extra shore snow lasted

With no initial lake ice, adding 50 mm of snow water equivalent cooled the shore by 0.63 °C in the first month. With ice present the cooling was 0.53 °C. The existing snowpack, averaging only 2.20 mm at the start, had already dwindled to under 0.1 mm in the third 71.5-hour interval.

In the two deep cases the shore averaged 4.27–4.35 mm between hours 214.5 and 286, roughly Earth days 9–12. That average conceals a strong geographic difference.

| Shore location on the model grid | Area share | First interval below 1 mm after starting with 50 mm |
|---|---:|---|
| Eight cells at 80.27° N | 90.3% | All eight passed below 1 mm within 15 Earth days in both runs. |
| Two cells at 85.76° N | 9.7% | With ice, one passed below 1 mm on days 45–48 and the other on days 128–131. Without ice the corresponding intervals were days 101–104 and 155–158. |

The two more northerly cells still held 37–44 mm around days 9–12. They lost that advantage at different times. The snow cleared sooner in the run with initial lake ice. This pair gives no evidence that the ice preserves the shore snow. In both deep cases the entire shore was snow-free in the same interval that the last cell passed below 1 mm. The two cases with the existing snowpack reached that point around days 9–12. Fresh snow later accumulated in every case.

## Limits on a warmer design

The undisturbed run averaged 10.93 °C globally in year 20. Water below 243 m was still gaining 11.24 W/m² of water area. The [continuation](persistence.md#why-the-comparison-ended-at-year-29) found that the lake ice in the two cases with the same natural shore snow converged while the wider climate was still warming. These runs do not test an additional 2–3 °C of global warming, a permanent ice cap or an effort to manufacture ice. They give no basis for counting on an initial snowpack to keep the surrounding region several degrees cooler.

## How the comparison works

The [twenty-year experiment](../mediterranean/README.md) began with a global mean surface temperature of 11.52 °C, no ice on the water, and snow on 3.33% of land. The same shore already held 1.84 mm of snow water equivalent. That start came from an earlier atmosphere calculation with a mixed surface ocean. The later decline in ice volume followed growth in the coupled model.

For this test we took the state immediately before coupled year 20 under the warmer cloud treatment, which estimates cloud water from rising air. At that point the lake held substantial ice, surface water stood at 0 °C and neighbouring land ranged from −5.3 to −3.7 °C. This choice tests the value of an existing cover during ongoing warming. The previous nineteen years of cooling and warming remain in the ocean, soil and atmosphere in every case.

We used all eleven cells of Rozhdestvenskiy, freshwater basin 112, and the ten land cells that share an edge with it. The 64 × 32 climate grid assigns the lake 22,879 km² and the adjacent land 42,743 km². World-crafting’s freshwater ice study (`world-crafting-lab` at `456f8db`, `lab/design/open_moon_freshwater_ice.md`) gives 14,126 km² on the finer basin map. Large cells limit what we can say about individual coves, drifts or a settlement. Ice stays in its own cell while the water circulates.

The [restart editor](experiment.py) crossed two lake states with three shore states.

| Shore at the start | Expose the lake water | Retain the lake ice and snow on it |
|---|---|---|
| Remove the shore snow | `bare` | `ice` |
| Keep the existing snow, 2.20 mm on average | `snow` | `natural` |
| Set the snow to 50 mm everywhere on shore | `deep` | `ice_deep` |

Snow amounts are the depth of water released by melting. The 50 mm case places 50 kg of snow per square metre in total. It tests a deliberately large snowpack. Snow stored on the ground says little about the form in which precipitation reached it.

Removing lake ice exposes the water already at freezing, so the exposed surface temperature changes immediately. The editor also resets the ice fields, snow on ice and associated surface reflectivity, roughness and moisture availability. On land it sets snow storage and its temperature, reflectivity and moisture availability. The air above, liquid water, currents, underlying soil and all locations outside the test area begin unchanged. The intervention changes frozen mass and stored energy. We did not return the removed ice or snow as meltwater or compensate for its heat content. After the restart the models evolved freely. The calculation measures the combined consequences of that initial difference, including insulation, reflection and phase changes. It cannot assign the cooling to reflection alone.

ExoPlaSim and the circulating MITgcm ocean exchanged fields every half hour for 17,160 steps. All six cases used the same full shield light of 1,236.12 W/m², 400 ppm carbon dioxide, bare land reflectance 0.20, and practical salinity 35 in South Pole–Aitken with fresh water elsewhere. No array modulation, extra warming or settlement heating entered the test.

The [analysis](run.py) weights cells by area. It averages ten 71.5-hour records per model month and twelve months per year (357.5 Earth days). These calendar bins differ slightly from the local solar day. The lake surface includes the exposed ice. Water temperature comes from the upper four metres of liquid. Air temperature is the lowest atmospheric layer extrapolated to surface pressure (diagnostic 167). The distant comparison uses land at the same two grid latitudes, from 90° to 270° east in model coordinates, weighted to match the latitude shares of lake and shore together.

Mean ice thickness includes all eleven cells. We also check the ice at roughly 16-hour intervals and both exact endpoints. The model counts a cell as ice-covered when its ice fraction reaches half. Thin ice can fall below this threshold. Snow persistence uses 71.5-hour means and the endpoints. A site can receive fresh snow during an interval, so these samples cannot trace the original snow crystals.

## Reproduction and checks

The [input record](cover_inputs.json) identifies both model executables, initial states, archived drivers and raw outputs. The [regional fields](regional.npz) include the original coupled start and the six tests. From the Terluna root, regenerate the [results](initial_cover.json) and the [comparison page](../../../visualization/initial-cover/build.py) with

```sh
python3 -m research.studies.initial_cover.run
python3 visualization/initial-cover/build.py
```

Open `research/runs/initial_cover/comparison.html` locally. It displays all nine comparisons and embeds the source digests. The generated page stays outside Git.

The raw archive is on GEEKOM under `/media/projectspace/world-crafting-research/agents/terluna_cover_20261216_mS1pXlmB`. The [parent manifest](../mediterranean/coupled_seasons.json) identifies the earlier coupled years. For a fresh physical replay on GEEKOM, copy `experiment.py`, `launch.sh` and `extract.py` to a new `terluna_cover_*` folder in that agents directory. The [launcher](launch.sh) reads the parent archives named in the restart editor. From the new folder run `bash launch.sh`, then `/media/projectspace/world-crafting-research/venv/bin/python3 -B extract.py reduced_cover` with one numerical library thread. The [extractor](extract.py) checks the starts, shared configuration, ocean budgets and untouched replay before writing the regional fields and input record. The study stores the archive’s `regional.npz` under its original name and its `inputs.json` as `cover_inputs.json`, both byte for byte. A new run has its own directory, timing and receipts. Compare physical fields across replays.

All six runs completed in two batches on GEEKOM in 15 minutes of elapsed time. The untouched case reproduced the archived atmospheric output, final restart, ice record, ocean exchange, ocean restart and weather fields byte for byte. Across the six runs, absolute ocean heat residuals stayed below 0.000064 W/m², water residuals below 9 × 10⁻²⁰ m/s and relative salt errors below 9 × 10⁻¹². These checks cover evolution after each prescribed change of state.

The [study tests](test_initial_cover.py) cover restart changes, cell selection, snow persistence, the replay, weighting and full reconstruction. An independent calculation from the fields reproduced all 216 temperature differences for lake, shore and combined area to within 0.0000005 °C. The [viewer test](../../../visualization/initial-cover/test_initial_cover_viewer.py) checks the data and hashes embedded in the page. Chromium checks at widths of 390 and 1,040 pixels matched the nine comparisons, cover readings and 432 plotted values at each size to their displayed precision.

On 16 December, `make check CHECK_ARGS='--include research/studies/mediterranean/test_seasons.py research/studies/mediterranean/test_shore_weather.py'` found no layer violations in 2,106 files. All six study tests and ten parent weather tests passed. The separate check `python3 -m pytest -q visualization/initial-cover/test_initial_cover_viewer.py` passed as well.
