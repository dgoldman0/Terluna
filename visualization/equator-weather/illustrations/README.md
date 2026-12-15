# Equatorial clouds and a storm from the ground

The 24 November 2026 illustrations are stored under `visualization/equator-weather/2026-11-24/` on the Terluna research drive. [The archive checksums](archive.sha256) identify the original files. The examples come from individual CM1 simulations and describe conditions at particular times and places. The lunar cloud profile and the storm come from different experiments.

| File in the archive | What it shows | What can be reproduced |
|---|---|---|
| `noon-cumulus-profile.png` | A liquid cloud over land in the original two-dimensional equatorial ring, 56 Earth minutes after local noon | The [profile check](../tests/test_illustrations.py) recovers the five cloudy cells and the labelled values. The original plotting script is unavailable. |
| `cumulus-earth-moon.png` | The same cloud beside an early cloud in the Earth supercell simulation, at a common physical scale | [The comparison script](cumulus_comparison.py) draws the native grid cells. The simulations differ in grid spacing and forcing, so the pair cannot isolate the effect of gravity. |
| `illustrations/equatorial-storm-projection.png` | A structural guide to storm 55 in a three-dimensional equatorial land box | [The projection script](storm_projection.py) traces rays from a chosen observer through the saved volume. The colours and opacity help show the structure. |
| `illustrations/equatorial-storm-lighting.png` | A second guide from the same viewpoint | The same script estimates shading and haze using the optical comfort study’s sky and optical properties. Brightness, particle cross sections and ground texture are illustrative. |
| `illustrations/equatorial-storm-from-the-ground.png` | An artist’s interpretation based on the structural guide | The [original record](equatorial-storm-view.json) preserves the camera, geometry, source hashes and ImageGen prompts. The exact image survives in the archive. |

The two cloud plots use output 439 of `ring` at model day 54.75, in the earlier design with 5% dimming. The chosen column is 721 counting from zero. Its cloudy cell centres extend from 13.8 to 16.1 km, with air at +7.7 °C at the top. The 0 °C crossing lies at 25.3 km by interpolation between adjacent levels. The Earth example uses output 3 of `supercell_elec`, row 61 and column 56 counting from zero, 600 seconds after the start. Both plots use a cloud liquid plus ice threshold of 0.01 g/kg.

The storm guides use output 272 of `box_0e_elec_corrected_storms_first`. At that instant the highest cell centre meeting the threshold for **all** water particles was 97.8 km above ground, with snow supplying most of the mass. Counting cloud liquid and cloud ice alone gave 77.8 km. The [tracked storm](../../../climate/results/crm/storms_box_0e_elec_corrected_storms_first.json) is entry 55 counting from zero.

## Checking the originals and rebuilding the three calculated images

Run these commands at the repository root. The simulations remain in `climate/crm/runs/` on the research drive. The readers accept raw snapshots and their losslessly compressed `.zst` copies. The scripts check the SHA-256 digests of the uncompressed snapshots. [The input checksums](inputs.sha256) cover the grids, case records, output layouts, surface maps, storm tracks and two sky inputs. The archive keeps copies of those two sky files under `optics/` in case the local copies in `research/runs/optical_comfort/spherical/` need restoring.

```sh
source_dir=visualization/equator-weather/illustrations
archive=/media/projectspace/terluna-research/visualization/equator-weather/2026-11-24
output=research/runs/equator-weather
(cd "$archive" && sha256sum -c -) < "$source_dir/archive.sha256"
sha256sum -c "$source_dir/inputs.sha256"
python3 -m pytest visualization/equator-weather/tests
python3 "$source_dir/cumulus_comparison.py"
python3 "$source_dir/storm_projection.py"
cmp "$archive/cumulus-earth-moon.png" "$output/cumulus-earth-moon.png"
cmp "$archive/illustrations/equatorial-storm-projection.png" "$output/illustrations/equatorial-storm-projection.png"
cmp "$archive/illustrations/equatorial-storm-lighting.png" "$output/illustrations/equatorial-storm-lighting.png"
```

The archive preserves both original scripts under `originals/`. The versions here check the selected inputs and write to the ignored output directory. All three rebuilt PNGs matched the originals byte for byte with the readers at Terluna revision `bf91818a`, Python 3.13.7, NumPy 2.3.3, Matplotlib 3.10.6, SciPy 1.16.2 and Pillow 11.3.0. Other plotting libraries or font versions can change the encoded files.
