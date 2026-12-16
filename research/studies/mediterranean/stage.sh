#!/bin/bash
# Use a new directory per case. Preserve the archived experiments exactly.
set -euo pipefail
umask 077
cd "$(dirname "$0")"
tag=$(basename "$PWD")
[[ "$tag" == terluna_seasons_* ]]
agents=/media/projectspace/world-crafting-research/agents
[[ "$(dirname "$PWD")" == "$agents" ]]
test "$(df --output=avail -BG . | tail -1 | tr -cd '0-9')" -gt 140
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
for label in reference ascent; do
    src="$agents/near_sea_20261213_ShFLWBjU"
    if [[ "$label" == ascent ]]; then src="$agents/cloud_seas_20261213_91xRDxyk"; fi
    dest="${agents}/${tag}_${label}"
    mkdir "$dest"
    mkdir "$dest"/{tmp,runs,reduced,weather}
    cp -a "$src"/{air2,marine,sea-marine,fingerprints3,map.npz,*.py,stage.sh,protocol-near.md} "$dest/"
    cp -a "$src"/runs/basin "$dest/runs/"
    cp -a "$src"/weather/basin.0006[12].{json,npz} "$dest/weather/"
    cp -a "$src"/reduced/basin.0006[12].npz "$dest/reduced/"
    cp extend.py "$dest/"
    (cd "$dest"; export TMPDIR="$PWD/tmp"; bash stage.sh extend.py "$label" check)
done
