#!/bin/bash
# Start from a fresh copy of this directory in the GEEKOM agents area.
set -euo pipefail
cd "$(dirname "$0")"
umask 077
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$PWD/tmp"
python=/media/projectspace/world-crafting-research/venv/bin/python3
test "$(df --output=avail -BG . | tail -1 | tr -cd '0-9')" -gt 115
nice -n 10 "$python" -u experiment.py stage
# Three independent jobs at most, each with eight atmosphere ranks and one ocean process.
batch() {
    local n=$# name code
    while ! awk -v extra="$((9*n))" '{exit !($1+extra<=28)}' /proc/loadavg ||
          ! awk '/MemAvailable/ {exit !($2>42000000)}' /proc/meminfo; do
        test ! -e STOP
        sleep 20
    done
    test ! -e STOP
    for name in "$@"; do
        (
            code=0
            nice -n 10 "$python" -u experiment.py "$name" > "$name.log" 2>&1 || code=$?
            echo "$code" > "$name.exit"
            exit "$code"
        ) &
    done
    wait
    for name in "$@"; do test "$(cat "$name.exit")" = 0; done
}
batch bare natural ice
batch snow deep ice_deep
date -Is > finished
