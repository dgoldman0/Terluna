#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
umask 077
tag=$(basename "$PWD")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
while ! awk '{exit !($1+18<=28)}' /proc/loadavg || ! awk '/MemAvailable/ {exit !($2>37000000)}' /proc/meminfo; do
    sleep 30
done
test "$(df --output=avail -BG . | tail -1 | tr -cd '0-9')" -gt 140
for label in reference ascent; do
    test ! -e "$label.log"
    cmp extend.py "../${tag}_${label}/extend.py"
done
for label in reference ascent; do
    (
        code=0
        dest="$(dirname "$PWD")/${tag}_${label}"
        TMPDIR="$dest/tmp" bash "$dest/stage.sh" extend.py "$label" extend > "$label.log" 2>&1 || code=$?
        echo "$code" > "$label.exit"
        exit "$code"
    ) &
done
wait
for label in reference ascent; do test "$(cat "$label.exit")" = 0; done
date -Is > finished
