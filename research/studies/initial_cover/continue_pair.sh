#!/bin/bash
# Run two continuations in parallel. Give the first and last atmospheric output years.
set -euo pipefail
umask 077
cd "$(dirname "$0")"
first=$1
last=$2
[[ $first =~ ^[0-9]+$ && $last =~ ^[0-9]+$ ]]
(( first >= 81 && last >= first ))
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$PWD/tmp"
python=/media/projectspace/world-crafting-research/venv/bin/python3
test "$(df --output=avail -BG . | tail -1 | tr -cd '0-9')" -gt "$((115+2*(last-first+1)))"
if (( first == 81 )); then nice -n 10 "$python" -u continue_pair.py stage; fi
while ! awk '{exit !($1+18<=28)}' /proc/loadavg ||
      ! awk '/MemAvailable/ {exit !($2>32000000)}' /proc/meminfo; do
    test ! -e STOP
    sleep 20
done
test ! -e STOP
for name in natural snow; do
    (
        code=0
        nice -n 10 "$python" -u continue_pair.py "$name" "$first" "$last" > "$name.$last.log" 2>&1 || code=$?
        echo "$code" > "$name.$last.exit"
        exit "$code"
    ) &
done
wait
for name in natural snow; do test "$(cat "$name.$last.exit")" = 0; done
date -Is > "finished.$last"
