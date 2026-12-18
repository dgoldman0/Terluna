#!/bin/bash
set -eu
umask 077
export TMPDIR="$PWD/tmp" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
name=$1
shift
test ! -e "$name.log"
exec > "$name.log" 2>&1
trap 'echo $? > "$name.exit"' EXIT
date -u
nice -n 10 /media/projectspace/world-crafting-research/venv/bin/python3 -Bu "$@"
