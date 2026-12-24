#!/bin/bash
# The count of one gap (#1326): tune the base grid, then the midpoints the cells ask for, until none is new. From
# solver/inner_stokes. Resumable: a point with a record in D/gapN/g_grid.jsonl is not computed again.
#   bash gap_loop.sh N D SEED.jsonl [PROCS] [CPU_LIMIT] [RATE]
# N the gap (gap_count.py), D the folder of the run (D/gapN/...), SEED.jsonl a grid whose records start the tunes (its
# point records sit beside it, as third_zero.py points reads them). RATE is --num_rate: the integrator's steps are cut
# to (row-sum norm of the linearization) * h <= RATE; 2 (the old default) costs 20000 steps on a start whose harmonics
# are 1e-5 off at w/w_inf 2.65 (arc_sing.py), 200 costs 300 with the same r1 to 25 digits.
N=${1:?gap}; D=${2:?folder}; SEED=${3:?seed grid}; PROCS=${4:-5}; CPU=${5:-360}; RATE=${6:-200}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
PY="nice -n 10 ${PYTHON:-python3}"; G=$D/gap$N; mkdir -p "$G/pts"; touch "$G/g_grid.jsonl"
[ -s "$G/list.txt" ] || $PY gap_count.py list --gap="$N" --out="$G/list.txt"
for round in 0 1 2 3 4 5 6; do
  $PY - "$G" <<'PY'
import json, sys
g = sys.argv[1]
done = {(round(float(r['A']), 9), round(float(r['w']), 9)) for r in map(json.loads, open(g + '/g_grid.jsonl'))}
new = [l for l in open(g + '/list.txt') if tuple(round(float(x), 9) for x in l.split(',')) not in done]
open(g + '/list.txt', 'w').writelines(new)
PY
  echo "== gap $N round $round: $(wc -l < "$G/list.txt") points $(date -u +%H:%M:%S)"
  if [ -s "$G/list.txt" ]; then
    $PY third_zero.py points --seed="$SEED" --grid="$G/g_grid.jsonl" --list="$G/list.txt" --out="$G/g_grid.jsonl" \
      --dir="$G/pts" --procs="$PROCS" --cpu_limit="$CPU" --max_move=0.05 --rho=0.12 --M=3 --h_lin=1e30 --prec=128 \
      --num_tol=1e-22 --num_n=20 --num_rate="$RATE"
    rc=$?; echo "points exit $rc"
    [ "$rc" = 0 ] || exit "$rc"
  fi
  $PY gap_count.py cells --dir="$D" --need="$G"; echo "cells exit $?"
  cp "$G/need$N.txt" "$G/list.txt"
  [ -s "$G/list.txt" ] || break
done
echo "== done gap $N $(date -u +%H:%M:%S)"
