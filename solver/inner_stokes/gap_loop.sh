#!/bin/bash
# The count of one gap (#1326): tune the base grid, then the midpoints the cells ask for, until none is new. From
# solver/inner_stokes. Resumable: a point with a record in D/gapN/g_grid.jsonl is not computed again.
#   bash gap_loop.sh N D PROCS CPU_LIMIT SEED.jsonl [SEED.jsonl ...]
# N the gap (gap_count.py), D the folder of the run (D/gapN/...), the SEEDs grids whose records start the tunes (their
# point records sit beside them, as third_zero.py points reads them). Each point is started from hf_points.py's
# prediction of B3, C3: third_zero.py points' linear start leaves the inner solution 1e-5 off at w/w_inf 2.65, which
# grows it to D 1e5 at 3.05, where the first evaluation is wrong and Newton diverges (hf_arc_sing.py).
N=${1:?gap}; D=${2:?folder}; PROCS=${3:-5}; CPU=${4:-360}; shift 4
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
PY="nice -n 10 ${PYTHON:-python3}"; G=$D/gap$N; mkdir -p "$G/pts"; touch "$G/g_grid.jsonl"
SEEDS=(); for s in "$@"; do SEEDS+=(--seed="$s"); done
[ -s "$G/list.txt" ] || $PY gap_count.py list --gap="$N" --out="$G/list.txt"
for round in 0 1 2 3 4 5 6 7 8; do
  [ "$round" = 0 ] || [ -s "$G/list.txt" ] || break
  echo "== gap $N round $round: $(wc -l < "$G/list.txt") points $(date -u +%H:%M:%S)"
  if [ -s "$G/list.txt" ]; then
    $PY hf_points.py run "${SEEDS[@]}" --grid="$G/g_grid.jsonl" --list="$G/list.txt" --dir="$G/pts" --procs="$PROCS" \
      --cpu_limit="$CPU" --M=3 --rho=0.12 --prec=128 --num_tol=1e-22 --num_n=20 --h_lin=1e30 --num_rate=1e12
    rc=$?; echo "points exit $rc"
    [ "$rc" = 0 ] || exit "$rc"
  fi
  $PY gap_count.py cells --dir="$D" --need="$G"; echo "cells exit $?"
  cp "$G/need$N.txt" "$G/list.txt"
  [ -s "$G/list.txt" ] || break
done
echo "== done gap $N $(date -u +%H:%M:%S)"
# the plant check's midpoints (gap_count.py plant): the planted zero makes cells REFINE that the real values left CLEAR
for round in 0 1 2 3 4 5; do
  $PY gap_count.py plant --dir="$D" --gaps="$N" --need="$G"
  cp "$G/need$N.txt" "$G/list.txt"
  echo "== gap $N plant round $round: $(wc -l < "$G/list.txt") points $(date -u +%H:%M:%S)"
  [ -s "$G/list.txt" ] || break
  $PY hf_points.py run "${SEEDS[@]}" --grid="$G/g_grid.jsonl" --list="$G/list.txt" --dir="$G/pts" --procs="$PROCS" \
    --cpu_limit="$CPU" --M=3 --rho=0.12 --prec=128 --num_tol=1e-22 --num_n=20 --h_lin=1e30 --num_rate=1e12 || exit $?
done
$PY gap_count.py plant --dir="$D" --gaps="$N"; echo "plant exit $?"
