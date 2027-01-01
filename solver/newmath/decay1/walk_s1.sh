#!/bin/bash
# Walk solution 1 up in D with flow_period: each point is predicted from up to three earlier ones, then solved.
# usage: walk_s1.sh OUTDIR GRID START_FILE FIRST_D D1 D2 ...   (files OUTDIR/s1_<D>_<GRID>.txt, logs .log)
# SOLVE_ARGS="it=30" adds keys to every solve
set -u
P=$(cd "$(dirname "$0")/.." && pwd)/flow_period/target/release/flow_period
OUT=$1 GRID=$2 START=$3 D0=$4
shift 4
export RAYON_NUM_THREADS=${RAYON_NUM_THREADS:-2}
cd "$OUT" || exit 1
have=("$START")
for D in "$@"; do
  f=s1_${D}_${GRID}.txt
  if [ -f "$f" ] && grep -q "^SOLVED" s1_${D}_${GRID}.log 2>/dev/null; then have+=("$f"); continue; fi
  n=${#have[@]}
  use=("${have[@]}"); [ "$n" -gt 3 ] && use=("${have[@]:$((n-3))}")
  if [ "$n" -ge 2 ]; then
    nice -n 10 "$P" predict p_$f "${use[@]}" d=$D > s1_${D}_${GRID}.predict.log 2>&1 && src=p_$f || src=${have[-1]}
  else
    src=${have[-1]}
  fi
  nice -n 10 "$P" solve "$src" "$f" d=$D ${SOLVE_ARGS:-} > s1_${D}_${GRID}.log 2>&1
  if ! grep -q "^SOLVED" s1_${D}_${GRID}.log; then echo "FAILED at D=$D"; exit 1; fi
  echo "$(date -u '+%F %H:%M') $(grep ^SOLVED s1_${D}_${GRID}.log | cut -c1-80)"
  have+=("$f")
done
