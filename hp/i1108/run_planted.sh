#!/bin/bash
# #1108: the planted runs, the e-path regression and the r scan. From hp/i1108: bash run_planted.sh OUTDIR
# LADDER = args file (default ladder_X.args), SEEDS (default 20), SCAN=0 skips the r scan.
# PY = a Python with python-flint, mpmath, numpy, scipy. One process, nice 10; each run takes seconds to minutes.
{
PY=${PY:-python3}
OUT=${1:?outdir}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
X=$(cat "$HERE/${LADDER:-ladder_X.args}")
SEEDS=${SEEDS:-20}
SCAN=${SCAN:-1}
EXTRA=P@0.055,P@0.1,P@0.02,P@0.00505,B@0.055
cd "$HERE/.." || exit 1
run() {  # name, then ladder_fit.py planted options
  local name=$1; shift
  echo "start $name $(date -u '+%H:%M:%S')"
  nice -n 10 $PY ladder_fit.py planted --ladders=X $X --sigmas=1e-25 --seeds=$SEEDS --truths=$EXTRA "$@" \
    --out="$OUT/planted_$name.json" > "$OUT/planted_$name.log" 2>&1
  echo "end $name rc $? $(date -u '+%H:%M:%S')"
}
run e --vars=e
run w --vars=w --r=0.055
run ew --vars=e,w --r=0.055
[ "$SCAN" = 1 ] && for r in 0.0275 0.0385 0.077 0.11 0.22; do run w_r$r --vars=w --r=$r; done
exit
}
