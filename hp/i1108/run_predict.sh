#!/bin/bash
# #1108: the prediction's inputs and output (geometry only: no data, no truth fitted).
# From hp/i1108: bash run_predict.sh OUTDIR   (PY = a Python with python-flint, mpmath, numpy, scipy)
{
PY=${PY:-python3}
OUT=${1:?outdir}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
X=$(cat "$HERE/ladder_X.args")
cd "$HERE" || exit 1
$PY rho.py > "$OUT/rho.txt"; echo "rho.py exit $?" >> "$OUT/rho.txt"
$PY rho.py --mutate=sign > "$OUT/rho_mutate_sign.txt"; echo "rho.py --mutate=sign exit $?" >> "$OUT/rho_mutate_sign.txt"
for r in 0.0275 0.0385 0.055 0.077 0.11 0.22; do
  nice -n 10 $PY ../ladder_fit.py gain --ladders=X $X --vars=e2,w2 --r=$r --out="$OUT/gain_r$r.json" > "$OUT/gain_r$r.txt"
done
$PY predict.py "$OUT" > "$OUT/predict.txt"
exit
}
