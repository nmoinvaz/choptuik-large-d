#!/bin/bash
# #1201 follow-up A: the real rows under weightings that leave the Delta alone.   run_noerr_scan.sh TABLE OUTDIR [PY]
TABLE=$1; OUT=$2; PY=${3:-$HOME/venv-md680/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
export LOWD_TABLE=$TABLE; mkdir -p "$OUT"
for mu in noerr sigpow:0:1e-3 sigpow:1:1e-6 sigpow:-1:1e-6; do
  f=real_C_$(echo $mu | tr ':' '_'); [ -s "$OUT/$f.json" ] || nice -n 19 "$PY" -B "$HERE/part2.py" real --errmodel C --mutate $mu --out "$OUT/$f.json" > "$OUT/$f.log" 2>&1
done
echo done > "$OUT/DONE"
