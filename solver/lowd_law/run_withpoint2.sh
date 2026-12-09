#!/bin/bash
# A finer extra-point grid below the data (the rerun's smallest eps is 0.020, so the grid's 0.025 and 0.02 of the report are rows).
#     run_withpoint2.sh TABLE OUTDIR [PY]
TABLE=$1; OUT=$2; PY=${3:-$HOME/venv-md680/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
export LOWD_TABLE=$TABLE
for w in 0.05 0.1; do
  [ -s "$OUT/withpoint2_${w}_C.json" ] || nice -n 19 "$PY" -B "$HERE/part2.py" withpoint --window $w --errmodel C --nreal 100 \
    --eps_x 0.0175,0.015,0.0125,0.01,0.0075,0.005 --out "$OUT/withpoint2_${w}_C.json" > "$OUT/withpoint2_${w}_C.log" 2>&1
done
