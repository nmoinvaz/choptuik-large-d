#!/bin/bash
# One verdict-flip control (#1201 follow-up): the pipeline's verdict path on tables made by make_control_tables.py.
#     run_control.sh TABLE REAL_C_JSON OUTDIR truth seed [PY]
# Per window: part2 real (R, C, S) and part2 planted (model C, 100 draws) on that window's table; nice 19; a rerun redoes what is missing.
TABLE=$1; REALC=$2; OUT=$3; TRUTH=$4; SEED=$5; PY=${6:-$HOME/venv-md680/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
[ -s "$OUT/truth.json" ] || "$PY" -B "$HERE/make_control_tables.py" "$TABLE" "$REALC" "$OUT" --truth "$TRUTH" --seed "$SEED" > "$OUT/make.log" 2>&1
for w in 0.05 0.1 0.2 0.4 0.7; do
  export LOWD_TABLE=$OUT/table_$w.csv
  for m in C R S; do
    [ -s "$OUT/real_${m}_$w.json" ] || nice -n 19 "$PY" -B "$HERE/part2.py" real --windows $w --errmodel $m --out "$OUT/real_${m}_$w.json" > "$OUT/real_${m}_$w.log" 2>&1
  done
  [ -s "$OUT/planted_${w}_C.json" ] || nice -n 19 "$PY" -B "$HERE/part2.py" planted --window $w --errmodel C --nreal 100 --out "$OUT/planted_${w}_C.json" > "$OUT/planted_${w}_C.log" 2>&1
done
echo done > "$OUT/DONE"
