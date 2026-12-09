#!/bin/bash
# The #1201 rerun of the #1200 pipeline (rules unchanged) on a table made by build_table.py.
#     run_all.sh TABLE OUTDIR [PY]
# TABLE: build_table.py's output (mode added or current).  OUTDIR is under a task folder of the raw-data repository.
# One process at a time, nice 19; every step writes its own json and log, so a rerun redoes only what is missing.
TABLE=$1; OUT=$2; PY=${3:-$HOME/venv-md680/bin/python}
HERE=$(cd "$(dirname "$0")" && pwd)
export LOWD_TABLE=$TABLE
mkdir -p "$OUT"
run() { f=$1; shift; [ -s "$OUT/$f.json" ] && return; nice -n 19 "$PY" -B "$HERE/part2.py" "$@" --out "$OUT/$f.json" > "$OUT/$f.log" 2>&1; }
for m in C R S; do run real_$m real --errmodel $m; done
for w in 0.05 0.1 0.2 0.4 0.7; do run planted_${w}_C planted --window $w --errmodel C --nreal 100; done
for w in 0.05 0.1 0.2 0.4 0.7; do run extra_${w}_C extra --window $w --errmodel C --nreal 100; done
for w in 0.05 0.1; do run withpoint_${w}_C withpoint --window $w --errmodel C --nreal 100; done
for w in 0.05 0.1 0.2; do for p in 0.1 0.15; do run plantedP_${w}_p$p plantedP --window $w --errmodel C --p $p --nreal 100; done; done
for m in swap noerr; do run real_C_mut_$m real --windows 0.05,0.1 --errmodel C --mutate $m; done
echo done > "$OUT/DONE"
