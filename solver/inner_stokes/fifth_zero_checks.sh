#!/bin/bash
# The checks of #1326's count for the fifth zero (M = 5, box A 5.10-5.80, w 1.22-1.47), on a finished grid. Their
# mutations must fail. From solver/inner_stokes:
#   git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw
#   bash fifth_zero_checks.sh GRID.jsonl [GRID2.jsonl ...]            (the grids in the order they were computed)
# Exit 0 only if the plant is counted where it is planted and in no other cell, the mutated plant is not, the grid with
# a third of its points dropped reports unresolved cells, and a grid whose point records can't be read has no valued
# point (--mutate=blind must break that: `bash fifth_zero_checks.sh GRID.jsonl --mutate=blind` exits 1).
# data/fifth_zero_points.csv and data/fifth_zero_cells.csv are written by
#   python3 third_zero.py cells --grid=GRID.jsonl [--grid=...] --A=5.1,0.1,8 --w=1.22,0.05,6 \
#       --csv=data/fifth_zero_points.csv --cells=data/fifth_zero_cells.csv
G=()
MUT=
for a in "$@"; do
  case $a in --mutate=*) MUT=$a ;; *) G+=(--grid="$a") ;; esac
done
[ ${#G[@]} -gt 0 ] || { echo "give a grid jsonl"; exit 2; }
C=("${G[@]}" --A=5.1,0.1,8 --w=1.22,0.05,6)
PLANT=${PLANT:-5.25,1.32}
P=${PYTHON:-python3}
N=$($P third_zero.py cells "${C[@]}" | grep -c "ZERO cell")
echo "zero cells in the grid: $N"
$P third_zero.py cells "${C[@]}" --plant=$PLANT --expect=$((N + 1)) | head -1
[ "${PIPESTATUS[0]}" = 0 ] || { echo "plant not counted"; exit 1; }
echo "plant counted"
$P third_zero.py cells "${C[@]}" --plant=$PLANT --expect=$((N + 1)) --mutate=noplant | tail -1
[ "${PIPESTATUS[0]}" = 1 ] || { echo "the mutation did not fail"; exit 1; }
$P third_zero.py cells "${C[@]}" --drop=thirds | head -1
[ "${PIPESTATUS[0]}" = 0 ] || { echo "dropped points not reported"; exit 1; }
T=$(mktemp -d)
for g in "${G[@]}"; do
  f=${g#--grid=}
  sed 's#"file": "[^"]*/#"file": "/nonexistent/#' "$f" > "$T/$(basename "$f")"
  U+=(--grid="$T/$(basename "$f")")
done
R=$($P third_zero.py cells "${U[@]}" --A=5.1,0.1,8 --w=1.22,0.05,6 $MUT | head -1)
echo "unreadable records: $R"
case $R in *" 0 valued,"*) ;; *) echo "unreadable records were valued"; exit 1 ;; esac
case $($P third_zero.py cells "${U[@]}" --A=5.1,0.1,8 --w=1.22,0.05,6 --mutate=blind | head -1) in
  *" 0 valued,"*) echo "the blind mutation did not fail"; exit 1 ;; esac
echo "checks: PASS (the mutations failed as they must)"
