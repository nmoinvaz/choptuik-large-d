#!/bin/bash
# The checks of #1326's count, on a finished grid (their mutations must fail), from solver/inner_stokes:
#   git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw
#   bash third_zero_checks.sh ../../../choptuik-large-d-raw/I1326-sprite/full
# Exit 0 only if the plant is counted, the mutated plant is not, the grid with a third of its points dropped reports
# unresolved cells, and a grid whose point records can't be read has no valued point (--mutate=blind must break that:
# `bash third_zero_checks.sh DIR --mutate=blind` exits 1).
# data/third_zero_points.csv and data/third_zero_cells.csv are written by
#   python3 third_zero.py cells --grid=D/c_grid.jsonl --grid=D/r_grid.jsonl --A=3.9,0.1,17 --w=0.95,0.05,12 \
#       --csv=data/third_zero_points.csv --cells=data/third_zero_cells.csv
# with a further --grid for each later grid, in the order they were computed.
D=${1:?folder with c_grid.jsonl and r_grid.jsonl}
MUT=${2:-}
C=(--grid="$D/c_grid.jsonl" --grid="$D/r_grid.jsonl" --A=3.9,0.1,17 --w=0.95,0.05,12)
P=${PYTHON:-python3}
N=$($P third_zero.py cells "${C[@]}" | grep -c "ZERO cell")
echo "zero cells in the grid: $N"
$P third_zero.py cells "${C[@]}" --plant=4.05,1.325 --expect=$((N + 1)) | head -1
[ "${PIPESTATUS[0]}" = 0 ] || { echo "plant not counted"; exit 1; }
echo "plant counted"
$P third_zero.py cells "${C[@]}" --plant=4.05,1.325 --expect=$((N + 1)) --mutate=noplant | tail -1
[ "${PIPESTATUS[0]}" = 1 ] || { echo "the mutation did not fail"; exit 1; }
$P third_zero.py cells "${C[@]}" --drop=thirds | head -1
[ "${PIPESTATUS[0]}" = 0 ] || { echo "dropped points not reported"; exit 1; }
T=$(mktemp -d)
sed 's#"file": "[^"]*/#"file": "/nonexistent/#' "$D/c_grid.jsonl" > "$T/g.jsonl"
unread() { $P third_zero.py cells --grid="$T/g.jsonl" --A=3.9,0.1,17 --w=0.95,0.05,12 "$@" | head -1; }
R=$(unread $MUT)
echo "unreadable records: $R"
case $R in *" 0 valued,"*) ;; *) echo "unreadable records were valued"; exit 1 ;; esac
case $(unread --mutate=blind) in *" 0 valued,"*) echo "the blind mutation did not fail"; exit 1 ;; esac
echo "checks: PASS (the mutations failed as they must)"
