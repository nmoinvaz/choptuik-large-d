#!/bin/bash
# The checks of #1326's count, on a finished grid (their mutations must fail), from solver/inner_stokes:
#   git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw
#   bash third_zero_checks.sh ../../../choptuik-large-d-raw/I1326-sprite/full
# Exit 0 only if the plant is counted, the mutated plant is not, and the grid with a third of its points dropped reports
# unresolved cells.
D=${1:?folder with c_grid.jsonl and r_grid.jsonl}
C=(--grid="$D/c_grid.jsonl" --grid="$D/r_grid.jsonl" --A=3.9,0.1,17 --w=0.95,0.05,12)
P=${PYTHON:-python3}
N=$($P third_zero.py cells "${C[@]}" | grep -c "ZERO cell")
echo "zero cells in the grid: $N"
$P third_zero.py cells "${C[@]}" --plant=4.05,1.325 --expect=$((N + 1)) | head -1 || exit 1
echo "plant counted: rc ${PIPESTATUS[0]}"; [ "${PIPESTATUS[0]}" = 0 ] || exit 1
$P third_zero.py cells "${C[@]}" --plant=4.05,1.325 --expect=$((N + 1)) --mutate=noplant | tail -1
[ "${PIPESTATUS[0]}" = 1 ] || { echo "the mutation did not fail"; exit 1; }
$P third_zero.py cells "${C[@]}" --drop=thirds | head -1
[ "${PIPESTATUS[0]}" = 0 ] || { echo "dropped points not reported"; exit 1; }
echo "checks: PASS (the mutation failed as it must)"
