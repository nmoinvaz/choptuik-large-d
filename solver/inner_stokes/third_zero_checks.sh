#!/bin/bash
# The checks of #1326's count, on a finished grid (their mutations must fail), from solver/inner_stokes:
#   git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../../../choptuik-large-d-raw
#   bash third_zero_checks.sh ../../../choptuik-large-d-raw/I1326-sprite/full
# Exit 0 only if the plant is counted, the mutated plant is not, the grid with a third of its points dropped reports
# unresolved cells, a partly valued cell asks for its missing midpoints, one stored point is reproduced (and a shifted
# one is not), and a grid whose point records can't be read has no valued point (--mutate=blind must break that:
# `bash third_zero_checks.sh DIR --mutate=blind` exits 1).
# data/third_zero_points.csv and data/third_zero_cells.csv are written by
#   python3 third_zero.py cells --grid=D/c_grid.jsonl --grid=D/r_grid.jsonl --A=3.9,0.1,17 --w=0.95,0.05,12 \
#       --csv=data/third_zero_points.csv --cells=data/third_zero_cells.csv
# with a further --grid for each later grid, in the order they were computed: --grid=D/n_grid.jsonl for the committed
# CSVs. The checks read D/n_grid.jsonl too if it is there.
D=${1:?folder with c_grid.jsonl and r_grid.jsonl}
MUT=${2:-}
C=(--grid="$D/c_grid.jsonl" --grid="$D/r_grid.jsonl" --A=3.9,0.1,17 --w=0.95,0.05,12)
[ -f "$D/n_grid.jsonl" ] && C+=(--grid="$D/n_grid.jsonl")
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
# a REFINE cell with one of its five midpoints valued must ask for the other four, and its CSV reasons must read whole
# (--mutate=noneed and --mutate=noquote must break that)
partial() {
  $P - "$T" <<'PY'
import json, sys
T = sys.argv[1]
json.dump({"p_tuned": [0, 0, 0], "p_start": [0, 0, 0]}, open(T + "/rec.json", "w"))
with open(T + "/part.jsonl", "w") as fh:
    for A, w, r1 in ((1, 1, [1, 0]), (2, 1, [0, 1]), (2, 2, [1, 0]), (1, 2, [1, 0]), (1.5, 1.5, [1, 0])):
        print(json.dumps({"A": A, "w": w, "status": "converged", "file": T + "/rec.json", "r1": r1,
                          "evals": 1, "sec": 0}), file=fh)
PY
  $P third_zero.py cells --grid="$T/part.jsonl" --A=1,1,2 --w=1,1,2 --need="$T/need.txt" --cells="$T/part.csv" "$@" \
      >/dev/null || return 2
  $P - "$T/need.txt" "$T/part.csv" <<'PY'
import csv, sys
n = len(open(sys.argv[1]).read().split())
rows = list(csv.DictReader(open(sys.argv[2])))
whole = all(None not in r and r["reason"].count(": missing") == 2 for r in rows)
print(f"partly valued cell: {n} midpoints asked for (4), reasons {'whole' if whole else 'split'}")
sys.exit(0 if n == 4 and len(rows) == 4 and whole else 1)
PY
}
partial || { echo "a partly valued cell is not completed"; exit 1; }
for M in noneed noquote; do
  partial --mutate=$M; [ $? = 1 ] || { echo "the mutation $M did not fail"; exit 1; }
done
# the stored point (4.3, 1.1), retuned here from its neighbour's record (25 s); a shift of 1e-5 in A must fail
known() {
  $P third_zero.py tune --M=3 --h_lin=1e30 --prec=128 --num_tol=1e-22 --num_n=20 --A="$1" --w=1.10 \
      --from="$D/../strip1/s_pts/i5_j1.json" --out="$T/k$1.json" --log="$T/k$1.log" >/dev/null || return 2
  $P - "$T/k$1.json" data/third_zero_points.csv <<'PY'
import csv, json, sys
z = complex(*map(float, json.load(open(sys.argv[1]))["r1"]))
r = next(r for r in csv.DictReader(open(sys.argv[2])) if (r["A"], r["w_over_winf"]) == ("4.3", "1.1"))
b = complex(float(r["r1_re"]), float(r["r1_im"]))
d = abs(z - b) / abs(b)
print(f"known point (4.3, 1.1): r1 differs by {d:.1e}, relative (bar 1e-7)")
sys.exit(1 if d > 1e-7 else 0)
PY
}
known 4.3 || { echo "the stored point is not reproduced"; exit 1; }
known 4.30001
[ $? = 1 ] || { echo "the shifted point did not fail"; exit 1; }
echo "checks: PASS (the mutations failed as they must)"
