#!/bin/bash
# Controls of the mode determinant (K1 to K10): command, exit code, deciding lines in OUT/controls.log.
# usage (from solver/matter, venv active): ./fluid_css_det_controls.sh OUTDIR COUNTS.csv
# FCS_RAW is a clone of the raw-data repository (default beside this checkout); the solutions are its AC78-sprite2/
RAW=${FCS_RAW:-$(cd "$(dirname "$0")/../../.." && pwd)/choptuik-large-d-raw}
S1=$RAW/AC78-sprite2
OUT=${1:-controls}
COUNTS=${2:-$RAW/AC78b-sprite2/counts.csv}
mkdir -p "$OUT"
LOG="$OUT/controls.log"
: > "$LOG"
run() {   # name expected_exit command...
  name=$1; want=$2; shift 2
  echo "=== $name: $*" | tee -a "$LOG"
  nice -n 10 "$@" > "$OUT/$name.out" 2>&1
  rc=$?
  grep -E "K[0-9]|RESULT|count|acc|zero" "$OUT/$name.out" | head -${LINES_SHOWN:-12} | sed 's/^/    /' | tee -a "$LOG"
  echo "    exit $rc (expected $want) $([ "$rc" = "$want" ] && echo OK || echo MISMATCH)" | tee -a "$LOG"
}
run K1 0 python3 fluid_css_det_check.py k1
for mu in Bf10 Ga0 GA0 Bf03; do run K5_$mu 1 python3 fluid_css_det_check.py k1 --mutate=$mu; done
run K2 0 python3 fluid_css_det_check.py k2
run K3 0 python3 fluid_css_det_check.py k3
run K4 0 python3 fluid_css_det_check.py k4
run K6 0 python3 fluid_css_det_check.py k6
run K7 0 python3 fluid_css_det_check.py k7 "$COUNTS"
LINES_SHOWN=40 run K8 0 python3 fluid_css_det_check.py k8 "$COUNTS" $S1/hA/kappa_A.json $S1/hB/kappa_B.json
# K9: the accuracy column can fail (a 6-term Taylor step series): acc_vs_partner must be large
rm -f "$OUT/K9_nt6.csv"
echo "=== K9: FLUID_CSS_DET_NT=6 fluid_css_counts_run.py EC (accuracy check must fire)" | tee -a "$LOG"
FLUID_CSS_DET_NT=6 nice -n 10 python3 fluid_css_counts_run.py EC 1/3 $S1/ec/ec_k13_za05_d20.json R1 "$OUT/K9_nt6.csv" --only=S > "$OUT/K9.out" 2>&1
echo "    exit $?" | tee -a "$LOG"
python3 - "$OUT/K9_nt6.csv" <<'PY' | tee -a "$LOG"
import csv, sys
r = list(csv.DictReader(open(sys.argv[1])))[0]
acc = float(r['acc_vs_partner'])
print('    K9 acc_vs_partner with nt = 6: %s (threshold 1e-6) -> %s' % (r['acc_vs_partner'], 'FIRES (good)' if acc > 1e-6 else 'DID NOT FIRE'))
sys.exit(0 if acc > 1e-6 else 1)
PY
echo "    exit $? (expected 0)" | tee -a "$LOG"
# K10: the regular centre solution lies on the momentum constraint (1e-16); mutated mode equations must fail it
run K10 0 python3 fluid_css_det_constraint_check.py $S1/ec/ec_k13_za05_d20.json
run K10_GA0 1 python3 fluid_css_det_constraint_check.py $S1/ec/ec_k13_za05_d20.json --mutate=GA0
run K10_Bf10 1 python3 fluid_css_det_constraint_check.py $S1/ec/ec_k13_za05_d20.json --mutate=Bf10
# K6 for Hunter B k = 0.1: its first candidate pole (-0.2032) lies in contour Z, so the zero -0.1133 found there depends on it
run K6_B01 0 python3 fluid_css_det_check.py k6 $S1/hB/B/k0.1.json
run K6_A001 0 python3 fluid_css_det_check.py k6 $S1/hA/A/k0.01.json
