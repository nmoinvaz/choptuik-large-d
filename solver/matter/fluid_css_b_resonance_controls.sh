#!/bin/bash
# Controls of the resonance work (planted truth first, then the real system): command, exit code, deciding lines in OUT/controls.log.
# usage (from solver/matter, venv active): ./fluid_css_b_resonance_controls.sh OUTDIR
OUT=${1:-controls_resonance}
mkdir -p "$OUT"
LOG="$OUT/controls.log"
: > "$LOG"
run() {   # name expected_exit command...
  name=$1; want=$2; shift 2
  echo "=== $name: $*" | tee -a "$LOG"
  nice -n 10 "$@" > "$OUT/$name.out" 2>&1
  rc=$?
  grep -E "RESULT|exponent|max error|k0|truth|N =" "$OUT/$name.out" | head -${LINES_SHOWN:-8} | sed 's/^/    /' | tee -a "$LOG"
  echo "    exit $rc (expected $want) $([ "$rc" = "$want" ] && echo OK || echo MISMATCH)" | tee -a "$LOG"
}
# R1, R1m, R2: the planted resonant node (exact solution, and a generic one by substitution)
run R1 0 python3 fluid_css_b_resonance.py planted
for m in noHalf wrongsign rightev noalpha; do run R1m_$m 1 python3 fluid_css_b_resonance.py planted --mutate=$m; done
run R2 0 python3 fluid_css_b_resonance.py planted --nolog
# R3, R3m: the real system at an exact resonance point (k = 0.0848, z_s found with 2 lam1 - lam0 = 0)
run R3 0 python3 fluid_css_b_resonance.py subst 0.0848 0.30 0.34
for m in b1pct bneg b0; do run R3m_$m 1 python3 fluid_css_b_resonance.py subst 0.0848 0.30 0.34 --mutate=$m; done
# the fit of where eps reaches zero, and the junction of the two root curves: planted controls
run K0 0 python3 fluid_css_b_k0fit.py planted
run K0m_linear 1 python3 fluid_css_b_k0fit.py planted --mutate=linear
run K0m_shift 1 python3 fluid_css_b_k0fit.py planted --mutate=shift
run J0 0 python3 fluid_css_b_join.py --planted
run J0m_shift 1 python3 fluid_css_b_join.py --planted --mutate=shift
echo "mismatches: $(grep -c MISMATCH "$LOG")  of  $(grep -c '^===' "$LOG") runs" | tee -a "$LOG"
