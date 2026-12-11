#!/bin/bash
# Controls of the self-similar perfect-fluid code (fluid_css*.py).  Run from solver/matter with the venv active:
#     OUT=controls EC=RAW/AC78-sprite2/ec/ec_k13_za05_d20.json HA=RAW/AC78-sprite2/hA/A/k0.01.json bash fluid_css_controls.sh
#   (RAW is a clone of the raw-data repository)
# Every control logs its command, the lines that decide it and its exit code.  A control marked 1 must fail.
OUT=${OUT:-controls}; mkdir -p "$OUT"
EC=${EC:-ec_k13.json}; HA=${HA:-hunterA_k0.01.json}
run() {  # label, expected exit, command...
  local label=$1 want=$2; shift 2
  if [[ -n "$ONLY" && ! "$label" =~ $ONLY ]]; then return; fi
  echo "== $label :: $*" | tee -a "$OUT/controls.log"
  "$@" > "$OUT/$label.out" 2>&1; local rc=$?
  grep -E "${PAT:-ok|OK|FAIL|PASS|kappa|difference|y0 |c1 }" "$OUT/$label.out" | head -${NSHOW:-8} | tee -a "$OUT/controls.log"
  echo "   EXIT $rc (expected $want) $([ "$rc" = "$want" ] && echo as-expected || echo UNEXPECTED)" | tee -a "$OUT/controls.log"
}
PAT="y_z|zs|R0|rror" NSHOW=6 run C0_EC_solve_k1_3 0 nice -n 10 python3 fluid_css_solve.py 1/3 0 0.495 0.500 5e-2 20 "$OUT/ec_k13.json" 18
run C1_symbolic_check 0 nice -n 10 python3 fluid_css.py check
for m in Lz Nw NV Dt q; do PAT="FAIL|ALL OK" NSHOW=4 run C2_mutate_$m 1 nice -n 10 python3 fluid_css.py check --mutate=$m; done
run C3_planted_fit 0 nice -n 10 python3 fluid_css_limit.py planted
run C3b_planted_fit_noise1e-19 0 nice -n 10 python3 fluid_css_limit.py planted --noise=1e-19
run C3c_planted_fit_R0_scale 0 nice -n 10 python3 fluid_css_limit.py planted --noise=1e-15 --scale=2341
run C3d_planted_fit_kappa_scale 0 nice -n 10 python3 fluid_css_limit.py planted --noise=3e-9 --scale=12.8
run C4_float64_EC 0 nice -n 10 python3 fluid_css_check_float.py "$EC"
PAT="relative|PASS|FAIL" run C4m_float64_EC_mutated 1 nice -n 10 python3 fluid_css_check_float.py "$EC" --mutate
PAT="relative|PASS|FAIL" run C5_float64_HunterA 0 nice -n 10 python3 fluid_css_check_float.py "$HA"
PAT="relative|PASS|FAIL" run C5m_float64_HunterA_mutated 1 nice -n 10 python3 fluid_css_check_float.py "$HA" --mutate
export POSONLY=1
run C6_modes_EC_N40 0 nice -n 10 python3 fluid_css_modes.py "$EC" 40
run C6_modes_EC_N80 0 nice -n 10 python3 fluid_css_modes.py "$EC" 80
run C7m_modes_EC_k_mutated_by_0.1pct 0 nice -n 10 python3 fluid_css_modes.py "$EC" 60 --kfac=1.001
run C8_modes_HunterA_N120 0 nice -n 10 python3 fluid_css_modes.py "$HA" 120
# repeat of a stored solution with other numerical choices (z_a, terms of the centre series, step tolerance): z_s must agree
unset POSONLY
run C9_repeat_HunterA_k0.01_other_za 0 nice -n 10 python3 fluid_css_solve.py 0.01 0 -0.730 -0.745 2e-3 20 "$OUT/repeat_k0.01_za2e-3.json" 30
echo "   stored   z_s = $(python3 -c "import json;print(json.load(open('$HA'))['zs'])")" | tee -a "$OUT/controls.log"
echo "   repeated z_s = $(python3 -c "import json;print(json.load(open('$OUT/repeat_k0.01_za2e-3.json'))['zs'])")" | tee -a "$OUT/controls.log"
# a wrong equation (Lz: 1 - k -> 1 + k) must move the Hunter A sonic point away from the stored value
FLUID_CSS_MUT=Lz run C10m_mutated_equation_k0.001 0 nice -n 10 python3 fluid_css_solve.py 0.001 0 -0.730 -0.745 2e-4 20 "$OUT/mut_Lz_k0.001.json" 30
echo "   mutated  y_z = $(python3 -c "import json;print(json.load(open('$OUT/mut_Lz_k0.001.json'))['ys_z'])")" | tee -a "$OUT/controls.log"
echo "   stored   y_z = $(python3 -c "import json;print(json.load(open('${HA%/*}/k0.001.json'))['ys_z'])")" | tee -a "$OUT/controls.log"

# the Hunter solves again (k = 0.1, 0.05, 0.01 for A; k = 0.01 for B), the fits and the kappa limit
PAT="y_z =|no sign" NSHOW=6 run C11_hunterA_solve 0 nice -n 10 python3 fluid_css_hunter.py "$OUT/hunterA" 0 0.735 0.03 0.005 0.1 0.05 0.01
PAT="y_z =|no sign" ZA_REL=0.003 CN=30 run C12_hunterB_solve_k0.01 0 nice -n 10 python3 fluid_css_hunter.py "$OUT/hunterB" 0 1.1053 0.012 0.004 0.01
DATA=${DATA:-$(dirname "$HA")}
PAT="y0|c1|key" run C13_fit_A_ys_z 0 nice -n 10 python3 fluid_css_limit.py fit "$DATA" ys_z
PAT="y0|c1|key" run C13_fit_A_ys_x 0 nice -n 10 python3 fluid_css_limit.py fit "$DATA" ys_x --noise=1e-19
PAT="y0|c1|key" run C13_fit_A_R0 0 nice -n 10 python3 fluid_css_limit.py fit "$DATA" R0 --noise=1e-15
PAT="0\\.|k " NSHOW=30 run C13_slopes_A 0 nice -n 10 python3 fluid_css_limit.py slopes "$DATA" ys_z

# k = 1e-4 solved again with the final code (A and B), against the stored values
PAT="y_z =|no sign" NSHOW=6 run C14_hunterA_k0.0001 0 nice -n 10 python3 fluid_css_hunter.py "$OUT/hunterA_1e-4" 0 0.735 0.03 0.005 0.0001
PAT="y_z =|no sign" ZA_REL=0.003 CN=30 run C14_hunterB_k0.0001 0 nice -n 10 python3 fluid_css_hunter.py "$OUT/hunterB_1e-4" 0 1.1025 0.012 0.004 0.0001
echo "   stored A k=1e-4  y_z = $(python3 -c "import json;print(json.load(open('${HA%/*}/k0.0001.json'))['ys_z'])")" | tee -a "$OUT/controls.log"
echo "   repeat A k=1e-4  y_z = $(python3 -c "import json;print(json.load(open('$OUT/hunterA_1e-4/k0.0001.json'))['ys_z'])")" | tee -a "$OUT/controls.log"
HB=${HB:-$(dirname "$HA")/../../hB/B}
echo "   stored B k=1e-4  y_z = $(python3 -c "import json;print(json.load(open('$HB/k0.0001.json'))['ys_z'])")" | tee -a "$OUT/controls.log"
echo "   repeat B k=1e-4  y_z = $(python3 -c "import json;print(json.load(open('$OUT/hunterB_1e-4/k0.0001.json'))['ys_z'])")" | tee -a "$OUT/controls.log"
# Newtonian modes with the repo's own Newtonian code (larson_penston/pert.py): A, B1, B2
LP=../harmony/larson_penston
PAT="sigma =" run C15_newtonian_sigma_A 0 nice -n 10 python3 $LP/pert.py $LP 96 24 Hunter 0.73907275734887182806408141878 865.2439100132279 0.3 0.003 0.02 9.4 9.5
PAT="sigma =" run C15_newtonian_sigma_B1 0 nice -n 10 python3 $LP/pert.py $LP 96 24 Hunter 1.10244220100349576873024481 37908.94846296039 0.5 0.0003 0.03 5.4 5.6
PAT="sigma =" run C15_newtonian_sigma_B2 0 nice -n 10 python3 $LP/pert.py $LP 96 24 Hunter 1.10244220100349576873024481 37908.94846296039 0.5 0.0003 0.03 57.0 57.6
# self-checking forms of the two controls that only print numbers (read the outputs above; run them with ONLY=gauge_|detect_)
GAUGE='import re,sys; v=[float(m) for m in re.findall(r"kappa = ([0-9.]+) ", open(sys.argv[1]).read())]; g=min(v,key=lambda t:abs(t-1)); print("gauge kappa = %.8f (must be 1 within 1e-6)"%g); sys.exit(0 if abs(g-1)<1e-6 else 1)'
run gauge_C6_unmutated 0 python3 -c "$GAUGE" "$OUT/C6_modes_EC_N80.out"
run gauge_C7m_mutated_must_fire 1 python3 -c "$GAUGE" "$OUT/C7m_modes_EC_k_mutated_by_0.1pct.out"
DETECT='import json,sys; a=float(json.load(open(sys.argv[1]))["ys_z"]); b=float(json.load(open(sys.argv[2]))["ys_z"]); print("y_z mutated - stored = %.3e (must exceed 1e-12 to be detected)"%(a-b)); sys.exit(1 if abs(a-b)>1e-12 else 0)'
run detect_C10m_mutated_equation_must_fire 1 python3 -c "$DETECT" "$OUT/mut_Lz_k0.001.json" "${HA%/*}/k0.001.json"
run detect_C9_repeat_must_agree 0 python3 -c "import json,sys; a=float(json.load(open(sys.argv[1]))['zs']); b=float(json.load(open(sys.argv[2]))['zs']); print('z_s repeat - stored = %.3e (must be below 1e-15)'%(a-b)); sys.exit(0 if abs(a-b)<1e-15 else 1)" "$OUT/repeat_k0.01_za2e-3.json" "$HA"
