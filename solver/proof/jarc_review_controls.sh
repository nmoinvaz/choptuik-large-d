#!/usr/bin/env bash
# The controls of proof/J_arc_review.md: each command must exit 1. From solver/proof, about 12 min.
#   bash jarc_review_controls.sh RECDIR OUT.json
# The last control runs j1_close_M3.py's ln n = 73 row (seg, inputs and close, about 20 s) with a record whose Linv is 1e12 times too large.
# RECDIR is the OUT folder of jarc_runs.sh (lc_M1_L45_m1_2e-6.jsonl, jarc_check_M1_L45_m1_2e-6.json, jarc_M1_L45_m1_2e-6.json, jarc_M3_L82_uniq.json, ...).
set -u
R=$1; OUT=$2
PY=${PYTHON:-python3}
T=$(mktemp -d)
run() { local name=$1; shift; "$@" > "$T/$name.log" 2>&1; echo "$name $?" >> "$T/codes.txt"; }
B3="$PY jarc_band_check.py --M=3 --L0=82 --box=uniq --cert=$R/jarc_M3_L82_uniq.json --npts=0"
B1="$PY jarc_band_check.py --M=1 --L0=45 --box=m1:2e-6 --cert=$R/jarc_M1_L45_m1_2e-6.json --npts=0"
CM="$PY jarc_cert_mut.py --M=1 --L0=45 --rec=$R/lc_M1_L45_m1_2e-6.jsonl --check=$R/jarc_check_M1_L45_m1_2e-6.json"
IJ="$PY jarc_zeros_inject.py --M=1 --L0=45 --rec=$R/lc_M1_L45_m1_2e-6.jsonl --check=$R/jarc_check_M1_L45_m1_2e-6.json"
run zeros_Omega_sign nice -n 10 $PY jarc_zeros.py --M=1 --K=4 --mutate=Omega_sign &
run zeros_gauge nice -n 10 $PY jarc_zeros.py --M=1 --K=4 --mutate=gauge &
run band_M3_lowcert_L nice -n 10 $B3 --mutate=lowcert_L &
wait
run band_M1_lowcert nice -n 10 $B1 --mutate=lowcert &
run band_M1_sign nice -n 10 $B1 --mutate=sign &
run band_M1_nobeta nice -n 10 $B1 --mutate=nobeta &
wait
run inject_all_1e3 nice -n 10 $IJ --which=all --scale=1e3 &
run inject_resid_1e3 nice -n 10 $IJ --which=resid --scale=1e3 &
run inject_resid_1 nice -n 10 $IJ --which=resid --scale=1 &
wait
run cert_noF nice -n 10 $CM --mut=noF &
run cert_kbhalf nice -n 10 $CM --mut=kbhalf &
S=$T/j1; mkdir -p $S
for u in 0.0045 0.0072 0.00855; do $PY j1_close_M3.py seg --L0=73 --u=$u --out=$S/seg_$u.json > /dev/null 2>&1; done
$PY j1_close_M3.py inputs --L0=73 --lnn=73 --h2=j1_close_M3_L73_h2.json --out=$S/inputs.json > /dev/null 2>&1
run j1_linv nice -n 10 bash -c "$PY jarc_to_j1.py $R/jarc_M3_L73_uniq.json $T/l73_mut.json --mutate=linv && $PY j1_close_M3.py close --L0=73 --lnn=73 --pad=1e-10 --seg=$S/seg_0.0045.json,$S/seg_0.0072.json,$S/seg_0.00855.json --flows=j1_close_M3_flow_0.0045.json,j1_close_M3_flow_0.0072.json,j1_close_M3_flow_0.00855.json --eps=j1_close_M3_eps.json --inputs=$S/inputs.json --h2=j1_close_M3_L73_h2.json --peak=j1_close_M3_L73_peak.json --jarc=$T/l73_mut.json" &
wait
$PY - "$T" "$OUT" <<'PYEOF'
import json, sys
T, out = sys.argv[1:3]
codes = dict(l.split() for l in open(T + "/codes.txt"))
last = {k: open(f"{T}/{k}.log").read().strip().splitlines()[-1][:160] for k in codes}
json.dump({"exit_codes": {k: int(v) for k, v in sorted(codes.items())}, "last_line": last, "all_exit_1": all(int(v) == 1 for v in codes.values())},
          open(out, "w"), indent=1)
print(json.dumps({k: int(v) for k, v in sorted(codes.items())}))
sys.exit(0 if all(int(v) == 1 for v in codes.values()) else 1)
PYEOF
