#!/usr/bin/env bash
# The chain of B1_ustar.md 3 at one u*: every record, with the controls. From solver/proof; about 40 min on one core at nice 10.
#   bash b1_ustar_chain.sh OUT U XI R1 L0 H8 RP DELTA_REF [PAD]
#   OUT        folder for the records (made if absent)         H8   the (H8) record of B8 at this L0 (b1_ustar_h8_L67_zb0.0092.json)
#   U, XI      u* and its square root (Lemma P ends at xi = sqrt(u*); give u* = xi^2 exactly)
#   R1         the ray ends, the spiral starts, at |z| = R1    RP   lemma S's r_p     DELTA_REF   b5_bounds.py's reference delta, e.g. 1,1000,10,20
# Before it, B8 at this L0 (K = 4): its scan and (H8) at rho_max = 0.0092 (and 0.0089, for the b5x of J1), kappa1 = rho_max cos(0.3) L0:
#   python3 b8m_scan.py 4 67 --d0=1e7 --rA=2e-6 --rW=2e-6 --kappa1=0.5888694 --log=b8m_scan_K4_d0_1e7_L67_zb0.0092.json
#   python3 b1_ustar_table.py h8 --dref=1,3000,10,20 4 67 --log=b8m_scan_K4_d0_1e7_L67_zb0.0092.json --d0=1e7 --rA=2e-6 --rW=2e-6 \
#       --kappa1=0.5888694 | tail -n 1 > b1_ustar_h8_L67_zb0.0092.json          (the last line is the record; the b8m_h8.py commands of 17 omit --kappa1)
# Chain B of the note: bash b1_ustar_chain.sh outB 0.01199025 0.1095 0.00888 67 b1_ustar_h8_L67_zb0.0092.json 0.139 1,1000,10,20
# Chain A: 0.01050625 0.1025 0.0088792 73 b1_ustar_h8_L73_zb0.0092.json 0.139 1,1000,10,20.  Chain C: 0.012996 0.114 0.00888 65 ... 1,2000,10,20 1e-9
# Exit codes are written to OUT/done.txt ("(1 = caught)" marks a control). Needs python-flint 0.9.0; no 80-bit longdouble. Run one chain per OUT.
set -u
OUT=$1; U=$2; XI=$3; R1=$4; L0=$5; H8=$6; RP=$7; DR=$8; PAD=${9:-1e-12}
PY=${PYTHON:-python3}
N="nice -n 10 $PY"
mkdir -p "$OUT"
D() { echo "$1 exit $2 ${3:-}" >> "$OUT/done.txt"; }
FL=(--rp="$RP" --ustar="$U" --r1="$R1" --L0="$L0" --b5="$OUT/b5_path.json")

$N b5_bounds.py --kappa=0.3 --Z=0.0020936 --rp="$RP" --n0exp="$L0" --box=1.2e-9,1.2e-9 --rhoW=1e6 --delta="$DR" --json="$OUT/b5_start_Kf.json" > "$OUT/start_Kf.log" 2>&1; D start_Kf $?
$N b5_bounds.py --kappa=0.3 --Z=0.0020936 --rp="$RP" --n0exp="$L0" --box=1.01e-6,1e-6 --rhoW=1e6 --delta="$DR" --json="$OUT/b5_start_box.json" > "$OUT/start_box.log" 2>&1; D start_box $?
$N b1_ustar_table.py consts --width=0.002 --rp="$RP" --ustar="$U" --r1="$R1" --L0="$L0" --delta="$DR" --json="$OUT/b5_path.json" > "$OUT/consts_path.log" 2>&1; D consts_path $?
$N b1_ustar_table.py consts --real --rp="$RP" --ustar="$U" --L0="$L0" --delta="$DR" --json="$OUT/b5_real.json" > "$OUT/consts_real.log" 2>&1; D consts_real $?
# a path that leaves D is refused (exit 1)
$N b5_path_review.py domain --rp="$RP" --ustar="$U" --r1="$R1" > "$OUT/domain.log" 2>&1; D domain $?
$N b5_path_review.py domain --rp="$RP" --ustar="$U" --r1="$R1" --below=0.05 > "$OUT/domain_below.log" 2>&1; D domain_below $? "(1 = caught)"
$N b5_path_review.py flow --rp="$RP" --ustar="$U" --r1=0.0095 > "$OUT/refuse_r1.log" 2>&1; D refuse_r1_flow $? "(1 = caught)"
$N b1_ustar_table.py consts --rp="$RP" --ustar="$U" --r1=0.0095 --L0="$L0" --delta="$DR" --json="$OUT/b5_path_bad.json" > "$OUT/consts_bad.log" 2>&1; D consts_r1_bad $? "(1 = caught)"
# the review's start vector, then the review's numerical label and flow (b5_flow_review.py, shares no code with b5_path_review.py's panels)
$PY - "$OUT/b5_start_Kf.json" "$H8" "$OUT/rv_record.json" <<'P'
import json, sys
st = json.load(open(sys.argv[1]))[0]; h8 = json.load(open(sys.argv[2])); ss = st["supersolution"]
dl = {"P": h8["delta"]["P"], "F": h8["delta"]["Phi"], "C": h8["delta"]["C"], "v": h8["delta"]["th"]}
x0 = {k: ss["forcing"]["x"][k] + sum(dl[g] * ss["unit_" + g]["x"][k] for g in "PFCv") for k in ss["forcing"]["x"]}
order = ["P-1", "P+1", "F-1", "F+1", "C-2", "C+0", "C+2", "v+0", "v+2", "v-2"]
json.dump(dict(xs_data=[x0[k] for k in order], xPhi_sum=1.0, x_end=[1e30] * 7, trace=[]), open(sys.argv[3], "w"))
P
$N b5_flow_review.py label --ustar="$U" --json="$OUT/rv_label.json" > "$OUT/rv_label.log" 2>&1; D rv_label $?
$N b5_flow_review.py flow --ustar="$U" --r1="$R1" --record="$OUT/rv_record.json" --cache="$OUT/rv_grid.npz" --json="$OUT/rv_flow.json" > "$OUT/rv_flow.log" 2>&1; D rv_flow $?
$N b5_path_review.py reviewT --ustar="$U" --r1="$R1" --cache="$OUT/rv_grid.npz" --json="$OUT/rv_T.json" > "$OUT/rv_T.log" 2>&1; D rv_T $?
# lemma L (the coefficient sups), Lemma P, the inner correction (a double-precision check of H2)
$N b5_labelflow.py --ustar="$U" --z1=0.0005 --dU=6 --box=1.2e-9 --rp="$RP" --json="$OUT/labelflow.json" > "$OUT/labelflow.log" 2>&1; D labelflow $?
$N b7_adjoint.py adjoint --box=b7_box.json --xil="$XI" --out="$OUT/b7_adjoint.json" > "$OUT/adjoint.log" 2>&1; D adjoint $?
$N n0_inner.py --M=1 --ustar="$U" --out="$OUT/inner_M1.json" > "$OUT/inner.log" 2>&1; D inner $?
# lemma L' and theorem F' (second implementation, ball arithmetic), checked against the review's flow
$N b5_path_review.py label --rp="$RP" --ustar="$U" --h=4 --numax=13 --labrec="$OUT/labelflow.json" --rvlabel="$OUT/rv_label.json" --json="$OUT/label.json" --chain="$OUT/labelchain.json" > "$OUT/label.log" 2>&1; D label $?
$N b5_path_review.py flow "${FL[@]}" --start="$OUT/b5_start_Kf.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" --json="$OUT/flow_Kf.json" --chain="$OUT/flowchain_Kf.json" > "$OUT/flow_Kf.log" 2>&1; D flow_Kf $?
$N b5_path_review.py flow "${FL[@]}" --box=1.01e-6,1e-6 --start="$OUT/b5_start_box.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" --json="$OUT/flow_box.json" --chain="$OUT/flowchain_box.json" > "$OUT/flow_box.log" 2>&1; D flow_box $?
# B5(2) and B7
$N b5_jump.py --cont --b5="$OUT/b5_path.json" --label="$OUT/labelchain.json" --ustar="$U" --h8log="$H8" --flow="$OUT/flowchain_Kf.json" --json="$OUT/jump_Kf.json" > "$OUT/jump_Kf.log" 2>&1; D jump_Kf $?
$N b5_jump.py --cont --b5="$OUT/b5_path.json" --label="$OUT/labelchain.json" --ustar="$U" --h8log="$H8" --flow="$OUT/flowchain_box.json" --json="$OUT/jump_box.json" > "$OUT/jump_box.log" 2>&1; D jump_box $?
$N b1_ustar_table.py b7 --lnmin=55 --rp="$RP" --adj="$OUT/b7_adjoint.json" --label="$OUT/labelchain.json" --jump="$OUT/jump_Kf.json" --ce_deriv="$OUT/jump_box.json" --step=5 --json="$OUT/ift.json" > "$OUT/ift.log" 2>&1; D ift $? "$(tail -n 1 "$OUT/ift.log" | cut -c1-200)"
# J1: B5(1) at Z = 0.0089 at this L0, H2 and r_tot (G5 as written, then split at s0), the thresholds in ln n
$N b5_bounds.py --kappa=0.3 --Z=0.0089 --rp=0.14 --n0exp="$L0" --box=2e-6,1e-6 --delta="$DR" --json="$OUT/b5x.json" > "$OUT/b5x.log" 2>&1; D b5x $?
$N b1_ustar_table.py j1 --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --lnns="$L0,80,100" --pad="$PAD" --h2json="$OUT/j1_h2.json" > "$OUT/j1_aswritten.log" 2>&1; D j1_as_written $? "(1: G5 as written fails at this L0)"
$N b1_ustar_table.py j1 --split --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --lnns="$L0,80,100" --pad="$PAD" --h2json="$OUT/j1_h2.json" > "$OUT/j1_split.log" 2>&1; D j1_split $?
$N b1_ustar_table.py jscan --ustar="$U" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --h2="$OUT/j1_h2.json" --json="$OUT/jscan.json" > "$OUT/jscan.log" 2>&1; D jscan $?
# controls (exit 1 = caught): the two mutations of the task, at this u*, and the wider checks of the new code
for m in dropP sign; do
  $N b5_path_review.py label --rp="$RP" --ustar="$U" --h=4 --numax=13 --labrec="$OUT/labelflow.json" --rvlabel="$OUT/rv_label.json" --mutate=$m > "$OUT/ctl_label_$m.log" 2>&1; D "label --mutate=$m" $? "(1 = caught)"
  $N b5_path_review.py flow "${FL[@]}" --start="$OUT/b5_start_Kf.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" --mutate=$m > "$OUT/ctl_flow_$m.log" 2>&1; D "flow --mutate=$m" $? "(1 = caught)"
done
$N b1_ustar_table.py j1 --split --mutate=xgap --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --pad="$PAD" --h2json="$OUT/j1_h2_mut.json" > "$OUT/ctl_j1_xgap.log" 2>&1; D "j1 --split --mutate=xgap" $? "(1 = caught)"
$N b1_ustar_table.py j1 --split --mutate=xb5 --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --pad="$PAD" --h2json="$OUT/j1_h2_mut.json" > "$OUT/ctl_j1_xb5.log" 2>&1; D "j1 --split --mutate=xb5" $? "(1 = caught)"
$N b1_ustar_table.py b7 --lnmin=55 --mutate=JD --rp="$RP" --adj="$OUT/b7_adjoint.json" --label="$OUT/labelchain.json" --jump="$OUT/jump_Kf.json" --ce_deriv="$OUT/jump_box.json" --step=5 > "$OUT/ctl_b7_JD.log" 2>&1; D "b7 --mutate=JD (0 = its convention for caught)" $?
