#!/usr/bin/env bash
# The chain of B1_ustar.md 3 at one u*: every record, with the controls. From solver/proof; about 40 min on one core at nice 10.
#   bash b1_ustar_chain.sh [--ball=default|tight] [--cells=global|panel] OUT U XI R1 L0 H8 RP DELTA_REF [PAD]
#   --ball=tight    lemma S's tight ball (b5_bounds.py --ball), passed to every program that calls lemma S (the lines with "$BA")
#   --cells=panel   F' with R_Phi, R_C per panel (b1_ustar_E4_levers.py: cells, flow --local=1 --audit=1), and b1_ustar_E7_check.py cellsR
#   Without them the chain is that of chains A to E4. Either way the run writes lemma S's tube file itself, OUT/lemmaS.json, which carries
#   the ball, r_p, L0 and the box; the flows and the label refuse a file with other values (exit 1), and b1_ustar_E7_check.py lemmaS tests it.
#   OUT        folder for the records (made if absent)         H8   the (H8) record of B8 at this L0 (b1_ustar_h8_L67_zb0.0092.json)
#   U, XI      u* and its square root (Lemma P ends at xi = sqrt(u*); give u* = xi^2 exactly)
#   R1         the ray ends, the spiral starts, at |z| = R1    RP   lemma S's r_p     DELTA_REF   b5_bounds.py's reference delta, e.g. 1,1000,10,20
# Before it, B8 at this L0 (K = 4): its scan and (H8) at rho_max = 0.0092 (and 0.0089, for the b5x of J1), kappa1 = rho_max cos(0.3) L0:
#   python3 b8m_scan.py 4 67 --d0=1e7 --rA=2e-6 --rW=2e-6 --kappa1=0.5888694 --log=b8m_scan_K4_d0_1e7_L67_zb0.0092.json
#   python3 b1_ustar_table.py h8 --dref=1,3000,10,20 4 67 --log=b8m_scan_K4_d0_1e7_L67_zb0.0092.json --d0=1e7 --rA=2e-6 --rW=2e-6 \
#       --kappa1=0.5888694 | tail -n 1 > b1_ustar_h8_L67_zb0.0092.json          (the last line is the record; the b8m_h8.py commands of 17 omit --kappa1)
# Chain B of the note: bash b1_ustar_chain.sh outB 0.01199025 0.1095 0.00888 67 b1_ustar_h8_L67_zb0.0092.json 0.139 1,1000,10,20
# Chain E7 (u* = 0.01359556, r1 = 0.00888, L0 = 62.5, pad 1e-8; H8 = h8.json of the E7 folder, record of B8 at L0 62.5; about 70 min):
#   bash b1_ustar_chain.sh --ball=tight --cells=panel outE7 0.01359556 0.1166 0.00888 62.5 H8.json 0.139 1,1000,10,20 1e-8
# Chain E7's M records (b1_ustar_E7_M_rev.json, b1_ustar_E7_M_second.json), in a folder of symlinks to this one that holds the chain's b5_path.json and
#   j1_h2.json as b1_ustar_E7_b5_path.json and b1_ustar_E7_j1_h2.json: python3 b1_ustar_M_rev.py --chains=E7 --ball=tight --json=b1_ustar_E7_M_rev.json
#   and python3 b1_ustar_M_second.py --chains=E7 --ball=tight --json=b1_ustar_E7_M_second.json (30 s each); the other three records are the chain's
#   b5_path.json, ift.json and jscan.json copied to b1_ustar_E7_{b5_path,ift,jscan}.json.
# Chain A: 0.01050625 0.1025 0.0088792 73 b1_ustar_h8_L73_zb0.0092.json 0.139 1,1000,10,20.  Chain C: 0.012996 0.114 0.00888 65 ... 1,2000,10,20 1e-9
# Exit codes are written to OUT/done.txt ("(1 = caught)" marks a control). Needs python-flint 0.9.0; no 80-bit longdouble. Run one chain per OUT.
set -u
BALL=default; CELLS=global; ARGS=()
for a in "$@"; do
  case $a in
    --ball=*) BALL=${a#--ball=};;
    --cells=*) CELLS=${a#--cells=};;
    *) ARGS+=("$a");;
  esac
done
case $BALL in default|tight) ;; *) echo "--ball=$BALL: expected default or tight" >&2; exit 2;; esac
case $CELLS in global|panel) ;; *) echo "--cells=$CELLS: expected global or panel" >&2; exit 2;; esac
set -- "${ARGS[@]}"
OUT=$1; U=$2; XI=$3; R1=$4; L0=$5; H8=$6; RP=$7; DR=$8; PAD=${9:-1e-12}
PY=${PYTHON:-python3}
N="nice -n 10 $PY"
mkdir -p "$OUT"
D() { echo "$1 exit $2 ${3:-}" >> "$OUT/done.txt"; }
BA=(--ball="$BALL")                        # lemma S's ball: on every line of a program that calls lemma S
TUBE="$OUT/lemmaS.json"
if [ "$CELLS" = panel ]; then FLOW=b1_ustar_E4_levers.py; PN=(--cells="$OUT/cells.json" --local=1 --audit=1); PL=(--cells="$OUT/cells.json" --local=1)
else FLOW=b5_path_review.py; PN=(); PL=(); fi
FL=(--rp="$RP" --ustar="$U" --r1="$R1" --L0="$L0" --b5="$OUT/b5_path.json" "${BA[@]}" --eta="$TUBE")
# lemma S's tube file of this run (never the repository's stored one); the flows and the label refuse a file with another ball, r_p, L0 or box
rm -f "$TUBE"
$N b5_path_review.py tube --rp="$RP" --L0="$L0" "${BA[@]}" --out="$TUBE" > "$OUT/tube.log" 2>&1; D tube $?
# the second reader's lemma S: the contraction for both balls and the tube file as a ball (a tube scaled down fails it)
$N b1_ustar_E7_check.py lemmaS --rp="$RP" --eta="$TUBE" > "$OUT/lemmaS_check.log" 2>&1; D lemmaS_check $?

$N b5_bounds.py --kappa=0.3 --Z=0.0020936 --rp="$RP" --n0exp="$L0" --box=1.2e-9,1.2e-9 --rhoW=1e6 --delta="$DR" "${BA[@]}" --json="$OUT/b5_start_Kf.json" > "$OUT/start_Kf.log" 2>&1; D start_Kf $?
$N b5_bounds.py --kappa=0.3 --Z=0.0020936 --rp="$RP" --n0exp="$L0" --box=1.01e-6,1e-6 --rhoW=1e6 --delta="$DR" "${BA[@]}" --json="$OUT/b5_start_box.json" > "$OUT/start_box.log" 2>&1; D start_box $?
$N b1_ustar_table.py consts --width=0.002 --rp="$RP" --ustar="$U" --r1="$R1" --L0="$L0" --delta="$DR" "${BA[@]}" --json="$OUT/b5_path.json" > "$OUT/consts_path.log" 2>&1; D consts_path $?
if [ "$CELLS" = panel ]; then
  $N b1_ustar_E4_levers.py cells --ustar="$U" --r1="$R1" --rp="$RP" --L0="$L0" "${BA[@]}" --json="$OUT/cells.json" > "$OUT/cells.log" 2>&1; D cells $?
  # the second reader's R_Phi, R_C, T_F of all 120 cells (own polar boxes, b5_bounds.run, the tube file of this run) against cells.json: exit 1 above 1e-7
  $N b1_ustar_E7_check.py cellsR --ustar="$U" --r1="$R1" --rp="$RP" --L0="$L0" "${BA[@]}" --eta="$TUBE" --cells="$OUT/cells.json" --json="$OUT/cellsR.json" > "$OUT/cellsR.log" 2>&1; D cellsR $?
fi
$N b1_ustar_table.py consts --real --rp="$RP" --ustar="$U" --L0="$L0" --delta="$DR" "${BA[@]}" --json="$OUT/b5_real.json" > "$OUT/consts_real.log" 2>&1; D consts_real $?
# a path that leaves D is refused (exit 1)
$N b5_path_review.py domain --rp="$RP" --ustar="$U" --r1="$R1" > "$OUT/domain.log" 2>&1; D domain $?
$N b5_path_review.py domain --rp="$RP" --ustar="$U" --r1="$R1" --below=0.05 > "$OUT/domain_below.log" 2>&1; D domain_below $? "(1 = caught)"
$N b5_path_review.py flow --rp="$RP" --ustar="$U" --r1=0.0095 --L0="$L0" "${BA[@]}" --eta="$TUBE" > "$OUT/refuse_r1.log" 2>&1; D refuse_r1_flow $? "(1 = caught)"
$N b1_ustar_table.py consts --rp="$RP" --ustar="$U" --r1=0.0095 --L0="$L0" --delta="$DR" "${BA[@]}" --json="$OUT/b5_path_bad.json" > "$OUT/consts_bad.log" 2>&1; D consts_r1_bad $? "(1 = caught)"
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
$N b5_labelflow.py --ustar="$U" --z1=0.0005 --dU=6 --box=1.2e-9 --rp="$RP" "${BA[@]}" --json="$OUT/labelflow.json" > "$OUT/labelflow.log" 2>&1; D labelflow $?
$N b7_adjoint.py adjoint --box=b7_box.json --xil="$XI" --out="$OUT/b7_adjoint.json" > "$OUT/adjoint.log" 2>&1; D adjoint $?
$N n0_inner.py --M=1 --ustar="$U" --out="$OUT/inner_M1.json" > "$OUT/inner.log" 2>&1; D inner $?
# lemma L' and theorem F' (second implementation, ball arithmetic), checked against the review's flow
$N b5_path_review.py label --rp="$RP" --ustar="$U" --h=4 --numax=13 --L0="$L0" "${BA[@]}" --eta="$TUBE" --labrec="$OUT/labelflow.json" --rvlabel="$OUT/rv_label.json" --json="$OUT/label.json" --chain="$OUT/labelchain.json" > "$OUT/label.log" 2>&1; D label $?
$N $FLOW flow "${FL[@]}" "${PN[@]}" --start="$OUT/b5_start_Kf.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" --json="$OUT/flow_Kf.json" --chain="$OUT/flowchain_Kf.json" > "$OUT/flow_Kf.log" 2>&1; D flow_Kf $?
$N $FLOW flow "${FL[@]}" "${PN[@]}" --box=1.01e-6,1e-6 --start="$OUT/b5_start_box.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" --json="$OUT/flow_box.json" --chain="$OUT/flowchain_box.json" > "$OUT/flow_box.log" 2>&1; D flow_box $?
# B5(2) and B7
$N b5_jump.py --cont --b5="$OUT/b5_path.json" --label="$OUT/labelchain.json" --ustar="$U" --h8log="$H8" --flow="$OUT/flowchain_Kf.json" --json="$OUT/jump_Kf.json" > "$OUT/jump_Kf.log" 2>&1; D jump_Kf $?
$N b5_jump.py --cont --b5="$OUT/b5_path.json" --label="$OUT/labelchain.json" --ustar="$U" --h8log="$H8" --flow="$OUT/flowchain_box.json" --json="$OUT/jump_box.json" > "$OUT/jump_box.log" 2>&1; D jump_box $?
$N b1_ustar_table.py b7 --lnmin=55 "${BA[@]}" --rp="$RP" --adj="$OUT/b7_adjoint.json" --label="$OUT/labelchain.json" --jump="$OUT/jump_Kf.json" --ce_deriv="$OUT/jump_box.json" --step=5 --json="$OUT/ift.json" > "$OUT/ift.log" 2>&1; D ift $? "$(tail -n 1 "$OUT/ift.log" | cut -c1-200)"
# J1: B5(1) at Z = 0.0089 at this L0, H2 and r_tot (G5 as written, then split at s0), the thresholds in ln n
$N b5_bounds.py --kappa=0.3 --Z=0.0089 --rp=0.14 --n0exp="$L0" --box=2e-6,1e-6 --delta="$DR" "${BA[@]}" --json="$OUT/b5x.json" > "$OUT/b5x.log" 2>&1; D b5x $?
$N b1_ustar_table.py j1 "${BA[@]}" --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --lnns="$L0,80,100" --pad="$PAD" --h2json="$OUT/j1_h2.json" > "$OUT/j1_aswritten.log" 2>&1; D j1_as_written $? "(1: G5 as written fails at this L0)"
$N b1_ustar_table.py j1 --split "${BA[@]}" --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --lnns="$L0,80,100" --pad="$PAD" --h2json="$OUT/j1_h2.json" > "$OUT/j1_split.log" 2>&1; D j1_split $?
$N b1_ustar_table.py jscan "${BA[@]}" --ustar="$U" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --h2="$OUT/j1_h2.json" --json="$OUT/jscan.json" > "$OUT/jscan.log" 2>&1; D jscan $?
# controls (exit 1 = caught): the two mutations of the task, at this u*, and the wider checks of the new code
for m in dropP sign; do
  $N b5_path_review.py label --rp="$RP" --ustar="$U" --h=4 --numax=13 --L0="$L0" "${BA[@]}" --eta="$TUBE" --labrec="$OUT/labelflow.json" --rvlabel="$OUT/rv_label.json" --mutate=$m > "$OUT/ctl_label_$m.log" 2>&1; D "label --mutate=$m" $? "(1 = caught)"
  $N $FLOW flow "${FL[@]}" "${PL[@]}" --start="$OUT/b5_start_Kf.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" --mutate=$m > "$OUT/ctl_flow_$m.log" 2>&1; D "flow --mutate=$m" $? "(1 = caught)"
done
$N b1_ustar_table.py j1 --split --mutate=xgap "${BA[@]}" --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --pad="$PAD" --h2json="$OUT/j1_h2_mut.json" > "$OUT/ctl_j1_xgap.log" 2>&1; D "j1 --split --mutate=xgap" $? "(1 = caught)"
$N b1_ustar_table.py j1 --split --mutate=xb5 "${BA[@]}" --ustar="$U" --rp="$RP" --label="$OUT/labelflow.json" --b5="$OUT/b5_real.json" --b5x="$OUT/b5x.json" --z1file="$OUT/inner_M1.json" --lnn="$L0" --pad="$PAD" --h2json="$OUT/j1_h2_mut.json" > "$OUT/ctl_j1_xb5.log" 2>&1; D "j1 --split --mutate=xb5" $? "(1 = caught)"
$N b1_ustar_table.py b7 --lnmin=55 --mutate=JD "${BA[@]}" --rp="$RP" --adj="$OUT/b7_adjoint.json" --label="$OUT/labelchain.json" --jump="$OUT/jump_Kf.json" --ce_deriv="$OUT/jump_box.json" --step=5 > "$OUT/ctl_b7_JD.log" 2>&1; D "b7 --mutate=JD (0 = its convention for caught)" $?
# controls of the tube file and the cell table (exit 1 = caught); a repeated --eta= wins, so the flow reads the control's file
$PY - "$TUBE" "$OUT/ctl_tube_1024.json" <<'P'
import json, sys
d = json.load(open(sys.argv[1]))
for v in d["eta"].values():
    v[1] -= 10                                                 # every bound / 1024
json.dump(d, open(sys.argv[2], "w"), indent=1)
P
$N b1_ustar_E7_check.py lemmaS --rp="$RP" --eta="$OUT/ctl_tube_1024.json" > "$OUT/ctl_lemmaS_tube1024.log" 2>&1; D "lemmaS check, tube / 1024" $? "(1 = caught)"
$N $FLOW flow "${FL[@]}" "${PL[@]}" --eta="$OUT/ctl_tube_1024.json" --start="$OUT/b5_start_Kf.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" > "$OUT/ctl_flow_tube1024.log" 2>&1; D "flow, tube / 1024" $? "(1 = caught)"
if [ "$BALL" = tight ]; then   # the stored file of the default ball (chains A to E4), given to a run of the tight ball
  $N $FLOW flow "${FL[@]}" "${PL[@]}" --eta="b5_path_review_lemmaS_rp$RP.json" --start="$OUT/b5_start_Kf.json" --h8="$H8" --rvflow="$OUT/rv_flow.json" --rvT="$OUT/rv_T.json" > "$OUT/ctl_flow_e4tube.log" 2>&1; D "flow, the E4 lemma S file" $? "(1 = caught)"
  $N b1_ustar_E7_check.py lemmaS --rp="$RP" --eta="b5_path_review_lemmaS_rp$RP.json" > "$OUT/ctl_lemmaS_e4tube.log" 2>&1; D "lemmaS check, the E4 lemma S file" $? "(0: a valid tube of the default ball)"
fi
if [ "$CELLS" = panel ]; then
  $PY - "$OUT/cells.json" "$OUT/ctl_cells_x0.7.json" <<'P'
import json, sys
d = json.load(open(sys.argv[1]))
top = max(c["R_phi"] for c in d["cells"])
for c in d["cells"]:
    if c["R_phi"] != top:
        c["R_phi"] *= 0.7                                      # every R_Phi but the largest, 30 % low
json.dump(d, open(sys.argv[2], "w"), indent=1)
P
  $N b1_ustar_E7_check.py cellsR --only=0,60 --ustar="$U" --r1="$R1" --rp="$RP" --L0="$L0" "${BA[@]}" --eta="$TUBE" --cells="$OUT/ctl_cells_x0.7.json" > "$OUT/ctl_cellsR_x0.7.log" 2>&1; D "cellsR, every R_Phi but the largest x 0.7" $? "(1 = caught)"
fi
# every program that called lemma S logged which ball it used (b5_bounds.py's first line on stderr): none may have used another
if grep -h "^b5_bounds: lemma S ball" "$OUT"/*.log | grep -v "ball $BALL$"; then D ball_audit 1 "(a program used another ball than $BALL)"; else D ball_audit 0 "(every program that called lemma S used $BALL: $(grep -l "^b5_bounds: lemma S ball" "$OUT"/*.log | wc -l) logs)"; fi
