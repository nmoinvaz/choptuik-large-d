#!/usr/bin/env bash
# Theorem B(3) at u* = 0.00855 as one chain (proof/B3_chain.md): every link in order, every record recomputed into OUT/run, resumable.
#   bash b3_chain.sh OUT [RAW]      from solver/proof; about 30 min on 4 processes at nice 10 (OUT/done.txt has each link's time)
#   B3_DRY=1 bash b3_chain.sh OUT   prints "link<TAB>reads<TAB>writes<TAB>command" for every link and runs nothing (b3_chain_map.py reads this)
#   OUT/run     the folder every link runs in: the chain's own records and symlinks to the scripts, to data/ and to the sibling code folders, so a link
#               that opens a record by a hard-coded name finds the chain's own record or fails; OUT/trace/<link>.trace lists the data files each
#               link opened (R or W), and b3_chain_check.py trace fails on one the link does not declare; OUT/done.txt has "link exit N sec S"
#               (a control wants the exit it names); OUT/logs/<link>.log the output
#   RAW         a checkout of the raw-data repository (I364-b7m3-cx-sprite/ and others), only for the comparison with the stored complex records
# A link whose records all exist and whose exit in done.txt is the wanted one is skipped. Needs python-flint 0.9.0, no 80-bit longdouble.
# Stored inputs, not recomputed: the one datum a link reads is data/A_M_refine_M3_c.json (A(3)'s centre: hier.py then refine, 11 min); the sibling code
# folders of solver/ and the constants copied into programs from records (fixed_point_M.ZEROS, b8m3_cert's box, b8m3_h8's rho_S) are tested by
# b3_chain_check.py (R9). Not read by any link, and the only inputs of the theorem that cost more than an hour: Theorem A(3)'s covering of lemma
# 6b1(3) (183 discs, 3.5 h of process time, proof/A_lemmas_M.md 7) and lemma 6a(3)'s hull (lemma6_jump_M.py --box, about 1 h), which A(3) rests on;
# and the label flow from z1 = 1e-4 (85 min, proof/B7_M3_review.md 3) behind the check of the Groenwall tail, a check and not a link.
# One more stored input, read by a path the program builds (j1_h2_path_M3.py `actual_z1`, `bridge`): the double-precision |Z1| of n0_inner.py at u* = 0.0085,
# I364-j1-sprite/inner_M3_u0.0085.json of the raw-data repository, found at ../../../choptuik-large-d-raw of OUT/run; it only sets a flag printed
# and stored with the h2 row ("above"), no bound uses it, and a run without it gives the same bounds (links J6 and C6 list it as @RAW/...).
# Time: about 30 min on 4 processes (A(3)'s box 7.5 min, Lemma P's box 7.5 min, each label flow 11 min, the rest minutes).
set -u
OUT=${1:?OUT}; RAW=${2:-}
[ -n "${B3_DRY:-}" ] || { mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd); }
HERE=$(cd "$(dirname "$0")" && pwd)
PY=${PYTHON:-python3}
RUN=$OUT/run
REAL_B=1e-9;  REAL_F=5781         # lemma S's tube over the real box x^ +- 1e-9 (A(3)'s zero lies within 4.7e-10 of x^): rho_box / 339.11 = 5780.2
CX_B=2e-9;    CX_F=16080          # over the complex box |Re|, |Im| <= 2e-9 (covers X_C by squares, 1.783e-9): rho_box / 339.11 = 16079.5
KAPPA=1.0001                      # the bound B7 takes on the polydisc; b3_chain_check.py kappa fails when the measured product is above it
TG=0.0033,0.0048,0.00855          # the chain's path targets, the last one u* itself
if [ -n "${B3_TODAY:-}" ]; then   # the stored run: the complex links read the real J-arc and (H8) records, and B8's complex side was run at b = 1.5e-9
  JARC_CX=b8m3_lcj_arc_M3_L82.json; H8_CX=j1_close_M3_h8.json; B8_B=1.5e-9
else
  JARC_CX=cx/b8/lcj_arc_cx_${CX_B}_L82.json; H8_CX=cx/b8/h8_cx_$CX_B.json; B8_B=$CX_B
fi
[ -n "${B3_DRY:-}" ] || mkdir -p "$OUT/logs" "$OUT/trace" "$OUT/trace_site" "$RUN/data" "$RUN/cx/b8" "$RUN/ctl"

if [ -z "${B3_DRY:-}" ]; then
  for f in "$HERE"/*.py "$HERE"/b3_chain.sh; do ln -sf "$f" "$RUN/"; done        # b3_chain.sh too: b3_chain_map.py runs it dry
  for d in "$HERE"/*/; do n=$(basename "$d"); [ "$n" = data ] || ln -sfn "${d%/}" "$RUN/$n"; done
  for d in "$HERE"/../*/; do n=$(basename "$d"); [ "$n" = proof ] || ln -sfn "${d%/}" "$OUT/$n"; done   # sibling code folders: n0_margin.py and n0_inner.py import from HERE/../inner_stokes, ../inner_pert
  for f in "$HERE"/data/*; do n=$(basename "$f"); [ "$n" = A_M_box_M3_1e-10.json ] || ln -sf "$f" "$RUN/data/"; done   # the box record is link A1's
  cat > "$OUT/trace_site/sitecustomize.py" <<'EOF'
import os, sys
_F = os.environ.get("B3_TRACE")
if _F:
    _busy = [False]
    def _hook(ev, args):
        if ev != "open" or _busy[0]:
            return
        p = args[0]
        if not isinstance(p, str) or not p.endswith((".json", ".jsonl", ".csv", ".npz", ".txt", ".log")):
            return
        _busy[0] = True
        try:
            fl = args[2] if isinstance(args[2], int) else 0
            md = args[1] if isinstance(args[1], str) else ""
            w = bool(fl & 3) or any(c in md for c in "wax+")
            fd = os.open(_F, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)
            os.write(fd, (("W" if w else "R") + "\t" + os.path.abspath(p) + "\n").encode())
            os.close(fd)
        finally:
            _busy[0] = False
    sys.addaudithook(_hook)
EOF
fi

# run ID "reads" "writes" want command...   reads/writes: paths from OUT/run, @ = a stored input; want: the exit the link must give
run() {
  local id=$1 reads=$2 writes=$3 want=$4; shift 4
  if [ -n "${B3_DRY:-}" ]; then printf '%s\t%s\t%s\t%s\t%s\n' "$id" "$reads" "$writes" "$want" "$*"; return 0; fi
  local w ok=1 got
  for w in $writes; do [ -s "$RUN/$w" ] || ok=0; done
  got=$(grep "^$id exit " "$OUT/done.txt" 2>/dev/null | tail -n 1 | awk '{print $3}')
  if [ "$ok" = 1 ] && [ "${got:-x}" = "$want" ]; then echo "skip $id"; return 0; fi
  local t0=$(date +%s)
  ( cd "$RUN" && PYTHONPATH="$OUT/trace_site" B3_TRACE="$OUT/trace/$id.trace" "$@" ) > "$OUT/logs/$id.log" 2>&1
  local rc=$?
  echo "$id exit $rc sec $(( $(date +%s) - t0 )) want $want" >> "$OUT/done.txt"
  [ "$rc" = "$want" ]
}
N="nice -n 10 $PY"
CXP="$N b7_M3_complex.py"

# ---------- the links (each lane is one process; lanes run side by side)
laneA() {   # Theorem A(3)'s box, Lemma P(3)
  run A1_box "@data/A_M_refine_M3_c.json" "data/A_M_box_M3_1e-10.json" 0 \
      $N certify_M.py box 3 --centre=data/A_M_refine_M3_c.json --use_out --h=1e-10 --w=4e-16 --out=data/A_M_box_M3_1e-10.json --log=A1_box.log &&
  run A2_krawczyk "data/A_M_box_M3_1e-10.json" "" 0 $N certify_M.py krawczyk --box=data/A_M_box_M3_1e-10.json --hier &&
  run P1_box "data/A_M_box_M3_1e-10.json" "b7_M3_box_M3.json" 0 $N b7_M3.py box --M=3 --out=b7_M3_box_M3.json &&
  run P2_adjoint "b7_M3_box_M3.json" "b7_M3_adj_M3_0.00855.json" 0 \
      $N b7_M3.py adjoint --M=3 --box=b7_M3_box_M3.json --ustar=0.00855 --out=b7_M3_adj_M3_0.00855.json &&
  run P3_check "b7_M3_box_M3.json b7_M3_adj_M3_0.00855.json" "" 0 $N b7_M3.py check --M=3 --adj=b7_M3_adj_M3_0.00855.json --box=b7_M3_box_M3.json &&
  run S0_cover "data/A_M_box_M3_1e-10.json" "b7_M3_complex_cover.json" 0 $CXP cover --json=b7_M3_complex_cover.json
}
laneB() {   # lemma S's tubes, H5's constants on (0, u*], the label flow at real p
  run S1_tube_real "" "tube_real_$REAL_B.csv tube_real_$REAL_B.json" 0 \
      $N lemma6_tube_box.py tubes --M=3 --K=3 --boxes=$REAL_B --json=tube_real_$REAL_B.json --csv=tube_real_$REAL_B.csv &&
  run S2_tube_cx "" "cx/tube_cx_$CX_B.json" 0 $CXP tube --box=$CX_B --K=3 --json=cx/tube_cx_$CX_B.json &&
  run J1_seg "" "j1_close_M3_seg_0.00855.json" 0 \
      $N j1_close_M3.py seg --u=0.00855 --box=$REAL_B --tubefac=$REAL_F --out=j1_close_M3_seg_0.00855.json &&
  run J2_eps "" "j1_close_M3_eps.json" 0 $N j1_close_M3.py flows --box=$REAL_B --tubefac=$REAL_F --out=j1_close_M3_eps.json &&
  run J3_flow "" "j1_close_M3_flow_0.00855.json" 0 \
      $N j1_labelflow_M3_rev.py flow --M=3 --ustar=0.00855 --z1=5.042898757493765e-4 --U_far=1900 --piece_far=0.05 --box=$REAL_B --tubefac=$REAL_F --json=j1_close_M3_flow_0.00855.json
}
laneBx() {  # the same over the complex box
  run C1_seg "" "cx/seg_cx_${CX_B}_0.00855.json" 0 \
      $CXP exec j1_close_M3.py seg --u=0.00855 --box=$CX_B --tubefac=$CX_F --out=cx/seg_cx_${CX_B}_0.00855.json &&
  run C2_eps "" "cx/eps_cx_$CX_B.json" 0 $CXP exec j1_close_M3.py flows --box=$CX_B --tubefac=$CX_F --out=cx/eps_cx_$CX_B.json &&
  run C3_flow "" "cx/flow_cx_${CX_B}_0.00855.json" 0 \
      $CXP exec j1_labelflow_M3_rev.py flow --M=3 --ustar=0.00855 --z1=5.042898757493765e-4 --U_far=1900 --piece_far=0.05 --box=$CX_B --tubefac=$CX_F --json=cx/flow_cx_${CX_B}_0.00855.json
}
laneC() {   # B8(3): Lemma LC, (H8)(ii), Lemma J on the arc, the J-arc certificate; over the real box `uniq` and the complex box
  run B1_lc "" "lc_arc82.jsonl lip82.json" 0 $N b8m3_lc.py lip 82 --M=3 --box=uniq --outer=arc --out=lc_arc82.jsonl --lipout=lip82.json &&
  run B2_lcj "lc_arc82.jsonl" "b8m3_lcj_arc_M3_L82.json" 0 $N b8m3_lcj.py --log=lc_arc82.jsonl --L0=82 --outer=arc --json=b8m3_lcj_arc_M3_L82.json &&
  run B3_h8 "" "b8m3_h8_uniq_d0_2.43e7.json" 0 $N b8m3_h8.py 66,70,73,82,100 --box=uniq --d0=2.43e7 --json=b8m3_h8_uniq_d0_2.43e7.json &&
  run B3b_h8list "b8m3_h8_uniq_d0_2.43e7.json" "j1_close_M3_h8.json" 0 $PY b3_chain_check.py h8list --rec=b8m3_h8_uniq_d0_2.43e7.json --out=j1_close_M3_h8.json &&
  run B3_h8_ctl_L65 "" "" 1 $N b8m3_h8.py 65 --box=uniq --d0=2.43e7 &&
  run JA1_check "" "jarc_check_M3_L82_uniq.json" 0 $N jarc_check.py --M=3 --L0=82 --box=uniq --ngrid=24 --npts=8 --json=jarc_check_M3_L82_uniq.json &&
  run JA2_cert "lc_arc82.jsonl jarc_check_M3_L82_uniq.json" "jarc_M3_L82_uniq.json" 0 \
      $N jarc_cert.py --M=3 --L0=82 --box=uniq --rec=lc_arc82.jsonl --check=jarc_check_M3_L82_uniq.json --json=jarc_M3_L82_uniq.json &&
  run JA3_check100 "" "jarc_check_M3_L100_uniq_h82.json" 0 $N jarc_check.py --M=3 --L0=100 --box=uniq --ngrid=24 --npts=8 --json=jarc_check_M3_L100_uniq_h82.json &&
  run JA4_mono100 "lc_arc82.jsonl jarc_check_M3_L100_uniq_h82.json jarc_M3_L82_uniq.json" "jarc_mono_M3_L100_h82.json" 0 \
      $N jarc_cert.py --M=3 --L0=100 --box=uniq --hL=82 --rec=lc_arc82.jsonl --check=jarc_check_M3_L100_uniq_h82.json --compare=jarc_M3_L82_uniq.json --json=jarc_mono_M3_L100_h82.json &&
  run CB1_lc_scan "" "cx/b8/lc_scan_${B8_B}_L82.jsonl" 0 $N b8m3_lc.py scan 82 --box=$B8_B --outer=arc --out=cx/b8/lc_scan_${B8_B}_L82.jsonl &&
  run CB2_lc_lip "" "cx/b8/lc_lip_${B8_B}_L82.jsonl cx/b8/lip_${B8_B}_L82.json" 0 \
      $N b8m3_lc.py lip 82 --box=$B8_B --outer=arc --out=cx/b8/lc_lip_${B8_B}_L82.jsonl --lipout=cx/b8/lip_${B8_B}_L82.json &&
  run CB3_h8 "" "cx/b8/h8_raw_$B8_B.json" 0 $N b8m3_h8.py 66,73,82,100 --box=$B8_B --d0=2.43e7 --json=cx/b8/h8_raw_$B8_B.json &&
  run CB3b_h8list "cx/b8/h8_raw_$B8_B.json" "cx/b8/h8_cx_$B8_B.json" 0 $PY b3_chain_check.py h8list --rec=cx/b8/h8_raw_$B8_B.json --out=cx/b8/h8_cx_$B8_B.json &&
  run CB4_jarc "cx/b8/lc_lip_${B8_B}_L82.jsonl" "cx/b8/lcj_arc_cx_${B8_B}_L82.json" 0 \
      $CXP jarc --box=$B8_B --log=cx/b8/lc_lip_${B8_B}_L82.jsonl --L0=82 --json=cx/b8/lcj_arc_cx_${B8_B}_L82.json &&
  if [ "$B8_B" != "$CX_B" ]; then
    run CB2b_lc_lip "" "cx/b8/lc_lip_${CX_B}_L82.jsonl cx/b8/lip_${CX_B}_L82.json" 0 \
        $N b8m3_lc.py lip 82 --box=$CX_B --outer=arc --out=cx/b8/lc_lip_${CX_B}_L82.jsonl --lipout=cx/b8/lip_${CX_B}_L82.json || return 1
  fi &&
  run CB5_jarc_check "" "jarc_check_M3_L82_$CX_B.json" 0 $N jarc_check.py --M=3 --L0=82 --box=$CX_B --ngrid=24 --npts=8 --json=jarc_check_M3_L82_$CX_B.json &&
  run CB6_jarc_cert "cx/b8/lc_lip_${CX_B}_L82.jsonl jarc_check_M3_L82_$CX_B.json" "jarc_M3_L82_$CX_B.json" 0 \
      $N jarc_cert.py --M=3 --L0=82 --box=$CX_B --rec=cx/b8/lc_lip_${CX_B}_L82.jsonl --check=jarc_check_M3_L82_$CX_B.json --json=jarc_M3_L82_$CX_B.json
}
laneD() {   # H2 along the paths to the targets at real p, the closing at real p
  run J4_path_a "" "j1_close_M3_path.json" 0 \
      $N j1_h2_path_M3.py path --M=3 --targets=0.0033,0.0048 --box=$REAL_B --tubefac=$REAL_F --json=j1_close_M3_path.json &&
  run J4_path_b "" "b7_M3_path_far.json" 0 \
      $N j1_h2_path_M3.py path --M=3 --targets=0.00855 --box=$REAL_B --tubefac=$REAL_F --json=b7_M3_path_far.json
}
laneE() {   # the same paths over the complex box
  run C4_path_a "" "cx/path_cx_${CX_B}_U1.json" 0 \
      $CXP exec j1_h2_path_M3.py path --M=3 --targets=0.0033,0.0048 --box=$CX_B --tubefac=$CX_F --json=cx/path_cx_${CX_B}_U1.json &&
  run C4_path_b "" "cx/path_cx_${CX_B}_U2.json" 0 \
      $CXP exec j1_h2_path_M3.py path --M=3 --targets=0.00855 --box=$CX_B --tubefac=$CX_F --json=cx/path_cx_${CX_B}_U2.json
}
laneF() {
  run J5_peak_a "" "j1_close_M3_peak.json" 0 \
      $N j1_close_M3.py peak --targets=0.0033,0.0048 --box=$REAL_B --tubefac=$REAL_F --out=j1_close_M3_peak.json &&
  run J5_peak_b "" "b7_M3_peak_far.json" 0 \
      $N j1_close_M3.py peak --targets=0.00855 --box=$REAL_B --tubefac=$REAL_F --out=b7_M3_peak_far.json
}
laneG() {
  run C5_peak_a "" "cx/peak_cx_${CX_B}_U1.json" 0 \
      $CXP exec j1_close_M3.py peak --targets=0.0033,0.0048 --box=$CX_B --tubefac=$CX_F --out=cx/peak_cx_${CX_B}_U1.json &&
  run C5_peak_b "" "cx/peak_cx_${CX_B}_U2.json" 0 \
      $CXP exec j1_close_M3.py peak --targets=0.00855 --box=$CX_B --tubefac=$CX_F --out=cx/peak_cx_${CX_B}_U2.json
}

laneH1() {  # the anchors and H1's data term at real p
  run J6_h2 "j1_close_M3_path.json b7_M3_path_far.json @RAW/I364-j1-sprite/inner_M3_u0.0085.json" "j1_close_M3_h2.json" 0 \
      $N j1_close_M3.py h2 --path=j1_close_M3_path.json,b7_M3_path_far.json --pad=1e-12 --lnn=100 --out=j1_close_M3_h2.json &&
  run J7_inputs "j1_close_M3_h2.json" "j1_close_M3_inputs.json" 0 \
      $N j1_close_M3.py inputs --h2=j1_close_M3_h2.json --lnn=100 --box=$REAL_B --tubefac=$REAL_F --out=j1_close_M3_inputs.json &&
  run J8_start "j1_close_M3_h8.json" "j1_close_M3_start.json" 0 \
      $N j1_close_M3.py start --h8=j1_close_M3_h8.json --box=$REAL_B --tubefac=$REAL_F --out=j1_close_M3_start.json &&
  run J9_chain "j1_close_M3_h2.json j1_close_M3_path.json b7_M3_path_far.json j1_close_M3_seg_0.00855.json" "b7_M3_h2_chain_Tustar.json" 0 \
      $N b7_M3.py chainrec --chain=$TG --lnn=100 --pad=1e-12 --anchor=0.0026 --paths=b7_M3_path_far.json --out=b7_M3_h2_chain_Tustar.json
}
laneH2() {  # the region (M) and the closing at real p (after the peaks)
  run J10_region "b7_M3_h2_chain_Tustar.json j1_close_M3_path.json b7_M3_path_far.json j1_close_M3_peak.json b7_M3_peak_far.json" "j1_close_M3_region_Tustar_L100.json" 0 \
      $N j1_close_M3.py region --lnn=100 --pad=1e-12 --bridge=b7_M3_h2_chain_Tustar.json --path=j1_close_M3_path.json,b7_M3_path_far.json --peak=j1_close_M3_peak.json,b7_M3_peak_far.json --box=$REAL_B --tubefac=$REAL_F --out=j1_close_M3_region_Tustar_L100.json &&
  run J11_close "j1_close_M3_seg_0.00855.json j1_close_M3_flow_0.00855.json j1_close_M3_eps.json j1_close_M3_inputs.json b7_M3_h2_chain_Tustar.json j1_close_M3_peak.json b7_M3_peak_far.json b8m3_lcj_arc_M3_L82.json j1_close_M3_path.json b7_M3_path_far.json" "b7_M3_close_Tustar.json" 0 \
      $N j1_close_M3.py close --seg=j1_close_M3_seg_0.00855.json --flows=j1_close_M3_flow_0.00855.json --eps=j1_close_M3_eps.json --inputs=j1_close_M3_inputs.json --h2=b7_M3_h2_chain_Tustar.json --peak=j1_close_M3_peak.json,b7_M3_peak_far.json --jarc=b8m3_lcj_arc_M3_L82.json --path=j1_close_M3_path.json,b7_M3_path_far.json --ustar=0.00855 --lnn=100 --out=b7_M3_close_Tustar.json &&
  run P4_ell "b7_M3_adj_M3_0.00855.json j1_close_M3_flow_0.00855.json j1_close_M3_eps.json j1_close_M3_seg_0.00855.json" "" 0 $N b7_M3.py ell --M=3 --adj=b7_M3_adj_M3_0.00855.json
}
laneI1() {  # the complex records that need the paths
  local W=cx/work_$CX_B
  run C6_h2 "cx/path_cx_${CX_B}_U1.json cx/path_cx_${CX_B}_U2.json @RAW/I364-j1-sprite/inner_M3_u0.0085.json" "cx/h2_cx_$CX_B.json" 0 \
      $CXP h2cx --path=cx/path_cx_${CX_B}_U1.json,cx/path_cx_${CX_B}_U2.json --box=$CX_B --tubefac=$CX_F --pad=1e-12 --lnn=100 --out=cx/h2_cx_$CX_B.json &&
  run C7_inputs "cx/h2_cx_$CX_B.json" "cx/inputs_cx_$CX_B.json" 0 \
      $CXP exec j1_close_M3.py inputs --h2=cx/h2_cx_$CX_B.json --lnn=100 --box=$CX_B --tubefac=$CX_F --out=cx/inputs_cx_$CX_B.json &&
  run C8_start "$H8_CX" "cx/start_cx_$CX_B.json" 0 \
      $CXP exec j1_close_M3.py start --h8=$H8_CX --box=$CX_B --tubefac=$CX_F --out=cx/start_cx_$CX_B.json &&
  run C9_mkwork "cx/seg_cx_${CX_B}_0.00855.json cx/flow_cx_${CX_B}_0.00855.json cx/eps_cx_$CX_B.json cx/h2_cx_$CX_B.json cx/path_cx_${CX_B}_U1.json cx/path_cx_${CX_B}_U2.json" "$W/j1_close_M3_path.json $W/j1_close_M3_seg_0.00855.json $W/j1_close_M3_flow_0.00855.json $W/j1_close_M3_eps.json $W/j1_close_M3_h2.json" 0 \
      $CXP mkwork --dir=$W --seg=cx/seg_cx_${CX_B}_0.00855.json --flow=cx/flow_cx_${CX_B}_0.00855.json --eps=cx/eps_cx_$CX_B.json --h2=cx/h2_cx_$CX_B.json --paths=cx/path_cx_${CX_B}_U1.json,cx/path_cx_${CX_B}_U2.json &&
  run C10_chain "$W/j1_close_M3_path.json $W/j1_close_M3_h2.json $W/j1_close_M3_seg_0.00855.json" "cx/h2chain_cx_${CX_B}_U.json" 0 \
      $CXP chainreccx --work=$W --box=$CX_B --tubefac=$CX_F --chain=$TG --lnn=100 --pad=1e-12 --anchor=0.0026 --out=cx/h2chain_cx_${CX_B}_U.json
}
laneI2() {  # the complex region and closing (after the peaks), kappa
  local W=cx/work_$CX_B
  run C11_region "cx/h2chain_cx_${CX_B}_U.json cx/path_cx_${CX_B}_U1.json cx/path_cx_${CX_B}_U2.json cx/peak_cx_${CX_B}_U1.json cx/peak_cx_${CX_B}_U2.json" "cx/region_cx_${CX_B}_U.json" 0 \
      $CXP exec j1_close_M3.py region --lnn=100 --pad=1e-12 --bridge=cx/h2chain_cx_${CX_B}_U.json --path=cx/path_cx_${CX_B}_U1.json,cx/path_cx_${CX_B}_U2.json --peak=cx/peak_cx_${CX_B}_U1.json,cx/peak_cx_${CX_B}_U2.json --box=$CX_B --tubefac=$CX_F --out=cx/region_cx_${CX_B}_U.json &&
  run C12_close "cx/seg_cx_${CX_B}_0.00855.json cx/flow_cx_${CX_B}_0.00855.json cx/eps_cx_$CX_B.json cx/inputs_cx_$CX_B.json cx/h2chain_cx_${CX_B}_U.json cx/peak_cx_${CX_B}_U1.json cx/peak_cx_${CX_B}_U2.json $JARC_CX cx/path_cx_${CX_B}_U1.json cx/path_cx_${CX_B}_U2.json" "cx/close_cx_${CX_B}_U.json" 0 \
      $CXP exec j1_close_M3.py close --seg=cx/seg_cx_${CX_B}_0.00855.json --flows=cx/flow_cx_${CX_B}_0.00855.json --eps=cx/eps_cx_$CX_B.json --inputs=cx/inputs_cx_$CX_B.json --h2=cx/h2chain_cx_${CX_B}_U.json --peak=cx/peak_cx_${CX_B}_U1.json,cx/peak_cx_${CX_B}_U2.json --jarc=$JARC_CX --path=cx/path_cx_${CX_B}_U1.json,cx/path_cx_${CX_B}_U2.json --ustar=0.00855 --lnn=100 --out=cx/close_cx_${CX_B}_U.json &&
  run C13_b7cx "$W/j1_close_M3_path.json $W/j1_close_M3_seg_0.00855.json $W/j1_close_M3_flow_0.00855.json $W/j1_close_M3_eps.json $W/j1_close_M3_h2.json b7_M3_adj_M3_0.00855.json data/A_M_box_M3_1e-10.json b7_M3_path_far.json#real j1_close_M3_flow_0.00855.json#real j1_close_M3_eps.json#real j1_close_M3_seg_0.00855.json#real j1_close_M3_h2.json#real j1_close_M3_path.json#real" "cx/b7cx_${CX_B}_Uchain.json" 0 \
      $CXP b7cx --work=$W --box=$CX_B --tubefac=$CX_F --adj=b7_M3_adj_M3_0.00855.json --lnmin=100 --chain=$TG --chain_lnn=100 --chain_anchor=0.0026 --paths_real=b7_M3_path_far.json --out=cx/b7cx_${CX_B}_Uchain.json &&
  run K1_kappa "cx/b7cx_${CX_B}_Uchain.json" "" 0 $PY b3_chain_check.py kappa --rec=cx/b7cx_${CX_B}_Uchain.json --kappa=$KAPPA
}
laneRV() {  # the second reader's step of B7(3): chi by a forward variational solve, the label frame, the Krawczyk and degree tests with the exact constant and the tail
  run RV1_chi "data/A_M_box_M3_1e-10.json" "chi_M3_u0.00855.json" 0 \
      $N b7_M3_check.py chi --box=data/A_M_box_M3_1e-10.json --M=3 --xil=0.0924662100445346467537528857218 --N=60 --tol=1e-85 --out=chi_M3_u0.00855.json &&
  run RV2_kframe "" "kframe_V_ref_M3.json" 0 $N b3_chain_check.py kframe --out=kframe_V_ref_M3.json &&
  run RV3_b7 "data/A_M_box_M3_1e-10.json j1_close_M3_flow_0.00855.json j1_close_M3_eps.json kframe_V_ref_M3.json chi_M3_u0.00855.json b7_M3_adj_M3_0.00855.json b7_M3_path_far.json b7_M3_result_Tustar.json" "b7_check_Tustar_repaired.json" 0 \
      $N b3_chain_check.py rvb7 --rec=b7_M3_result_Tustar.json --out=b7_check_Tustar_repaired.json -- --M=3 --box=data/A_M_box_M3_1e-10.json --flow=j1_close_M3_flow_0.00855.json --eps=j1_close_M3_eps.json --vref=kframe_V_ref_M3.json --chi=chi_M3_u0.00855.json --chirec=b7_M3_adj_M3_0.00855.json --path=b7_M3_path_far.json --rho=exact --sigma=ball --kappa=$KAPPA
}
laneV0() {  # records for the check's controls: a segment record made at another tube, ln n0 and u* (2 s each)
  run V1_seg_smalltube "" "ctl/seg_smalltube.json" 0 $N j1_close_M3.py seg --u=0.00855 --box=$REAL_B --tubefac=1000 --out=ctl/seg_smalltube.json &&
  run V2_seg_L120 "" "ctl/seg_L120.json" 0 $N j1_close_M3.py seg --u=0.00855 --L0=120 --box=$REAL_B --tubefac=$REAL_F --out=ctl/seg_L120.json &&
  run V3_seg_u0045 "" "ctl/seg_u0.0045.json" 0 $N j1_close_M3.py seg --u=0.0045 --box=$REAL_B --tubefac=$REAL_F --out=ctl/seg_u0.0045.json
}
laneV() {   # the map of the run, the check on it, the trace, the comparison with the stored records, and the controls (each wants exit 1)
  local MAPR=$OUT/map_run.csv
  run V4_map "" "" 0 $PY b3_chain_map.py --run=$RUN --csv=$MAPR &&
  run V5_check "" "" 0 $PY b3_chain_check.py check --map=$MAPR --run=$RUN ${RAW:+--raw=$RAW} &&
  run V6_trace "" "" 0 $PY b3_chain_check.py trace --run=$RUN --map=$MAPR &&
  run V7_compare "" "" 0 $PY b3_chain_check.py compare --run=$RUN ${RAW:+--raw=$RAW} &&
  run V8_ctl_tube "" "" 1 $PY b3_chain_check.py check --map=$MAPR --run=$RUN --swap=j1_close_M3_seg_0.00855.json=$RUN/ctl/seg_smalltube.json
  run V9_ctl_lnn "" "" 1 $PY b3_chain_check.py check --map=$MAPR --run=$RUN --swap=j1_close_M3_seg_0.00855.json=$RUN/ctl/seg_L120.json
  run V10_ctl_ustar "" "" 1 $PY b3_chain_check.py check --map=$MAPR --run=$RUN --swap=j1_close_M3_seg_0.00855.json=$RUN/ctl/seg_u0.0045.json
  run V11_ctl_writer "" "" 1 $PY b3_chain_check.py check --map=$MAPR --run=$RUN --add_read=J11_close:j1_close_M3_scan.json
  run V13_ctl_trace "" "" 1 $PY b3_chain_check.py trace --run=$RUN --mutate=undeclare
  run V14_ctl_kappa "" "" 1 $PY b3_chain_check.py kappa --rec=cx/b7cx_${CX_B}_Uchain.json --kappa=1.000001
  run V15_ctl_h2box "" "" 1 $PY b3_chain_check.py check --map=$MAPR --run=$RUN --mutate=h2box
  run V12_ctl_compare "" "" 1 $PY b3_chain_check.py compare --run=$RUN ${RAW:+--raw=$RAW} --mutate=bump
}
laneJ() {   # B7(3) and uniqueness
  run B7_final "b7_M3_adj_M3_0.00855.json data/A_M_box_M3_1e-10.json j1_close_M3_flow_0.00855.json j1_close_M3_eps.json j1_close_M3_seg_0.00855.json j1_close_M3_h2.json j1_close_M3_path.json b7_M3_path_far.json" "b7_M3_result_Tustar.json" 0 \
      $N b7_M3.py b7 --M=3 --adj=b7_M3_adj_M3_0.00855.json --lnmin=100 --kappa=$KAPPA --chain=$TG --chain_lnn=100 --chain_anchor=0.0026 --paths=b7_M3_path_far.json --out=b7_M3_result_Tustar.json
}

if [ -n "${B3_DRY:-}" ]; then
  laneA; laneB; laneBx; laneC; laneD; laneE; laneF; laneG; laneH1; laneI1; laneH2; laneI2; laneJ; laneRV; laneV0; laneV; exit 0
fi
echo "start $(date -u '+%Y-%m-%d %H:%M')" >> "$OUT/done.txt"
# phase 1: A(3) -> Lemma P (A); the tubes and the real label flow (B); the complex ones (Bx); B8, the J-arc and the paths (C, D, E): four processes
( laneA ) & ( laneB ) & ( laneBx ) & ( laneC; laneD; laneE ) &
wait
# phase 2: the peaks (F, G) and the records that need only the paths (H1, I1)
( laneF ) & ( laneG ) & ( laneH1 ) & ( laneI1 ) &
wait
# phase 3: the closings at real and complex p, B7
( laneH2 ) & ( laneI2 ) & ( laneJ; laneRV; laneV0 ) &
wait
# phase 4: the check on the run's own records, the controls, the comparison
laneV
echo "end $(date -u '+%Y-%m-%d %H:%M')" >> "$OUT/done.txt"
cat "$OUT/done.txt"
