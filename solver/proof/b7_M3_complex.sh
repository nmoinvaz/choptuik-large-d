#!/usr/bin/env bash
# The label side of B7(3) over the complex box x^ +- b(1+i), every record, from solver/proof (proof/B7_M3_complex.md 4).
#   bash b7_M3_complex.sh OUT B TUBEFAC [PROCS]       e.g. bash b7_M3_complex.sh $RAW 1.5e-9 12060
# OUT: the folder of the records (a task folder of the raw-data repository). TUBEFAC = ceil(rho_box / rho_centre) of `b7_M3_complex.py tube --box=B`
# (8041 at 1e-9, 12060 at 1.5e-9, 16080 at 2e-9). A step whose record exists is skipped. About 25 min on 3 processes at nice 10.
set -u
OUT=$1; B=$2; F=$3
PY=${PYTHON:-python3}
N="nice -n 10 $PY b7_M3_complex.py"
X="$N exec"
mkdir -p "$OUT"
step() { local f=$1; shift; if [ -s "$f" ]; then echo "skip $f"; else echo "run $*"; "$@" > "${f%.json}.log" 2>&1; echo "exit $? $f" >> "$OUT/done_$B.txt"; fi; }
step "$OUT/tube_cx_$B.json" $N tube --box=$B --K=3 --json="$OUT/tube_cx_$B.json"
step "$OUT/seg_cx_${B}_0.00855.json" $X j1_close_M3.py seg --u=0.00855 --box=$B --tubefac=$F --out="$OUT/seg_cx_${B}_0.00855.json"
step "$OUT/eps_cx_$B.json" $X j1_close_M3.py flows --box=$B --tubefac=$F --out="$OUT/eps_cx_$B.json"
step "$OUT/flow_cx_${B}_0.00855.json" $X j1_labelflow_M3_rev.py flow --M=3 --ustar=0.00855 --z1=5.042898757493765e-4 --U_far=1900 --piece_far=0.05 --box=$B --tubefac=$F --json="$OUT/flow_cx_${B}_0.00855.json"
step "$OUT/path_cx_${B}_J1.json" $X j1_h2_path_M3.py path --M=3 --targets=0.003,0.0036,0.0045,0.0058 --box=$B --tubefac=$F --json="$OUT/path_cx_${B}_J1.json" &
step "$OUT/path_cx_${B}_U.json" $X j1_h2_path_M3.py path --M=3 --targets=0.0033,0.0048,0.00855 --box=$B --tubefac=$F --json="$OUT/path_cx_${B}_U.json" &
wait
step "$OUT/peak_cx_$B.json" $X j1_close_M3.py peak --targets=0.003,0.0036,0.0045,0.0058,0.0033,0.0048,0.00855 --box=$B --tubefac=$F --out="$OUT/peak_cx_$B.json"
step "$OUT/h2_cx_$B.json" $N h2cx --path="$OUT/path_cx_${B}_J1.json,$OUT/path_cx_${B}_U.json" --box=$B --tubefac=$F --pad=1e-12 --lnn=82,100 --out="$OUT/h2_cx_$B.json"
step "$OUT/inputs_cx_$B.json" $X j1_close_M3.py inputs --h2="$OUT/h2_cx_$B.json" --lnn=82,100 --box=$B --tubefac=$F --out="$OUT/inputs_cx_$B.json"
step "$OUT/start_cx_$B.json" $X j1_close_M3.py start --h8=j1_close_M3_h8.json --box=$B --tubefac=$F --out="$OUT/start_cx_$B.json"
for L in 82 100; do
  step "$OUT/region_cx_${B}_L$L.json" $X j1_close_M3.py region --lnn=$L --pad=1e-12 --bridge="$OUT/h2_cx_$B.json" --path="$OUT/path_cx_${B}_J1.json,$OUT/path_cx_${B}_U.json" --peak="$OUT/peak_cx_$B.json" --box=$B --tubefac=$F --out="$OUT/region_cx_${B}_L$L.json"
done
step "$OUT/close_cx_$B.json" $X j1_close_M3.py close --seg="$OUT/seg_cx_${B}_0.00855.json" --flows="$OUT/flow_cx_${B}_0.00855.json" --eps="$OUT/eps_cx_$B.json" --inputs="$OUT/inputs_cx_$B.json" --h2="$OUT/h2_cx_$B.json" --peak="$OUT/peak_cx_$B.json" --jarc=b8m3_lcj_arc_M3_L82.json --path="$OUT/path_cx_${B}_J1.json,$OUT/path_cx_${B}_U.json" --ustar=0.00855 --lnn=82,100 --out="$OUT/close_cx_$B.json"
# the chain of B7_M3.md that ends at u* (targets 0.0033, 0.0048, 0.00855, ln n = 100) and B7's bounds over the polydisc
W="$OUT/work_$B"
$N mkwork --dir="$W" --seg="$OUT/seg_cx_${B}_0.00855.json" --flow="$OUT/flow_cx_${B}_0.00855.json" --eps="$OUT/eps_cx_$B.json" --h2="$OUT/h2_cx_$B.json" --paths="$OUT/path_cx_${B}_J1.json,$OUT/path_cx_${B}_U.json" > "$OUT/mkwork_$B.log" 2>&1
step "$OUT/h2chain_cx_${B}_U.json" $N chainreccx --work="$W" --box=$B --tubefac=$F --chain=0.0033,0.0048,0.00855 --lnn=100 --pad=1e-12 --anchor=0.0026 --out="$OUT/h2chain_cx_${B}_U.json"
step "$OUT/region_cx_${B}_U.json" $X j1_close_M3.py region --lnn=100 --pad=1e-12 --bridge="$OUT/h2chain_cx_${B}_U.json" --path="$OUT/path_cx_${B}_J1.json,$OUT/path_cx_${B}_U.json" --peak="$OUT/peak_cx_$B.json" --box=$B --tubefac=$F --out="$OUT/region_cx_${B}_U.json"
step "$OUT/close_cx_${B}_U.json" $X j1_close_M3.py close --seg="$OUT/seg_cx_${B}_0.00855.json" --flows="$OUT/flow_cx_${B}_0.00855.json" --eps="$OUT/eps_cx_$B.json" --inputs="$OUT/inputs_cx_$B.json" --h2="$OUT/h2chain_cx_${B}_U.json" --peak="$OUT/peak_cx_$B.json" --jarc=b8m3_lcj_arc_M3_L82.json --path="$OUT/path_cx_${B}_J1.json,$OUT/path_cx_${B}_U.json" --ustar=0.00855 --lnn=100 --out="$OUT/close_cx_${B}_U.json"
step "$OUT/b7cx_${B}_J1chain.json" $N b7cx --work="$W" --box=$B --tubefac=$F --lnmin=100 --out="$OUT/b7cx_${B}_J1chain.json"
step "$OUT/b7cx_${B}_Uchain.json" $N b7cx --work="$W" --box=$B --tubefac=$F --lnmin=100 --chain=0.0033,0.0048,0.00855 --chain_lnn=100 --chain_anchor=0.0026 --paths_real=b7_M3_path_far.json --out="$OUT/b7cx_${B}_Uchain.json"
