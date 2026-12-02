#!/bin/bash
# #1108: the real fits. From hp/i1108: bash run_real.sh OUTDIR RAWCLONE FE FW FEW [LISTS]
# RAWCLONE = a checkout of the raw-data repository holding I1098-mac-a/ladder_records/D*/direct_s.jsonl.
# DS = the D list (default the 20 points; add 10000 20000 for the 22-point ladder; out file names carry the count).
# FE, FW, FEW = F of the e, w and e+w sets from their planted runs; r from R (default 0.055).
{
PY=${PY:-python3}
OUT=${1:?outdir}; RAW=${2:?raw}; FE=${3:?F e}; FW=${4:?F w}; FEW=${5:?F e+w}
R=${R:-0.055}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
cd "$HERE/.." || exit 1
DL=""
DS=${DS:-"250 300 360 432 519 622 747 896 1000 1291 1549 2000 2231 2828 3214 4000 4628 5555 6666 8000"}
for d in $DS; do DL="$DL $RAW/I1098-mac-a/ladder_records/D$d"; done
nice -n 10 $PY ladder_fit.py real $DL --vars=e --F=$FE --out="$OUT/real_e.json" > "$OUT/real_e.log" 2>&1; echo "e rc $?"
nice -n 10 $PY ladder_fit.py real $DL --vars=w --r=$R --F=$FW --out="$OUT/real_w.json" > "$OUT/real_w.log" 2>&1; echo "w rc $?"
nice -n 10 $PY ladder_fit.py real $DL --vars=w --r=$R --F=$FE --out="$OUT/real_w_Fe.json" > "$OUT/real_w_Fe.log" 2>&1; echo "w at F e rc $?"
nice -n 10 $PY ladder_fit.py real $DL --vars=e,w --r=$R --F=$FEW --out="$OUT/real_ew.json" > "$OUT/real_ew.log" 2>&1; echo "ew rc $?"
exit
}
