#!/bin/bash
# #1108: the real 20-point w fit at the F_w calibrated at 40 seeds (and e at its 40-seed F). From hp/i1108:
#   bash run_real_s40.sh OUTDIR RAWCLONE FE40 FW40      (F values from seeds40/planted_{e,w}.json, ladder X)
{
PY=${PY:-python3}
OUT=${1:?outdir}; RAW=${2:?raw}; FE=${3:?F e}; FW=${4:?F w}
R=${R:-0.055}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT"
cd "$HERE/.." || exit 1
DL=""
DS=${DS:-"250 300 360 432 519 622 747 896 1000 1291 1549 2000 2231 2828 3214 4000 4628 5555 6666 8000"}
for d in $DS; do DL="$DL $RAW/I1098-mac-a/ladder_records/D$d"; done
nice -n 10 $PY ladder_fit.py real $DL --vars=e --F=$FE --out="$OUT/real_e40.json" > "$OUT/real_e40.log" 2>&1; echo "e rc $?"
nice -n 10 $PY ladder_fit.py real $DL --vars=w --r=$R --F=$FW --out="$OUT/real_w40.json" > "$OUT/real_w40.log" 2>&1; echo "w rc $?"
exit
}
