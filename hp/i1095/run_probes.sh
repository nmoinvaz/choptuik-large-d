#!/bin/bash
# #1095: the probes of terms not analytic at e = 1/n = 0, their controls, the shift controls and the second code
# (notes/LADDER_BAND.md, "Terms not analytic at 1/n = 0"). From hp/i1095: bash run_probes.sh OUTDIR [RAW]
# RAW = a directory holding the raw-data repository's I1098-mac-a/ladder_records (a checkout, or
# `git archive origin/main I1098-mac-a/ladder_records | tar -x -C RAW`); without it the real runs are skipped.
# PY = a Python with python-flint, mpmath, numpy and scipy. One process at nice 10; the whole script takes minutes.
# With RAW it ends with collate.py, which writes hp/i1095/probe_*.csv, shift_controls.csv and real_shift.csv.
{
PY=${PY:-python3}
OUT=${1:?outdir}
RAW=${2:-}
HERE=$(cd "$(dirname "$0")" && pwd)
HP=$(cd "$HERE/.." && pwd)
mkdir -p "$OUT"
OUT=$(cd "$OUT" && pwd)
X=$(cat "$HP/i1108/ladder_X.args")
X22=$(cat "$HP/i1108/ladder_X22.args")
FX=2.7154       # the record's F (planted_X_s20, hp/i1108/wfit.csv)
FX22=3.21474    # the 22-point fit's F (hp/data/ladder_fit_real22.json)
run() {  # name, then the command's arguments; the log gets the exit code on its last line
  local name=$1; shift
  nice -n 10 "$@" > "$OUT/$name.log" 2>&1
  local rc=$?
  echo "rc $rc" >> "$OUT/$name.log"
  echo "$name rc $rc"
}
cd "$HP" || exit 1
# written before the runs: the probes and their two controls (const must exit 1, e2 must exit 0)
for t in sqrt elog e2; do
  run probe_$t $PY ladder_fit.py probe --term=$t $X --sigma=1e-25 --F=$FX --out="$OUT/probe_$t.json" --csv="$OUT/probe_$t.csv"
done
run probe_const $PY ladder_fit.py probe --term=sqrt $X --sigma=1e-25 --F=$FX --mutate=const \
  --out="$OUT/probe_const.json" --csv="$OUT/probe_const.csv"
# added after the runs above: a 1-2-5 grid where the terms go from hidden to flagged, and the 22-point ladder
run probe_sqrt_fine $PY ladder_fit.py probe --term=sqrt $X --sigma=1e-25 --F=$FX \
  --cs=0,1e-21,2e-21,5e-21,1e-20,2e-20,5e-20,1e-19,2e-19,5e-19,1e-18 \
  --out="$OUT/probe_sqrt_fine.json" --csv="$OUT/probe_sqrt_fine.csv"
run probe_elog_fine $PY ladder_fit.py probe --term=elog $X --sigma=1e-25 --F=$FX \
  --cs=0,1e-19,2e-19,5e-19,1e-18,2e-18,5e-18,1e-17,2e-17,5e-17,1e-16 \
  --out="$OUT/probe_elog_fine.json" --csv="$OUT/probe_elog_fine.csv"
for t in sqrt elog; do
  run probe_${t}_X22 $PY ladder_fit.py probe --term=$t $X22 --sigma=1e-25 --F=$FX22 \
    --out="$OUT/probe_${t}_X22.json" --csv="$OUT/probe_${t}_X22.csv"
done
# the second code (--mutate=power must exit 1)
for t in sqrt elog; do run xcheck_$t $PY i1095/probe_crosscheck.py $X --term=$t; done
run xcheck_power $PY i1095/probe_crosscheck.py $X --term=sqrt --mutate=power
# the shift controls: the record's ladder, then ladders A and E20 at the sigma and F of raw I1098-mac/controls2_*.log
run controls_X $PY ladder_fit.py controls $X --ladder=X --F=$FX --sigma=1e-25 --out="$OUT/controls_X.json"
run controls_A $PY ladder_fit.py controls --ladder=A --F=3.03 --sigma=1e-23 --out="$OUT/controls_A.json"
run controls_E20 $PY ladder_fit.py controls --ladder=E20 --F=2.96 --sigma=1e-23 --out="$OUT/controls_E20.json"
for m in lowdeg var; do run control_${m}_A $PY ladder_fit.py controls --mutate=$m --ladder=A --F=3.03 --sigma=1e-23; done
# the real fit of record and its two shift controls, from RAW so that the records' paths are relative to it
if [ -n "$RAW" ]; then
  cd "$RAW" || exit 1
  DL=""
  for d in 250 300 360 432 519 622 747 896 1000 1291 1549 2000 2231 2828 3214 4000 4628 5555 6666 8000; do
    DL="$DL I1098-mac-a/ladder_records/D$d"
  done
  for m in none shift shift10; do
    MO=""; [ $m != none ] && MO="--mutate=$m"
    # shellcheck disable=SC2086
    run real_$m $PY "$HP/ladder_fit.py" real $DL --vars=e --F=$FX $MO --out="$OUT/real_$m.json"
  done
  cd "$HP" && $PY i1095/collate.py "$OUT"      # the tables of record, beside this script
fi
exit
}
