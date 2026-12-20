#!/bin/bash
# Review of #1077: the exporter must regenerate the 8 instance files of lean/DSS byte for byte.
#   bash lean/review/regen_check.sh WORKDIR [PYTHON] [RAW]   from the repository root; exit 0 iff all are identical
# WORKDIR is a scratch directory outside the repository; PYTHON an interpreter with python-flint (default python3).
# Without RAW the 8 files of M1capd, M1arb, M3cert and M5cert. RAW is the root of a clone of the raw-data repository
# (choptuik-large-d-raw): with it the 4 files of M3exc1 and M3exc2 are regenerated from it too (12 files).
{
set -u
S="$1"
PY="${2:-python3}"
RAW="${3:-}"
E=lean/tools/export_krawczyk.py
P=solver/proof
mkdir -p "$S"
run() {  # mode source name
  "$PY" "$E" "$1" "$2" "$3" "$S/$3.lean" || exit 2
  "$PY" "$E" "$1" "$2" "$3Wide" "$S/$3Wide.lean" --widen=1000000 || exit 2
}
run capd "$P/capd_check/results/capd_enclosures_1e-9.json" M1capd
run arb "$P/validated_int_krawczyk_1e-9.json" M1arb
run certM "$P/data/A_M_box_M3_1e-10.json" M3cert
run certM2 "$P/data/A_M2_box_M5_1e-10.json" M5cert
files="M1capd M1capdWide M1arb M1arbWide M3cert M3certWide M5cert M5certWide"
if [ -n "$RAW" ]; then
  runx() {  # name box point label
    for w in "" Wide; do
      "$PY" "$E" certM "$2" "$1$w" "$S/$1$w.lean" --point="$3" --proof="$P" --label="$4" ${w:+--widen=1000000} || exit 2
    done
  }
  D1="$RAW/I1079-macm3/levers/data"
  D2="$RAW/I1081-dh610/record_c"
  runx M3exc1 "$D1/A_M_box_M3x1E2_h1e-12_w1e-13.json" "$D1/A_M_point_M3x1E2.json" \
    "raw I1079-macm3/levers/data (choptuik-large-d-raw 143d4d5b)"
  runx M3exc2 "$D2/A_M_box_M3x2E2_h1e-13_w1e-13.json" "$D2/A_M_point_M3x2E2.json" \
    "raw I1081-dh610/record_c (choptuik-large-d-raw b4b2b018)"
  files="$files M3exc1 M3exc1Wide M3exc2 M3exc2Wide"
fi
bad=0
for f in $files; do
  if cmp -s "$S/$f.lean" "lean/DSS/$f.lean"; then echo "$f: identical"; else echo "$f: DIFFERS"; bad=1; fi
done
exit $bad
}
