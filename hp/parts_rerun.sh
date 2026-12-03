#!/usr/bin/env bash
# Runs the scripts that read delta_all.csv, delta_qd.csv or delta_series.csv parts, one at a time at nice 10, into OUTDIR,
# so that the output of two versions of the readers can be compared (#1165, notes/DD_PARTS.md).
#
#   cd hp && ./parts_rerun.sh OUTDIR RAWSUB [PY]
#
# RAWSUB holds anm-mac/run_trend_pin3_qd{3,4,6,7,8,9} of the raw-data repository (chain_vs_series.py's default folders):
#   git -C ../choptuik-large-d-raw archive origin/main anm-mac/run_trend_pin3_qd3 ... | tar -x -C RAWSUB
# Each command's exit code goes to OUTDIR/exit_codes.txt. Nothing is written inside the repository.
set -u
OUT=${1:?OUTDIR}
RAW=${2:?RAWSUB}
PY=${3:-python3}
mkdir -p "$OUT"
HERE=$(cd "$(dirname "$0")" && pwd)
cd "$HERE" || exit 2
: > "$OUT/exit_codes.txt"
run() {  # name, command...
    local name=$1; shift
    local t0; t0=$(date -u '+%Y-%m-%d %H:%M:%S')
    nice -n 10 "$@" > "$OUT/$name.txt" 2>&1
    echo "$name exit $? ($t0 UTC) $*" >> "$OUT/exit_codes.txt"
}
run eeg_gap_d16_18 "$PY" ../solver/basics/eeg_gap.py data/delta_all.csv --deg=16,18
run qd_remainder "$PY" qd_remainder.py
run chain_vs_series "$PY" chain_vs_series.py "$RAW"
run track_c_csv "$PY" track_c.py csv "--out=$OUT/delta_series.csv"
run track_c_real "$PY" track_c.py real "--out=$OUT/track_c_real.json"
run track_c_fold "$PY" track_c_fold.py run "--out=$OUT/track_c_fold.json"
