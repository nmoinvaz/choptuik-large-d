#!/usr/bin/env bash
# Build CAPD and capd_flow on Linux in a folder of its own, then repeat one stop of the M = 7 pilot there.
#
#   ./pilot.sh <folder> <cover dir> <mac pilot log>
#
# <folder>          gets CAPD/ (6.1.0, commit 37057e58, checked), bin/capd_flow and pilot.log; nothing else is written
# <cover dir>       the stored covering, raw I360-win2/m7_cert015/cover/lemma6b1_runs_M7_cert015
# <mac pilot log>   the Mac's log of the same stop, pilot_mac.log in the raw folder of this task
# Environment: JOBS (default 9) for the build, PY (default python3) with mpmath, CXX (default g++); CPATH and
# LIBRARY_PATH if MPFR and GMP are not in the system folders.
#
# The stop is row 21's first disc past its start (arc21_1), from the stored set at |u| = 45.54, with run_full.py's
# settings. Rule, fixed before any run: PASS when every one of the 51 real components overlaps the stored disc and the
# Mac's interval, and every radius is within a factor 2 of the Mac's. MPFR rounds the same everywhere, but CAPD chooses
# its steps with functions that may differ in the last bit between x86 and arm, so equal digits are reported and not
# required.
# Exit status: 0 PASS, 3 the rule fails, 1 a missing tool or a failed build.
set -euo pipefail
[ $# -eq 3 ] || { sed -n '2,16p' "$0"; exit 2; }
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1/bin"
DIR=$(cd "$1" && pwd)
COVER=$2
MAC=$3
JOBS=${JOBS:-9}
PY=${PY:-python3}
export CXX=${CXX:-g++} CC=${CC:-gcc}
COMMIT=37057e5899bccaa6cd5701057b7e6ea5e232ef8b
export CAPD_DIR="$DIR/CAPD"

for t in git cmake make "$CXX" "$PY"; do command -v "$t" > /dev/null || { echo "missing: $t"; exit 1; }; done
if ! printf '#include <gmpxx.h>\n#include <mpfr.h>\nint main() { return mpfr_get_version() == nullptr; }\n' |
    "$CXX" -x c++ - -o "$DIR/bin/probe" -lmpfr -lgmp 2> "$DIR/probe.err"; then
  echo "missing: the MPFR and GMP headers (Fedora: dnf install mpfr-devel gmp-devel); see $DIR/probe.err"
  exit 1
fi
"$PY" -c 'import mpmath' || { echo "missing: mpmath in $PY (set PY)"; exit 1; }
[ -f "$COVER/row_21_inputs.json" ] && [ -f "$MAC" ] || { echo "missing: $COVER/row_21_inputs.json or $MAC"; exit 1; }

if [ ! -d "$CAPD_DIR/.git" ]; then git clone --quiet https://github.com/CAPDGroup/CAPD.git "$CAPD_DIR"; fi
git -C "$CAPD_DIR" checkout --quiet "$COMMIT"
[ "$(git -C "$CAPD_DIR" rev-parse HEAD)" = "$COMMIT" ] && [ -z "$(git -C "$CAPD_DIR" status --porcelain -uno)" ] ||
  { echo "CAPD is not a clean checkout of $COMMIT"; exit 1; }
echo "CAPD $COMMIT, $("$CXX" --version | head -1)"
if [ ! -f "$CAPD_DIR/build/libcapd.a" ]; then
  nice -n 10 cmake -S "$CAPD_DIR" -B "$CAPD_DIR/build" -DCMAKE_BUILD_TYPE=Release -DCAPD_ENABLE_MULTIPRECISION=ON \
    -DCAPD_INTERVAL_TYPE=NATIVE > "$DIR/cmake.log" 2>&1 || { tail -20 "$DIR/cmake.log"; exit 1; }
  nice -n 10 cmake --build "$CAPD_DIR/build" -j "$JOBS" --target capd > "$DIR/make.log" 2>&1 ||
    { grep -E 'error|Error' "$DIR/make.log" | head -20; exit 1; }
fi
nice -n 10 "$HERE/build.sh" "$DIR/bin/capd_flow"
export CAPD_FLOW="$DIR/bin/capd_flow"

"$PY" "$HERE/field_check.py" --M=7
if "$PY" "$HERE/field_check.py" --M=7 --mutate=sign > "$DIR/field_mutation.log"; then
  echo "the field check's mutation passed"; exit 3
fi

"$PY" "$HERE/flow_io.py" start6b1 "$COVER/ray.json" "$DIR/start21.txt" --set=21
"$PY" "$HERE/flow_io.py" path6b1 "$COVER/ray.json" "$COVER/row_21_inputs.json" "$DIR/row21.txt" --from=21 --stops=2
read -r -a SETTINGS <<< "$("$PY" "$HERE/run_full.py" settings)"
nice -n 10 "$CAPD_FLOW" 7 c0 "$DIR/start21.txt" "$DIR/row21.txt" "${SETTINGS[@]}" > "$DIR/pilot.log"
grep -E '^(STOP|DONE)' "$DIR/pilot.log"
rc=0
"$PY" "$HERE/flow_io.py" b1 "$COVER/ray.json" "$COVER/row_21_inputs.json" "$DIR/pilot.log" || rc=3
"$PY" "$HERE/flow_io.py" same "$DIR/pilot.log" "$MAC" --factor=2 || rc=3
awk '/^DONE/ {printf "CPU seconds per step: %.1f (give it to run_full.py as --rate)\n", $5 / $3}' "$DIR/pilot.log"
[ $rc -eq 0 ] && echo "PILOT: PASS" || echo "PILOT: FAIL"
exit $rc
