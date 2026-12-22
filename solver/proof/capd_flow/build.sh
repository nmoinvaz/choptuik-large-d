#!/usr/bin/env bash
# ./build.sh [output]: build capd_flow against a CAPD build made by ../capd_check/build.sh (CAPD 6.1.0, commit 37057e58,
# multiprecision on).
# On Apple Silicon CAPD must be configured with -DCAPD_INTERVAL_TYPE=NATIVE (../review_189/build.sh has the commands).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
CAPD_DIR=${CAPD_DIR:-$HOME/.cache/capd_check/CAPD}
CFG="$CAPD_DIR/build/bin/capd-config"
EXTRA=()
if [ -d /opt/homebrew/include ]; then EXTRA=(-I/opt/homebrew/include -L/opt/homebrew/lib); fi
OUT=${1:-$HERE/build/capd_flow}
mkdir -p "$HERE/build"
# shellcheck disable=SC2046
"${CXX:-c++}" -O3 $("$CFG" --cflags) -o "$OUT" "$HERE/capd_flow.cpp" ${EXTRA[@]+"${EXTRA[@]}"} $("$CFG" --libs) \
  -lmpfr -lgmp
echo "built $OUT"
