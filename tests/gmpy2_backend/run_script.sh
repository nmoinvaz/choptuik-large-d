#!/bin/bash
# OUT=<dir> run_script.sh <tag> <python> <nogmpy 0|1> <dir under the repository> <script> [args...]: one timed run
# under nice 10, outputs in $OUT/scripts/<tag>.* (.out, .err, .backend, .rc, .time)
S=${OUT:?set OUT to the output directory}
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
tag=$1; py=$2; nogmpy=$3; dir=$4; shift 4
mkdir -p "$S/scripts"
echo running > "$S/scripts/$tag.rc"
cd "$ROOT/$dir" || exit 9
{ date -u '+start %Y-%m-%d %H:%M:%S'; uptime; } > "$S/scripts/$tag.time"
if [ "$nogmpy" = 1 ]; then
  MPMATH_NOGMPY=1 "$py" -c "import mpmath.libmp as l; print(l.BACKEND)" > "$S/scripts/$tag.backend"
  MPMATH_NOGMPY=1 nice -n 10 /usr/bin/time -l "$py" "$@" > "$S/scripts/$tag.out" 2> "$S/scripts/$tag.err"
else
  env -u MPMATH_NOGMPY "$py" -c "import mpmath.libmp as l; print(l.BACKEND)" > "$S/scripts/$tag.backend"
  env -u MPMATH_NOGMPY nice -n 10 /usr/bin/time -l "$py" "$@" > "$S/scripts/$tag.out" 2> "$S/scripts/$tag.err"
fi
rc=$?
echo "$rc" > "$S/scripts/$tag.rc"
exit "$rc"
