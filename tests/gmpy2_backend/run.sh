#!/bin/bash
# OUT=<dir> run.sh <tag> <python> <nogmpy 0|1> <check_numbers args...>: one timed run of cn_dump.py under nice 10,
# outputs in $OUT/runs/<tag>.* (.out, .err with /usr/bin/time -l's lines, .values, .meta, .rc, .time)
S=${OUT:?set OUT to the output directory}
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
tag=$1; py=$2; nogmpy=$3; shift 3
mkdir -p "$S/runs"
cd "$ROOT" || exit 9
echo running > "$S/runs/$tag.rc"
{ date -u '+start %Y-%m-%d %H:%M:%S'; uptime; } > "$S/runs/$tag.time"
if [ "$nogmpy" = 1 ]; then
  MPMATH_NOGMPY=1 nice -n 10 /usr/bin/time -l "$py" "$HERE/cn_dump.py" "$ROOT" "$S/runs/$tag.values" "$S/runs/$tag.meta" "$@" \
    > "$S/runs/$tag.out" 2> "$S/runs/$tag.err"
else
  env -u MPMATH_NOGMPY nice -n 10 /usr/bin/time -l "$py" "$HERE/cn_dump.py" "$ROOT" "$S/runs/$tag.values" "$S/runs/$tag.meta" "$@" \
    > "$S/runs/$tag.out" 2> "$S/runs/$tag.err"
fi
rc=$?
echo "$rc" > "$S/runs/$tag.rc"
{ date -u '+end %Y-%m-%d %H:%M:%S'; uptime; } >> "$S/runs/$tag.time"
exit "$rc"
