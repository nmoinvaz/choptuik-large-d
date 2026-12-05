#!/bin/bash
# Stage B/C of #1163: F, one NK step and B4 at each state of one D, one process at a time, nice 10, 6 threads.
# The preconditioner chain: PC0 attached to the first state; a state that refreshes it saves the new one to LOCAL (not
# pushed, 24 MB each), which the next state starts from. Exit codes are logged.
#     IN=<inputs> RAW=<raw folder's stage dir> LOCAL=<pc dir> PC0=<pc npz> ./run_step.sh TAG:STATE.npz [TAG:STATE.npz ...]
IN=${IN:?}; RAW=${RAW:?}; LOCAL=${LOCAL:?}; PC0=${PC0:?}; PY=${PY:-/Users/nathan/venv-314/bin/python}
H=$(cd "$(dirname "$0")" && pwd)
cd "${TMPDIR:-/tmp}" || exit 1
mkdir -p "$RAW" "$LOCAL"
PC=$PC0
for item in "$@"; do
  tag=${item%%:*}; state=${item#*:}
  mkdir -p "$RAW/$tag"
  echo "$(date -u '+%Y-%m-%d %H:%M:%S') start $tag pc $(basename "$PC")" >> "$RAW/step_run.log"
  nice -n 10 $PY -I -u "$H/far_eval.py" step "$RAW/$tag/step_$tag.jsonl" "$state" --tag="$tag" --pc="$PC" \
      --pc_save="$LOCAL/pc_$tag.npz" --step_out="$RAW/$tag/d_$tag.npz" > "$RAW/$tag/step_$tag.log" 2>&1
  rc=$?
  echo "$(date -u '+%Y-%m-%d %H:%M:%S') end $tag rc $rc" >> "$RAW/step_run.log"
  [ $rc -eq 0 ] || exit $rc
  [ -f "$LOCAL/pc_$tag.npz" ] && PC="$LOCAL/pc_$tag.npz"
done
echo "$(date -u '+%Y-%m-%d %H:%M:%S') done" >> "$RAW/step_run.log"
