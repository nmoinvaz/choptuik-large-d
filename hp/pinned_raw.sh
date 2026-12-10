#!/bin/bash
# pinned_raw.sh RAW_CLONE DIR: make DIR the raw-data tree that hp/data/delta_all.csv is built from while #1097 is
# open. It is a worktree of the raw-data repository at a4f16c63, the last commit before the #903 and #966 chains'
# states moved the chain_fit backbone, with the later direct solves (I1087-mm5, I1088-*), the ladder records
# (I1098-mac-a/ladder_records, I1098-mm5/ladder/D50000/record, I1177-win2 with the two held-out full solves of #1177),
# the D 6.875 low-D record and the tau-mapped gamma's records (I1072-dh370, I1078-win2, I1078-dh370, which export_lowD.py --verify reads, and I1176-dh170, which
# freezing_cut.py and kf21_rows.py read) and the lifts of #1231 (the I1231-* folders export_lowD.py's LIFT_TASKS reads)
# overlaid from the clone's origin/main. The overlays are the rows of hp/data/raw_sources.csv with overlay 1
# (python3 hp/raw_sources.py overlay); a new folder goes in with raw_sources.py add, and raw_sources.py check finds a
# registered folder that is missing. PYTHON names the interpreter (default python3; raw_sources.py needs no packages).
#
#   bash hp/pinned_raw.sh ../choptuik-large-d-raw ../raw-pinned
#   cd hp && python3 export_delta_all.py ../../raw-pinned --verify
#
# Keep DIR outside /tmp: macOS prunes files there that were not read for about three days.
set -euo pipefail
raw=$1
dir=$2
pin=a4f16c63
git -C "$raw" fetch -q origin
overlay=()
while IFS= read -r d; do overlay+=("$d"); done < <("${PYTHON:-python3}" "$(dirname "$0")/raw_sources.py" overlay --raw="$raw")
[ ${#overlay[@]} -gt 0 ] || { echo "pinned_raw.sh: raw_sources.py overlay listed no folder" >&2; exit 1; }
git -C "$raw" worktree add -q --detach "$dir" "$pin"
cd "$dir"
git checkout origin/main -- "${overlay[@]}"
echo "pinned raw tree at $(git rev-parse --short HEAD) with ${#overlay[@]} overlays from origin/main $(git rev-parse --short origin/main)"
