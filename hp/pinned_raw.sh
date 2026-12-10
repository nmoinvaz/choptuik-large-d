#!/bin/bash
# pinned_raw.sh RAW_CLONE DIR: make DIR the raw-data tree that hp/data/delta_all.csv is built from while #1097 is
# open. It is a worktree of the raw-data repository at a4f16c63, the last commit before the #903 and #966 chains'
# states moved the chain_fit backbone, with the later direct solves (I1087-mm5, I1088-*), the ladder records
# (I1098-mac-a/ladder_records, I1098-mm5/ladder/D50000/record, I1177-win2 with the two held-out full solves of #1177),
# the D 6.875 low-D record and the tau-mapped gamma's records (I1072-dh370, I1078-win2, I1078-dh370, which export_lowD.py --verify reads, and I1176-dh170, which
# freezing_cut.py and kf21_rows.py read) and the lifts of #1231 (every I1231-* folder, which export_lowD.py's LIFT_TASKS
# reads) overlaid from the clone's origin/main.
#
#   bash hp/pinned_raw.sh ../choptuik-large-d-raw ../raw-pinned
#   cd hp && python3 export_delta_all.py ../../raw-pinned --verify
#
# Keep DIR outside /tmp: macOS prunes files there that were not read for about three days.
set -euo pipefail
raw=$1
dir=$2
git -C "$raw" fetch -q origin
git -C "$raw" worktree add -q --detach "$dir" a4f16c63
cd "$dir"
overlay=(I1087-mm5 I1098-mac-a/ladder_records I1098-mm5/ladder/D50000/record I1177-win2 I1149-macm3/d6875.jsonl I1072-dh370 I1078-win2 I1078-dh370 I1176-dh170)
while IFS= read -r d; do overlay+=("$d"); done < <(git ls-tree -d --name-only origin/main | grep -E '^I(1088|1231)-')
git checkout origin/main -- "${overlay[@]}"
echo "pinned raw tree at $(git rev-parse --short HEAD) with ${#overlay[@]} overlays from origin/main $(git rev-parse --short origin/main)"
