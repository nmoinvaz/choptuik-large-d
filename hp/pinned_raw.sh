#!/bin/bash
# pinned_raw.sh RAW_CLONE DIR: make DIR the raw-data tree that hp/data/delta_all.csv is built from. This is the
# permanent recipe (#1097, the coordinator's decision of 2026-12-18): the chain_fit backbone stays on #603's run below
# the fold, so the gauge-rate screen's departure at D 256.1776 and the weak-pivot question, which arose only on the ks
# chains, do not apply. No row of delta_all.csv is a chain_fit row since f9710ef1; the backbone still feeds
# delta_replaced.csv and the inputs of delta_series.csv. DIR is a worktree of the raw-data repository at the commit
# pin (a4f16c63, the last before the #903 and #966 chains' states moved the chain_fit backbone), with the later
# folders the exports read overlaid from the clone's origin/main: the direct solves, the ladder records, the D 6.875
# low-D record, the tau-mapped gamma's records, the freezing cut's runs and the lifts of #1231. The overlays are the
# rows of hp/data/raw_sources.csv with overlay 1 (python3 hp/raw_sources.py overlay), where each one's reader and
# issue are noted; a new folder goes in with raw_sources.py add, and raw_sources.py check finds a registered folder
# that is missing. PYTHON names the interpreter (default python3; raw_sources.py needs no packages).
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
