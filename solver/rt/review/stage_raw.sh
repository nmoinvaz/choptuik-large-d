#!/bin/bash
# stage_raw.sh: copy my outputs into the raw folder of the rawpush worktree (no third-party files)
set -e
S="$HOME/Source/out-1328rev"; R="$HOME/Source/rawpush.1326d/I1328-review-dh370"
mkdir -p "$R"/{states_sha,own,own/turn,own/mut,own/turn_mut,solver_resid,faults,derivation}
cp "$S"/r_*.log "$S"/r_*.json "$S"/r2_*.log "$S"/r2_*.json "$R"/own/
cp "$S"/delta_cone.log "$S"/delta_cone.py "$R"/own/
cp "$S"/turn/out/*kt60.log "$S"/turn/out/*kt60.json "$R"/own/turn/ 2>/dev/null || true
cp "$S"/turn/out/*mut*.log "$S"/turn/out/*mut*.json "$R"/own/turn_mut/ 2>/dev/null || true
cp "$S"/mut/* "$R"/own/mut/
cp "$S"/resid_*.log "$R"/solver_resid/
cp "$S"/faultruns/*.log "$S"/faultruns/*.json "$S"/faultruns/*.rts "$S"/faultruns/batch.sh "$S"/faultruns/run_fault.sh "$R"/faults/ 2>/dev/null || true
cp "$S"/solver_mutate.log "$S"/d1_compare.log "$R"/solver_resid/ 2>/dev/null || true
cp "$S"/d1_*.log "$R"/derivation/
(cd "$S" && sha256sum states/*.rts turn/*.rts) > "$R"/states_sha/sha256.txt
ls "$R"/faults | head -0
