#!/bin/bash
cd "$HOME/Source/out-1328rev/faults"
for n in "$@"; do
  t0=$(date +%s)
  touch $n/src/*.rs
  ( cd $n && CARGO_TARGET_DIR=$HOME/Source/out-1328rev/faults/target nice -n 10 cargo build --offline --profile quick -j 2 2>&1 | tail -2 )
  cp target/quick/rtshoot rtshoot_$n
  echo "$n built in $(( $(date +%s)-t0 )) s"
done
echo ALLBUILT
