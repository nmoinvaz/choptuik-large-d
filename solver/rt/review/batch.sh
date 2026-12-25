#!/bin/bash
# batch.sh: fault runs one after another: Fk STATE TAG ITER
cd "$HOME/Source/out-1328rev/faultruns"
for job in "F4 first_D4_M48 D4 6" "F5 first_D4_M48 D4 6" "F6 first_D4_M48 D4 6" "F7 first_D4_M48 D4 6" "F2 first_D3.05_M64 D305 6"; do
  set -- $job
  timeout 3000 ./run_fault.sh "$@"
  echo "$job finished $(date -u +%H:%M)" >> batch.done
done
