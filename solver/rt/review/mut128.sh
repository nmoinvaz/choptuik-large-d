#!/bin/bash
cd "$HOME/Source/out-1328rev"
for m in dtau mu nolin shift kk1; do
  OPENBLAS_NUM_THREADS=1 nice -n 10 ~/Source/venv-1326k/bin/python rt_indep.py turn/w_D3.001_M128.rts --kc=60 --ks=80 --kt=60 --dps=40 --mutate=$m --json=turn/out/w_D3.001_M128_mut_$m.json > turn/out/w_D3.001_M128_mut_$m.log 2>&1
done
echo ALLMUT > turn/out/mut128.done
