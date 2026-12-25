#!/bin/bash
# run_fault.sh Fk STATE TAG ITER : faulted resid at the true state, then faulted newton, then faulted resid of its result
cd "$HOME/Source/out-1328rev/faultruns"
F=$1; S=$2; T=$3; IT=${4:-5}
B=../faults/rtshoot_$F
export RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
nice -n 10 $B resid ../states/$S.rts > ${F}_${T}.resid0.log 2>&1
t0=$(date +%s)
nice -n 10 $B newton ../states/$S.rts ${F}_${T}.rts --iter=$IT > ${F}_${T}.newton.log 2>&1
echo "newton wall $(( $(date +%s)-t0 )) s" >> ${F}_${T}.newton.log
[ -f ${F}_${T}.rts ] && nice -n 10 $B resid ${F}_${T}.rts > ${F}_${T}.resid1.log 2>&1
echo DONE >> ${F}_${T}.newton.log
