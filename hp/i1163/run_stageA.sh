#!/bin/bash
# Stage A of #1163: F of R at D 20000, F of P and of P + d (b3) at D 20000, then T, R, and P with its b3 at D 50000.
# The far point's code and kernel through far_eval.py, one process at a time, nice 10, 6 threads. Exit codes are logged.
#     IN=<inputs folder> RAW=<raw folder's stageA> PY=<python> ./run_stageA.sh
IN=${IN:?}; RAW=${RAW:?}; PY=${PY:-/Users/nathan/venv-314/bin/python}
H=$(cd "$(dirname "$0")" && pwd)
cd "${TMPDIR:-/tmp}" || exit 1
run() { # name, args...
  n=$1; shift
  echo "$(date -u '+%Y-%m-%d %H:%M:%S') start $n" >> $RAW/stageA_run.log
  nice -n 10 $PY -I -u $H/far_eval.py "$@" > $RAW/$n.log 2>&1
  rc=$?
  echo "$(date -u '+%Y-%m-%d %H:%M:%S') end $n rc $rc" >> $RAW/stageA_run.log
  return $rc
}
L20=$IN/I1098-mm5/ladder/D20000/tail_nk
L50=$IN/I1098-mm5/ladder/D50000/tail
run F_R20000 F $RAW/F_R20000.jsonl $L20/release_ls_h23_D20000.0000.npz --tag=R20000
run b3_P20000 b3 $RAW/b3_P20000.jsonl $RAW/P20000.npz $RAW/P20000_pert_n0p.npz $RAW/P20000_pert_n2c.npz \
    $RAW/P20000_pert_mh.npz --tag=P20000,P20000_n0p,P20000_n2c,P20000_mh
run F_T50000 F $RAW/F_T50000.jsonl $L50/h13_M48_ph.npz --tag=T50000
# B1 at D 50000: 7.8028e-12 to 3 digits, else stop
$PY -I -c "
import json,sys
F=json.loads(open('$RAW/F_T50000.jsonl').readline())['Fmax']
sys.exit(0 if abs(F-7.8028e-12)<=5e-4*7.8028e-12 else 1)" || { echo "B1 failed at D 50000: stop" >> $RAW/stageA_run.log; exit 1; }
run F_R50000 F $RAW/F_R50000.jsonl $L50/release_ls_h17_D50000.0000.npz --tag=R50000
run b3_P50000 b3 $RAW/b3_P50000.jsonl $RAW/P50000.npz $RAW/P50000_pert_n0p.npz --tag=P50000,P50000_n0p
echo "$(date -u '+%Y-%m-%d %H:%M:%S') stage A done" >> $RAW/stageA_run.log
