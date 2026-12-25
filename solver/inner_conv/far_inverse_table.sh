#!/bin/bash
# far_inverse_table.sh STATES_DIR LOG_DIR: writes data/far_inverse.csv, the scans of far_inverse.py (K0, r 0.055 unless named): the defect of each
# parametrix against J at D 60, 50 and 40, and against N, L and r at D 60 and J 90 (#89). Run from solver/inner_conv.
S=${1:-/home/nathan/Source/out-89low/states}; O=${2:-.}; PY=${PY:-python3}; C=$(mktemp -u /tmp/far_inverse.XXXXXX.csv)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for D in 60 50 40; do for J in 60 90 150 250 400; do
  nice -n 19 $PY far_inverse.py scan $S/u_13_90_$D.npz --r=0.055 --J=$J --N=30 --L=14 --nc=10 --csv=$C > "$O/scan_D${D}_J$J.log" || exit 1
done; done
nice -n 19 $PY far_inverse.py scan $S/u_13_90_60.npz --r=0.055 --J=90 --N=90 --L=14 --nc=45 --csv=$C > "$O/scan_D60_J90_N90.log" || exit 1
nice -n 19 $PY far_inverse.py scan $S/u_13_90_60.npz --r=0.055 --J=90 --N=60 --L=22 --nc=30 --csv=$C > "$O/scan_D60_J90_L22.log" || exit 1
nice -n 19 $PY far_inverse.py scan $S/u_13_90_60.npz --r=0.04 --J=90 --N=60 --L=14 --nc=30 --csv=$C > "$O/scan_D60_J90_r04.log" || exit 1
F=$(mktemp -u /tmp/far_inverse_factors.XXXXXX.csv)
for D in 60 50 40; do for r in 0.04 0.055; do $PY far_inverse.py factors $S/u_13_90_$D.npz --r=$r --csv=$F > /dev/null || exit 1; done; done
mv "$C" data/far_inverse.csv; mv "$F" data/far_inverse_factors.csv
