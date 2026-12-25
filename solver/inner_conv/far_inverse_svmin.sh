#!/bin/bash
# far_inverse_svmin.sh STATES_DIR: writes data/far_inverse_svmin.csv, the smallest singular values of conv.py's block Jacobian per D and radius
# (far_inverse.py svmin), then data/far_inverse_rho.csv, the far defects against the radius r (far_inverse.py scan, K0, J 90, N 30, L 14), then data/far_inverse_svmin_M.csv, the same at D 60 for M 13, 21 and 33 (states m60_M_90_60.npz of STATES_DIR/../states-wh, made by conv.py). Run from solver/inner_conv.
S=${1:-/home/nathan/Source/out-89low/states}; PY=${PY:-python3}; C=$(mktemp -u /tmp/far_inverse_svmin.XXXXXX.csv); R=$(mktemp -u /tmp/far_inverse_rho.XXXXXX.csv)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for D in 200 100 80 60 50 45 40; do
  nice -n 19 $PY far_inverse.py svmin "$S/u_13_90_$D.npz" --rho=0.035,0.04,0.045,0.055,0.065,0.075 --csv="$C" > /dev/null || exit 1
done
for D in 60 50 40; do for r in 0.04 0.055 0.065 0.075; do
  nice -n 19 $PY far_inverse.py scan "$S/u_13_90_$D.npz" --r=$r --J=90 --N=30 --L=14 --nc=10 --csv="$R" > /dev/null || exit 1
done; done
M=$(mktemp -u /tmp/far_inverse_svmin_M.XXXXXX.csv)
W=${2:-/home/nathan/Source/out-89wh/states}
nice -n 19 $PY far_inverse.py svmin "$S/u_13_90_60.npz" --rho=0.04,0.055 --csv="$M" > /dev/null || exit 1
for m in 21 33; do nice -n 19 $PY far_inverse.py svmin "$W/m60_${m}_90_60.npz" --rho=0.04,0.055 --csv="$M" > /dev/null || exit 1; done
mv "$M" data/far_inverse_svmin_M.csv
mv "$C" data/far_inverse_svmin.csv; mv "$R" data/far_inverse_rho.csv
