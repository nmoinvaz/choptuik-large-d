#!/bin/bash
# far_whole.sh OUT_DIR: writes data/far_whole_q.csv (far_whole.py q, the contraction number of nk_point.py's State against rho, D 60, M 13 centre),
# data/far_whole_runs.csv (far_whole.py table over the nk_forecast.py logs fc60_base.log, fc60_x33.log and fc60_r048.log of OUT_DIR, made by far_whole.py save at rho 41/1024 and 48/1024),
# and checks the saved block inverse (far_whole.py sv). Run from solver/inner_conv.
O=${1:?OUT_DIR}; PY=${PY:-python3}; S=${S:-/home/nathan/Source/out-89low/states}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
nice -n 19 $PY far_whole.py q "$S/u_13_90_60.npz" --csv=data/far_whole_q.csv --Jc=90 --Mc=13 --M2=21 --d1=28 --dN=40
$PY far_whole.py table --csv=data/far_whole_runs.csv "D60_rho41_M33_float64=$O/fc60_base.log" "D60_rho41_M33_exact=$O/fc60_x33.log" "D60_rho48_M33_exact=$O/fc60_r048.log"
$PY far_whole.py sv "$O/V_D60_M33.npz"
