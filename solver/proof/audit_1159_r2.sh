#!/bin/bash
# Round 2 of the #1159 step-1 audit: the quick subcommands that reach the numpy sites round 1 (audit_1159.sh) does not,
# on the stored inputs of data/ only (the same bytes on every platform). About 10 seconds.
# Usage:  bash solver/proof/audit_1159_r2.sh OUTDIR [TAG]     (PY=python3 by default)
# Then:   python3 detla_audit.py compare OTHER/A_fpm1.log.tsv OUTDIR/A_fpm1.log.tsv   (also diag1, d2check, chart3)
PY=${PY:-python3}
OUT=${1:?usage: audit_1159_r2.sh OUTDIR [TAG]}
TAG=${2:-A}
cd "$(dirname "$0")" || exit 9
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$OUT"
audit() { local name=$1; shift; $PY detla_audit.py --log="$OUT/${TAG}_$name" ${STANDIN:+--standin=$STANDIN} -- "$@" > "$OUT/${TAG}_$name.out" 2>&1; echo "$name exit $?"; }
audit fpm1 fixed_point_M.py --check-m1
audit diag1 certify_M2.py diag1 --box=data/A_M_box_M3_1e-10.json --fd=data/A_M2_fd_M3.json
audit d2check certify_M2.py d2check --box=data/A_M2_box_M3_1e-8.json --fd=data/A_M2_fd_M3.json
audit chart3 certify_M2.py chart 3 --centre=data/A_M_refine_M3_c.json --use_out --fd=data/A_M2_fd_M3.json --out="$OUT/${TAG}_chart_M3.json"
