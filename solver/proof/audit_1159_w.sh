#!/bin/bash
# The M = 1 box of the #1159 audit with the FLINT stand-ins, and in addition the whole Lohner step and qr_pivot logged, with
# the arguments of qr_pivot dumped as raw bits. Finds the first Lohner step whose input state is equal on two platforms and
# whose output state differs. Only the box run. About 10 minutes.
# Usage:  bash solver/proof/audit_1159_w.sh OUTDIR [TAG]     (PY=python3 by default)
PY=${PY:-python3}
OUT=${1:?usage: audit_1159_w.sh OUTDIR [TAG]}
TAG=${2:-W}
cd "$(dirname "$0")" || exit 9
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$OUT"
ST=numpy.linalg.qr,numpy.argsort,numpy.linalg.eig,math.acos
echo "$(date -u '+%F %T') $TAG start"
$PY detla_audit.py --log="$OUT/${TAG}_box" --standin=$ST --wrap=validated_int:qr_pivot,certify_M2_lohner:LohnerM2.step \
    --dump=validated_int:qr_pivot -- certify_M2.py box 1 --chart=data/A_M2_chart_M1.json --h=1e-6 --w=0 \
    --out="$OUT/${TAG}_box.json" --log="$OUT/${TAG}_box.certlog" > "$OUT/${TAG}_box.out" 2>&1; echo "box exit $?"
echo "$(date -u '+%F %T') $TAG end"
