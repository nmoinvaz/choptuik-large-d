#!/bin/bash
# The two runs of the #1159 step-1 audit under detla_audit.py, the same commands on every platform:
#   the M = 1 point certificate (box run and its Krawczyk step) and row 11 of the M = 3 covering from the stored ray.json.
# Usage:  bash solver/proof/audit_1159.sh OUTDIR [TAG]     (PY=python3 by default; needs numpy and python-flint 0.9.0)
#         STEPS="row" runs only the row (default "box kr row")
#         STANDIN=numpy.linalg.qr,numpy.argsort,numpy.linalg.eig,math.acos bash ...   runs with the audit's FLINT stand-ins
# Writes OUTDIR/versions.txt and OUTDIR/TAG_{box,kr,row}.{log,sites,monitor,unwrapped,static}.tsv with the outputs.
# Then:  python3 detla_audit.py compare OTHER/A_box.log.tsv OUTDIR/A_box.log.tsv   (also kr and row)
PY=${PY:-python3}
OUT=${1:?usage: audit_1159.sh OUTDIR [TAG]}
TAG=${2:-A}
cd "$(dirname "$0")" || exit 9
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$OUT/${TAG}_runs"
{
    git rev-parse HEAD 2>/dev/null
    $PY - <<'PYEOF'
import platform, sys
import numpy, flint
print(platform.platform(), platform.machine(), sys.version.split()[0])
print("numpy", numpy.__version__, "python-flint", flint.__version__, "FLINT", flint.__FLINT_VERSION__)
numpy.show_config()
PYEOF
} > "$OUT/versions.txt" 2>&1
audit() { local name=$1; shift; $PY detla_audit.py --log="$OUT/${TAG}_$name" ${STANDIN:+--standin=$STANDIN} -- "$@"; }
STEPS=${STEPS:-"box kr row"}
has() { case " $STEPS " in *" $1 "*) return 0;; *) return 1;; esac; }
echo "$(date -u '+%F %T') $TAG start ($STEPS)"
if has box; then audit box certify_M2.py box 1 --chart=data/A_M2_chart_M1.json --h=1e-6 --w=0 --out="$OUT/${TAG}_box.json" --log="$OUT/${TAG}_box.certlog" > "$OUT/${TAG}_box.out" 2>&1; echo "box exit $?"; else echo "box skipped"; fi
if has kr; then audit kr certify_M2.py krawczyk --box="$OUT/${TAG}_box.json" --shrink --reference=thmA1 > "$OUT/${TAG}_kr.out" 2>&1; echo "krawczyk exit $?"; else echo "krawczyk skipped"; fi
cp lemma6b1_runs_M3_cert/ray.json "$OUT/${TAG}_runs/"
P3=$($PY -c "import json; print(','.join(json.load(open('lemma6b1_runs_M3_cert/ray.json'))['x']))")
if has row; then audit row lemma6b1_cover_M.py row --M=3 --h=1.1e-9 --x="$P3" --j=11 --runsdir="$OUT/${TAG}_runs" > "$OUT/${TAG}_row.out" 2>&1; echo "row 11 exit $?"; else echo "row skipped"; fi
echo "$(date -u '+%F %T') $TAG end"
