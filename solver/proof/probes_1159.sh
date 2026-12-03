#!/bin/bash
# The four flint_probe.py runs of #1159 on this platform, written as OUTDIR/flint_probe[_wide|_all|_exact2]_PLATFORM.txt, the
# names of I1159-dh370 and I1159-mac. Seconds.
# Usage:  bash solver/proof/probes_1159.sh OUTDIR PLATFORM     (PY=python3 by default; needs python-flint 0.9.0)
# Then, in the raw clone:  for k in "" _wide _all _exact2; do diff I1159-dh370/flint_probe${k}_dh370.txt OUTDIR/flint_probe${k}_PLATFORM.txt; done
PY=${PY:-python3}
OUT=${1:?usage: probes_1159.sh OUTDIR PLATFORM}
P=${2:?usage: probes_1159.sh OUTDIR PLATFORM}
cd "$(dirname "$0")" || exit 9
mkdir -p "$OUT"
git rev-parse HEAD 2>/dev/null > "$OUT/probes_commit_$P.txt"
$PY flint_probe.py > "$OUT/flint_probe_$P.txt"; echo "plain exit $?"
$PY flint_probe.py --wide > "$OUT/flint_probe_wide_$P.txt"; echo "wide exit $?"
$PY flint_probe.py --all > "$OUT/flint_probe_all_$P.txt"; echo "all exit $?"
$PY flint_probe.py --exact > "$OUT/flint_probe_exact2_$P.txt"; echo "exact exit $?"
