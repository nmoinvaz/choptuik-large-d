#!/usr/bin/env bash
# The controls of proof/J_arc.md 7: each command must exit 1 (the check or the certificate refuses). From solver/proof, about 8 min with 3 jobs.
#   bash jarc_controls.sh RECDIR OUT.json     RECDIR is the OUT folder of jarc_runs.sh (lc_M3_L82_uniq.jsonl, jarc_check_M3_L82_uniq.json, jarc_M3_L82_uniq.json, jarc_M3_L100_uniq.json)
set -u
R=$1; OUT=$2
PY=${PYTHON:-python3}
T=$(mktemp -d)
run() { local name=$1; shift; "$@" > "$T/$name.log" 2>&1; echo "$name $?" >> "$T/codes.txt"; }
C="$PY jarc_cert.py --M=3 --L0=82 --rec=$R/lc_M3_L82_uniq.jsonl --check=$R/jarc_check_M3_L82_uniq.json"
run check_sign nice -n 10 $PY jarc_check.py selftest --mutate=sign &
run check_nocancel nice -n 10 $PY jarc_check.py --M=3 --L0=82 --ngrid=6 --npts=2 --cert=$R/jarc_M3_L82_uniq.json --mutate=nocancel &
run check_lowcert nice -n 10 $PY jarc_check.py --M=3 --L0=82 --ngrid=6 --npts=2 --cert=$R/jarc_M3_L82_uniq.json --mutate=lowcert &
wait
for m in x1past noclose nolip_rec; do run cert_$m nice -n 10 $C --mutate=$m & done
wait
for m in kernel Om1 lowgamma; do run cert_$m nice -n 10 $C --mutate=$m & done
wait
run cert_nolip nice -n 10 $C --mutate=nolip &
run cert_notmono nice -n 10 $PY jarc_cert.py --M=3 --L0=82 --rec=$R/lc_M3_L82_uniq.jsonl --compare=$R/jarc_M3_L100_uniq.json &
wait
$PY - "$T" "$OUT" <<'PYEOF'
import json, sys
T, out = sys.argv[1:3]
codes = dict(l.split() for l in open(T + "/codes.txt"))
last = {k: open(f"{T}/{k}.log").read().strip().splitlines()[-1][:160] for k in codes}
json.dump({"exit_codes": {k: int(v) for k, v in sorted(codes.items())}, "last_line": last, "all_exit_1": all(int(v) == 1 for v in codes.values())},
          open(out, "w"), indent=1)
print(json.dumps({k: int(v) for k, v in sorted(codes.items())}))
sys.exit(0 if all(int(v) == 1 for v in codes.values()) else 1)
PYEOF
