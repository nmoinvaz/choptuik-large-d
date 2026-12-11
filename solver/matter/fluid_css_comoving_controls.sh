#!/bin/bash
# Controls of the comoving-gauge derivation of the mode equations: command, exit code, deciding lines in OUT/controls.log.
# usage (from solver/matter, venv active): ./fluid_css_comoving_controls.sh OUTDIR
# FCS_RAW is a clone of the raw-data repository (default beside this checkout); the solutions are its AC78-sprite2/
RAW=${FCS_RAW:-$(cd "$(dirname "$0")/../../.." && pwd)/choptuik-large-d-raw}
S1=$RAW/AC78-sprite2
OUT=${1:-controls_comoving}
mkdir -p "$OUT"
LOG="$OUT/controls.log"
: > "$LOG"
run() {   # name expected_exit command...
  name=$1; want=$2; shift 2
  echo "=== $name: $*" | tee -a "$LOG"
  nice -n 10 "$@" > "$OUT/$name.out" 2>&1
  rc=$?
  grep -E "^(D1|B1|P1|K)" "$OUT/$name.out" | cut -c1-230 | head -${LINES_SHOWN:-8} | sed 's/^/    /' | tee -a "$LOG"
  echo "    exit $rc (expected $want) $([ "$rc" = "$want" ] && echo OK || echo MISMATCH)" | tee -a "$LOG"
}
C=fluid_css_comoving_check.py
EC=$S1/ec/ec_k13_za05_d20.json
A=$S1/hA/A/k0.01.json
B=$S1/hB/B/k0.01.json
run D1 0 python3 $C d1
for m in e3sign e4sign e5sign e6sign e5factor; do run D1_$m 1 python3 $C d1 --mutate=$m; done
for s in EC:$EC A:$A B:$B; do n=${s%%:*}; f=${s#*:}; run B1_$n 0 python3 $C b1 $f; done
for m in e3sign e4sign e5sign e6sign e5factor; do run B1_EC_$m 1 python3 $C b1 $EC --mutate=$m; done
run P1_EC 0 python3 $C p1 $EC --N=80
run P1_A 0 python3 $C p1 $A --N=120
run P1_B 0 python3 $C p1 $B --N=200
for m in e3sign e4sign e5sign e5factor; do run P1_EC_$m 1 python3 $C p1 $EC --mutate=$m; done
LINES_SHOWN=12 run K_EC 0 python3 $C k $EC EC 60 90
LINES_SHOWN=12 run K_A 0 python3 $C k $A A 120 160
LINES_SHOWN=14 run K_B 0 python3 $C k $B B 120 200
# Km: one-sign (or one-factor) mutations of the derivation move the kappa values (the check must fail)
for m in e3sign e4sign e5sign e5factor e6sign; do
  run Km_EC_$m 1 python3 $C k $EC EC 40 60 --mutate=$m
  run Km_A_$m 1 python3 $C k $A A 80 120 --mutate=$m
  run Km_B_$m 1 python3 $C k $B B 80 120 --mutate=$m
done
echo "mismatches: $(grep -c MISMATCH "$LOG")  of  $(grep -c '^===' "$LOG") runs" | tee -a "$LOG"
