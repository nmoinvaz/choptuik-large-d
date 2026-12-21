#!/usr/bin/env bash
# The C^2 point certificate at M = 7 (proof/A_M2.md's method; notes/P6_scope.md 8.7): every run and check, for a
# Linux machine with 6 or more cores. Independent pieces run in parallel (xargs -P), each under nice 10 with a time
# cap; box runs checkpoint and resume when the kit is run again.
#
#   bash solver/proof/m7_c2_kit.sh OUT [setup] [inputs] [runs] [checks]   (no stage named: setup, runs, checks)
#
# OUT is the raw folder I360-<machine>/ in a clone of choptuik-large-d-raw; the kit writes OUT/data, OUT/logs and
# OUT/summary.txt and nothing else. Run it from anywhere; it changes into solver/proof.
#   setup   versions, commit, cores, the path
#   inputs  for a path without stored inputs: the centre check, the 32 finite-difference points (in OUT/inputs),
#           their combination, the chart and the widths rule's P_i for the kit's box; writes the centre, finite
#           differences and chart under the names below in data/ (commit them before the runs stage)
#   runs    in one pool: the five C^2 box runs (the main box, the fallback box with every width / 10, and the D2
#           controls --mutate=w0 and chart on the main box and lin2 on the fallback box, as proof/A_M2.md 5 does at
#           M = 5), the centre check (m7_zero_mp.py check, compared with the stored centre of the path), the 32
#           finite-difference points and the 4 corner points; then combine, the chart from them, both compared with
#           the stored finite differences and chart of the path (the boxes use the stored chart)
#   checks  on the boxes: the Krawczyk test (--shrink --hier: hier control (a7), (b7)), its two hier mutations, C0-C8,
#           D2 and its four controls, review_M2_d2mid.py, the mpmath recheck and its mutation, export6a; the corner
#           check and its control; review_360/corner_d2.py on both boxes and its four controls (the outer pairs of
#           Y D2 g, which D2 cannot resolve); every verdict against the expected one in OUT/summary.txt
# Environment: CERTIFY_M_RHO, CERTIFY_M_XI1 (the path: arc radius and real leg's end, default 0.2 and 0.3; every
# script the kit calls reads them, and the stored centre, finite differences and chart of another path carry the
# suffix _r<rho>_x<xi1>), PY (python3), JOBS (parallel processes; default the cores, at most 8: the five box runs
# start first, and the short jobs share what is left, so 6 cores keep one slot for them), PILOT=N (box runs stop
# after N steps, one finite-difference point, no checks: the pilot of notes/P6_scope.md 8.7), CAP_BOX (default 6h),
# CAP_FD (40m), CAP_CHECK (2h).
set -u
OUT=${1:?usage: m7_c2_kit.sh OUT [setup] [inputs] [runs] [checks]}
shift
STAGES=${*:-setup runs checks}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$OUT/data" "$OUT/logs" "$OUT/fd"
OUT=$(cd "$OUT" && pwd)
cd "$HERE" || exit 2
PY=${PY:-python3}
NC=$(getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.ncpu)
JOBS=${JOBS:-$(( NC > 8 ? 8 : NC ))}
PILOT=${PILOT:-}
CAP_BOX=${CAP_BOX:-6h}; CAP_FD=${CAP_FD:-40m}; CAP_CHECK=${CAP_CHECK:-2h}
TO=$(command -v timeout || command -v gtimeout) || { echo "needs timeout (coreutils)"; exit 2; }
RHO=${CERTIFY_M_RHO:-0.2}; XI1=${CERTIFY_M_XI1:-0.3}
export CERTIFY_M_RHO=$RHO CERTIFY_M_XI1=$XI1
SFX=""; [ "$RHO,$XI1" = "0.2,0.3" ] || SFX="_r${RHO}_x${XI1}"
export PY OUT TO HERE

# the box: certify_M2_fd.py widths 7 (largest h on a grid of decades, then the inner widths of largest volume, with
# max_i P_i <= 0.12; notes/P6_scope.md 8.7); the fallback box divides every width by 10
CHART=data/A_M2_chart_M7$SFX.json
FD=data/A_M2_fd_M7$SFX.json
CENTRE=data/M7_zero_mp_check$SFX.json
H=1e-14; W=1e-29,1e-31,1e-32
HF=1e-15; WF=1e-30,1e-32,1e-33
# the finite-difference steps (notes/P6_scope.md 8.7): outer 1e-12; harmonics 3, 5, 7: 1e-25, 1e-27, 1e-28
delta() { case $1 in 0|1) echo 1e-12;; 2|3) echo 1e-25;; 4|5) echo 1e-27;; 6|7) echo 1e-28;; esac; }

# one job: NAME, the expected exit status (any: not a verdict), a line its log must contain when it fires (- for
# none), its time cap, the command. Writes OUT/logs/NAME.log and a line of OUT/summary.txt
job() {
  local name=$1 expect=$2 pat=$3 cap=$4; shift 4
  local log="$OUT/logs/$name.log" t0 t1 rc verdict found="" patok=1
  t0=$(date -u +%s)
  { echo "# $name: $*"; echo "# start $(date -u '+%Y-%m-%d %H:%M:%S') UTC, expected exit $expect"; } >> "$log"
  nice -n 10 "$TO" "$cap" bash -c "$*" >> "$log" 2>&1
  rc=$?
  t1=$(date -u +%s)
  echo "# end $(date -u '+%Y-%m-%d %H:%M:%S') UTC, exit $rc, $((t1 - t0)) s" >> "$log"
  if [ "$pat" != "-" ]; then
    if grep -qF -- "$pat" "$log"; then found=" (log has \"$pat\")"; else found=" (log LACKS \"$pat\")"; patok=0; fi
  fi
  if [ "$expect" = any ]; then verdict=INFO
  elif [ "$rc" = "$expect" ] && [ "$patok" = 1 ]; then verdict=OK
  else verdict=UNEXPECTED; fi
  [ "$rc" = 124 ] && verdict="$verdict, TIME CAP $cap"
  printf '%-22s expected %-3s got %-3s %6d s  %s%s\n' "$name" "$expect" "$rc" "$((t1 - t0))" "$verdict" "$found" \
    >> "$OUT/summary.txt"
}
export -f job

pool() {   # run the job lines of file $1 (name|expect|pattern|cap|command) in JOBS parallel processes, in file order
  seq 1 "$(wc -l < "$1")" | xargs -P "$JOBS" -I{} bash -c \
    'IFS="|" read -r n e p c cmd <<< "$(sed -n "${1}p" "$2")"; job "$n" "$e" "$p" "$c" "$cmd"' _ {} "$1"
}

for st in $STAGES; do case $st in
setup)
  { echo "# m7_c2_kit setup $(date -u '+%Y-%m-%d %H:%M') UTC"; echo "host $(hostname), $NC cores, JOBS $JOBS, PILOT ${PILOT:-no}"
    git -C "$HERE" log -1 --format='commit %H %s'; $PY -c 'import sys, flint, mpmath, numpy; print("python", sys.version.split()[0], "python-flint", flint.__version__, "FLINT", flint.__FLINT_VERSION__, "mpmath", mpmath.__version__, "numpy", numpy.__version__)'
    echo "path rho $RHO, xi1 $XI1; centre $CENTRE, finite differences $FD, chart $CHART"
    echo "box h $H, w $W; fallback h $HF, w $WF; chart $CHART"; } | tee -a "$OUT/summary.txt"
  ;;
inputs)
  [ -n "$SFX" ] || { echo "inputs: the path 0.2, 0.3 has its stored inputs; nothing to make"; exit 2; }
  I="$OUT/inputs"; mkdir -p "$I/fd"
  if [ ! -s "$CENTRE" ]; then
    job in_centre 0 "CHECK PASS" 1h "$PY m7_zero_mp.py check --zero=data/M7_zero_mp.json --rho=$RHO --xi1=$XI1 --mixed --out=$I/M7_zero_mp_check.json --log=$OUT/logs/in_centre.run.log"
    grep -q '^in_centre  *expected 0   got 0 ' "$OUT/summary.txt" || { echo "inputs: the centre check failed"; exit 1; }
    cp "$I/M7_zero_mp_check.json" "$CENTRE"
  fi
  L="$OUT/logs/inputs.jobs"; : > "$L"
  for k in 0 1 2 3 4 5 6 7; do for s in 2 -2 1 -1; do
    [ -s "$I/fd/M7_k${k}_s${s}.json" ] && continue
    echo "in_fd_k${k}_s${s}|0|-|$CAP_FD|$PY certify_M2_fd.py run 7 --centre=$CENTRE --k=$k --s=$s --delta=$(delta $k) --out=$I/fd/M7_k${k}_s${s}.json" >> "$L"
  done; done
  pool "$L"
  job in_chart 0 - "$CAP_CHECK" "$PY certify_M2_fd.py combine 7 --centre=$CENTRE --glob=$I/fd/M7_ --out=$FD > /dev/null && $PY certify_M2.py chart 7 --centre=$CENTRE --fd=$FD --out=$CHART && cp $CENTRE $FD $CHART $I/"
  job in_widths any - "$CAP_CHECK" "$PY certify_M2_fd.py widths 7 --centre=$CENTRE --fd=$FD --chart=$CHART --box=$H,$W && $PY certify_M2_fd.py widths 7 --centre=$CENTRE --fd=$FD --chart=$CHART --box=$HF,$WF && $PY certify_M2_fd.py widths 7 --centre=$CENTRE --fd=$FD --chart=$CHART --h=$H"
  echo "inputs: wrote $CENTRE, $FD and $CHART in solver/proof (copies in $I); commit them before the runs stage" | tee -a "$OUT/summary.txt"
  ;;
runs)
  L="$OUT/logs/runs.jobs"; : > "$L"
  P=${PILOT:+--pilot=$PILOT}; EXP=0; [ -n "$PILOT" ] && EXP=any
  for spec in "main|$H|$W|" "fallback|$HF|$WF|" "w0|$H|$W|--mutate=w0" "chart|$H|$W|--mutate=chart" "lin2|$HF|$WF|--mutate=lin2"; do
    IFS='|' read -r tag h w mu <<< "$spec"
    [ -s "$OUT/data/A_M2_box_M7_$tag.json" ] && continue      # done (a run stopped by its cap resumes from .ckpt)
    echo "box_$tag|$EXP|-|$CAP_BOX|$PY certify_M2.py box 7 --chart=$CHART --h=$h --w=$w $mu $P --out=$OUT/data/A_M2_box_M7_$tag.json --log=$OUT/logs/A_M2_box_M7_$tag.steps.log" >> "$L"
  done
  echo "centre_check|0|CHECK PASS|1h|$PY m7_zero_mp.py check --zero=data/M7_zero_mp.json --rho=$RHO --xi1=$XI1 --mixed --out=$OUT/data/M7_zero_mp_check.json --log=$OUT/logs/centre_check.run.log && jq -S '{C, p_out, Dg: .history[0].Dg}' $OUT/data/M7_zero_mp_check.json > $OUT/data/centre_new.cmp && jq -S '{C, p_out, Dg: .history[0].Dg}' $CENTRE > $OUT/data/centre_stored.cmp && cmp $OUT/data/centre_new.cmp $OUT/data/centre_stored.cmp && echo 'centre record: C, p_out and Dg bit for bit as stored'" >> "$L"
  for k in 0 1 2 3 4 5 6 7; do for s in 2 -2 1 -1; do
    [ -n "$PILOT" ] && { [ "$k$s" = "72" ] || continue; }
    [ -s "$OUT/fd/M7_k${k}_s${s}.json" ] && continue
    echo "fd_k${k}_s${s}|0|-|$CAP_FD|$PY certify_M2_fd.py run 7 --centre=$CENTRE --k=$k --s=$s --delta=$(delta $k) --out=$OUT/fd/M7_k${k}_s${s}.json" >> "$L"
  done; done
  # the corner points: x = +-h e_k (k = 0, 1) on the stored chart, for certify_M2_fd.py corner
  [ -z "$PILOT" ] && for k in 0 1; do for s in 1 -1; do
    [ -s "$OUT/corner/M7_k${k}_s${s}.json" ] && continue
    echo "corner_k${k}_s${s}|0|-|$CAP_FD|mkdir -p $OUT/corner && $PY certify_M2_fd.py run 7 --chart=$CHART --k=$k --s=$s --delta=$H --out=$OUT/corner/M7_k${k}_s${s}.json" >> "$L"
  done; done
  pool "$L"
  if [ -z "$PILOT" ]; then
    echo "fd_combine|0|-|$CAP_CHECK|$PY certify_M2_fd.py combine 7 --centre=$CENTRE --glob=$OUT/fd/M7_ --out=$OUT/data/A_M2_fd_M7.json > /dev/null && $PY certify_M2.py chart 7 --centre=$CENTRE --fd=$OUT/data/A_M2_fd_M7.json --out=$OUT/data/A_M2_chart_M7.json && $PY -c \"import json, sys; a, b = (json.load(open(f)) for f in sys.argv[1:3]); c, d = (json.load(open(f)) for f in sys.argv[3:5]); n = sum(x != y for p, q in zip(a['D2_str'], b['D2_str']) for r, t in zip(p, q) for x, y in zip(r, t)); g = sum(x != y for r, t in zip(c['Gamma'], d['Gamma']) for x, y in zip(r, t)); print(f'finite differences against the stored: {n} of 512 D2 entries differ; Gamma: {g} of 18 differ'); sys.exit(0 if n == 0 and g == 0 else 1)\" $OUT/data/A_M2_fd_M7.json $FD $OUT/data/A_M2_chart_M7.json $CHART" > "$L.2"
    pool "$L.2"
  fi
  ;;
checks)
  [ -n "$PILOT" ] && { echo "checks: skipped in a pilot" | tee -a "$OUT/summary.txt"; continue; }
  B="$OUT/data/A_M2_box_M7"
  L="$OUT/logs/checks.jobs"
  cat > "$L" <<EOF
krawczyk_main|0|hier control M = 7: (a7) True, (b7) True|$CAP_CHECK|$PY certify_M2.py krawczyk --box=${B}_main.json --shrink --hier
hier_mutate_hier|1|(a7) True, (b7) False|$CAP_CHECK|$PY certify_M2.py krawczyk --box=${B}_main.json --hier --mutate=hier
hier_mutate_mpzero|1|(a7) False, (b7) True|$CAP_CHECK|$PY certify_M2.py krawczyk --box=${B}_main.json --hier --mutate=mpzero
krawczyk_fallback|0|hier control M = 7: (a7) True, (b7) True|$CAP_CHECK|$PY certify_M2.py krawczyk --box=${B}_fallback.json --shrink --hier
controls_main|0|CONTROLS ALL AS EXPECTED|$CAP_CHECK|$PY certify_M2.py controls --box=${B}_main.json
d2check_main|0|-|$CAP_CHECK|$PY certify_M2.py d2check --box=${B}_main.json --fd=$FD
d2check_mutate_fd|1|-|$CAP_CHECK|$PY certify_M2.py d2check --box=${B}_main.json --fd=$FD --mutate=fd
d2check_w0|1|-|$CAP_CHECK|$PY certify_M2.py d2check --box=${B}_w0.json --fd=$FD
d2check_chart|1|-|$CAP_CHECK|$PY certify_M2.py d2check --box=${B}_chart.json --fd=$FD
d2check_lin2|1|-|$CAP_CHECK|$PY certify_M2.py d2check --box=${B}_lin2.json --fd=$FD
d2mid_main|0|-|$CAP_CHECK|$PY review_M2_d2mid.py ${B}_main.json $FD
d2mid_w0|1|-|$CAP_CHECK|$PY review_M2_d2mid.py ${B}_w0.json $FD
d2mid_chart|1|-|$CAP_CHECK|$PY review_M2_d2mid.py ${B}_chart.json $FD
d2mid_lin2|1|-|$CAP_CHECK|$PY review_M2_d2mid.py ${B}_lin2.json $FD
krawczyk_w0|any|-|$CAP_CHECK|$PY certify_M2.py krawczyk --box=${B}_w0.json
krawczyk_chart|any|-|$CAP_CHECK|$PY certify_M2.py krawczyk --box=${B}_chart.json
krawczyk_lin2|any|-|$CAP_CHECK|$PY certify_M2.py krawczyk --box=${B}_lin2.json
recheck_main|0|-|$CAP_CHECK|$PY certify_M_recheck.py ${B}_main.json
recheck_main_mutate|1|-|$CAP_CHECK|$PY certify_M_recheck.py ${B}_main.json --mutate
export6a_main|0|-|$CAP_CHECK|$PY certify_M2.py export6a --box=${B}_main.json --out=$OUT/data/A_M2_6a_M7.json
corner|0|at all: True|$CAP_CHECK|$PY certify_M2_fd.py corner 7 --chart=$CHART --glob=$OUT/corner/M7_ --box=$H,$W
corner_nochart|1|at all: False|$CAP_CHECK|$PY certify_M2_fd.py corner 7 --chart=$CHART --glob=$OUT/corner/M7_ --box=$H,$W --mutate=nochart
corner_d2_main|0|: PASS|$CAP_CHECK|$PY review_360/corner_d2.py ${B}_main.json $CHART $OUT/corner/M7_
corner_d2_fallback|0|: PASS|$CAP_CHECK|$PY review_360/corner_d2.py ${B}_fallback.json $CHART $OUT/corner/M7_
corner_d2_w0|1|: FAIL|$CAP_CHECK|$PY review_360/corner_d2.py ${B}_w0.json $CHART $OUT/corner/M7_
corner_d2_chart|1|: FAIL|$CAP_CHECK|$PY review_360/corner_d2.py ${B}_chart.json $CHART $OUT/corner/M7_
corner_d2_lin2|1|: FAIL|$CAP_CHECK|$PY review_360/corner_d2.py ${B}_lin2.json $CHART $OUT/corner/M7_
corner_d2_mutate_mid|1|: FAIL|$CAP_CHECK|$PY review_360/corner_d2.py ${B}_main.json $CHART $OUT/corner/M7_ --mutate=mid
widths_rule|any|-|$CAP_CHECK|$PY certify_M2_fd.py widths 7 --centre=$CENTRE --fd=$FD --chart=$CHART --h=$H && $PY certify_M2_fd.py widths 7 --centre=$CENTRE --fd=$FD --chart=$CHART --box=$H,$W
EOF
  pool "$L"
  # the main box failing its own test: the largest passing sub-box on certify_M2.search2's grid (as M = 5's 1e-9 run)
  grep -q '^krawczyk_main  *expected 0   got 0 ' "$OUT/summary.txt" || \
    job krawczyk_main_search any - "$CAP_CHECK" "$PY certify_M2.py krawczyk --box=${B}_main.json --search --shrink --hier"
  ;;
*) echo "unknown stage $st"; exit 2;;
esac; done
echo "m7_c2_kit: done $(date -u '+%Y-%m-%d %H:%M') UTC; $(grep -c UNEXPECTED "$OUT/summary.txt") unexpected verdicts (OUT/summary.txt)"
grep -q UNEXPECTED "$OUT/summary.txt" && exit 1 || exit 0
