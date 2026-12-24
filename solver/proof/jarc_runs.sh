#!/usr/bin/env bash
# The rows of proof/J_arc.md 5 and 6. From solver/proof; OUT is a folder for the records (about 40 min on 3 cores, mostly Lemma LC's
# closures and the Lipschitz recompute inside jarc_cert.py). bash jarc_runs.sh OUT. Records: jarc_M<M>_L<L0>_<box>.json (certificate),
# jarc_check_M<M>_L<L0>_<box>.json (second implementation), jarc_mono_M<M>_L<L0>_h<L0 of h>.json (monotone), lc_*.json (Lemma LC's line).
set -u
OUT=$1
PY=${PYTHON:-python3}
mkdir -p "$OUT"
tag() { echo "${1//:/_}"; }
lc() { # M L0 box: Lemma LC's arc closure with the Lipschitz contraction (the record's h is what jarc_cert reads)
  local T; T=$(tag "$3")
  $PY b8m3_lc.py lip $2 --M=$1 --box=$3 --outer=arc --out="$OUT/lc_M$1_L$2_$T.jsonl" --lipout="$OUT/lip_M$1_L$2_$T.json" > "$OUT/lc_M$1_L$2_$T.log" 2>&1; }
chk() { # M L0 box [h]: the second implementation
  local T; T=$(tag "$3")
  $PY jarc_check.py --M=$1 --L0=$2 --box=$3 --ngrid=24 --npts=8 --json="$OUT/jarc_check_M$1_L$2_$T${4:+_h$4}.json" > "$OUT/jarc_check_M$1_L$2_$T${4:+_h$4}.log" 2>&1; }
cert() { # M L0 box
  local T; T=$(tag "$3")
  $PY jarc_cert.py --M=$1 --L0=$2 --box=$3 --rec="$OUT/lc_M$1_L$2_$T.jsonl" --check="$OUT/jarc_check_M$1_L$2_$T.json" \
      --json="$OUT/jarc_M$1_L$2_$T.json" > "$OUT/jarc_M$1_L$2_$T.log" 2>&1
  echo "jarc M=$1 L0=$2 box=$3 exit $?" >> "$OUT/exit_codes.txt"; }
mono() { # M L0 box H: the constants h of ln n = H at ln n = L0, every bound at or below H's
  local T; T=$(tag "$3")
  chk $1 $2 $3 $4
  $PY jarc_cert.py --M=$1 --L0=$2 --box=$3 --hL=$4 --rec="$OUT/lc_M$1_L$4_$T.jsonl" --check="$OUT/jarc_check_M$1_L$2_${T}_h$4.json" \
      --compare="$OUT/jarc_M$1_L$4_$T.json" --json="$OUT/jarc_mono_M$1_L$2_h$4.json" > "$OUT/jarc_mono_M$1_L$2_h$4.log" 2>&1
  echo "mono M=$1 L0=$2 h=$4 exit $?" >> "$OUT/exit_codes.txt"; }
j=0
for row in "1 45 m1:2e-6" "3 82 uniq" "3 100 uniq" "3 73 uniq" "3 82 2e-9"; do
  set -- $row; lc $1 $2 $3; chk $1 $2 $3; cert $1 $2 $3 &
  j=$((j + 1)); [ $((j % 3)) = 0 ] && wait
done
wait
for row in "3 100 uniq 82" "3 120 uniq 82" "1 60 m1:2e-6 45" "1 80 m1:2e-6 45" "3 82 uniq 73" "3 100 uniq 73"; do
  set -- $row; mono $1 $2 $3 $4 &
  j=$((j + 1)); [ $((j % 3)) = 0 ] && wait
done
wait
for row in "3 82 uniq" "1 45 m1:2e-6" "3 73 uniq"; do   # Lemma LC at larger n with the same h (the preconditions and eight larger n, up to ln n + 1000)
  set -- $row; $PY b8m3_lc.py monotone $2 --M=$1 --box=$3 --outer=arc --json="$OUT/jarc_lcmono_M$1_L$2.json" > "$OUT/jarc_lcmono_M$1_L$2.log" 2>&1
  echo "lc monotone M=$1 L0=$2 exit $?" >> "$OUT/exit_codes.txt"
done
