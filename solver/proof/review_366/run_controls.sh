#!/bin/sh
# Issue #366 review of B8's arc mode: the unmutated reruns and the mutation controls of proof/B8_arc_review.md.
# Run from solver/proof; OUT is a task folder of the raw-data repository. Each line is one b8m_scan.py process.
set -u
PY=${PY:-python3}
OUT=${OUT:?set OUT to the output folder}
N="nice -n 10"
ARC="--outer=arc --rA=2e-6 --rW=2e-6"
chain_a() {
  $N $PY b8m_scan.py 4 14 $ARC --log=$OUT/unmut_L14.jsonl
  $N $PY b8m_scan.py 4 73.89 --rA=2e-6 --rW=2e-6 --log=$OUT/unmut_full_L73.89.jsonl
  $N $PY b8m_scan.py 4 14 $ARC --gamma0=0.33 --log=$OUT/mut_gamma033_L14.jsonl
  $N $PY b8m_scan.py 4 20 $ARC --gamma0=0.33 --log=$OUT/mut_gamma033_L20.jsonl
  $N $PY b8m_scan.py 4 14 $ARC --mutate=ray_sign --log=$OUT/mut_ray_sign_L14.jsonl
}
chain_b() {
  $N $PY b8m_scan.py 4 14 $ARC --mutate=gain2 --log=$OUT/mut_gain2_L14.jsonl
  $N $PY b8m_scan.py 4 20 $ARC --mutate=gain2 --log=$OUT/mut_gain2_L20.jsonl
  $N $PY b8m_scan.py 4 14 $ARC --mutate=series --log=$OUT/mut_series_L14.jsonl
  $N $PY b8m_atoms.py 4 0 0 --mutate=series > $OUT/atoms_centre_mut_series.out 2>&1
  $N $PY b8m_atoms.py 4 0 0 > $OUT/atoms_centre.out 2>&1
}
chain_a > $OUT/chain_a.out 2>&1 &
chain_b > $OUT/chain_b.out 2>&1 &
wait
