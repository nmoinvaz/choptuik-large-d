#!/bin/zsh
# Issue #366 review of B8's arc mode (proof/B8_arc_review.md): every run whose output the review quotes.
# Run from solver/proof with OUT set to the raw-data folder I366-mac/arc_review. Two chains of one process each.
set -u
PY=${PY:-python3}
OUT=${OUT:?set OUT to the output folder}
N=(nice -n 10)
ARC=(--outer=arc --rA=2e-6 --rW=2e-6)
chain_a() {
  $N $PY b8m_scan.py 4 14 $ARC --log=$OUT/base_L14.jsonl                                  # unmutated, from 0
  $N $PY b8m_scan.py 4 73.89,60,50,40,30,20,16 $ARC --log=$OUT/base_rows.jsonl
  for L in 73.89 60 50 40 30 20 16; do
    $N $PY b8m_h8.py 4 $L --log=$OUT/base_rows.jsonl $ARC
  done > $OUT/h8_arc_rows.out 2>&1
  $N $PY b8m_h8.py 4 14 --log=$OUT/base_L14.jsonl $ARC > $OUT/h8_arc_L14.out 2>&1
  $N $PY b8m_scan.py 4 14 $ARC --log=$OUT/unmut_L14.jsonl                                 # after the mutation commit
  $N $PY b8m_scan.py 4 73.89 --rA=2e-6 --rW=2e-6 --log=$OUT/unmut_full_L73.89.jsonl
  $N $PY b8m_scan.py 4 14 $ARC --gamma0=0.33 --log=$OUT/mut_gamma033_L14.jsonl
  $N $PY b8m_scan.py 4 20 $ARC --gamma0=0.33 --log=$OUT/mut_gamma033_L20.jsonl
  $N $PY b8m_scan.py 4 14 $ARC --mutate=ray_sign --log=$OUT/mut_ray_sign_L14.jsonl
  $N $PY b8m_scan.py 4 13.75,13 $ARC --gamma0=0.2 --log=$OUT/gamma02_L13.75_L13.jsonl
}
chain_b() {
  $N $PY b8m_scan.py 4 14 $ARC --mutate=gain2 --log=$OUT/mut_gain2_L14.jsonl
  $N $PY b8m_scan.py 4 20 $ARC --mutate=gain2 --log=$OUT/mut_gain2_L20.jsonl
  $N $PY b8m_scan.py 4 14 $ARC --mutate=series --log=$OUT/mut_series_L14.jsonl
  $N $PY b8m_atoms.py 4 0 0 --mutate=series > $OUT/atoms_centre_mut_series.out 2>&1
  $N $PY b8m_atoms.py 4 0 0 > $OUT/atoms_centre.out 2>&1
  $N $PY b8m_atoms.py 4 2e-6 2e-6 > $OUT/atoms_box.out 2>&1
  $N $PY b8m_scan.py 4 14,16,20 $ARC --d0=1e7 --log=$OUT/d0_1e7_rows.jsonl
}
chain_a > $OUT/chain_a.out 2>&1 &
chain_b > $OUT/chain_b.out 2>&1 &
wait
cat $OUT/base_rows.jsonl $OUT/base_L14.jsonl > $OUT/arc_rows_K4.jsonl
cd review_366
$N $PY arc_p2b8.py --log=$OUT/arc_rows_K4.jsonl --L0=14,16 --out=$OUT/p2b8_arc_L14_L16.json > $OUT/p2b8_arc_L14_L16.out 2>&1
$N $PY arc_p2b8.py --log=$OUT/arc_rows_K4.jsonl --L0=14 --gamma=33/100 --out=$OUT/p2b8_arc_L14_gamma033.json \
  > $OUT/p2b8_arc_L14_gamma033.out 2>&1
$N $PY arc_p2c.py --L0=14,13.75 --json=$OUT/p2c_arc_L14_L13.75.json > $OUT/p2c_arc_L14_L13.75.out 2>&1 &
$N $PY arc_p2c.py --L0=13,12,11 --json=$OUT/p2c_arc_L13_L11.json > $OUT/p2c_arc_L13_L11.out 2>&1
wait
$N $PY arc_p2c.py --L0=40,30,20 --json=$OUT/p2c_arc_L40_L20.json > $OUT/p2c_arc_L40_L20.out 2>&1
$N $PY nan_probe.py --log=$OUT/arc_rows_K4.jsonl --L0=14 > $OUT/nan_probe_L14.out 2>&1
$N $PY nan_probe.py --log=$OUT/arc_rows_K4.jsonl --L0=14 --mutate=nan > $OUT/nan_probe_L14_mut_nan.out 2>&1
$PY arc_numbers.py $OUT > $OUT/arc_numbers.out
