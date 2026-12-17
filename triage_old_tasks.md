# Triage of the oldest open tasks (2026-12-17)

Read-only triage; main at c2214da6; raw fetched 2026-12-17 ~07:25 UTC.

## Runs

| command | exit | result |
|---|---|---|
| `nice -n 10 /Users/nathan/venv-314/bin/python check_numbers.py` (ulimit -t 300) | 0 | 3168 of 3168; theorem_A5 33 of 33 |

## Per issue (working notes)

- #40 DONE. proof/A_lemmas_M.md:1139 §6.1 (commit 9ed7870b in main), PROOF.md:237, PROOF_QUEUE P3 row,
  check_numbers theorem_A5 (check_numbers.py:5576). README:166 row exists but not the proposed longer one.
  Hash re-quoted: A_M.md:328, A_M2.md:356 now 1f1945fa.
- #89 RESEARCH. P7_scope.md; stage 0 done (#983), stage 3 is #1023 (open).
- #354 MAC (Gevrey review first). Four of six items done per notes/P2_remaining.md §§2-7; Gevrey and M = 3 items open
  (B3_borel.md:659, :801; README:161-163).
- #360 RESEARCH. Theorem A(M = 7) not done (P6_scope.md:84); M = 9 blocked (#1028); #355 closed.
- #361 RESEARCH. (★) open; route 3 tail/head certified in the one-step model (#990, #1015, review #1062).
- #362 RESEARCH. Only sigma_1 enclosed (P5_cert.md:228); P5_scope item 3 is weeks to months.
- #363 RESEARCH. Calibrated bound exceeded at k = 22; P5_scope item 4 (order-3 Borel structure) not started.
- #364 RESEARCH. B(M) proved for fixed M with no numerical n0(M) (P7_scope L2); stage 6 months.
- #365 RESEARCH. Costin-Tanveer class does not contain the inner problem (#987, P6_scope).
- #366 RESEARCH. ln n0 = 89.75; P7 stage 5 (weeks).
- #367 SUPERSEDED by the FFT form work (F647, raw I1294-mac/fft, I1294-macm3/fft; main 19ef7492..ac62094b).
- #426 MAC (pilot-gated). CAPD built at ~/.cache/capd_check/CAPD; double C1 run 433 s; I184 928/1482 inside.
- #435 SUPERSEDED by #434 (closed 2026-12-17): arc2 1.6e-7 from data with exact crossing 1.0989433, shift does not
  change spreads (raw I434-mac README).
- #542 RUNNER. Octo-double builder done (#1157); 0 control fails its d/dtheta z gate (OCTO_DOUBLE.md 7.5-7.6).
- #549 RUNNER (low value after #670). K 49 files only at w 1.00 and their sigma_0..22 equal K 45's (P5_cert.md:141).
