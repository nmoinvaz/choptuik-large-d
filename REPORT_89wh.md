# REPORT: an exact inverse of the far part (#89, #361), branch wip/i89-far-inverse

## Verdict

**The explicit inverse of the far operator works, and it is not what stops the certificate below D 100. The block of near powers and the norms around it stop it.** All numbers are *numerical evidence* (float64); nothing is certified.

- Far operator (full K, J 90, N 60): the largest column of I - A(I - K) falls from 1.089 (A = I, D 60, r 0.04) to 0.135 with the Wiener-Hopf inverse with frozen multipliers (V2c) and 0.035 with the dense inverse of the leading part (V3). At D 50 it needs r 0.055 (V2c 0.130 on K0; at r 0.04 it is 0.575). At D 40 it needs r 0.055 and J 150 (V2c 0.157 on K0).
- Block: two singular values of the exact block Jacobian are 1.5e-11 and 5.3e-11 at D 60, rho 0.04, for M 13, 21 and 33 alike. So |X'| is 1.7e10 and the whole bound at D 60 fails in block (13826), next (9.2e5) and wide (661 at M2 141), though the true float64 residual of X'V is at most 8e-5. The smallest value rises 47-fold from rho 0.040 to 0.045 and reaches 5.8e-7 at 0.065.
- The cure (rho 0.055 to 0.065) is outside the machinery: State's contraction number is 1.06, 2.15, 5.5 at rho 51, 56, 61/1024 (needs < 0.9), and at 48/1024 the near norms give block, next and w "inf" (Op 983 against 282 at 41/1024).
- Step 6: weighted l2 takes the far column below 1 without an inverse (0.60 at D 60, 0.84 at D 40, r 0.04, one column, a lower bound; A_FINITE_D_LOW.md section 2) but does nothing for the block: the singular values are 2-norm quantities and |X'|_2 is 2.1e10.
- Lemma 1 (Wiener-Hopf inverse of 1 - kappa c^2/x, frozen kappa) is proved by hand given Gohberg-Krein, Bottcher-Silbermann and Bochner-Phillips. The varying-multiplier step is conditional and not done; V3 is numerical only. Note: proof/A_far_inverse.md (156 lines, 6 over the 150 asked).

## Commits (wip/i89-far-inverse, tip 55e72d074 before this report; base a4bd54393)

- 55e72d074 proof: add the far inverse note, the q scan and the svmin by M
- 22fa14096 solver: add the whole-bound runs table and the X' residual check
- 6843083c1 solver: add svmin of the block Jacobian and the far defects against r
- cd6194af1 solver: add the far inverse defect table and the factor norms
- d6f66e347 solver: add far_inverse.py factors, the table script and far_whole.py
- 928b1cda4 solver: add far_inverse.py check with controls and the J scan
- d14bd74fb solver: add far_inverse.py, a parametrix of the far operator (#89)

Raw: I89-farinv-dh370 at c8909172b of the raw repo (V_D60_*.npz, 578 MB each, left out; regenerate with far_whole.py save).

## Commands and exit codes

| command (from solver/inner_conv) | exit | decisive line |
|---|---|---|
| far_inverse.py check | 0 | A = I column 1.2200 = low_columns.csv; V2c 0.0780, V3 0.0225; svmin sv_min 1.52e-11 |
| far_inverse.py check --mutate=kappa / noq / nomu / e | 1 each | V2c 0.2645 / 0.4083 / 0.7598; e: |F| 1.5e-3 |
| far_whole.py sv V_D60_M33.npz | 0 | residual |X'V - 1| max 7.99e-5, median 3.2e-10 |
| far_whole.py sv ... --mutate=pin | 1 | residual 3.65 |
| far_whole.py q (J 84, M 13 centre) | 0 | 41, 46/1024 pass; q 1.055, 2.145, 5.54 at 51, 56, 61/1024 |
| far_whole.py q --mutate=rho | 1 | all five rho pass |
| nk_forecast via far_whole.py save, rho 41/1024 | 0 | |X'| 1.73e10, block 13825, next 9.2e5, high 8.28 |
| same, rho 48/1024 | 0 | |X'| 2.77e8, Op 983, block/next/w inf |
| same, rho 67/1024 | 1 | AssertionError in State, q 88.8 |
| wrap_prose.py --since origin/main; proof_status_lint.py; check_links.py; make_doc_index.py check (after write); check_la_sites.py; check_csv_makers.py | 0 each | |

## Not done

- No A-model of the whole bound (step 4): block and next fail before the far part matters, and the radius that would help cannot run.
- No bound of the varying multipliers (conditional step of Lemma 1 use), no finite-section lemma for V3.
- The whole bound with a centre at M 45 (unit i89wh-fc60m45) was stopped; no result.
- Wide needs M2 near 185 (extrapolated, not run). Memory not measured there.
- A different treatment of E and c (a cone argument, or another norm) that lets rho reach 0.055 to 0.065 was not tried.

## Wrong or odd in the notes (reported, not fixed)

- A_FINITE_D_LOW.md section 1 puts the best rho at 0.040 for the far symbol alone; the block's near-null modes (section 4 of my note) say the opposite direction for the block, so the two optima differ.
- nk_forecast.py err includes X'A times the tolerance 2e-9 (default), not rounding: with --tol=1e-14 and --exact_rounding=1 at D 60 err is still 6.96 because |X'A| is 5.3e8.

## Proposed findings row (status: numerical evidence)

far_inverse (#89): an explicit inverse of the far operator (frozen-kappa Wiener-Hopf, dense V3) cuts the far column defect from 1.09 to 0.135/0.035 at D 60. It does not help the certificate: the block Jacobian has two singular values 1.5e-11 at D 60, rho 0.04, and State needs rho < 0.048.

## Proposed issue comment

Branch wip/i89-far-inverse, raw I89-farinv-dh370. The explicit inverse of the far operator works in float64: defect 1.09 to 0.135 (V2c) and 0.035 (V3) at D 60, 0.575 and 0.128 at D 50, r 0.04, J 90. It does not bring the certificate below D 100. The exact block Jacobian has two singular values of 1.5e-11 at D 60, rho 0.04, which is why |X'| is 1.7e10 and block, next and wide fail by 1e3 to 1e6, and raising rho to 0.055-0.065 fixes the block but State's contraction (needs < 0.9) fails from rho 51/1024 and the near norms from 48/1024. A new treatment of E and c at larger rho is the open item. Weighted l2 gives far column 0.60 (D 60) and 0.84 (D 40) without an inverse, with the same block problem.
