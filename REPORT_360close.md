# REPORT: Theorem A(M) at M = 9 and every other closed M (#360)

Machine dh610-fedora. Branch `wip/i360-every-m`, base e59cdb719 (the brief's `origin/wip/i360-zero-review` does not
exist; e59cdb719 is an ancestor of `origin/wip/i360-simple-zero-review`). Clock: started about 01:12 UTC, report 01:55
UTC, 25 Dec 2026.

## Verdict

**#360 cannot be closed yet.** Both programs close at M = 9 and at odd M = 1 to 25 (the first program also at 27 to 37,
45, 61, 101, 199). Given H1 (single and doubled system), B3_borel Lemma B4.P and the model identification (Lemma M), the
zero is simple and isolated modulo the phase. At M = 1, 3, 5, 7 the second program's ball lies inside Theorem A(M)'s
uniqueness set, so its zero is Theorem A(M)'s zero (this needs grid 2^-160 and block 130 at M = 7, not the stored J60,
S = 128 table). **At M = 9 there is no box:** the identification with the selection rule's zero is numerical (agreement
to 2.7e-24), and no data-space radius of uniqueness exists at any M above 7.

Missing piece: a data-space isolation radius at M = 9 (a modulus of the series Y(a) in the series norm) or an old-way
certificate; a review of the second program, Lemma M and H1 for the doubled system; the 45 uncovered M below 135 and T′.

## Commits (all pushed to wip/i360-every-m)

| hash | title |
|---|---|
| 594f0ccf4 | solver: compare the series zeros with Theorem A(M) and the selection rule |
| a79b51074 | solver: make the box check fail when the centre leaves the set |
| aad63a142 | solver: let the box check read a centre on a finer grid |
| 219dfd714 | solver: add the fine-grid table and the series zero comparisons |
| 348aa625c | proof: close the review's gaps in A_simple_zero |
| 9f287bdb6 | solver: write the comparison CSVs with the csv module |
| ec1258aba | proof: add A_every_M, Theorem A(M) at M = 9 and the other closed M |
| 309010c54 | proof: write the A_every_M control rows without bars |

Raw output staged in `out-360close/I360-everyM-dh610/` (124 files, 3.7 MB, README written), not pushed.

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| second program, J60, M 1 to 9, `--probe 3` | 0 | rows equal `data/nk_cut_second.csv`; 67 s, 0.48 GB |
| first program, M = 9, the stored log's flags | 0 | closes, Z 0.7240, Δ 1.643894663426293851867 ± 2.12e-22; 216 s, 0.10 GB |
| first program, M = 9, recipe line of A_all_truncation | not closing | Z 3503 |
| `every_m_fine.py` M 1 to 9 (S 160, block 130, window 200) | 0 | r_min 1.1e-40 to 1.5e-40, Z 0.19 to 0.28; M = 9 93 s, 1.4 GB |
| `every_m_fine.py --mutate wshift\|ainv\|drop\|early\|late` | 1 each | |
| `every_m_compare.py old` / `box` | 0 / 0 | ALL INSIDE at M 1, 3, 5, 7 |
| `old`, `box` with `--mutate shift\|sign\|swap\|transcribe` | 1 each | |
| `every_m_compare.py m9` | 0 | SAME ZERO, max difference 2.7e-24 (A) |
| `m9 --mutate plant\|m7\|shift\|sign` | 1 each | |
| `every_m_compare.py programs` (+ M = 9 logs) | 0 | 13 odd M agree; M = 9 difference 1.56e-22 < 2.12e-22 |
| `programs --mutate shift` | 1 | 14 FAILED |
| `nk_cut_second.py` M = 9 mutations wshift, ainv, drop, early, late | 1 each | clean run 0 |
| `--probe 3` with `tabs`, `farj` | 1 each | |
| `nk_cut_second_compare.py` / `--mutate shift` | 0 / 1 | |
| `nk_cut_second_model.py` / `--mutate=early --product=cY` | 0 / 1 | |
| `trunc_cut_check.py START_9.npz` / `--mutate=leibniz` / `full` | 0 / 1 / 1 | 3.5e-8; 1.5e-2; 3.3e-2 |
| `simple_zero_review_check.py` default / `--M=1,3,5,7,9,11,15,21 --real=1,3` | 0 / 0 | `--mutate=dc0\|noise\|singular\|cover` 1 each |
| `m9_pilot.py control` | 0 | branch point at 9.6743, arg −2.2044 |
| `wrap_prose.py --since HEAD` | 0 | |
| `wrap_prose.py --since origin/main` | 1 | `A_all_truncation.md`: 1 line over 120; it is in the base and not mine (diff against e59cdb719 empty) |
| `proof_status_lint.py` | 0 | |
| `check_links.py` | 0 | 2029 links, 0 broken |
| `make_doc_index.py write` then `check` | 0 | SOFTWARE.md updated |
| `solver/proof/check_la_sites.py` | 0 | |
| `check_csv_makers.py` | 0 | 368 tracked CSVs |

## Review findings, one line each (A_simple_zero_review.md)

| # | what I did |
|---|---|
| 1 | Applied: verdict names H1 for both systems, B4.P, Lemma M. |
| 2 | Applied: block-triangular argument in §2; K0 at M = 1 to 21 in R0. |
| 3 | Applied: A† conjugated by diag((ρ′/ρ)^j), norm and inequality named. |
| 4 | Applied: the phase sentence in §5. |
| 5 | Applied: large-order relation marked as not used in §1 to 7. |
| 6 | Applied: criterion ‖J⁻¹E‖ < 1/2, ratios 0.41 and 0.81, called *numerical evidence*. |
| 7 | Applied: the jump lies inside the box; Krawczyk preconditions. |
| 8 | Applied to title and verdict. Not applied: the addendum to A_all_truncation §11(b) (file not in my list). |
| 9 | Applied: coverage table with the 45 uncovered M. |
| 10 | Not applied: `simple_zero_check.py` ZeroDivisionError (file not in my list). |

## The controls of the M = 5 run (A_M2 §5), at M = 9

Table in A_every_M.md. No counterpart: the C² self-test, D2 (`d2check`) and Krawczyk C0 to C8, since the new programs
have no Lohner step, D2 or start series. `--mutate=beyond` of the first program was not run. #360's comments could not
be read (no network).

## Wrong angle (step 6), none applied; diffs in `angle/angle.diff` (115 lines, 6 files)

`m9_pilot.py control` finds the branch point at arg −2.2044 (|u| 9.6743); the loop around the old point misses by
1.8e-14. No conclusion changes: radius 4 still stops before the singularity, 2 and 3 certified, 4 not, K1 inside 16.

| place | change |
|---|---|
| proof/A_certify.md:1514 | angle 2.1198 → 2.2044 (ξ* → 0.3215 e^{1.1022i}) |
| proof/A_certify.md:1706–1707 | "within 5.7" → 5.4 |
| proof/A_certify.md:1727, 1731 | distance 5.12 → 4.67 |
| proof/A_certify.md:1517 | "15 or more" unchanged (24.94 − 9.67 = 15.27 at any angle) |
| proof/B3_scope.md:767 | z* = 0.1034 e^{2.1198i} → e^{2.2044i} |
| notes/P2_remaining.md:256–257 | distance 15.7 → 15.4 |
| solver/proof/lemma6b1_estimate_M.py:9, m9_pilot.py:17, 46, lemma6b1_cover.py:31–32, 430–432 | comments and docstring only |
| solver/proof/lemma6b1_runs/estimate.log:8 | a log, not edited |

Papers, list only: `paper/math/main.tex` 1802 (angle), 1888 ("within 5.7"), 1890 ("distance 5.12"). Digit
coincidences that are not the angle: gamma*.svg, gamma_cs.jsonl, b3_outer_M5_K70.json, hp/data/gamma_dd.log.

## Wrong or different in the notes

- The brief's ref name; the brief says A_certify 12.1 has −2.2044, but the base has −2.1198 (the fix is 2b327a2ef on
  another branch and does not touch A_certify).
- The brief calls the second program reviewed; A_cut_second §13 says no independent review.
- The recipe line of A_all_truncation §9.2 (9 ≤ M < 35) does not close at M = 9; the stored log used other flags
  (`--Jc=130 --Mc=9 --cut=9 --M2=9 --rho=41/1024 --goal=1e-20 --goal=1e-30 --dN=70`). `trunc_cut.csv` M = 9 has ±4.16e-21
  (code bf3ee92e4a03); my rerun ±2.12e-22 (code 653ff95e).
- The stored `nk_cut_second.csv` (S 128, block 60) is not the configuration that puts M = 5 and 7 inside the boxes.
- Typed clock times in some `forecast.md` headers were not read from `date -u`; corrected there with a note.
- Forecast misses: r_min at block 100 and 130 (7e-31 against forecasts 1e-33 and 1e-39; the 2^-128 grid), Z falling
  with block size, and r_min at M = 1, 3 on the fine grid (just outside the forecast range).

## Not done

Old-way box at M = 9; `--mutate=beyond`; review wording 10 and the A_all_truncation §11(b) addendum; reading #360's
comments; the 45 uncovered M; any independent review of the second program.

## Proposed findings row (status: numerical evidence)

Both reruns close at M = 9 (Δ agree to 1.6e-22); the zero lies inside Theorem A(M)'s sets at M 1 to 7 on the 2^-160
grid, and agrees with the selection-rule zero to 2.7e-24 at M = 9, which is not a uniqueness statement. #360 stays open.

## Proposed closing comment for #360 (not a closure; ≤ 200 words)

Both series programs close at M = 9 and at every odd M from 1 to 25. Conditional on Braaksma's theorem for the M-harmonic
system and its doubled system, and on the model identification, the zero is simple and isolated modulo the phase. At M =
1, 3, 5 and 7 it lies inside the certified boxes of the old way, so it is Theorem A(M)'s zero. At M = 9 it agrees with
the selection-rule zero to 3×10⁻²⁴, but there is no box, so uniqueness in the data is not shown. Planted zeros fail the
comparison. Still missing: a data-space uniqueness radius at M = 9 (or the old-way certificate), a review of the second
program, and coverage of the 45 odd M below 135. See proof/A_every_M.md on wip/i360-every-m.
