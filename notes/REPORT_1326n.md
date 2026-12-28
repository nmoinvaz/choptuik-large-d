# #1326 third and fourth solutions, growing modes (dh610, 2026-12-24, stopped at the 13:00 UTC cap)

## Verdict
Preliminary and not yet certified. The third solution at D 58 has 7 growing modes beyond 0 and lam_g in double-double
(one real rate 1.8704 and three complex pairs), against the second's 3. Its windings are integers to 1e-5, but the
octo-double precision check did not finish, so the count is not validated (steps 2, 4 and 5 not done). The fourth
solution's D 58 count is not valid: its windings are not integers (B0 -0.9994, U0 1.0004, full 8.998) and B0 shows no
zero at 0, so its phase error is above the 0.1 rad bar. No D 63 count was made.

## What was measured
Real axis, all four states (third and fourth, D 58 and D 63), kf 11, double-double: one sign change besides lam_g, in
(1.5, 2.0), at the same place as the second's (file: `logs/rates/`). Roots by brentq in that bracket (xtol 1e-13):

| state | D | lam_g | real rate | determinants |
|---|---|---|---|---|
| third | 58 | 0.7663619006 | 1.870446565660 | 29 |
| third | 63 | 0.7798658014 | 1.886951611309 | 29 |
| fourth | 58 | 0.7191298937 | 1.783112384615 | 26 |
| fourth | 63 | 0.7344675835 | 1.821330033796 | 42 |

The ± of each root is the bracket tolerance only (1e-13); it is not the truncation or the double-double error.

Third solution, D 58, kf 11, M 32, boxes 0.205 <= Re <= 6.157 (`data/t58/modecount_results.jsonl`, 299 determinants):

| box | wind det M | wind g | max phase step (rad) |
|---|---|---|---|
| B0 | 1 | 0 | 0.362 |
| B1a | 1 | 0 | 0.390 |
| B1b | 3 | 2 | 0.390 |
| B1c | 2 | 2 | 0.385 |
| B1 | 6 | 4 | 0.384 |
| U (Im 1.78 to 5.35) | -7 | 1 | 0.390 |
| full | -8 | 6 | 0.390 |

wind(g) is the number of zeros that are not expected (0, lam_g, the real rate, copies 2ikω). B1b holds one pair
(besides the real rate), B1c one pair, and U one zero in the upper half plane (so one pair in full: 6 = 4 + 2). The
points of the pairs were not located (step 4 not run). Largest phase steps of 0.39 rad are above the 0.1 rad that a
valid count wants between neighbours only if the phase error is as large as the step; the check of that is `precision`,
which did not finish.

Fourth solution, D 58 (same settings, `data/f58/`, 357 determinants): wind(g) B0 -0.999409, U0 1.000433, B1a 1.000053,
B1b 2.000000, B1c 2.000000, B1 5.000053, U 1.998960, full 8.997972. Invalid, see the verdict. The cause is not
established. A likely cause is double-double rounding at this amplitude (A about 5.8), since ln|det M| is 224 to 454
here against 330 to 495 for the third; the third's windings are clean, so the fourth is not simply the same problem.

## Controls (step 1)
| check | command | exit | decisive line |
|---|---|---|---|
| known D 61 repeats the stored count | `second_low.py count up23_D61.npz --kf=13 --lam=2.0435... --procs=6 --tag=ctl61` | 0 | 109 determinants; B1 2, U -7, full -12, as stored (`cmp_results.py` exit 0) |
| `--mutate=nolam` at D 61 | same with `--mutate=nolam` | 0 | wind(g) +1 in B1b, B1, full |
| second solution D 55, B1b | `count formA_D55.npz --kf=13 --lam=1.951264497029 --boxes=B1b` | 0 | wind det M 3, wind g 2, as stored |
| `--mutate=nolam` at D 55 | same with `--mutate=nolam` | 0 | wind g 3 (+1) |
| series cut (t5's check) | `low_series_check.py ... --kf=11,13` on six states | 0 for five, 1 for third D 54 | \|F\| at kc 600, ks 400 equals \|F\| at kc 220, ks 300 in every case, at most 5.8e-21 |
| `--mutate=short` of that check | kc 20, ks 20 | 1 | \|F\| 1.8e-6 FAIL |

Series check, states checked: A_third and A_fourth at D 58, 63, 54, each re-solved at kf 11 and kf 13. Third D 54 at
kf 11 did not reach 1e-20 in its own layout (1.3e-19), so setup refused it and the kf 13 run did not happen. Delta moves
on the re-solve: kf 11 by 7.8e-11 to 1.04e-10 (third) and 9e-12 to 2.3e-11 (fourth); kf 13 by at most 1.7e-14.
The control `low_solve_state.py --mutate=fmax` (|F| target 1e-40, must exit 1) was **not run**. The full-box D 55 run
was stopped after 60 min and B1b alone was counted.

## Not done
- Step 2: `precision` at 3 points of the fourth D 58 started 12:08 and had not finished at the cap (killed by me at
  12:54 after 46 min). `compare` not run. The third's count has no precision check, so its 7 is not validated.
- Steps 4 and 5: no `locate`, no kf 13 repeat of a count. A real rate's kf 11 to 13 shift is not measured.
- D 63 counts, D 54 and the 1/(D-2) trend.
- `hp/data/second_solution_low_modes.json/.csv` and the solution column are untouched (`second_low.py csv` not changed).
- The raw folder's INDEX.md was not regenerated (the sparse worktree would index one folder only).

## Wrong or odd
- The first four `rates` runs (`logs/rates_*.log`) ran 147 min without finishing, and I killed them. A separate
  `setup` of third D 58 at kf 11 took 1460 s alone (`logs/setup_time_third_D58.log`); with the state saved
  (`low_solve_state.py`) it takes 5 to 15 min and later runs start at once.
- Three of the four `second_low.py rates --lams=1.5,2.0` runs ended with exit 0 and no root line, though the signs
  differ; the same bracket through `find_lam` directly gave the roots above. Unexplained; the fourth D 58 run did print
  its root and it matches.
- The log timestamps of `second_low.py count` are local time (UTC-8).

## Commits (branch wip/i1326-modes34)
- 056d8691 hp: add low_series_check.py, the series cut check of the low-D states
- 6c3e19b4 hp: add low_solve_state.py, a re-solved form-A state at kf
- 8317451f hp: list the two low-D scripts in SOFTWARE.md
Raw: I1326-dh610-count in choptuik-large-d-raw (440548033 and earlier).

## Lints (from the repo root)
wrap_prose.py --since origin/main 0; proof_status_lint.py 0; check_links.py 0; make_doc_index.py check 1 before
`write`, 0 after; check_csv_makers.py 0; check_la_sites.py (solver/proof) 0.

## Proposed findings row (status: numerical evidence, not certified)
D 58 double-double counts: third solution 7 growing modes beyond 0 and lam_g (real 1.8704, three pairs), not validated
against octo-double; fourth solution's count invalid (non-integer windings). Real rates 1.783 (fourth), 1.870 (third),
1.951 (second) at D 58 to 55.

## Proposed issue comment
Third D 58: real rate 1.870446565660 and a winding count of 7 growing modes in double-double (integer windings,
precision check not finished). Fourth D 58: real rate 1.783112384615, count invalid (non-integer windings). D 63: real
rates only.
