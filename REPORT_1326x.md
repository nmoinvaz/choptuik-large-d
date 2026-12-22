# x2 at seven harmonics (#1326, #1080)

## Verdict

x2 does not converge by #1027's rule (numerical evidence). It has a zero at M = 7, (A, w/w_inf) = (3.496848,
0.198700), but |F7/F5| there is 0.53 against a bar of 0.3. The M 5 to 7 shift, 0.0591, is below M 3 to 5's 0.0815.

| M | A | w/w_inf | F3/F1 | F5/F3 | F7/F5 | shift |
|---|---|---|---|---|---|---|
| 3 | 3.526473 | 0.211498 | 0.277 | | | |
| 5 | 3.447306 | 0.230840 | 0.295 | 0.436 | | 0.0815 |
| 7 | 3.496848 | 0.198700 | 0.316 | 0.482 | 0.529 | 0.0591 |

At M = 5 the ratio |F5/F3| = 0.436 was already over the bar. M = 9 was not run, since M = 7 does not pass.

## Commits (branch wip/i1326-x2, pushed)

    ebdd5759 inner_stokes: add the second excited zero x2 at M = 3 and 5
    2252c313 notes: record x2's M = 5 harmonic ratio and check in HARMONY
    46794562 notes: record the known-zero control for x2's M = 7 tune
    29607283 notes: record x2's harmonic ratios at seven harmonics
    105e9032 notes: record the 320-bit and zero-start runs for x2
    117ee152 notes: record the tune at x2's predicted M = 7 zero
    8ecc971c notes: record the winding count around x2's M = 7 zero
    f697b86e notes: record that x2 does not converge at seven harmonics
    + this report as REPORT_1326x.md, to be dropped

Files: notes/HARMONY.md (one part, 28 lines), solver/inner_stokes/data/x2_zero_by_M.csv (new).

## Commands, exit codes, decisive lines

Python is ~/Source/venv-1274/bin/python. Scripts in bin/ are in this folder; m7_* are in solver/proof.

| command | exit | decisive line |
|---|---|---|
| bin/stored_x2.py | 0 | shift 3 to 5 0.081496, F5/F3 0.435601 at M = 5 |
| same, --mutate=m5 | 1 | |
| bin/x2start.py | 0 | known-zero F7 predictor off by 0.005 (relative) |
| same, --mutate=conj | 1 | off by 0.348 |
| m7_zero_mp.py run --M=5 at x2 | 0 | full step 4.1e-15 |
| control tunes + bin/ctl_check.py | 0 | r1 equals #1272's to 1.1e-13 or better at 4 corners |
| ctl_check.py --mutate=stored | 1 | |
| ctl_check.py --mutate=corner, then m7_wind.py read | 0 | VERDICT NONE |
| m7_wind.py read, known cell | 0 | winding +1, VERDICT ONE |
| m7_wind.py tune at x2's M = 5 place, --num_rate=4 (m7x2/geo4) | 0 | converged; F7/F5 0.4901 |
| same, --prec=320 --num_tol=1e-36 (geo320) | 0 | r1 identical in 25 digits |
| same, F7 = 0 start (zero4) | killed by me | diverging: H5 step 1.06 after 5 evaluations |
| m7_zero_mp.py run from geo4, one step (n1) | 0 | full step (+0.024, -0.027) in (A, w) |
| m7_wind.py tune at (3.4712, 0.2043) (p1) | 0 | converged; F7/F5 0.5212 |
| bin/grid_x2.sh (m7_wind.py grid) | 0 | 6 of 6 points converged |
| m7_wind.py read --grid | 0 | VERDICT UNDECIDED (harmonics move up to 4.0e-3, bar 1e-4) |
| read --max_move=0.01 | 0 | winding -1, VERDICT ONE, bilinear zero (3.49618, 0.19837) |
| read --box=0,1,0,1 (beside) | 0 | winding 0, VERDICT NONE |
| read --mutate=offset | 0 | winding 0, VERDICT NONE |
| m7_wind.py noise (320-bit re-solve of one corner) | 0 | NOISE PASS, 1.7e-5 of r1 |
| same, --mutate=noise | 1 | NOISE FAIL |
| bin/newton_x2.sh n12 (m7_zero_mp.py, rho 0.12) | 0 | zero (3.496847948, 0.198700046), last step 1.5e-10 |
| bin/newton_x2.sh n10 (rho 0.10) | 0 | A differs by 1.2e-9, w by 1.3e-10; last step 1.4e-9 |
| bin/make_csv.py | 0 | three rows |
| wrap_prose.py --since origin/main | 0 | 0 files gained long lines |
| proof_status_lint.py, check_links.py, make_doc_index.py check | 0 | pass, 0 broken |
| solver/proof/check_la_sites.py | 0 | 0 left |

## Not done, and weak points

- The grid is 0.032 x 0.012 in (A, w), not a disc as wide as the M 3 to 5 shift. Another M = 7 zero nearby is not
  excluded. That this zero continues x2 rests on its closeness (0.059) and like harmonics.
- The winding count is weak on its own: largest phase step 159.9 deg against a bar of 160. Newton places the zero.
- Newton ran its 7 iterations at both radii without reaching the floor rule. The error quoted is its last step.
- The raw files are only in ~/Source/out-1326x on macbook-air-m3 (2.3 MB), not in choptuik-large-d-raw. The CSV's
  M = 7 row and the note's grid numbers rest on them. Suggest folder I1326-macm3.
- The CSV is made by bin/make_csv.py and bin/m7_row.py, which are not in the repository.

## Found wrong or inconsistent

- The task's rule says |F7/F5| below 0.3 converges. #1027's text says at most 0.2 converges, 0.3 or more does not,
  and in between is undecided; #1272 used 0.2. No effect here: 0.53 fails both.
- `m7_wind.py read` exits 0 on NONE and UNDECIDED, so its mutation shows in the verdict line, not the exit code.

## Proposed findings row

x2, the low-frequency zero at D = infinity (#1326), has a truncated zero at M = 7, (A, w/w_inf) = (3.496848,
0.198700), but |F7/F5| = 0.53 there (bar 0.3), so it does not converge by #1027's rule; the M 5 to 7 shift 0.059 is
below M 3 to 5's 0.082. Numerical evidence; M = 9 not tried.

## Proposed issue comment

x2 does not converge at seven harmonics by #1027's rule (numerical evidence).

| M | A | ω/ω∞ | \|F₇/F₅\| | shift from M − 2 |
|---|---|---|---|---|
| 3 | 3.526473 | 0.211498 | | |
| 5 | 3.447306 | 0.230840 | | 0.0815 |
| 7 | 3.496848 | 0.198700 | 0.53 | 0.0591 |

| condition | result |
|---|---|
| zero found at M = 7 | yes, Newton at radii 0.12 and 0.10 agree to 2e-9 |
| \|F₇/F₅\| below 0.3 | no, 0.53 |
| M 5 → 7 shift below M 3 → 5 | yes |

M = 9 was not run. The count around the zero covers only 0.032 × 0.012, and its largest phase step is 159.9°.
