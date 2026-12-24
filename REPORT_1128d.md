# #1128: the fast mode's Stokes derivative in multiprecision, and the weak block's rows at M = 5

## Verdict

Step 4 does not pass at either M (numerical evidence).

- D_k is now known at M = 3 and 5: its rows at xi1 0.2, 0.25, 0.3 agree to sine 1.4e-31 and 1.3e-23.
- M = 3: the slow pair's two-point rows approach D_k's like 1/n (0.018 at D 400 -> 500; 0.22 against the second
  zero's D_k). The all-point fit does not (0.16; planted 2e-5).
- M = 5: nothing is shown. The slow pair's sine is 0.08 at D 400 -> 500, not like 1/n, and on 8 of 9 windows it is
  smaller against the second zero's D_k.
- The faster pairs do not approach D_k's rows at either M.
- Step 5 (W) not done, as ordered when step 4 fails.

Branch wip/i1128-stokes-mp. Written up in section 18 of notes/FACTORED_FORM_S.md.

## Commits

| commit | title |
|---|---|
| e9aac9a7 | compute the join's Stokes derivative in multiprecision |
| b7bf45ac | compare the weak block's rows with the Stokes derivative |
| a2e5f082 | compare the faster rows modulo the slower ones |
| c9caa56a | start the Stokes derivative's fast solutions at 0.075 |
| 5a828332 | describe the comparison's estimators and pass criterion |
| 56134e84 | stop the Stokes derivative where p is not a zero (adds stokes_mp.csv) |
| 577354b2 | write up the Stokes derivative and the weak block rows |
| 12b1f523 | add a control for the fast solutions' residual check |

## Commands, exit codes, decisive lines

`python3 stokes_mp.py ...` from solver/factored_s/, one thread each, nice 10, under gtimeout. D = --json=DIR,
B = --blocks=out-1128s/s. All were rerun 06:28-06:52 UTC (out-1128d/repro/, repro.summary): stokes_mp.csv and all
20 JSON files came out byte for byte as in the first runs. `--mutate=series` was added while that rerun ran; it
changes nothing without the flag.

| command | exit | decisive line |
|---|---|---|
| rows 3 5 --csv D | 0 | sines between radii 1.4e-31 (M=3), 1.3e-23 (M=5); residual 4.3e-32, 3.6e-28 |
| rows 3 5 --at=second D | 0 | sines 6.0e-26, 2.8e-16; residual 3.8e-29, 8.2e-26 |
| double D | 0 | slow rows' sine against join2_weak 2.07e-4 (second pair 4.1e-9) |
| compare 3 B D | 1 | MISS slow pair, second pair |
| compare 5 B D | 1 | MISS slow, second, third |
| compare 3, 5 B D --planted | 0, 0 | every pair passes |
| compare 3, 5 B D --planted --second=1 | 0, 0 | slow fit 1.5e-4, 1.6e-4; worst 2.5e-4 (M=5 third) |
| compare 3, 5 B D --planted --left=1 --second=1 | 1, 1 | slow fit 6.4e-2, 0.20 (limit of the planted form, below) |

Controls (each must fail):

| command | exit | what fires |
|---|---|---|
| rows 3 --mutate=coupling | 1 | max \|J\| 36 at xi1 0.2: p is not a zero (10 min; run at M = 3 only) |
| rows 3 --mutate=second | 1 | rows change with xi1, sine 1.5e-1 |
| rows 3 --mutate=series | 1 | residual 1.7e-8, limit 1e-25 |
| double D --mutate=second | 1 | slow rows' sine 0.88 |
| compare 3, 5 B D --planted --mutate=lambda | 1, 1 | slow fit 5.4e-3, 7.9e-3 |
| compare 3, 5 B D --planted --mutate=second | 1, 1 | slow fit 0.25, 0.17 |
| compare 3, 5 B D --mutate=second | 1, 1 | exit does not discriminate; values in section 18 |
| compare 3, 5 B D --mutate=lambda | 1, 1 | exit does not discriminate; fit 0.16 -> 0.10, 3.9e-2 -> 3.6e-2 |

Checks from the root, all exit 0: wrap_prose.py --since origin/main, proof_status_lint.py, check_links.py,
make_doc_index.py write and check, check_csv_makers.py, and check_la_sites.py in solver/proof.

The script uses no np.longdouble.

## Acceptance by step

| step | bar | result |
|---|---|---|
| 1 | forecast | out-1128d/forecast.md |
| 2 | rows agree to 1e-10 between radii, both M | pass (1.4e-31, 1.3e-23) |
| 2 | M = 3 slow rows against join2_weak to about 1e-3 | pass (2.1e-4) |
| 3 | planted slow rows within 1e-3, both M | pass for (1 + R/n) on the right only |
| 4 | rows of S approach D_k's | fail at both M |
| 5 | W at M = 3 | not run |

The radius agreement does not test the fast solutions' start values: with 1e-6 error in one coefficient the rows
still agree to 1.4e-31. The residual check does.

## Misses and limits

- Planted truth passes its 1e-3 bar at both M (2.5e-4 at worst) only for the correction form (1 + R/n) on the right.
  With W(1 + L/n) on the left too, the same fit misses: 6.4e-2 (M = 3), 0.20 (M = 5).
- The all-point fit replaced the two-point transfer as the pass criterion. It was chosen before the planted and the
  real runs. A second change, comparing the faster rows modulo the slower ones, was made after seeing the data and is
  not in the exit code.
- On the join's S every compare exits 1, so the controls there do not discriminate by exit code. The values do at
  M = 3; at M = 5 they do not (above).
- The planted control under the hierarchy of the field basis (second zero, --h) was not run.
- Moving an eigenvalue barely changes the fit on the real M = 5 data (3.9e-2 to 3.6e-2).
- The causes of the two hung runs are inferred; they logged no steps.
- I lost about 5 h (01:14 to 05:59 UTC) waiting on those two runs with no time cap.
- Forecasts and scores: out-1128d/forecast.md.

## Wrong in the notes

Nothing found wrong in section 17 or join2_weak.py in what I compared: its M = 3 slow sines (0.058, 0.018, 0.025)
are reproduced, and `double` agrees with its rows to 2.1e-4. Its planted miss (1.2e-3) sits on the window D 200 -> 300,
where two phases alias. That is an explanation, not a fault in the text. I did not check its other numbers.

## Proposed findings row

| F(next) | 2026-12-24 | #1128: D_k = M(xi1)^-1 DJ in multiprecision (M = 3, 5; xi1 0.2-0.3 agree to 1.3e-23). The projected join's weak-block rows fail the pass test against it at both M: at M = 3 the slow pair's two-point rows approach it like 1/n, the all-point fit and faster pairs do not; at M = 5 D <= 500 does not tell it from the second zero's. | numerical evidence |

## Proposed issue comment

The fast mode's Stokes derivative D_k = M(xi1)^-1 DJ is now computed in 256 bits at M = 3 and M = 5, and it does not
depend on xi1 (row sines 3e-16 or less between 0.2, 0.25 and 0.3, at both zeros). The comparison of the projected
join's weak block with it does not pass at either M. At M = 3 the slow pair's rows still approach D_k's like 1/n from
window to window, but a fit over all D >= 80 does not. At M = 5 the rows get closer (0.08 at D 400 -> 500) but cannot
yet be told from the second zero's. Section 18 of notes/FACTORED_FORM_S.md has the numbers. The next step would need
blocks at larger D with a resolved gap, which the present join does not give at D 700 and 1000.
