# aim5 (#1331): an independent tuned border at D = 4, from next to solution 2 to solution 1

## Verdict

Partly supported, on one grid and one start. A collapse started next to solution 2 (eps = -1e-3 of mode 2, strength
alone tuned) has a border (p* = -8.100448786093e-06, bracket 1.8e-25, double-double). On it the run leaves solution 2
within about one half period and follows solution 1 for 4 half periods that test 1 (cone fit) and the gap ratios
(0.1783, 0.1784) show, not 6 or 7. The two sides separate by 101.06 per half period at the end (97.8 to 102.3 over the
last 4 ratios, 2.3 % from 100.15).

The result rests on test 3 for the method (solution 1 known case: gap ratio 0.17858 over 12 zeros, separations 100.10 to
101.04, both with a control that fails) and on tests 1 and 2 for the border. Test 2 as written before the run FAILS on
the solution 2 border: two ratios of the departure (3.19 and 128.6) are growth factors of neither solution. It passes
only with a window (`--win_lo=1e-18`) chosen after seeing the data. Only one of the four starts ran to a border
(eps = -1e-3, mode 2); eps = -1e-5, eps = -1e-4 of mode 3 and eps = +1e-3 stalled. The second grid (N 20) passes for
the known case and is not done for the border.

## Commits (branch wip/i1331-aim5)

d2769149f border_second.csv and doc index; 5baeae1dc results in notes/BORDER_SECOND.md; 13cbbbbda ratio column fix;
6036e9513, 86a894cc3, a99670969, e92d6364d, 8c1a2cf82, 7c34ad890, 4e568b785, 9f18de5c4, d9e3f4ab0, ef89832e5 the
programs; e73e5e9a1 the forecast. Raw output: choptuik-large-d-raw2 folder `I1331-aim5-dh610/`, commit be66ca65.

## Commands and exit codes

| command | exit | decisive line |
|---|---|---|
| `border_second.py selftest` | 0 | smooth passes, floor-then-jump fails, kink fails: [True, True, True] |
| `border_second.py checkdd r3/fin/s1_N16_dd --win_lo=1e-24` (S1, Xe = 1 schedule) | 0 | test 2 PASS, 12 ratios 100.10 to 101.04 |
| same on the cone-following S1 run (`r4/fin/s1c_dd`) | 0 | test 2 PASS; fitdd PASS, Xc 0.24 to 0.36 |
| `checkdd` on the planted kick (`r3/s1_N16_dd_kick`) | 1 | test 2 FAIL, as required |
| `checkdd r4/fin2/s2v2b --win_lo=1e-24` (S2 border) | 1 | FAIL: ratios 3.19 and 128.6 in the window |
| same with `--win_lo=1e-18` (chosen after the data) | 0 | PASS on 4 ratios 97.8 to 102.3 |
| `fitdd r4/fin2/s2v2b` | 0 | zero 1 fits S2, zeros 4 to 7 fit S1 (Xc 0.66, 0.34, 0.24, 0.24) |
| `fitdd ... --mutate=scale` | 1 | fails as required |
| `border_second.py border ... --case=S1_N20_G3_double` | 0 | ratios 14.8, 95.7, 100.11, 100.156, 100.133, 98.2, 37.7; PASS |
| `wrap_prose.py --since origin/main` | 0 | 0 of 480 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4935 links, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1560 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 3638 sites, all exempt |
| `check_numbers.py --selftest` | 0 | 0 items differ |

## Not done

- Starts eps = -1e-5 of mode 2, eps = -1e-4 of mode 3 (stalled at a third segment), eps = +1e-3 of mode 2 (the cone
  fit cap Xc <= 1 makes dt tiny).
- The border next to solution 2 on a second grid: the N 20 double-double run takes about 17 min per evolution. The N 20
  double runs use an Xe = 1 schedule; their first three ratios agree with N 16 (918.0, 3.20, 128.5), the rest are not
  resolved. A rerun with the final code did not reproduce them (void log in `r5/`) and one with cone-following cuts
  stays long at q = 0.99999265.
- Bisection below a bracket of 1.8e-25 and zeros past the 9th; the last 3 ratios before the hole are not shown to be
  growth factors.

## Wrong or weak in the notes

- The task's claim of 6 or 7 half periods on solution 1 is not shown: 4 are.
- The departure ratios 919, 3.2, 128.6 appear at N 16 and N 20 alike, so they are not a grid effect. I did not find
  their cause (the mode extension beyond X = 1 is a tapered continuation; the G2 modes are used with G3 states).
- The `fitdd` proxy of test 1 FAILS on the known case with the Xe = 1 schedule, because the cone sits on the edge by
  construction; I did not recalibrate it.
- The adaptive-dt control passed test 2 (it is not a discriminating control); the planted kick is the control used.
- `checkdd --mutate=kick` on a run without a kick only labels it; use it on the kick run's output.
- The border is that of one discrete map (grid, schedule), not of the continuum.

## Relations

- R173: sharpen to: a collapse next to solution 2, tuned in strength alone, has a border that leaves solution 2 and
  follows solution 1 for 4 half periods (double-double, N 16, one start); the claim of 6 to 7 is not reproduced.
- R233: confirm its content for the end point: the cone of solution 1 drifts inward (X_c 0.945, 0.66, 0.34, 0.096 at
  zeros 3 to 6), and the run follows solution 1 only with cuts that follow it.
- New rows: (a) the difference of the two sides of the solution 2 border grows 100.64 and 101.06 per half period
  after a departure with ratios 919, 3.2, 128.6, status numerical evidence; (b) on solution 1 the separation is 100.15
  within 0.9 % and the gap ratio 0.17858 over 12 zeros, double-double, status numerical evidence.

## Proposed findings row (status: numerical evidence)

F-aim5: Independent flow evolution, double-double, N 16: the solution 2 border (eps -1e-3, mode 2) leaves S2 and follows S1 for 4 half periods, separation 101 per half period; test 2 as pre-written fails, 6 to 7 half periods not reproduced; one start only.

## Proposed issue comment

aim5: an independent border search (family_referee's flow evolution, double-double, cone-following cuts) finds the border next to solution 2 for eps = -1e-3 of mode 2 (p* = -8.1004e-6, bracket 1.8e-25). Test 1 passes; the run follows solution 1 for 4 half periods (fit), with separation 101 per half period and gap ratios 0.1783, 0.1784. Test 2 as defined fails (departure ratios 919, 3.2, 128.6 are not growth factors); passes post hoc on the last 4 ratios. The known case passes (gap ratio 0.17858 over 12 zeros, ratios 100.10 to 101.04). Three starts stalled; second grid not done for the border. Branch wip/i1331-aim5, raw I1331-aim5-dh610.
