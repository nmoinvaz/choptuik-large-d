# First slopes of the growth dots from D = infinity (#1326)

## Verdict

- The first slope a1 of every growing rate of solutions 1 to 7 follows from the D = infinity solution alone, by
  first-order perturbation with the background's own slope x1. Numerical evidence.
- Against fits of solves, 38 of 40 slopes of solutions 2 to 6 pass the bar (26 within 0.1%). Two of solution 5 miss by
  about 1%, so `compare` exits 1. The likely cause is the solves' own accuracy (`solves_allow`), not shown.
- a2 is computed by differences. No perturbation formula was derived and X2 is never formed.
- The derived terms do not explain the lead 0.7794. The e-series to second order has no zero; the x-series puts the
  meetings of solutions 2 to 5 at D 25.1, 34.8, 44.0, 52.9 against 19.2, 25.7, 32.3, 39.0. The ratio is not one number:
  0.775 to 0.783, with fit ranges that do not all overlap.

First pair, Im of a1: solutions 2 to 6 give -26.136, -35.183, -43.914, -52.435, -60.803; the fits of solves give
-26.129, -35.182, -43.907, -52.457, -60.812.

## Commits (branch wip/i1326-dotslope)

- 91a373fa4 dots: add a1 of every growing rate from D = infinity
- fb7a381d3 dots: add the light cone's x to second order
- ceab483c8 dots: add the comparison and meeting commands of dot_slope
- aa00592c7 dots: add x1 and x2 of the light cone for solutions 1 to 7
- 1a5729139 dots: scale the pencil by 1 and refuse a wrong count of rates
- 5e578085a dots: add a1 of every growing rate of solutions 1 to 7
- 8d78f64c5 dots: use larger blocks for solutions 4 and 5 and fit a folded pair
- 0c0427d1d dots: take a1 of solutions 4 and 5 on larger blocks and test it on states
- b12954e28 dots: compare a1 with the fits of solves at finite D
- b85a3e111 dots: add a2 of every growing rate of solutions 1 to 7
- b2744dc1f dots: compare a2 with the fits, and with a1 held at the derived value
- 66f97060f dots: add where the series of the first pair put its meeting
- 99223031c dots: list the cut series at the solved meeting
- 40a4827e9 dots: print how far a2 is from the two fits of the solves
- 1b98291a9 dots: note the first slopes, the second order and the meeting
- 4f0ac2f12 notes: list the growth dots' first slopes in the index

A last commit adds this report as REPORT_dotslope.md; drop it at the merge.

## Commands (from the worktree root, `python` = ~/Source/venv-1326k/bin/python, one thread)

`D` = solver/newmath/dot_slope.py, `S` = ~/Source/out-dotslope/states_inf, `F` = ~/Source/out-dotslope/states,
`SOL6` = ~/Source/out-chain2/sol6.

| Command | Exit | Decisive line |
|---|---|---|
| `D table S --csv=solver/newmath/dot_slope.csv` | 0 | 24.4 min, peak 8.83e9 bytes |
| `D second S --solutions=K --csv=...`, K = 1 to 7 | 0 | a1 by differences within 1e-6 (block A of solution 7: 1.1e-4) |
| `D cone S --csv=solver/newmath/dot_slope_cone.csv` | 0 | x1, x2 of solutions 1 to 7 |
| `D compare --sol6=SOL6 --csv=solver/newmath/dot_slope_compare.csv` | 1 | 40 slopes, 2 outside, 26 within 0.1% |
| the same, `--mutate=nox1` | 1 | 40 slopes, 35 outside, 4 within 0.1% |
| `D compare --order=2 --sol6=SOL6 --csv=solver/newmath/dot_slope_compare2.csv` | 1 | solution 6, m = 1, Re: -41.68 vs -37.40 |
| `D meet F --csv=solver/newmath/dot_slope_meet.csv` | 0 | three-term sum at the meeting: -0.22 to -0.24 in x |
| `D table S --solutions=6 --s=0.6 --csv=scratch` (control) | 1 | 7 rates, expected 6 |
| `D check S/n2.txt --states=F` | 0 | PASS, 6 of 6 checks |
| `... --mutate=nox1` | 1 | 4 checks FAILED |
| `... --mutate=x1` | 1 | 4 checks FAILED |
| `... --mutate=sign` | 1 | 2 checks FAILED |
| `... --mutate=explicit` | 1 | 3 checks FAILED |
| `... --mutate=x2` | 1 | 1 check FAILED |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3239 links, 0 broken |
| `make_doc_index.py write`, then `check` | 0, 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 929 tracked CSVs |

Raw output: choptuik-large-d-raw2, folder I1326-dotslope-mm5 (a8d4cd8).

## Not done

- No second-order perturbation formula, no order above two.
- Solution 7 has no solves to compare with; solutions 8 to 10 were not run.
- Solution 5's two misses are not settled. Solves past D 2174, or tighter ones, would settle them.

## To know before merging

- The branch conflicts with origin/main in SOFTWARE.md only (the folder count). `make_doc_index.py write` after the
  merge regenerates it.
- The memory limit was exceeded once: the `table` run held 8.83e9 bytes (limit 8 GB). Later runs stayed under 7e9.
- Solution 5's meeting (39.0) is quoted from `finite_dd_meeting.py` on wip/i1326-findd (38.95 to 39.03 over fit
  choices), read there and not merged. It is a constant in `dot_slope.py` (`SOL5_MEETING`).
- Float64 rates on the stored states of solution 5 below D 50 are wrong: blocks (80,21) and (100,25) disagree, even on
  the front.
- The first comparison was not blind to the fits' first-pair values, which the brief gave. The table was committed
  before the comparison (5e578085a); solutions 4 and 5 then moved to larger blocks, by 4.3e-3 at most.

## Wrong or unbacked elsewhere (not edited)

- proof/FRONT_SLOPE.md (section 7) puts `I1326-slopeproof-sprite` in "the raw-data repository". It is in
  choptuik-large-d-raw2.
- The brief's meetings: solution 4 is 32.276 in notes/CHAIN_FINITE_D.md, not 32.26, and solution 5's "about 39.0" has no
  file on main.
- The brief gives solution 6's fitted Im as -60.80; the five solves give -60.812 by the 4-term fit here.

## Proposed findings row

Numerical evidence: the first slope a1 in L = L0 + a1/(D-2) + ... of every growing rate of solutions 1 to 7 follows from
D = infinity alone. 38 of 40 match fits of solves at finite D (solutions 2 to 6); two of solution 5 miss by 1%. Two
orders do not give where the first pair meets.

## Proposed issue comment

The first slopes of the growing rates now follow from the D = ∞ solution alone: first-order perturbation, with the
background's slope solved from one linear system (notes/DOT_SLOPE.md).

| Solution | a1 of the first pair, Im | Fit of solves |
|---|---|---|
| 2 | −26.136 | −26.129 |
| 3 | −35.183 | −35.182 |
| 4 | −43.914 | −43.907 |
| 5 | −52.435 | −52.457 |
| 6 | −60.803 | −60.812 |

38 of 40 slopes of solutions 2 to 6 pass; the front and the first pair's real part of solution 5 miss by about 1%. The
series to second order do not say where the first pair meets.
