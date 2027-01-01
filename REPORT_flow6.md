# Solution 6 down to D = 4 (#1326)

## Verdict

There is a sixth solution at D = 4. Its period is 22.391725483007, ±1.9×10⁻¹² (the difference of the second and third
grids), and starts moved by 0.1 % to both sides return to it. Numerical evidence; only this program has it below D 7.4.

```
period at D = 4                                       solutions 1 to 6, one step each
  1  3.445452   ███
  2  7.696309   ████████          +4.250856
  3  11.324972  ███████████       +3.628664
  4  15.011519  ███████████████   +3.686547
  5  18.688166  ███████████████████   +3.676647
  6  22.391725  ██████████████████████   +3.703559   (new)
```

| D | period of solution 6 | ± (grid difference) | grids |
|---|---|---|---|
| 7 | 9.653821183853 | 4.5×10⁻¹⁰ | 1 and 2 |
| 6 | 12.375063752734 | 3.7×10⁻⁸ | 1 and 2 |
| 5 | 16.479409469663 | 2.1×10⁻¹⁰ | 2 and 3 |
| 4.5 | 19.094945522126 | 2.3×10⁻¹¹ | 2 and 3 |
| 4 | 22.391725483007 | 1.9×10⁻¹² | 2 and 3 |

At D = 4: size at the center 11.236026, J 7.501, largest q² on the cone 0.99999172, pole at 0.16334.

Solution 4 is also filled in at 19 D from 5.39 to 8, on two grids.

## Commits (on origin/main df821aef2)

- cb28aff00, cddf54c90, b0e842dc6: solution 6 accepted at D 7, 6, 5 and 4.5
- 689fc6d78, b80498fdd, 898b30d0e: the six corrected periods of wip/i1326-conecheck
- f264c9f94 to 46b40a243 (7): the note commits of wip/i1326-s6low (SIXTH_SOLUTION_RT.md)
- 973236467: solution 4 at 19 D
- 524668699: solution 6 to D 4 and its walk (flow_period_walk6.csv)
- 07a8a7959: hp all-D tables
- bf349c33e: notes/FLOW_PERIOD.md

Raw: choptuik-large-d-raw2, I1326-flow6-mm5, d1702751.

## Commands

| command | exit | decisive line |
|---|---|---|
| `flow_period.py check` | 0 | PASS |
| `check --mutate=` period, error, moved, known, pole, bare, floor | 1 each | fires |
| `selftest` | 0 | PASS |
| `selftest --mutate=` edge, field, radius, stored | 1 each | fires |
| `smooth`; `plot --check`; `cone` | 0 | no old cone row changed |
| `flow_period.py table` | 0 | only the D 5 rows of solution 6 replaced (first grid out) |
| `hp/plot_all_solutions.py table` | 0 | 319 solved by two methods or more, 0 apart by more than 1e-12 |
| `plot_all_solutions.py table --mutate=` shift, drop, tail, flow | 1 each | fires |
| D 6.35 solution 4, moved start | SOLVED | returns within 8.4×10⁻¹⁵ |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py`, `check_links.py` | 0 | 0 listed, 0 broken |
| `check_csv_makers.py`, `make_doc_index.py check`, `check_la_sites.py` | 0 | pass |
| paper/light, lowd, physics, math, echofree checks | 0 | pass |
| paper/family check_paper.py, make_values.py, plot_figures.py `--check` | **1** | pass on origin/main |

**The family paper's three checks fail on this branch.** This is expected from the new rows and needs your paper change:

- `check_paper.py`: 4 FAILs (values.tex, the figures, the table of programs, "the five at D = 4").
- `make_values.py` line 94: a hard assert that the lowest D of solutions 6 and 7 in the series table equals the
  all-D table's. Solution 6 now goes to D 4, so the line itself needs an edit.

## Not done

- D 6 and 7 have the first and second grids only.
- Solution 4's fill has no moved starts except the one at D 6.35, and no third grid.
- No other program confirms solution 6 below D 7.4.
- The phase of the size law (R098) is not computed for solution 6.
- `check_numbers.py` was not run: it reads none of the changed tables.

## Disagreements and things to fix

1. **The count of reversals cannot identify the solution.** F changes sign twice per period in all six at D 4
   (raw `ident/ident.out`). The size at the center and J do.
2. RT at D 7.2 ends 3.7×10⁻⁵ and 3.9×10⁻⁵ above this program's 9.246569185009. The flow solves at D 7.2 in
   SIXTH_SOLUTION_RT.md section 4 ended NOT SOLVED by their own goal of 1e-17 (correction 1e-16 to 2e-15).
3. The first grid at D 4 is 2.2×10⁻⁸ from the second, not near 1e-4: its gap does not keep growing below D 5.
4. The recipe's tol 1e-15 is below the floor of these solves. I used 1e-13; the last corrections are near 1e-14.
5. The D 7.6 and 7.8 periods of the other program were not re-solved. The polynomial through the walk's four starting
   periods gives them within 5.4×10⁻⁵ and 1.1×10⁻⁴ (`check78.py`).
6. `solver/inner_conv/plot_large_d_period.py --check` already fails on origin/main (stored picture stale, 467 dots).
   On this branch it draws 466; no solved point is lost.
7. `make_doc_index.py write` under the macOS python3 (3.9) rewrites a SOFTWARE.md line wrong, and its own check then
   passes. 3.14 is right.

## Forecasts

Written before the D 4 runs: J 7.50 (got 7.501), size 11.24 (11.236), period 22.24 (0.7 % low). The task's 22.4 is
0.04 % high.

## Proposed findings row (numerical evidence, low D)

> Six echoing solutions are computed at D 4. The sixth has the period 22.3917254830, +-1.9e-12 between two grids, and
> starts moved by 0.1 % to both sides return to it. One program followed it from D 8.25; no other has a value below
> D 7.4. Its size at the center is 11.236 and J is 7.50. The steps from solution 2 on at D 4 are 3.629, 3.687, 3.677
> and 3.704.

It changes F1404 (five to six), F1344 and F1243 (the steps at D 4 are even to 2.1 %, not 1.4 or 1.6 %).

## Proposed relation changes

| id | change |
|---|---|
| R199 | valid_for "solutions 4 to 6, D 4 to 8". how_well add: "solution 6 followed from D 8.25 to 4; another formulation has no value below D 7.4". |
| R007 | Replace "turn after solution 4 at D 4" by "go up and down by turns at D 4". how_well: "D 4: 3.6287, 3.6865, 3.6766 and 3.7036, within 2.1 %". |
| R006 | how_well: "at D 4 the solved steps 3 to 6 are 34.5 to 35.9 % below 16 (D − 2)^(−3/2)". |
| R013 | how_well: "below D 7 the step is smaller: 1.32, 1.35, 1.39, 1.40 and 1.41 at D 4, solutions 1 to 6". |
| R017 | how_well add: "the later steps at D 4, 3.687, 3.677 and 3.704, are 1.3 to 2.1 % above 3.628". |

No new relation row.

## Proposed issue comment

> Solution 6 is now solved down to D = 4: period 22.391725483007, ±1.9e-12 between two grids, and starts moved by
> 0.1 % to both sides return to it. That makes six solutions at D = 4. The steps from solution 2 on are 3.629, 3.687,
> 3.677 and 3.704. At D 7, 6, 5 and 4.5 the periods are 9.653821184, 12.37506375, 16.479409470 and 19.094945522. Only
> one program has it below D 7.4. Numerical evidence.
