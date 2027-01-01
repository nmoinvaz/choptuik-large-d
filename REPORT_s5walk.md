# Walk of solution 5 below D 6 (#1326)

## Verdict

**No point below D 6 counts, and D 6 itself is not determined by this solver.** The noise ladder holds the period of its
start. From different starts it ends `SOLVED` at D 6 at 10.465991947 and at 10.466075163, both with a printed error of
9.9×10⁻⁸. A second program finds 10.4660938122 (given to me, not checked here). *Numerical evidence.*

```
Δ at D 6 (128 points, noise 1e-12, prior 1e-6); printed error of every SOLVED row: 9.9e-8
                                                        off 10.4660938122
start: stored state            ●  10.465991947          -1.0e-4
start: period +1.02e-4         ●  10.465991947          -1.0e-4
start: period and fields       ●  10.466075163          -1.9e-5
second program                 ◆  10.4660938122          0
```

## Which stated quantity would have warned

None of one `SOLVED` line. The wrong state has a constraint of 5×10⁻¹¹ and max|F| 4×10⁻¹².

| quantity | held state, 1.0×10⁻⁴ off | moved fields, 1.9×10⁻⁵ off | warns |
|---|---|---|---|
| printed error | 9.9×10⁻⁸ | 9.9×10⁻⁸ | no |
| constraint | 5×10⁻¹¹ | 5×10⁻⁹ | no |
| smallest σ | 4×10⁻²⁰ to 8×10⁻¹⁹ | 5×10⁻¹⁴ | no |
| equations alone, Δ | −3×10⁻¹³ ± 1.3×10⁻⁷ | +3.8×10⁻⁶ ± 1.3×10⁻⁷ | only the second |
| printed error at `--prior` ×100 | ×100, Δ moves 1×10⁻¹¹ | ×100, Δ moves 1.2×10⁻⁷ | yes |

To judge an old point of any solution:

1. Solve it again with `--prior` 100 times larger. If the printed error grows with it, the error is the prior's and says
   nothing. This is necessary, not sufficient.
2. Solve it from a start with another period **and other fields**. Moving the period alone is pulled back and shows
   nothing.

## Fast sums and `--fast=1`

Neither causes the miss.

| build, D | max\|F\| (harmonics) | σ₁ | Δ reached | svals s | solve s |
|---|---|---|---|---|---|
| fast, 6.6 | 2.623877286249811×10⁻¹¹ | 6.155×10⁻²¹ | 9.03175203944312387645 | 173 | 102 |
| rounded once, 6.6 | 2.623877286249811×10⁻¹¹ | 6.155×10⁻²¹ | 9.03175203944312387645 | 172 | 119 |
| fast, 6.25 | 7.424017201539076×10⁻¹⁰ | 6.915×10⁻²¹ | 9.81863087572708201002 | 203 | 160 |
| rounded once, 6.25 | 7.424017201539076×10⁻¹⁰ | 6.915×10⁻²¹ | 9.81863087572708192889 | 180 | 182 |
| fast, 6 | 4.340478574748352×10⁻¹² | 2.285×10⁻²⁰ | 10.46599194731402651550 | 298 | 207 |
| rounded once, 6 | 4.340478574748430×10⁻¹² | 2.285×10⁻²⁰ | 10.46599194731402651528 | 219 | 201 |

- Rounded once: |F| entries change by up to 6.5×10⁻²⁵ (over the 10⁻²⁸ asked), σ₁–σ₅ by less than 10⁻⁷ %, Δ by
  8×10⁻¹⁷ at most.
- `--fast=1` off: Δ moves by −1.4×10⁻⁸ at D 6.6 and +3.0×10⁻⁹ at D 6. Time +341% and +97%.
- The unchanged program writes the same bytes as the fast build at D 6.6.
- Both private copies also print σ with 17 digits and every residual entry (`mm/print.diff`).
- Times are single runs on a shared machine.

## The walk

- Fast walks went from D 6 to 5.35. Their states keep the period of their starts, so none is a point.
- Newton in 40 harmonics (`--harm=40`) was refused at step 1 at D 5.45, 6.25, 6.6, 7 and 8, including states whose
  period is known. It is no test of D.

## Commits

- `a48797844` on `wip/i1326-s5walk`: section 14 of `notes/FIFTH_SOLUTION_RT.md` and a line in its verdict.
- Raw records: `choptuik-large-d-raw2`, folder `I1326-s5walk-mm5`, last `1caa9aa1`.

## Commands

| command | exit | decisive line |
|---|---|---|
| `verdict.py` on the 40-harmonic runs | 1 | FAIL at D 8 and 7, both starts |
| `python3 why/table.py` | 0 | check 1 ratio 841, check 2 ×100 |
| `why/table.py --mutate=error` | 1 | FAIL: check 1 |
| `why/table.py --mutate=prior` | 1 | FAIL: check 2 |
| `mm/table.py` | 1 | FAIL: \|F\| over 10⁻²⁸ at all three D |
| `mm/table.py --mutate=f`, `sigma`, `period` | 1 | each adds its own FAIL entries |
| `why/run.sh secant_exact` | 2 | `series_lus: order 0: singular or non-finite pivot` |
| other D 6 and `mm/` solves of the tables | 0 | SOLVED |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py write`, `check` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1405 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left |

`why/table.py` was first written to compare the spread with the largest printed error of all runs, loose prior
included. That failed (ratio 8), since those errors are 100 times larger by design. It is now two checks.

## Not done

- No D below 6. D 5.875 to 4 have no value.
- `verdict.py --mutate=known` was not run, and `verdict.py` never passed on any run.
- The moved-fields start was not carried to noise 10⁻²², so 10.466075163 is not a value of Δ.
- `hp/data/points_rt_fifth.csv` is unchanged. Its D 6 row is the held value.
- I stopped my own `--fast=1`-off run at D 6.25 to save time.

## Disagrees with the notes or other computations

- `FIFTH_SOLUTION_RT.md` sections 10 and 12 give D 6 as 10.465991947 with an error of 1.8×10⁻⁹. The second program's
  10.4660938122 is 1.02×10⁻⁴ higher.
- The second program's D 6.25 and 6.6 are 1.8×10⁻⁸ and 9.0×10⁻⁸ from my moved-period solves, which agree with the
  note's rows. Those two rows need the same check.

## Relations (`relations.csv`, not edited)

No row changes. Searched `RELATIONS.md` for the solver, the prior, the period and solution 5. One new row:

| topic | thing_a | thing_b | relation | kind | status | valid_for | how_well | findings | source |
|---|---|---|---|---|---|---|---|---|---|
| Computation | printed error of a solve whose weak directions a prior holds | distance of its period from the solution's | The printed error is the prior's width times a factor. It does not bound how far the period is from the solution. | bound | refuted | solution 5, D 6, 128 points, noise 1e-12, prior 1e-6 and 1e-4 | two SOLVED periods 8.3e-5 apart, each printed 9.9e-8; error ×100 with prior ×100 | (the row below) | notes/FIFTH_SOLUTION_RT.md |

## Proposed findings row

Solution 5 (RT shooting) at D 6: the noise ladder ends SOLVED at 10.465991947 or 10.466075163 by its start, each with a
printed error of 9.9e-8. That error is the prior's width (×100 with --prior ×100). No point below D 6 counts, and the
D 6 value is in doubt. Numerical evidence.

## Proposed issue comment

The walk of solution 5 below D 6 gives no points: the noise ladder keeps the period of its start. At D 6 it ends SOLVED
at 10.465991947 or 10.466075163 depending on the start, with a printed error of 9.9e-8 both times. The error follows
`--prior`, so it says nothing about accuracy. Old points should be re-solved with a looser prior and from a start with
other fields. Section 14 of notes/FIFTH_SOLUTION_RT.md has the table.
