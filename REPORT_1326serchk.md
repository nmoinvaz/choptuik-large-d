# Report: independent check of solutions 6 to 11 at D = ∞ (#1326)

## Verdict

Solutions 6 to 11 hold, as numerical evidence. A second program converges on each from the states of `ladder_newton`
and finds the field equations satisfied, at D = ∞ and at D = 1000. No error was found in the solver's equations or
recursion. Nothing excludes a solution between or beside them.

| solution | Δ | dropped part, factor per 4 harmonics | the table of 47ee44188 |
|---|---|---|---|
| 6 | 1.16941764478512 | 13.5 to 14.4 | agrees to 1×10⁻¹⁴ |
| 7 | 1.1192519034447 | 12.8 to 13.8 | agrees to 1×10⁻¹³ |
| 8 | 1.07571925557 | 10.3 to 11.1 | agrees to 4×10⁻¹¹ |
| 9 | 1.0374245032 | 10.1 to 10.8 | off by 5×10⁻⁸ |
| 10 | 1.003357826 | 9.8 to 10.6 | off by 3×10⁻⁷ |
| 11 | 0.97276694 | 9.7 to 10.4 | off by 9×10⁻⁸ |

The digits of Δ are those left by the last step in M (41 to 49) and by J + 30. They are differences, not bounds.

The full note is `notes/SERIES_SOLVER_REVIEW.md`. The program is `solver/inner_conv/series_state_check.py`, with five
CSVs `solver/inner_conv/data/series_state_*.csv`.

The solver was reviewed at 47ee44188. Its files were first opened after commit 3258e1f8c (2026-12-25 19:39 UTC).

## Commits

Branch `wip/i1326-series-check`, base `origin/main` 46bf9feb4. Times UTC.

| commit | time | title |
|---|---|---|
| 3258e1f8c | 19:39 | series: write a second evaluator and Newton step for the center series |
| 10471be3e | 20:30 | series: read the solver's states and repeat its cut in the evaluator |
| 296261f29 | 20:53 | series: take the Newton step in powers of v too |
| a9769c681 | 20:55 | series: judge the Newton step by how its ratio squares |
| 8f015d0ef | 21:02 | series: check the fields at three distances in the series variable |
| 167328561 | 21:04 | series: add the table command and say how the CSVs are written |
| 8d73c9e69 | 21:12 | notes: read the series solver line by line |
| 36a9dcd8e | 21:47 | series: add finite-D and count tables |
| 86c362324 | 21:47 | notes: say what the second series program computes |
| 63b9eeedd | 22:05 | series: take finite D in v too, and add residual and field tables |
| c684b95ba | 22:12 | series: report the dropped part and the fields, add step and count tables |
| 985101266 | 22:53 | series: follow the light ray for 20 periods, and fill the step tables |
| 6dfde2869 | 22:54 | series: report the tests, the values of Delta and the gap question |
| 92debf294 | 22:56 | series: add the table at D = 1000 and say how each table was made |
| fb639050c | 22:57 | series: report the fields and the cone at D = 1000 |
| c3267f28d | 22:58 | series: list the review in the indexes and wrap its long lines |
| e6036abb6 | 22:58 | series: note what a later solver commit changes |
| e6cc729cc | 23:18 | series: give a verdict per solution and add 10 and 11 at D = 1000 |
| 9ea6b2b06 | 23:18 | series: say where the field points lie and name the metric factor |
| b1b624af9 | 23:21 | series: exit 1 from table when a row of fields fails |
| e505f1bdf | 23:23 | series: say what main now holds of the reviewed solver |

`origin/main` has moved since the base (274 commits at 23:22 UTC). A trial merge conflicts only in `SOFTWARE.md`, on
the folder's file count. `make_doc_index.py write` rebuilds it.

## Commands and exit codes

Run from `solver/inner_conv` with `/Users/nathan/Source/venv-1274/bin/python series_state_check.py`, one thread,
nice 12. `$O` is `/Users/nathan/Source/out-1326serchk`. All at e505f1bdf (`$O/logs/final_controls.log`).

| command | exit | decisive line |
|---|---|---|
| `planted --var=u` | 0 | evaluator minus quadrature 4.52e-29 |
| `planted --var=v` | 0 | 1.20e-30 |
| `planted --var=u --mutate=coef` | 1 | 2.20e-13, FAIL |
| `newton --var=v --state=$O/lad/n1_M17.txt --M 17 --J 50 --steps=3 --bits 900` | 0 | steps 3.2e-13, 1.3e-20, 2.0e-40 |
| the same with `--mutate=jacobian` | 1 | steps 3.2e-13, 2.2e-16, 7.3e-19, not quadratic |
| `newton --var=v --state=$O/lad/n1_M17.txt --M 25 --J 70 --steps=2 --bits 900` | 0 | Δ 1.643893745125357513734 |
| `newton --var=v --state=$O/lad/n2_M17.txt --M 25 --bits 900 --steps=2` | 0 | Δ 1.496022781007730 |
| `residual --state=$O/lad/n6_M33.txt --tol 1e-18` | 0 | as_cut 2.5e-26 |
| the same with `--mutate=coef` (1e-9) | 1 | as_cut 5.7e-8 |
| `fields --state=$O/lad/n1_M17.txt --tol 1e-5` | 0 | defects 7e-11 to 8e-10 |
| the same with `--mutate=product` | 1 | eq_c 0.5 |
| `fields --state=$O/lad/n6_M33.txt --tol 1e-2 --mutate=product` | 1 | eq_c 0.5 |
| `fields --D 1000 --tol 1e-3 --state=$O/nk/n6_D1000.json` | 0 | momentum 4.8e-7 |
| the same with `--mutate=product` | 1 | momentum 1.16 |

The certified Δ of solutions 1 and 2 are 1.643893745125357513722869 and 1.496022781007737.

The `table` commands are in the program's docstring. `table --what=fields --D 1000` on `n6_D1000.json` exits 0, and
with `--mutate=product` exits 1 (`$O/logs/tab_exit_codes.log`).

Lints from the root, all exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, and `check_la_sites.py` in `solver/proof`.

## Findings on the solver

The note's section "The solver line by line" has the line numbers. In short:

1. Fixed-point `add`, `mac` and `take` do not check overflow. One guard looks at the last row only.
2. A zero pivot would give NaN, which becomes 0.
3. The stop test is on the step of Y only.
4. A run without convergence still writes OUT (the driver does test the exit code).
5. `residual` cannot see what the cut drops, and `walk` cannot find an unexpected root between two solutions.
6. Before 47ee44188 the driver could return solution 7 as solution 8, with exit 0 (`climb8.log`).

A later commit, 5049c4ce7, answers 4 and part of 3. It is not on main. I read its diff and did not run it.

## Not done

- No search for a solution between neighbours, and no winding count.
- Fields at D = ∞ on the M = 33 states only. Finite D at D = 1000 only, at M = 17 (M = 25 for solution 6).
- Solutions 12 and above were not checked.
- Changes to the solver after 47ee44188 were not reviewed.

## Wrong in the notes or data

- `data/ladder_law_states.csv` at 47ee44188 gives solutions 9 to 11 with more digits than they have. Main now holds
  values at M = 41, within 5×10⁻⁹ of mine.
- I found nothing wrong in `proof/A_all.md` 1 and 2 or `notes/CONVERGENT_SERIES.md` 1 to 3 as far as the program uses
  them.

## Outputs

States, Newton steps and logs: folder `I1326-1326serchk` of the raw-data repository. Forecasts and scores:
`forecast.md` there and in `$O`. `lad/` there is the docstring's `N` and `nk/` its `K`.

## Proposed findings row (numerical evidence)

> Solutions 6 to 11 at D = ∞ (#1326): a second program converges on each from the states of ladder_newton 47ee44188 and meets the field equations, also at D = 1000 (numerical evidence). Δ = 1.16941764478512, 1.1192519034447, 1.07571925557, 1.0374245032, 1.003357826, 0.97276694. The table of that commit is off by up to 3×10⁻⁷ at 9 to 11. No gap between solutions is excluded.

## Proposed issue comment

> Solutions 6 to 11 at D = ∞ pass an independent check (numerical evidence). A second program, written from A_all and
> CONVERGENT_SERIES before reading the solver, converges on each from the solver's states, with Newton steps up to M = 49: Δ =
> 1.16941764478512, 1.1192519034447, 1.07571925557, 1.0374245032, 1.003357826, 0.97276694. The field equations hold at
> D = ∞, and at D = 1000 out past the light cone with 1 − 2m/r ≥ 0.9999. No error was found in the solver's equations
> or recursion. It has silent failure modes (overflow unchecked, stop test on the step of Y only), listed in
> notes/SERIES_SOLVER_REVIEW.md on branch wip/i1326-series-check. No search between neighbouring solutions was made.
