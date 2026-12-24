# Are the echoing solutions sheets of one function of complex D? (#1326, #1236)

## Verdict

No pair of solutions is shown to be joined at a complex D. *Numerical evidence.*

| Pair | Verdict |
|---|---|
| 1 and 2 | no joint branch point where planted ones are found (region G); elsewhere undecided |
| 1 and 3 | the same |
| 2 and 3 | undecided, by the rule set before the real run |

Region G, the planted places where the quadratic approximants find the join (e = 1/(D − 2), with the conjugates):

| \|e*\| | Angles of e* |
|---|---|
| 0.01, 0.02 | 20°, 60°, 90°, 130°, 160° |
| 0.05, 0.1, 0.2 | 20°, 60°, 90° |
| 0.3, 0.45 (jump of 1 and 2 only) | 20°, 60° |

Not covered: negative real e (with the #1098 singularity near e = −0.055), the left half plane beyond |e*| = 0.02,
|e*| above 0.45, and jumps 10⁻² or less of the real difference.

Step 5 (the same with A) applies only to a "joined", and there is none.

The full note is `notes/SOLUTION_SHEETS.md`.

## Branch

`wip/i1326-sheets`, from origin/main. The last commit adds this report and is meant to be dropped.

```
274478aba sheets: add reader, plants and quadratic-approximant search
a0790d1e7 sheets: add pole search, plant grids, real run and checks
3ca13181d sheets: add a planted grid around the real crossing
247abcdd0 sheets: add the difference test, an added-noise rule and the tables
86c9daf88 sheets: write the accuracy table and add the named-plant grid
471aeb0eb sheets: require the difference test on a plant with no added pole
a93dfe985 sheets: score the planted region and false points from the CSV
327fa06be sheets: give the real difference rows a shape column
732758e72 sheets: plant the jump of solutions 1 and 3 too
c48553348 sheets: run the difference test one pair at a time
3fe1c30d9 sheets: plant at the two places of the first real run's points
ff8f03d26 sheets: read D through D_exact and fix the omitted-harmonic line
c57551b57 sheets: add the table of rows, plants and runs
07c453ce5 sheets: write up the verdict on joined solutions
af98e8bfd sheets: say how long the runs take and on how many processes
```

## Commands

Run from the worktree's root with `/Users/nathan/Source/venv-1128m/bin/python`, one thread per process, nice 10.
RUNS is `/Users/nathan/Source/out-1326j`.

| Command (`hp/solution_sheets.py` unless named) | Exit | Decisive line |
|---|---|---|
| `check` | 0 | all checks pass |
| `check --mutate=sheet` | 1 | FAIL: second root |
| `check --mutate=noise` | 1 | FAIL: method 1 planted, method 2 planted |
| `check --mutate=branch` | 1 | FAIL: method 1 control, method 2 control |
| `check --mutate=smooth` | 1 | FAIL: difference test |
| `accuracy` | 0 | solution 1, D 12 to 36: 283 rows, median 1.84e-17, max 5.95e-14 |
| `plants`, strong to sparse, F 0 and 1e-14 (`grids.log`) | 0 | all 11 runs exit 0 |
| `plants`, named and bare (`grids2.log`) | 0 | all 6 runs exit 0 |
| `plants --pair=13`, near and strong (`grids3.log`) | 0 | all 4 runs exit 0 |
| `plants --grid=echo`, F 0, 1e-14, 1e-10 (`grids4.log`) | 0 | all 3 runs exit 0 |
| `real` | 0 | `real.log` |
| `difference --pair=12`, `13`, `23` (`grids4.log`) | 0 | same rows as the unsplit run (`cmp` 0) |
| `table` | 0 | 2281 rows |
| `score` | 0 | pair 12 method 1 function 1: false points in 1 of 76 plants |
| `wrap_prose.py --since origin/main` | 0 | 0 files gained long lines |
| `make_doc_index.py write`, `check` | 0 | check: pass |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `check_csv_makers.py` | 0 | every tracked CSV is named by a script or the registry |
| `hp/dd_parts.py check` | 0 | PASS |
| `solver/proof/check_la_sites.py` (from `solver/proof`) | 0 | 0 left |

## What was known before

- #1098, F292: the nearest singularity of Δ₁'s series is near e = −0.055, type open. #1107 closed as not planned.
- F494 (#1233): Taylor discs on the real axis see only the cut below D = 3.
- F937 (#1236, open): Δ₁ solved at 13 complex D agrees with the cut formula.
- F199 uses "sheets" for the roots of S₃ = 0, a different question.
- I found no earlier work in the issues or `findings.csv` on whether solutions are sheets of one function.

## Departures from the plan

- The first rule, that the second root of an approximant of Δ₁ forecasts Δ₂, failed on the plants. It was withdrawn
  before any real row was read.
- Two rules were added after the first real run: a point must recur with and without noise of 10⁻¹⁴, and the test on
  the degree of the difference. The verdict for 2 and 3 does not use the new test.
- The second method uses rational [m/m] approximants, not differential ones.
- The two methods share the reader, the plants and the scoring, and no fitting or point-finding code.
- One `difference` run took 14.3 minutes, over the 10-minute limit. It was split by pair.
- A 30-second smoke test and the 1-minute accuracy run once ran as a fifth process beside four grid workers.
- The work took longer than the 4 hours I forecast, within the 6-hour cap.

## Not done

- No join on the negative real axis of e is tested.
- The 25-row tables of solution 2 find none of 12 planted points, so no "joined" could have been confirmed from them.

## Wrong or worth knowing in the repository

- Nothing found wrong that was not already recorded.
- The pinned rows at D 73.03 to 73.12 scatter by up to 5×10⁻¹³, beyond their `err`
  (already recorded, `notes/QUADRATIC_FORMULA.md`).
- `third_solution.csv` stores the omitted harmonic's size for 13 of its 23 rows; the other rows read `open`.

## Proposed findings row

> #1326 sheets: no two of the three echoing solutions are shown joined at a complex D. For 1-2 and 1-3 no joint
> branch point where planted ones are found (e=1/(D-2): |e| to 0.02 up to 160 deg, to 0.2 up to 90 deg); 2-3
> undecided. The second root of a quadratic approximant never recovers a planted second sheet. Negative real e
> untested. Numerical evidence.

355 characters. Status: numerical evidence.

## Proposed issue comment

> No two of the three echoing solutions are shown to be joined at a complex D (numerical evidence).
>
> For 1 and 2, and for 1 and 3, there is no joint branch point where planted ones are found: |e| up to 0.02 at angles
> to 160°, up to 0.2 to 90°, up to 0.45 to 60° (e = 1/(D − 2); at 0.3 and 0.45 planted for 1 and 2 only). 2 and 3 are
> undecided. A join on the negative real axis of e, where Δ₁'s nearest singularity lies, is not tested.
>
> Method, planted controls and limits: `notes/SOLUTION_SHEETS.md`.

## Recommended tasks

1. **Follow solution 1 around loops in complex D.**
   - What: with the complex-D solver of #1236, continue Δ₁ from a real D along a closed path through complex D and
     compare the end value with the three stored solutions.
   - Why: it tests a join directly, including places the stored real rows cannot see.
   - Acceptance: a control loop with no branch point inside returns Δ₁ to 10⁻⁸; every other loop ends within 10⁻⁸ of a
     stored solution or is reported as not converged.
   - Depends on: #1236.
2. **Add rows of solutions 2 and 3.**
   - What: more D between 36 and 250, to 10⁻¹³ or better.
   - Why: the present tables cannot see a planted branch point, so nothing found in Δ₁ can be confirmed.
   - Acceptance: a join planted at |e| = 0.02 is found from solution 2's table alone, and an unrelated pair gives none.
   - Depends on: none.
