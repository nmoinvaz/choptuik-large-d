# The D where each out-of-round shape starts to grow (#1335)

## Verdict (numerical evidence)

A second program (regular solutions from the center and the past light cone, matched) gives:

| l | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| D_l | 3.9729 | 3.6734 | 3.6037 | 3.5727 | 3.5550 | 3.5352 | 3.5241 |

At l = 2, 3, 4, 6, 8 these round to the first program's 3.973, 3.673, 3.604, 3.555, 3.535. None moves by 1e-4 with the
rule of interpolation, the background harmonics or the mode harmonics. The second center form moves them by at most
5.1e-6 (not run at l = 10).

The list is still falling at l = 10. The light ray's end 3.4627 as its limit is allowed by the points, not shown.

l = 3 and 4 are filled to D = 6. At D = 6 the slowest rates found are -1.359+0.724i (l = 3) and -2.196+0.587i (l = 4).
For l = 4 above D = 4 only the second program has values that hold, and a slower root is not excluded.

Nothing is reviewed. The note is `notes/OUT_OF_ROUND_EDGES.md`.

## Commits

Branch `wip/i1335-edges`, on `wip/i1335-oldpuzzle`, tip a12579770 before this file.

| commit | title |
|---|---|
| 94a04f605 | solve low-D shape rates with a step that follows c - x |
| f694b047a | solve the shape rates by a secant step and store less |
| 98eb0a58c | replace the scalar secant of the shape rates by a matrix one |
| d03594b2e | find where each shape starts to grow from the solved rates |
| 0b954de1d | tabulate the l = 2 rates and the settings of the shape solve |
| 31942900a | unfold the starting frequencies from their value at D 3.5 |
| 6a0ea3a7b | walk the holes in D with the second program |
| 2788be63e | predict the hole walks on unfolded frequencies |
| 0c50f8bba | solve the shapes with cone_match's own center form |
| 18d48f119 | tabulate where the center side divides by zero |
| 0751c8848 | tabulate D_l for l = 2 to 8 and compare both programs |
| 05fc7e512 | add D_10 and follow each shape's second mode |
| 7483e5098 | solve l = 3 and 4 up to D 6 and fix the second-mode walk |
| 74be24dd9 | record the second mode of l = 8 and 10 dying below D_l |
| c38d26baa | find a slower l = 4 root than the walked one above D 4.5 |
| b73cbc739 | index the out-of-round edges note |
| a12579770 | fill the l = 3 and 4 rates up to D 6 and state the result |

`cone_match.py` and `cone_match_bg.py` are unchanged, so their own checks were not rerun. `SOFTWARE.md` and
`notes/README.md` changed only through `make_doc_index.py write`. README.md and the papers are untouched.

## Commands

Python is venv-i1274, one BLAS thread, lowest priority, from the worktree.

| command | exit | decisive line |
|---|---|---|
| `round_edges.py edges` | 0 | the table above (`round_edges_summary.csv`); split 0 at every l |
| `plot_round_edges.py --check` | 0 | `round_edges.svg is current`, `round_edges_list.csv is current` |
| `round_edges.py check` | 0 | all controls pass |
| `check --mutate=coupling` | 1 | FAIL: not the first program's rate (-0.929+1.636i) |
| `check --mutate=cone` | 1 | FAIL: three starts give two roots |
| `check --mutate=start` | 1 | FAIL: all three, largest unused residual 1.0 |
| `check --mutate=form` | 1 | FAIL: unused residual 0.29 against 1e-2 |
| `make_doc_index.py check` | 0 | `check: pass` |
| `wrap_prose.py --since origin/main` | 0 | 0 of 404 files gained long prose lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 3389 links, 0 broken |
| `check_csv_makers.py` | 0 | 1088 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |

The check and its mutations ran at 22:09 to 22:32 UTC. Later commits added solve sets and changed the resume key, not
the check's path.

## Targets

| asked | result |
|---|---|
| l = 2: two rules and M 48, 64 within 1e-4 in D | met: 1.5e-5 and 3.4e-7; harmonics 16, 20, 24 |
| l = 3, 4, 6, 8: D_l to 1e-3 or better | met: the spread under the choices is below 1e-4 |
| each rate from three starts 0.03 away | met for D_l; see below for l = 4 in the holes |
| l = 5, 10 written down first | 3.573+-0.002 and 3.524+-0.004; got 3.57268 and 3.52414 |
| holes by both programs | l = 3 yes; l = 4 only by the second above D = 4 |

The +- on the forecasts are guesses, not error bars. The spreads in D_l are differences between choices, not error
bars.

## Not done

- The first program meets its constraint bar of 1e-3 at no l = 4 hole above D = 4, and at l = 3 only at D <= 4.5
  and D = 5. It misses at D = 4.75 and from 5.25 up (up to 5.7e-3).
- No search of the plane. That a root is the slowest to decay rests on the first program up to D = 4.
- At l = 4, D = 5, two of three starts give -1.840+1.751i, which fails the residual bar (1.2e-2). The tabulated
  -1.837+1.733i passes (1e-4).
- D_l was not taken from the first program at l = 5 and 10. One rate at each was compared (differences 9e-6 and 6.4e-5).
- The second center form was not run at l = 10. Its holes table has l = 3 only.
- l = 7, 9 and l > 10 were not solved.

## Things that do not agree, or are wrong somewhere

- `cone_match.py`'s fixed step of 4e-3 is too coarse below D 4: at l = 4, D = 3.55 and 20 harmonics the rate is off by
  1.7e-4, and at 24 harmonics the equations it does not impose are off by 0.15. D >= 3.85 was not rechecked.
- At l = 1, where lambda = 1 is exact, the graded step scatters by 1e-2 (1.00077+0.0046i, 0.99815-0.0040i,
  0.99228+0.0007i) and the fixed step gives 1.000002. Cause not found. A reviewer should look here first.
- The comparison rate for l = 4 at D = 6 was -2.179. I found it in no note or table. The second program's root there
  is -2.196+0.587i, and the first program's logs have an unconverged -2.172+-0.606i.
- A walk in D can leave the slowest root: at l = 4 it did so at D = 4.75. Its rows stay in `round_edges_holes.csv`
  and `round_edges_holesj.csv` and are not the values to quote from D = 4.75 up. Those are in `round_edges_other.csv`,
  starts `near-1.68`, `seed1.64`, `seed1.609`, `seed1.3`, `seed0.7` and `off0`.

## My own errors on the way

- The first walk of the second mode held D 3.50 twice and started D 3.51 from twice the root. Its table is void. Commit
  05fc7e512's message predates the fix.
- Following the D = 6 root of l = 4 down in steps of 0.25 landed on far roots. Those rows are the `follow` rows of
  `round_edges_other.csv` and mean nothing.
- `--resume` ignored the start label for that set and began it again. I stopped that run and removed the duplicate rows.
- A first run of the check logged every exit code as 0 (the script read `date`'s status). Rerun.
- The first full set of tables used a center form that leaves the unused equations off by up to 0.49. They are kept as
  the `_k` tables, a cross-check only.

## Raw output

choptuik-large-d-raw2, folder `I1335-edges-win2/`, commit d08652b.

## Proposed findings row

Numerical evidence: a second program puts the D below which l lobes grow on solution 1 at 3.9729, 3.6734, 3.6037,
3.5727, 3.5550, 3.5352, 3.5241 (l = 2, 3, 4, 5, 6, 8, 10); at l = 2, 3, 4, 6, 8 it matches the first program's four
digits. The list still falls at l = 10; the light ray's end 3.4627 as its limit is allowed, not shown (#1335).

## Proposed issue comment

A second program (center and past light cone matched) puts the dimension where each shape starts to grow at:

| l | 2 | 3 | 4 | 5 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|---|
| D_l | 3.9729 | 3.6734 | 3.6037 | 3.5727 | 3.5550 | 3.5352 | 3.5241 |

| scenario | expected |
|---|---|
| l = 2, 3, 4, 6, 8 | matches the time-stepping program to its four digits |
| l = 5, 10 | within 0.0004 of values written down before solving |
| l = 3, D 4 to 6 | both programs, within 3e-3 |
| l = 4, D 4.25 to 6 | second program only; slowest root found, no search of the plane |
| l to infinity | still falling at l = 10; limit 3.4627 allowed, not shown |

Numerical evidence, not reviewed. Branch `wip/i1335-edges`, note `notes/OUT_OF_ROUND_EDGES.md`.
