# REPORT: review of notes/GOOD_LINES.md, and where an ingoing ray would close (#1326)

## Verdict

The statement is true (proved, before the note's proof was read). The note's proof is right apart from one unstated
step at lambda = 1.

Neither solution heads for a closed ingoing ray above D = 3 under any form that passes a test on hidden points
(numerical evidence). This is firm for the first solution (states down to D 3.0088) and weak for the second (states stop
at D 7).

Review note: `notes/GOOD_LINES_REVIEW.md` (150 lines). Second program: `hp/good_lines_col.py`. Ray program:
`hp/ingoing_ray.py`. Table, plot script and figure: `hp/data/ingoing_ray.csv`, `plot_ingoing_ray.py`,
`ingoing_ray.svg`.

Raw records: choptuik-large-d-raw `I1326-macm3-goodlines/` at c8121bea5.

## Results

| solution | D range read | kappa at the lowest D | kappa at D 3, passing forms | least drop seen |
|---|---|---|---|---|
| first | 100 to 3.0088 | 0.721 | 0.715 to 0.735 | 0.738 (D 3.0088) |
| second | 80 to 7 | 0.435 | 0.179 to 0.357 | 0.732 (D 44) |

- The least drop is at the horizon in every state. So a closed ray would appear there first, at
  kappa = 1 - (D-3)<a_h^2-1> = 0.
- A line in 1/(D-2) gives kappa = 0 at D 3.55 to 3.75 for the second solution. It fails the test on the first solution
  (miss 0.835 against a bar of 0.2). The bar was chosen after the numbers were seen.
- The ranges are spreads over fit choices, not error bounds.

## Commits (base 23d3f80cf)

    03b089816 good_lines_col.py: find the closed lines again by collocation and Newton
    47dfb5dca good_lines_col.py: give the planted lines a second harmonic
    369778f5a hp: let good_lines_col.py read states, refine grids and check modes
    313a038de notes: review the good-lines statement and its program
    c5f7d7772 notes: wrap a long line in the good-lines review
    4ef0e25ae ingoing_ray.py: measure how close an ingoing ray comes to closing
    214c5a054 ingoing_ray.py: take Taylor steps to x = 0.8 before the horizon series
    287037bf7 ingoing_ray.py: add lower-M states for the error in M
    a9c50a8d2 ingoing_ray.py: add the second solution at D 7, reuse computed rows
    e201571a1 hp: plot the ingoing-ray measure against D
    4d4c177d2 hp: read c by chained Taylor steps in ingoing_ray
    0676136ad notes: condense the good-lines review
    940b4126f hp/data: add the ingoing-ray table and figure
    f3db36dd8 hp/data: seek ingoing-ray zeros only below the fitted points
    2fe10a246 notes: add where an ingoing ray would close to the good-lines review
    5e5db4812 notes: index the good-lines review

## Commands

Part 1 (`part1.log`; arguments are in the docstring of `good_lines_col.py`):

| command | exit | decisive line |
|---|---|---|
| good_lines.py check: planted, patch, second, first, planted fine grid | 0 | PASS |
| good_lines.py check closed.npz | 1 | FAIL |
| good_lines.py check patch.npz --mutate=straight | 1 | FAIL |
| good_lines_col.py solve: planted, patch, second, first, planted fine grid | 0 | PASS |
| good_lines_col.py solve closed.npz | 1 | FAIL |
| good_lines_col.py solve --mutate=half, sign, coarse | 1 | FAIL |

Part 2 (`part2_checks.log`, `table.log`, `plot*.log`):

| command | exit | decisive line |
|---|---|---|
| ingoing_ray.py planted | 0 | max \|P1 - exact\| 3.5e-14 or less: PASS |
| ingoing_ray.py planted --mutate=k | 1 | off by 8.5e-03 and 2.0e-02: FAIL |
| ingoing_ray.py planted --mutate=sign | 1 | off by 1.0: FAIL |
| ingoing_ray.py table (27 rows) | 0 | every state PASS |
| ingoing_ray.py state D7.5 --mutate=node | 1 | join 9.2e-04: FAIL |
| ingoing_ray.py state D7.5 --mutate=kappa | 1 | kappa against c_x 1.6e-01: FAIL |
| ingoing_ray.py state D7.5 --mutate=slope | 1 | rays against the limit 5.9e-01: FAIL |
| ingoing_ray.py state, second D 6.75 and 6.375 M 48 (`excluded.log`) | 1 | join 1.0e-04 and 2.8e-04: FAIL |
| data/plot_ingoing_ray.py | 0 | PASS |
| data/plot_ingoing_ray.py --mutate=low | 1 | four forms on the wrong side of the bar |
| data/plot_ingoing_ray.py --mutate=line | 1 | 1/(D-2) on the wrong side of the bar |

Lints from the root (`lints.log`):

| command | exit | decisive line |
|---|---|---|
| wrap_prose.py --since origin/main | 0 | 0 of 197 files gained long lines |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 0 broken |
| check_csv_makers.py | 0 | 315 tracked CSVs |
| make_doc_index.py write, check | 0 | check: pass |
| solver/proof/check_la_sites.py | 0 | 0 left |

Rerun (`rerun.sh`, `rerun/compare.log`): 22 rows of the table had been made before I switched the reading of c to
chained Taylor steps. All 22 were run again with the final code and are identical in every column (exit 0 each).

## Not done

- The documented `ingoing_ray.py table <clone>` was not run from a full clone in one go. The committed CSV was put
  together with `--reuse` from runs on states extracted with `git show`. Every row matches a run of the final code.
- No second-solution state at D 40 was read. D 44 and 36 bracket it.
- Second solution D 6.75 and 6.375 fail the join bar and are left out. The bar was not loosened.
- No independent check of hpkernel's series and Taylor steps: `ingoing_ray.py` reads c through them. The planted check
  covers the ray integration, not the reading of states.
- Goodman, Comment. Math. Helv. 50 (1975) 383, was not read.
- `good_lines.py` and GOOD_LINES.md are unchanged. Diffs are in section 7 of the review.

## Wrong or incomplete in the notes and programs

1. `good_lines.py` `fine` does not halve mode M/2. The refined c misses its data by 5.0e-06. No result changes.
2. `good_lines.py` samples starts only inside the state's nodes (x0 0.047 to 0.56 at D 7.5). A PASS says nothing near
   the center or the horizon.
3. GOOD_LINES.md's row "second solution, D 7.5, M 96" names no state file, and none was found. The M 64 state gives
   0.0568 and 0.2182 against 0.0567 and 0.2183.
4. The note's proof leaves one step unstated at lambda = 1.
5. `make_doc_index.py` takes the `hp/data/` row of SOFTWARE.md from the one script's docstring there, so the row
   describes only the new plot.

## Proposed findings row (numerical evidence; lines statement proved)

No state read has a closed ingoing ray (numerical evidence). kappa = 1-(D-3)<a_h^2-1> closes it at 0. First solution:
0.721 at D 3.0088, 0.715-0.735 at D 3. Second: states stop at D 7 (0.435); forms passing a hidden-point test give
0.18-0.36 at D 3. GOOD_LINES.md's statement is proved.

## Proposed issue comment

Reviewed notes/GOOD_LINES.md: the statement holds (proved independently), and the lines are smooth coordinates. No
state read has a closed ingoing ray. The first solution stays away from one down to D = 3 by extrapolation. The second
is weakly decided, since its states stop at D 7. Details in notes/GOOD_LINES_REVIEW.md.
