# Task course (#1326): the course of the field at the center during a rest

## Verdict

The table exists: 587 rows at 423 points of solutions 2 to 11 (D 3.2 to 20), with F and f at 37 shares, F at 40 times,
the straight-line fit, and the least rate `F_least` with its share. `check` passes and each planted fault fails.
*Numerical evidence*, computed.

- artanh(1/F) is the straightest of the five quantities at D 4, 5, 6 and 8, but 1/F^2 wins at D 3.5 and ln(F - 1) at
  D 4.5. At D 6 and 8 the best three are within 7 %.
- No D has one curve for all solutions over shares 0.15 to 0.85. Higher solutions agree from D 8 up.
- The line's slope has no established limit: at D 4 three forms give 1.10 to 1.39.
- Before the next reversal the higher solutions follow nearly one curve of time. After a reversal they do not at D 4.
- 72 of the 386 solved points have no stored state (53 are solution 2 at D 6.16 to 9.5).

Files: `solver/newmath/center_course_table.{py,csv,svg}`, `notes/CENTER_COURSE_DATA.md` (60 lines). The table and the
picture were renamed from `center_course.*`, which another branch owns.

`F_least` is the least |F| between the first and the last peak of |F| in a half period (`center_rate.py`'s definition).
Use rows with `used` 1 and drop weak ones (`off` > 1e-6, `tail` > 1e-7 or `miss` > 1e-7). It is empty where |F| has one
peak (11 used points, solutions 2 and 3 at D 12.3 up).

## Commits (wip/i1326-course, on origin/merge/batch476)

    af6dae1f3 newmath: read the course of the center's field from every kind of state
    279d570bd newmath: compare the center's course across solutions and dimensions
    0a3ad2f96 newmath: tabulate the center's course between reversals at every state
    51a43ce76 newmath: draw the center's course and compare it across solutions
    7c42f270d newmath: read RT states whose names carry a table D
    26dbfbfc3 newmath: leave unsolved and weak states out of the center's course
    a48271ee5 notes: add the data on the course of the field at the center
    14f9b7f8d notes: list the center's course data in the doc index
    cf8f6d045 newmath: rename the center's course table to center_course_table
    791cedfd5 newmath: add the least rate and take more solved flow states
    e40c141de notes: update the data on the center's course

Raw output: choptuik-large-d-raw3, `I1326-rpi5-course/` (ce00bae).

## Commands

Run from the worktree with `/home/nathan/Source/out-checks2/venv/bin/python` and one thread.
`T` is `solver/newmath/center_course_table.py`.

| command | exit | decisive line |
|---|---|---|
| `T table --raw= --raw2= --raw3= --bin=` | 0 | 587 rows, 423 points |
| `T check ... --bin=` | 0 | PASS |
| `T check --mutate=share` | 1 | rest_shape.csv differs by 4.2e-01 |
| `T check --mutate=swap` | 1 | flow against rt 2.1e-01 |
| `T check --mutate=field` | 1 | A against center_size.csv 1.0e-03 |
| `T check --mutate=unsolved` | 1 | 2 flow states not shown to reach 1e-10 |
| `T check --mutate=least` | 1 | F_least against rest_least.csv at 2 times the bar |
| `T limits --mutate=planted` | 1 | planted limit missed by 3.8e-4 |
| `T cover`, `lines`, `rivals`, `one`, `one --window=0.3:0.6`, `limits`, `ends`, `plot` | 0 | logs in the raw folder |
| `T plot --check` | 0 | center_course_table.svg matches the table |
| `wrap_prose.py --since origin/main` | 0 | 0 of 527 files gained long lines |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 5364 links, 0 broken |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left |
| `check_csv_makers.py` | 0 | 1754 tracked CSVs |

## Checks inside `check`

| what | result |
|---|---|
| rest_shape.csv, 16 points | 1.1e-3 in F; 5.8e-4 with one reversal moved by a step of its grid |
| rest_least.csv, 16 points | 0.04 of the bar (1e-3 in F, 0.005 in share) |
| two programs, F at 37 shares, neither weak | largest 9.8e-4 (against rt); 4.2e-6 between flow and log |
| two programs, `F_least`, 154 pairs | largest 8.3e-6 |
| A against center_size.csv, 290 states | 0 |

## Forecasts

`forecast.md`: F1 mostly missed, F2 missed, F3 half, F4 to F8 scored there. The last two table runs (24 min each) had no
written forecast.

## Not done, and deviations

- No state was computed. The 72 missing points stay missing.
- No limit of the slope in the solution's number is established (step 3).
- States are found by file name, so a state stored under another name is missed.
- RT states in W variables are not read.
- Solution 2 at D 18.058: `flow_period track` fails on three midcount flow files. The point is covered by another state.
- `venv-choptuik` has no numpy, so `out-checks2/venv` was used.
- The Python process peaked at 1.5 GB.
- No comment on the issue and no `running` label: the later rule of the task message forbids comments.

## Wrong or surprising in the repository and raw data

1. `center_size.csv` reads flow states of solution 6 at D 5.5, 5.75 and 7.3 whose logged solves end at 9.4e-3, 3.6e-3
   and 1.2e-3.
2. Solution 6 at D 5.2: the flow state file was rewritten after `center_size.csv` was made. A differs by 1.3e-3.
3. `I1326-midcount-dh170/rates/`, solution 2 at D 16: the grids with `n0` 20 differ from the series state by 6.8e-4
   (G1) and 1.0e-3 (G6) in F. G4 (`n0` 26) differs by 1.8e-5 (`grid16.log`). A higher G number there is not a finer
   grid. Growth rates read from the `n0` 20 states may carry this error; that was not checked.
4. The state named for (4, 3.95), `s4_3.95_G2`, has a logged residual of 0.22.

## Relations

- **R289** confirmed at D 4, with slightly different misses: 0.015, 0.013, 0.004, 0.003 for solutions 3 to 6 (the row
  says 0.014, 0.011, 0.004, 0.003). "Worse at D 5 and 6" confirmed.
- **R251** sharpened. New wording for `how_well`: "over shares 0.3 to 0.6 every stored pair of neighbors from solution 4
  up agrees within 0.05 at D 3.35 to 20, except 4 and 5 at D 3.4 (0.051)".
- **R246**: its least rates of solutions 2 to 6 at D 4 reproduce (1.65, 1.52, 1.42, 1.37, 1.32).
- R080, R095, R210, R252: not tested.

New rows (columns without id):

| topic | thing_a | thing_b | relation | kind | status | valid_for | how_well |
|---|---|---|---|---|---|---|---|
| Center | rate of the field before a reversal | time left to it | Higher solutions follow nearly one curve of the time left before a reversal, not of the time passed after it. | law | numerical evidence | D 4, times 0.2 to 2 in ln T, solutions 4 to 6 | neighbors within 0.047 before; solutions 3 to 6 are 0.48 to 0.86 apart after |
| Center | straightest function of the rate | dimension D | None of artanh(1/F), 1/F, ln(F − 1), F² and 1/F² is the straightest against the share at every D. | none | numerical evidence | D 3.5 to 8, shares 0.15 to 0.60 | 1/F² wins at D 3.5, ln(F − 1) at D 4.5, artanh at D 4, 5, 6, 8 |

Source for both: `notes/CENTER_COURSE_DATA.md`.

## Proposed findings row

*Numerical evidence*: artanh(1/F) is straightest at D 4, 5, 6, 8 but not at 3.5 or 4.5; no D has one curve for all
solutions over shares 0.15-0.85; from solution 4 up the stored neighbors agree within 0.05 over 0.3-0.6 except at D 3.4
(0.051); before a reversal higher solutions follow nearly one curve of time.

## Proposed issue comment

The center's course between reversals is now one table: solutions 2 to 11 at 423 points from D 3.2 to 20, with the rate,
the field, the half period and the least rate (`solver/newmath/center_course_table.csv`, `notes/CENTER_COURSE_DATA.md`,
branch wip/i1326-course). Numerical evidence.

| question | answer |
|---|---|
| straight in artanh(1/F)? | best of five at D 4, 5, 6, 8; not at D 3.5 or 4.5 |
| one curve for all solutions? | not at any D over shares 0.15 to 0.85 |
| middle of the rest (0.3 to 0.6) | neighbors from solution 4 up agree within 0.05, except at D 3.4 |
| limit of the slope | not established (1.10 to 1.39 at D 4) |
| near a reversal | one curve of the time before it, not after it (D 4) |
| points without a state | 72 of 386 |
