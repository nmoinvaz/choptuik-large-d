# Solution 5 below D 6.25 (#1326)

## Verdict

Solution 5 has shooting-form values at eleven points from D 7.5 to D 6, and at D 6 its echo is 10.465991947 (128 points,
error by the rows 1.8x10^-9; second setting 2.2x10^-9 below). D 5.75, 5.5, 5.25, 5 and 4 are not solved.
*Numerical evidence.*

## Commits (branch wip/i1326-low5)

    222d14a25 rt: start the note on solution 5 below D 6.25
    4adf29cb8 rt: solve five log-grid states of solution 5 in the shooting form
    b9de0d6ef rt: add the log-grid map and the shooting point controls
    a5916e345 rt: note that a shooting solve can keep a wrong period
    c9664a339 rt: note which noise level and how many points determine the period
    c8dc4708e rt: confirm solution 5 from D 7 to 6.25 on a second setting
    b81a2226d rt: solve solution 5 at D 6.125, 6.35, 6.7 and 7.5 on 96 points
    98fa49475 rt: give the second settings of solution 5 to D 6.125
    9aa4e38cc rt: add the second setting of solution 5 at D 7.5
    049d18994 rt: say why solution 5 needs 128 points from D 6
    dc9b5bb92 rt: wrap a long line in the note on solution 5
    a46f7b850 rt: record the kick test of solution 5's shooting solve
    a1c326146 rt: refuse the D 6.9 point of solution 5
    0eabcf4cb rt: say what bar solution 5's points meet
    4d95de532 rt: refuse the D 6.5 point of solution 5 and solve it again
    7c184b14c rt: give D 6.5's new second setting for solution 5
    9cda40c84 rt: give the command that writes solution 5's shooting points
    6e9e5c468 rt: give the second solve of solution 5 at D 6.9
    f01bb6325 rt: give solution 5 at D 6 on 128 points and the controls
    29351bd9e rt: write solution 5's shooting points down to D 6.125
    65c479b9d rt: give solution 5 at D 6 and the verdict of its walk
    79e856c6c rt: confirm solution 5 at D 6 on a second setting

## Commands, exit codes, decisive lines

Table, from the worktree root:

    python3 solver/rt/rt_low.py table /Users/nathan/Source/out-low5/walk --series=hp/data/points_log_s5.csv \
        --write=hp/data/points_rt_fifth.csv
    exit 0: 11 points count, 0 fail

The same with `--low=6.1` and `--mutate=`:

| mutate | exit | last line |
|---|---|---|
| none | 0 | 10 points count, 0 fail |
| jump | 1 | 0 points count, 10 fail |
| check, end, constraint, second, nodes, orders | 1 | 9 points count, 1 fail |
| own | 1 | IndexError (a crash, not a check: there are no 192-point values) |

State control, from out-low5 (python is venv-1336dd's):

| command | exit | line |
|---|---|---|
| rt_control.py state walk/M96/6.25.rts --exe=./rtl10 | 0 | counts, constraint 1.4e-10 |
| rt_control.py state controls/6.25_scaled.rts --exe=./rtl10 | 1 | FAIL, constraint 4.7e-02 |
| the same with --mutate=nobar | 0 | counts, constraint 4.7e-02 |

Solve control, `rt_control.py scaled walk/M96/6.25.rts OUT --exe=./rtl10 --ref=9.818630875217`:

| options | exit | outcome |
|---|---|---|
| defaults (scale 1.05) | 1 | FAIL, no SOLVED |
| --scale=1.0 --noise=1e-24 --tol=3e-5 | 1 | FAIL: diverges even from the converged state |
| --scale=1.0 --noise=1e-12,1e-19 --tol=3e-5 | 0 | counts, 7.0e-11 from the state |
| the same with --mutate=ref | 1 | FAIL, 1.0e-05 from the moved reference |
| --noise=1e-12,1e-19 --tol=3e-5 (scale 1.05) | 1 | FAIL, no SOLVED |

So the default-ladder refusal shows nothing alone. The pair with the 10^-19 ladder is the control.

D 6 (rtshoot newton on 128 points, J in double-double; the logs are in two128/ and walk/nodes128/):

| run | exit | decisive line |
|---|---|---|
| run 1, 10^-12 to 10^-19 | 0 | SOLVED 10.465992043867, rows 9.9e-7 |
| run 2 with a 10^-24 stage | 1 | diverged |
| run 2 to 10^-22, goals 3x10^-5 | 0 | SOLVED 10.465992103347, rows 9.7e-7 (not used) |
| run 2 to 10^-22, goals 5x10^-6 | 0 | SOLVED 10.465991947073, rows 1.8e-9 (the point) |
| second setting with a 10^-24 stage | 1 | diverged |
| second setting at 10^-22 | 0 | SOLVED 10.465991944833, rows 8.9e-7 |
| the same again, from its own state | 0 | SOLVED 10.465991944845, rows 2.8e-9 |

Round trip: D 7, 6.6 and 6.25 came back within 7.1x10^-9 of the stored echo (note, section 1).

Before the report, from the worktree root (check_la_sites.py in solver/proof): wrap_prose.py --since origin/main,
proof_status_lint.py, check_links.py, make_doc_index.py write and check, check_la_sites.py, check_csv_makers.py each exit 0.

## What is not done

- D 5.75, 5.5, 5.25, 5 and 4: no value. D 5 and D 6 were asked as points; only D 6 is one.
- No point on 192 harmonics. No point below 6 on any number.
- The D 5 echo forecast (13.80 and 13.82) is not scored.
- D 6 has no value on a second number of harmonics. Its second setting starts from the point's state, as at the other points.
  D 6.5's second setting has an error by the rows of 8.3x10^-7, over the bar.
- D 6.9 has no value (refused: the equations without the constraint leave Delta to 9.3x10^-7).

## Things that are wrong or weak

- The bar (error by the rows below 3x10^-7) passed two wrong points, D 6.9 and 6.5, off by 2.2x10^-6 and 9.2x10^-7. It does
  not bound the error of Delta. A second setting that starts from the first solve's state does not catch it either.
- `rt_low.py table` counts a second setting whose own error by the rows is above the bar.
- `rt_low.py table --mutate=own` crashes with an IndexError when there is no 192-point value.
- The `seconds` column of points_rt_fifth.csv is 0 for most rows: their records carry no time.
- The threads of rtshoot were set by RAYON_NUM_THREADS (2 to 5 in one process), not one thread per process.
- The budget of 5 threads was passed: 2026-12-30 about 18:03 to 18:12, 18:44 to 19:33 and 20:46 to 20:47 (8 threads),
  about 23:40 (6, 10 s), 23:57 (7, 20 s); 2026-12-31 for seconds at a time when a one-thread Python check ran beside 5
  solver threads.
- The largest single solve peaked at 5.0 GB. I did not record the total over concurrent solves against the 11 GB.
- Three forecast headers were first written with a guessed time and then corrected from date -u.
- SOFTWARE.md and notes/README.md changed by `make_doc_index.py write`.

## Raw output

choptuik-large-d-raw2, folder I1326-low5-mm5.

## Proposed findings row

*Numerical evidence.* Solution 5 in the shooting form: eleven points from D 7.5 to 6, echo 10.465991947 at D 6 (128
points); D 5.75 to 4 not reached. A bar on the error by the equations' rows passed two points wrong by 9x10^-7 and
2x10^-6, so it does not bound the error of Delta.

## Proposed issue comment

Solution 5 is carried from D 6.25 to D 6 in the shooting form, where its echo is 10.465991947. The points from D 7.5 to
6 are in `hp/data/points_rt_fifth.csv`, and `notes/FIFTH_SOLUTION_RT.md` says how they were made. D 5 and D 4 are not
reached: a point on 128 harmonics takes hours and has to be solved in turn from small steps. Two earlier values that met
the acceptance bar were wrong and were solved again or dropped. *Numerical evidence.*
