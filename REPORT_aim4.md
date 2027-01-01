# aim4: strength tuned and end point refitted at D = 4 (#1331)

## Verdict

Numerical evidence. A collapse started next to solution 2 at D = 4 goes over to solution 1 once its strength is tuned
and the scale is refit at every central zero: 6 or 7 half periods, gap ratio 0.1781 to 0.1789, the two ends separating
by 99.85 to 101.23 per half period (solution 1: 0.1786, 100.15). The forecast said 8 to 10 half periods: it missed.

"Both signs" rests on three starts with eps < 0, each on two grids (J 160 and 240), and two starts with eps > 0 (mode 2,
1e-3 on J 240; mode 2, 1e-5 on J 320), each on one grid and on a wider domain. The eps > 0 start of mode 3 is not
resolved. The pure start, solution 2 x (1+p), does not pass on either grid.

The cap of 8 hours (18:23 UTC) was passed: the J 320 run ended at 18:49 and the report followed.

## Branch

`wip/i1331-aim4`, rebased on origin/main a6ed449bc. Raw: choptuik-large-d-raw2, `I1331-aim4-win2`, at 18e0f97.

    8a09f09f4 notes: forecast the border runs tuned from solution 2 at D 4
    224b6cf77 matter: cut the D 4 border runs by the scale at the center
    cc2bcfa71 matter: start the D 4 runs on the reference grid and add their check
    4fca50679 matter: keep the close zeros of solution 2 at D 4
    33e312d9a matter: check a D 4 border run with family_referee.py's evolution
    15db32d02 matter: ask the D 4 check for 8 shared zeros
    9b2fd3452 matter: finish the D 4 runs with the end point held
    e3b29e981 matter: save the bracket of a border while it is bisected
    bb0986c26 notes: draft how the D 4 borders are tuned and controlled
    03a9e29cf matter: let --cut widen every cut of a D 4 run
    55b530e0d matter: judge both signs of the D 4 starts and plot them
    84078f888 notes: both signs reach solution 1 once the D 4 domain is wide enough
    efc5c3de0 matter: add the tables and plot of the D 4 tuned borders
    ee1d6737f notes: add the D 4 known case and index the note
    934139e3a matter: add the J = 240 start with no mode at D = 4
    e1c24f56a matter: add the J = 320 run of the D 4 start that was disturbed

## Commands

From `solver/matter/`.

| command | exit | decisive line |
| :-- | :-- | :-- |
| `aim_tune_d4.py check` | 1 | `3 bars missed`, all on p_m2_J240 |
| `check --mutate=swap` | 1 | `29 bars missed` |
| `check --mutate=aim` | 1 | `8 bars missed` |
| `check --mutate=horizon` | 1 | `2 bars missed` |
| `check --mutate=rate` | 1 | `16 bars missed` |
| `check --mutate=known` | 1 | `5 bars missed` |
| `plot_aim_tune_d4.py --check` | 0 | `PASS: 219 points, the stored picture is the same` |
| `plot_aim_tune_d4.py --mutate=drop` | 1 | `FAIL: 215 points, the stored picture is another one` |
| `aim_tune_d4_referee.py RAW/runs/n_m2e3_J160/lo.npz --from=1 --to=10` | 0 | `10 steps, 0 past the bars`; same CSV as committed |
| the same with `--mutate=source` | 1 | `10 steps, 10 past the bars` |
| `aim_tune_d4.py table` from the raw folder | 0 | the five CSVs are byte for byte the committed ones |

Every mutation fires for its own reason. `swap`, `rate` and `known` judge the same runs as the unmutated check, so their
counts hold its 3 fails: 26, 13 and 2 are new. `aim` and `horizon` judge only the control runs, so all of theirs are
new.

Lints from the root: `wrap_prose.py --since origin/main` 0, `proof_status_lint.py` 0, `check_links.py` 0,
`make_doc_index.py check` 0, `check_la_sites.py` 0, `check_csv_makers.py` 0.

## Not done

- the pure start on J 240 has extra zeros, as the eps +1e-5 start on J 240 had. J 320 removed them for that
  start; the pure one was not run on J 320.
- mode 3, eps +1e-4 not resolved: its split stays between two late runs.
- solution 3 not solved. The runs tried had the narrow domain, so they are no test of it.
- no second program tuned a border; the second program checks the field equations along one run.

## Wrong or out of date in the notes

- findings F1411 says a collapse started near solution 2 at D = 4 does not visit solution 1. That holds for its method
  (end point held or aimed from outside), not in general. F1430's window result is of the same kind.
- relations R173 says D = 4 is open.
- My first message of this task to t5 that eps > 0 has no echoing border was wrong: the domain was too small.
- One command of mine held `rm -f /dev/null`. It was refused by the system and changed nothing.

## Relations

- R173 (open) is answered at D 4. New wording: "At D = 4 and 12 it goes over to solution 1 when its strength is tuned
  and the end point of the frame is refitted inside the run, on a domain that reaches past that end point. With the end
  point held wrong (0.1 % at D 4, 2 % at D 12) no stretch of solution 1 shows."
- R171: add to valid_for "data near solution 2 at D 4 and 12".
- R174 and R216 unchanged: they are about a fixed end point, which this result confirms as the control.
- No new row.

## Proposed findings row

    At D = 4 a collapse started next to solution 2, tuned in strength with the end point refitted at every central zero, goes over to solution 1 for 6 or 7 half periods, for either sign of the added mode (gap ratio 0.178 to 0.179; ends separate by 100 to 101 per half period, expected 100.15). The domain must reach past the run's end point. With no mode added it fails. One program. Numerical evidence.

## Proposed issue comment

At D = 4 a collapse started next to solution 2 goes over to solution 1 once the strength is tuned and the scale is
refit at every central zero (numerical evidence, notes/AIM_TUNE_D4.md on wip/i1331-aim4). It stays 6 or 7 half periods
with gap ratio 0.1781 to 0.1789, and the two ends of the border separate by 99.85 to 101.23 per half period against
100.15 for solution 1's growing mode. With the end time held 0.1 % off nothing of solution 1 shows. Starts with the
other sign of the mode need a domain that reaches past the run's end point; two of them pass and one is not resolved.
With no mode added the run does not pass the bar.
