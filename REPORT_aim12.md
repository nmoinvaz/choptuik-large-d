# REPORT: strength and aim tuned together, starting near solution 2 at D = 12 (#1331)

## Verdict

**Yes: a collapse started next to solution 2 goes over to solution 1 once the strength is tuned and the end point is
refitted inside the run** (numerical evidence, D = 12). It does so for all four starts, for a start on solution 2 and for
one 10⁻⁴ from it. Only the strength p is tuned: the domain is cut to the run's own length at every central zero.

| on J >= 80 | measured | solution 1 |
| :-- | :-- | :-- |
| half echoes on solution 1 | 11 to 15 | |
| gap ratio of successive zeros | 0.3027 | 0.3028 |
| largest 2m/r in a half echo | 0.0545 | 0.0545 |
| profile difference, J = 80 and 100 | 4.5×10⁻⁴, 4.0×10⁻⁵ | 0 |
| the two ends of a border separate by, per half echo | 13.32 to 13.36 | 13.31 |
| half echoes near solution 2 before that | 0 to 2 | |

The ranges are spreads over starts and grids, not error bars.

- With the end time held 2 % early, the same data and tuning show no half echo of solution 1.
- The approach to solution 1 runs at 0.32 to 0.38 per half echo. I forecast 0.48: wrong.
- The known case works: a start on solution 1 needs p* = −3.8×10⁻⁶ (answer 0), holds it for 17 half echoes, and its ends
  separate by 13.32.

Note: `notes/AIM_TUNE.md`. Graph: `solver/matter/data/aim_tune.svg`.

## Commits (branch wip/i1331-aim12, oldest first)

    0299e954b notes: forecast the border run tuned from solution 2 at D 12
    5772f6666 matter: tune strength with the frame refitted at every central zero
    f3aa8a4ae matter: hold the field in double-double and tabulate the border runs
    db7d78e27 matter: continue the start data past the light cone and split on quiet dispersal
    7191d91fb matter: check the border runs and hold the end time without the pulse rule
    4791ca6e4 matter: table and graph the tuned borders next to solution 2
    44b37dc56 matter: tabulate the borders on the finer grid and the closer starts
    392eb7054 matter: draw all four starts in the tuned-border graph
    8a1677a9b matter: print each tuned border's approach to solution 1
    1f3f5f6f3 matter: follow the held-end control to late times
    f14200a32 notes: record the tuned borders next to solution 2 at D 12
    244e47f87 matter: add the J 100 border and fit the growth on solution 1 only
    d82bb5e97 matter: hold the growth bar to 1% on J of 80 and more
    be3d11715 notes: add the closer starts and the growth bar to AIM_TUNE
    3e60fad8d notes: say where the search of each border starts
    9066be242 notes: name the upper ends and what no second program checked
    e1d630a88 notes: separate black holes from late runs at the upper ends
    f287af5d6 matter: print the grid comparisons of the tuned borders
    0eaaf1d23 matter: count central time from the last zero in aim_tune.py
    ebbfff817 notes: redo the tuned borders with the clock fixed, add the known case
    e91e29890 notes: point AIM_TUNE at the rerun raw data

Raw: choptuik-large-d-raw2, folder `I1331-aim12-win2`, commit c432ff6. `runs2/` is the data; `runs/` is void.

New files: `solver/matter/aim_tune.py`, `solver/matter/plot_aim_tune.py`, `solver/matter/data/aim_tune*`,
`notes/AIM_TUNE.md`. Also changed: one index row in `notes/README.md` and one generated row in `SOFTWARE.md`.

## Commands

Python `D:/choptuik-lowd28/venv/Scripts/python.exe`, from the worktree root.

| command | exit | decisive line |
| :-- | --: | :-- |
| `solver/matter/aim_tune.py check` | 0 | solution 1 held for 3 half echoes by both ends in 15 runs; ok |
| `... check --mutate=swap` | 1 | solution 1 held in 0 runs |
| `... check --mutate=aim` | 1 | 4 missed: no bracket between quiet dispersal and a black hole or a pulse; held in 0 runs |
| `... check --mutate=horizon` | 1 | 4 missed: no border (a run ended in nan) |
| `... check --mutate=rate` | 1 | 8 missed: every J >= 80 growth off by about −5 % |
| `... check --mutate=known` | 1 | the strength of a start on solution 1 is 9.62e-05 (bar 3e-5) |
| `solver/matter/plot_aim_tune.py --check` | 0 | PASS: 222 points |
| `... --check --mutate=drop` | 1 | FAIL: the stored picture is another one |
| `aim_tune.py table` on the raw folder, then `cmp` | 0 | all five CSV files the same byte for byte |
| `wrap_prose.py --since origin/main` | 0 | 0 of 457 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4702 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 1457 tracked CSVs |

The run commands are in the raw folder's README. The logs of the check and its mutations are beside it.

## What went wrong on the way

- Float64 runs hold only 5 to 7 shared half echoes. The field had to be double-double.
- `--dd` was silently ignored after one rewrite of the option parser. Those runs are marked void, and unknown options now
  stop the script.
- Data continued past the light cone by a polynomial or a damped tail made black holes of their own. A rational (AAA)
  continuation does not.
- Mode 1 borders first converged on pulses, not on the onset of collapse. The search now goes up from quiet dispersal.
- The held-end control first stopped at T − u = 10⁻³, before it showed anything.
- **The growth bar was changed after seeing data.** It was 5 % on every grid. One J = 60 run read 5.07 % high, and its
  J = 80 run read 0.45 %. The bar is now 1 % on J >= 80, and J = 60 is printed without a bar.
- Central time was float64 from the start of a run, so a short half echo kept about 6 digits. One known-case pair read
  13.02 instead of 13.31. Counting from the last zero removed it (13.33), and every border was rerun. p* did not move.
- The table's largest 2m/r was a sampled maximum. It is now the maximum over every step.
- The known case through the new code ran after the solution 2 results, not before them.

## Not done

- No mass scaling above the border. Outgoing null coordinates stop at a horizon.
- Upper ends of the 12 main borders: 7 are collapses, and only 1 of those passes 2m/r = 0.8. The other 6 break down from
  0.59 to 0.76. 4 are "late" and counted as collapse, which is not shown. 1 is a pulse that disperses.
- The known case's start 10⁻⁴ from solution 1 needs J >= 100 for p*: −1.30×10⁻³, −1.59×10⁻⁴, −2.48×10⁻⁴, −2.53×10⁻⁴ on
  J = 60, 80, 100, 120. The J = 100 and 120 values are float64 borders.
- Only D = 12, and only two of solution 2's growing modes. The third is not resolved by the linearized map.
- The approach rate is not compared with a decaying mode of solution 1.
- The task's iteration "estimate the end from the run, move the frame, repeat" was not run as a loop over whole runs. The
  frame is refitted inside each run instead.
- No second program: the grid and operators are one_strength.py's.
- The two new references (Nakatsukasa, Sète, Trefethen 2018; Squire and Trapp 1998) were checked against publisher
  records by search. They are not added to notes/REF_CHECK.md.

## Things seen elsewhere

- The task names two output folders, `out-aim12` and, in its last line, `out-flowcheck`. I used `out-aim12`.
- The cone file of the stored solution 1 run is not in raw folder `I1331-cutpick-dh370`. I rebuilt it.
- notes/WHICH_SOLUTION.md's "Refuted" holds for its own program, whose edge is aimed at a fixed point. It could point to
  notes/AIM_TUNE.md.
- `make_doc_index.py write` leaves CRLF on Windows. I converted the files back.
- I fetched some blobs into the shared raw2 clone (objects only, no checkout or pull).
- No script needs an 80-bit long double.

## Relations rows

**R173, answered at D = 12.** Status: numerical evidence.

- relation: "Does it go over to solution 1 at the threshold? At D 12 yes, when the end point is refitted from the run and
  only the strength is tuned. With a fixed end point it does not."
- valid_for: "D 12, two growing modes of solution 2, starts down to 10⁻⁴ and on solution 2; D 4 open with this method"
- how_well: "J 80 and 100: 11 to 15 half echoes on solution 1, gap ratio 0.3027 (0.3028), 2m/r 0.0545, profile 4×10⁻⁵ on
  J 100, ends separate by 13.32 to 13.36 (13.31)"

**R171, extended.** valid_for gains "data next to solution 2 at D 12, with the end point refitted".

**R220, sharpened.** Add: "With the end point refitted inside the run, the strength is the only number to tune."

**R216, in tension.** Near solution 2 at D 12 my held-end control (J = 60, end time 2 % early, followed to
T − u = 10⁻⁶ T) showed no solution 1, but its center kept oscillating with pulses of 2m/r above 0.6. It did not settle on
the homogeneous collapse. The program differs from R216's, so I do not call it refuted.

**R174, R233:** not tested.

**New row** (no id):

    Near-critical collapse,"frame refitted to the run's own end point at every central zero",aim as a second tuned number,"Cutting a domain of dependence changes nothing inside it, so the refit needs no tuning and leaves the strength as the one number.",condition,numerical evidence,"massless scalar, outgoing null cones, D 12","known case on solution 1: p* = -3.8e-6 for 0",,,notes/AIM_TUNE.md,

## Proposed findings row

Numerical evidence, D 12: a collapse started next to solution 2, tuned in strength with the end point refitted at every
central zero, holds solution 1 for 11 to 15 half echoes (J 80, 100): gap ratio 0.3027, 2m/r 0.0545, ends separating by
13.32 to 13.36 per half echo (13.31). It stays near solution 2 for 0 to 2.

## Proposed issue comment

Tuning the strength alone takes a collapse from next to solution 2 to solution 1 at D = 12, if the end point is refitted
inside the run (numerical evidence). The earlier runs that held or aimed the end point did not show this.

| Scenario | Expected behavior |
| :-- | :-- |
| start next to solution 2, end point refitted, strength tuned | 0 to 2 half echoes near solution 2, then 11 to 15 on solution 1 |
| start on solution 1 | stays on it; p* = 0 to 4×10⁻⁶ |
| end time held 2 % early | no half echo of solution 1 |

Details: `notes/AIM_TUNE.md` on `wip/i1331-aim12`.
