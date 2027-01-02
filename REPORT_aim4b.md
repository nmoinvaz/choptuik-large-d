# aim4b: the two D 4 starts that were left (#1331)

## Verdict

Seven of seven pass the note's bars. The start with no mode added holds solution 1 for 4 half periods (zeros 7 to 10) on
J 320: gap ratio 0.1796, ends apart by 100.21 per half period, 10 shared zeros at a width of 6.8e-32 in p. Mode 3 with
eps = +1e-4 passes on J 320 with cuts four times as wide, by 3 half periods, the least the bar allows. Its stored split was
false.

Each of the two passes on one grid. The pure start's J 160 and J 240 runs were on the narrow domain, so grid and domain
changed together.

The paper's check counts a start only with six zeros in a row on solution 1. By that bar the number is still five: the two
new ones hold 3 and 4.

## Commits (branch wip/i1331-aim4b, rebased on origin/main 1dbff5250)

| commit | title |
| :-- | :-- |
| 3a71173b0 | notes: forecast the two D 4 starts left without a border |
| 30bc3524e | matter: skip replaced runs in the D 4 check by a column of the table |
| fe2872576 | matter: add a split command telling a D 4 border from a false one |
| 574d30806 | notes: forecast the D 4 mode 3 border on cuts four times as wide |
| 90a3ee77c | notes: say how a false split at D 4 shows itself |
| 996a0562d | matter: add the D 4 border of mode 3 with +eps, six of seven pass |
| 0732ea62c | notes: leave one line open on the D 4 start with no mode added |
| ce5562bf7 | matter: pass the D 4 start with no mode added on J 320, seven of seven |

Raw: choptuik-large-d-raw2, folder `I1331-aim4-win2`, commit 6da4419.

## Commands

| command | exit | decisive line |
| :-- | --: | :-- |
| `aim_tune_d4.py check` | 0 | 0 bars missed |
| `check --mutate=swap` | 1 | 30 bars missed |
| `check --mutate=aim` | 1 | 8 bars missed |
| `check --mutate=horizon` | 1 | 2 bars missed |
| `check --mutate=rate` | 1 | 15 bars missed |
| `check --mutate=known` | 1 | 2 bars missed |
| `check --mutate=replaced` | 1 | 3 bars missed |
| `aim_tune_d4.py table` on the raw folder's `runs/` | 0 | all five CSVs byte for byte the committed ones |
| `plot_aim_tune_d4.py --check` | 0 | PASS: 260 points |
| the note's `split` at `--cut=1.1` (mode 3) | 1 | no border: the two sides do not end apart |
| the note's `split` at `--cut=2.2` | 0 | a border: one side disperses, the other forms a horizon |
| the same with `--mutate=same` | 1 | no border |
| `msect.py compare`, J 160 float64 (20 runs) and J 80 double-double (10 runs) | 0 | bit-identical |
| `msect.py compare` on a run with `--mutate=swap` | 1 | differ in: lo, hi, steps, bracket, ... |
| `wrap_prose.py --since origin/main` | 0 | 0 of 509 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 0 broken |
| `make_doc_index.py write`, then `check` | 0 | check: pass; no file changed |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 1691 tracked CSVs |
| `paper/family/check_paper.py` | 1 | FAIL  collapses at D = 4 that go from solution 2 to solution 1 |

The failing paper check is expected: the note no longer says what the paper pins. It is the only item that fails.

## Files that still say five of seven (none edited)

| file | where |
| :-- | :-- |
| `paper/family/main.tex` and the built PDF | lines 113 and 273 |
| `paper/family/check_paper.py` | line 247 |
| `relations.csv` line 174, `RELATIONS.md` line 267 | R173: "D 4: 6 or 7 ... five of seven starts pass, two are not resolved" |
| `findings.csv` line 1390, `FINDINGS.md` | F1472, to be superseded by the row below |

What changes with them:

- Half periods: "6 or 7" becomes "3 to 7" by the note's bar.
- Gap ratios: "0.178 to 0.179" becomes "0.178 to 0.180" (0.1781 to 0.1796).
- Growth: "100 to 101" stands.
- `check_paper.py` also reads the phrase "+10^-4 of mode 3: not resolved" in the note, which is gone. Its table reader takes
  only rows that start "| mode", so it misses the "no mode added" row and its 0.1796.
- Its count on the branch is 5 starts of 7 with six zeros in a row, and 7 of 7 with three.

If the paper keeps its six-zero bar, "five of seven" can stand with new words for the other two: they pass the bar set
before the runs, with 3 and 4 half periods.

## Forecast scores

| forecast | result |
| :-- | :-- |
| pure: zeros 1 to 4 on solution 2 again; J 240's extra zeros gone | met |
| pure: then gap ratios near 0.09, 0.20, 0.16, 0.16, 0.18, 0.18 | missed: 0.10, 0.15, 0.18, on solution 1 two zeros sooner |
| pure: 10 zeros shared | met: 10 |
| pure: a pass at zeros 8 to 10, even chance | passed, zeros 7 to 10 |
| mode 3: data to 2.5 light cones give a border | missed: the cuts set the end time |
| mode 3: 10 zeros shared | met: 12 |
| mode 3: solution 1 from zero 6 for 3 to 5 half periods | half met: 3, from zero 10 |
| mode 3: ends apart by 100.15 within 2 % | met: 100.13 |

## Not done

- Neither new border has a second grid or width.
- For the pure start no run separates the grid from the domain.
- No second program tuned a border.

## How the J 320 runs were made

The serial double-double bisection took up to 870 s a step. `msect.py` (raw folder, `scripts/`) runs the next three levels
of the same bisection on seven workers and walks the serial path.

The harness stopped my background shells once, when the machine ran low on memory (other programs held it). The long runs
were then started detached, at below-normal priority.

The pure start was restarted twice from its own bracket, for a deadline and then a tolerance, so its `border.json` lists
only the last part of the steps. The runs used the solver of the aim4 worktree. The branch's code gives the same initial
states bit for bit.

## Wrong in the notes

Nothing found beyond the counts above.

## Relations

Sharpens R173: at D 4 all seven starts pass, with 3 to 7 half periods, gap ratio 0.1781 to 0.1796, separation 99.9 to
101.2.

## Proposed findings row (numerical evidence)

At D 4 a collapse that starts next to solution 2, tuned in its strength alone, goes over to Choptuik's solution if the end
point follows the run: all seven starts pass, with 3 to 7 half periods on it. Three pass on J 320 only. One of them needs
cuts four times as wide and passes by the least the bar allows; for another, no mode added, grid and domain changed
together. One program.

## Proposed issue comment

D = 4: all seven starts next to solution 2 now pass the bars set before the runs. Three pass on J = 320 only, each on one
grid. Mode 3 with +ε holds solution 1 for the minimum of 3 half periods and needs cuts four times as wide. Its earlier
split was false: a late run against a horizon, with states that never part.
