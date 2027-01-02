VERDICT

The three proposals are in notes/ANC_README.md, and the data file alone now gives solutions 1 to 4: a march from the
center values reproduces cone radius and cone field for all six, and flow_period started from that march returns the
file's Δ to 8.6e-14, 1.8e-12, 1.9e-11 and 3.4e-11 (grid 1's error, numerical evidence). Solutions 5 and 6 are not solved.

COMMITS (branch wip/i1326-readme, on origin/main 3ff4d8e49)

| commit | what |
|---|---|
| e166e0ecd | newmath: march the center function out and start flow_period from it |
| 35b037400 | newmath: say what the march sees of the period and which starts solve |
| e9dc0c704 | newmath: say that solution 4 does not solve from its march start |
| a3c0c8a67 | newmath: let march_start choose the number of points of the march |
| f9f993ec4 | notes: propose additions to the family paper's data file README |
| 9683bf5bb | newmath: march with more points for the starts of solutions 4 to 6 |
| 3e1c40574 | notes: record that finer marches evolve and solution 4 is not yet solved |
| c761f2264 | notes: record that solution 4 solves from the data file |

The statements of e9dc0c704 and 3e1c40574 about solution 4 are superseded by c761f2264.

WHAT WAS ASKED

1. Text for README.txt: notes/ANC_README.md section 1, 15 lines, at most 104 characters wide. paper/ is not edited.
2. example.py does not need to change: a second script, solver/newmath/march_from_center.py (proposed for anc as
   march.py), builds the cone from the center values alone for solutions 1 to 6, with five controls and a period shift.
3. Nearest program: flow_period. solver/newmath/march_start.py makes its start from the data file alone.

COMMANDS (from /Users/nathan/Worktrees/choptuik-large-d/readme; run outputs in /Users/nathan/Source/out-readme/run)

| command | exit | decisive line |
|---|---|---|
| march_from_center.py | 0 | six ok; radius within 1.4e-5, field 1.1e-5, h 1.0e-3 (relative) |
| march_from_center.py --mutate=center, sign, cone, radius, equation | 1 each | FAIL lines |
| march_from_center.py --period-off=1e-3 | 1 | all six FAIL, radius 8e-4 to 6.8e-3 |
| march_from_center.py --period-off=1e-5 | 1 | only 5 and 6 FAIL |
| march_from_center.py --period-off=1e-6 | 0 | not seen |
| march_from_center.py 4 --points=96 | 1 | FAIL: too few points |
| march_start.py 1..3, then flow_period solve ... dh=+-P/2000 | 0, six solves | 3 or 4 steps; period minus file +8.6e-14, -1.8e-12, -1.9e-11 |
| the same for 4, 5, 6 with 192 points in the march | 101 | the start cannot be evolved |
| march_start.py 4, then flow_period solve start4.txt part.txt dh=+-P/2000 | 1, both sides | NOT SOLVED after 10 steps, residual 0.13 and 0.11 |
| flow_period solve part.txt solution4.txt it=8 | 0, both sides | 6 more steps; SOLVED, period minus file +3.4e-11 (summary4.txt) |
| flow_period constraint on the solved solution 4 | 0 | unused field equation 4.8e-10 for ln X > -1.5, 3.3e-6 with the core |
| solve of solutions 5 and 6 from 384 points | 1 | NOT SOLVED after the one step tried |
| make_doc_index.py check | 0 | check: pass |
| wrap_prose.py --since origin/main | 0 | 0 files gained long prose lines |
| proof_status_lint.py | 0 | 0 lines listed |
| check_links.py | 0 | 0 broken |
| check_csv_makers.py | 0 | 160 registry rows |
| solver/proof/check_la_sites.py | 0 | 0 left |

NOT DONE

- Solutions 5 and 6 are not solved from the data. Only one Newton step was tried from the start that can be evolved;
  it asked for a correction of 9e4 and 1e5 to 1e6, against 7 for solution 4.
- Why Newton damps its first steps for solution 4 is not found.
- The two scripts are not copied into paper/family/anc, and README.txt is not edited.
- No estimate of the work to get 5 and 6.
- The float64 figures of the second program for solution 3 (8e-6 to 4e-5) are in its logs only, not in a file in main,
  so the note does not quote them.

ANYTHING WRONG IN THE NOTES

- Nothing found wrong in README.txt or in the notes. One gap: README.txt says example.py does not check that center
  belongs to the same solution as cone and radius. The march does.
- My first tries with a degree-18 fit next to the cone made the starts far worse (residual 1e4 to 1e10), so they say
  nothing either way. The note does not use them.

FORECASTS (forecast.md)

- Solutions 1 to 3 converge from both sides: right; solution 3 took longer than forecast.
- Solutions 4 to 6 converge from 192 points: wrong. Shorter pieces make solution 5 evolve: wrong.
- Solution 4 from 256 points, even odds: not within the 10-step cap, so the first score was "no".
- Its continuation, one chance in three: both sides converged. Too low.

RAW: choptuik-large-d-raw2, folder I1326-readme-m3, commit 92f2d55d.

RELATIONS.CSV: no existing row bears on this. One new row, in its columns without an id:

Data file,center function of solutions 1 to 6,cone radius and cone field,A march outward from the center values alone reproduces the cone radius and the field on the cone.,equality,numerical evidence,"D = 4, solutions 1 to 6","radius within 1.4e-5, field 1.1e-5 (relative)",,,notes/ANC_README.md,

PROPOSED FINDINGS ROW

numerical evidence: a march from the center values in paper/family/anc gives the cone radius and field of solutions
1-6 within 1.4e-5 and 1.1e-5; started from it, flow_period grid 1 gives Delta of solutions 1-4 within 8.6e-14, 1.8e-12,
1.9e-11 and 3.4e-11 of the file (solution 4 needs 16 Newton steps); 5 and 6 are not solved.

PROPOSED ISSUE COMMENT

The family paper's data file is enough to get solutions 1 to 4 again (D = 4, numerical evidence). Proposed text for its
README.txt, a march from the center as a second script, and the sizes and running times are in notes/ANC_README.md on
wip/i1326-readme. Nothing under paper/ is changed.

| scenario | expected behavior |
|---|---|
| march_from_center.py on the data file | cone radius and field reproduced for all six, exit 0 |
| one function or the equation spoiled by 0.01 % or more | exit 1 |
| march_start.py 1 to 3, then flow_period solve | converges to the file's Δ within 2e-11 |
| march_start.py 4, solve, then solve again with it=8 | converges to the file's Δ within 4e-11 |
| solutions 5 and 6 | not solved |
