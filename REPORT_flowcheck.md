# Flow check of the periods of solutions 2 to 5 at low D (#1326)

## Verdict

*Numerical evidence.* The second program gives the stored periods of solutions 2 to 4, and not those of solution 5 from
D 6.125 to 6.7947. Half periods h = Δ/2 throughout.

| | |
|---|---|
| states listed, D 3.2 to 8 | 119 |
| solved three times with agreeing results | 105 |
| solutions 1 to 4 with stored value and error: agree / all | 76 / 78 |
| differ: solution 3 at D 3.7 | 2.4e-10 (stored error 6.5e-11) |
| differ: solution 4 at D 5.28 | 7.07e-9 (stored error 7.0e-9) |
| solution 5, D 6.125 to 6.7947, eight states | 1.9e-9 to 8.2e-6, above the stored errors |
| solution 5 at D 6, reported only | h = 5.233046906059 |
| not decided | 14 (12 at D 3.5 or below, 2 at D 7.5) |

The float64 program that was handed over can check solutions 1 and 2 only. Everything else is from the double-double
program of `wip/i1326-flow5`.

Moved starts: every counted state comes back from h moved by +0.1 % and −0.1 % and from a finer grid. With H itself
changed in double-double, 10 of 18 starts return, all to the unchanged h within 6.2e-15. A 0.1 % bump returns at
solutions 2 and 3 (D 4 and 5) and at solution 4, D 5. No change of H tried returns at solution 4, D 4.

## Branch

`wip/i1326-flowcheck`. The tip before this report's own commit is 774aa8bf0, 39 commits from 9201ea0a5. No pull request, no comment on an issue. Raw output: folder `I1326-flowcheck-win2` of
choptuik-large-d-raw2, commit 7e102cf (pushed).

Deliverables: `solver/newmath/flow_check.py`, `flow_check.csv`, `flow_check_differ.csv`, `flow_check_starts.csv`,
`flow_check_controls.csv`, `flow_check.svg`, `notes/FLOW_CHECK.md`, and the two index rows that
`make_doc_index.py write` makes (`notes/README.md`, `SOFTWARE.md`).

## Merging

- The branch starts at 9201ea0a5. `origin/main` has moved since.
- `flow_check.py` reads the table of stored periods as it was at 9201ea0a5. Today's table has enlarged the errors of
  solution 5 to about the size of the differences found here, and takes periods from the flow program. Against it
  "stored" would no longer be independent.
- `notes/FLOW_PERIOD.md` of `origin/main` already says that the older errors of solution 5 are too small, and gives the
  same D 6 period (10.4660938121). The note here does not link it, since the branch does not have it.

## Commands, exit codes, decisive lines

Checks, all run on the final tree (`logs/checks.log`). F is `solver/newmath/flow_check.py`.

| command | exit | decisive line |
|---|---|---|
| `F check` | 0 | six PASS lines; 148 rows, 133 counted |
| `F check --mutate=shift` | 1 | FAIL ... wrong for [('1', '4')] |
| `F check --mutate=drop` | 1 | FAIL rows per solution {1: 0, ...} |
| `F check --mutate=stored` | 1 | FAIL the stored periods are those of the table |
| `F check --mutate=keep` | 1 | FAIL 132 of 133 counted periods left both moved starts |
| `F check --mutate=same` | 1 | FAIL controls: 6 of 7 |
| `F check --mutate=differ` | 1 | FAIL ... not matched: [('3', '3.32452')] |
| `F plot --check` | 0 | flow_check.svg matches the CSV |
| `F plot --check --mutate=svg` | 1 | flow_check.svg is out of date |
| `wrap_prose.py --since origin/main` | 0 | 0 of 445 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 4000 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1394 tracked CSVs |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions |

Runs, each command with its folders in the section "Commands" of `notes/FLOW_CHECK.md` (F64 = `all1`, STARTS = `s2c`,
CTL = `ctl`, DD = `dd3`, BUMP = `bump`):

| command | exit | last line |
|---|---|---|
| `F run ... starts` | 0 | s2_D5.03125_v10: exit 0, 0 waiting |
| `F run ... all --only=1,2` | 0 | s1_D4: exit 0, 0 waiting |
| `F run ... controls` | 0 | s4_D4_from3: exit 0, 0 waiting |
| `F dd`, `F dd --state`, `F walk`, `F walk --side=up` | none | stopped by me before the end; records kept |
| `F stopped` | 0 | s4 D 3.225: stopped after 0 steps |
| `F bump` | 0 | s4 D 5 bump: stopped, residual 4.7e-01 |
| `F ddcontrol` | 0 | solution 4 from 4 at D 4.001: converged h 7.50337932601 |
| `F finer` | 0 | s3 D 3.7: converged h 6.22535118763 |
| `F table` (three), `differ`, `summary`, `plot` | 0 | their CSVs and the graph |

## Not done

- 14 states: solution 2 at D 3.43125; solution 3 at 3.2, 3.22, 3.26; solution 4 at 3.2 to 3.5 and 7.5; solution 5 at
  7.5.
- No third value for solution 3 at D 3.7, nor for solution 5 at D 6.125.
- The grid with half the time step was run at four states only.
- Why the stored values differ was not studied.
- Float64 for solutions 3 to 5 beyond the moved starts.
- A change of H that solution 4 comes back from at D 4.
- The solves with H changed had 25 minutes. At solution 3, D 4, the 1 % factor was still falling (6.6e-3) when stopped.

## Wrong in files

- `in/flow/README.txt`: the periods given for solutions 2 and 4 at D 4, 3.848154372 and 7.505759549, are 1.1e-7 and
  2.3e-8 off. The second only repeats its start (ridge).
- Stored error of solution 3 at D 3.7 (`solutions_all_D.csv` at 9201ea0a5): 6.5e-11, the difference is 2.4e-10.
- `make_doc_index.py write` on Windows writes `notes/README.md` and `SOFTWARE.md` with CRLF. Both were put back to LF.
- My own error on the way: I stopped the first double-double changes of H on a wrong reading of the series residual
  (unchanged starts have the same one). Their Gaussian does reach the cone, where the series coefficients stay unchanged,
  so the second set keeps clear of it. Both sets are in the raw folder (`bump_void`, `bump`).

## Proposed findings row

*Numerical evidence*: a second program (flow of one function inside the past light cone) gives the stored periods of
solutions 1 to 4 at D 3.3 to 7.9 at 76 of 78 states within errors (exceptions: solution 3 D 3.7, 2.4e-10; solution 4
D 5.28, 7e-9). Solution 5 differs by 1.9e-9 to 8.2e-6 at D 6.125 to 6.7947. 14 states not decided.

## Relations

Change R199 (`half the period Δ/2` = flow of one function along the light rays):

- `valid_for`: "solutions 1 to 6, D 3.3 to 8"
- `how_well`: "four periods of another program met to 5e-13 to 2.2e-10; stored periods of solutions 1 to 4 met within
  errors at 76 of 78 states, the two others by 2.4e-10 and 7e-9"
- `source`: add `notes/FLOW_CHECK.md`

R215 was not tested. No new row.

## Proposed issue comment

The periods of solutions 1 to 5 from D 3.2 to 8 were checked with the flow program, which shares the field equations and
the starting states with the stored solves and little else (numerical evidence). Of 119 states 105 solve three times with
agreeing results. Solutions 1 to 4 agree with the stored periods within errors at 76 of 78 states; solution 3 at D 3.7
is off by 2.4e-10 and solution 4 at D 5.28 by 7.07e-9 against 7.0e-9. Solution 5 differs by 1.9e-9 to 8.2e-6 from D 6.125
to 6.7947, which the enlarged errors in today's table already cover. 14 states, 12 of them at D 3.5 or below, are not
decided. See `notes/FLOW_CHECK.md`.
