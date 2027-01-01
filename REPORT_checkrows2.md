# Report: the remaining check commands (wip/i1326-checkrows2)

**Verdict.** 68 rows are added to `data/check_commands.csv` by `check_commands.py`: 43 pass, 13 controls fire, 11
commands fail as written and 1 needs more than 300 s of CPU. Nothing in the repository was repaired. One failure is
real stale data: `flow67_periods.csv` holds an older stored period for solution 6 at D = 8.25. The other ten are
commands that are too short, a flaw of the table script, or a documented exit 1.

```
68 rows added        [pass] 43   [control fired, as wanted] 13   [fail] 11   [over 300 s CPU] 1

11 failures by what is wrong
  command stale   #######  7   the text leaves out an argument or a path; with it the script does what the note says
  table script    ##       2   check_commands.py builds a command that the text does not give
  table script + data  #   1   flow67: the argument is dropped, and with it given the committed CSV is out of date
  nothing         #        1   polar_period table.py check exits 1 by design
```

## The failures

Every repair below was tried in a throwaway tree or from copies of the raw files, then discarded. raw2 is
choptuik-large-d-raw2.

| # | command (from) | as written | stale | smallest repair, and what it then did |
|---|---|---|---|---|
| 1 | `cascade_dd.py check` (solver/newmath) | exit 1, `IndexError` | command | notes/CASCADE_DD.md:47: `check DIR`, DIR = raw2 `I1331-cascade_dd-dh610/chk`. Exit 0; `--mutate=swap` exit 1 |
| 2 | `decay_rates.py check` (solver/newmath/decay1) | exit 2, usage | command | notes/DECAY_SOLUTION1.md:132: `check ALL.csv` (built by `collect` from the 125 rates CSVs in `r1`, `r2` of raw2 `I1331-decay1-dh370`, void folder left out). Exit 0; `--mutate=shift` exit 1 |
| 3 | `grid_rates.py check --extra=... --tol=0.05` (solver/newmath/kinkrate) | exit 1, `FileNotFoundError` | command | notes/KINK_RATE.md:279: give both files as `../../../../choptuik-large-d-raw2/I1326-kinkrate-dh370/gl/`. Then exit 1 for the reason the note states: 6 of 21 pairs, control 4 of 148, FAILED |
| 4 | `cone_linear.py --selftest` (solver/rt) | exit 2, usage | command | notes/SECOND_EXISTENCE_D4.md:335: add ORBIT.npz (raw2 `I1326-exist2/s2_n80_h3.npz`). Exit 0 |
| 5 | `cone_tail.py --selftest` (solver/rt) | exit 2, usage | command | same note, line 338: add ORBIT.npz (`s2_n100_h2.npz`). Exit 0 |
| 6 | `exb_split.py --selftest --chain u2` (solver/rt) | exit 2, usage | command | notes/SECOND_EXISTENCE_PROOF_STEPS.md:633: add the orbit, as line 843 does. Exit 0 |
| 7 | `exb_split.py --selftest --mutate=rec` (solver/rt) | exit 2, usage | command | same note, line 685: add the orbit. Exit 1, `FAIL: record`, as a control should |
| 8 | `exb_split.py --selftest` (solver/rt) | exit 2, usage | table script | a docstring sentence that names `--selftest` is read as a command (`check_commands.py`, the `--check\|--selftest` loop near line 303). Reword the docstring line, or skip flags when the docstring already gives the full form. Not tried. With the orbit the script exits 0 |
| 9 | `cone_matrix.py check` (solver/rt) | exit 1, `TypeError` | table script | the docstring writes `check  --orbit` with two spaces and the collector cuts there. One space in `cone_matrix.py` line 8: the row then reads as needing input. By hand with raw2 `I1326-exmat-dh610/orbit.npz` and `s2_n100_h2.npz`: exit 0 |
| 10 | `flow67_periods.py check` (.) | exit 1, usage | table script, then data | see below |
| 11 | `table.py check` (solver/newmath/polar_period) | exit 1, `solution 3: 0 grids` | nothing | documented: the docstring and notes/POLAR_PERIOD.md:95. The form `--solutions 1,2` passes. The README table could say so |

Over the limit: `collapse_d4.py check` (solver/newmath/decay1) was stopped at 300 s of CPU (299.5 s measured, 225 MB).

### flow67 (number 10)

1. The note gives `check <raw folder>`. `check_commands.py` takes `<raw` for a shell redirect and drops the argument.
   Repair tried: count a `<` token as a redirect only when no later token closes it with `>`. Its `selftest` then
   exits 0. It also adds three `ell_*.py check '<raw>/...'` commands (left out, need input) and turns
   `ell_fastdd.py check` from "long by its text" into "to run".
2. With raw2 `I1326-flow67-dh610`, `check` exits 1: `flow67_periods.csv differs from the table of the logs`. One row:

| solution 6, D 8.25 | stored period | its error | new − stored |
|---|---|---|---|
| committed `flow67_periods.csv` | 7.595979264851 | 4.6e-07 | −1.81e-7 |
| `hp/data/solutions_all_D.csv` now (48a114a74) | 7.595979080303 | 1.1e-07 | +3.52e-9 |

Smallest repair: `flow67_periods.py table <raw folder> --write` (changes that one line; `check` then exits 0), then
`plot` (`plot --check` exits 1 until the picture is redrawn), and update notes/SIXTH_SEVENTH_FLOW.md lines 64, 67-68
and 172, which quote the old stored period and 1.8×10⁻⁷.

## Seen along the way (not failures)

- `cone_linear.py --selftest` prints `flow over one group: 3.0e-08` with both stored orbits of solution 2.
  notes/SECOND_EXISTENCE_D4.md:335 gives 4×10⁻¹⁰. It passes the script's bar of 1e-6. Cause not looked for.
- `exb_split.py --selftest ... --chain u2` prints 7.0e-13 where notes/SECOND_EXISTENCE_PROOF_STEPS.md:633 gives
  3.2×10⁻¹³. Both are at the level of rounding.
- `cone_matrix.py check` without its arguments ends in a traceback instead of a usage line.

## How it was run

- `check_commands.py run`, one command at a time, inside a wrapper that holds each command's process tree to 1 GiB
  resident and 300 s of CPU. Its selftest stops a planted memory hog and a planted CPU hog (exit 0); with
  `--mutate=nowatch` it exits 1. The script itself adds `nice -n 19` and `ulimit -v 2500000`.
- Largest peak resident memory of any command: 225 MB. No command was stopped for memory.
- Python 3.14 in a new venv from requirements.txt and requirements-dd.txt, plus matplotlib and numba 0.68.1.
- 58 rows ran at d1d23e90b. Ten ran at 7ab092460, which contains origin/main 8c99db0a2: the 8 of `flow_seven.py` and
  `ring_turn.py`, and reruns of `flow_check.py check` and `period_step.py check`, whose notes had changed.
- My error, caught and redone: the first run of the 8 new commands used a run tree still at d1d23e90b, so the two
  scripts were missing. Those results were dropped before any merge.
- `flow_seven.py count`, asked for, exits 0 as written (`D 6: 13 and 13 modes above the cone's rate, largest
  difference 1.1e-08`). It has no row: the collector takes only `check` and `selftest` commands.
- The merge script refuses (exit 1) a table that drops a row, edits one or adds one without a result.

## Commits

```
210f1be17 data: record the check commands of flow_seven and ring_turn
7ab092460 data: merge main into the check rows          (resolved: main's 810 rows kept, mine inserted)
c158dfcb9 data: record a fourth portion of check commands
323c54b1f data: record a third portion of check commands
58b61bfae data: record a second portion of check commands
c5fe17d64 data: record a first portion of check commands
```

Against origin/main 8c99db0a2 the branch adds 68 lines to `data/check_commands.csv` and removes none. Main has since
moved to 42143b921 without touching the table; `git merge-tree` exits 0.

## Repository checks on 210f1be17

`wrap_prose.py --since 8c99db0a2`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`solver/proof/check_la_sites.py`, `check_csv_makers.py` and `check_commands.py selftest` all exit 0.

## Not done

- No repair made. Row 8's repair was not tried.
- `collapse_d4.py check` (needs more than 300 s of CPU).
- 11 commands that the collector leaves out because they need input have no row, as the task counted only the ones it
  can run.

## relations.csv, proposed findings row, proposed issue comment

relations.csv: no row touches these items; none proposed.

Findings row: "numerical evidence: 68 more check commands run as written (#1326): 43 pass, 13 controls fire, 11
fail, 1 needs more than 300 s CPU. One stale table: flow67_periods.csv, solution 6 D 8.25, has the stored period from
before 48a114a74. The other failures: 7 commands missing an argument, 2 misread by check_commands.py, 1 exit 1 by
design."

Issue comment: "Check-command table: 68 more rows on wip/i1326-checkrows2. Needs a fix: flow67_periods.csv (one row)
and the note that quotes it; check_commands.py (drops `<raw folder>`, cuts at double spaces); seven commands in notes
that lack their input. Nothing repaired yet."

## Every added row

| from | `python3` ... | exit | status | last line (cut at 90) |
|---|---|---|---|---|
| paper/math | `plot_curve.py --check` | 0 | pass | PASS |
| solver/inner_conv | `step_limit.py --check` | 0 | pass | ok step limit |
| . | `solver/matter/aim_tune.py check` | 0 | pass | ok |
| solver/matter | `aim_tune.py check --mutate=aim` | 1 | control fired | 4 missed |
| solver/matter | `aim_tune.py check --mutate=horizon` | 1 | control fired | 4 missed |
| solver/matter | `aim_tune.py check --mutate=known` | 1 | control fired | 1 missed |
| solver/matter | `aim_tune.py check --mutate=rate` | 1 | control fired | 8 missed |
| solver/matter | `aim_tune.py check --mutate=swap` | 1 | control fired | 1 missed |
| solver/matter | `aim_tune_d4.py check` | 0 | pass | 3 bars missed, by ['p_m2_J240']; the note lists ['p_m2_J240'] as the only miss |
| . | `solver/matter/plot_aim_three.py --check` | 0 | pass | PASS: 255 points, the stored picture is the same |
| solver/matter | `plot_aim_tune.py --check` | 0 | pass | PASS: 222 points, the stored picture is the same |
| solver/matter | `plot_aim_tune_d4.py --check` | 0 | pass | PASS: 231 points, the stored picture is the same |
| solver/newmath | `cascade_dd.py check` | 1 | fail | IndexError: list index out of range |
| . | `solver/newmath/center_size.py plot --check` | 0 | pass | center_size.svg matches the table |
| . | `solver/newmath/cone_gravity.py --check` | 0 | pass | PASS |
| solver/newmath/decay1 | `aim_fit.py check` | 0 | pass | aim_fit check: planted 0.33, recovered 0.33022678125274146 passed |
| solver/newmath/decay1 | `collapse_d4.py check` | -9 | not run here: time limit |  |
| solver/newmath/decay1 | `decay_rates.py check` | 2 | fail | bar sets BAR to 1e-12: each must exit 1. |
| solver/newmath | `delay_core.py check` | 0 | pass | delay_core check: passed |
| . | `solver/newmath/flip_shell.py --check` | 0 | pass | PASS |
| . | `solver/newmath/flow67_periods.py check` | 1 | fail | when the file is not what the data draws, and with --mutate=period, which moves one new pe |
| . | `solver/newmath/flow_against_rt.py plot solver/newmath/flow_against_rt.csv --check` | 0 | pass | solver/newmath/flow_against_rt.svg: matches solver/newmath/flow_against_rt.csv |
| . | `solver/newmath/flow_against_rt.py plot solver/newmath/flow_against_rt.csv --check --mutate=point` | 1 | control fired | solver/newmath/flow_against_rt.svg: DIFFERS from solver/newmath/flow_against_rt.csv |
| . | `solver/newmath/flow_check.py check` | 0 | pass | PASS flow_check_differ.csv has a row for each of the 15 states that differ or have no stor |
| solver/newmath | `flow_ends.py plot --check` | 0 | pass | all checks passed |
| solver/newmath | `flow_ends_sixth.py plot --check` | 0 | pass | all checks passed |
| solver/newmath | `flow_ends_sixth.py plot --check --mutate=drop` | 1 | control fired | FAILED |
| solver/newmath | `flow_engines.py check` | 0 | pass | PASS |
| solver/newmath | `flow_rings.py selftest` | 0 | pass | selftest: ok |
| solver/newmath | `flow_rings.py selftest --mutate=angle` | 1 | control fired | selftest: FAILED |
| solver/newmath | `flow_rings.py selftest --mutate=clock` | 1 | control fired | selftest: FAILED |
| . | `solver/newmath/flow_seven.py check` | 0 | pass | D 9.3 s7_9.3_G3_up: drift 2.7073e17, Newton step 2.7073e17 |
| . | `solver/newmath/flow_seven.py plot --check` | 0 | pass | flow_seven.svg matches the table |
| solver/newmath | `flow_shell.py --check` | 0 | pass | PASS |
| solver/newmath | `growth_flow.py check` | 0 | pass | PASS |
| solver/newmath/kinkrate | `grid_rates.py check` | 0 | pass | grid_rates: passed |
| solver/newmath/kinkrate | `grid_rates.py check --extra=s6_4_G3_e.csv --extra=s6_4_G3_a.csv --tol=0.05` | 1 | fail | FileNotFoundError: [Errno 2] No such file or directory: 'solver/newmath/s6_4_G3_e.csv' |
| solver/newmath | `largest_gravity.py --check` | 0 | pass | PASS {1: 0.53283, 2: 0.54953, 3: 0.5483, 4: 0.54756, 5: 0.54708, 6: 0.54677} |
| solver/newmath | `light_and_waves.py --check` | 0 | pass | PASS |
| solver/newmath | `light_ring_size.py --check` | 0 | pass | ok the ray at D = 4: 1.3682 turns from light cone to light cone, stored 1.3699, closest at |
| . | `solver/newmath/low_count.py check` | 0 | pass | check passed (18 rows) |
| . | `solver/newmath/low_count.py plot --check` | 0 | pass | plot matches solver/newmath/low_count.svg |
| solver/newmath | `period_step.py check` | 0 | pass | PASS |
| . | `solver/newmath/phase_curves.py plot --check` | 0 | pass | phase_curves.svg matches the CSV |
| solver/newmath | `plot_flow_shell.py --check` | 0 | pass | flow_shell.svg is current |
| solver/newmath | `plot_nonspherical_third.py --check` | 0 | pass | nonspherical_third.svg is current |
| . | `solver/newmath/plot_why_count.py --check` | 0 | pass | why_count.svg matches the CSVs |
| solver/newmath/polar_period | `plot.py --check` | 0 | pass | solver/newmath/polar_period/polar_period.svg agrees with the table |
| solver/newmath/polar_period | `table.py check` | 1 | fail | FAIL solution 3: nothing converged |
| solver/newmath/polar_period | `table.py check --solutions 1,2` | 0 | pass | all checks pass |
| . | `solver/newmath/prior_check.py plot solver/newmath/prior_check_pilot.csv --check` | 0 | pass | solver/newmath/prior_check.svg: matches solver/newmath/prior_check_pilot.csv |
| . | `solver/newmath/prior_check.py plot solver/newmath/prior_check_pilot.csv --check --mutate=ratio` | 1 | control fired | solver/newmath/prior_check.svg: DIFFERS from solver/newmath/prior_check_pilot.csv |
| solver/newmath | `rest_shape.py --check` | 0 | pass | PASS |
| solver/newmath | `ring_turn.py check` | 0 | pass | all checks passed |
| solver/newmath | `ring_turn.py plot --check` | 0 | pass | all checks passed |
| solver/newmath | `ring_turn.py plot --check --mutate=drop` | 1 | control fired | FAILED |
| solver/newmath | `ring_turn.py selftest` | 0 | pass | selftest: ok |
| solver/newmath | `ring_turn.py selftest --mutate=null` | 1 | control fired | selftest: FAILED |
| solver/newmath | `ring_turn.py selftest --mutate=sign` | 1 | control fired | selftest: FAILED |
| solver/newmath | `second_method.py --check` | 0 | pass | PASS |
| solver/newmath | `threshold_copies.py --check` | 0 | pass | ok less: the difference grows 91.5 times in half a period, e^(lambda Delta/2) = 100.2; the |
| solver/rt | `cone_linear.py --selftest` | 2 | cannot run as written | cone_linear.py: error: the following arguments are required: orbit |
| solver/rt | `cone_matrix.py check` | 1 | fail | TypeError: expected str, bytes or os.PathLike object, not NoneType |
| solver/rt | `cone_tail.py --selftest` | 2 | cannot run as written | cone_tail.py: error: the following arguments are required: profiles |
| solver/rt | `exb_split.py --selftest` | 2 | cannot run as written | exb_split.py: error: argument --selftest: expected one argument |
| solver/rt | `exb_split.py --selftest --chain u2` | 2 | cannot run as written | exb_split.py: error: argument --selftest: expected one argument |
| solver/rt | `exb_split.py --selftest --mutate=rec` | 2 | cannot run as written | exb_split.py: error: argument --selftest: expected one argument |
| solver/rt | `plot_exist2.py --check` | 0 | pass | current |
