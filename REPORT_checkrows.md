# Check rows for the newer scripts

**Verdict.** Seven commands are now in `data/check_commands.csv`, and each exits 0 as written. The other three named
scripts get no row: two have no check command the table script collects, and one is not in main.

## Commits on wip/i1326-checkrows (from origin/main, 10313f3e3)

- `8ab00d43e` data: add seven check commands to the table
- every later commit touches only this file, at the branch root (drop them)

## Rows added (all status pass, exit 0; times on rpi5, one core)

| run from | command | seconds | last line |
|---|---|---|---|
| solver/newmath | `python3 cone_field.py --check` | 0.1 | ok center against family_fields.csv: 7.4e-04, allowed 0.002 |
| solver/newmath | `python3 family_fields.py --check` | 0.1 | ok solution 6: ..., sign change after half a period within 0.0e+00 |
| solver/newmath | `python3 solution_harmonics.py --check` | 0.2 | ok solution 1, field on the cone ...: 5.4e-06, allowed 5e-05 |
| . | `python3 solver/newmath/center_rate.py --check` | 1.6 | PASS |
| . | `python3 solver/newmath/kink_limit.py --check` | 0.1 | PASS |
| . | `python3 solver/matter/aim_three.py check` | 0.4 | ok |
| paper/family | `python3 check_paper.py --selftest` | 613.6 | 15 mutations, each fails as it should: PASS |

No process used more than 170 MB.

## No row

- `solver/newmath/flow_polar.py`: it has no check mode. Its samples are checked inside the `sample` and `window`
  commands, which need flow tables from the raw data.
- `solver/rt/exb_close.py`: its command (notes/SECOND_EXISTENCE_PROOF_STEPS.md, section 11) has no `check` or
  `selftest` argument, so the script does not collect it. It was not run: its scan inputs take about 1.7 h by that note,
  and I found none stored under those names in the local raw clones.
- `rest_shape.py`: not in main.

## How

`check_commands.py run --only=...` for one command at a time, from a clean detached worktree, into a temporary table.
`out-checkrows/merge.py` then added the seven rows with the script's own writer and left the 803 old rows as they were.
Its controls `--mutate=drop|edit|extra` each exit 1, and the script's `selftest` exits 0.

The runner sets its own limits: nice 19 (not 10), one core, 300 s of CPU per process.

| from the repository root | exit |
|---|---|
| `check_links.py` | 0 |
| `proof_status_lint.py` | 0 |
| `solver/proof/check_la_sites.py` | 0 |
| `check_csv_makers.py` | 0 |
| `make_doc_index.py check` | 0 |
| `wrap_prose.py --since 10313f3e3` | 0 |

## Noted

- `paper/family/check_paper.py` says `--selftest` takes two minutes. It took 10 minutes here.
- The collector finds 73 commands that the table did not have. The 66 not added here include 59 it would run and 7 it
  leaves out by rule. None was run.
- Not done: the other 803 rows were not rerun. No mutation of the seven commands was run on its own (`check_paper.py
  --selftest` runs its 15).
- relations.csv: no ids involved.

## Proposed findings row

numerical evidence: 7 check commands of newer scripts (cone_field, family_fields, solution_harmonics, center_rate,
kink_limit, aim_three, check_paper --selftest) exit 0 as written on rpi5; 59 further runnable commands the collector
finds are not in data/check_commands.csv.

## Proposed issue comment

`data/check_commands.csv` has seven more rows, all pass. `flow_polar.py` has no check mode, and the command of
`exb_close.py` is not a form the table collects. 59 more runnable commands are not yet in the table.
