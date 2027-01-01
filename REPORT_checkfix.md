# Report: repairing the check commands (wip/i1326-checkfix)

**Verdict.** All four points are done. The seven commands now run from their stated directories, the two misreads are
repaired, the D = 8.25 line is current and `table.py check` passes on its expected exit 1. Reading more commands
brought out two failing rows (items 1 and 3 below), and eight older rows still miss an argument.

```
data/check_commands.csv, rows by status      before  after
  pass                                          473    481
  control fired                                  72     73
  fail                                           74     70
  cannot run as written                          14      8
  other (left out, limits, packages, silent)    245    245
  total                                         878    877
```

"Before" is the table at `3b77e2da3`, which already holds the rows of wip/i1326-checkrows2.

## Commits (on origin/main 42143b921)

| commit | what |
|---|---|
| `3b77e2da3` | merge: the rows of wip/i1326-checkrows2 without its report |
| `36990519e` | point 1, `flow67_periods.csv`, its picture and note |
| `cfde855b0` | point 2, the arguments in six notes; a new `input` column |
| `79390b3c1` | point 3, the reader |
| `5a6ccdc8e` | point 4, a new `expect` column |

Both new columns rewrite every line of the CSV. A change to the table on main will conflict.

## 1. Solution 6 at D = 8.25

`python3 solver/newmath/flow67_periods.py table <raw2 I1326-flow67-dh610> --write`, exit 0, changed one line.

| | stored period | its error | new − stored | source |
|---|---|---|---|---|
| was | 7.595979264851 | 4.6e-07 | −1.81e-7 | `hp/data/solutions_all_D.csv` before 48a114a74 |
| is | 7.595979080303 | 1.1e-07 | +3.52e-9 | the same file since 48a114a74 |

48a114a74 is "hp: take the flow periods of solutions 4 and 6 into the all-D tables". The errors are the ones the two
tables store.

The only readers of the table are `flow67_periods.py check` and `plot --check`:

| command | exit |
|---|---|
| `table <folder> --write`, `plot`, `check <folder>`, `plot --check` | 0 |
| `check <folder>` with `--mutate=period`, `grid`, `moved` | 1 each |
| `plot --check --mutate=period` | 1 |

`plot --check` already exited 1 before this repair, so the picture on main was stale. The table has no row for it.

## 2. The seven commands

| command | exit | decisive line or note |
|---|---|---|
| `cascade_dd.py check DIR` | 0 | raw2 `I1331-cascade_dd-dh610/chk` |
| `decay_rates.py check ALL` | 0 | `passed`; the stored `r2/all.csv` of `I1331-decay1-dh370` |
| `grid_rates.py check --extra=... --tol=0.05` | 1 | expected (point 4) |
| `cone_linear.py --selftest ORBIT` | 0 | `I1326-exist2/s2_n80_h3.npz` |
| `cone_tail.py --selftest ORBIT` | 0 | `I1326-exist2/s2_n100_h2.npz` |
| `exb_split.py --selftest ORBIT --chain u2` | 0 | same orbit |
| `exb_split.py --selftest ORBIT --mutate=rec` | 1 | control fired |

Each note names the folder and commit 45307c86 of choptuik-large-d-raw2, with the clone step. `input` records them.
A command with a raw input is run only when folder and commit are both named. Without the clone it is reported as
`not run here: raw input missing`. Two sentences that held a bare `--selftest` in backticks are reworded, because the
reader took each as a command.

## 3. The reader

| misread | repair | control |
|---|---|---|
| `check  --orbit ...` cut at the two spaces | keep an option after `check` or `selftest` | `--mutate=cut`, exit 1 |
| `--selftest` in a docstring sentence read as a command | drop it when the docstring writes the flag with a value | `--mutate=prose`, exit 1 |
| `<raw>` taken for a shell redirect (not asked; a third one) | a `<` closed by a later `>` is a placeholder | `--mutate=redirect`, exit 1 |

`check_commands.py selftest` exits 0. It exits 1 with each of its eleven mutations, including `noinput` and
`noexpect`. Each control above fails on the old behavior.

## 4. Expected exit codes

`EXPECT` in `check_commands.py` holds two commands, each with the note that states the code:
`polar_period/table.py check` (notes/POLAR_PERIOD.md) and `grid_rates.py check --extra=...` (notes/KINK_RATE.md).
Both exit 1 and pass. Another code or a traceback fails (`--mutate=noexpect`, exit 1).

## Not done, and found along the way

1. **New failing row.** `wave_second.py check --out=solver/newmath/wave_second_checks.csv` was cut to
   `wave_second.py check` before. Its docstring says "from the repository root" but gives no path to the script, and
   the table runs it from `solver/newmath`: `FileNotFoundError`. Smallest repair: write
   `python3 solver/newmath/wave_second.py` there. Run that way from the root it exits 0 and rewrites 17 lines of the
   CSV with other digits, all still under their bars. Not applied.
2. **Eight rows still miss an argument**, none of them among the seven: `plan_auto_gain.py --check`,
   `cut_jump.py --selftest`, `cut_second_review_check.py selftest`, `faulty_copies_89.py --check`,
   `nk_box_second_table.py --check`, `ell_ddm.py check`, `ell_eigs.py --check`, `rt_dd.py --check`.
3. **Three rows are names, not commands.** A results table in solver/matter/SPEED_ELL1.md names
   `ell_fastm.py check`, `ell_fastdd.py check` and `ell_b12rs.py check`; all three fail with `IndexError`.
   `ell_fastdd.py check` was "long by its text" before, from the command the reader had cut. A rule "a bare mode in
   inline code is no command where the same note writes it with a value" would cover them. It touches 14 script and
   mode pairs, 10 of them failing now, so it is a decision, not a repair I made.
4. **Twelve collected commands have no row**, as before this branch: 11 would be left out and `growth_next.py
   --check` would run. `flow_period.py check` also has a stale `also_named_in`.
5. solver/inner_conv/data/large_d_period_test.csv:2948 still holds the old D = 8.25 period. `paper/family/
   make_values.py --check` exits 0 with it. No check compares that file with the all-D table.
6. Numbers in notes that their commands do not print here: `cone_linear.py` gives 3.0e-08 where
   notes/SECOND_EXISTENCE_D4.md says 4×10⁻¹⁰; `exb_split.py --chain u2` gives 7.0e-13 where
   notes/SECOND_EXISTENCE_PROOF_STEPS.md says 3.2×10⁻¹³. Not changed.

## Repository checks at the tip, base 42143b921

Exit 0: `wrap_prose.py --since`, `proof_status_lint.py`, `check_links.py`, `make_doc_index.py check`,
`solver/proof/check_la_sites.py`, `check_csv_makers.py`, `check_numbers.py --selftest`.

## How the rows ran

`check_commands.py run` under the same wrapper as before (300 s of CPU and 1 GiB per command, nice 19, one thread).
Each changed row ran at the commit of its point. The later commits change no script that those rows call.

## Relations and proposals

No row of relations.csv names what changed.

Proposed findings row:
> numerical evidence: the check-command table's reader cut commands at a double space and at a `<placeholder>`, and
> read docstring sentences as commands. With that repaired and raw inputs named, rows that cannot run as written fell
> from 14 of 878 to 8 of 877.

Proposed issue comment:
> The check-command repairs are on wip/i1326-checkfix: seven commands now carry their inputs, the reader reads two
> misread commands (and a third) as written, the D = 8.25 period of solution 6 is current, and two commands pass on
> their documented exit 1. One newly read command fails (`wave_second.py check --out=...`) and eight older rows still
> miss an argument.
