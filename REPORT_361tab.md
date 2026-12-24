# #361: table of echo periods from the center-series method

## Verdict

No finding: no difference from a full solve is above 3 times its quoted error. Numerical evidence.

| solution | D | quoted error at most | difference at most |
|---|---|---|---|
| first | 1000 to 30 | 1e-10 | 2.4e-12 |
| first | 24 to 10 | 4.3e-10 | 9.2e-12 |
| first | 9 | 3.1e-9 | 9.0e-12 |
| first | 8 | 5.8e-7 | 2.6e-9 |
| first | 7 | 2.7e-4 | 6.0e-7 |
| first | 6.5 | 2.1e-3 | 6.2e-5 |
| second | 100 to 36 | 7.0e-7 | 5.7e-8 |
| second | 30 to 12 | 1.5e-5 | no full solve |

The closest to the limit is D 6.25, a 0.08: 2.3 times the error (`summary.txt`).

Below D 6.5 the powers J fail first. The radius in v is 1.01 to 1.06, and J = 200 is too few. A smaller a gets further
(D 6 error -4.0e-5 at a 0.06, -1.3e-3 at a 0.08). At D 5.5 nothing settles. Harmonics, float64 (300-bit solves differ by
less than 5e-14) and memory are not what stops it.

## Commits (wip/i361-conv-table, base origin/wip/i361-convergent)

| hash | title |
|---|---|
| bca1012f | inner_conv: add conv_table.py, ladders of the center series in M and J |
| 745f0f99 | inner_conv: repeat newton in conv_table.py until the residual stops |
| 9c660610 | inner_conv: add the table of echo periods from the center series |
| 4cccdeac | inner_conv: add the radius and the runs below D = 6.5 to the table |
| 9b3218ad | inner_conv: add smaller a below D = 6 and fix the path of the check |
| 3841c646 | CONVERGENT_SERIES: add the table of periods and where it stops |
| 892db338 | docs: list CONVERGENT_SERIES and solver/inner_conv in the indexes |

892db338 is what `make_doc_index.py write` changed (`SOFTWARE.md`, `notes/README.md`). Both are outside the files the
task names; drop it if unwanted.

## Commands

Python is `/Users/nathan/Source/venv-360n/bin/python`. `O=/Users/nathan/Source/out-361tab`.

In `solver/inner_conv`:

| command | exit | decisive line |
|---|---|---|
| `conv_table.py make $O/run $O/stop $O/stop_a07 $O/stop_a06 --csv=data/conv_table.csv --mp=$O/mp` | 0 | 42 rows, no "above 3 errors" line |
| `conv_table.py check` (first version) | 1 | D 12 off by -4.3e-01: its own path did not converge (fixed in 9b3218ad) |
| `conv_table.py check` | 0 | PASS; three rows within 3.6e-15 (`logs/check.log`) |
| `conv_table.py check --mutate=e` | 1 | 3 FAILED: the rows are off by -1.0e-5, -5.2e-2 and -1.6e-3 (`logs/check_mutate.log`) |

From the root:

| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since origin/wip/i361-convergent` | 0 | 0 of 194 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 1837 links checked, 0 broken |
| `check_csv_makers.py` | 0 | 316 tracked CSVs, all named or covered |
| `make_doc_index.py write`, then `check` | 0 | check: pass |
| `hp/dd_parts.py check` (first) | 1 | S3: `conv_table.py` converted a row's D raw (fixed, `D_exact`) |
| `hp/dd_parts.py check` | 0 | dd_parts check: PASS |
| `check_la_sites.py` (in `solver/proof`) | 0 | 0 left, 0 stale exemptions |

The ladder runs are `conv_table.py run` with the start states and tags shown in `logs/` and the shell scripts in `$O`.
The 300-bit solves are `mp_queue.sh`.

## Departures and limits

- The errors are the ladder's last changes, computed by `make`. They were not written blind: walk values were on screen
  beside references while I tested the reader, and I compared some raw values below D 6.5 by eye before `errors/`.
- References at D 50, 40, 30, 24 and 20 are interpolated from the 8 nearest dd rows of `delta_all.csv`.
- The second solution at D 24 changes unevenly with M (13 to 15 is +4.4e-7, 15 to 17 is +2.3e-7), so its error may be low.
- I stopped my own `stop2` run at D 5.5, M 13, J 170. The rest of D 5.5 at a 0.08 was not run.
- Rows without both changes have an empty error column.
- `conv_table.py` uses no `np.longdouble`.

## Wrong things found (reported, not fixed)

1. `solver/inner_conv/data/conv_solutions.csv`: D 24 and D 27 are wrong, unflagged (`conv_solutions_low.log`).

   | D | in the file | full solve | difference |
   |---|---|---|---|
   | 24 | 1.8120798377776 | 2.0393777811326 | -2.3e-1 |
   | 27 | 1.9803532979167 | 1.9982602576634 | -1.8e-2 |
   | 30 | 1.9653565497414 | 1.9649578992577 | +4.0e-4 |

   D 30 is also far above the file's neighbors (about 2e-6 at D 35 to 50).
2. `conv_v.newton` returns once the step in ω alone is below 1e-10. It left |R| at 1.0e-6 (D 1000, M 15, J 170) and
   1.3e-3 (D 24, M 15, J 170) (`run_nopolish/first_hi.jsonl`). `conv_table.py` repeats it until |R| stops falling.
3. `notes/CONVERGENT_SERIES.md` says `conv_v.py` solves "the same equations" as `conv.py`. The truncations differ at
   finite M: at D = infinity, M 9, Δ differs by 3.3e-7.
4. `hp/data/second_solution_low.csv` ends at D 36, so the second solution has no reference for D 30 to 12.
5. The task's 1.5 GB per process is low: one snapshot shows 2.5 GB and 3.2 GB for two of these ladders (`mem.log`).

## Proposed findings row (numerical evidence)

Center series (#361): the first solution's Δ agrees with the full solves to 1e-11 for D ≥ 9 and to 6.2e-5 down to
D = 6.5, within the ladder's quoted errors. Below D = 6.5 the radius in v falls to 1.01-1.06 and J ≤ 200 powers are
too few; harmonics and float64 are not the limit.

## Proposed issue comment

Table of Δ from the center series, D = 1000 to 5.5 (first solution) and 100 to 12 (second), on wip/i361-conv-table:
`solver/inner_conv/data/conv_table.csv`, section 5 of notes/CONVERGENT_SERIES.md. Numerical evidence.

- First solution: differs from the full solves by at most 9.2e-12 for D ≥ 9, 6.2e-5 at D 6.5.
- Second solution: at most 5.7e-8 for D 100 to 36. No full solve below.
- It stops on the powers J, below D 6.5. At D 5.5 nothing settles with J ≤ 200.
- `conv_solutions.csv` has wrong rows at D 24 and 27.
