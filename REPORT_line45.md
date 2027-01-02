# Report: line45, fields between solutions 4 and 5 at D 4

All numbers here are computed by scripts in this task's folders (status word: *numerical evidence*).

## Verdict

Not done to the end. The walk up from solution 4 gave 6 fields with two readings each, 0.207 of a turn (h 7.506 to 7.882),
never back, core over tails 1.00 to 1.03. The turn to solution 5 (h 9.344) is missing: the two readings part by more than
5 % from h 7.9, and solution 5 does not close in float64 (first Newton step 0.067, against 3e-5 at solution 4), so no walk
came down from it and the walks did not meet.

## Commits (branch `wip/i1326-line45`, tip at the time of writing 27949d60e, before this report's commit)

| Commit | What |
|---|---|
| 916331f2b | rest_held: `flow_file`, `start FLOW.txt OUT.pkl` reads a flow_period state onto the Python grids |
| fd6922fcc | rest_held: `--bar=B` and `--verbose=1` for the Newton solve (default unchanged, 3e-5) |
| 6814589d4 | rest_held: 6 rows of pair 4-5 in rest_held.csv (walk `line45r1`) |
| 27949d60e | notes: one paragraph in REST_LENGTH.md section 7 |

Raw folder `I1326-line45-dh170` of choptuik-large-d-raw3, commit 5a4a38f (logs, states, jsonl, scripts, forecast with score).
The resid mutation log `r1/resid_mutate_h.log` was written after that commit and is pushed with this report.

## Commands and exit codes

| Command (from the worktree root) | Exit | Decisive line |
|---|---|---|
| `rest_held.py line` | 0 | PASS 4-5: 6 fields, 2 left out, 0.207 of a turn (not the whole way), never back, size 1.00 to 1.03 |
| `rest_held.py line --mutate=sign` | 1 | fires |
| `rest_held.py line --mutate=mass` | 1 | fires |
| `rest_held.py plot --check` | 0 | the picture is that of the table (pair 4-5 is not drawn; P030 is not in scope) |
| `rest_held.py plotwave --check` | 0 | |
| `resid.py` on solution 4 / 5 flow states | 0 | closure residual 2.3e-8 / 5.6e-8 (`r1/resid.log`) |
| `MUTATE=h resid.py` (h scaled by 1.03) | 0 | residual 0.082: the control of the reader fires (`r1/resid_mutate_h.log`) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 526 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | |
| `check_links.py` | 0 | 5357 links, 0 broken |
| `make_doc_index.py check` (and `write`, no change) | 0 | check: pass |
| `check_csv_makers.py` | 0 | 1753 tracked CSVs, 1653 named by a script |
| `check_la_sites.py` (solver/proof) | 0 | 3638 sites |

The reader `flow_file` has no `--mutate` flag. Its control is `resid.py`: the flow solver's own states read back with
residual 2.3e-8 and 5.6e-8, and the same read with h scaled by 1.03 gives 0.082.

## Walk (`--push=14,27 --second=19,37`, steps 0.06, 26 pieces)

| h | A | core/tails | turn | second reading off, % of tails | |
|---|---|---|---|---|---|
| 7.5058 | 7.6902 | 1.004 | 0.000 | 0.13 | start (solution 4); dropped, an older row exists |
| 7.5489 | 7.7319 | 1.001 | −0.023 | 0.3 | kept |
| 7.5921 | 7.7736 | 1.003 | −0.046 | 0.8 | kept |
| 7.6461 | 7.8257 | 1.011 | −0.076 | 1.2 | kept |
| 7.7135 | 7.8908 | 1.001 | −0.112 | 1.9 | kept |
| 7.7978 | 7.9722 | 1.002 | −0.158 | no second reading (4 its) | left out |
| 7.8822 | 8.0535 | 1.030 | −0.207 | 4.9 | kept |
| 7.9876 | 8.1553 | 1.006 | −0.265 | 8.5 | left out |

The ± in "second reading off" is the spread between two choices of push pair, not an enclosure.

## Forecast score (forecast.md)

One turn: untested (0.207 reached). Size 0.96 to 1.03: held. Readings 2 to 5 % until h 8.9: missed, 5 % at h 7.9.
Double precision ends at h 8.9 ± 0.4: missed, about 7.9. Time 1 to 4 min per field: missed, 3 to 15 min with the second reading.

## Where the digits go (step 3), no program written

Closing matrix of the multiple-shooting system (size 7362 at solution 4, 8255 at solution 5), 1-norm condition by `dgecon`
from its LU (`r1/cond.log`, `cond2.log`):

| | cond1 | smallest pivot | decades lost |
|---|---|---|---|
| solution 4 | 7.65e15 | 4.1e-9 | 8.4 |
| solution 5 | 5.31e18 | 7.2e-12 | 11.1 |

The smallest pivots are in the last rows: the last piece, which closes into the first, and the two push columns. The
largest entry of each piece's block is 1.4 to 3.2, so no single piece loses digits. The loss is in the closing elimination.
The ratio 700 over Δh 1.84 is about e^(3.56 Δh).

What would have to be in double-double: the assembly of the closing matrix (`Flow.evolve`, `Flow.tangent`, the regrid
matrices) and its LU solve and residual. About 1e-14 would remain at cond 5e18. A dense double-double LU of 8255 is about
4e12 operations, so it must use the block structure, as `flow_period` (Rust) already does. Asking t5: may I write it?

## Not done

- Walk down from solution 5 (does not close in float64).
- Step 5, solutions 5 to 6: the same limit applies, not tried.
- `rest_held.svg` does not draw pair 4-5.

## Deviations and things wrong in the notes

- The task assumed a state of solution 5 readable by `rest_held.py`. Only flow_period `.txt` states exist, so I added
  `flow_file`.
- NEXT.md's "h 7.4979 / A 7.6691" (REST_LENGTH.md line 314) is a predicted zero. Solution 4 is h 7.50576, A 7.69024
  (`SOLVED[4]`). The field "h 7.599" of NEXT.md is not in the table.
- A failed field is retried silently with halved steps, about 28 min each. `--verbose=1` shows it. Newton had converged
  at 6.7e-9 with a step floor of 3.1e-5, just above the bar 3e-5; `--bar` fixes that.
- My first row at h 7.5058 differed in digits from an existing row and made `line` FAIL (turn back by 0.0011). Dropped.

## relations.csv

R098 (one turn per solution; at D 4 the last two add 0.983 and 0.984): the walk is consistent with it, 0.207 turn over
0.38 of the way in h, but does not test the last step. R108 is not touched. No new row.

## Proposed findings row

`F685`, numerical evidence: At D 4 the held fields from solution 4 upward turn by −0.207 at h 7.88 with core over tails
1.00 to 1.03, never back. The two readings part by 4.9 % there and 8.5 % at h 7.99. The closing matrix has cond1 7.7e15
at solution 4 and 5.3e18 at solution 5, so float64 does not close solution 5. The turn to h 9.34 needs double-double.

## Proposed issue comment

Fields from solution 4 to 5 at D 4, branch `wip/i1326-line45`: 6 fields with two readings, 0.207 turn to h 7.88, core over
tails 1.00 to 1.03, readings 0.3 to 4.9 % apart; h 7.80 and 7.99 left out. Solution 5 does not close in float64 (cond1
5.3e18, first Newton step 0.067), so the walks did not meet. Going on needs the closing elimination and the piece
evolution in double-double; waiting for a yes before writing it.
