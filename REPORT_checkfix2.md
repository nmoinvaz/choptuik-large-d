# Check commands, second repair round, and a rerun of old rows (2027-01-01 22:30 UTC)

## Verdict

The nine old commands are repaired: seven rows pass, one now runs past the 300 s limit, and one row is gone.
Of 268 old rows rerun, seven changed. **Two of them are checks that now fail on origin/main** (2cf87887d),
while the table still says pass:

| command | was | now | commit |
|---|---|---|---|
| `python3 hp/plot_spacing.py check` | pass, miss 6.3e-3 | **FAIL**, miss 9.6e-2 at solution 6, D 5 (bound 1e-2) | `48a114a74` |
| `python3 plot_large_d_period.py --check` (solver/inner_conv) | pass, 469 dots | **FAIL**, 466 dots, stored picture differs | `15cdfa7eb` first |

Neither runs in CI. Nothing of part 2 is repaired and the table is not changed for it.

## Part 1: the repairs

Branch `wip/i1326-checkfix2`, from 5864814ec:

- `f3c1af6be` checks: split a command's argument that joins two raw paths
- `f429894d8` newmath: give wave_second's table of commands the script's path
- `1c95ae509` inner_conv: let the second cut review's selftest make its center (a code change, not only text)
- `f56b29568` notes: write seven check commands with the arguments they need
- `f13fd90a7` data: record the results of the rewritten check commands
- `bb3ce82d7` notes: rewrap the line on the product check's state

| script | the command now | result in the table | control |
|---|---|---|---|
| hp/plan_auto_gain.py | `planted --check data/plan_auto/planted.txt` | pass, 14.5 s | `--mutate n`: exit 1 |
| solver/complexd/cut_jump.py | `<raw I1232-dh370 inputs> /tmp/cut_jump --selftest` | pass, 1.1 s | in the selftest |
| solver/inner_conv/nk_box_second_table.py | `--parts=<raw I361-361d200> ... --check` | pass, 0.1 s | `--mutate=value`: exit 1 |
| solver/matter/ell_ddm.py | `check <raw I1025-mac state> 12 23 2.0 --blocks 0..11 --bar 1e-13` | pass, 181 s | `--mutate=lam` (blocks 0, 1): exit 1 |
| solver/matter/ell_eigs.py | `<same state> 12 23 2.0 --check --check_only` | pass, 297 s | `--mutate=step`: exit 1 |
| solver/rt/rt_dd.py (RT_FORMULATION 16.3) | `--check <raw I105-mac state>` | pass, 13 s | `--mutate=dropterm`, `dxentry`: exit 1 |
| solver/newmath/wave_second.py | `python3 solver/newmath/wave_second.py check --out=...` | pass, 219 s | not rerun: only the path changed |
| solver/inner_conv/cut_second_review_check.py | `selftest --dir /tmp/nk_cut_second` | not run here: time limit | 22 of 22 as wanted, exits in the log |
| solver/inner_conv/faulty_copies_89.py | none: it only mentioned another script's flag | row gone | |

- The cut review's selftest passes in full without the limit: exit 0, 2483 s. Its two `kcheck` runs take 1000 s and 1062 s.
- The reader needed a fix for `a:b:3` arguments. `check_commands.py selftest` exits 0, and each of its 11 mutations exits 1,
  including the new `--mutate=onepath` (2 failures).
- `verify.py` (table against collection) shows the same 13 differences as before this branch.

Seen on the way, not repaired:

- `ell_ddm.py check` with all blocks **fails** on that state at λ 2.0: 2.47e-12 against 1e-12, from block 12 alone.
  Blocks 0-11 are at most 6.7e-15. The docstring now says to name the blocks.
- `ell_eigs.py` needs 241 to 297 s, so a busier machine may record a time limit.
- `wave_second.py check` rewrites 17 lines of its tracked CSV on each run.
- proof/A_all_box_second.md:837 still records a fail. It is a step of a recipe whose earlier lines make its inputs.

## Part 2: 268 of the rows run once

One process, 300 s of CPU and 2 GiB for each command's whole tree, tree at 5864814ec. Both controls were right.

The count differs from the task's 803: at 5864814ec the table has 877 rows, 659 with a result, 585 of them run once
(74 more than once, 218 left out). I took 268, a third of 803. All 268 were first run in `a5c896444`, so "oldest" is a
tie that I broke by table order. 317 rows run once were not rerun.

The other five changed rows:

| command | was | now | commit |
|---|---|---|---|
| `check_terms.py --selftest` | 41 words | 45 words | `7eedb3d5b` |
| `hp/checks_partial.py --selftest` | 134 of 136 ran, 3295 items | 136 ran, 3315 items | already so at `a5c896444`: an ImportError in the old run; git log does not tell |
| `make_findings.py check` | 1303 rows | 1387 rows | findings commits, last `42143b921` |
| `make_findings.py check --mutate=stale` | 1303 rows | 1387 rows | same |
| `euler_nonradial_checks.py selftest` | pass | cut off at 300 s | none: uncapped it passes at 304 s, same last line |

Not changes: `complex_amp.py --M=3 --mutate=conj check` was cut off once at 298 s and repeats its stored line at 275 s.
`raw_sources.py check` differs only in the path it prints. Three lines differ only in a clock time. Three time-limit rows
exit -9 instead of 124 because my limit acts on CPU before the runner's wall limit.

The two failures:

- **plot_spacing.** It passes at `48a114a74~1` and fails at `48a114a74`, which put the flow periods of solutions 4 and 6
  into hp/data/solutions_all_D.csv. Solution 6 now has points at D 4, 4.5, 5, 6, 7 below the dense ones. I did not find
  out whether a value is wrong or the leave-one-out bound does not suit points that far apart.
- **plot_large_d_period.** It passes at `a2d9e66b6` and fails at `15cdfa7eb`, which changed both input tables without
  redrawing data/large_d_period.svg. Later commits moved the count to 467 and 466. The recorded pass was already stale
  when `a5c896444` landed. `python3 plot_large_d_period.py` would redraw it; I did not run that.

## Repository checks (tree at f13fd90a7; the wrap and link checks again after bb3ce82d7)

| command | exit | decisive line |
|---|---|---|
| `wrap_prose.py --since 5864814ec` | 1, then 0 | 0 of 489 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 59 results in the reference |
| `check_links.py` | 0 | 5034 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `solver/proof/check_la_sites.py` | 0 | 0 left, 0 stale exemptions, 0 false premises |
| `check_csv_makers.py` | 0 | 1594 tracked CSVs: 1495 named by a script, 181 covered by the registry |
| `check_numbers.py --selftest` | 0 | 0 items differ from the natural run when every check starts at 100 digits |

`git merge-tree` with origin/main 2cf87887d merges without conflict.

## Also

- For a short time three processes ran, not two: table checks and the reader's selftest beside the rerun and a follow-up.
- relations.csv ids: none.

## Proposed findings row

> numerical evidence: on origin/main 2cf87887d two checks recorded as passing fail: hp/plot_spacing.py check (miss 9.6e-2
> at solution 6, D 5, bound 1e-2; since 48a114a74) and plot_large_d_period.py --check (466 dots, stored picture differs;
> since 15cdfa7eb). Neither runs in CI.

## Proposed issue comment (#1326)

> Nine more check commands now run as written. A rerun of 268 old table rows found two checks that fail on main:
> `hp/plot_spacing.py check` since 48a114a74, and `solver/inner_conv/plot_large_d_period.py --check` since 15cdfa7eb.
