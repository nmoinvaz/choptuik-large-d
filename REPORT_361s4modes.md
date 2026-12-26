# #361, second task: the two open counts (t5c, surface-laptop-4)

## Verdict

Both counts are settled, as numerical evidence.

- **Fourth: 9 eigenvalues** with Re λ ≥ -0.1, so 7 growing modes besides the shifts 0 and 1: 0, 1, 2, 2.139273 ± 1.126087i,
  2.720351 ± 2.227643i, 3.290424 ± 3.345052i. Walk on (96, 31): 9.000000, and 2.000000 between -0.1 and 1.2.
- **Fifth: 11 eigenvalues**, so 9 growing: 0, 1, 2, 2.118374 ± 1.109976i, 2.692783 ± 2.192350i, 3.253125 ± 3.285374i,
  3.814531 ± 4.390660i. Walk on (116, 31): 11.000000.

Both match the forecasts of 9 and 11. Each walk is on one block; the part beyond the block is not bounded.

## The walks

A walk counts if no step turns by 0.7 rad or more (a quarter turn is 1.57) and the radial scalings 0.7 and 0.85 agree
within 0.01 at every point. Every run below meets both.

| walk | block | pieces | winding | largest step (rad) | scalings differ by at most | counts | s |
|---|---|---|---|---|---|---|---|
| s3_J60_M31 -0.1 to 1.2 | (60, 31) | 48 | 2.000000 | 0.697 | 1.1e-10 | yes | 856 |
| s4_J96_M31 -0.1 to 1.2 | (96, 31) | 48 | 2.000000 | 0.698 | 2.3e-10 | yes | 1976 |
| s4_J96_M31 -0.1 to norm | (96, 31) | 48 | 9.000000 | 0.654 | 2.3e-10 | yes | 2719 |
| s4_J96_M31 -0.1 to norm | (96, 31) | 96 | 9.000000 | 0.617 | 2.3e-10 | yes | 7569 |
| s5_J116_M31 -0.1 to norm | (116, 31) | 48 | 11.000000 | 0.681 | 3.0e-10 | yes | 5823 |
| s5_J116_M31 -0.1 to norm | (116, 31) | 96 | 11.000000 | 0.669 | 4.0e-10 | yes | 5546 |
| s3_J60_M31 -0.1 to norm | (60, 31) | 48 | 7.000000 | 0.697 | 8.8e-11 | yes | 374 |

The solution 3 rows are the controls against its known counts.

**One thing those two criteria miss.** From 4 pieces a side the walk takes every step and returns -2 for solution 3 at
(30, 15), where 48 pieces give 2: a turn of a whole circle between two samples looks like none. So each count was
repeated from 96 pieces a side, and it equals the list refined one eigenvalue at a time. The step rule written in
`notes/SECOND_PROGRAM.md` also looks only at sampled turns, so in principle it shares this.

## The fifth's 0, 1, 2 (errors after inverse iteration with the double-double factorization)

| (J, M) | 0 | 1 | 2 | peak GB |
|---|---|---|---|---|
| (116, 31) | 5.3e-09 | 2.7e-09 | 5.6e-10 | 4.64 |
| (124, 31) | 5.3e-09 | 2.7e-09 | 5.6e-10 | 5.30 |
| (120, 35) | 6.3e-11 | 2.2e-11 | 3.4e-12 | 6.00 |
| (116, 39) | 7.6e-13 | 2.8e-13 | 3.3e-14 | 6.70 |

Under 1e-9 on two blocks: (120, 35) and (116, 39). (116, 31), the walk's block, misses it for 0 and 1. The harmonics
limit, not the powers. The four pairs differ by at most 3.1e-12 between the two good blocks and 3.7e-10 from (116, 31).

## What was built

- `mode_hlu_dd.cpp`: the block LU in complex double-double, in C++ (AVX-512, with a scalar path). This is not one of
  your three routes: multidouble has no complex LU or product, and its `dd_matmul` gave about 0.25 G multiply-adds a
  second. It needs a C++ compiler on first use. MinGW needed `-Wa,-muse-unaligned-vector-move` (GCC bug 54412).
- `mode_walk_dd.py`: the walk, one file a segment, `--reuse`, `--pieces`. `mode_dd.py --factor=dd`.
- `modes_all_csv.py` reads the new walks; the note, table and figure give 9 and 11 as resolved.

One factorization took 7.6 to 8.3 s at (96, 31) and 10.8 to 11.9 s at (116, 31) on a free thread. Full walks were
forecast under 1 h each, so both ran whole. Solution 4 took 33 min (the rectangle) and then 45, solution 5 took 97, on 3
processes beside other agents' work.

## Commits (branch wip/i361-modes-s4s5, on fe1d615cd)

    35d7f5f14 mode_hlu: factor the block in complex double-double too (#361)
    0e0b1f145 mode_hlu: keep spilled AVX registers unaligned under MinGW (#361)
    80b6524ad mode_walk_dd: take the points another rectangle already computed (#361)
    d0b08dab2 mode_walk_dd: let a walk start from more pieces (#361)
    fdd969743 modes_all_csv: count the fourth and fifth by their walks (#361)
    95badc780 A_all_modes_second: count the modes of the fourth and fifth (#361)
    7734f8b1a A_all_modes_second: add the double-double controls on the third (#361)

The commit after these adds `REPORT_361s4modes.md`, a copy of this file: drop it.

Raw output: choptuik-large-d-raw, folder `I361-361s4modes`, commit 34b7efae4.

## Commands, exit codes, decisive lines

The note's commands list the runs. `runs.tsv` has every run with its time, peak memory and exit.

| command or run | exit | decisive line |
|---|---|---|
| `mode_hlu.py check` (g++, clang++) | 0 | PASS: largest difference over its limit 3.2e-02 |
| `mode_hlu.py check --mutate=fill` | 1 | FAIL: largest difference over its limit 1.8e+23 |
| `mode_hlu.py check --mutate=pivot` | 1 | FAIL: largest difference over its limit 3.7e+11 |
| the same three with the kernel built without AVX-512 (`dd/scalar_check.py`) | 0, 1, 1 | same PASS and FAIL lines |
| `mode_walk_dd.py` on solution 3 (60, 31), whole line, `--claim=7` | 0 | winding 7.000000 |
| solution 3 (60, 31), `--factor=dd` against the dense run | 0 | 7 values, farthest 2.0e-19 |
| `mode_walk_dd.py` on solution 3 (30, 15), `--claim=2` | 0 | winding 2.000000 |
| the same, `--mutate=scale` | 1 | scalings differ by up to 4.6e-01: not a count |
| the same, `--mutate=coarse` | 1 | winding -2.000000 |
| the same, `--claim=3` | 1 | winding 2.000000, FAIL |
| `modes_all_csv.py`, and `--check` | 0 | PASS |
| `modes_all_csv.py --mutate=` count, mode, stable, ddcount, ddmode, ddstable, walk, full | 1 | FAIL, each |
| the note's two walk commands for the fourth, on a copy of the raw folder | 0 | 2.000000 and 9.000000 |

Repository checks, all exit 0: `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`,
`make_doc_index.py check`, `check_csv_makers.py`, `solver/proof/check_la_sites.py`.

## Not done

- No walk on a second block: each count's second block is a list, not a walk.
- The kernel, the walk and the table's new checks have no independent review.
- The note's `--pieces=96` commands were not rerun from the raw folder (the runs themselves reused points).
- The kernel's `fill` and `pivot` mutations were run through `mode_hlu.py check`, not through a walk.

## Limits passed

- (116, 39) peaked at 6.70 GB, above the first task's 6 GB. 16.8 GB was free.
- At 03:54 UTC five of my threads ran for some seconds. I stopped the job and queued it again.

## Wrong or stale in the notes

- FINDINGS F1002 says "The fourth's count is open, the fifth has no center": both are stale.
- FINDINGS F1072 says the fifth is "without a settled winding number": (116, 31) now gives 11.000000.
- `proof/A_all_modes_second.md` on main still has the fifth as not counted; the branch rewrites it.

## Proposed findings row (status: numerical evidence)

At D = infinity the fourth echoing solution has 9 eigenvalues with Re lambda >= -0.1 and the fifth 11, so 7 and 9
growing modes besides the shifts 0 and 1. Winding of the determinant in double-double on blocks (96,31) and (116,31),
the same from 48 and 96 pieces a side, and equal to the refined list. The part beyond the block is not bounded.

## Proposed issue comment

The fourth echoing solution at D = ∞ has 9 eigenvalues with Re λ ≥ −0.1 and the fifth 11: the shifts 0 and 1, and 7
and 9 growing modes. Both are winding counts with the block's determinant in double-double, repeated from a start twice
as fine and matched by inverse iteration. Numerical evidence: the part beyond the block is not bounded.
