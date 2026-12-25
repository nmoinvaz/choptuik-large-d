# 361msdd: solutions 3, 4 and 5 at D = infinity in double-double (surface-laptop-4)

Numerical evidence, not a certificate.

## Verdict

**Solution 3 has 7 eigenvalues with Re >= -0.1, and meets the bar at all three blocks**: 0, 1, 2 and the pairs
2.167013 +- 1.149527 i and 2.757804 +- 2.280365 i. At (80, 45) 0, 1, 2 are within 4.6e-9. Between (60, 45) and
(80, 45) nothing above the line moves by more than 3.2e-8 (a spread between blocks). The float64 list, the refined list
and the winding all give 7 at each block, and a missing eigenvalue would show as a winding above the refined count.
The winding is not a bound: a turn faster than its pieces resolve would pass unseen.

**Solution 4 has a center and no count. Solution 5 has no center.**

## The walk's fault

The first version of my winding count could read a turn of 4 pi across one step as zero. Solution 4 at (60, 31) read 4
where the refined list had 16, and the two-scaling noise test passed (4.5e-2). A walk with many pieces reads 16.0000.
The sides now start cut in 48 pieces (5f90ff62a). `mode_dd.py walk` plants the case: exit 0 with 16 of 16, and exit 1
with 0 of 16 under `--mutate=coarse`. Every count below is from a run on the fixed walk.

## Counts, on the fixed walk

| solution | block | walk count | refined right of -0.1 | pieces | points | 0, 1, 2 within | exit |
|---|---|---|---|---|---|---|---|
| 1 | (40, 21) | 3 | 3 | 48 | 203 | 3.6e-15 | 0 |
| 1 | (60, 31) | 3 | 3 | 48 | 225 | 3.0e-24 | 0 |
| 3 | (60, 31) | 7 | 7 | 48 | 309 | 1.2e-7 | 0 |
| 3 | (60, 45) | 7 | 7 | 48 | 277 | 2.8e-8 | 0 |
| 3 | (80, 45) | 7 | 7 | 48 | 361 | 4.6e-9 | 0 |
| 4 | (60, 31) | 16 | 16 | 48 | 413 | 1.34 (fails) | 1 |

"Pieces" is the number the top and line sides start cut in. Solution 3's (80, 45) takes 92 min and 3.2 GB.

## Commits (branch wip/i361-modes-dd, from a9232d5f1)

    f84e189ed mode_second: add --prec=dd to refine eigenvalues in double-double (#361)
    d0b4c5899 mode_dd: count at a second radial scaling and compare two (#361)
    434f48dbc nk_point: add --trace; mode_dd: find left eigenvalues by inverse iteration
    a1d916e90 nk_point: add --fresh and --damp to the Newton iteration (#361)
    ebb74b136 mode_dd: seed left starts from a smaller block and free memory
    fe6066029 nk_point: add --tj; modes_all_csv: add the double-double runs (#361)
    c0df7da16 SOFTWARE: count mode_dd.py among solver/inner_conv's files
    5f90ff62a mode_dd: cut the contour finely and check the walk on a plant (#361)
    66c858d20 A_all_modes_second: solution 3 in double-double, centers of 4 and 5 (#361)
    b5d433324 A_all_modes_second: wrap a long line
    7b2a0ae9b mode_dd: add --entries=f64 to measure the entries' rounding alone
    48f1a777b A_all_modes_second: add solution 4's float64 block at (60, 45)
    adf8d1adc inner_conv: table and figure of the modes with the double-double runs
    58597a57c A_all_modes_second: name the option behind the entries' figure

The last commit after these is this report alone.

## Commands, exit codes, decisive lines

The job lines are in the raw folder's `runs.tsv` and `logs/`; the documented commands are in the note.

| command (all `mode_second.py ... spectrum --prec=dd` unless named) | exit | decisive line |
|---|---|---|
| s3 (60,31), (60,45), (80,45) | 0 | `winding 7.0000` at each |
| s3 (60,31) `--mutate=f64` | 1 | errors 3.8e-5, 3.4e-6, 1.7e-6 |
| s3 (60,31) `--entries=f64` | 0 | errors 4.3e-7, 7.7e-8, 9.4e-9 |
| s1 (40,21) `--full=0` | 0 | full solve differs by 5.2e-23 |
| s1 (40,21) `--plant=0.5+1j --claim=4` | 0 | planted value found 2.5e-16 away |
| the same, `--mutate=plant` | 1 | nearest 1.1 away |
| s1 (40,21) `--mutate=omega`, `scale`, `drop`, `line`, `lost` | 1 each | `FAIL` |
| `mode_dd.py walk` | 0 | 16 of 16 planted |
| `mode_dd.py walk --mutate=coarse` | 1 | 0 of 16 planted |
| s4 (60,31) | 1 | `winding 16.0000`; errors 1.34, 0.34, 0.063 |
| s4 (60,45), float64 | 1 | errors 0.53, 0.60, 0.68 |
| `nk_point.py` s4 `--fresh=1` | 0 | |F| 5.9e-12 |
| `mode_second.py s4.json check --direct` | 0 | center residual 1.0e-12 |
| `modes_all_csv.py DIR DIR_DD`, then `--check` | 0, 0 | `PASS` |
| the same, `--mutate=count`, `mode`, `stable`, `ddcount`, `ddmode`, `ddstable` | 1 each | `FAIL` |
| `wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py` | 0 each | |
| `make_doc_index.py write`, `check`; `check_la_sites.py`; `check_csv_makers.py` | 0 each | |
| `check_numbers.py --selftest` | 1 | `quadform_cut_compare 133 of 134 pass` (`cut_compare.json`; the branch changes neither it nor the table; not run on the base) |

## Step 3: why 4 and 5 did not converge

- nk_point inverted the block once, at the start. With `--fresh=1` solution 4 converges at (80, 41): |F| 5.9e-12,
  Delta 1.29861420658. `check --direct` exits 0, center residual 1.0e-12.
- Solution 5 has no center. Not the inverse's rounding (`--tj` 1 and 0.85 give the same first iterate), not the block's
  matrix (`diag_lin.py`: the linearization error falls with the step to 3e-5), not the phase condition.
- Measured for 5: |X F| / |F| on the block 1.2e5 (solution 3: 1.2); the linearization holds for steps below about 3e-5,
  and Newton asks for 0.29. The start's residual is at harmonics 20 to 39. A conv start at M = 33 lowers |F| eightfold
  and does not reach the basin.
- The default path of nk_point is unchanged: the rebuilt center/s3.json is byte for byte the stored one.

## Solution 4's count: open

At (60, 31) the block has 16 eigenvalues right of the line, but 0, 1, 2 are 1.34, 0.34 and 0.063 from the nearest.
`--prec=dd` exits 1. The cause is not shown. Larger blocks were not run in double-double.

## Not done

- A count for solution 4 and a center for solution 5.
- Blocks larger than (60, 31) for solution 4.
- Left of the line nothing is counted; solution 3's next pair moves by 1.4e-3 between (60, 45) and (80, 45).

## Wrong in the notes, or not as the task expected

1. The section on solutions 3 to 5 gave float64's floor on 0, 1, 2 as the componentwise condition number times 2^-53,
   3e-4. With the entries alone rounded to float64 (`--entries=f64`) they are within 4.3e-7 at (60, 31), against 1.2e-7
   with double-double entries. The loss is in the float64 residual and solve. The task expected the rounding of the
   entries to lose it; at this block it does not take them past the bar. I rewrote the sentence.
2. The same section left the fourth solution's missing center unexplained, beside its large condition number. The cause
   was the inverse formed once. Its remark that conditioning alone does not explain solution 5 holds.

## Machine

- One thread a process, at most 2 processes, below normal priority. hpkernel was not built or changed.
- The sum of the two runs' peaks passed the 4 GB limit twice: the M = 33 lift (1.75 GB) beside (80, 45) (about 3.0 GB)
  for about a minute, and a center run (1.2 GB) beside (60, 45) (2.9 GB).
- Raw output: I361-modesdd-surface/ in the raw-data repository, at commit 6b207b761.

## Proposed findings row

Numerical evidence (#361): at D = ∞ echoing solution 3 has 7 eigenvalues with Re λ ≥ −0.1 (0, 1, 2, 2.167013±1.149527i, 2.757804±2.280365i), resolved in double-double at three blocks. Solution 4 now has a center but no count; solution 5 has none. A determinant walk that only tests that two half-steps add up misses a 4π turn: 16 eigenvalues read as 4.

## Proposed issue comment

> Solution 3 at D = ∞ has seven eigenvalues with Re λ ≥ −0.1: 0, 1, 2, 2.167013 ± 1.149527 i and 2.757804 ± 2.280365 i. Numerical evidence, not a certificate. In double-double the count holds at (60, 31), (60, 45) and (80, 45), with 0, 1, 2 within 4.6e-9 at the largest.
>
> Solution 4 now has a center (`nk_point.py --fresh=1`), but its (60, 31) block does not hold 0, 1, 2, so its count is open. Solution 5 has no center: from its start the linearization holds only for steps below about 3e-5, and Newton asks for 0.29.
>
> Branch `wip/i361-modes-dd`; raw folder `I361-modesdd-surface/`.
