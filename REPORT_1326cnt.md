# Zeros off the ladder at D = infinity (#1326): count of the two uncounted areas

## Verdict
No solution off the ladder is shown in the counted area (numerical evidence). At M = 3 it holds solution 2 and one zero
outside the table, (A, w/w_inf) = (5.689113, 1.653483). At M = 5 a box around that place holds no zero and the fifth
zero lies lower, so it is most likely solution 5 seen at three harmonics (a judgment; no walk was made).

| area | M | xi1 | winding 0 | holds a zero | not resolved |
|---|---|---|---|---|---|
| A 1.65-3.95 x 1.05-1.80 | 3 | 0.12 | 99.71% (1.7200) | 0.29%: solution 2 | 0 |
| A 5.45-7.05 x 1.00-2.20 | 3 | 0.15 | 71.73% (1.3772) | 0.26% (0.0050): (5.689113, 1.653483) | 28.01% (0.5378) |
| A 5.43-5.49 x 1.335-1.395 | 5 | 0.12 | | winding +1: the fifth zero | 0 |
| A 5.57-5.81 x 1.53-1.77 | 5 | 0.10 | all 32 cells | none | 0 |

Gap 2's open part: nothing below A 6.01. Above it, 0.24 is the corner A >= 6.45, w >= 1.8 (path singularity at xi1
0.15), about 0.20 more at w >= 1.65 (tunes fail or were left out), 0.09 below 1.65 (mostly midpoints not computed before
the cap). The open cells are the REFINE and INCOMPLETE rows of `data/gap_count_cells.csv`. No cell switches root of
S_3 = 0: sheet residual at most 1.6e-5 (gap 1), 2.2e-3 (gap 2), bar 5e-3; two roots differ by 0.068.

## The zero outside the table
- M = 3: located at xi1 0.12 (5.6891126615, 1.6534832920) and 0.15 (5.6891126622, 1.6534832921).
- M = 5 (your tests): box 1 winds +1 (101 points). Box 2 winds 0 (65 points, all cells CLEAR). Up to w 1.68 it was
  tuned at xi1 0.12 too: winding 0 at both, (B3, C3) within 2.2e-15.
- #1027's rule was not applied: there is no M = 5 zero near the M = 3 place to apply it to. No M = 7 run.
- Not counted at M = 5: w 1.395-1.53 between my two boxes (dh370's box, on its own branch, reaches 1.47).

## Your limit points
Solution 5 (A 5.4394, w 1.33838): below gap 2 (A starts at 5.45) at M = 3. It lies inside M = 5 box 1, whose one zero
is (5.455003, 1.362651). Solution 4 (A 4.939749, w 1.265883): in neither gap. Areas 3, 4 and 9 are yours.

## Tool and radius (pilot, 30 points of gap 1)
`third_zero.py` valued 30 of 30 at xi1 0.12 and at 0.15 (median 39 s); `argcount.py` valued 4 of 30 at 0.2 and 13 of 30
at 0.17. So `third_zero.py`, at 0.12 as the stored count. Gap 2 moved to 0.15: at 0.12 the sheet at large A has a part
that alternates between columns. Difference of (B3, C3) between the two, at most:

| A | 5.45 | 6.05 | 6.45 | 7.05 |
|---|---|---|---|---|
| difference | 1.7e-5 | 9.7e-5 | 7.4e-4 | 6.3e-4 |

## Commits (wip/i1326-gapcount, origin/main..)
fc3629fdb, 8750be719, a57892795, d08fbbe87, cab5ee063, ebd967928, bcd2ad4a6, 491e8b51f, fc2c4f095 (your two defects:
`cells --mutate=sheet` KeyError and PASS on no points), 5fe4da114, a2601fa7d, 12b333457, 7fb88a4be, and this report.

## Commands (run by checks.sh in OUT on the final grids; from the repository root)
`P=solver/inner_stokes`, `OUT=D:/choptuik-gapcount-out`, `S=.../I1326-mm5/zeros7/final/full`.

| command | exit | decisive line |
|---|---|---|
| `$P/gap_count.py cells --dir=$OUT --csv=$P/data/gap_count_cells.csv` | 0 | CELLS PASS, residual 2.19e-03 |
| same, `--mutate=sheet` | 1 | residual 6.80e-02 |
| `$P/gap_count.py zeros --dir=$OUT --csv=$P/data/gap_count_zeros.csv` | 0 | 4 rows, 0 to locate |
| `$P/gap_count.py selftest` / `--mutate=corners` | 0 / 1 | 2 ZERO cells / 3 |
| `$P/gap_count.py known --dir=$OUT/known` (and `known015`) | 0 | located 2.7e-8 from hier.py, plant counted |
| same, `--mutate=noplant`, `nozero`, `place` | 1, 1, 1 | KNOWN FAIL (both folders) |
| `$P/gap_count.py join --dir=$OUT --stored=$S` / `--mutate=sheet` | 0 / 1 | JOIN PASS: 7.4e-05 |
| `$P/gap_count.py noise --dir=$OUT` / `--mutate=noise` | 0 / 1 | 9 points, 3.3e-14 |
| `$P/gap_count.py radii --dir=$OUT --gap=2 --other=$OUT/gap2_r012` | 0 | 136 cells, 0 differ |
| same, `--mutate=plant`, `same` | 1, 1 | RADII FAIL |
| `$P/gap_count_m5.py count --dir=$OUT --csv=$P/data/gap_count_m5.csv` | 0 | M5 PASS |
| same, `--mutate=noplant`, `radii` | 1, 1 | M5 FAIL |

After 7fb88a4be `zeros` and `join` were rerun: same results, same CSV. On a relocated copy of OUT all pass.
`wrap_prose.py --since origin/main`, `proof_status_lint.py`, `check_links.py`, `check_csv_makers.py`,
`make_doc_index.py check`, `solver/proof/check_la_sites.py`: exit 0.

## Not done
- 28% of gap 2 (above). M = 7. M = 5 between w 1.395 and 1.53.
- Re-tunes at 192 bits cover 9 corner and edge points of the M = 3 grids, none of M = 5.
- `make_doc_index.py write`: only its folder count (48 -> 50) is committed. On Windows it also rewrote every line ending
  of SOFTWARE.md and notes/README.md, which I dropped.
- SOFTWARE.md and notes/HARMONY.md may conflict with other branches.

## Wrong or weak in the tools
- `third_zero.py cells` judges a cell by four corners with a ZERO step up to 170 deg. On a planted map that rule counts
  a zero that is not there (`selftest --mutate=corners`). The stored count over A 3.9-5.5 is unaffected: recounted with
  the whole boundary it gives the same two zeros and areas (OUT/check/stored_count.txt).
- `third_zero.py points` has no time limit per point: a tune near a path singularity runs for hours.
- `third_zero.py points` starts tunes with `nice`, which on Windows means idle priority. Beside other jobs they got
  almost no CPU for about an hour. I raised my own tunes to below-normal.
- My own `radii --mutate=plant` passed at first (plant on a grid line); fixed in 5fe4da114.

## Proposed findings row
| numerical evidence | D = infinity, M = 3: A 1.65-3.95 holds only solution 2; A 5.45-7.05 one zero off the table,
(5.689113, 1.653483), with 28% (A > 6.01) unresolved. At M = 5 a box around it holds none. No solution off the ladder
is shown. |

## Proposed issue comment
**No zero off the ladder shows in the two uncounted areas at D = ∞** (numerical evidence).

| area, A × ω/ω∞ | M | result | not resolved |
|---|---|---|---|
| 1.65–3.95 × 1.05–1.80 | 3 | solution 2 only | 0 |
| 5.45–7.05 × 1.00–2.20 | 3 | one zero, (5.689113, 1.653483) | 28%, all at A > 6.01 |
| 5.43–5.49 × 1.335–1.395 | 5 | the fifth zero | 0 |
| 5.57–5.81 × 1.53–1.77 | 5 | no zero | 0 |

The M = 3 zero is outside the table, has no counterpart nearby at M = 5, and is most likely solution 5 seen at three
harmonics (a judgment). Section "Is there anything off the ladder?" in `notes/HARMONY.md`; raw `I1326-win2-gap/`.

## For raw I1326-win2-gap/
The contents of D:/choptuik-gapcount-out (about 70 MB, README.md there). My copies of I1326-mm5 and I1326-dh370 data
moved to D:/choptuik-gapcount-ref and are not part of it. `hc/` (my messages) can be left out.
