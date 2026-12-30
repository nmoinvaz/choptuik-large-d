# #1326: does the echo average carry R? Report

**Verdict.** No. With the background cut to the mean of each series (H = 0) R is 0.24 to 0.32 for k = 2 to 10 where
0.94 to 0.97 is needed, and for pairs 2 to 4 of k = 6 it is 0.36 to 0.39 in rising order where the solved order falls
(0.687, 0.608, 0.560). The bar (|dR| ≤ 0.01 for k = 6 to 10 and the order of the pairs) is missed by 0.66 to 0.70 and on
the order; it was not changed. The closed curve's first tone has Im L 1.56 to 1.64 against 1.07 to 1.10, so steps 3 and
4 were not reached. *numerical evidence*. Branch `wip/i1326-avgpull`, tip dfa2aee67 (REPORT_avgpull.md is the commit after).

The H = 0 cut keeps the mean of each series. It is not the averaged equation of MODE_TONES (products averaged, second
order in the harmonics): the cut pencil has no root within 1.5 of that tone (2.1426 + 1.1678i), and the root the
continuation follows has growth 0.10. So this does not test that equation's R, which was not computed.

## Commits (title length ≤ 72)

    4d0723b2d 3db18f1e2 f4bc9fab9 a68bf3a62 40d790067 e88207da5 e22e6107a b6fbd8730 f10ea17d7 bef6cc1ea df2122218
    7e33659df 829c194a4 cdece9c78 76e7841eb dfa2aee67

Raw: `I1326-avgpull-dh370` of choptuik-large-d-raw2, commit a9c8545d (rounds r1 to r16, forecast.md, lane scripts, README).

## Commands (from the root, venv-1326k python; exit and decisive line)

| Command | Exit | Line |
|---|---|---|
| `pull_average.py check n6.txt` | 0 | H = all against pull_strength_terms.csv, Im a1 miss 4.4e-9 (bar 2e-5); every harmonic kept equals H = all, 0.0 |
| same with `--mutate=x1` | 1 | 1 FAILED |
| `pull_average.py bar` / `--mutate=all` | 0 / 1 | the table of R(H) − R(all); the mutation moves R(all) of k = 2 by 0.05 |
| `plot_pull_average.py --check` / `--mutate=data` | 0 / 1 | pull_average.svg is current |
| `pull_average.py terms` (r7) | 0 | term sum equals the harmonics' Im a1 to 7.2e-9 at worst; `--mutate=maskres` breaks it (r8) |
| `wrap_prose.py --since origin/main` | 0 | 0 of 397 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed, 56 results |
| `check_links.py` | 0 | 3362 links checked, 0 broken |
| `make_doc_index.py check` (after `write`) | 0 | check: pass |
| `check_la_sites.py` | 0 | 0 left, 0 stale exemptions |
| `check_csv_makers.py` | 0 | 1006 tracked CSVs: 904 named by a script |

`closed --mutate=dot2` exits 0 (it is a control that changes every Im L by about 1, not a check).

## What is in the note (notes/PULL_AVERAGE.md)

- R against H for k = 2 to 10 (blocks (80, 21), k = 2 (70, 21), k = 10 (96, 23)), compared with H = all of the same block.
  H = 12 is within 0.0095 of H = all and H = 16, 20 (k = 6) within 0.0008. H = 2 and 4 are not monotone (0.09 to 1.23).
- The term split at k = 6: `dw` carries 77% of the change in Im a1 from H = all to H = 0 (+31.9 of +41.6), as the
  difference of 190.9 and −221.6 (46.2 and −108.8 at H = all); `e2` carries 23%.
- The H = 0 root: 0.1011 + 1.2284i at (80, 21), converged in the block to 0.0011 in R between (70, 19) and (80, 21).
- The closed curve's first dot at k = 6, 10, 20 (1.558, 1.590, 1.641).
- The continuation bar: first value 0.02 (3db18f1e2), loosened to 0.04 (a68bf3a62) to keep the H = 0 track near 30
  steps. It guards against a jump to another root. At 0.01 (k = 6, (80, 21), H = 0, 2, 4, 8, 12) every root and R
  equals the 0.04 row to 9 digits and 5 digits (steps 42, 24, 7, 6, 6 against 34, 17, 6, 6, 6). Not rerun at 0.02 or at other k.
- Pairs 2 to 4 of k = 6 at H = all, 12, 8, 0.

## Not done

- Step 2: the first-order formula by hand and with sympy. H = 0 is far (R 0.26 against 0.94), so none was written.
  Nothing is *checked symbolically*. The reaction terms that need the harmonics are `dw`, then `e2`.
- Step 3's R and step 4: the closed curve fails at Im L₀ and gives no a₁.
- Pairs of k = 5 and 7. Pairs at H = 2 and 4. The answer for the averaged equation with products and second order.
- The block (80, 21) at k ≥ 7 has ω₀ off by about 1e-4 relative; R(all) of that block differs from the stored R by up
  to 0.010 (k = 9). All comparisons are within one block.
- (50, 15) at k = 6: the background does not converge (|F| 0.91), so no row.
- Forecasts: rounds r2 to r6, r8 and r9 had none written before them (the handover said forecast.md held r1 to r10).
  Results of those rounds are not scored against a forecast. r11 (steps: 42, 24, 7 against 60, 25, 10), r15 (time, H = 0
  growth of pairs 3 and 4) and r16 (R(0) 0.238 against 0.25 ± 0.01, Im L0 1.15 against 1.23 to 1.25) missed parts of their forecasts.
- Voided runs: r12 (inverse iteration), r4/sprite_n8 (wrong state, named wrongstate_n8 in the raw folder), r6 wrongblock and wrongroot k = 10.

## Wrong or odd in the notes

- Nothing found wrong in PULL_STRENGTH.md or MODE_TONES.md. MODE_TONES_FINITE_D.md line 81 (35% to 42% of the slope
  carried by the averaged model at finite D) is the same order as the H = 0 result and was not compared further.
- The k = 8 state of the sprite folder (sha c9f3a8154a61a162) has its period off by 5e-6; r6's file (3485ba5e36c2f090) is right.

## Proposed findings row (status: numerical evidence)

`#1326 pull_average: the echo mean of every background series (H = 0) gives R 0.24 to 0.32, pairs 2 to 4 of k = 6 0.36 to 0.39 in the wrong order; H >= 12 carries R to 0.01; the closed curve's first tone is 1.56 to 1.64 against 1.07 to 1.10. Not a test of the product-averaged MODE_TONES equation. Numerical evidence.`

## Proposed issue comment

Echo average and R (branch wip/i1326-avgpull, notes/PULL_AVERAGE.md, raw I1326-avgpull-dh370 in raw2). With the background
cut to the mean of each series, R is 0.24 to 0.32 at k = 2 to 10 (solved 0.97 to 0.94) and 0.36 to 0.39 for pairs 2 to 4
of k = 6, rising where the solved 0.69 > 0.61 > 0.56 falls. H = 12 keeps R to 0.01 of the full block; H = 2 and 4 are not
monotone. `dw` carries 77% of the change as a difference of two large parts. The closed curve's first tone has Im L
1.56 to 1.64 against 1.07 to 1.10, so R from the closed curve and finite z were not reached. The H = 0 cut is not the
product-averaged equation of MODE_TONES, whose R was not computed. The bar of 0.01 is missed by 0.66 to 0.70. *numerical evidence*.
