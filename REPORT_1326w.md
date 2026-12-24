# The third zero of S1 and the third echoing solution (#1326)

## Verdict

**SAME ZERO.** At 23 coefficients (K 45), differential approximants put a real zero of S1 at w = 1.18690 +- 0.00082,
A = 4.3651 +- 0.0021. The solves' limit is w = 1.186670, A = 4.365166. The differences are +0.00023 and -0.00009.
Each +- is the spread over approximant choices (dw, and half the range of Re x1), not an error bound.

The plain estimator of the task (lapl.py's quadratic sums) **decides nothing** at any order: its envelope never closes
(half-range of Im x1 0.45 at w 1.19, 23 coefficients). The verdict rests on an estimator changed after that was seen.

| coefficients | w* | +- | A | verdict |
|---|---|---|---|---|
| 17 to 19 | 1.1803, 1.1842, 1.1845 | not defined | | decides nothing |
| 20 | 1.18519 | 0.0022 | 4.36613 | same |
| 21 | 1.18555 | 0.0025 | 4.36662 | same |
| 22 | 1.18695 | 0.0016 | 4.36512 | same |
| 23 | 1.18690 | 0.0008 | 4.36507 | same |

All four starts x0 (19, 18.7, 19.3, 19.6) give the same numbers from 20 coefficients on. The first-order inhomogeneous
approximants (set da1) give 1.18710 +- 0.0018 at 23.

S1 at 23 coefficients is not the 7-harmonic zero (1.185592, 4.359122): +0.0013 in w, +0.0059 in A, both outside the
spread.

## What to weigh

- **The estimator changed after a result was known.** The plain sums at 17 coefficients (no crossing) had been read
  when differential approximants were written. They were developed and tested on planted families before they read any
  data at 1.18 to 1.20 (criteria in forecast.md, 22:12 on the 23rd). The stored data at 1.10 were used while developing.
- **Which orders count.** By the stored families, 20 and 27 counted (23 failed one arc seed, 9/10). Before K 41 I wrote
  that at K 45 the refitted families decide 23.
- **One planted start was changed after a failure.** The Kummer family refitted to 23 coefficients failed "outside"
  0/10 from x0 19.6: its zero had moved to 18.6, over 1.5 from the start at w 1.18, so rule Z rejected everything. From
  the data's start 19+0.1i it passes 10/10 inside and outside. Both runs are in the table. If you reject the rerun, the
  number to quote is 20 coefficients (w 1.1852 +- 0.0022), with the same verdict.
- **One mutation is weak.** Noise 1e-6 passes all three seeds on the Kummer refit at 20 coefficients and two of three at
  23 (one failure, so the run exits 1). It fails every seed on the other two families.
- **Early reads.** sigma_0..sigma_2 at 1.18 and 1.20 and sigma_0..sigma_6 at 1.19 before 15:05, and one log line with
  sigma_11 at 1.19 at 16:26. No zero was computed from them. During the K 45 run I read HARMONY.md's "A third zero?"
  passage (the 7-harmonic values).

## Planted truth at 23 coefficients, differential approximants

Families refitted to the data, zero planted at 1.187 (inside) and 1.23 (outside), ten seeds, noise 1e-12.

| family | inside | outside | max err w | max err A | wshift 0.005 | noise 1e-6 |
|---|---|---|---|---|---|---|
| Kummer (x0 19) | 10/10 | 10/10 | 4.8e-6 | 1.1e-5 | 0/3 | 2/3 |
| arc | 10/10 | 10/10 | 1.5e-4 | 1.1e-4 | 0/3 | 0/3 |
| arc, not D-finite | 10/10 | 10/10 | 1.7e-4 | 8.4e-4 | 0/3 | 0/3 |

## The steps

1. `third_zero.py` reproduces second_zero.py: 144 numbers, difference 0, w* 1.09884 (1.09873 to 1.09894).
2. The third zero on the stored nodes, 23 coefficients: 18.08+1.33i, 18.17+1.21i, 18.29+1.08i at w 1.09, 1.10, 1.11.
   Forecast for w 1.19: half-range of Im x1 0.41 at 23 coefficients (w spread 0.033) and 0.34 at 27 (0.027). Observed at
   23: 0.45. The Re half-range was forecast 0.25 and came out 0.095. 27 is not scored.
3. Planted, plain estimator, stored families: passes of 10 at 17/20/23/27 coefficients: Kummer 0/6/10/10, arc 0/0/9/10,
   outside 10/10 throughout, mutations fail. It passes only at 27. Differential: Kummer 10 at all four; arc (in/out)
   8/7, 10/10, 9/10, 10/10; non-D-finite 2/10, 10/10, 10/10, 10/10.
4. K 33, 39 and 45 done. The refitted families miss the data by 6e-5 to 1.3e-4 (arc) and 2e-3 to 1.1e-2 (Kummer) in
   log sigma, and cross at 1.19 to 1.26. They are test families, not estimates.
5. Above.
6. The fourth zero: not usably seen. Stored nodes 1.09 to 1.11 at 23 coefficients admit 3 to 17 of 52 plain sums, and
   the median moves with the start (21.4+4.0i or 21.4+1.8i). Planted (arc family, zero at w 1.27, x 24.2, nodes 1.26,
   1.27, 1.28): 0/3 at 23 and 29 coefficients, 3/3 at 35 (w err 1e-3) and 41 (5e-5). **Proposal:** nodes 1.26, 1.27,
   1.28 with K >= 69. The times at K 39 and 45 grow as K^3.3, so K 69 is about 80 h on desktop-pc (memory not
   estimated). Try differential approximants on the planted fourth zero first: they may need far fewer coefficients.

## Commits (branch wip/i1326-s1zeros, from origin/main a12b60cb)

```
850d1240 add third_zero.py, the estimator with nodes and start as options
852ba2ce add planted and fit modes to third_zero.py
37e7bfc6 fix third_zero.py's planted start and crossing search   (broken; fixed by the next)
d0420dda give third_zero.py's planted families their own start
0a564702 add the planted-truth table for the third zero
79b973e8 find third_zero.py's planted Kummer zero by Newton
4eeedea1 add the fourth zero to third_zero.py's planted mode
0d249424 bracket the planted family's crossing in third_zero.py
379b1b19 add differential approximants and a non-D-finite family
327a6f65 add the differential approximants' planted rows
b3309a5e add the third zero's data at 17 coefficients
e652f0c5 add the third zero's data at 20 coefficients
e50b3a6c add the third zero's rows on the stored nodes
f26972a5 add the third zero's figure
ce7f19e1 add the third zero's data at 23 coefficients
7dbc19ff add the verdict mode and the Kummer family's second start
65c9ab68 redraw the third zero's figure at 23 coefficients
9e8e0eab document third_zero.py's data and count its files
e26a2906 cite the differential approximants in third_zero.py
```

(All titles start "second-zero: ".) Files: `third_zero.py`, `third_zero_results.csv`, `third_zero_planted.csv`,
`third_zero_figure.py`, `third_zero.svg`, and one count in SOFTWARE.md.

## Commands, exit codes, decisive lines

In solver/independent_second_zero unless a path is given. RAW is the raw-data clone, OUT D:/choptuik-s1zeros-out.

| command | exit | decisive line |
|---|---|---|
| `third_zero.py reproduce --data RAW/I82-win2 --ref OUT/step1/second_zero_real.json` | 0 | 144 numbers, largest difference 0.0e+00: PASS |
| same, `--mutate=noise:1e-9` | 1 | FAIL (137 differ) |
| `third_zero.py verdict --csv third_zero_results.csv --label k45_da_x0_19+0.1j --ncoef 23 --w 1.186670 --w_err 1e-6 --A 4.365166 --A_err 6e-6` | 0 | SAME ZERO |
| same, `--mutate=wshift:0.005` | 1 | OTHER |
| same, label `k45_x0_19+0.1j` (plain) | 2 | dw not defined: DECIDES NOTHING |
| `OUT/run_step3.sh` (plain, stored families) | 0 out, 1 in and mutations | in fails at 17 and 20 |
| `OUT/run_da.sh` (differential, stored families) | 0 Kummer and non-D-finite out; 1 arc, non-D-finite in | every mutation exits 1 |
| `OUT/run_step4.sh 33 17,23 17` (plain, K 33) | in 1, out 0, mutations 1 | data medians do not cross |
| `OUT/run_step4b.sh 39 20 17,18,19,20` | planted 0 (plain arc inside 1); wshift 1; noise 1 (Kummer 0) | data w 1.18519, dw 0.00222 |
| `OUT/run_step4b.sh 45 23 17,...,23` | planted 0 (Kummer outside 1, both estimators); mutations 1 | data w 1.18690, dw 0.000815 |
| `OUT/run_step4c.sh` (Kummer from 19+0.1j) | in and out 0, mutations 1 | 10/10, 10/10 |
| `third_zero_figure.py` | 0 | writes third_zero.svg |
| `wrap_prose.py --since origin/main` (root) | 0 | 0 of 170 files gained prose lines over 120 |
| `proof_status_lint.py` | 0 | 0 lines listed |
| `check_links.py` | 0 | 1725 links checked, 0 broken |
| `make_doc_index.py check` | 0 | check: pass |
| `check_csv_makers.py` | 0 | 300 tracked CSVs: 246 named by a script |
| `check_la_sites.py` (solver/proof) | 0 | 0 left |

No script needs an 80-bit long double.

## Not done

- **K 53 (27 coefficients).** Projected near 23:30 UTC on the 24th (33 h from the start, past the raw README's 20 to
  26 h). It would score step 2's forecast at 27 and test the drift once more: `OUT/run_step4b.sh 53 27
  17,18,19,20,21,22,23,24,25,26,27`, about 1 h. The sigma runs are untouched and still going.
- Differential approximants on the fourth zero.
- No label or comment on the issue.

## Wrong or inconsistent in the task and notes

- `I1326-mm5/third/forecast.md` on origin/main holds no limit in w or A. The limit is in `I1326-win2-s1z/README.md`
  ("written 2026-12-23 14:56 UTC"). Its cubic uses D 519, so it was not written before D 519 was solved; its quadratic
  on D 1291, 896, 747 (1.186669, 4.365172) could have been. `I1326-mm5/README.md` has the later fit: 1.186671,
  4.3651655. The differences (2e-6 in w) do not matter here.
- The rule is worded twice: "the larger of the two errors" (task) and "the larger of three times the solves' own error
  and the approximants' spread" (raw README). Same verdict.
- That README's test names lapl.py's sums. They decide nothing on these data.
- Nothing found wrong in notes/HARMONY.md.

## Proposed findings row (status: numerical evidence)

> S1 has a real zero at the third echoing solution: differential approximants at 23 coefficients give w/w_inf 1.1869 +-
> 0.0008, A 4.3651 +- 0.0021 (spread over approximants), against the solves D = inf limit 1.18667, 4.36517. The
> quadratic Pade sums decide nothing. Conditional on Conjecture 1.

## Proposed section for notes/HARMONY.md (after "A third zero?")

```markdown
**The third zero of S₁ against the solves (#1326).** S₁, with every harmonic, has a real zero where the third echoing
solution was solved (numerical evidence, conditional on Conjecture 1). σ₀…σ₂₂ were computed at ω/ω∞ = 1.18, 1.19 and
1.20 (K 45, J 1250, 1280 bits; raw `I1326-win2-s1z/`).

| | ω/ω∞ | A | x = A² |
|---|---|---|---|
| S₁, 23 coefficients | 1.18690 ± 0.00082 | 4.3651 ± 0.0021 | 19.054 ± 0.018 |
| the solves' D = ∞ limit | 1.186670 | 4.365166 | 19.0547 |
| 7 harmonics (Z1) | 1.185592 | 4.359122 | 19.0019 |

- **The plain sums decide nothing.** #203's quadratic Hermite–Padé sums give Im x₁ with a half-range of 0.45 at ω/ω∞ =
  1.19 with 23 coefficients. Their medians cross at 1.1835, but not all shifts by the half-ranges cross.
- **Differential approximants** (Guttmann and Joyce 1972) continue F in their place, second order, with #203's other
  rules (`solver/independent_second_zero/third_zero.py --method da`). Their half-range in Im x₁ is 0.010.
- **The estimator was changed after the plain result was known**, at 17 coefficients. It was then tested on planted
  families only, before it read data: #203's Kummer family, the arc family of #214, and the arc family made non-D-finite
  (F → 0.95 F/(1 − 0.05 F)). With the Kummer and arc families refitted to the 23 coefficients, all three place a zero
  planted at 1.187 within 1.7×10⁻⁴, on ten seeds at 10⁻¹² noise, and none shows a crossing when it is planted at 1.23.
  A zero shifted by 0.005 fails. Noise of 10⁻⁶ fails too, on the Kummer family by one seed of three only.
- **With the number of coefficients** the crossing is 1.1852 ± 0.0022 (20), 1.1856 ± 0.0025 (21), 1.1870 ± 0.0016 (22)
  and 1.1869 ± 0.0008 (23). Below 20 the ± is not defined. Each ± is over approximant choices, not an error bound.
- **The fourth zero** (x ≈ 24.4, ω/ω∞ ≈ 1.27) is out of reach of these data. On the stored nodes near 1.10 only 3 to 17
  of 52 plain sums are admitted, and their median depends on the start. A planted fourth zero needs nodes 1.26, 1.27,
  1.28 and 35 coefficients (K 69) with the plain sums. Differential approximants were not tried on it.

![The third zero of S₁ against the frequency](../solver/independent_second_zero/third_zero.svg)
```

## Proposed issue comment

> The third echoing solution sits on a zero of S1 (numerical evidence).
>
> | | ω/ω∞ | A |
> |---|---|---|
> | S1, 23 coefficients | 1.1869 ± 0.0008 | 4.3651 ± 0.0021 |
> | solves, D = ∞ | 1.18667 | 4.36517 |
>
> - The quadratic Hermite–Padé sums used for the second solution are too wide here and decide nothing.
> - The numbers come from differential approximants, adopted after that was seen and tested on planted families first.
> - ± is the spread over approximants, not an error bound.
> - The fourth zero needs nodes near 1.27 and, with the quadratic sums, K 69.
