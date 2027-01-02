# Solution 5 below D 3.515: where pair 2 ends and what D 3.45 holds (#1335)

Status words as in [AGENTS.md](../AGENTS.md). Follows [RING_COUNT.md](RING_COUNT.md), which lacked a state of solution 5
between D 3.5 and 3.533. A light ring is a closed ray of the half-echo map; it is stable when |trace| < 2; a pair m is
an unstable ray of rotation number m and trace above 2 with a partner, born together at a fold. Codes
[ring_count.py](../solver/newmath/ring_count.py) (commands `flow`, `net`, `merge`, `fold`, `ends`) and
[ring_grid_compare.py](../solver/newmath/ring_grid_compare.py). Tables `solver/newmath/ring_fifth_rings.csv` and
`ring_fifth_ends.csv`. Raw output, logs, states and forecast are in the folder `I1335-ringfifth-dh170/` of
choptuik-large-d-raw2 (git clone https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2).

This branch is built on `wip/i1335-ringcount`, not on main, because `ring_count.py` and RING_COUNT.md are not on main
yet.

**Verdict.**

1. The m = 2 pair of solution 5 ends at D = 3.5087 ± 0.0010 (fold, orders 1, 2, 3: 3.5093, 3.5085, 3.5084; *numerical
   evidence*). It is present at D 3.507 and absent at D 3.5095 and 3.515, so the end lies in (3.507, 3.5095) and all
   three orders are inside. The ± is the spread over extrapolation order; the bracket, 2.5×10⁻³, is the only interval
   that is not an extrapolation. Forecast 3.518 ± 0.012: met. The spread is 0.96×10⁻³, just under the bar of 10⁻³.
2. D 3.45 holds three pairs (m = 0, 1, 2), six rings, index sum 0. No fourth pair is found by a window net of 47
   starts, which is weak evidence of absence (a net can miss rings, RING_COUNT.md section 8). Forecast met.
3. The partner zero of R105 (3.5102) lies above the bracket, by 7×10⁻⁴ to 3.2×10⁻³ above the end, the same sign and size
   as solution 4's m = 3 (+2.1×10⁻³). It is not the end.
4. On the second grid (G2) the D 3.45 rings are the same six and pair 2 is still absent at D 3.515. X and P of every
   ring agree to 3×10⁻⁵ or better; the trace of one ring, the m = 0 partner (trace −23243), differs by 1.2×10⁻³, above
   the bar of 10⁻³. The bar is not loosened; the cause is not found (section 5).
5. Solution 4 at D 3.10 and 3.08 is not done (section 7).

## 1. The states

The first grid G1 is `n0=20 nn=24 nf=18 k=50`; the second, G2, `n0=26 nn=30 nf=22 k=60`. Every state is a solve of
`flow_period` (one thread) with a start predicted by a polynomial in D through the nearest stored states.

| D | grid | Newton iterations | residual at iteration 0 | last residual | period | seconds |
|---|---|---|---|---|---|---|
| 3.515 | G2 | 2 | 4.23e-5 | 5.99e-18 | 2.2206321184 | 2614 |
| 3.515 | G1 | 3 | 1.03e-2 | 7.97e-21 | 2.2206321227 | 1163 |
| 3.5095 | G1 | 2 | 1.52e-3 | 9.91e-22 | 2.2253224882 | 775 |
| 3.507 | G1 | 2 | 1.19e-3 | 2.73e-18 | 2.2274609038 | 977 |
| 3.49 | G1 | 3 | 6.67e-2 | 1.55e-19 | 2.2420998871 | 1423 |
| 3.48 | G1 | 3 | 2.92e-2 | 9.30e-21 | 2.2507929107 | 1576 |
| 3.47 | G1 | 3 | 6.92e-3 | 9.61e-24 | 2.2595471391 | 1572 |
| 3.46 | G1 | 3 | 8.18e-3 | 9.73e-23 | 2.2683630015 | 1407 |
| 3.45 | G2 | 2 | 1.78e-4 | 1.07e-21 | 2.2772408702 | 1909 |
| 3.45 | G1 | 3 | 8.89e-3 | 6.36e-22 | 2.2772409040 | 1478 |

- The step D 3.475 from the history 3.515, 3.507, 3.5 (an extrapolation of 0.025 from nodes 0.008 apart) stopped: the
  residual rose from 0.563 at iteration 0 to 0.938 at iteration 9 and the solve ended unsolved after 5775 s (rc 1,
  period 22.51498 at the stop). The cause is the start, not the bar. It was not retried in that form. Steps of 0.01 from
  the same history (3.49, 3.48, 3.47, 3.46, 3.45) each converged in 3 Newton iterations.
- D 3.5095 is a start interpolated among 3.5, 3.507 and 3.515 (2 iterations, 775 s).
- The G2 state of D 3.515 is the G1 state regridded (residual 4.2×10⁻⁵ at iteration 0). A G2 solve of D 3.515 from the
  G2 state of D 3.5 without a predictor did not converge (residual 2.66 at iteration 0, step 0.000 after 11553 s) and
  was stopped; its files are in the raw folder as `bad_*`.

## 2. Pair 2 of solution 5

Rings were followed by continuation from the D 3.5 and 3.507 rings (`ring_count.py flow`) and found by window nets
(`net`). A ring has X the conjugate variable and P the period of the ray in the table's units, as in RING_COUNT.md.

| D | ray X | ray P | ray trace | ray turns | partner X | partner P | partner trace | partner rotation | partner turns |
|---|---|---|---|---|---|---|---|---|---|
| 3.515 | none | | | | none | | | | |
| 3.5095 | none | | | | none | | | | |
| 3.507 | 0.00428424 | 476.604 | 4.1321 | 4.2353 | 0.00408745 | 479.014 | 0.13489 | 2.2393 | 4.2351 |
| 3.5 | 0.0042889 | 490.492 | 7.2644 | 4.2639 | 0.00385681 | 495.319 | -1.8048 | 2.4291 | 4.262 |
| 3.49 | 0.00425331 | 512.345 | 10.256 | 4.3065 | 0.00365538 | 517.086 | -2.9538 | 2.5 | 4.3004 |
| 3.48 | 0.00418137 | 536.421 | 12.805 | 4.3512 | 0.00348734 | 539.3 | -3.541 | 2.5 | 4.3393 |
| 3.47 | 0.00407364 | 562.673 | 15.197 | 4.3978 | 0.00332426 | 562.774 | -3.9005 | 2.5 | 4.3787 |
| 3.46 | 0.00398415 | 590.896 | 17.543 | 4.4464 | 0.00320631 | 586.701 | -4.1831 | 2.5 | 4.419 |
| 3.45 | 0.00388231 | 621.431 | 19.907 | 4.497 | 0.0030975 | 612.413 | -4.4754 | 2.5 | 4.4602 |

Turns are the turns of light per half period of the ring; rotation is the partner's rotation number (ray: 2 exactly).

- D 3.515 and D 3.5095: the continuation from the next D loses both rings, and the window nets (X 0.0033 to 0.0052, P
  400 to 560, 70 and 115 starts) find none. The index sum is 0. The pair is absent in the window, not excluded outside
  it.
- The partner is elliptic at D 3.5 and 3.507 (rotation 2.4291 and 2.2393) and hyperbolic with negative trace below
  (trace −2.95 at D 3.49); the other partners of RING_COUNT.md section 6 are hyperbolic the same way.
- Ray turns of pair 2 at the end are 4.23; at D 3.45 they are 4.497 and rise 5.1 per unit D there.

## 3. The end of pair 2

The fold is the zero beyond the last D of the squared distance between ray and partner, by the exact polynomial of order
1, 2, 3 through the last 2, 3, 4 D with both rings.

| quantity | value |
|---|---|
| last D with both rings | 3.507 |
| first D without | 3.5095 |
| fold, order 1 / 2 / 3 | 3.5093 / 3.5085 / 3.5084 (mean 3.5087, spread 0.96×10⁻³) |
| the same fold with ln X and ln P as coordinates (`fold --log`) | 3.5087 / 3.5086 / 3.5086 |
| partner zero of (rotation − 2)² (from D 3.5 and 3.507) | 3.5102 |
| forecast | 3.518 ± 0.012 |

- The fold lies inside the bracket; that check can fail and does not (it would fail if the pair were found at 3.5095, or
  lost at 3.507). RING_COUNT.md's bracket for this end was (3.5, 3.533).
- The orders use nodes at 3.507, 3.5, 3.49 (and 3.48 for order 3), so the spread is a property of those nodes. With ln X
  and ln P as coordinates the three orders agree to 10⁻⁴, which says the spread is partly the choice of coordinates. A
  fold's ± is not an enclosure.
- Bar written before the D 3.5095 solve: the pair found there would make the fold low by at least 5×10⁻⁴ and the partner
  zero the better estimate. It was not found.
- R105 partner test: the zero is 3.5102; the end is in (3.507, 3.5095), so the zero is above it by 0.7×10⁻³ to 3.2×10⁻³.
  Solution 4's m = 3 was +2.1×10⁻³. Two ends, the same sign, *numerical evidence* for a partner-rotation law that lands
  above the end by about 2×10⁻³. Not a test of whole rotation (the ray's rotation is whole at a fold by construction).

## 4. The count at D 3.45

Six rings, index sum 0 (`ring_count.py merge`: pairs 0:2 1:2 2:2). Solution 5 at D 3.45, G1:

| pair | kind | X | P | trace | rotation | turns |
|---|---|---|---|---|---|---|
| 0 | ray | 0.00819695 | 299.221 | 66783 | 0 | 6.033 |
| 0 | partner | 0.00809794 | 305.051 | −23243 | 0.5 | 5.803 |
| 1 | ray | 0.00367309 | 331.433 | 660.65 | 1 | 5.090 |
| 1 | partner | 0.00111726 | 1258.29 | −104.73 | 1.5 | 4.914 |
| 2 | ray | 0.00388231 | 621.431 | 19.907 | 2 | 4.497 |
| 2 | partner | 0.00309750 | 612.413 | −4.475 | 2.5 | 4.460 |

- The count is m = 2 at D 3.45, as forecast; the ray of pair 2 has 4.497 turns, not the 5.3 ± 0.3 forecast (missed).
- Pair 3: a window net (X 0.0015 to 0.0055, P 550 to 1800, 47 starts) finds only the two pair 2 rings, and a wide net of
  9 starts only the partner. Not found, which is weak evidence of absence.

## 5. The second grid

`g2chain.sh` regrids the G1 state of the same D to G2 (`n0=26 nn=30 nf=22 k=60`), one Newton solve of 2 iterations
(rows in section 1), and `ring_count.py flow` follows the six rings of D 3.45 from the G1 seeds. Bars written before the
census (forecast.md): relative differences of X and P below 10⁻⁴, of the trace below 10⁻³, the same ring set.

```
ring_grid_compare.py g1_rings_3.45.csv g2_rings_3.45.csv --solution=5     exit 1 (1 of 6 above its bar)
```

| pair | kind | dX/X | dP/P | dtrace/trace | bar |
|---|---|---|---|---|---|
| 1 | partner | −7.5×10⁻⁶ | −3.1×10⁻⁵ | −7.8×10⁻⁴ | met |
| 2 | partner | −1.7×10⁻⁶ | −5.6×10⁻⁷ | −1.8×10⁻⁴ | met |
| 1 | ray | +2.5×10⁻⁷ | +1.7×10⁻⁷ | −4.7×10⁻⁶ | met |
| 2 | ray | −6.6×10⁻⁸ | −1.8×10⁻⁷ | +1.4×10⁻⁵ | met |
| 0 | partner | −5.3×10⁻⁹ | −4.9×10⁻⁸ | +1.2×10⁻³ | trace missed |
| 0 | ray | −4.9×10⁻⁸ | +6.2×10⁻⁸ | +3.4×10⁻⁵ | met |

- The miss is the trace of the m = 0 partner, −23243 on G1 and −23271 on G2. Its X and P agree to 5×10⁻⁸, so the ring is
  the same; the trace of a ring this hyperbolic (|trace| above 10⁴) is a product of large factors and moves with the
  grid at 10⁻³ where X and P move at 10⁻⁸. That is a reading, not a finding: no third grid was run to test it. It does
  not change the ring's class (hyperbolic, rotation 0.5), the count, or the index sum.
- Pair 2 at D 3.515 on G2: a window net of 70 starts finds 0 rings, index sum 0, as on G1.
- Pair 3 at D 3.45 on G2: the window net of 47 starts finds the two pair 2 rings only, as on G1.
- Periods of the solutions: D 3.515 G1 22.2063212276, G2 22.2063211841 (relative 2.0×10⁻⁹); D 3.45 G1 22.7724090400, G2
  22.7724087024 (1.5×10⁻⁸).
- Controls of the comparison: `--mutate=shift` (X of the second grid scaled by 1.001) exits 1; `--mutate=drop` (one ring
  removed) exits 1; the file compared with itself exits 0.
- Not done: no G2 state at D 3.507 (its solve was stopped at the cap's cost, log `stopped_s5_3.507_G2_walk.log`), so the
  fold end 3.5087 is not recomputed on G2; the pair 2 bracket (3.507, 3.5095) is on G1 only. The G2 check of D 3.515
  says the absence there is not a grid effect.

## 6. Forecast and scores (forecast.md, written before any solve)

| forecast (before any solve) | result | scored |
|---|---|---|
| m = 2 end 3.518 ± 0.012 | 3.5087 ± 0.0010 (bracket 3.507 to 3.5095) | met (0.009 low) |
| pair 2 present at D 3.515, p = 0.65 | absent | missed (p of the outcome 0.35) |
| pair 2 present at D 3.507 and 3.45 | present | met |
| D 3.45 has three pairs, pair 3 absent, p = 0.75 | three pairs, pair 3 not found | met (weak) |
| ray of pair 2 has 5.3 ± 0.3 turns at D 3.45 | 4.497 | missed |
| fold bar: orders within 10⁻³, D 3.5095 agrees with the fold | spread 0.96×10⁻³, no pair at 3.5095 | met |
| G2 bars: X, P within 10⁻⁴, trace within 10⁻³, same ring set | 1 of 6 traces at 1.2×10⁻³ | partly met |
| solution 4 numbers (n(3.10) 3.98 to 3.99, fifth pair born at 3.07 ± 0.02) | not tested | open |

## 7. Not done, and what is wrong or unclear in other notes

- Solution 4 at D 3.10 and 3.08 (step 2 of the task) is not done. The RT walk that reaches D 3.10 took 1 to 1.1 hours
  per D on win2's cores at M 224 with 4 to 7 Jacobians (`I1326-s4low-win2/walk/walk.jsonl`) and failed once at D 3.2, so
  on the one thread this task had it is about ten times over an 8-hour cap. Another agent walks solution 4 down with the
  flow program. The forecast numbers for it (n(3.10) about 3.98 to 3.99, a fifth pair born at D 3.07 ± 0.02, absent at D
  3.10) stand untested.
- No G2 state of D 3.507, so the G2 fold is not made; the G2 check covers D 3.515 and 3.45.
- Pair 3 is not searched outside the window X 0.0015 to 0.0055, P 550 to 1800 at D 3.45.
- `ring_count.py fold --log` raises ValueError on any pair with a negative y (pairs 0 and 1 of solution 5), so a fold
  over a table with all pairs fails; a table of one pair works. A findings row was added.
- RING_COUNT.md's section 8 lists "the solution 5 count below D 3.5 and the m = 2 end to 10⁻³" as not done: this note
  does them to the bracket of 2.5×10⁻³ and the spread of the fold, 10⁻³.

## 8. Relations

| id | statement | verdict |
|---|---|---|
| R105 | whole rotation number of the partner at the end (RING_COUNT.md section 6) | the partner zero 3.5102 lies above the bracket (3.507, 3.5095) by 0.7×10⁻³ to 3.2×10⁻³; solution 4's m = 3 was +2.1×10⁻³. The same sign at a second end, *numerical evidence* for a partner-rotation zero about 2×10⁻³ above the end; not a test of whole rotation |
| R106 | ends come out low | not tested (no end here is below its forecast from a partner) |
| R107 | refuted earlier | does not bear on solution 5 |
| R035, R005, R108, R123 | | not tested by this note |
