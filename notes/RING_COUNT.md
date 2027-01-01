# How many pairs of light rings do solutions 4 and 5 have toward D = 3? (#1335)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). A light ring is a
closed ray of the half-echo map; it is stable when |trace| < 2. A pair m is an unstable ray with rotation number m and
trace above 2 together with a second ring, born at a fold where the two meet ([RING_RESONANCES.md](RING_RESONANCES.md),
R105, R106). Code [ring_count.py](../solver/newmath/ring_count.py) (its docstring has the commands), tables
`solver/newmath/ring_count_rings.csv`, `ring_count_ends.csv` and `ring_count_swings.csv`, figure
[ring_count.svg](../solver/newmath/ring_count.svg). Raw output, logs and states are in the folder
`I1335-ringcount-dh170/` of choptuik-large-d-raw2 (git clone
https://github.com/nmoinvaz/choptuik-large-d-raw2 ../choptuik-large-d-raw2).

**Verdict.**

1. Solution 4 has 1, 2, 2, 3, 4, 4 pairs at D 3.8, 3.6, 3.5, 3.3, 3.2, 3.15 (*numerical evidence*). The December
   forecast of three at D 3.3 and a fourth between D 3.15 and 3.25 is met: the fourth pair ends at D 3.2028. There is no
   fifth pair at D 3.15, and the averaged ring's swings say none can exist there (section 3).
2. Solution 5 has 2 pairs at D 3.6 and 3 at D 3.5 (*numerical evidence*). D 3.45 is not stored, so its count is not
   made. At D 3.5 the third pair (m = 2) has a ray of trace +7.26 and a stable partner, trace −1.805, rotation number
   2.429.
3. The ends of solution 5 (section 4): m = 0 at D 3.94036, m = 1 at D 3.7431 ± 0.0013 (spread over extrapolation
   order; the pair is found at D 3.74 and not at 3.745), and m = 2 only between D 3.5 and 3.533. The m = 2 end is not
   measured to 10⁻³: no stored state lies between, and states interpolated in D are off (section 5).
4. Toward D = 3, a fifth pair of solution 4 is expected at D 3.07 to 3.08 (*conjecture*, from n(D) and the n − m at the
   four known ends; the same method put the m = 3 end at 3.180 to 3.193 against 3.2028).
5. R105 and R106: no new test beyond one partner-rotation test, which agrees to 2×10⁻³ (section 6).

![Rotation number of every light ring of solutions 4 and 5 against D, with the ends of the pairs](../solver/newmath/ring_count.svg)

## 1. How the rings were found

| solution | states | rings found by |
|---|---|---|
| 4, D 3.15 to 3.8 | RT states of `hp/data/solutions_all_D.csv` (raw I1326-s4low-win2), sampled at each D itself | nets and shots of `ring_count.py rt`, which also gives the rotation numbers (column `found_by` of the table) |
| 5, D 3.5 to 3.94 | flow tables of `flow_rings.py` (raw2 I1326-five_low-dh370, and w0 = −10 tables made for this task) | continuation of each ring's nodes from D to the next (`ring_count.py flow`), wide nets (`net`), window nets |

The rotation number is that of `ring_resonance.py` (the turns of a tangent vector of the return map over a half echo);
for flow rays it is `ring_count.py`'s `rotation_number`, checked on chains with a known winding (`selftest`, and
`--mutate=wrap|sense|order` each exit 1). A ring's pair is the whole part of its rotation number.

No new state is walked. Every D above is a stored one. Tables interpolated in D are not used (section 5).

## 2. The rings at the asked D

Tables from `ring_count.py table --rings=solver/newmath/ring_count_rings.csv --solution=K --Ds=...`. `turns` is the
turns of the ray about the center in the half echo.

Solution 4, D 3.8:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.8 | 0 | negative | 2.93266 | -102.958 | 0.5 | net |
| 3.8 | 0 | ray | 2.95506 | 213.962 | 0 | net |

Solution 4, D 3.6:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.6 | 1 | negative | 3.21344 | -5.68001 | 1.5 | net |
| 3.6 | 1 | ray | 3.22962 | 21.6524 | 1 | net |
| 3.6 | 0 | negative | 3.65636 | -502.879 | 0.5 | net |
| 3.6 | 0 | ray | 3.76532 | 1450.19 | 0 | net |

Solution 4, D 3.5:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.5 | 1 | negative | 3.54260 | -12.3272 | 1.5 | net |
| 3.5 | 1 | ray | 3.63275 | 64.7294 | 1 | net |
| 3.5 | 0 | negative | 4.18409 | -1302.57 | 0.5 | net |
| 3.5 | 0 | ray | 4.36806 | 4420.89 | 0 | net |

Solution 4, D 3.3:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.3 | 2 | stable | 4.11657 | -1.41576 | 2.6248 | net |
| 3.3 | 2 | ray | 4.21200 | 15.7324 | 2 | net |
| 3.3 | 1 | negative | 4.68616 | -65.4577 | 1.5 | net |
| 3.3 | 1 | ray | 5.07495 | 669.165 | 1 | net |
| 3.3 | 0 | negative | 6.00912 | -19935.4 | 0.5 | shot |
| 3.3 | 0 | ray | 6.48759 | 103392 | 0 | net |

Solution 4, D 3.2:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.2 | 3 | stable | 4.52115 | 1.33543 | 3.1336 | net |
| 3.2 | 3 | ray | 4.52176 | 2.44228 | 3 | net |
| 3.2 | 2 | negative | 4.62591 | -4.30411 | 2.5 | net |
| 3.2 | 2 | ray | 5.04014 | 36.3633 | 2 | net |
| 3.2 | 1 | negative | 5.86488 | -256.048 | 1.5 | net |
| 3.2 | 1 | ray | 6.56984 | 4050.09 | 1 | net |
| 3.2 | 0 | negative | 7.90139 | -176280 | 0.5 | shot |
| 3.2 | 0 | ray | 8.71431 | 1.24744e+06 | 0 | shot |

Solution 4, D 3.15:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.15 | 3 | negative | 4.77313 | -2.04571 | 3.5 | net |
| 3.15 | 3 | ray | 4.84039 | 3.89576 | 3 | net |
| 3.15 | 2 | negative | 5.03442 | -7.80819 | 2.5 | net |
| 3.15 | 2 | ray | 5.73811 | 57.4126 | 2 | net |
| 3.15 | 1 | negative | 6.85977 | -718.449 | 1.5 | net |
| 3.15 | 1 | ray | 7.84413 | 13527.8 | 1 | shot |
| 3.15 | 0 | negative | 9.53637 | -788853 | 0.5 | shot |
| 3.15 | 0 | ray | 10.65090 | 6.88863e+06 | 0 | shot |

Solution 5, D 3.6:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.6 | 1 | negative | 4.09201 | -32.8388 | 1.5 | followed |
| 3.6 | 1 | ray | 4.14764 | 107.227 | 1 | followed |
| 3.6 | 0 | negative | 4.67096 | -3297.63 | 0.5 | followed |
| 3.6 | 0 | ray | 4.77758 | 7505.64 | 0 | followed |

Solution 5, D 3.5:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.5 | 2 | stable | 4.26195 | -1.80475 | 2.4291 | seed |
| 3.5 | 2 | ray | 4.26385 | 7.2644 | 2 | seed |
| 3.5 | 1 | negative | 4.59538 | -69.5038 | 1.5 | followed |
| 3.5 | 1 | ray | 4.72406 | 339.259 | 1 | followed |
| 3.5 | 0 | negative | 5.36548 | -11266 | 0.5 | followed |
| 3.5 | 0 | ray | 5.54605 | 29827.3 | 0 | followed |

Solution 5, D 3.45:

| D | pair | ring | turns | trace | rotation number | found by |
|---|---|---|---|---|---|---|
| 3.45 | none stored | | | | | |

## 3. Why the count is complete

Three checks, each of which can fail, and one limit.

1. **Index sum** (`ends`, exits 1 when it fails; `--mutate=drop` removes one ring and must exit 1). The sum of
   sign(2 − trace) over all rings is 0 at every stored D of both solutions. A single missing ring changes it. A missing
   *pair* does not, since its two rings cancel.
2. **A pair needs swings** (*conditional* on R106's form, "a pair exists while n − m > δ" with δ > 0, where n is the
   swings of the averaged ring). Then pair m can exist only where n(D) > m, and n(D) gives a ceiling on the count. For
   solution 4, `swings` gives n(D) at each stored D (`ring_count_swings.csv`); it rises monotonically as D falls
   (`--mutate=order` exits 1).

   | D | n of the averaged ring | pairs that can exist (m < n) | pairs found |
   |---|---|---|---|
   | 3.8 | 1.255 | 2 | 1 |
   | 3.6 | 1.838 | 2 | 2 |
   | 3.5 | 2.159 | 3 | 2 |
   | 3.3 | 2.923 | 3 | 3 |
   | 3.2 | 3.402 | 4 | 4 |
   | 3.15 | 3.680 | 4 | 4 |

   At D 3.15 no pair m ≥ 4 is possible, so the four found are all there can be. At D 3.8 and 3.5 the bound is one above
   the count, since n − m is still below δ_m there; the bound is a ceiling, not a count.
3. **δ_m from the known ends.** n − m at the four ends of solution 4 is 0.883, 0.689, 0.565, 0.388 (m = 0 to 3). Asking
   n(D) − m > δ_m at each asked D with those δ gives 1, 2, 2, 3, 4, 4 at D 3.8, 3.6, 3.5, 3.3, 3.2, 3.15 (worked by hand
   from the table above; at D 3.2 it is 0.402 against 0.388, so close to the end). This uses the ends themselves, so it
   is a consistency check of the census and not a prediction.
4. **Limit: nets miss rings.** A wide net of solution 5 finds 3 of the 6 rings at D 3.5, 2 of 4 at D 3.533 and 3 of 4 at
   D 3.6 (logs `s5net2_*` in the raw folder). The counts above therefore rest on continuation (every ring of every pair
   is followed through all stored D), on the index sum and on the second check, not on a net's silence. A window net
   around the pair is a stronger local test. Control: at D 3.5 the window X 0.0033 to 0.0052, P 400 to 560 starts 369
   times and finds the m = 2 partner at the first try and the ray at the sixth. The same window at D 3.533 has 25 starts
   and finds nothing; at D 3.567 and 3.6 the windows X 0.0025 to 0.0065, P 200 to 700 (119 and 289 starts) find no m = 2
   ring. They find the m = 1 partner (both m = 1 rings at D 3.6, only the partner at D 3.567), so they miss rings too
   (`win_m2_*.log` in the raw folder).

Solution 5 has no n(D): no RT samples of it were made here (only flow tables), so check 2 is not
available and its count rests on checks 1 and 4 and on continuation.

## 4. Where each pair ends

`ring_count.py ends` writes `ring_count_ends.csv`. The fold column is the zero above the last D with both rings of the
squared distance between the ray and its partner, by the exact polynomial of order 1, 2 and 3 through the last 2, 3 and
4 D (divided differences, no fit). The ± of a fold is the spread over those orders. The bracket is the last D with both
rings and the next stored D without the pair.

| solution | pair | both rings up to D | pair not found at D | fold, order 1 / 2 / 3 | end taken | from |
|---|---|---|---|---|---|---|
| 4 | 0 | 3.8 | (none stored) | 3.8925 / 4.0066 / 3.9042 | 3.92747 | core_rings_ends.csv |
| 4 | 1 | 3.6 | 3.7 | 3.6325 / 3.6586 / 3.6422 | 3.6496 | core_rings_ends.csv |
| 4 | 2 | 3.35 | 3.4 | 3.3731 / 3.3802 / 3.3855 | 3.3869 | core_rings_ends.csv |
| 4 | 3 | 3.2 | 3.225 | 3.2021 / 3.2028 / n/a | 3.2028 | core_rings_ends.csv |
| 5 | 0 | 3.94 | (3.9405, not in the table) | 3.9403 / 3.9403 / 3.9403 | 3.94036 | flow_ends.csv |
| 5 | 1 | 3.74 | 3.745 | 3.7424 / 3.7437 / 3.7432 | 3.7431 ± 0.0013 | fold, mean over order |
| 5 | 2 | 3.5 | 3.533 | none (one D) | between 3.5 and 3.533 | bracket |

- Solution 4's ends are those of `core_rings_ends.csv` (m = 0 as corrected in #1335 to 3.92747). The fold extrapolation
  is an estimate from the stored D only. It agrees to 10⁻³ for m = 3 (spread over order 0.0007). For m = 1 and 2 the
  three orders lie within 0.017 and 0.014 of the end (spread over order 0.026 and 0.0125). For m = 0 it is no test: it
  uses D 3.5 to 3.8, at least 0.13 below the end (spread 0.11).
- Solution 5, m = 0: the fold 3.9403 and `flow_ends.csv`'s 3.94036 use the same three tables (D 3.93, 3.9375, 3.94), so
  they agree but are not independent. The pair is not found at D 3.9405.
- Solution 5, m = 1: the fold gives 3.7431 ± 0.0013. `flow_ends.csv` gives 3.7451 ± 0.0015 from the same tables. The two
  overlap. The pair is found at D 3.74 (ray trace 7.83, partner −2.85) and is not found at D 3.745 by continuation or by
  the wide net (37 starts, which finds only the m = 0 ray). A non-detection by a net is weak; the end is taken from the
  fold, with the spread over order as its ±.
- Solution 5, m = 2: found at D 3.5 only. It is not found at D 3.533 by continuation, by the wide net or by the window
  net, nor at D 3.567 and 3.6 by window nets (section 3). The end is in (3.5, 3.533). The partner is stable at D 3.5,
  with rotation number 2.4291 and trace −1.805. One point does not give a fold, so no end is estimated inside the
  bracket. Solution 4's m = 2 partner is no guide: it is hyperbolic at D 3.35 and stable only at D 3.25 and 3.3.

## 5. What could not be measured to 10⁻³

The m = 2 end of solution 5 and every pair of solution 5 below D 3.5 (the m = 3 pair, and D 3.45's count). Stored flow
tables exist at D 3.5 and 3.533 and none between. Flow tables interpolated in D were tried and rejected. Left out at D
3.66 and rebuilt from its neighbours, the m = 1 ray has trace 58.07 against 54.53 from the stored table (+6.5 %). Rings
followed through tables interpolated at D 3.51 to 3.53 from the last 2, 3 and 4 stored D (orders 1, 2, 3) find no ring
at all at orders 1 and 2, and at order 3 one ring at D 3.51 to 3.52 (index sum 1) and none above, so no consistent end
results (`interp/m2_o*.log` in the raw folder). A state solved at D about 3.51 to 3.52 (a new walk) is what 10⁻³ needs.

## 6. R105 and R106 at the ends

- **R105** (whole rotation number at the end). At a fold the ray's rotation number is whole by construction, so the ends
  of the table do not test it. What tests it is the partner's rotation number while it is stable: (rotation − m)² is
  close to linear in D, and its zero is the end. It is available for one pair, solution 4's m = 3 (partner 3.3309 at D
  3.175 and 3.1336 at 3.2): the zero is 3.2049, the end is 3.2028, a difference of 2.1×10⁻³. That is *numerical
  evidence* for R105 at one end, at 2×10⁻³, not the 10⁻³ forecast. The other partners are hyperbolic (rotation number
  m + 1/2) at every stored D, with two exceptions. Solution 4's m = 2 partner is stable at D 3.25 and 3.3, but at
  rotation numbers 2.5634 and 2.6248, past the edge at 2.5, so the same zero does not apply (it would fall at D 3.03).
  Solution 5's m = 2 partner is stable at D 3.5 only, a single point. So R105 is not tested at solution 5.
- **R106** (the end from the strength of the pulsing). It needs κ and F from the RT samples of `ring_resonance.py`; only
  solution 4 has them, and its ends m = 1 and 2 were compared with the leading formula in
  [RING_RESONANCES.md](RING_RESONANCES.md) (3.597 and 3.37 against 3.6496 and 3.3869, low by 0.053 and 0.017). Not
  redone here. For solution 5 it is not tested: no RT samples.
- **n − m at the ends of solution 4** is 0.883, 0.689, 0.565, 0.388, not a constant: δ shrinks by 0.2, 0.12, 0.18 from
  one pair to the next. `swings` extrapolates that (straight line through the last two, quadratic through the last
  three) and n(D) (cubic through the four lowest D) to the next pair:

  | pair | δ from | predicted birth D | known end |
  |---|---|---|---|
  | m = 3 (back-test) | 2 ends | 3.1796 | 3.2028 |
  | m = 3 (back-test) | 3 ends | 3.1926 | 3.2028 |
  | m = 4 | 2 ends | 3.0765 | below D 3.15 |
  | m = 4 | 3 ends | 3.0697 | below D 3.15 |

  The back-test is low by 0.023 and 0.010, the sign R106 has (low, F1349). The m = 4 birth is *conjectured* at D 3.07 to
  3.09, above D 3.05. So solution 4 would have five pairs near D 3.05 and solutions 1 to 3 have k pairs there: R107
  (k pairs near D 3.05) stays refuted.

## 7. Forecast and scores (forecast.md, written before any ring search)

| forecast | found | score |
|---|---|---|
| solution 4 pairs at D 3.8, 3.6, 3.5, 3.3, 3.2, 3.15: 1, 2, 2, 3, 4, 4 | 1, 2, 2, 3, 4, 4 | met |
| no fifth pair at D 3.15 (85 %) | none; n = 3.68 < 4 | met |
| the last pair (m = 0) is still there at D 3.15 (85 %) | yes, trace 6.9×10⁶ | met |
| m = 4 end at D 3.05 ± 0.04 | 3.07 to 3.08, extrapolated (*conjecture*) | within the band |
| solution 5 pairs at D 3.6: 2 (60 %) | 2 | met |
| solution 5 pairs at D 3.5: 3 | 3 | met |
| solution 5 pairs at D 3.45: 3 (55 %) | not stored | not made |
| solution 5 m = 2 end at 3.58 ± 0.04 | between 3.5 and 3.533 | **missed** (at least 0.007 outside the band) |
| solution 5 m = 3 end at 3.44 ± 0.05 | below D 3.5, not stored | not made |
| R105 whole to 10⁻³ at each new end (75 %) | a fold is whole by definition; the partner test gives 2×10⁻³ at one end | **missed** as a test; vacuous otherwise |
| R106 low by 0.03 to 0.05 (70 %) | not redone; back-test of n − m: low by 0.010 to 0.023 | not scored |

## 8. What is not done, and what is wrong or unclear in other notes

- The solution 5 count below D 3.5 (including D 3.45) and the m = 2 end to 10⁻³.
- Solution 5 has no n(D), so no upper bound on its pairs from swings.
- R106 was not re-tested at any end.
- `flow_rings.py check` crashes on main (a findings row was added); this task does not call it.
- `flow_ends.csv` lists solution 4 "last" as 3.9272078 with spread 4.5×10⁻⁵; the end is 3.92747 (`core_rings_ends.csv`,
  #1335 ringfix). The older value is superseded.
- A window net that finds no m = 2 ring at D 3.533, 3.567 and 3.6 is a negative result, and nets miss rings: the wide
  nets of solution 5 found 8 of the 14 rings at D 3.5, 3.533 and 3.6.

## 9. Relations

| id | status |
|---|---|
| R105 | consistent at solution 4's m = 3 (2×10⁻³, *numerical evidence*); not testable at solution 5 |
| R106 | not re-tested; the back-test of its n − m version is low in the same direction |
| R107 | still refuted: solution 4 has four pairs at D 3.15 and a fifth is expected near 3.07 |
