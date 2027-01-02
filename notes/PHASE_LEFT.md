# The phase that the scaling law leaves over at low D (#1326)

Written by Claude under Nathan Moinvaziri's direction.

**Verdict** (*numerical evidence*). The scaling law with its next order (`limit_next.py`,
[EVEN_SPACING.md](EVEN_SPACING.md) section 7) misses the periods at D = 9 to 34 by up to 8%. Nearly all of this is one
term, the phase. The phase that gives the solved periods is a sum of a function of D and a function of the solution's
number k:

```math
b = -1.161 + 0.305\,\ln(D-2) - 0.492\,\ln k .
```

With these three numbers, fitted at D = 14 and 20 only, the law gives the periods of solutions 4 to 11 at D = 9, 11, 16,
24 and 34 within 0.20%. Solution 3 is within 0.45%. The other number that the law leaves over, the size, is at D = 9 to
34 the one of D = ∞ for each solution (section 3).

Solution 12 was solved at D = 20 afterwards: Δ = 4.217615689, where 4.2178 had been written down before
(section 6).

![Left: the phase left over against D − 2 for solutions 3 to 11, with the fitted lines; right: the miss of the period with and without them](../solver/inner_conv/data/phase_split.svg)

Code `solver/inner_conv/phase_split.py` (`table`, `check`, `plot`), data `phase_split.csv`.

## 1. What was done

The law has two conditions, size and phase. Each leaves a number over at D = ∞. `limit_next.py` carries the size to
finite D by the solution's number and the phase as a function of the frequency ω. Both choices were assumed. Here the
size is kept. The phase is read off each solved period instead: it is the b with which the law gives that period.

| D | before, solutions 4 to 11 (%) | with the three numbers (%) |
|---|---|---|
| 7 | 12.2 | 0.66 |
| 9 | 8.0 | 0.19 |
| 16 | 3.2 | 0.06 |
| 24 | 2.0 | 0.05 |
| 34 | 1.0 | 0.07 |
| 50 | 1.5 | 0.45 |

At D = 6 the miss is 1.7%, and at D = 5 and below the law fails.

## 2. What it explains

The excess of the law's step between neighboring periods is the same at every D from 9 to 28
([STEP_FIXED_D.md](STEP_FIXED_D.md) section 1.2). A sum of two logarithms has this property: the part with D cancels in
a step.

## 3. The size left over does not change with D

![Scatter of the phase when the size left over is changed by a factor, a shift or a drift with D; the least scatter is at the size of D = ∞](../solver/inner_conv/data/phase_split_size.svg)

The size left over, a_k, was read at D = ∞ and used at every D. That was an assumption. It can be tested, since ω is
known at a solved point: a size gives the shape of the center, and the shape gives the phase (`phase_split.py size`).
The size was changed on purpose, for solutions 4 to 11 at D = 9 to 34, and the phases were compared with a sum of two
logarithms each time.

| change of a_k | least scatter at | scatter there, in turns | at the ends of the scan |
|---|---|---|---|
| factor 0.8 to 1.2 | 0.996 | 0.0063 | 0.042, 0.035 |
| shift −0.8 to 0.8 | −0.04 | 0.0062 | 0.022, 0.021 |
| drift c ln((D − 2)/18), c −0.4 to 0.4 | +0.004 | 0.0063 | 0.018, 0.017 |

So at D = 9 to 34 each solution has the size that it has at D = ∞, 5.7 for solution 4 up to 7.6 for solution 11
(*numerical evidence*). With a_k taken 10% too large the three lowest points move away and the command exits 1. A
constant size for all solutions gives a scatter of 0.045 or more.

Between D = 60 and 150 the test does not work. There the size condition is stationary in the shape near the solutions,
and the phase read from it runs away.

## 4. How firm the numbers are

- The factor of ln k is −0.49 to −0.52 over five ranges of D and k. This agrees with −1/2.
- The factor of ln(D − 2) is 0.305 to 0.333 over the same ranges. With 1/3 and −1/2 fixed the scatter doubles, from
  0.006 to 0.011 of a turn.
- All of the miss was put into the phase. Section 3 supports that.
- The bar of 0.25% for solutions 4 to 11 was set before the check. Solution 3 missed it at D = 16, by 0.44%, and has its
  own bar of 0.5%, set afterwards.

## 5. Open

- The two logarithms are fitted, not derived. In the expansion behind the law the next term depends on k/(D − 2), up to
  logarithms of ω. Such a form with five numbers fits little better: its scatter over D = 7 to 40 is 0.015 of a turn,
  against 0.017 with the three.
- The law is an expansion for large ω, while ω is 0.9 to 3 here. Why it works there is not known.

## 6. Solution 12, a blind test

The period of solution 12 at D = 20 was written down before any solve of it at finite D: **4.2178**
(`solver/inner_conv/data/step_dip_forecast.csv`, from the step of [STEP_FIXED_D.md](STEP_FIXED_D.md)).  Forecasts with
the three numbers at the D on the way were stored before too (`data/s12_forecast.csv`, `s12_forecast.py`).

**The forecast holds** (*numerical evidence*).  Solution 12 at D = 20 has Δ = **4.217615689**, so 4.2178 misses by
0.004%.  The three numbers give 4.219093 there and miss by 0.035%.

| D | solved period | miss of `limit_next.py` (%) | miss with the three numbers (%) |
|---|---|---|---|
| 1000 | 0.996870 | +0.0602 | +2.2351 |
| 300 | 1.117799 | +0.1410 | +0.9747 |
| 100 | 1.471530 | +0.0985 | +0.0633 |
| 60 | 1.846902 | −0.2043 | −0.0936 |
| 45 | 2.181044 | −0.5642 | −0.0996 |
| 36 | 2.537178 | −0.9835 | −0.0793 |
| 30 | 2.917225 | −1.4380 | −0.0581 |
| 27 | 3.184722 | −1.7518 | −0.0475 |
| 25 | 3.407246 | −2.0057 | −0.0416 |
| 24 | 3.535847 | −2.1490 | −0.0392 |
| 22 | 3.837584 | −2.4742 | −0.0359 |
| 21 | 4.016060 | −2.6589 | −0.0352 |
| 20 | 4.217616 | −2.8607 | −0.0350 |

Each miss is (solved − forecast) / solved (`data/s12_score.csv`, `s12_forecast.py score`).  The three numbers were
fitted to solutions 4 to 11 at D = 14 and 20.  They hold for solution 12 from D = 20 to 100 within 0.1%, and at
D = 300 and 1000, far above their range, they miss by up to 2.2%.  The step from solution 11 at D = 20, times
(D − 2)^1.5, is 14.454, against 14.466 forecast.

**How it was solved.**  The center series (`solver/inner_conv/ladder`, driven by `s12_walk.py`) follows solution 12
from D = ∞.  Down to D = 26 each point has its M and J steps below 10⁻⁶ (`hp/data/points_series_s12.csv`, 35 points).
From D = 25 down each solve is listed with the one it started from (`data/s12_low.csv`, `s12_walk.py low`).

**The value at D = 20** (*numerical evidence*):

| M | J | start | period |
|---|---|---|---|
| 89 | 3400 | from M 97, J 3400 | 4.217638788 |
| 97 | 3400 | predicted | 4.217542347 |
| 97 | 3400 | from M 97, J 3400, moved by 10⁻⁵ | 4.217542347 |
| 105 | 3400 | from M 97, J 3400 | 4.217616810 |
| 113 | 3400 | from M 105, J 3400 | 4.217615711 |
| 121 | 3400 | from M 113, J 3400 | 4.217615689 |
| 121 | 3400 | from M 121, J 3400, moved by 10⁻⁵ | 4.217615689 |
| 97 | 3800 | from M 97, J 3400 | 4.217542346 |
| 121 | 3800 | from M 121, J 3400 | 4.217615688 |

M = 113 and 121 agree to 2.2×10⁻⁸.  Below them the period swings with M and does not approach steadily: M = 97 alone
is 7×10⁻⁵ off.  J = 3800 moves the period by 4×10⁻¹⁰ at M = 97 and at 121.  A start moved by 10⁻⁵ returns, at M = 97
and at 121.  Higher up the error is smaller.  From M = 97 to 105 the period moves by 2.4×10⁻⁶ at D = 22 and by
1.5×10⁻⁵ at D = 21, where M = 113 then moves it by 2.0×10⁻⁸ more.  The solves at D = 23 to 24.5 have no step in M.

**It is solution 12.**  The branch is continuous from D = ∞, and each start is a polynomial in 1/(D − 2) through the
points before it.  From D = 24.5 to 22 the period that the solve finds is within 1.1×10⁻⁶ of that polynomial.  Three
times a step in D that was too long ended on another root, at D = 32, 36 and 39.  Those roots are solution 11, within
2.1×10⁻⁸ of its stored periods (`s12_walk.py refused`), so the branch followed lies above solution 11.  The number of
sign changes of the field at the center does not tell solutions 9 to 12 apart, and was not used.

**Too few powers look like a failed solve or a wrong period.**  At D = 21, J = 2400 gave 4.016088 and J = 2700 gives
4.016045; at M = 105, J = 3000 then moves it by only 2.7×10⁻⁸.  At D = 24, J = 1420 did not converge and J = 1800 did.
At D = 20, J = 2600 leapt to another root and J = 3400 converged.

**The collocation solver.**  `log_chain.py --exact` converges at D = 30 and 25, within 1.4×10⁻⁸ and 1.3×10⁻⁷ of the
series (`hp/data/points_log_s12.csv`).  At D = 25.5, 24.75, 24, 20.5 and 20, from predicted starts or series states, it
did not converge: the steps did not fall, or grew.  Why is not known, and the value at D = 20 therefore rests on the
series alone.  With a loose `--tol` it stops at the first small step, far from a solution: at D = 25 two such values
differed by 2.6×10⁻⁵.
