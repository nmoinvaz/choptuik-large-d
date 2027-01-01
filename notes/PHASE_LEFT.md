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
