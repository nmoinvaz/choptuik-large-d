# Half periods calculated from the dimension alone, within 1.2 to 3.8 % (#1326)

n = D − 2, s = √(D − 1), $`w_0 = 2\,\mathrm{arcoth}\,s`$, $`m^2 = 2 - n/4`$, h half the period, τ = −ln(time left) since
a reversal of the center, F the rate and A the size of √2|φ| there. $`I_0 = T_0`$ is the condition of
[REST_LENGTH.md](REST_LENGTH.md) section 1: the wave of the core has to cancel what the tails of the later reversals
leave on the past light cone at the power $`\lambda = (nh/2 + i\pi)/w_0`$. $`\tanh\vartheta = s/3`$, Θ is the product of
the passages there. The derivation is *formal*. Script [period_from_ends.py](../solver/newmath/period_from_ends.py).
Section 1 was found by the review and here, separately.

**Verdict.**

1. **The step of h from one solution to the next is a closed formula in D,** with nothing fitted (section 1). It is
   within 4.2 % of all 65 solved steps from solution 3 on for D 3.2 to 12, and within 0.5 % (rms) for D 4.3 to 5.3. **It
   fails beyond D 12** and by up to 14 % for solutions 1 and 2.
2. **h itself,** with a constant rate of the center, is 1.2 to 3.8 % too long for solutions 4 to 6, D 3.4 to 5.5
   (section 2). That is 0.07 to 0.18 of a step. Solution 3 is 4.5 to 5.5 % off, 2 about 10 %, **solution 1 59 %** (D 4).
3. **With both ends of the center's course from ONE solved solution** the others follow within 0.7 % at D 4 and 0.2 % at
   D 5 (section 3).
4. **Where two solutions are solved an equal step of h is closer.** This explains h and is no better forecast.
5. **Not explained:** A, 12 to 14 % too small at D 4, and the course of F.

![Half periods calculated from the dimension alone against the solved ones, D 3.4 to 5.5, and the miss in percent](../solver/newmath/period_from_ends.svg)

## 1. A constant rate: the closed form (*by hand*, `derive`, `step`, `formula`)

**One plane wave.** The tail of a steady core is $`c\,e^{gz}`$ with $`(F^2-1)g^2 + nF^2g + 2nF^2 = 0`$. In the plane
this is $`e^{m\rho\sinh(\eta-q)}`$ with $`m\cosh q = g/(\sqrt n F)`$, $`m\sinh q = \sqrt n/2 + g/\sqrt n`$.

**Its flux is** $`-2e^{\lambda q}`$. Against $`\varphi = e^{\lambda\eta}J_{-\lambda}(m\rho)`$, from the cone outward at
fixed η, with p = −sinh(η − q), c = cosh(η − q):

```math
\int_0^\infty\big[\lambda - m\rho\,c\big]e^{\lambda\eta}J_{-\lambda}(m\rho)\,e^{-pm\rho}\,\frac{d\rho}\rho
 = e^{\lambda\eta}(c-p)^{-\lambda}\,[-1-1] = -2\,e^{\lambda q},
```

by the two Laplace transforms $`\int e^{-pt}J_\nu\,dt/t = (c-p)^\nu/\nu`$ and $`\int e^{-pt}J_\nu\,dt = (c-p)^\nu/c`$,
c² = p² + 1. Each gives one. For Re λ > 0 the finite part is the continuation in λ. The same 2 makes 8Θ out of the 4 of
the tails, so it drops out.

**The condition** is then $`\alpha(F)\,h + \beta(F) = 2\pi i j`$, linear in h, with f the factor of the later reversals:

```math
\alpha = \frac{gs}2\Big(F-\frac1F\Big) + n + \frac n{2w_0}\Big(q-\vartheta-\frac{w_0}2\Big),\qquad
\beta = \frac{i\pi}{w_0}\Big(q-\vartheta-\frac{w_0}2\Big) + \ln\frac{c f}{8\Theta}.
```

**The step.** tanh(Re q) = 1/F, so
$`\mathrm{Re}\,\alpha = \frac n4(3-sF) + \frac n{2w_0}(\mathrm{artanh}\frac1F - \mathrm{artanh}\frac s3)`$. Both terms
fall with F and vanish at **F = 3/s**, which long rests approach. With cos(Im q) = −√n/(2m√(F² − 1)) there, one further
turn is

```math
h_{k+1}-h_k = 2\pi\Big/\Big[\frac{\sqrt{n(64-17n)}}4 + \frac n{2w_0}\arccos\frac{-\sqrt{n(n+1)}}{8-n}\Big],\quad n<\tfrac{64}{17};\qquad \frac{4w_0}n\ \text{above (R260)}.
```

| D | 3.2 to 3.4 | 3.4 to 3.8 | 3.8 to 4.3 | 4.3 to 4.8 | 4.8 to 5.3 | 5.3 to 5.9 | 5.9 to 7.5 | 7.5 to 12 | 12 to 21 |
|---|---|---|---|---|---|---|---|---|---|
| steps | 3 | 7 | 7 | 7 | 6 | 4 | 11 | 20 | 35 |
| formula less solved, % | −3.8 to −2.2 | −2.9 to −1.0 | −1.6 to −0.9 | −0.7 to 0.0 | −0.6 to +0.6 | +1.4 to +3.3 | +0.8 to +2.6 | +1.5 to +4.2 | +2.8 to +10.1 |

It need not be the limit for long rests: the solved steps at D 4, 1.843, 1.838, 1.852, do not approach 1.822. h from the
closed form is 1.5 to 6.1 % too long for solutions 3 to 6.

## 2. The sum for a constant rate (`none`, `roots`)

| D | solution 3 | 4 | 5 | 6 | F |
|---|---|---|---|---|---|
| 4 | +4.7 % | +2.6 % | +1.8 % | +1.3 % | 1.76 |
| 4.5 | +5.1 % | +2.8 % | +1.7 % | +1.2 % | 1.64 |
| 5 | +5.5 % | +3.3 % | +2.0 % | +1.3 % | 1.55 |

- A = Fh/2, and the center reverses on the line of the exact reversal. The sum runs from there along ln(r/T) = 0.6 and
  1. Other curves give +0.4 to +4.9 %.
- **One root for each solution and none besides,** D 4, h from 3.5 to 14, F from 1.3 to 3.1, without a solved value as a
  start. The review's own blind search has the same.
- **The fair unit is the step.** A right step with a random offset would miss by 0.25 of it. One *fitted* offset for all
  D does better than the condition (0.08 against 0.13 of a step, review).
- **Seen first, then put in:** the factor f entered REST_LENGTH.md after a missing quarter turn had been seen. Without
  it h is 7 to 8 % off (review).
- **Mass 2** in place of 2 − n/4 misses by −1.2, −3.8, −4.9 % at D 4 (solutions 3 to 5), growing where the right one
  shrinks. So the size of a miss alone does not fix the mass.
- **The level of T₀** by 20 % moves h by 0.4 to 1.0 % (review). So h says nothing about whether the gain of the loop is
  1.

## 3. The ends from one solution (`one`, `ends`, `two`)

Put in for every h: F(τ) of one solution in the first 1.0 and the last 0.5 of its rest, and the place v of its reversal.
Between them artanh(1/F) is the cubic that joins them, plus m sin²πu. Unknown: h and m.

| D | input | solution 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| 4 | 5 | +1.7 % | +0.7 % | | +0.6 % | |
| 4 | 4 | +1.6 % | | +0.2 % | +0.2 % | |
| 5 | 5 | +0.7 % | −0.1 % | | −0.2 % | −0.1 % |

- **Good to about 0.5 %,** not to the digits shown: other ends, stops and curves give −0.6 to +0.8 % (6 from 5, D 4). A
  constant h/k is closer for 4 and 6 from 5 at D 4.
- **Nothing that goes in knows the h that comes out.** v is the distance in the plane between the center's reversal and
  the line of the exact one. 0.05 in it is 0.1 % in h.
- **Size and turn act together.** At the right size the turn falls by 0.53 to 0.58 per unit of h (D 4). The turn alone,
  m held, allows h from 10.2 to 12.0.
- **How well the ends must be known** (6 from 5, D 4): the start 10 % off 0.0 to 0.4 %, the last stretch 1.3 to 2.5 %.
- **Controls.** Mass 2 misses by 2.7 to 8.8 %. The two ends exchanged miss at D 4 (0.5 to 9.6 %), **but not for
  solutions 6 and 7 at D 5** (−0.3, 0.0 %). The next power, $`I_1 = 0`$, is not needed.
- **Carried on from solutions 4 and 5:** +0.21, +0.16, +0.21 % (6 at D 4, 6 and 7 at D 5), an equal step −0.12, −0.06,
  −0.09 %.
- **D 6 and 7: nothing is shown.** The gain of the solved solutions is 0.4 to 4 there, not 1, and solution 7 has no
  root. Run once, without a command.

## 4. Predictions, each committed before its run

| commit | prediction | outcome |
|---|---|---|
| 3053cd4f4 | ends from 4 and 5: within 0.5 to 0.8 %; corrected by the miss at 5 within 0.15 and 0.3 % | first held, second **missed** at D 4 (−0.32 %) |
| 10:09 UTC | ends from one: 1 % at D 4, 0.5 % at D 5 | held in all seven |
| 10:09 UTC | no root between the solutions | held, after an error was found: a loop with 64 points in place of 200 gave false ones |
| 10:28 UTC | D 6 within 1 %, D 7 within 2 % | **missed** |
| d915d6321 | `none` too long by less than 5.5, 3.5, 2.5 % for solutions 4, 5, 6 at all other stored D from 3.4 to 5.5 | held, 33 of 33 |

**Open forecast, 2027-01-02 11:19 UTC.** No step is solved at D 5.3 and 5.5. The formula gives **1.2085 and 1.1376**.
`none` gives the h below. By its misses at the nearest D it should be too long by 5.5 to 6.5 % for solution 3, 2.2 to
2.9 % for 5 and 1.3 to 1.9 % for 6. The formula's step should be 1 to 4 % too long there.

| D | solution 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| 5.3 | 4.1778 | 5.3237 | 6.4916 | 7.6721 |
| 5.5 | 3.9822 | 5.0569 | 6.1525 | 7.2600 |

h of solution 4 is known at both, 3.6 and 3.8 % shorter.

## 5. Checks

Exit 0: `check`, `derive`, `step`, `formula`, `none`, `one`, `roots --kind=none`, `plot --check`. Exit 1 as they must:
`check` and `formula --mutate=sign`, `derive --mutate=three`, `step --mutate=turn`, `none` and `one --mutate=mass`,
`one --mutate=swap`; also `two` (the equal step wins) and `roots --kind=one` (solution 2 fails its bar). Not proved: Θ
and f, which rest on a passage read from a numerical solution.
