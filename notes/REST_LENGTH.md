# What sets the length of a rest: the core's wave against the tails of the later reversals (#1326)

Notation as in [REST_WAVE.md](REST_WAVE.md) and [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md): $`n = D - 2`$,
$`s = \sqrt{D-1}`$, $`w_0 = 2\,\mathrm{arcoth}\,s`$, h is half the period, $`d = nh/2`$, $`m^2 = 2 - n/4`$,
$`\mu = d/w_0`$, $`\nu = \pi/w_0`$ and $`\lambda = \mu + i\nu`$. A *rest* is the time between two reversals. F is the
rate $`\sqrt2\,d\phi/d\ln T`$ at the center, A the largest $`\sqrt2\,|\phi|`$ there, and f = 2 dA/dh the rate that one
further solution adds. The derivation is *formal*. The numbers are computed.

**Verdict.**

1. **A second relation is found at D 4 and 4.5,** up to one complex constant per D that is not derived. At D 3.5 two
   solutions do not contradict it. The growing tails of all later reversals add up to a part that is not smooth on the
   past light cone. Its size is in closed form. The wave of the core has to cancel it. The phase of this equation is the
   relation of PERIOD_CLOSURE.md. Its size is the second one, between h and A.
2. **With one way of reading, left over right side is one number** for solutions 3 to 6 within 2 % and 0.03 of a turn (D
   4), while the right side falls by 250. Only the center's field enters. The value of this number is no result: it
   depends on the reading (0.9 to 1.3), and a known factor of 0.60 at a quarter of a turn is left out of it.
3. **The misfit is a sum of two parts also where there is no solution** (D 4, section 7). 92 fields with h and A held
   between solutions 2 and 3 are two exponentials within 0.6 %. Both were left free. One is the closed form of the
   tails, 0.79 to 1.05 in size and within 0.04 of a turn. The other over the first changes with h and A like the closed
   form of the core's wave, within 6 %. Between solutions 3 and 4 the core's part makes one full turn about the tails'
   again, 0.96 to 1.01 of their size (14 fields, each read twice). At the solutions alone the tails' part is 0.75
   (solution 2) and 0.94 (solution 3) at D 4 and 0.99 (solution 3) at D 5, each good to about 0.1.
4. **From solution 3 alone the rate f follows within about 1 %** at D 4 and 5, where its own mean rate is 5 to 7 % off.
   With the known phase relation the step of h follows within about 1 %. These are two cases, and 5 % in the measured
   ratio would move the step by as much. The whole solved field of solution 3 is used, and no number from solution 4.
5. **The field at the center alone gives the core's wave, up to one constant** (D 4, section 7). On 65 fields, nearly
   all of them no solutions, the calculated wave is 0.58 to 0.68 of the one that is needed, while the needed one runs
   from 0.29 to 1.36 in size and through the full turn. Its angle is off by +0.12 of a turn for the shortest rests and
   +0.03 for the longest. Why it is about 0.6 and not 1 is open.
6. **The periods are not closed.** The two equations need the shape of the center's field over a rest. With the shape of
   solution 3, h of solutions 4 to 6 is off by −2.0 to −2.9 %. Further equations for the shape exist, one per further
   mode, but the steady core does not give them: **this is the step that fails.**
7. **Nothing is shown for D 5 and up in points 1 and 2.** There the center comes close to the turning point
   $`\rho = \mu/m`$ of the wave, the integral depends on its path, and C drifts.

**On the author's idea** (the center sends something back, weaker in higher solutions, and so the rest lasts longer):
the core does send the wave that decides, but about 0.3 of the way through the rest, when it is steady, and not at its
reversal. The size of the core is no cause: the growing part is its power 2.28 at D 4 because $`8(s-1)/((s+1)(f-1))`$ is
2.25 there (section 5).

![Sizes of both sides of the relation at D 4 against half the period, solutions 2 to 6](../solver/newmath/rest_length.svg)

## 1. Derivation

The plane, its origin O and the perturbation $`\Psi = r^{n/2}\,\delta y`$ are those of REST_WAVE.md section 1. In a rest
$`X = \sqrt n\ln r`$ and $`t = \sqrt{2n}\,|\phi|`$, both from O, with $`t = \rho\sinh\eta`$ and $`X = -\rho\cosh\eta`$.
The cone is ρ = 0. Half a period is η → η + w₀ with $`r^{n/2}`$ falling by $`e^{-d}`$.

1. **The next reversal** seen from the rest before it is one plane wave (*by hand*; `steps`). The exact reversal gives
   $`\delta y = -4e^{-2\chi}`$ at the distance χ, so that

```math
\Psi_0 = -4\,e^{-2d}\,e^{m\rho\sinh(\eta - \vartheta - w_0/2)},\qquad \tanh\vartheta = \frac s3 .
```

2. **The reversals after it.** Number J is the same wave moved by $`J w_0`$ and smaller by $`e^{-Jd}`$. On its way back
   through a reversal it takes the factor $`1/\mathcal T(M)`$ of PERIOD_CLOSURE.md section 3,
   $`M = m\cosh(\vartheta + iw_0)`$, which is negative. All of them together give $`(-1)^J`$ and
   $`\Theta = \prod_{i\ge1}|\mathcal T(M_i)|^{-1}`$, 2.377 at D 4. *Assumed:* the potentials of the reversals add, and
   the wave before a reversal has no part that grows into the past.
3. **Their sum is not smooth.** Each term is smooth at the cone. With v the distance from it, the sum is
   $`\sum_J(-1)^J e^{-Jd}\exp(-v\,e^{Jw_0})`$, and it holds the powers $`v^{\lambda_q}`$,
   $`\lambda_q = \mu + i\nu(2q+1)`$, with the coefficients $`\Gamma(-\lambda_q)/w_0`$ (*by hand*, by Poisson's sum;
   `steps`). In terms of $`e^{-\lambda\eta}J_\lambda(m\rho)`$ the coefficient is
   $`4\Theta e^{-2d}\,e^{\lambda(\vartheta+w_0/2)}\,\pi/(w_0\sin\pi\lambda)`$.
4. **The core's wave** between core and cone repeats in the same way. Its coefficient of $`e^{-\lambda\eta}J_\lambda`$
   is $`-\pi I/(2w_0\sin\pi\lambda)`$ with the flux of Ψ against $`\varphi = e^{\lambda\eta}J_{-\lambda}(m\rho)`$ along
   any curve through one rest (*by hand*, from the Wronskian of $`J_\lambda`$ and $`J_{-\lambda}`$; `steps`).
5. **The field of a solution is smooth,** so the two coefficients add up to zero:

```math
I \equiv \int_{\rm rest}(\Psi\,\partial_n\varphi - \varphi\,\partial_n\Psi)\,ds \;=\; C\cdot 8\,\Theta\,e^{-2d}\,e^{\lambda(\vartheta + w_0/2)} .
```

At D 4 the right side is $`-8\,C\,\Theta\,e^{-h}`$.

**The constant C. Its value is no result.** It would be 1 if φ were a solution also where the reversals act. It is not:
*neglected* are their potentials in φ, and what is missing at both ends of the rest. We did not find C by theory. Two
attempts:

- **A second reading.** The core's wave passes the later reversals too, like the tails in step 2, at its own complex
  rapidity. That factor is 0.60 at +0.26 of a turn for the rate F = 2 at D 4. It takes the quarter turn of C away. What
  is left is 0.57 to 0.59 for the steady tail and 0.71 to 0.81 for the solved field, where 1 is due. I put it in
  **after** the turn was seen. The review ([REST_LENGTH_REVIEW.md](REST_LENGTH_REVIEW.md)) finds that it belongs there.
  The numbers of section 2 are without it.
- φ with the potentials in, by the march of REST_WAVE.md: the result depends on the curve, since further modes are mixed
  in and the ends of the rest are left out. This was done without a script here.

**The dictionary to D = ∞** ([LADDER_LAW.md](LADDER_LAW.md)): the misfit there is the coefficient here, its near part
the core's wave, its far part the tails of the later reversals. Opposite direction is the known relation, equal length
the second one.

## 2. The center's field alone (`sum`, `table`)

Ψ is the outer tail of the steady self-similar core whose rate is F(T) at that moment (REST_WAVE.md section 2), taken
along ln(r/T) = 0.6 and 1, up to 0.7 of the rest. C is the mean of the two.

| D | solution 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| 4 | 0.972 at −0.217 | 0.958 at −0.239 | 0.955 at −0.244 | 0.952 at −0.245 | |
| 4.5 | | 1.248 at −0.211 | 1.263 at −0.230 | 1.286 at −0.238 | |
| 5 | | 1.608 at −0.130 | 1.701 at −0.164 | 1.788 at −0.189 | 1.862 at −0.205 |

- **D 4.5 was kept back** until the rest was written down. Its path is rebuilt from the tabulated rate and from the
  place of the center's clock, which is read from states (`readings`). That way gives C within 0.007 and 0.014 of a turn
  at D 4. At D 5 C moves by 16 % over the solutions, over the bar of 5 %.
- **Where I comes from.** It is made between 0.1 and 0.5 of the rest, where the core is steady, and changes little after
  that.
- **What was chosen:** the two curves, the end at 0.7 and the mean were set with D 4 in view. Ending at 0.5 gives 0.92
  to 1.21. On single curves from ln(r/T) = 0.3 to 1.5 that end between 0.5 and 0.8 of the rest the size runs from 0.9 to
  1.3 and its spread over the solutions from 1 to 19 % (from the review).
- **Controls.** h 5 % too long: 1.9 to 3.6. Mass 2: the phase runs over 0.3 of a turn, but the **size still
  passes its bar,** 4.4 % against 5 %. So the size does not know the mass. Solution k's path with the h of
  solution k − 1: 1/50.
- **A control that does not fire:** a rate F that is 10 % too large on the same path changes C by 4 %. The relation does
  not feel the momentary rate. It feels h (+1 % gives +23 %) and the size A (+1 % gives −20 % and −0.06 of a turn). So
  it ties h to A.

**Over the solved field** (`solved`), at the depths 0.3, 0.4 and 0.5 of the states:

| D | solution | C |
|---|---|---|
| 3.5 | 3 | 0.96, 1.04, 1.00 at −0.21, −0.22, −0.21 |
| 3.5 | 4 | 0.99, 0.95, 0.96 at −0.23, −0.22, −0.20 |
| 4 | 3 | 1.19, 1.26, 1.30 at −0.20, −0.22, −0.19 |
| 4 | 4 | 1.18, 1.23, 1.35 at −0.24, −0.23, −0.21 |
| 5 | 3, 4 | 1.93, 1.96 on the innermost curve, other values on the next ones |
| 6 | 5 | 5 to 270 |

I must not depend on the curve. At D 5 and 6 it does, and nothing is shown there.

## 3. One solution gives the next (`respond`, `next`)

Hold h, and let a push $`(r/R)^p`$ of H close the half period (CENTER_FLIP.md section 5). Its effect on h and A goes
like $`p^{\lambda-1}`$. With a free exponent the responses of solution 2 at D 4 give 2.957 + 2.41 i, where its own area
w has λ = 2.950 + 2.408 i. So two pushes stand for one complex misfit $`c = \sum\mu_i\,p_i^{\lambda-1}`$, and a solution
is a zero of c in the (h, A) plane.

If c is the tails' part plus the core's, $`c = P\,(1 - e^{G})`$, then the complex number $`c_h/c_A`$ at one solution and
the phase of G in closed form give the slopes of its size. The next solution is where G has grown by 2πi. The phase is
$`\arg H^{(1)}_{\bar\lambda}(mb) + \pi\mu - \nu\,\mathrm{artanh}(d/\sqrt{b^2+d^2})`$. Its last term is the rapidity at
which the core's field turns over. It was found with solutions 2 and 3 at D 4 in view.

| D, from solution | size of the tails' part over its closed form | step of h | solved | rate f | solved |
|---|---|---|---|---|---|
| 4, 2 | 0.75 | 1.720 | 1.814 | 2.13 | 1.97 |
| 4, 3 | 0.94 | 1.835 | 1.843 | 1.98 | 1.95 |
| 5, 3 | 0.99 | 1.324 | 1.314 | 1.63 | 1.63 |

**The bars were too wide.** They were 30 %, 5 % and 10 %. A rival that only takes the mean rate of solution 3, with the
known phase relation, meets the last two as well. What the test adds is the rate f:

| from solution 3 | step of h, D 4 | rate f, D 4 | step, D 5 | rate, D 5 |
|---|---|---|---|---|
| this test | −0.4 % | +1.2 % | +0.8 % | +0.1 % |
| its own mean rate | −4.6 % | +6.5 % | −2.8 % | +5.3 % |
| rate from 2 to 3 carried over (needs solution 2) | −0.1 % | +0.8 % | −0.5 % | +1.9 % |

- **D 5 was forecast** before its response was computed. Solution 2 at D 4 was in view when the theory was made, and
  misses the 5 % of the step by 0.2.
- **Partly luck.** 5 % in the size of c_h/c_A moves the step by about 5 % and the rate by about 7 %. At D 5 the measured
  ratio is 10.7 % off the closed form of the same theory.
- **Grids and starts.** With 20 points per domain in place of 24 the steps are 1.719, 1.834 and 1.312. The start must be
  polished by Newton's method first: from the stored state at D 5 the step came out as 1.51, with a fit that missed by
  1.2 % instead of 0.16 %. With 28 points D 4 comes out the same. At D 5 Newton's method does not settle there, so D 5
  stands at the edge of double precision.
- **D 6 is not determined** in double precision: three starts gave 1.37, 1.05 and 1.00, and Newton's method does not
  settle.
- **The size has no fitted number.** With a mass of 2 in the closed forms the three are 0.45, 0.46 and 0.23, and the
  steps 20 to 24 % off. With tanh ϑ = 1/s, the other control of the forecast, D 5 gives 3.08. At D 4 the two angles are
  the same. Without Θ the three are 1.77, 2.24 and 3.07 (both from the review).
- **A second program** confirms the responses of solution 2 at D 4 within 0.1 %. At solution 3 it does not settle
  (review).
- **Planted misfits** come back within 0.4 % (`planted`).
- **Solution 4** was not settled: in double precision its field does not close well enough on a finer grid.

## 4. What is still missing

- **The shape.** Modes q = 1 and 2 of the same sum would bind it. With the steady core their left sides are 10³ and 10⁷
  times the right ones and depend on where the rest is cut (`modes`). They need the wave over a whole period, the
  reversals of the core included, to 4 and 8 digits. That it is made at the two ends is not shown.
- **The constant C(D),** and why it drifts at D 5.
- **Periods from the two relations** (`periods`, `table`), with shape and C of one solution:

| D, from solution | h of 3 | h of 4 | h of 5 | h of 6 | h of 7 |
|---|---|---|---|---|---|
| 4, 3 | | −2.0 % | −2.6 % | −2.9 % | |
| 4, 4 | +3.4 % | | −1.2 % | −1.9 % | |
| 4, 5 | +6.9 % | +1.9 % | | −1.0 % | |
| 4.5, 4 | | | −1.1 % | −1.5 % | |
| 5, 4 | | | −1.2 % | −1.8 % | −2.0 % |

My bar of 1 % is missed. A constant mean rate does about as well (PERIOD_CLOSURE.md section 2).

**The limit of long rests at D 4** (`limit`). The question was whether the step of p = μ tends to √2 or to the 1.408 of
`period_step.py`. With the shape of one solution kept and scaled to longer rests the two relations give:

| shape of | at its own h: step of p, rate f | h twice as long | four times |
|---|---|---|---|
| solution 4 | 1.289, 1.949 | 1.353, 1.884 | 1.379, 1.859 |
| solution 5 | 1.310, 1.946 | 1.359, 1.891 | 1.377, 1.873 |
| solution 6 | 1.324, 1.942 | 1.363, 1.897 | 1.377, 1.883 |

- Straight in 1/h they end at 1.39 to 1.405 for the step and 1.83 to 1.87 for f.
- **They do not decide between √2 and 1.408.** The solved steps are 1.400, 1.396 and 1.406 for solutions 3 to 4, 4 to 5
  and 5 to 6. At the solutions' own h the kept shape gives 1.29 to 1.32, 6 to 8 % less. The change of the shape makes up
  for that, and it needs the further modes.
- **Of √2, one full turn and f = 1.941 the full turn gives way.** Taken at the reversal, as in PERIOD_CLOSURE.md, the
  solved steps make 0.995, 0.983 and 0.983 of a turn. The core sends its wave from inside the rest, so the turn there
  need not be whole. f is at 1.913 already and falls.

## 5. Tried and refuted

- **The growing part as a power of the core's size** (`power`). On the chain of reversals the core's size over the
  cone's is $`e^{-h(f-1)(s+1)/4}`$ up to a constant, so the power is $`8(s-1)/((s+1)(f-1))`$. It meets the states within
  3.4 % at D 4, 5 and 6 (9 pairs). So it only restates f. At D 7 the core fills 70 to 80 % of the cone, and it is off by
  48 to 83 %. The first five powers were known to me.
- **The known relation at every h.** On the field that a push holds at h = 7.506 its phase is 3.889, not 3.317. So it
  does help to select the solutions.
- **A complex index as a repair of the 0.02 of a turn** that each solution falls short (`index`): 0.988 and 0.987 for
  solutions 5 and 6 at D 4.
- **The phase of the core's own tail** as the cause of these 0.02: at mid-rest it moves the other way.
- **Equal sizes at leading order** (`pair`). The ratio moves by 0.36 to 1.2 in its logarithm per solution, so the full
  functions are needed. Every f lies above 3/s and falls toward it. That f tends to 3/s is a *conjecture* at most.
- **A disturbance counts like** $`r^{n/2}`$: it does not. At ln(r/R) = −0.6 a unit push moves h by 43 and 723 in
  solutions 2 and 3, at the core by 0.01 to 0.04 in both.
- **The pole of the center as the source of the exponent** (*by hand*): its distance falls by 0.019, 0.019 and 0.011 per
  solution. Steps of 2.7 in the logarithm would need a frequency above 140, and the sign is wrong.

## 6. Forecasts and outcomes

Each was committed on the branch before it was computed.

| forecast | outcome |
|---|---|
| A1, power from the geometry within 4 %, D 7 off by 20 % | held |
| A2, a disturbance counts like $`r^{n/2}`$ | failed |
| B, equal exponents are no relation for the solved solutions | held |
| B2, circle of c at fixed h | not done: it needs solution 4 on the finer grid |
| B3, next solution with the real index and the exponent −λ | failed: wrong exponent, and a term of the phase missing |
| B4, size within 30 %, next step within 5 %, D 5 | held: 0.99 and 0.8 %. $`c_h/c_A`$ off by 10.7 %, bar 10 % |
| B4, the same at D 6 for solution 3, and for solution 4 at D 4 and 5 | not determined in double precision |
| B4, solutions 3 and 4 at D 3.5 and solution 4 at D 6 | not computed |
| B5, size within 30 % and phase within 0.05 of a turn from F(T) | size held at C = 1, phase failed by a quarter turn |
| B6, D 3.5, 5, 6 over the solved field | held at D 3.5, failed at 5 and 6 |
| B6, periods within 1 % | failed: −2.0 to −2.9 % |
| B7, one C at D 4.5 within 5 % and 0.03 of a turn | held, 3.0 % and 0.027 with the clock read from states. Scored first with it interpolated in D: 1.6 %, and 0.031, a miss |
| B7, the next mode within a factor 2 | failed by 10³ |

## 7. Fields that are not solutions

Written 2027-01-02 05:37 UTC, before the first such field is computed. Known before: everything above and the review.

**Method.** Hold h and the size A at the center. Two pushes $`\mu_i (r/R)^{p_i}`$ of H at the center's reversal close
the half period. For sharp pushes $`c = \sum\mu_i\,g(p_i)`$, $`g(p) = p^{\lambda-1}(1 + a/p + b/p^2)`$, with a and b
read at the same field from how the two $`\mu_i`$ answer to a third push. By hand, with signs: a field that repeats is
smooth on the cone apart from the pushes if

$`c = c_t + c_c`$, $`c_t = -q_0\,a_*\,p_*^{\lambda}/(\sqrt2\,n^2)`$, $`a_* = 4\Theta e^{-2\chi-(3-s)U/4}`$,
$`p_* = mn\,e^{\vartheta}/(s-1)`$.

Here $`c_t`$ is the part of the tails of the later reversals, $`c_c`$ that of the core, χ the distance of the next
reversal on the cone from the ray of the push, U = 2(d − χ), and $`q_0 = \pm1`$ the sign of q_v on the cone there.
$`c_t`$ is a complex number with no free constant, phase included.

**Forecast, D 4, from solution 2 toward solution 3.** With $`u = 1 - c/c_t = -c_c/c_t`$, which is 1 at a solution:

1. *The tails alone.* At a held h, A lowered until the core's part is small: c/c_t settles to one number of size 0.7 to
   1.1 and phase within 0.06 of a turn of 0. Fails if the size leaves 0.5 to 1.5, if the phase misses by 0.12, or if c
   does not settle.
2. *Between the solutions.* On the straight line from solution 2 to 3 the phase of u runs through one turn without
   turning back, and its size stays between 0.6 and 1.6. Fails if u passes near 0 or runs back: then c is no sum of
   these two parts.
3. *The zero.* From held fields that stay away from solution 3 by more than 40 % of the way, ln u as a polynomial of
   second order in h and A gives solution 3 within 2 % of the step in h and 3 % in A. The rival, c itself as such a
   polynomial, must miss by three times as much. If not, the split adds nothing to a continuation.

**Planted first.** (a) A third push of known size at a held field must come back in c within 3 %. (b) A made-up c with
two known parts must give back its parts and its next zero. **Control:** c_t with the mass 2 must fail point 1.

**Changed 2027-01-02 05:39 UTC, still before the first field** (after asking the session that read the two arms at D =
∞):

- Point 1 had the wrong direction. The core's part falls when A is **raised**: the closed form has −2.1 per unit of A in
  its logarithm and +1.9 per unit of h. So: at a held h, A raised by up to 1.2. The bars stay.
- **Both parts free.** Beside the split by $`c_t`$, one fit $`c = e^{\alpha(h,A)} - e^{\beta(h,A)}`$ with α, β complex
  polynomials and nothing taken from the closed form. Its first part must be $`c_t`$ within 0.3 in the logarithm of its
  size and 0.06 of a turn. Point 3 is asked of this fit too.
- **The reading:** c at one (h, A) from three pairs of pushes, ratio about $`e^{w/2} = 1.9`$, p at most 60, within 3 %.
  Two grids at some fields.
- **Planted (a)** uses a shape that the reader does not contain, a bump $`e^{-(\ln X/\epsilon)^2}`$ at the cone. Its c
  follows from its Mellin transform, $`\tfrac12\epsilon^{1-\lambda}\,\Gamma(\tfrac{1-\lambda}2)/\Gamma(1-\lambda)`$ and
  the next orders. Bar 3 %.
- **Zeros,** to be written down before they are looked up in the fit: solutions 2 and 3 from fields that are neither.

**First outcome, 06:29 UTC,** 70 fields between solutions 2 and 3, before any more is computed:

- Both parts free (point of the change above): rms 0.4 %, first part over $`c_t`$ 0.77 to 1.05 at −0.041 to −0.005 of a
  turn. **Held.** The largest |ln| is 0.26.
- Point 2, on the line: the phase runs through one turn without turning back, the size stays between 0.77 and 1.03.
  **Held.**
- Point 3: without the fields near solution 3 the zero is −3.8 % of the step off in h, −0.9 % in A. Bar 2 % and 3 %:
  **missed in h.** The rival has no zero there. The other way round solution 2 comes out +6.4 % and +1.6 % off from 17
  fields.
- Point 1 is open: A is not raised enough yet.
- Planted: three pairs of pushes agree within 0.7 %. The bump came back 10 % off on 20 points and 4 % on 30 at the width
  0.07.

**Forecast for solution 4, written 06:29 UTC, before it is calculated from the fields:** the closed forms of the two
parts, each corrected by the exponential of a linear function of h and A that is fitted to the fields between solutions
2 and 3, have their next zero at h = 7.506 within 5 % of the step from 3 to 4, and at A = 7.690 within 5 %. The rival,
equal steps, is −1.6 % and −0.8 % off, so this shows at most that the split carries on.

**Solution 4, 06:29 UTC:** zero at h 7.4979, A 7.6691, off by −0.4 % and −1.2 % of the step. **Held.** Solution 3 from
the same form, without the fields near it: −3.9 % and −1.2 %. All fields used lie between h 3.85 and 5.66.

**Forecast for solutions 5 and 6, written 06:29 UTC before they are calculated:** the same function, three and four
turns on, within 10 % of a step in h and in A. The rival, steps equal to that from 2 to 3, is −2.9 % and −4.9 % of a
step off in h.

### Outcome (06:49 UTC)

![From one solution to the next the core's wave makes one full turn](../solver/newmath/rest_held.svg)

99 rows, 92 of them fields that count, from h 3.85 to 5.66 and A 4.10 to 5.90 (`rest_held.csv`). One is solution 2, one
solution 3: the walk from solution 2 arrives there with both pushes below 10⁻⁹.

| forecast | outcome |
|---|---|
| both parts free: first part the tails' within 0.3 in ln and 0.06 of a turn | **held:** 0.79 to 1.05, −0.042 to −0.004 of a turn, rms 0.6 % |
| point 2, one turn from solution to solution, size 0.6 to 1.6 | **held:** never back, 0.77 to 1.03 |
| point 3, solution 3 without the fields near it, 2 % of the step in h and 3 % in A | **missed in h:** −3.9 % and +0.4 %. Solution 2 the other way round: +3.9 % and −0.2 % |
| point 3, the rival (one polynomial) three times as far | held: it has no zero near 3, and misses 2 by 105 % |
| point 1, the tails alone | **not decided:** the core's part never fell below 0.19 of the tails'. As the bar was written it fails, c/c_t runs up to 1.27 |
| three pairs of pushes, 3 % | held, 0.7 %. Two grids (20 and 28 points) agree within 0.02 % |
| a planted bump, 3 % | 2.3 % at the width 0.1, 4.4 % at 0.07 |
| solution 4 within 5 %, 5 and 6 within 10 % of a step | held, −0.4, +0.1 and +0.3 % in h, but see below |

**The core's part** (`core`). The slopes of ln(core/tails) in the middle of the fields, from the free fit and from the
closed form of section 3:

| | from the fields | closed form | mass 2 | without the term ν artanh(d/√(b²+d²)) |
|---|---|---|---|---|
| in h | 1.97 − 0.63 i | 1.88 − 0.56 i | 1.86 − 0.45 i | 1.88 − 0.83 i |
| in A | −2.00 − 2.88 i | −2.08 − 2.89 i | −2.06 − 3.30 i | −2.08 − 2.67 i |

The closed form is within 6 %, the two controls are 11 % off. The bar was set after these numbers were seen.

- **One part alone** does not describe the fields: its rms is 0.26 to 0.7 (`fit --mutate=one`).
- **The fit can find a zero and its parts** in a made-up sum of Hankel functions at the same places, within 1.4 % of the
  step and 3 % (`plant`). With the first 40 fields, mostly on two lines, it could not. A first version of this check
  could not fail, since it was started on the answer.
- **Solutions 4 to 6 are no proof.** The hits need solutions 2 and 3 among the fields, which pin the function. Without
  the fields within 0.4 of either, the zeros are −7.5, −11 and −15 % of a step off in h (`beyond --far=0.4`). A core
  with the wrong mass does as well. The known phase relation with the rate from 2 to 3 carried over gives h as closely
  (0.0, +0.2, −0.3 %), and drifts in A by +0.7, +2.9 and +5.3 %, where this is at −1.2, −1.1 and −0.9 %.
- **The tails' part is not exactly its closed form.** It reads 0.79 at h 3.85 and about 1 at h 5.66. The reading is good
  to a few percent, so the difference at short rests is real. Terms that fall with the length of the rest are neglected
  in the closed form.
- **Whether C of section 2 is the factor of the later reversals** is not decided by this. It needs the core's wave
  calculated from the center's field of each held field.

### Between solutions 3 and 4, and 4 and 5: forecast

Written 2027-01-02 06:54 UTC, before the first field there. Straight lines in h and A, one walk from each end.

- The core's part over the tails makes one turn per step and never runs back. Its size stays between 0.77 and 1.03, as
  from 2 to 3.
- **How good c is there** is read from two pairs of pushes. The tails' part is about 15 times smaller per solution in
  the field, so rounding counts more. A field whose two readings differ by more than 5 % is left out and counted.
- **Solution 1 to 2** is not walked. The closed form takes the field on the cone to be at rest when the push is put in,
  and the next reversal to be the exact one. Solution 1 has no rest: |g| stays below 0.82 on its cone. So the tails'
  part has no meaning there.

**Outcome from 3 to 4, 07:42 UTC** (`line`, rows with the pair 3-4 in `rest_held.csv`). The forecast **held**: the
core's part makes 1.001 turns and never runs back. Its size stays between 0.96 and 1.01 of the tails' closed form,
closer to 1 than from 2 to 3. The two readings differ by at most 0.8 % of the tails' part, so no field was left out. At
solution 4, which the walk started from, c is 0.5 % of it, where it should be 0.

**From 4 to 5: no result.** From solution 4 upward one field closed, h 7.599, with the core's part 0.997 of the tails at
−0.051 of a turn. Its second reading did not converge, so it is left out by the rule, and the steps after it failed for
20 minutes. It is not in the table.

**From 4 to 5, walked on 2027-01-02 (`line`, rows `line45r1` of the pair 4-5).** The walk up from solution 4 (h 7.506,
A 7.690) closed 8 fields to h 7.99 (the first is solution 4) in steps of 0.06, and then stopped. The core's part is
1.00 to 1.03 of the tails' closed form on the 6 fields that pass, and turns by −0.207 at h 7.88, never back; the turn
to solution 5, at h 9.34, was not reached. The two readings part by 0.3, 0.3, 0.8, 1.2, 1.9 and 4.9 % of the tails'
part up to h 7.88, by 8.5 % at h 7.99 (left out), and the second reading at h 7.80 did not converge (left out). So the
forecast's 5 % is reached at h 7.9, not at h 8.9. No walk came down from solution 5: the flow solver's state of it,
read onto these grids, has a closing residual of 5.6e-8, but Newton's first step from it is 0.067, against 3e-5 from
solution 4. The 1-norm condition estimate of the closing matrix is 5.3e18 there and 7.7e15 at solution 4; its smallest
pivots, 7.2e-12 and 4.1e-9, are in the last piece and the two pushes, where the loop is closed. The largest entry of
each piece's block is between 1.4 and 3.2, so nothing is lost inside a piece. The elimination and the evolution of the
pieces would have to be in double-double, as in the flow solver, to go past h 7.9 (`I1326-line45-dh170` of the third
raw-data repository, commit 5a4a38f, `r1/cond.log`, `cond2.log`, `iter5.log`).

### The core's wave from the center's field, off the solutions: forecast

Written 2027-01-02 06:53 UTC, before it is computed. **Question:** at the solutions the core's wave as calculated from
the center's field, with the factor of the later reversals (REST_LENGTH_REVIEW.md, `factor`), is about 0.59 of the one
that is needed. Is it the same number on all held fields?

- *Needed:* N, the second part over the first of the free fit of `fit` (orders 1, 2). It is 1 at a solution.
- *Calculated:* K = I/(right side) × factor(F), I as in section 2 (steady core, ln(r/T) = 0.6 and 1, up to 0.7 of the
  rest), F at 0.3 of the rest.
- *Read:* Q = K/N on every held field whose center's path can be had.

**Known before:** Q is 0.595 at +0.119 of a turn at solution 2 and 0.586 at +0.046 at solution 3. So the angle is not
the same at the two.

| decision | rule |
|---|---|
| one constant is missing | rms of ln of the size below 0.08 and of the angle below 0.025 of a turn, and no more than 0.1 and 0.03 of a turn of change over the plane by a linear fit in h and A |
| a term is missing | a linear fit in h and A halves the rms, and changes by more than 0.2 in ln or 0.08 of a turn over the plane |
| neither | undecided |

**I expect a missing term,** in the angle at least, with the size between 0.5 and 0.7 on all fields.

**Controls:** the path of a held field read with a half period 3 % too long, and the mass 2, must change the verdict or
the slopes by more than the bars. **Check of the path:** at solutions 2 and 3 the path taken from the held field's own
grid must give the C of `sum` within 1 % and 0.005 of a turn.

**First outcome, 07:44 UTC,** 34 fields between solutions 2 and 3, parB still to come: calculated over needed is 0.585
to 0.664 at +0.046 to +0.124 of a turn. The needed wave runs from 0.41 to 1.36 in size there and through a full turn. By
the rule: **undecided.** The size passes as one constant (rms 0.039, change 0.085). The angle does not: rms 0.023, 0.005
about a plane, change 0.070.

**Forecast for the fields between 3 and 4, 07:44 UTC, before their paths are read:** if the slope of the angle is an
effect of short rests and one real constant is left for long ones, calculated over needed is 0.55 to 0.61 on all of
them, and the angle falls from +0.046 to +0.024 of a turn and lies between 0.01 and 0.06 on the way. Needed is here 1 −
c/c_t, since there is no free fit for this pair. It fails if the size leaves 0.52 to 0.64 or the angle −0.01 to 0.08.

**Outcome, 07:47 UTC** (`wave`, `rest_held_wave.csv`).

![The core's wave, calculated from the field at the center, against the wave that is needed, in size and in angle](../solver/newmath/rest_held_wave.svg)

- **Between 3 and 4 the forecast held:** calculated over needed is 0.577 to 0.610 at +0.027 to +0.043 of a turn on 13
  fields, while the needed angle runs through the whole turn.
- **What is missing is one real constant, about 0.6 at D 4,** and an angle that dies out as the rests get longer: +0.114
  of a turn at solution 2, +0.046 at 3, +0.027 at 4, and +0.02 at 5 and 6 (from section 2). With more paths, 52 fields
  between 2 and 3 (08:08 UTC), the numbers stay: 0.585 to 0.676, rms 0.043 of the size and 0.022 of a turn, 0.006 about
  a plane. The committed rule calls them *undecided*, since the angle changes by 0.070 over them and 0.03 was allowed.
  That a constant is left for long rests is the reading of both pairs together, and was forecast for the second.
- **So the center's field gives the core's wave off the solutions too,** up to this constant: over needed sizes from
  0.29 to 1.36.
- **Controls.** With the mass 2 the numbers between 3 and 4 run from 0.53 to 5.4 at any angle. With h 3 % too long they
  are 0.90 to 0.98, so a small error in h or in the place of the path looks like a constant of this kind. The path
  itself is checked: at solution 2 it gives the C of `sum`, 0.988 at −0.144.
- **Not shown:** where the constant comes from. The solved field in place of the steady tail gives 0.71 to 0.81 at the
  solutions (section 1), so part of it is the steady tail and part is not.

## 8. Reproduce

The states are those of [CENTER_FLIP.md](CENTER_FLIP.md) section 7, in `../core-states`. From the repository's root:

```sh
S=solver/newmath/rest_length.py
for c in steps sum planted power "plot --check" table periods modes next limit index pair; do python3 $S $c; done
python3 $S solved ../core-states
python3 $S respond ../core-states
python3 $S readings ..
```

`steps`, `sum`, `planted`, `power`, `plot --check`, `next`, `limit`, `respond` and `readings` exit 0. The others exit 1:
each misses a bar that is told above. Planted faults that exit 1: `steps --mutate=tail`, `sum` and `flux`,
`sum --mutate=mass` and `period`, `power --mutate=boost`, `next --mutate=mass`, `readings --mutate=edge` and `offset`.
`sum --mutate=rate` exits 0, see section 2. `index` exits 1 already without a fault, so `index --mutate=index` shows its
effect in the numbers only. The numbers are in `rest_length.csv`. `readings ..` takes the folder that holds the clones
of the raw-data repositories, and the `flow_period` program of `solver/newmath`, built or named by FLOW_PERIOD_BIN.

Section 7 is `solver/newmath/rest_held.py`:

```sh
S=solver/newmath/rest_held.py
for c in line core plant beyond wave "plot --check" "plotwave --check" fit tails; do python3 $S $c; done
python3 $S start ../core-states 2 K2.pkl
python3 $S walk K2.pkl ROWS.jsonl END.pkl 3.9,4.155,0.07 5.662486,5.889468,0.17
python3 $S pairs END.pkl --points=28
python3 $S again K2.pkl OUTDIR line23 line23b
python3 $S paths OUTDIR
```

`line`, `core`, `plant`, `beyond`, `wave`, `plot --check` and `plotwave --check` exit 0. `fit` and `tails` exit 1, each
for the bar that is told above. Planted faults that exit 1: `core --mutate=mass` and `turn`. `fit --mutate=one` and
`tails --mutate=mass` or `sign` show their effect in the numbers, since the two commands exit 1 already. A walk goes on
from END.pkl. `enter` puts the rows into `rest_held.csv`.
