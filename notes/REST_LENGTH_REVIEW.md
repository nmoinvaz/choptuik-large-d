# Review of REST_LENGTH.md: the relation for the length of a rest (#1326)

Reviewed: `notes/REST_LENGTH.md`, `solver/newmath/rest_length.py` and its table on `wip/i1326-rest-length`, tip
6e4c97dc4. Reviewer: a session that did not work on it. Notation as in [REVERSAL_FORMULA.md](REVERSAL_FORMULA.md),
[REST_WAVE.md](REST_WAVE.md) and [PERIOD_CLOSURE.md](PERIOD_CLOSURE.md).

## Verdicts

| claim | verdict |
|---|---|
| 1. The tails of the later reversals add up to a part that is not smooth, of known power and size | **holds** (formal). Derived again before reading, the same in every factor |
| 2. From solution 3 alone the next one follows | **holds with a changed sentence.** The numbers are right, their closeness is partly luck, and the bars were wide |
| 3. The size of the tails' part with nothing fitted: 0.94, 0.99, 0.75 | **holds with a changed sentence:** 0.75 belongs in the verdict, and each is uncertain by about 0.1 |
| 4. One relation with the center's field alone, C near 0.95 | **holds with a changed sentence:** C is one number per D for solutions 3 to 6. Its value is no result |
| 5. The further modes fail | **holds:** a real obstacle, no error of algebra. The reason given is not shown |
| 6. The controls exit as told | **holds.** Three outcomes are missing in the text |

## 1. The tails' part, derived independently

*Written 2027-01-02 04:42 UTC, before the note was opened* (commit d0a7b5597). *Known before:* the claim as sent to me,
with the power and Θ = 2.377. *Formal, by hand.*

1. Let a = w₀/2, d = nh/2, U = 𝒯 − X, V = 𝒯 + X. The light cone of a rest is V = 0. The line of the next reversal is at
   χ₁ = (Ue^(−a) + Ve^a)/2 − d.
2. The exact reversal has y = n²/(n + sech²χ) − n + 1, so δy = −4e^(−2 abs(χ)) far from it.
3. In Ψ = ± r^(n/2) δy the growing tail is −4e^(−2d) exp(αU + βV), α = e^(−a) − √n/4, β = e^a + √n/4. It obeys the wave
   equation, 4αβ = 2 − n/4.
4. The solution repeats: Ψ of the boosted point is −e^(−d) Ψ. So the reversal k places later adds
   (−e^(−d))^k · (−4e^(−2d)) Θ_k exp(αUe^(−kw₀) + βVe^(kw₀)).
5. Θ_k is the product over the k lines between. A wave e^(κχ) passes one with the factor
   Γ(1+κ)Γ(κ)/Γ(½+κ)² · (κ − 3/2)/(κ + 3/2). Line m has κ_m = αe^(−(2m−1)a) + βe^((2m−1)a), at D 4: 4.5, 16.5, 61.5, …
6. Each term is smooth at V = 0. The sum is not. Its part that is not smooth is, by the Mellin transform,
   −(4Θ/w₀) e^(−2d) Σ_q Γ(−λ_q) (β abs(V))^(λ_q), λ_q = (d + iπ(2q + 1))/w₀, Θ = 1/Π over all m of the factor.

| D | 3.5 | 4 | 4.5 | 5 | 6 |
|---|---|---|---|---|---|
| Θ | 2.0273 | 2.3773 | 2.7327 | 3.0936 | 3.8319 |

- **Against the note:** with 2β/m = e^(ϑ + w₀/2) and Γ(−λ)Γ(1+λ) = −π/sin πλ this is its coefficient
  4Θe^(−2d) e^(λ(ϑ+w₀/2)) π/(w₀ sin πλ). The Wronskian gives its factor −πI/(2w₀ sin πλ), so I = 8Θe^(−2d)e^(λ(ϑ+w₀/2))
  for C = 1. At D 4 that is −8Θe^(−h). The factor 8, the sign and Θ are right.
- **In units of a push** I get (4Θ/(√2 n²)) e^(−2d + √n U₀/4) (2√n β)^λ, from δy = ± √2 n² μ e^(−pε)/p for a sharp push.
  It agrees with the note's `tails_size` to 3×10⁻⁵ at four states.
- **Checks** ([`rest_length_review.py`](../solver/newmath/rest_length_review.py), exit 1 with `--mutate=line` and
  `power`): the factor of step 5 against an integration of the master equation, 6 digits at four κ; the sum of step 4
  against step 6 at the periods of solutions 3 and 4, 4 to 5 digits.
- **Assumed,** as the note says: exact reversals whose potentials add, and linear tails.

## 2. The next solution from solution 3

**What the test uses.** The step of h comes from the known phase relation (R098) once the rate f is given. Only f is
new. So the question is how well f is found.

| from solution 3 | step of h, D 4 | rate f, D 4 | step, D 5 | rate, D 5 |
|---|---|---|---|---|
| the note | −0.4% | +1.2% | +0.8% | +0.1% |
| its own bar | 5% | 10% | 5% | 10% |
| rival: its own mean rate, put in the phase relation | −4.6% | +6.5% | −2.8% | +5.3% |
| solved rate, put in the phase relation | +0.5% | | +0.9% | |
| equal steps (needs solution 2 as well) | −1.6% | | −0.2% | |
| rate from 2 to 3 carried over (needs solution 2) | −0.1% | +0.8% | −0.5% | +1.9% |
| step rule, PERIOD_CLOSURE.md section 5 (no solution needed) | +0.6% | | +1.1% | |

- **The bars decide nothing.** The mean rate of solution 3 meets both of them too, at all 10 D from 3.8 to 5 where
  solutions 3 and 4 are solved (step −4.9 to −2.8%, rate +5.3 to +7.3%).
- **Better than its rival:** from one solution the rate is found 5 to 40 times closer than by the mean rate. With
  solution 2 known as well, plain continuation is as good.
- **The 0.4% and 0.8% are partly luck.** An error of 5% in the size of c_h/c_A moves the step by about 5% and the rate
  by about 7%. At D 5 the measured c_h/c_A is 10.7% off the closed form that the same theory gives.
- **The fit.** My own reading of the stored responses, linear, with both exponents held, gives steps from −0.9 to −0.5%
  at D 4 and from +0.6 to +1.4% at D 5 over four windows. With pushes up to p = 200 they are off by about −2% and by +6
  to +9%. There the responses no longer follow the law (misfit 3 to 10%).
- **Two cases only,** D 4 and D 5. Solution 2 misses its bar, D 6 is not determined.

**Repeated with a second program** (`rest_length_respond.py`: other points, other integration, same equations; the
stored state gives the first guess).

| solution 2, D 4 | first program | second program |
|---|---|---|
| h | 3.8481543 | 3.8481523 |
| size at the center | 4.1034483 | 4.1034421 |
| change of h and A for p = 11 | −15.803, −8.575 | −15.802, −8.575 |
| p = 36 | 78.80, 119.10 | 78.85, 119.09 |
| p = 85 | 780.7, −328.0 | 780.2, −328.0 |

- **Solution 2 is confirmed:** the eleven pairs of responses agree within 0.1% of their size.
- **Solution 3 is not,** at either D. My scheme does not settle there. On every grid that I tried h and A move together
  in one proportion, and the answer changes with the grid. This speaks about my scheme, not about the note. At solution
  3 the map over half a period magnifies rough errors on the light cone by 77.
- **What speaks for the first program at solution 3:** its responses follow p^(λ−1) with the exponent of the closed
  form, to 0.07% at D 4 and 0.23% at D 5 for p from 11 to 90, and that exponent is not put into the program.
- **A third grid of the first program,** 28 points per domain in place of 24 or 20. At D 5 Newton's method does not
  settle: its last step in h is −2×10⁻³, over the program's own limit of 10⁻⁴. The responses still agree within about
  3%, and they give a size of 1.00, a step 0.1% and a rate 0.8% off. So D 5 stands at the edge of double precision, and
  its numbers are good to about 1%. At D 4 it settles (last step 10⁻⁵) and gives the note's numbers again: size 0.941,
  step 1.835, rate 1.977.

## 3. The size of the tails' part

- The closed form is right (section 1). Over four windows of the fit the three ratios run over 0.74 to 0.76, 0.93 to
  0.95 and 0.97 to 1.01. Windows that reach p = 200 give 0.71 to 0.95.
- **It can fail:** without Θ the three are 1.77, 2.24 and 3.07.
- **The control that the forecast B4 names,** tanh ϑ = 1/s, is not reported in the note. I ran it: at D 5 it gives 3.08,
  so it fires. At D 4 the two angles are the same.
- The reading uses the closed phase of the core's wave, whose last term was found with solutions 2 and 3 at D 4 in view.
  So D 5 is the only blind case.

## 4. C and the missing term

**What is shown.** With one way of reading, C is the same for solutions 3 to 6 within 2.2% and 0.03 of a turn, while the
right side falls by 250. One percent in A changes C by 20%, so this ties A to h to about 0.1%, given the course of the
field. No rival here does that.

**What the constancy does not show:**

- **Its size does not know the mass.** With m² from 1 to 2.5 in place of 1.5 the sizes still agree within 2 to 7%. In
  the note's own control `sum --mutate=mass` the size passes its bar (4.4%, bar 5%). Only the phase fails.
- **It depends on the reading.** C is the mean over two curves, up to 0.7 of the rest. On single curves, z = 0.3 to 1.5,
  and ends from 0.5 to 0.8, the spread over the solutions is 1 to 19%, and the size runs from about 0.9 to 1.3. (One
  case is left out, z = 1.5 to 0.8, where the curve comes too near the light cone.)
- **The solved field gives another C** at D 4: 1.18 to 1.35. The steady tail gives 0.95. (The numbers over the solved
  field, here and below, were read again after the review with the center's clock as the states give it.)

**A term of order one is missing, yes.** The function φ obeys the free equation, but the rest has a reversal at both
ends. The core's wave passes the later reversals too, like the tails in section 1, at its own complex rapidity. That
factor can be calculated. I get 0.60 at +0.26 of a turn at D 4 for the rate F = 2 (0.53 at +0.21 for 1.6, 0.64 at +0.29
for 2.3), the value of the note (`rest_length_review.py factor D F`, formula in its docstring). It takes the quarter
turn away. What is left has the size 0.57 to 0.59 for the steady tail and 0.71 to 0.81 for the solved field, where 1 is
due. So "0.95 to 0.97" is a value without a factor that belongs there, and its nearness to 1 means nothing.

This is the kind of error that my own reading at D = ∞ had: a factor taken at one real place where it has to go along
with a wave of complex rapidity. Here it cannot be repaired inside one rest alone, since φ with the potentials has to be
carried through both reversals.

**The counterpart of g = 0 at D = ∞** ([TAIL_RESONANCES.md](TAIL_RESONANCES.md)): the structure is the same, one complex
amplitude of a part that is not smooth, and two contributions. What decided the case there is missing here: both parts
read at fields that are *not* solutions, and the solutions found as their zeros.

## 5. The further modes

- **No error of algebra.** At D 4 the right sides of all modes have the same size, since e^(λ_q w₀) = −e^d. My
  derivation gives the same.
- **Why the left sides are large:** the test function grows like 1/Γ(1 − λ_q), by 5×10⁴ and 6×10⁸ for q = 1 and 2 at
  solution 3. The flux has to cancel to 1 part in 10⁴ and 10⁸. Up to 0.7 of the rest it cancels by a factor of about 10
  and of 10 to 60 only.
- **So it is a real obstacle for this method:** it asks for the wave over a whole period, reversals included, to 4 and 8
  digits.
- **"They are made at the two ends" is not shown.** With the integral ended smoothly over a fifth of the rest at either
  end they stay at 10³ and 10⁷. That test is weak, because one end covers only a third of a turn of mode 1.

## 6. Controls and forecasts

All commands of section 7 were run from a clean checkout. `steps`, `sum`, `planted`, `power`, `plot --check`, `next` and
`limit` exit 0. `table`, `periods`, `modes`, `solved`, `index` and `pair` exit 1, each for the bar that the note names.
All seven named faults exit 1, and `sum --mutate=rate` exits 0, as told. The tables come back unchanged.

**Told honestly:** the misses of `table` (D 5), `periods`, `modes`, `solved` (D 5 and 6), `index` and `pair`, and the
withdrawn factor. The forecasts are committed before their results, as the history shows.

**Missing in the text:**

1. B4 was written for solutions 3 and 4 at **D 3.5** and solution 4 at D 5 and 6 too. Nothing is said about them.
2. B7's bar for the phase was 0.03 of a turn. The outcome, 0.031, misses it, and the table does not say so.
3. The size passes with the wrong mass (section 4).

**"D 3.5 to 4.5" in verdict 1** is too wide: at D 3.5 only solutions 3 and 4 were read, over the solved field, with C
from 0.95 to 1.04 over the curves.

## 7. Sentences to change

Verdict 4's "0.8 % at D 5" needs the remark that Newton's method does not settle there on 28 points.

| verdict | proposed |
|---|---|
| 1 | "A second relation is found at D 4 and 4.5, up to one complex constant per D that is not derived. At D 3.5 two solutions do not contradict it." |
| 2 | "With one way of reading, left over right side is one number for solutions 3 to 6 within 2% and 0.03 of a turn, while the right side falls by 250. Its value depends on the reading (0.9 to 1.3), and a known factor of 0.60 at a quarter turn is left out of it." |
| 3 | "One part has the size of those tails, with nothing fitted: 0.75 (solution 2) and 0.94 (solution 3) of the closed form at D 4, 0.99 (solution 3) at D 5." |
| 4 | "From solution 3 alone the rate f follows within about 1%, where its own mean rate is 5 to 7% off. With the known phase relation the step of h follows within 1%. Two cases, and 5% in the measured ratio would move the step by as much." |
| section 4 | "They need the wave over a whole period, to 4 and 8 digits." in place of "They are made at the two ends" |
