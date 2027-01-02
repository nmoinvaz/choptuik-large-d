# A falling rate and the second condition on the light cone, a second program (#1326)

n = D − 2, s = √(D − 1), w₀ = 2 arcoth s, m² = 2 − n/4, λ_q = (nh/2 + iπ(2q + 1))/w₀. The rate at the center is
arcoth F = y₀ + b t, t the time of the (ln r, φ) plane. Unknowns h, b, y₀ and one offset c₀ of the line ln(r/T) = 0.
*Formal* derivation: [script](../solver/newmath/rest_slope_second.py), [table](../solver/newmath/rest_slope_second.csv).

**Verdict.** This calculation gives **no h and no b.** At the second power the core's wave, taken as a saddle of the
analytic law, is e^7.7 to e^12.5 times what the tails leave (D 3.5 to 5, |b| ≤ 0.06), so the four equations have no
root. A stretch from one reversal to the next gives e^6.8 or more. But the second saddle lies just after the start of
the rest at D 3.5 and before it from D 4 on: the reversal decides the second condition, and a steady core does not
describe it. With no root there is no choice to vary h and b by, and no accuracy to state.

## Choices and forecast, written before any h was computed

**Where the integral along the center begins and ends: nowhere inside the rest.** The core's flux is taken over the
steepest-descent contour of the analytic law, from valley to valley. Reasons:

- At b = 0 this is the flux of one plane wave on the whole ray, 2e^(λq), which is what the first condition uses.
- What the ends of a finite stretch would add comes from where the core stops being steady. That is the reversals, and
  they are counted on the other side as the tails.
- An end inside the rest is a free number. A saddle has none.

It is valid only if the real part of the saddle time lies inside the rest. How far h and b move with a finite stretch
from one reversal line to the next, and with the next order in b left out, will be measured afterwards.

**Forecast.** For D 3.5 to 5 the four equations have a root with b > 0 near each of solutions 3 to 6 (chance 60 %: a
steady core misses the second condition by a factor of thousands, and a slope must make up all of it). If they do:
h within 1.5 % of the solved one for solutions 4 to 6 and within 4 % for solution 3, b h between 0.2 w₀ and w₀.

**Score: missed.** There is no root.

## What was computed

- **The tails at every q** (*by hand*, `tails` on planted sums). The sum over the later reversals leaves
  4Θ e^(−nh) e^(λ_q Q) π/(w₀ sin πλ_q), with Q = artanh(s/3) + w₀/2 and the same Θ at every q. It is not zero.
- **One equation for f = |∇r|²** in (X, φ), X = ln r (*checked symbolically*, `equation`), E = f_X − (n−1)(1−f):
  −E f_φφ + f_φ f_Xφ − 2f f_XX + (n−2) f_φ²/2 + 2f_X² + 2(2nf − 3n + 3) f_X + 4(n−1)(f−1)(nf − n+1) = 0.
- **A slowly changing F** (`core`). f = u(z, F) + ε f₁, ε = dF/dφ, z = X + ∫√2 dφ/F. Each tail of f₁ is
  e^(gz)(α + βz + γz²). With f₁ the full equation is missed at second order in ε.
- **The flux** (`wave`). The core is a superposition of plane waves of complex rapidity q, its saddle kept to the next
  order. On a planted spectrum the formula misses quadrature by 3×10⁻⁵, and by eight times less at half the slope.
- **Why no slope helps.** From q = 0 to q = 1 the excess grows by about e^(2π|Im q|/w₀), Im q taken between the two
  saddles. For rates with |Im F| ≤ 0.6 and 1.02 ≤ Re F ≤ 4 this is at least e^5.0 at D 3.5 and e^7.5 at D 5.
- **Limits.** b h and its long-rest limit are not given by this calculation. Only the tail with Im q < 0 is kept.

## The other calculation, read after the table was committed

[PERIOD_TILT.md](https://github.com/nmoinvaz/choptuik-large-d/blob/083b3c481/notes/PERIOD_TILT.md) (branch
wip/i1326-tilt) has roots. Its sum begins where the line enters the region between the two cones, runs through the
place of the reversal, and is closed at the cone. Its b is per unit of the center's log proper time. At D 4 its h and
its table of solved values reproduce, and its `check` and `score` exit 0. `against`, on its roots of solutions 3 to 6:

| D | I₁/T₁ on its curve 0.6 | mean of its curves 0.6 and 1 | core over tails here, by saddle |
|---|---|---|---|
| 3.4 | 19 to 31 | under 0.1 | e^5.4 |
| 4 | 141 to 298 | under 0.4 | e^6.6 to e^6.7 |
| 4.5 | 1.9×10³ to 7.6×10³ | 0.8 to 2.7 | e^7.7 to e^8.3 |

- **The second condition holds only in the mean of two curves.** On the curve 1.0 the sum is the opposite of that on
  0.6. An exact flux does not depend on the curve, so this is the error of the sum: 1 to 2 % of what a constant rate
  gives at D 3.4 and 4, up to 10 % at D 4.5. T₁ is far below it.
- **By saddle its roots fail.** The saddle is inside the rest in three rows (D 3.4 solutions 4 and 5, D 4 solution 6),
  with e^5.4 to e^6.7. So its roots need the ends of the sum.
- **Chosen after solved values were seen** (its section 4 says so): the beginning, the stop, the curves and the family
  of the rate. The stop taken is the last of the list it is picked from.
- **Its own `choices` at D 4 prints more than its table quotes.** h of solutions 4 to 6 is off by +0.7 to +1.0 % begun
  at F = 4, +1.7 to +2.8 % stopped at 0.05 h and +2.0 to +2.2 % for p = −0.5, against −0.8 to 0.0 % as chosen. For
  solution 6 the last two miss by more than a constant rate, +1.3 %. An early stop has a larger closing part, which its
  rule rejects.
- **Its slope** is off by −11 to +15 % only from solution 4 on. For solution 3 its `score` prints up to +30 %.
- **b h** stays below w₀ in its rows at D 3.4 to 5 (at most 1.32) and in the solved ones (0.6 to 1.16). Its
  long-rest limit was not checked.
- **What survives.** D 3.15 to 3.35 and solution 5 at D 3.4 and 3.45 had not been compared with any version: rms 1.0 to
  1.6 % there against 4.2 to 7.2 % for a constant rate. I found no way to explain that away.

## Checks

`check` and `against` exit 0. Exit 1 as they must: `equation --mutate=coef`, `tails --mutate=sign`,
`core --mutate=source`, `wave --mutate=corr`, `scan --mutate=same`, `against --mutate=onecurve`. Logs, with those of
the other calculation's commands: folder I1326-slope2-desktop-pc of the third raw-data repository, commit 7f043b8.
