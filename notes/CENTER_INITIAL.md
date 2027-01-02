# The rest as an initial value problem: does what a reversal leaves behind fix the center's course? (#1326)

Notation of [REST_GAIN_REVIEW.md](REST_GAIN_REVIEW.md): n = D − 2, s = √(D − 1), σ = √2 |φ|, T the proper time left at the center, τ = −ln T,
F = dσ/dτ there, z = ln(r/T), y = (n − 1)(1/|∇r|² − 1), w± = r(Π ± Φ), h half a period. Results are computed unless marked.

## Forecast, before any evolution was run and before any slice was read

**Seen before it was written:** the courses of solutions 1 to 6 at D 4 in the core's own units. l = (dω/dT)^(−1/2) at the reversal,
ω = |dσ/dT|. ω·l against the time since the reversal over l is one curve for solutions 2 to 6 within 0.7 % until 0.5 l, 2 % until 1 l and 3 %
until 2.5 l. T at the reversal is 5.63, 6.19, 6.60, 6.77 and 6.84 l. So most of the growth of F's first peak, 3.63 to 4.71, is the time left T, which the
rest that *follows* sets.

**By hand.**

1. *Data.* On an outgoing light ray u = u₀ the field equations leave one function free, the ingoing part w₊, from the center to the light cone.
   The outgoing part follows from it, since the center is regular. F(τ) until the time v needs w₊ on the part of the ray that arrives until v.
2. *Edge.* F′ = (w₊ − W(F))/W₁(F) is the first order of a response. For a change e^(λτ) of the center, w₊ at z = Z changes by W_λ(Z) =
   W_F + W₁λ + W₂λ² + … The relation has its own rate −W_F/W₁, which is no rate of the field. It is usable where the course is slow
   against 1/|W₂/W₁|.
3. *The last reversal is no mirror.* Seen from the rest after it, its line σ = (d + L)/s runs outward in L = ln r with the speed s = √(D−1) against light's 1. So it
   is a surface in the past. Nothing that leaves the center later can reach it.
4. *Its tail* −4e^(−2χ) falls at the center like e^(−(2sF+2)τ). In solution 4 it is below 1 % after 7 to 8 % of the rest.
5. *What is thrown back* comes from the static field everywhere, the term m² = 2 − n/4 of the wave equation. Along an ingoing ray dz = −(F − 1)dτ,
   and the core's tail falls like e^(−1.33 z) at D 4. So the part that comes straight from the ray at 15 % is e^(−1.33∫(F−1)dτ) of the incoming wave: 10 % at
   30 % of the rest, 2 to 3 % at 45 %, 1 % at 60 % (solution 4). The rest of it is the core's own wave, thrown back. The two are equal 4 % of the rest after the start.

**Forecasts** (D 4, start at 15 % of the rest, error = largest relative miss of F until 60 %).

| | Calculation | Forecast |
|---|---|---|
| a | whole field equations, w₊ of the solved field on one ray | below 0.1 % for solutions 3 to 6 and at D 5. This only tests the program |
| b | the same, but on the ray only the tail of a core with the F and F′ of that moment and the two exact tails of the reversals, no free wave | misses 3 % before 45 % of the rest |
| c | the linear wave between core and cone with the relation of point 2 at the edge, z = 0.6 and 1 | fails for solution 4: over 3 % before 45 %, since second order, some 1 %, is amplified |
| d | growth of a small change of w₊ on the ray at 15 % until F at 60 %, worst shape | 10⁴ in solution 4, ten times more for each further solution |
| e | straight line in artanh(1/F) through F at 15 and 20 % | misses 3 % to 10 % at 60 % |

If (a) and (d) hold, the answer to the question has two parts. Yes by the equations: one ray fixes the course. No in the sense of a cause: a change of 10⁻⁵ gives
another course, so what is known of a reversal to 1 % does not fix it.

**The mass in the core** when it leaves the reversal: in units of l the same for solutions 3 to 6 within 2 %, since the courses are.

**One ray 0.45 before the center's reversal** (2m/r, field less that of the center, rate q_v = dσ/d ln r along the ray; solutions 3 to 6 laid on each other).
Against ln(r/T) they agree within 1 % out to about r = 0.8 T, where the light is that reaches the center at its reversal. Beyond it they part, first in q_v and
most at the shell of the reversal, which sits up to 0.1 farther out in ln(r/T) in solution 6 than in 3, because T at the reversal is 10 % longer against l.
So they part at the shell and not at the core, and most of it is a shift. In units of l, and at the same time before the reversal in units of l, I expect
what is left to be below 2 % out to the far side of the shell. The same for the ray at the reversal itself.

## First outcomes (raw, before the write-up)

- (a) holds: F from one ray at 15 % within 3×10⁻⁹ to 1.2×10⁻⁴ at 60 % (D 4, solutions 3 to 6; D 5, solutions 5 and 6).
- (b) holds: with a steady core and the next reversal alone F is off by 3 % at 16 to 22 % of the rest.
- (c) holds, the pair fails: 3 % at 17 to 25 % of the rest (linear wave), 20 to 28 % (full equations outside the edge), the same on two grids. The straight line
  does better. W₁ changes sign near r = 2.7 T, so the relation exists only inside.
- (d) 2×10², 2×10³ and 3×10⁴ for solutions 3, 4 and 5 at 60 %. Nearly all of it is one shape.
- The slices: the forecast failed. In units of l the fields of solutions 3 to 6 agree within 1 % out to the cone, and what differs sits at the core.
