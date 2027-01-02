# Oscillators of electronics against the higher solutions (#1326)

Forecasts, written 2027-01-02 before the script of this note was run. Notation as in [REST_LENGTH.md](REST_LENGTH.md).

**Known to me before:** STORY.md and the notes it links, REST_KICK.md on its branch (forecasts and one place in time:
φ₀ = 0.25, shift per unit amp −919, +71, +8.0 at x₀ = 0.1, 0.5, 0.9), and by hand the step π/√(2n − n²/4) of h against
the solved steps at D 3 to 9.7: ratio 1.38 at D 3.005, 1 near D 4.1, 0.81 at 5, 0.42 at 7.

1. *Shil'nikov.* If the closest approach to the static solution were that of a saddle, it would shrink by one factor per
   solution everywhere. Forecast: on the light cone it does, by 15^(5.46/6.93) = 8.5 within 15 %. At the center (least
   rate less 1) it does not: the factor is below 1.3.
2. *Loop.* Gain 1 and one turn more, with the closed-form slopes of ln(core/tails) at the middle of two solutions, give
   both the step of h and the step of A. Forecast at D 4: within 5 % from solution 4 to 5 and 5 to 6; by hand it is 9 %
   off from 2 to 3.
3. *Flip-flop.* A pulse e moves the next reversal by −ln(1 + Ke)/1.464. So the second-order part is 0.732 times the
   square of the first-order one, and at e = −1/K the rest no longer ends with a reversal: −7.4e-4 at x₀ = 0.1,
   φ₀ = 0.25 of solution 2.
4. *Pulse response.* A pulse from the center spreads as a wave with the equation of REST_WAVE.md, whose kernel grows
   like exp(m√(ΔUΔV)) and not like one exponential. By hand, with the center at a fixed distance from O: between the
   arrivals 0.8 and 3 before the next reversal the response grows at the rate 2.5 to 3.2 per unit of arrival time, not
   1.46. One sign, no maximum inside the rest.

**Point 4 changed before it was computed** (07:20 UTC; seen since: points 1 and 2 only). In a rest the static solution
keeps r/r_cone constant along every ingoing ray. So the way through the center is not the only one, and for a pulse at
0.5 or 0.9 the part that scatters on the static region arrives first. On an outgoing cone a pulse δφ makes (D = 4, by
hand) δy = 4√2 [δφ − 2∫e^(−2(a − a'))δφ da'], a = ln r, and Ψ = r δy obeys 4Ψ_UV = m²Ψ with the kernel I₀. Nothing is
fitted. Forecast:

- the three values seen at φ₀ = 0.25 come out with the right ratios of size within a factor 2 and the right relative
  signs; x₀ = 0.1 is the least sure, since it stands at the edge of the core;
- from them the curve over φ₀ follows for each place. It is written below as soon as the integral is done, for the
  experiment to refute.

**Forecast of the pulse response,** computed 07:15 UTC, before any value but the three above is known to me. Shift of
the next reversal per unit amp at D 4, sign as in the three values, each within a factor 2 (`pulse`):

| φ₀ | 0.05 | 0.15 | 0.25 | 0.35 | 0.45 | 0.55 |
|---|---|---|---|---|---|---|
| solution 2, x₀ = 0.5 | 290 | 135 | 61 (seen 71) | 26 | 10.6 | 3.9 |
| solution 2, x₀ = 0.9 | 47 | 27 | 15 (seen 8.0) | 7.8 | 4.0 | 1.9 |
| solution 3, x₀ = 0.5 | 6750 | 2490 | 890 | 300 | 98 | 29 |
| solution 3, x₀ = 0.9 | 530 | 240 | 110 | 49 | 21 | 8.5 |

- From φ₀ = 0.05 to 0.45 in solution 2 the response at 0.5 falls by 27 to 38. One exponential of rate 1.464 gives 9.5
  at every place. This decides.
- The mean of the shifts of a pulse and its opposite is always later, by at least 0.7 times the square of the
  first-order shift.

**Blind forecast for further places,** written after the pulses at 0.1, 0.5 and 0.9 were compared (half way: 12 of 12
within a factor 2; 0.1 in solution 2: wrong sign) and before `rest_kick_places.csv` was opened. Known from the text of
that note: x₀ = 0.2 at φ₀ = 0.05 gives 9.6 times less per amp·x₀ than 0.1 at 0.25, or 9.6 times more. Solution 2, sign
plus, within a factor 2 of

| φ₀ | 0.15 | 0.25 | 0.35 | 0.45 |
|---|---|---|---|---|
| x₀ = 0.2 | 860 | 316 | 108 | 34 |
| x₀ = 0.3 | 400 | 160 | 60 | 21 |

0.3 is expected to hold, 0.2 with a chance of one half, since the core is near.

**Forecasts for the loop,** 07:25 UTC, before the numbers. Known: section 7 of REST_LENGTH.md, REST_GAIN.md, sections 4 and
5 of GROWTH_LOW_D.md, the gravity note.

5. *Zeros.* Two free exponentials fitted to the fields farther than 0.4 from solutions 2 and 3, with no closed form, have
   L = 1 at both within 10 % of a step and at 4 within 25 %. Linear exponents give one point per turn by construction. So
   "the only ones" can be tested only with quadratic exponents, and only inside the fields: none besides 2 and 3.
6. *Count.* The return map has 2k growing multipliers at D 4, the modes and the rate λ_g of the light cone. λ_g is the
   exact root with index μ − 1, a shift of the light cone. So the loop's count is 2k, and one of them is a choice of the
   ray. The calculated phase of the core misses the lag at λ_g by less than 0.2 of a half turn.
7. *Gain.* The factor taken at each moment and the solved field in place of the steady one both raise the size. Their
   product is within 15 % of 1 at D 3.5 to 4.1 for solutions 3 and 4. By hand it is 1.0 to 1.1 for solution 4 at D 4.
8. *Gain from the center alone* (07:30 UTC, before the sum). The steady tail leaves out that the center's rate F falls
   during a rest. To first order in the change y = Φ_F(z) − (dF/dτ) E₂(z), E₂ from the perturbation equations of
   growth_low_d.py. Two identities tested, E₀ = 0 and E₁ = −∂Φ/∂F. With it and the factor at each moment L at D 4 is
   1.05 ± 0.10 in size and within 0.04 of a turn of 0 for solutions 3 to 6. By hand the term adds a third at F = 2.
9. *The same at other dimensions, and the period* (07:33 UTC; point 8 came out 1.025 to 1.035 within 0.013 of a turn).
   D 4.5, solutions 4 to 6, from the tabulated rate: 1.0 ± 0.1 and 0.05 of a turn. D 5: ± 0.2 and 0.1, less sure, since
   C drifted there. With L = 1 in place of a constant that was read, the course of a solution's own rate gives its h and
   A within 0.5 %. The course of solution 3 gives h of 4 to 6 no better than before, 2 to 3 % too small.
