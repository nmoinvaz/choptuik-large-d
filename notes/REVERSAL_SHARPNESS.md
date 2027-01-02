# What fixes how sharp the reversal at the center is? (#1326)

Notation of [CENTER_POLE.md](CENTER_POLE.md) and [CENTER_RINGING.md](CENTER_RINGING.md): n = D − 2, s = √(D − 1), h half
a period, F the center's rate, T the time left, T = L l at a reversal and L² = F′ there. Work in progress. Section 3 was
written and committed before any search.

## 1. What the large powers demand of the center (*by hand*, to first order beside the pole)

Beside its pole the center is an isotropic collapse. With the conformal time η ∝ t^(n/(n+1)), t counted from the pole,
the curvature ζ of a small departure obeys ζ_ηη + ζ_η/η = Δζ in n + 1 flat directions. At a regular center

ζ = η^ν ₂F₁(−ν/2, −ν/2; (n+1)/2; X²/η²).

- On the light rays X = ±η of the pole this is singular, unless the series ends. It ends for ν = 2j only, and since each
  coefficient holds (−ν/2)_i squared, its derivative by ν ends too. So t^(pj) and t^(pj) ln t are allowed, p =
  2(D−2)/(D−1), and nothing else.
- **So √2 dφ/dT − 1/(s t) has no whole powers of t at the pole.** The first of these is c₀ = 0, two real numbers.
- Nothing then leaves the pole on a complex light ray. In a solution the demand is met by itself. For a course that is
  put in by hand it is a condition, and a pole pair alone breaks it.
- D = 3 is exempt: there p = 1. The source of c₀ carries the factor D − 3.

## 2. The reading on solved centers

c₀ in units of what a pole pair alone has, from the Fourier coefficients with two orders of the cut.

- About 0.001 for solutions 4 to 7 at D 5 and solution 7 at D 6, 0.002 for solution 6 at D 4.5.
- At D 4 only 0.006 to 0.05: the stored digits end earlier. D 3.5 cannot be read.
- **An error found here:** a first version of the reading gave 0.003 to 0.07 at D 5, rising with the solution. Those were
  lost digits in a sum of large terms, not the solutions.

## 3. Forecast, 2027-01-02, before the first search

The stored searches of wip/i1326-climb at D 4, solution 4, end at L = 5.41 and 6.72 from two starts. Their family of courses
has c₀ of 0.4 to 0.7. Seen before: the solved L (6.60, 4.39, 3.70), and that a family with c₀ = 0 and four harmonics comes
within 0.06 rms of the solved course, with L 1.2 % too large.

1. With c₀ = 0 held, both starts end within 3 % of each other, and within 5 % of 6.60.
2. Solution 5 at D 5 within 4 % of 4.39, solution 5 at D 6 within 4 % of 3.70.
3. Control: with c₀ held at 0.5 instead, L is off by more than 10 %.
4. If 1 fails, c₀ = 0 is a true property of the solutions that does not fix L.
