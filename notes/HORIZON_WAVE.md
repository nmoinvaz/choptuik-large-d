# What sets the size of the wave on the Cauchy horizon

Issue #1332 (task horizwave). Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words are AGENTS.md's.
Code: [`horizon_wave.py`](../solver/cauchy/horizon_wave.py), tables `solver/cauchy/data/horizon_wave*.csv`. Notation as in
[CAUCHY_HORIZON.md](CAUCHY_HORIZON.md) 2: n = D − 2, ω = 2π/Δ, p1 the first harmonic of p on the horizon (the wave P),
m₁ that of m on the past cone.

## 1. Verdict

- **p1 is not the free wave.** The flat-space wave has a closed form (§2, *checked symbolically* at even n and by numbers
  elsewhere). It is zero at every even D, where p1 is not: 56 rows at even D have p1 from 1.2×10⁻⁵ to 7×10⁻², the free wave
  below 10⁻³¹. Of the 135 other rows with cone data 20 are within a factor 2 of it.
- **The mean mass outside the cone explains the wave only up to D 5** (*numerical evidence*, §3). With g replaced by its mean
  the wave is right to 0.6% at D 4 and 1.8% at D 5, and misses the bar (5%, 5°) from D 10 (−36%) to a factor 240 (§3). Adding
  g's 2ω component does not help.
- **The wave is a small remainder of large terms.** It needs g's harmonics to the seventh (units of 2ω) and the cone data's to
  the 47th. A replay that keeps 16 points of the half period misses by 9% (solution 1, D 36) to a factor 160 (solution 3,
  D 20). First order in g (a Born term) is 5 to 240 times too large, so that split fails (§3).
- **Two parts do exist, but not those of the note.** The equations are linear in the cone data, so the wave is exactly A + B:
  A from the first harmonic of the cone data, B from the others. At the dips of solutions 3, 4 and 5 (D 27.9 to 30.5) A and B
  have equal size and angles 166° to 180° apart, so the dip is their cancellation (§4). The parts do not fade and level off
  as the note says: A stops falling at about D 28 and B changes little with D.
- **Large D:** the sizes of A and B stay near 2×10⁻⁵ for solution 1 from D 20 to 60, and p1 is flat to 3% to 6% over a factor
  1.5 to 2.5 in n for solutions 1, 4, 5 and 9. No limit or closed form is derived (§5).

## 2. The free wave

Take g = 0, so K = eˢ, and the first harmonic, m and p proportional to e^{iωτ}. With w = 1 − 1/K and h = n/2 the equations are

```math
(1-w)\,m' = (1-h)\,m - h\,p, \qquad -w\,p' = \Big(\frac{i\omega}{1-w} + 1 - h\Big)p - h\,m .
```

Eliminating m gives a hypergeometric equation, with exponents {0, h − 1 − iω} at w = 0 (the cone), {iω, h} at w = 1 (the
horizon) and {1, 1 − 2h} at ∞. The solution that is smooth at the cone is $`p=p_0(1-w)^{i\omega}\,{}_2F_1(1+i\omega,\,1-n+i\omega;\,
2-h+i\omega;\,w)`$. Gauss's formula at w → 1 and the reflection formula twice give

```math
\frac{|P|}{|m_1|}=\frac{|\sin(\pi n/2)|}{|\sin(\pi(n/2-i\omega))|}=\frac{|\sin(\pi n/2)|}{\sqrt{\sin^2(\pi n/2)+\sinh^2(\pi\omega)}}\;\to\;2\,|\sin(\pi n/2)|\,e^{-\pi\omega} .
```

- **Check against the equations:** `horizon_wave.py flat` integrates them by Taylor steps (independent of the formula) at 10 (n, ω)
  from n = 1.075 to 45: the largest relative difference is 1.8×10⁻¹⁶. The coordinator's `free.py` agrees to 10⁻¹² at n ≤ 45
  and fails above n ≈ 100 (D 150 gives 6.6×10⁻³ for a value that is 0), so its tables for D ≥ 100 are not to be used.
- **Zeros at even n:** C − A = 1 − n/2 in Gauss's formula is not positive, the series terminates, and the solution smooth at
  the cone is (1 − w)^{n/2} times a polynomial in w. It has no part (1 − w)^{iω}, so P = 0. *Checked symbolically* (sympy) for
  n = 2, 4, 6 (`check`). This is the case of the wave equation in even D, where Huygens' principle holds. LIT_REVIEW.md has no
  entry on Huygens' principle, so that link is a remark, not a result.
- **p1 against it** (`horizon_wave.py free`): 191 (solution, D) have cone data. At the 56 even-D ones p1 is 1.2×10⁻⁵ to 7×10⁻²
  and the free wave at most 5×10⁻³²; p1 passes smoothly through D 4, 6, 8, 10, 12. For the other 135, p1/free is 0.087 to 318
  (median 0.385), within a factor 2 for 20.

## 3. The linear wave on the solution's own background

p and m obey linear equations once g(s, τ) is given, and K follows from g by K_s = K(1 − g). `horizon_wave.py run` solves them
in step with the full run of `outer_patch.py` (same cone series, same steps, same bits), with g replaced by (a) its mean over τ
(one complex amplitude for the first harmonic), (b) the mean and the 2ω component, (c) all of g. The bar was written before
the runs (`forecast.md` in the raw folder): |P| within 5% and the angle within 5° of the run.

- **Controls.** All of g on all M points gives the run's wave back to the last printed digit (D 4, D 10: relative difference 0; `check`:
  below 10⁻²⁰, and `--mutate=g` (g scaled by 1 + 10⁻⁶) fails it). With g = 0 the engine gives §2's value to 10⁻⁷ at three (n, ω).
- **(a) passes only at D 4 and 5**, +0.57% and 1.5° at D 4, +1.8% and 2.0° at D 5. At D 10 it is −36% and 12°; above that it is
  a factor 8 to 240 (table). **(b) is not better** (−0.19% at D 4, −37% at D 10, a factor 60 to 2600 above).
- **How much of g.** At D 10 the harmonics of g to 4ω (two harmonics of g, j ≤ 2) give +2.7×10⁻⁴ and 0.6°, to 6ω 5×10⁻⁶; at D 4 j ≤ 2
  gives −1.8×10⁻⁵. At D 20 (solution 1, 16 points) j ≤ 2 gives +226% and −16°, j ≤ 3 −5.9% and 2.7°, j ≤ 4 +0.15%, j ≤ 5 −3×10⁻⁵: the number of harmonics of g that count grows with D.
- **How many points.** The wave is a small remainder: p1 is 10⁻⁴ to 10⁻⁵ of m₁, and the run magnifies an error in high harmonics of
  the data (CAUCHY_HORIZON.md 3). Replays on 16 points of the half period (g to j ≤ 7, m to the 15th harmonic) close to the run to
  10⁻⁵ for solution 1 at D 20 but miss by −9% and 50° at D 36 and by a factor 160 for solution 3 at D 20 (raw folder). The rows below
  use as many points as the run (Mb = M), and the two parts add up to the run to 10⁻¹⁰ or better there.

TABLE

## 4. Two parts

The equations are linear in the cone data, so the wave is exactly P = A + B, A from the first harmonic of m on the past cone and B
from its other harmonics, each computed by its own replay (all of g, as many points as the run). No fit enters, and A + B
reproduces p1 to 10⁻¹⁰ (last two columns of the table). What each part is:

- **First order in g fails.** The Born term of the mean g (column "Born of a") is 5 to 240 times p1. With all of g it is 5.2 (D 4) and
  7.6 (D 10) times p1, from `born_c` of the stored rows. g is not small where it acts, and the wave is not free wave plus a correction.
- **A is not the free wave either.** At D 4 A is 99.7% of p1 and the free wave is 0. At D 20 to 60 A is 5 to 7 times the free wave
  for solution 1 and 0.5 to 3.4 times for solutions 3, 4 and 5; A is not zero at even n.
- **The dips are a cancellation.** In solutions 3, 4 and 5 at D 27.9, 28 and 30.5 A and B are 0.8 to 1.3 apart in size and
  166° to 180° apart in angle, so p1 = |A + B| is the small difference. One step before the dip (solution 4, D 23.3) the angle is 175°
  but |A| = 3.3 |B|; after it (D 34.1) the angle is 131° and p1 rises. Solution 1 never has the angle above 127° and has no dip.
  This is the note's reading of two waves, now computed. It does not fix their sizes as the note does:
  A falls with D like the note's exp(−πω) only until about D 28 (A / (m₁ e^{−πω}) is 0.5 to 1.4 up to D 36, then 3 to 5) and levels
  off at 2×10⁻⁵ (solution 1) to 7×10⁻⁵ (solutions 3, 4, 5); B has the same level.
- **Where B comes from** (solution 1, D 10): the cone's harmonics 1, 3, 5, 7, 9 give 89%, 11%, 0.5%, 7×10⁻⁵, 7×10⁻⁷ of p1. TODO D 36.

## 5. Large D

**The outer problem.** (Derived by hand from the equations of CAUCHY_HORIZON.md 2, not checked symbolically.) On the cone g = O(1) at
every D (the largest g(0) is 0.50, 0.27, 0.18, 0.12 at D 4, 36, 60, 100), and u = p + m obeys
(n/2) u = σ p_σ-type terms of order 1, so for n → ∞ the solution stays on the slow manifold u = O(1/n): p = −m, g = 2m², K_s = K(1 − 2m²), and

```math
(2-K)\,m_s = K\,m_\tau + 2(1-2m^2)\,m .
```

This first-order equation is singular at K = 2. The fast part of u grows like $`\exp\big(n\int \tfrac{2-K}{2K(K-1)}\,dK\big)`$ for K < 2 and decays
for K > 2, so K = 2 is a turning point, and the wave is what the solution has left after it. The scale is s, not σ = n s:

- **Measured** (solution 1, `horizon_wave.py scaling`, TABLE): the mean of g stays at its cone value until s = 0.4 (K ≈ 1.3) at D 36 and
  60 and is below 10⁻³ of it at s ≈ 1 (K ≈ 2.4); |p₁|/|m₁| stays 1.02 until s ≈ 0.7 and then falls, passing 0.5 at K = 2.4 to 2.9. At D 60 the
  amplitude |p₁| is 0.30 at s = 0.5, 6×10⁻⁵ at s = 1.3 (K = 3.3) and 2.2×10⁻⁵ from s = 8. With σ = ns the curves do not collapse
  (half of |m₁| is passed at σ = 6, 18, 36, 67 for D 10, 20, 36, 60).
- **p1 against D** (table below, from the main table, no new runs). Solutions 1, 4, 5, 9: p1 changes by at most 6% over D 55 to 150
  (solution 1), 3% (4, D 55 to 74), 4% (5, D 55 to 79), 3% (9, D 67 to 96.5), while e^{−πω} falls by factors 1.6 to 9. The parts
  A and B of solution 1 are TODO. For solution 1 a fit of p1 in 1/n gives the limit 2.6×10⁻⁵ (degree 1) or 2.8×10⁻⁵ (degree 2), 7% apart; for
  solutions 7, 9 and 11 the two fits differ by a factor 2 and p1 falls with n where that of solution 1 rises.
  These are spreads over fit forms, not errors. No limit is derived, and no closed form is guessed.

TABLE2
