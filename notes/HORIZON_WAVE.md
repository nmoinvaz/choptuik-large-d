# What sets the size of the wave on the Cauchy horizon

Issue #1332 (task horizwave). Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words are
AGENTS.md's. Code: [`horizon_wave.py`](../solver/cauchy/horizon_wave.py), tables `solver/cauchy/data/horizon_wave*.csv`.
n = D − 2, ω = 2π/Δ, p1 the first harmonic of p on the horizon (the wave P), m₁ that of m on the past cone.

## 1. Verdict

- **p1 is not the free wave.** The flat-space wave has a closed form (§2), zero at every even D. p1 is not: at 56 even D
  it is 1.2×10⁻⁵ to 7×10⁻². At the 135 other D with cone data only 20 have p1 within a factor 2 of it.
- **The mean mass outside the cone explains the wave only up to D 5** (§3, *numerical evidence*): 0.6% at D 4, 1.8% at D
  5, then −36% at D 10 and a factor 8 to 240 above. Adding the 2ω part of g does not help; at D 20 g is needed to 8ω.
- **Two parts, computed, not read off angles** (§4). The equations are linear in the cone data, so the wave is exactly A
  + B, A from their first harmonic, B from the others. At the dips of solutions 3, 4, 5, 7 (D 27.9 to 34) A and B are
  within a factor 1.7 in size and 159° to 180° apart: the dip is their cancellation. First order in g fails as a split.
- **The parts are not the note's.** B changes slowly with D (solution 1: 2.2, 2.3, 2.1, 1.9×10⁻⁵ at D 20, 36, 60, 100;
  solution 4: 6.1, 4.9, 4.0, 3.6×10⁻⁵ at D 23, 28, 34, 39). A falls like exp(−πω) only to about D 28, then stays at
  2×10⁻⁵ to 9×10⁻⁵ (§4).
- **Large D** (§5): the wave forms at K between 2 and 5, not in a layer of thickness 1/n. p1 changes by 3% to 9% over D
  55 to 150 (solutions 1, 4, 5, 7, 9). No limit or formula is derived.

## 2. The free wave

Take g = 0 (K = eˢ), m and p ∝ e^{iωτ}. With w = 1 − 1/K and h = n/2 the equations are

```math
(1-w)\,m' = (1-h)\,m - h\,p, \qquad -w\,p' = \Big(\frac{i\omega}{1-w} + 1 - h\Big)p - h\,m .
```

They give a hypergeometric equation with exponents {0, h − 1 − iω} at w = 0 (the cone), {iω, h} at w = 1 (the horizon)
and {1, 1 − 2h} at ∞. The solution smooth at the cone is
$`p=p_0(1-w)^{i\omega}\,{}_2F_1(1+i\omega,1-n+i\omega;2-h+i\omega;w)`$. Gauss's formula at w → 1 and the reflection
formula twice give

```math
\frac{|P|}{|m_1|}=\frac{|\sin(\pi n/2)|}{|\sin(\pi(n/2-i\omega))|}=\frac{|\sin(\pi n/2)|}{\sqrt{\sin^2(\pi n/2)+\sinh^2(\pi\omega)}}\to 2\,|\sin(\pi n/2)|\,e^{-\pi\omega} .
```

- **Against the equations:** `horizon_wave.py flat` integrates them by Taylor steps, without the formula, at 10 (n, ω)
  to n = 45: the largest relative difference is 1.8×10⁻¹⁶. The coordinator's `free.py` fails from n = 98.
- **Zeros at even n:** C − A = 1 − n/2 is a non-positive integer, the series terminates, and the solution is
  $`(1-w)^{n/2}`$ times a polynomial, with no part $`(1-w)^{i\omega}`$. *Checked symbolically* (sympy) for n = 2, 4, 6.
  This is the even-D case of Huygens' principle; LIT_REVIEW.md has no entry on it, so that is a remark.
- **p1 against it** (`horizon_wave.py free`): p1 of solution 1 passes smoothly through D 4, 6, 8, 10, where the free
  wave is below 10⁻³¹; for the 135 other D, p1 / free is 0.087 to 318, median 0.385.

## 3. The linear wave on the solution's own background

`horizon_wave.py run` solves p, m and K, linear once g(s, τ) is given, in step with the full run of `outer_patch.py`
(same cone series, steps, bits), with g replaced by (a) its mean over τ, (b) the mean and the 2ω part, (c) all of g.
Bar, written before the runs (`forecast.md`): |P| within 5% and the angle within 5°.

- **Controls:** all of g on all M points gives the run's wave back digit for digit (D 10; `check`; `--mutate=g` fails
  it); g = 0 gives §2's value to 10⁻⁶; the run's angle is `horizon_phase.csv`'s to 0.01° where they share a case
  (`check --stored`). The replays share the equations and stepping with `outer_patch.py`; §2 is what is independent.
- **(a) passes at D 4 and 5**, and in size only for solution 3 at D 10 (+4.2%, −31°); then −36% (D 10) to ×240. **(b) is
  no better:** −0.19% at D 4, −37% at D 10, ×60 to ×2600 above. At D 20 (solution 1) g to 4ω gives +226%, to 6ω −5.9%,
  to 8ω +0.15%, to 10ω −3×10⁻⁵.
- **Points:** the wave is a small remainder, so the rows use all M points: on 16 the replays miss by −9% and 50°
  (solution 1, D 36) and ×160 (solution 3, D 20).

| sol | D | omega | p1 | free / p1 | a: mean g | b: + 2w | Born of a / p1 | A / p1 | B / p1 | angle A to B |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 4 | 1.824 | 1.213e-03 | 0 | +5.7e-03, +1.5 | -1.9e-03, -0.0 | 5.46 | 0.997 | 0.0076 | +66 |
| 1 | 5 | 1.950 | 1.041e-03 | 2.6 | +1.8e-02, +2.0 |  | 5.02 | 0.992 | 0.00982 | -38 |
| 1 | 10 | 2.492 | 1.676e-04 | 0 | -3.6e-01, +12.3 x | -3.7e-01, +22.0 x | 9.56 | 0.891 | 0.112 | +15 |
| 1 | 20.0437 | 2.976 | 3.362e-05 | 0.17 | +7.1e+00, -93.5 x |  | 35.5 | 1.21 | 0.657 | +124 |
| 1 | 36.0732 | 3.283 | 2.531e-05 | 0.12 | +3.4e+01, +100.0 x | +3.3e+02, +26.4 x | 43.8 | 0.736 | 0.901 | -105 |
| 1 | 60.3063 | 3.473 | 2.242e-05 | 0.24 | +1.2e+02, +12.7 x | +1.6e+03, -106.2 x | 61.7 | 1.22 | 0.954 | -127 |
| 1 | 100 | 3.601 | 2.354e-05 | 0 | +2.4e+02, -98.7 x |  | 63.9 | 1.19 | 0.817 | -124 |
| 3 | 10 | 1.606 | 2.719e-03 | 0 | +4.2e-02, -30.9 x |  | 29.5 | 1.02 | 0.0707 | +108 |
| 3 | 20.1407 | 2.512 | 1.610e-04 | 0.67 | +8.4e+00, -7.5 x | +6.2e+01, -91.5 x | 32.8 | 1.35 | 0.371 | -162 |
| 3 | 27.8642 | 2.885 | 1.302e-05 | 2.3 | +1.5e+02, +102.6 x | +1.6e+03, -7.0 x | 238 | 2.64 | 3.42 | -168 |
| 3 | 39.11 | 3.230 | 5.367e-05 | 0.79 | +6.7e+01, -3.5 x |  | 39.6 | 1.36 | 0.647 | -136 |
| 4 | 23.2826 | 2.529 | 1.381e-04 | 3.2 | +1.6e+01, -35.2 x |  | 47.8 | 1.44 | 0.441 | -175 |
| 4 | 28 | 2.767 | 1.160e-05 | 0 | +2.4e+02, -54.2 x | +2.6e+03, -178.5 x | 72.2 | 5.23 | 4.23 | +180 |
| 4 | 34.116 | 3.009 | 5.100e-05 | 0.35 | +7.4e+01, +13.6 x |  | 32.9 | 1.33 | 0.785 | -131 |
| 4 | 38.9488 | 3.163 | 6.424e-05 | 0.9 | +7.4e+01, -23.8 x |  | 39.4 | 1.33 | 0.555 | -137 |
| 5 | 30.5 | 2.770 | 1.910e-05 | 8.3 | +2.2e+02, -21.3 x |  | 330 | 3.2 | 2.46 | -166 |
| 7 | 34 | 2.746 | 3.603e-05 | 0 | +2.0e+02, -63.1 x |  | 177 | 2 | 1.18 | -159 |

## 4. Two parts

Each part is its own replay with all of g; no fit enters. A and B are sizes over p1; the angle is from A to B.

- **First order in g fails:** the Born term of the mean g is 5 to 330 times p1, and 5.2 and 7.6 times with g to 2ω (D 4)
  and 6ω (D 10). A is not the free wave: it is 99.7% of p1 at D 4, where that is 0, and 0.4 to 7 times it elsewhere.
- **The dips are a cancellation:** at D 27.9 (solution 3), 28 (4), 30.5 (5) and 34 (7), |A|/|B| is 0.77, 1.24, 1.30,
  1.69 and the angle 168°, 180°, 166°, 159°. Solution 4 before the dip (D 23.3) has 175° but |A| = 3.3 |B|; after it (D
  34.1, 38.9) 131° and 137°. Solution 1 has 105° to 127° at D 20 to 100 and no dip. This is the note's reading of two
  waves, now computed.
- **Their sizes are not the note's:** A / (m₁ e^{−πω}) is 0.5 to 1.4 up to D 36, then 3.0 (solution 4, D 38.9), 3.4 (3,
  D 39), 4.7 (1, D 60) and 9.0 (1, D 100). From D 28 on A is 1.9×10⁻⁵ to 8.5×10⁻⁵ (in solution 4 it rises again: 6.1,
  6.8, 8.5×10⁻⁵ at D 28, 34, 39) and B 1.9×10⁻⁵ to 4.9×10⁻⁵. Both are about p1 at large D; neither follows exp(−πω).
- **Which harmonics** (cone harmonics 1, 3, 5, 7, 9 in units of p1): solution 1, D 10: 0.89, 0.11, 0.005, 7×10⁻⁵,
  7×10⁻⁷; D 36: 0.74, 0.78, 0.12, 0.012, 9×10⁻⁴; solution 4, D 28 (the dip): 5.2, 3.8, 0.61, 0.14, 0.043, the first two
  172° apart. At large D B is mostly the third harmonic, and the dip is mostly the cancellation of the parts of
  harmonics 1 and 3.

## 5. Large D

- **The scale is s, not n s** (solution 1, `horizon_wave.py scaling`). At fixed s the profiles of D 36 and 60 are close
  up to s = 0.8 (K = 2): |p₁| is 0.35 and 0.39 at s = 0.4, 0.045 and 0.035 at s = 0.8; the mean of g is 0.9 and 1.5 of
  its cone value at s = 0.4 and 0.02 of it at s = 0.8 in both. Beyond K = 2 they part: |p₁| is 9.6×10⁻³, 3.3×10⁻³ and
  7.0×10⁻⁴ at s = 1 for D 36, 60, 100, and 2.2×10⁻⁵ from s = 8 at D 60. |p₁|/|m₁| is 1.02 (p = −m) up to s = 0.3 (K =
  1.3) and 0.87 at s = 0.5; it falls through ½ at σ = ns = 6, 18, 36, 67 for D 10, 20, 36, 60 (K = 1.8 to 2.9), so there
  is no collapse in σ, and only to 0.6 at D 100 (K = 2.5).
- **Leading order** (by hand, not checked): u = p + m obeys (n/2) u = K p_τ + (1−g) p − (1−K) p_s, so for n → ∞ u =
  O(1/n), p = −m, g = 2m² (D 36 on the cone: g = 0.152, 2⟨p²⟩ = 0.161) and $`(2-K)\,m_s = K\,m_\tau + 2(1-2m^2)\,m`$.
  The fast part of u grows like $`\exp(\tfrac n2\!\int\!\tfrac{2-K}{K(K-1)}dK)`$ for K < 2 and decays for K > 2.
  *Conjecture*: K = 2 is a turning point. It is incomplete: from K = 1.6 to 3.7 (D 36) that factor is 18, |p₁| falls by
  1500.
- **p1 against D:** over D 60 to 150 it rises 9% for solution 1; solutions 4, 5, 9, 7 change by 3%, 4%, 3%, 4% (D 55 to
  74, 55 to 79, 67 to 96.5) while e^{−πω} falls by 1.9 to 5. Fits of solution 1 in 1/n give 2.6×10⁻⁵ (degree 1) and
  2.8×10⁻⁵ (degree 2): spreads over fit forms, not errors. At D 100 A = 2.8×10⁻⁵ and B = 1.9×10⁻⁵ (D 60: 2.7 and 2.1).
  p1 may tend to a constant: open.

| solution | D | omega | p1 | e^(-pi w) | free wave / p1 |
|---|---|---|---|---|---|
| 1 | 60.3063 | 3.473 | 2.242e-05 | 1.83e-05 | 0.24 |
| 1 | 150 | 3.670 | 2.439e-05 | 9.82e-06 | 0 |
| 4 | 74 | 3.791 | 6.280e-05 | 6.72e-06 | 0 |
| 9 | 96.5449 | 4.201 | 8.423e-05 | 1.85e-06 | 0.019 |

## 6. Not done

Solutions 9 and 11 (rows take 2000 s to 14000 s before the replays; the 48-point states at D ≥ 56 give wrong waves),
solution 7 at one D only, step 5 (a formula at low D), the n = ∞ problem, the turning point, what sets the level of B.
From `solver/cauchy`: `horizon_wave.py check [--stored]`, `flat`, `free`, `large`, `scaling`, `report`, `run`. Raw:
I1332-horizwave-sprite.
