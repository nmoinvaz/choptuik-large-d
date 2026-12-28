# What limit_next.py leaves over: the size a_k and the phase b(ω) (#1326)

**Verdict.** a_k and b(ω) are not derived here, neither at D = ∞ nor at finite D. At D = ∞ a_k = ln abs(𝒦) − ln abs(τ)
to 7×10⁻⁵ at the seven measured solutions (*numerical evidence*): the source's size and the tail's own factor, of which
only the first order of the tail's factor is derived, and it misses by 1 to 2 at solutions 3 to 12. At finite D the
order ω of `limit_next.py` is *formal* and holds. One term of relative size 1/n is derived (*formal*, phase only):
2ω/n from the cone coefficient of the exact tail in the series' own variable. It lowers the mean miss of solutions 3
to 11 from 2.40% to 2.13%, mostly at k/n above 0.4, and it moves the measured phase leftover the wrong way. The
largest term, the center's own 1/n correction, is of the size of the leftover itself and is **not derived**.

Code: `solver/inner_conv/limit_left.py` (`check`, `table`, `leftover`, `gaps`, `shape`, `center`). Data:
`data/limit_left.csv`, `data/limit_left_terms.csv`. The 16 states and `measured.txt` of the task are outside the
repository: `gaps`, `shape` and `center` take the state files as arguments.

## 1. The order ω of limit_next.py

Equations of `series_state_check.py`, e = 1/n, u = 2S/ω², disturbance e^(−Λ), Λ = ω²λ₀ + ωλ₁ + ….

| claim | status | evidence |
|---|---|---|
| s² = −2c²p(1 − 2eup), s = 2up + ωq | formal: terms 1, 2T, e, 2eT on the amplitude and δc, δE (relative ω⁻³) dropped | by hand |
| w₀′ = −C²/(2S(2S − νC²)), C = mean of c | formal; the mean of σ₀ over θ must be 2Sλ₀′ | 2F1 of the exact tail: real part of the rest is −24.0 at ω = 10 and 20 |
| w₁′ = −2i/(2S − νC²), first harmonic | formal: the order ω solvability gives it for every c(S,θ) if the θ-odd drift of c is O(1/ω) | imaginary rest −0.096, −0.048: halves |
| tail 2F1(−iω/2, ½−iω/2; n/2; z) | **wrong at order 1/n**: it is the heat form; the series' tail is 2F1(1 + iω/2, 3/2 + iω/2; (n+3)/2; nu) | recursion against 2F1: 5×10⁻⁴⁹ |
| both conditions: half turns above both poles | assumed | for constant C the growing solution is under the regular one above z ≈ 0.5: no magnitude test |

- **Order ω.** The first-order equation for the amplitude has the mean of λ₁′ times (2S + M₁c) = i. The θ-dependent part
  of λ₁′ is odd in θ and c is even, so it averages out, as at n = ∞ (LADDER_LAW step 2). The state of solution 15 at D =
  152 is not exactly even: c(θ) − c(−θ), over the slope of c in θ, is a shift of 0.014 rad at S = 0.05 and 0.026 at S =
  0.12 (`center.txt`; 0.010 at S = 0.05 for n = 300). That is a phase χ′ ≈ 0.2 to 0.3 of the center against S, of order
  1/ω, so it enters at order ω⁰ and not at ω.
- **The tail.** For constant C the exact tail has one hypergeometric function in each of Y, Z and φ, with c = (n+3)/2,
  (n+3)/2 and (n+1)/2. Their cone coefficients differ by phases of ω/n (see 3). limit_next's c = n/2 matches none.
- **Effect on `table`:** with the variable of the zigzag's amplitude (Y) the mean miss of solutions 3 to 11 falls from
  2.401% to 2.135%; with Z to 2.279%, with φ it rises to 2.504% (`table --var=Y|Z|phi`).

## 2. The leftovers at D = ∞

a_k = ln abs(𝒦) − ln abs(τ), and b = arg 𝒦/2π + arg τ/2π − 1 (to 0.04 for k ≥ 12), with arg 𝒦 → −¼ turn (measured to
0.02 turns, argued from the real coefficients, not derived). `limit_left.py leftover` gives, with the first order of τ
from the equations' third-order recursion (α² ρ(ω), `ladder_law_resonance.csv`, derived):

| solution | ω | α² | a_k | −α²Re ρ | ln abs(𝒦), measured | −ln abs(τ), measured | b + 5/4 | α²Im ρ/2π | arg τ, measured |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 3.82 | 0.596 | 2.83 | 0.13 | | | 0.152 | 0.182 | |
| 5 | 5.12 | 0.837 | 6.18 | 1.17 | 3.66 | 2.52 | 0.049 | 0.337 | 0.074 |
| 15 | 7.18 | 0.899 | 8.02 | 3.33 | | | −0.080 | 0.301 | |
| 20 | 7.96 | 0.909 | 8.38 | 4.06 | 4.63 | 3.75 | −0.127 | 0.209 | −0.127 |
| 50 | 11.44 | 0.927 | 8.90 | 4.65 | | | −0.308 | −0.480 | |
| 100 | 15.42 | 0.935 | 8.20 | −0.72 | | | −0.423 | −0.919 | |

- **Derived:** the first order of τ. **Measured:** ln abs(𝒦) (2.8 at 3, 5.0 at 28) and τ at 3 to 28. **Argued:** arg 𝒦.
- **What remains:** ln abs(τ) less its first order is −1.70, −1.35, −1.49, −1.13, −0.29, +0.32, +1.06 at solutions 3, 5,
  8, 12, 16, 20, 28, and for the phase −0.02 to −0.39 turns. It does not fall with ω: it crosses zero. At α² = 0.6 to
  0.93 the series in α² does not converge, as LADDER_LAW says. At 50 and 100 only the sum a_k is known.

## 3. The leftovers at finite D

Sizes below are at the 16 states of `measured.txt`; gap = what `limit_meas.py` prints minus the D = ∞ value
(`gaps.txt`).

| term | size | derived? |
|---|---|---|
| tail cone coefficient, variable Y / Z / φ | +2ω/n, +ω/n, −ω/n in Im L: +0.0007 to +0.021 turns | formal; the variable is the open point |
| cone constant of the growing branch, constant C | 1/(2 − ν) = ½ · 1/(1 − S*), S* = νC²/2 | exact for constant C; not used (real part of the tail not bookkept) |
| center, slope at S = 0 | E₀(1 + 2e₁) = P₀: slope × (n−1)/(n+1) | exact; alone moves phase by −0.09 to −0.44 turns |
| center, shape | C² − 1 changes by −1.1%, −0.5%, −0.4% of itself at S = 0.02 for n = 150, 300, 400 | measured on states, not derived |
| tail's own factor τ at finite n | α²ρ has size 4 at ω 8; a relative change of ν = 0.1 is 0.4 (estimate) | not computed |
| source 𝒦 at finite n | zigzag-local, e terms of order ν/ω² | not computed |

- **The largest is the center.** L moves by 12 turns (k = 10) to 26 turns (k = 20) per unit relative change of G′(θ₀),
  so a relative 1/n in any center term is 0.1 to 0.4 turns. The measured phase gap is 0.002 to 0.06. The slope law alone
  gives 0.0171 → −0.0706 turns (k = 10, n = 298) and 0.0449 → −0.3976 (n = 65): 4 to 9 times worse. The shape terms of
  C² must cancel most of it (inferred from the gap, not computed). No single center term can be added: only their sum is
  small.
- **The shape beyond S = 0.12 is not a 1/n term alone.** It is one part in 1/ω² and one in 1/n, derived since in
  [LIMIT_CURVE_CENTER.md](LIMIT_CURVE_CENTER.md). Define g = −n times the change of (C² − 1) of the state
  against the closed form with the D = ∞ slope law. At S = 0.02, 0.05, 0.12: g = 1.63, 1.30, 0.94 for n = 150 and 1.58,
  1.18, 0.81 for n = 300: a 1/n law to 15%, falling from the slope law's 2. From S = 0.4 g grows with n (0.93 → 1.20 at
  S = 0.4, 1.31 → 2.20 at 0.8), so there it is the D = ∞ deviation of the center from the closed form (order 1/ω²,
  LADDER_LAW "The assumption of step 1, tested"), which a_k and b already hold. `limit_left.py shape` with the g of n =
  150 out to S = 3 moves the size gap of solution 15 from −0.054 to +0.83 and the phase gap from +0.059 to +0.050:
  double counting, not a result. Its sensitivity is the point: per unit of g at S ≥ 1 the size gap moves by +0.28 and
  the phase gap by −0.019 turns (g at ∞ = 0, 2.1, 4.2, 8.3 gives size gaps −0.341, +0.243, +0.826, +1.987), so the tail
  of the center's 1/n correction has to be known to about 0.1 in g to predict either gap. With g = 2/(1 + S/0.08) (S ≤
  0.12 only) the phase gaps double (+0.0171 → +0.0350 at k = 10, n = 298). The 1/n part of the center beyond S = 0.12
  needs a finite-D state against a D = ∞ state at the same ω; none is stored.
- **For the constant C the ν-dependence of the amplitude is only through the cone:** the growing branch over its
  two-term WKB form is 1/(1 − S) at any ν (2.9×10⁻³), so ν enters through S* and the layer constant ½.
- **Observed, not derived:** phase gap in radians ≈ 0.043 to 0.045 ν/θ₀ at solutions 10, 15, 20 for k/n ≤ 0.05 (n = 298
  to 400). Elsewhere the factor runs from 0.005 to 0.055 ([LIMIT_CURVE_MISS.md](LIMIT_CURVE_MISS.md) 3).

*Forecast (`forecast.md`, 09:23 UTC, before the comparison).* (1) Slope term 5 to 10 times the gap, so worse:
**confirmed**, 4 to 9 times. (2) Exact tail closes 5 to 25% of the phase gap: **refuted**, the derived Y term adds
0.0007 to 0.021 turns to a positive gap. (3) Cone constant closes 25 to 40% of the size gap of solutions 4 to 20: right
at solutions 4 and 10 (26%, 39%), overshoots at 20 and was not used.

## 4. The test

`table` at the nearest row to each k/n, miss in % of limit_next → limit_left:

| k/n | solution 3 | 5 | 7 | 11 |
|---|---|---|---|---|
| 0.1 | −2.28 → −2.50 | −1.02 → −1.07 | −0.57 → −0.58 | −0.17 → −0.17 |
| 0.3 | +1.48 → +0.28 | +1.20 → +0.84 | +0.84 → +0.68 | +0.74 → +0.68 |
| 0.5 | +7.82 → +5.77 | +4.45 → +3.85 | +3.15 → +2.86 | +2.03 → +1.91 |
| 1 | +26.7 → +23.3 | +12.2 → +11.3 | +6.2 → +5.8 (k/n 0.79) | |

Mean absolute miss of solutions 3 to 11: k/n ≤ 0.15 0.470 → 0.476 (45 rows), 0.15 to 0.4 0.972 → 0.883 (33), above 0.4
7.76 → 6.77 (25); all 103 rows 2.40 → 2.13, 77 better and 24 worse. The step helps where n is 3 to 10, where ω is near 1
and the expansion is least sure, and hurts slightly at small k/n. **No number is fitted.** Checks: `limit_left.py check`
has 8 groups; `--mutate=cn|order|ke|conv|sign|ak` each exit 1.

## Open

- The center at O(1/n): C²(S) of the true finite-D center against the D = ∞ center at the same ω (none is stored here),
  with the regularity condition. It needs the leading-order limit equations at e ≠ 0 solved, not a recursion at fixed
  Y₀.
- The ω⁰ amplitude along the true center, with the θ-odd drift χ′; then the real part of the tail's cone coefficient,
  whose powers of n cancel against it.
- The tail's own factor at finite n, and 𝒦 as a function of ℓ at D = ∞ (LADDER_LAW).
