# One exponent at every light cone, and what it ties together (#1326)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D −
2, φ is scaled so that R_ab = 2n ∂_aφ ∂_bφ, x is the mean over an echo of 2(dφ/d ln r)² along a light cone, N = n/(2(1 −
x)) and J = N − n/2 = (n/2)x/(1 − x). For an echo-free solution x is Q = r²/n.

**Verdict.** The laws are connected by one exponent and one count, and both are partly in print. A disturbance of rate λ
(it grows like e^(λτ), τ = −ln(−t)) crosses a light cone like (distance)^z with z = (n/2 − λ)/(1 − x), with an echo or
without (*proved*, section 1). At D = 4 without an echo this is Singh's rule for test waves [1], and Gundlach, Hilditch
and Martín-García [2] have 1 − x as the cone's surface gravity, with an echo too. The count is J: smooth solutions sit
where J takes evenly spaced values, about a whole number less ¼ without an echo (large D) and 2k at leading order with
one. The growing rates of the echo-free solutions are whole multiples of 1 − x at D = 3, which is in print [3], and tend
to them for high numbers at large D. The echo-free list goes over into the one at D = 3 as D → 3 (*numerical evidence*).
In between the rates are off by up to 0.5. For echoing solutions no such multiple holds. Their growing rates form one
evenly spaced complex chain instead. What is missing is named in the last section.

| law | without an echo | with an echo | status |
|---|---|---|---|
| exponent at a cone | (n/2 − λ)/(1 − Q) | (n/2 − λ)/(1 − x), λ fixed only mod iω | *proved*; [1], [2] at D = 4 |
| slope and count | Q = J/(J + n/2) | x = J/(J + n/2) | identity |
| the count at solution j or k | J = N − n/2; j + ½ at D = 3, j − ¼ + 0.91(1 − Q/2)/r at large D | J = 2k at leading order; J − 2k = 1.71 to 28.5 for k = 1 to 100 at D = ∞ | D = 3: [3]; *formal*; *numerical evidence* |
| growing rates | 1 and p(1 − Q), p whole: at D = 3, and for r → ∞ | 0, 1, 2 and k − 1 pairs in even steps (D = ∞) | D = 3: [3]; else *numerical evidence* |
| what sets the size of the rough part | a ratio of sines of π(J − λ/(1 − Q) − ¾ − θ) | two numbers a_k, b(ω) | *formal*, large r; not derived |

## 1. The exponent (*proved*)

**Lemma.** Take a spherical solution with a massless scalar field that repeats under r → e^(−Δ)r, with x < 1 on the
light cone v = 0. Let a small disturbance repeat with the factor e^(λΔ) and have the leading part A(u)|v|^z at the cone,
v smooth across it and z no whole number. Then z = (n/2 − λ)/(1 − x), and λ is fixed only up to whole multiples of iω.

*Proof.* Write ds² = −2f du dv + r²dΩ_n. (1) The leading power of □(A|v|^z) = 0 is z|v|^(z−1)(A_u + (n/2)(r_u/r)A), so A
= const · r^(−n/2) along the cone. (2) Choose u = −r there. R_uu = 2nφ_u² gives d ln f/d ln r = 2(dφ/d ln r)², so f
gains e^(−xΔ) in an echo. (3) The repeat multiplies the metric by e^(−2Δ), u by e^(−Δ) and v by some e^(−αΔ). So f du dv
gains e^(−(x + 1 + α)Δ) = e^(−2Δ), and α = 1 − x. (4) At a fixed place of the repeating pattern r^(−n/2)|v|^z gains
e^((n/2 − αz)Δ), which is e^(λΔ). ∎

The metric's own disturbance is one power of v smoother, so it does not change (1). For other matter 2(dφ/d ln r)²
becomes Ric(∂_ln r, ∂_ln r)/n. At λ = 0 and the future cone z = 1 + ε, the exponent of
[HorizonExponent.lean](../lean/DSS/HorizonExponent.lean). In print: at D = 4 Singh's Proposition on exterior data |v|^α
has the rate 1 − (1 − k²)α, which is this with n = 2, x = k² [1]. Reference [2] writes a DSS test field's mean blow-up
as (−U)^(ν−2) with ν = 1 − x. The texts read have no n and no complex λ.

**Checks** (`cone_law.py exponent`): the steps symbolically; the equations of `outer_patch.py` linearized at the cone of
12 stored echoing solutions, harmonics 1, 3, 5, worst relative miss 3.2×10⁻⁹. `--mutate=mean` and `--mutate=sign` exit
1. `cone_law.py d3`: on the published D = 3 solutions 1 − x = 1/(2q) and the published rates m/(2q) give z = q − m, the
power in their δφ near the cone.

## 2. J of the echoing solutions

[cone_law_J.csv](../solver/newmath/cone_law_J.csv) holds J for 216 solved cases at finite D and 60 at D = ∞, where J =
⟨F²⟩/2 of [LADDER_LAW.md](LADDER_LAW.md) (`table`; solution 1 taken on in 1/n gives 3.703 against 3.708). J grows with D
for every solution. At D = ∞ it is 3.708, 6.770, 9.605 for k = 1, 2, 3 and 27.500, 29.932 for 10, 11. The step falls
from 3.06 to 2.43 and goes on falling toward about 2, the ladder law's value.

J is the left side of the period law's phase condition (`limit_curve.py`: (n/2)q/(1 − q) = 2k). With J measured, that
condition alone gives the number k back within 0.075 in 111 cases with k ≥ 3, k/n < 0.4 and within 0.12 up to k/n = 2
(`phase`, *numerical evidence*, no constant fitted; b(ω) is read from the solves at D = ∞). The size condition is left
with −0.6 to +1.1 there and up to +10.6 beyond. So what the period law misses at large k/n is in the size, not in the
phase. **Shuffled labels:** with the J-slope x of another case, a case's own number comes back in 1.0% of 3068 tries,
and in 0.8% of 2734 when only cases at neighboring n are swapped (`shuffle`).

## 3. The connection rule without an echo

**Large r** (*formal*). On c² = 1 + 2r²φ_t² the rough wave is (1 − αX)^N X^(−n/2), X = x², α = 1 − Q: exponent N at the
cone, n/2 at the center. Disturb φ by e^(λτ) and ask that the wave's birth place c = 0 stay fixed. Beyond the cone, Y =
αX − 1, the imaginary parts of disturbance and solution are then in the ratio

```math
\frac{n\sqrt{2Q}}{\lambda\alpha}\Bigl[1+\frac{\lambda}{(\lambda-\alpha)Y}-\frac{\alpha(\lambda-1)}{\lambda-\alpha}(QY)^{-\lambda/\alpha}\,\frac{\sin\pi(J-\lambda/\alpha-\frac34-\theta)}{\sin\pi(J-\frac34-\theta)}\Bigr],\qquad \theta=\frac{0.91027\,(1-Q/2)}{r}.
```

On a smooth solution J − ¾ − θ is whole, so the rates are λ = 1 and λ/α = p, whole, other than 0 and 1.
`cone_law_rates.py converge`: at Q = 0.3 the miss, over the size of the terms, falls like r^(−1.7) to r^(−2.4) at eight
rates from r = 5.5 to 21.2, where it is 0.0023 to 0.030. `--mutate=quarter` (¼ for ¾) exits 1. The two sines of the
question that started this do not come from one formula: their numerators sin π(n/2) and sin π(J − ¾) belong to
different births of the rough wave, at the center and at c = 0. The denominators sin πN are only the wave's
normalization.

**From D = 3 to D = ∞** (*numerical evidence*, [cone_law_d3.py](../solver/newmath/cone_law_d3.py),
[cone_law_members.csv](../solver/newmath/cone_law_members.csv)). Rates over 1 − Q; the shift of t, rate 1, is left out.

| n = D − 2 | number 1 | number 2 | number 3 |
|---|---|---|---|
| 1, published [3] | 3 | 2, 5 | 2, 3, 7 |
| 1.02 | 2.974 | 2.026, 4.964 | 2.002, 3.067, 6.954 |
| 1.5 | 2.651 | 2.196, 4.394 | 2.095, 3.458, 6.164 |
| 2 (D = 4) | 2.510 | 2.208, 4.098 | 2.113, 3.472, 5.713 |
| 8 | 2.160 | 2.108, 3.243 | 2.077, 3.183, 4.293 |
| ∞ | 2 | 2, 2.785 | 2, 2.857, 3.444 |

The top rate falls from 2j + 1 to below j + 1. At D = ∞ only 2 is whole at a fixed number, and the rest tend to whole
numbers as the number grows (3 − 0.215, 0.143, 0.104 for numbers 2, 3, 4). At finite D number 20 at n = 100 has 2.0029,
3.0001, 3.9848. N tends to j + 1 at D = 3 (2.0005, 3.00004, 4.00001 at n = 1.02). **Control:** with the 1 − Q of another
solution the first two stored rates pass the bars in 9% of 2650 tries (`stored`).

## 4. Exact averages over an echo

In the variables of `outer_patch.py` (s = ln(r/(−u)), K = 1 on the past cone, K = ∞ on the future one, g = (n − 1)(b −
1)), for every n (*checked symbolically*, `cone_law_integrals.py symbolic`):

1. ⟨ln K⟩_s = 1 − ⟨g⟩ and ⟨ln b⟩_s = ⟨2p²⟩ − ⟨g⟩, so ⟨ln(K/b)⟩_s = 1 − ⟨2p²⟩: the mean redshift.
2. ⟨2(p² − m²)/K⟩ = ⟨2p²⟩ − ⟨g⟩ at every s. So x = ⟨g⟩ on both cones, with m on the past one and p on the future one.
3. ⟨(n − 1 + 2m²)/b⟩ = n − 1 on the past cone: the mass balance.
4. ⟨m²⟩_s = 2⟨(1 − g)m²⟩ − n⟨m(p + m)⟩ and ⟨(1/K − 1)p²⟩_s = ⟨(1 − g)p²/K⟩ − n⟨p(p + m)/K⟩: the energy.
5. For two test waves r^n(A dB − B dA) is conserved, which pairs the rates λ and n − λ. Their z are opposite.
6. The field's own current averages to 0, since φ changes sign in half an echo.
7. On the curve of large ω at D = ∞ the chord ⟨cosh φ⟩ of a period stays. So its late length is ⟨cosh φ⟩ at the center
   (`curve`).

Items 1 to 3 hold on stored solutions: 216 cones to 1.1×10⁻¹⁰, and four outward runs to s = 1 to 1×10⁻¹⁵ (`cone`,
`outward`). **None fixes a_k or b(ω).** Each brings in at least one mean of its own, and k and ω appear in none. J
enters as the slope of the squared length, which LADDER_LAW.md already has. They serve as checks of a solve.

## 5. Laws within laws

- **One curve for both families.** x = J/(J + n/2). At leading order an echoing solution k has the slope of the
  echo-free number 2k.
- **Is solution k + 1 the image of solution k?** At D = 3 yes, by [3]: solution q is one function of w^q. At large D
  only in the count: J goes up by 1 or by about 2. No map between echoing solutions was found.
- **The growing rates of an echoing solution are one chain** (*numerical evidence*, `cone_law_echo.py chain`,
  [cone_law_echo.csv](../solver/newmath/cone_law_echo.csv)). At D = ∞ the k − 1 pairs of solutions 4 to 10, taken mod
  2iω, are each used once, with steps even to 0.8% to 2.1%. Solution 10 goes from 2.058 + 1.071i to 6.358 + 9.481i in
  steps of 0.538 + 1.051i. With the imaginary parts shuffled among the pairs 15 of 769 sets pass the bar of 6%. Why the
  chain ends at k − 1 is not explained.
- **The step of that chain is not 1 − x** (that is 1 at D = ∞), and its rule is not found (section 6).

## 6. What failed, and the forecasts

| forecast, written before its run | bar | outcome |
|---|---|---|
| members at n = 23.7, 60, 100, 100: rates 2, 3, 4 over 1 − Q | 0.02, 0.05, 0.12 | met (worst 0.014, 0.023, 0.072) |
| formula of section 3 at five trial r | 1.5/r of its terms | **missed** at three r, only at λ/α = −1.6; met at the seven other rates |
| the same from late coefficients of the center's series | 3/r | **failed** at every r: order 300 is not late enough, so it tests nothing |
| the number k from J by the phase condition | 0.25 | met, 0.075 |
| D → 3 at n = 1.02: N; six rates | 0.02; 0.05 | N met; **one of six rates missed**, 3.067 for 3 |

- A fifth member, n = 12 and number 10, was dropped after its run failed: Q = 0.67, where the series ends before the
  cone.
- From n = 1.05 and 1.02 along a line to n = 1 all six rates are within 0.02 of [3]. This check was added after the run.
- The bars of `stored` (0.12, 0.25; worst 0.092, 0.249) were set after a look at that table.
- **The chain from the limit of large ω** (`cone_law_echo.py limit`, *formal*): both smoothness conditions for a slowly
  modulated center give 0, 1 and 2 to 0.006 and an even chain, but its step is off by 37% at solution 5 and 27% at 10.
  It exits 1. With a deliberate error (`--mutate=turn`) it is off by less, so the fall is no support.

Commands, from the root: `python3 solver/newmath/cone_law.py` (all parts), `cone_law_rates.py`, `cone_law_d3.py`,
`cone_law_integrals.py`, `cone_law_echo.py chain`; `trial`, `cone_law_d3.py` and `limit` exit 1 for the misses above.
Reading: [LIT_REVIEW.md](LIT_REVIEW.md), last addendum.

[1] J. Singh, arXiv:2402.00062. [2] C. Gundlach, D. Hilditch, J. M. Martín-García, arXiv:2507.07636, "Surface gravity of
the similarity and Cauchy horizons". [3] D. Garfinkle, C. Gundlach, Phys. Rev. D 66, 044015 (2002), arXiv:gr-qc/0205107.

## 7. The missing component

It is not a missing kind of mathematics. It is one function that these laws all need and that is known only at its ends:
**with what size and phase the center sends out the wave that is not smooth at the light cone**, as a function of n, J
and λ (a connection coefficient). Geometry gives everything on the cone itself: the exponent, and the step 1 − x. The
averages of section 4 show that nothing local gives the rest.

- Without an echo only its phase counts. J less the number j is ½ at D = 3 and tends to −¼ at large r, where solutions
  are the zeros of a sine. In between it is computed and has no formula.
- With an echo size and phase both count, and a_k and b(ω) are their unexplained parts (*conjecture*: the same function,
  with λ replaced by the harmonic iω). The period law's error at large k/n is in the size (section 2), so that is the
  part to derive first.

**The smallest computation that could refute this:** the growing modes of echoing solution 11 at D = ∞, one run of
`mode_field.py` on a stored state. If one smooth phase counts the modes, solution 11 has 10 pairs in one even chain. The
forecast, by a parabola in 1/ω through solutions 8 to 10, is 2.050 + 1.067i to 6.857 + 10.484i in steps of 0.534 +
1.046i (the same rule from solutions 5 to 7 gives the top pair of 8, 9 and 10 within 0.004). A pair off the chain by
more than 6% of a step, or another number of pairs, refutes it.
