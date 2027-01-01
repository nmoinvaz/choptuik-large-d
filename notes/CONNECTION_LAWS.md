# One exponent at every light cone, and what it ties together (#1326)

Written by Claude under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md). n = D −
2, φ is scaled so that R_ab = 2n ∂_aφ ∂_bφ, x is the mean over an echo of 2(dφ/d ln r)² along a light cone, N = n/(2(1 −
x)) and J = N − n/2 = (n/2)x/(1 − x). For an echo-free solution x is Q = r²/n.

**Verdict.** The laws are connected by one exponent and one count, and both are partly in print. A disturbance of rate λ
(it grows like e^(λτ), τ = −ln(−t)) crosses a light cone like (distance)^z with z = (n/2 − λ)/(1 − x), with an echo or
without (*proved*, section 1). At D = 4 without an echo this is Singh's rule for test waves [1], and Gundlach, Hilditch
and Martín-García [2] have 1 − x as the cone's surface gravity, with an echo too. The count is J: smooth solutions sit
where J takes evenly spaced values, about a whole number less ¼ without an echo (large D) and 2k at leading order with
one. The growing rates of the echo-free solutions are whole multiples of 1 − x at D = 3, which is in print [3], and tend
to them for high numbers at large D. The echo-free list goes over into the one at D = 3 as D → 3 (*numerical evidence*).
In between they are off by up to a half. Those of echoing solutions form one complex chain, nearly evenly spaced and
slightly bent (section 8).

| law | without an echo | with an echo | status |
|---|---|---|---|
| exponent at a cone | (n/2 − λ)/(1 − Q) | (n/2 − λ)/(1 − x), λ fixed only mod iω | *proved*; [1], [2] at D = 4 |
| slope and count | Q = J/(J + n/2) | x = J/(J + n/2) | identity |
| the count at solution j or k (j from 0, below) | J = N − n/2; j + ½ at D = 3, j − ¼ + 0.91(1 − Q/2)/r at large D | J = 2k at leading order; J − 2k = 1.71 to 28.5 for k = 1 to 100 at D = ∞ | D = 3: [3]; *formal*; *numerical evidence* |
| growing rates | 1 and p(1 − Q), p whole: at D = 3, and for r → ∞ | 0, 1, 2 and k − 1 pairs in even steps (D = ∞) | D = 3: [3]; else *numerical evidence* |
| what sets the size of the rough part | a ratio of sines of π(J − λ/(1 − Q) − ¾ − θ) | two numbers a_k, b(ω) | *formal*, large r; not derived |

Solutions without an echo are numbered j from 0 here: r = 1 at D = ∞ is j = 0, as in `no_echo_modes.csv`. F1120, F1133,
F1134 and `no_echo_phase.csv` count it as number 1.

## 1. The exponent (*proved*)

**Lemma.** Take a spherical solution with a massless scalar field that repeats under r → e^(−Δ)r, with x < 1 on the
light cone v = 0. Let a small disturbance repeat with the factor e^(λΔ) and have the leading part A(u)|v|^z at the cone,
v smooth across it and z no whole number. Then z = (n/2 − λ)/(1 − x), and λ is fixed only up to whole multiples of iω.

*Proof.* Write ds² = −2f du dv + r²dΩ_n. (1) The leading power of □(A|v|^z) = 0 is z|v|^(z−1)(A_u + (n/2)(r_u/r)A), so A
= const · r^(−n/2) along the cone. (2) Choose u = −r there. R_uu = 2nφ_u² gives d ln f/d ln r = 2(dφ/d ln r)², so f
gains e^(−xΔ) in an echo. (3) The repeat multiplies the metric by e^(−2Δ), u by e^(−Δ) and v by some e^(−αΔ). So f du dv
gains e^(−(x + 1 + α)Δ) = e^(−2Δ), and α = 1 − x. (4) At a fixed place of the repeating pattern r^(−n/2)|v|^z gains
e^((n/2 − αz)Δ), which is e^(λΔ). ∎

The lemma does not use the symmetry after half a period. A disturbance of the field's own parity under it has every
second harmonic only, so there λ is fixed up to whole multiples of 2iω. The rates of echoing solutions in sections 5 to
8 are of that kind.

The disturbance of r is one power of v smoother and that of f, which can be as rough as φ's, is not in the wave
equation, so neither changes (1). At λ = 0 and the future cone z = 1 + ε, the exponent of
[HorizonExponent.lean](../lean/DSS/HorizonExponent.lean). In print: at D = 4 Singh's Proposition on exterior data |v|^α
has the rate 1 − (1 − k²)α, which is this with n = 2, x = k² [1]. Reference [2] writes a DSS test field's mean blow-up
as (−U)^(ν−2) with ν = 1 − x. The texts read have no n and no complex λ.

**Checks** (`cone_law.py exponent`): the steps symbolically; the equations of `outer_patch.py` linearized at the cone of
12 stored echoing solutions, harmonics 1, 3, 5, worst relative miss 3.2×10⁻⁹. Both mutations fail as they must.
`cone_law.py d3`: on the published D = 3 solutions 1 − x = 1/(2q) and the published rates m/(2q) give z = q − m, as in
their δφ.

## 2. J of the echoing solutions

[cone_law_J.csv](../solver/newmath/cone_law_J.csv) holds J for 216 solved cases at finite D and 60 at D = ∞, where J =
⟨F²⟩/2 of [LADDER_LAW.md](LADDER_LAW.md) (`table`; solution 1 taken on in 1/n gives 3.703 against 3.708). J grows with D
for every solution. At D = ∞ it is 3.708 and 6.770 for k = 1 and 2, 27.500 and 29.932 for 10 and 11. The step falls
toward about 2.

J is the left side of the period law's phase condition (`limit_curve.py`: (n/2)q/(1 − q) = 2k). With J measured, that
condition alone gives the number k back within 0.075 in 111 cases with k ≥ 3, k/n < 0.4 and within 0.12 up to k/n = 2
(`phase`, *numerical evidence*, no constant fitted; b(ω) is read from the solves at D = ∞). The size condition is left
with −0.6 to +1.1 there and up to +10.6 beyond. So most of what the period law misses at large k/n is in the size
([LIMIT_CURVE_MISS.md](LIMIT_CURVE_MISS.md) has the gap at each case's own center). **Shuffled labels:** with the
J-slope x of another case, a case's own number comes back in 1.0% of 3068 tries, and in 0.8% of 2734 when only cases at
neighboring n are swapped (`shuffle`).

## 3. The connection rule without an echo

**Large r** (*formal*). On c² = 1 + 2r²φ_t² the rough wave is (1 − αX)^N X^(−n/2), X = x², α = 1 − Q: exponent N at the
cone, n/2 at the center. Disturb φ by e^(λτ) with the wave's birth place c = 0 kept. Beyond the cone, Y = αX − 1, the
imaginary parts of disturbance and solution have the ratio

```math
\frac{n\sqrt{2Q}}{\lambda\alpha}\Bigl[1+\frac{\lambda}{(\lambda-\alpha)Y}-\frac{\alpha(\lambda-1)}{\lambda-\alpha}(QY)^{-\lambda/\alpha}\,\frac{\sin\pi(J-\lambda/\alpha-\frac34-\theta)}{\sin\pi(J-\frac34-\theta)}\Bigr],\qquad \theta=\frac{0.91027\,(1-Q/2)}{r}.
```

On a smooth solution J − ¾ − θ is whole, so the rates are λ = 1 and λ/α = p, whole, other than 0 and 1.
`cone_law_rates.py converge`: at Q = 0.3 the miss, over the size of the terms, falls like r^(−1.7) to r^(−2.4) at eight
rates from r = 5.5 to 21.2, where it is 0.0023 to 0.030. `--mutate=quarter` (¼ for ¾) exits 1. This and the free wave's
sin(πn/2)/sin π(n/2 − iω) ([HORIZON_WAVE.md](HORIZON_WAVE.md)) are not one formula: the rough waves are born at
different places, c = 0 and the center.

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

The top rate falls from 2j + 1 to below j + 1. At D = ∞ only 2 is whole at a fixed number; the next comes closer to 3 as
the number grows (2.785, 2.857, 2.896 for 2, 3, 4). Number 20 at n = 100 has 2.0029, 3.0001, 3.9848. N tends to j + 1 at
D = 3 (2.0005, 3.00004, 4.00001 at n = 1.02). **Control:** with the 1 − Q of another solution the first two stored rates
pass the bars in 9% of 2650 tries (`stored`).

## 4. Exact averages over an echo

In the variables of `outer_patch.py` (s = ln(r/(−u)), K = 1 on the past cone, K = ∞ on the future one, g = (n − 1)(b −
1)), for every n (*checked symbolically*, `cone_law_integrals.py symbolic`):

1. ⟨ln K⟩_s = 1 − ⟨g⟩ and ⟨ln b⟩_s = ⟨2p²⟩ − ⟨g⟩, so ⟨ln(K/b)⟩_s = 1 − ⟨2p²⟩: the mean redshift.
2. ⟨2(p² − m²)/K⟩ = ⟨2p²⟩ − ⟨g⟩ at every s. So x = ⟨g⟩ on both cones, with m on the past one and p on the future one.
3. ⟨(n − 1 + 2m²)/b⟩ = n − 1 on the past cone: the mass balance.
4. ⟨m²⟩_s = 2⟨(1 − g)m²⟩ − n⟨m(p + m)⟩ and ⟨(1/K − 1)p²⟩_s = ⟨(1 − g)p²/K⟩ − n⟨p(p + m)/K⟩: the energy.
5. For two test waves r^n(A dB − B dA) is conserved, which pairs the rates λ and n − λ. Their z are opposite.
6. The field's own current averages to 0, since φ changes sign in half an echo. On the curve of large ω at D = ∞ the
   chord ⟨cosh φ⟩ of a period stays, so its late length is ⟨cosh φ⟩ at the center (`curve`).

Items 1 to 3 hold on stored solutions: 216 cones to 1.1×10⁻¹⁰, and four outward runs to s = 1 to 1×10⁻¹⁵. **None fixes
a_k or b(ω).** Each brings in at least one mean of its own, and k and ω appear in none. They can check a solve.

## 5. Laws within laws

- **One curve for both families.** x = J/(J + n/2), so at leading order an echoing solution k has the slope of the
  echo-free number 2k ([ONE_LAW.md](ONE_LAW.md) has why the turns per number differ).
- **Is solution k + 1 the image of solution k?** At D = 3 yes, by [3]: solution q is one function of w^q. At large D
  only in the count: J goes up by 1 or by about 2. No map between echoing ones was found.
- **The growing rates of an echoing solution are one chain** (*numerical evidence*, `cone_law_echo.py chain`,
  [cone_law_echo.csv](../solver/newmath/cone_law_echo.csv)). At D = ∞ the k − 1 pairs of solutions 4 to 10, taken mod
  2iω, are each used once, with steps even to 0.8% to 2.1%. Solution 10 goes from 2.058 + 1.071i to 6.358 + 9.481i in
  steps of 0.538 + 1.051i. With the imaginary parts shuffled among the pairs 15 of 769 sets pass the bar of 6%. The step
  is not 1 − x, which is 1 there. Its rule, and why the chain ends at k − 1, are not found.

## 6. What failed, and the forecasts

| forecast, written before its run | bar | outcome |
|---|---|---|
| members at n = 23.7, 60, 100, 100: rates 2, 3, 4 over 1 − Q | 0.02, 0.05, 0.12 | met (worst 0.014, 0.023, 0.072) |
| formula of section 3 at five trial r | 1.5/r of its terms | **missed** at three r, only at λ/α = −1.6; met at the seven other rates |
| the same from late coefficients of the center's series | 3/r | **failed** at every r: order 300 is not late enough, so it tests nothing |
| the number k from J by the phase condition | 0.25 | met, 0.075 |
| D → 3 at n = 1.02: N; six rates | 0.02; 0.05 | N met; **one of six rates missed**, 3.067 for 3 |

- Not blind: the bars of `stored` (0.12, 0.25; worst 0.092, 0.249), and that the rates at n = 1.05 and 1.02 run along a
  line to within 0.02 of [3]. A fifth member, n = 12, number 10, was dropped after it failed: at Q = 0.67 the series
  ends before the cone.
- **The chain from the limit of large ω** (`cone_law_echo.py limit`, *formal*): both smoothness conditions for a slowly
  modulated center give 0, 1 and 2 to 0.006 and an even chain, but its step is off by 37% at solution 5 and 27% at 10.
  With a deliberate error (`--mutate=turn`) it is off by less, so the fall is no support.

Commands: `python3 solver/newmath/cone_law.py exponent`, and so for each part named here. `trial`, `cone_law_d3.py` and
`limit` exit 1, for the misses above. Reading: [LIT_REVIEW.md](LIT_REVIEW.md), last addendum.

[1] J. Singh, arXiv:2402.00062. [2] C. Gundlach, D. Hilditch, J. M. Martín-García, arXiv:2507.07636, "Surface gravity of
the similarity and Cauchy horizons". [3] D. Garfinkle, C. Gundlach, Phys. Rev. D 66, 044015 (2002), arXiv:gr-qc/0205107.

## 7. The missing component

It is not a missing kind of mathematics but one function that these laws all need, known only at its ends:
**with what size and phase the center sends out the wave that is not smooth at the light cone**, as a function of n, J
and λ (a connection coefficient). The cone's geometry gives only the exponent and the step 1 − x.

- Without an echo only its phase counts. J less the number j is ½ at D = 3 and tends to −¼ at large r, where solutions
  are the zeros of a sine. In between it is computed and has no formula.
- With an echo size and phase both count, and a_k and b(ω) are their unexplained parts (*conjecture*: the same function,
  with λ replaced by the harmonic iω). The size is the part to derive first (section 2).

![How the wave misses at the light cone: one setting without an echo, two with an echo](../solver/inner_conv/data/miss_map.svg)

*Drawn by `solver/inner_conv/plot_miss_map.py`. Below, each of 4,949 solves holds the center's frequency and strength
fixed and leaves one complex number (`miss_map.py`, `data/miss_map.csv`, M 13, J 44); the color is its angle.
`miss_map.py check data/miss_map.csv` finds the five points where all angles meet, turning −1 each, at solutions 1 to 5
and nowhere else on the map. The axes are the two conditions of LADDER_LAW.md's tail form, set to the solved solutions,
so the map does not predict where the points sit.*

**The test set in advance** (its result is in section 8): the growing modes of echoing solution 11 at D = ∞, one run of
`mode_field.py` on a stored state. If one smooth phase counts the modes, solution 11 has 10 pairs in one even chain. The
forecast, by a parabola in 1/ω through solutions 8 to 10, is 2.050 + 1.067i to 6.857 + 10.484i in steps of 0.534 +
1.046i (from solutions 5 to 7 the rule gives the top pair of 8 to 10 within 0.004). A pair off by more than 6% of a
step, or another number of pairs, refutes it.

## 8. The forecasts, and the curve all the chains share

**Solution 11 passed** (*numerical evidence*). It has 10 pairs, off the straight forecast by 0.00 to 4.65% of a step
(bar 6%), and a count that does not use the list agrees ([MODES_6_7.md](MODES_6_7.md)).

![The growing rates of solution 11 against the forecast](../solver/newmath/chain_forecast.svg)

**The misses have a pattern: the chain is bent.** They are zero at both ends and largest in the middle. The bend of
solutions 8 to 10, carried on in 1/ω, leaves 0.06% for solution 11. The same rule run backwards gives solutions 8, 9 and
10 within 0.19, 0.08 and 0.05% (`plot_chain_forecast.py`). This was found after solution 11 was known, so the test is
what follows. The bend is not derived ([CHAIN_BEND.md](CHAIN_BEND.md)).

**Forecasts stored before the runs, by a parabola in 1/ω through solutions 9 to 11**
(`chain_high.py`, [chain_high.csv](../solver/newmath/chain_high.csv)):

| solution | pairs | worst miss, % of a step | bar | counted without the list |
|---|---|---|---|---|
| 12 | 11 | 0.085 | 0.2 | not yet |
| 15 | 14 | 0.64 | 1 | 28 rates right of 2.3, as listed |

**In solution 15 a pair sits on the mirror.** The rates are fixed only modulo 2iω and conjugation, so Im L = ω is a
mirror. The forecast puts the seventh pair 0.0035 below it, with its twin as far above. Found are two rates on the line
itself, 5.1899 and 5.1958. A pair and its twin that meet on the line may part along it, as a complex pair does on the
real axis.

![Why a rate has a twin: two waves that agree at every half echo](../solver/newmath/mirror_twin.svg)

![Solution 15: the seventh pair meets its twin](../solver/newmath/chain_mirror.svg)

**All chains lie on nearly one curve** (`plot_chain_family.py`). The rates of solutions 3 to 10 are within 5.3, 4.2,
3.4, 2.8, 2.3, 1.7, 1.1 and 0.5% of a step of the curve through those of solution 11. The curve therefore drifts slowly
with the solution. A limit curve is not shown.

![The rates of solutions 3 to 11 on nearly one curve](../solver/newmath/chain_family.svg)

The same step serves the period law: its misses change smoothly with the solution, and the three solutions before give
the next one's ([MISS_SHAPES.md](MISS_SHAPES.md)).

![Misses carried on from the solutions before](../solver/newmath/carry_on_law.svg)
