# A formula for the drift rates of the solutions without an echo, at infinite D

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Status words as in [AGENTS.md](../AGENTS.md);
notation of [NO_ECHO_LARGE_D.md](NO_ECHO_LARGE_D.md), whose Theorem A is used. Script:
`solver/newmath/no_echo_phase.py`. Everything here is at D = ∞.

## Results

Let r_j be the drift rates, counted from the smallest, r_1 = 1. Put t = (√(r² + 8) − r)/2, that is r = 2/t − t. For
large r, t is close to 2/r.

**Formula (numerical evidence).**

```math
\frac{4}{t^2}+\frac{t^2}{2}-\frac32\approx 2j+\beta_1t+\beta_3t^3+\beta_5t^5+\beta_7t^7+\dots
```

β₁ = 0.9102721693, β₃ = 0.1013234477, β₅ = −0.0113637369, β₇ = 0.0001833520; 31 numbers are in `no_echo_beta.csv`.

**Theorem (proved by hand below, not yet read by anybody else).** There are real numbers β₁, β₃, β₅, … such that for
every N, as m → ∞, the solution of Theorem A with the whole number m satisfies

```math
\frac{4}{t^2}+\frac{t^2}{2}-\frac32=2(m+2)+\beta_1t+\beta_3t^3+\dots+\beta_{2N-1}t^{2N-1}+O(t^{2N+1}).
```

So the left side is exact to every order: no even power of t is missing. The theorem gives no β, no size for the error
and no first m. That j = m + 2 is seen in the solved list, not proved, since Theorem A does not count the small r.

*Accuracy* (`no_echo_phase.csv`: numbers 1 to 39 and 100 numbers from 40 to 100,000). The entries are the relative
error of r.

| solution | first rule, r² = 2j − 5/2 + 1.82052/r | β₁ only | β₁ to β₇ | β₁ to β₁₃ |
|---|---|---|---|---|
| 3 | 7×10⁻³ | 4×10⁻³ | 2×10⁻⁶ | 9×10⁻¹⁰ |
| 100 | 2×10⁻⁵ | 7×10⁻⁷ | 2×10⁻¹⁴ | 4×10⁻²² |
| 100,000 | 3×10⁻¹¹ | 2×10⁻¹⁴ | 7×10⁻³¹ | 1×10⁻⁴⁷ |

Solution 100,000 has r = 447.210804968813983248.

*Not an identity.* The β shrink to 3×10⁻⁸ near t²⁵ and then grow, to 3×10⁻⁴ at t⁶¹. So the sum is an approximation
with a best number of terms: 2j comes out right to 2×10⁻¹⁴ at number 3 and to 4×10⁻¹⁹ at number 5, and not better. That
it diverges is not proved. β₁ was compared with simple expressions in π, √2, ln 2, Γ(1/4) and Γ(1/3), with no match.

![Correct digits of the formula by solution number](../solver/newmath/no_echo_accuracy.svg)

## The exact condition

By step 3 of Theorem A a solution is smooth at the light cone exactly when Φ, the angle of f_c − f_1 beyond the cone, is
a multiple of π. `no_echo_phase.py` computes Φ at any r in about a second, whatever the number, so it solves number
100,000 as fast as number 100. At the rates of the recursion (`no_echo_rates.csv`, 240 digits) Φ/π is within 5×10⁻⁴⁶ of
j − 1 for j = 64, 100 and 200. The two share python-flint and nothing else. The truncations are tested by a second
setting, not bounded.

## Proof of the theorem

**Step 0. Variables.** λ = r², L = λ/2, z = ζ − 1, ω = L(ln ζ + 1/ζ − 1), so ω′ = Lz/ζ². The equation is **(1)  ζD(2ζzf′
− 1 − f) = λz²f,  D = 1 + ζ(2f + f²).** The two solutions f_c and f_1 of Theorem A, step 2, are real on 0 < ζ < 1 and on
ζ > 1. Put δ = f_c − f_1. A small difference d of two solutions near f obeys d′ = Md with M = λz(1 − ζf²)/(2ζ²D²) +
½(1/z − 1/ζ). For δ itself M has the same form up to terms O(δ).

**Step 1. The exponent.** *Lemma 1.* (1) has one formal solution f̂ = Σ_(k≥1) λ^(−k)P_k(z)/z^(2k). Along it M = ω′ +
½(1/z − 1/ζ) + Σ_(k≥1) λ^(1−k)G_k(z)/z^(2k) with polynomials G_k. Let ρ_k be the residue of G_k/z^(2k) at z = 0 and ρ =
Σλ^(1−k)ρ_k. Then **L + ρ = 2/t².** *Proof.*
1. (1) divided by λ gives the orders one after the other, and each one adds a factor ζ/z². By induction P_k/z^(2k) has
   no pole but z = 0, vanishes at ζ = 0, and is O(1/ζ) at ζ = ∞. So 1 − ζf̂² and D² are 1 + O(ζ²) at ζ = 0. Hence the
   factor 1/ζ² in M cancels for k ≥ 1, and G_k is a polynomial.
2. So G_k/z^(2k) has poles at 0 and ∞ only, and at large ζ it is ρ_k/ζ + O(ζ⁻²). With ω′ = L/ζ + O(ζ⁻²) this gives, in
   every order, M = (L + ρ)/ζ + O(ζ⁻²).
3. ζ = ∞ is the point k = 1, A = r of the plane system k′ = r − Ak, A′ = 1 − k² of NEW_MATH.md, by 1/ζ = 1 − A²/r² and 1
   + f = Ak/r. This is a smooth change of variables there. The point is at rest, and small departures grow at the rates
   μ with μ² + rμ − 2 = 0, which are t and −2/t. So there is one analytic curve f = g(y), y = 1/ζ, that leaves with the
   rate t. On it y′ = (t + O(y))y, and the distance d of a neighbor at the same y has d′ = (−2/t + O(y))d. So d ln d/d
   ln y = −2/t² + O(y), that is M = (2/t²)/ζ + O(ζ⁻²).
4. g is f̂: the first n Taylor coefficients of g solve the equations of (1) divided by λ. At 1/λ = 0 these read g = 0
   with the identity as linear part. So the coefficients are analytic in 1/λ near 0, and they are the one formal
   solution. Compare 2 and 3. ∎

Since λ = (2/t − t)², it follows that **L + ρ/2 = λ/4 + 1/t² = 2/t² + t²/4 − 1.** *Checked symbolically:*
`no_echo_phase.py saddle` finds ρ_k and the expansion of 2/t² − λ/2 = 2 − 2/λ + 8/λ² − 40/λ³ + … equal in exact
fractions for 60 orders.

**Step 2. Away from the tip.** Let η lie between r^a and 2r^a, 0 < a < 1, and ζ₀ = 1 + iη/r. Go from ζ₀ to the end point
ζ_t < 0 of Theorem A along its path. There |ω| ≥ cη² and |ζ| stays between two positive constants. For every K both f_c
and f_1 are f̂_K + O(|ω|^(−K−1)), f̂_K the sum up to k = K. *Proof.* f̂_K solves (1) up to such an error. So the
difference g solves g_ω = (1 + O(1/|ω|))g + O(|ω|^(−K−1)), and it is bounded. Integrate from ω in the direction of step
2 of Theorem A over a length |ω|/4. On that piece |ω| and |z| stay within constant factors of their first values, and
the far end has the weight e^(−|ω|/8). ∎ So M may be replaced by its sum up to K at the price O(η^(−2K)) in ln δ. The
sum is integrated term by term: ω + ½ ln(z/ζ) + ρ ln z + Σ λ^(1−k)T_k(z), T_k a real Laurent polynomial. At ζ_t both arg
z and arg ζ are π, and at ζ₀ arg z is π/2. Taking imaginary parts, **(2)  Φ = arg δ(ζ₀) + π(L + ρ/2 − 1/4) + B +
O(η^(−2K)), B = −Im ω(ζ₀) + ½ arg ζ₀ − Im Σ λ^(1−k)T_k(iη/r).** At fixed η, B has odd powers of 1/r only: a real Laurent
polynomial in z = iη/r has an imaginary part only from odd powers of z, and λ = r².

**Step 3. Near the tip.** Put z = y/r. Then (1) reads **(3)  ζD(2ζyf_y − 1 − f) = y²f,  ζ = 1 + y/r,** and *(y, r) →
(−y, −r) leaves it unchanged.* For |y| ≤ 2r^a expand f_1 = Σ_(m<N) r^(−m)φ_m(y) + O(r^(−N)|y|^N): the φ_m solve linear
equations, and the one that grows no faster than a power as y → ∞ is unique. The end value at |y| = 2r^a is that of step
2, with K large against N/a. The φ_m are real for y > 0. f_c is singled out in the same way for y → −∞. So by the
symmetry **f_c = Σ r^(−m)(−1)^m φ_m(−y).** On y = iη, −y is the complex conjugate of y, and φ_m(−y) that of φ_m(y).
Hence

δ(iη) = −2i Σ_(m even) r^(−m) Im φ_m(iη) − 2 Σ_(m odd) r^(−m) Re φ_m(iη).

The term m = 0 is not 0 (Theorem A, Lemma 2). So at fixed η **arg δ is ±π/2 plus odd powers of 1/r**, Σ α_m(η)r^(−m).
The logarithmic derivative of δ has an expansion of the same kind. So this holds up to η = 2r^a with the error
O(r^(−N)η^(N+2)). *Checked numerically:* `no_echo_phase.py parity` finds the even powers at η = 20 below 10⁻²², and a
point off the line y = iη has them.

**Step 4. Joining.** Put steps 2 and 3 together. With b_m(η) the coefficients of B, Φ − π(L + ρ/2 − 1/4 ± 1/2) is Σ_(m
odd<N) r^(−m)(α_m + b_m)(η) up to O(r^(−N)η^(N+2) + η^(−2K)). For large |y| the φ_m have the expansions that f̂ gives in
powers of 1/r at fixed y, by uniqueness of both. So the derivative of α_m + b_m is O(η^(m−2K)). Therefore α_m + b_m =
γ_m + O(η^(m−2K+1)) with a number γ_m. Take η = r^a with a = 1/(2N + 4) and then K with 2aK ≥ N + 1. All errors are
O(r^(1/2−N)). As N is arbitrary,

**(4)  Φ/π = 2/t² + t²/4 − 5/4 ± 1/2 + Σ_(m odd<N) γ_m r^(−m)/π + O(r^(−N))** for every N.

**Step 5. The solutions.** At a solution Φ/π is whole. 1/r = t/(2 − t²) is odd in t, so the sum in (4) turns into odd
powers of t. Twice (4) is the formula of the theorem with 2j′ on the right, j′ whole, for either sign. By Theorem A r² =
2m + 3/2 + o(1), and 4/t² + t²/2 = r² + 4 − t²/2. So j′ = m + 2. ∎

## What is left

- A size for the error, so that the formula holds from a known m on, and a check of the solutions below it.
- The values of the β with bounds. They are the γ_m of step 4, integrals along y = iη of the φ_m.
- Finite D. Step 3 does not use D = ∞. The exponents at the cone and at ζ = ∞ change with D.
- Prior work on such expansions has not been searched beyond what NEW_MATH.md lists. The numbers 2, −2, 8, −40, 224 are
  Catalan numbers times powers of 2, as the square root in t shows.
