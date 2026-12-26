# Large D: what the 1/D expansion can and cannot see

The theory behind the results at large D. The [README](README.md#what-is-proved-and-how) lists each result with its
status.


If Δ is analytic in 1/D at D = ∞, the double-double points to D = 67.77 give
([README](README.md#is-the-period-analytic-in-1d))

```math
\Delta_\infty = 1.6438937454 \pm 0.0000000030,
\qquad
\omega_\infty = \frac{2\pi}{\Delta_\infty} = 3.822135904 \pm 0.000000007
\qquad
\text{(estimator ranges, not bounds)} .
```

This section asks where the number comes from in the equations. The answer so far is that **the period is not determined
at any finite order of the 1/D expansion of the field equations**. That holds within the natural ansatz of Proposition
1, integer powers of 1/n with the measured scalings. So the period is selected by effects smaller than every power of
1/D. Finding that selection rule is open, and the last part of the section lists what is known about it.

The results, in order:

- [Proposition 1](#proposition-1-the-1n-expansion-never-fixes-the-period): the 1/n expansion can be carried to all
  orders for any period and any time profile, so it never selects the period.
- [Proposition 2](#proposition-2-the-leading-order-problem-solved-exactly): without gravity the problem is solved by
  hypergeometric functions, and the solution is never analytic at the light cone. The obstruction is a coefficient
  C(n,s) in closed form.
- [Proposition 3](#proposition-3-what-gravity-does-to-the-non-analytic-piece): gravity rescales the non-analytic piece
  by an n-independent factor that never vanishes (about 40 over the tested interval), so inside 0 < x < 1 it cannot
  cancel it on the way to the light cone.
- [Proposition 4](#proposition-4-late-orders-of-the-leading-order-series): a proof (Euler integral, Watson's lemma,
  Darboux's method) that the divergence of the 1/n series without gravity is that piece. Its singulant, exponent and
  constant are derived and checked numerically, which identifies C(n,s) as the Stokes multiplier of a mode born at x =
  ∞.
- [The inner problem at large x](#the-inner-problem-at-large-x): near $`x \sim \sqrt n`$ the equations lose n
  altogether. Without gravity they reduce to Kummer's equation, whose Stokes constant gives C(n,s) asymptotically (times
  a power of n and a phase). With gravity, the working hypothesis is that this multiplier vanishing is the selection
  rule (Conjecture 1). Computed without truncation to twenty-two orders in the amplitude, it selects ω within 5×10⁻⁵ of
  ω∞, given an assumption about the selection function's other zeros (within 0.4% without it).
- [Proposition 5](#proposition-5-the-unstable-mode-at-infinite-d-is-exact): in s = r²/(2n) the inner problem is a
  nonlinear heat equation, and its shift symmetry in r² gives an exact unstable mode with λ = 2, which explains
  γ∞ = 1/2.

Everything below uses the scaling measured on the double-double solutions in
[How the solution scales with D](#how-the-solution-scales-with-d), and the results are checked against those solutions
where possible.

Notation:

- n = D - 2, ε = 1/n, ω = 2π/Δ.
- x is the self-similar radius, the radius over the time to the singularity. It is normalized so that the past light
  cone of the singularity is at x = 1. The code and the solver sections call that surface the "horizon".
- $`\tau = -\ln(-t)`$ is the logarithm of the time to the singularity, and θ = ωτ is the phase of the echoing, with
  period 2π.
- p and m are the scaled derivatives of the scalar field along the two radial null directions.
- a is the radial metric function, with b = a².
- c is the lapse-type function that sets the light cones. The past light cone is where x = c.

The equations are the ones at the top of [`hp/src/model.rs`](hp/src/model.rs), with $`G = (n-1)\,c\,(b-1)`$:

```math
x c_x = (n-1)\,c\,(b-1), \qquad
x b_x = b\,(p^2+m^2) - (n-1)\,b\,(b-1),
```
```math
x(x-c)\,p_x = -\omega x\,p_\theta + G p - c p + \tfrac{n}{2}\,c\,(p+m), \qquad
x(x+c)\,m_x = -\omega x\,m_\theta - G m + c m - \tfrac{n}{2}\,c\,(p+m),
```

on 0 ≤ x ≤ 1. The conditions are:

- only odd harmonics of θ in p, m, and only even ones in b, c;
- regular at the centre x = 0;
- analytic at the past light cone x = 1;
- c(1) = 1, the gauge that puts the light cone at x = 1.

Below, "odd" and "even" refer to harmonics for functions of θ, and to parity in x for polynomials in x.

## How the solution scales with D

Measured on the double-double solutions at D = 12–60 (`hp/largeD_scaling.py`, `hp/largeD_F.py`):

- $`p \approx x\,F(\theta)/\sqrt n`$ near the centre, and p + m is smaller than p by another factor of order 1/n;
- c = 1 - O(1/n), and b - 1 = (p²+m²)/(n-1) to about 3%;
- near the light cone c stays within 10⁻³ of 1, so x - c ≈ x - 1 there;
- the centre series has the exact symmetry m(x) = p(-x).

The profile $`F = \sqrt n\, \partial_x p\,(x = 0)`$ converges as D grows:

| D | first harmonic of F | third / first | fifth / first | $`n\,(1 - \langle c(0)\rangle)`$ | $`\langle F^2\rangle`$ |
|---|---|---|---|---|---|
| 20 | 3.480 | 0.130 | 0.024 | 3.021 | 6.162 |
| 30 | 3.212 | 0.105 | 0.016 | 3.201 | 5.218 |
| 40 | 3.086 | 0.093 | 0.012 | 3.304 | 4.804 |
| 50 | 3.011 | 0.085 | 0.0097 | 3.372 | 4.568 |
| 60 | 2.962 | 0.080 | 0.0085 | 3.421 | 4.416 |
| ∞ (extrapolated) | ≈ 2.72 | | | ≈ 3.65 | ≈ 3.7 |

The last two columns approach the same limit, as Proposition 1 predicts (c = 1 - ε F² (1-x²) + …).

![The solutions of all D as one family, animated: p1 over one echo period swept from D 38 to 245.64, the comparison frontier, the waves times √(D−2) nearly coinciding, each odd harmonic a nearly fixed factor smaller than the one before, and p over the radius and the echo phase with p1 its slope at the centre](hp/wave_family.svg)

**The family to D 245.64**, the comparison frontier, the last D where the chain agrees with track C's series within
its err. Past it the weak pivot's term grows, and near D 259.9 the discrete system's fold distorts Δ and the harmonics
([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md); `hp/plot_wave_family.py`; the chain now
reaches 259.899). Times √(D−2), the first harmonic of p1 falls by 11% from D 38 to 245.64 (3.106 to 2.778), against 66%
without the factor, on its way to the extrapolated 2.72. Within one wave each odd harmonic is a nearly fixed factor
smaller than the one before: from harmonic 1 to 3 by 10.5 at D 38 and 16.3 at D 245.64. Above D 73 harmonics 5–13
are held on a fit ([ALGORITHM.md](ALGORITHM.md), section 3), so there only harmonics 1 and 3 are solved values.

### The shape of the echo

The scalar field at the centre, p(τ, x) ≈ p1(τ) x, over one period, for seven converged states (`hp/plot_echo.py`, its
table in `hp/data/echo_shapes.csv`). The graph is in the [README](README.md#the-echo). Each curve is divided by its peak
value and aligned at its peak, and the dashed line is a pure first harmonic, sin(2πτ/Δ).

| D | field's power in the first harmonic | the shape |
|---|---|---|
| 45 – 73.27 | 99.2% to 99.4% | on the harmonic to within 0.14 of the peak: one oscillation of shrinking period |
| 16.76 | 98% | skewed |
| 8 | 94% | skewed |
| 4 | 76% | sharpened, a deviation of 1.60 |
| 3.044 | 37% | a narrow pulse on a flat floor, with a centre amplitude of 674 against 0.32 at D = 73.27 |

So the echo's structure sits at the low-D end. That is why D → 3 needs hundreds of τ modes (M = 384 at 3.044), where
M = 32 serves D = 73.

![e^Δ, the fine-tuning per echo and the strength of the field and its gravity, from D = 4 to D = infinity](solver/physics.svg)

**The factor per echo, the tuning it costs and the strength of the field and its gravity** (`solver/plot_physics.py`).
The field and its gravity weaken as D grows. The centre slope of the field falls like $`2.72/\sqrt n`$, and the
departure of spacetime from flat at the centre like 3.65/n (double-double solutions, D = 20–60). At D = ∞ the echo is a
free wave on flat space, which on its own cannot echo
([Proposition 2](#proposition-2-the-leading-order-problem-solved-exactly)). The selection of Δ is gravity's doing even
there.

## Proposition 1: the 1/n expansion never fixes the period

Write $`p = \varepsilon^{1/2} P`$, $`m = \varepsilon^{1/2} M`$, S = P + M, $`\Delta_P = P - M`$, and expand
$`S = \sum_{k \ge 1} \varepsilon^k S_k`$, $`\Delta_P = \sum_{k \ge 0} \varepsilon^k D_k`$,
$`c = 1 - \sum_{k\ge1} \varepsilon^k G_k`$, $`b = 1 + \sum_{k \ge 2} \varepsilon^k B_k`$,
$`\omega = \sum_k \varepsilon^k \omega_k`$. The sum and difference of the p and m equations become

```math
x\,c\,\partial_x \Delta_P - c\,\Delta_P = x^2 \partial_x S + \omega x\,\partial_\theta S - \tfrac{1-\varepsilon}{\varepsilon}\, c\,(b-1)\,\Delta_P ,
\qquad
S = \varepsilon\,\frac{x^2 \partial_x \Delta_P - x c\,\partial_x S + \omega x\,\partial_\theta \Delta_P}{c\,(1-\varepsilon)\,b} .
```

The ansatz is the scaling measured in the table above: integer powers of ε, $`p, m \propto \varepsilon^{1/2}`$, c - 1 =
O(ε) and b - 1 = O(ε²). Proposition 1 and its consequence hold within it.

The scaling is forced by one measured fact, c − 1 = O(1/n), which says that gravity is weak (n(1 − ⟨c(0)⟩) → 3.65):

- E2 gives b − 1 ≈ (p² + m²)/(n − 1).
- E1 then gives c − 1 = O(n(b − 1)) = O(p²), so c − 1 = O(1/n) requires p = O(n^{−1/2}).
- The O(n) terms of E3–E4 force p + m = O(p/n), the measured p + m = O(n^{−3/2}).

Integer powers of ε beyond the overall ε^{1/2} are an assumption (analyticity in 1/n). It is consistent with the
held-out tests on Δ(D) but not implied by them.

**Proposition 1.** Let F(θ) be any smooth 2π-periodic function with odd harmonics only, ω₀ ≠ 0 (the
hypothesis only excludes the static case; the proof does not use it),
ω₁, ω₂, … any numbers and K₁(θ), K₂(θ), … any smooth odd-harmonic functions.
Then there is exactly one formal solution with D₀ = 2xF in which, at every order,
$`S_k`$ is an even polynomial in x starting at x², $`D_k - xK_k`$ is an odd polynomial starting at x³, and $`G_k`$
and $`B_{k+1}`$ are even polynomials (B starting at x²) with $`G_k(1) = 0`$. Every order is regular at the centre and
analytic at the light cone, and m(x) = p(-x) holds order by order.

The leading-order part of this freedom, any periodic profile with any period, is in Ecker, Ecker and Grumiller[^8]. The
all-orders statement was not found in the literature searched.

<details>
<summary>Proof of Proposition 1</summary>

*Proof.* By induction on k, with the structure above as the hypothesis for all orders below k. Write E for even
polynomials in x with smooth periodic coefficients.

1. $`B_{k+1}`$: The b equation at order k+1 gives $`B_{k+1}`$ algebraically (its coefficient is (n-1)b ≈ 1/ε)
   from $`x\partial_x B_k`$, (1+B) (P²+M²) and (1-ε)(1+B)B at lower orders. Since $`P^2 + M^2 = (S^2 + \Delta_P^2)/2`$
   with $`S \in x^2E`$ and $`\Delta_P \in xE`$, every term is in x²E.
2. $`G_k`$: The c equation at order k+1 reads $`-x\,\partial_x G_k = [(1-\varepsilon)\,c\,(b-1)]_{k+1} \in x^2 E`$.
   Dividing by x leaves only odd powers $`x^{2j-1}`$, j ≥ 1, so $`G_k = -\sum_j r_{2j} x^{2j}/(2j) + \text{const}`$ is
   an even polynomial with no $`\log x`$. The constant is fixed by $`G_k(1) = 0`$.
3. $`S_k`$: The numerator $`x^2\partial_x\Delta_P - xc\,\partial_x S + \omega x\,\partial_\theta\Delta_P`$ maps
   $`\Delta_P \in xE`$, $`S \in x^2E`$ into x²E. The denominator is 1 + O(ε) with coefficients in E, so its inverse is
   a power series in ε with coefficients in E. Hence $`S_k \in x^2 E`$.
4. $`D_k`$: The sum equation at order k is $`x\,\partial_x D_k - D_k = R_k`$, where $`R_k`$ collects
   $`x^2\partial_x S_k + \omega x\,\partial_\theta S_k \in x^3E`$, terms $`c\,(b-1)\,\Delta_P \in x^3E`$, and terms
   $`G_i\,(x\,\partial_x D_j - D_j)`$. The last are in x³E because $`x\partial_x - 1`$ annihilates $`xK_j`$. So $`R_k`$
   is odd and starts at x³, and $`D_k = x\int R_k\,x^{-2}\,dx = \sum_{j \ge 1} R_{k,2j+1}\, x^{2j+1}/(2j) + xK_k`$. The
   only obstruction, a term x¹ in $`R_k`$ that would produce $`x \log x`$ (not allowed at the centre), never occurs.
5. Symmetry: S even and $`\Delta_P`$ odd in x is the same as p(-x) = m(x).
6. Harmonic content: if P, M (so $`S, \Delta_P`$) contain only odd harmonics of θ and B, G only even ones at the
   lower orders, every step above preserves it (products of two odd-harmonic factors are even-harmonic, of an odd and an
   even one odd-harmonic, and $`\partial_\theta`$ keeps the harmonic), so the next order has it too.

Polynomials are analytic everywhere, so the light-cone condition is automatic, and c(1) = 1 holds by construction.
Nothing in the construction constrains F, ω₀ or the $`\omega_k`$. $`\square`$

</details>

The first orders, from `solver/largeD_expand.py` (sympy; third order by default, `largeD_expand.py 4` for the fourth):

```math
P_0 = xF, \quad B_2 = 2x^2F^2, \quad G_1 = F^2\,(1-x^2), \quad S_1 = 2x^2\,(F + \omega_0 F'),
\quad D_1 = x^3\,(\omega_0^2 F'' + 3\omega_0 F' + 2F - 2F^3) + xK_1 .
```

*Check.* `solver/largeD_formal_check.py` substitutes the expansion (through S₃, G₃, B₄) into the exact equations,
with F taken from the D = 60 solution. The relative residual of every equation falls like n⁻³ for
n = 50, …, 800, both for ω₀ = 2π/1.64389 and for a wrong ω₀ = 2π/1.4. The expansion is right
to that order, and it does not care what the period is.

**Consequence.** If Δ(D) is analytic in 1/D, as the double-double points support, it has a 1/D expansion. But its
coefficients cannot be computed order by order from the field equations, within the ansatz above. The selection works
through terms smaller than any power of 1/n.

*Comparison.* Ecker, Ecker & Grumiller (PRL 136, 191401 (2026)) derive a next-to-leading-order condition on the period
(their Eq. (20)). It turns out not to select Δ, and Proposition 1 stands
([below](#relation-to-ecker-ecker--grumiller)).

### Relation to Ecker, Ecker & Grumiller

Moved verbatim from README.md on 2026-12-21; the README keeps the results and links here.

Ecker, Ecker & Grumiller (PRL 136, 191401 (2026), [arXiv:2601.14358](https://arxiv.org/abs/2601.14358)) use the same gauge in their large-D expansion. Their f = α/a is our c, with f = 1 at the self-similarity horizon x = 1 for all τ. At leading order they find the same freedom as Proposition 1, which is any periodic profile $`\beta(\tau) = \Pi(0,\tau) \approx \sqrt{2/n}\,F(\omega\tau)`$, with any period. At next order they require f ≤ 1 near the horizon at the zeros of β, which gives β'' + 3β' = 0 there (their Eq. (20)). In our variables that is ω²F'' + 3ω F' = 0 at the zeros of F.

The inequality f ≤ 1 holds for every regular solution, whatever the period. From $`x b_x = b(p^2+m^2) - (n-1)b(b-1)`$
with b(0) = 1, b can never drop below 1, since at b = 1 the slope is p²+m² ≥ 0. Then $`x c_x = (n-1)c(b-1) \ge 0`$, so c
≤ c(1) = 1. Its apparent violation at next-to-leading order comes from truncating a perfect square in a window of width
O(1/n) around each zero. In the formal family of Proposition 1,

```math
b - 1 = 2\varepsilon^2x^2F(\theta-\delta\theta)^2 + 2\varepsilon^4\omega^2x^4F'^2 + \ldots, \qquad \delta\theta(x) = -\varepsilon\omega x^2\,\frac{3F'+\omega F''}{2F'} .
```

Their next-to-leading-order term is the cross term, which shifts the field's zero. The square term arrives one order
later. The discriminant 16ω²x⁶F'⁴ is positive for every F and ω. The double-double solutions bear this out:

- They are far from Eq. (20). The ratio (ω²F''+3ω F')/(3ω F') is 0.98–1.06 at D = 12–60, since F is nearly antisymmetric
  about its zeros.
- The zero line of p - m tilts as δθ(x) predicts. Measured over predicted at x = 1 is 0.69, 0.78, 0.84, 0.88 at D = 20,
  30, 45, 60, and the agreement is about 1% for x ≤ 0.3.
- The maximum of c at the centre approaches 1 - (ε³/2) ω²F'², their Eq. (22) in this scaling. The ratio rises from 0.36
  to 0.86 from D = 20 to 60.

So Eq. (20) does not select Δ, and Proposition 1 stands. Lai and Wen ([arXiv:2610.04960](https://arxiv.org/abs/2610.04960)) adopt the same next-to-leading-order condition as selecting the period, and the argument above applies to that use too.

Their conjecture Δ → 0 comes with no rate. Fitted on 10 ≤ D ≤ 45 and compared with 45 < D ≤ 61:

- A power-law approach to 0 ($`D^{-p}`$ times a series in 1/D, p ≥ 0.01) misses the held-out points by 6×10⁻⁸ or more,
  against 7×10⁻¹³ for the analytic series.
- A series in $`1/\ln D`$ with zero limit misses them by 1.3×10⁻¹¹ and still gives Δ ≈ 0.88 at D = 10³⁰.
- Adding a $`c/\ln D`$ term to the analytic series gives c ≈ 4×10⁻⁷ and leaves the limit at 1.6438937.

A power-law approach to 0 is excluded. A logarithmic one is disfavoured but cannot be excluded from D ≤ 61 alone.
Scripts: [`solver/eeg20/`](solver/eeg20/).

Their supercritical branch and its continuously self-similar checks are in
[notes/SUPERCRITICAL.md](notes/SUPERCRITICAL.md).

## Proposition 2: the leading-order problem, solved exactly

At leading order the equations are linear. They are the scalar wave equation on flat space in self-similar form, with c
= b = 1. For one harmonic $`e^{i\mu\theta}`$, put s = iμω.

**Proposition 2.**[^12][^13] The solution regular at the centre is, up to a constant,

```math
p - m = x\;{}_2F_1\!\left(\tfrac{1+s}{2},\,\tfrac{2+s}{2};\,\tfrac{n+1}{2};\,x^2\right),
\qquad
p + m = \frac{x(1-x^2)\,\partial_x(p-m) - (1+sx^2)\,(p-m)}{x\,(s-n+1)} .
```

Near the light cone it contains the non-analytic branch $`(1-x^2)^{\,n/2-1-s}`$ with the coefficient

```math
C(n, s) = \frac{\Gamma\!\left(\frac{n+1}{2}\right)\,\Gamma\!\left(s + 1 - \frac n2\right)}{\Gamma\!\left(\frac{1+s}{2}\right)\Gamma\!\left(\frac{2+s}{2}\right)} ,
```

which is finite and non-zero for every real ω ≠ 0, odd μ and n ≥ 2. So no time-periodic self-similar
solution of the linear problem is analytic at the light cone, in any dimension D ≥ 4.

<details>
<summary>Proof of Proposition 2</summary>

*Proof.* With c = b = 1 the difference equation gives
$`(n - 1)\,(p+m) = x^2\,\partial_x(p-m) - x\,\partial_x(p+m) + s x\,(p-m)`$, and the sum gives
$`x\,\partial_x(p-m) - (p-m) = x^2\,\partial_x(p+m) + sx\,(p+m)`$. Eliminating p+m gives

```math
x^2(1-x^2)\,y'' + x\,\big(n - 2 - 2(s+1)x^2\big)\,y' - \big(n - 2 + s(s+1)x^2\big)\,y = 0 , \qquad y = p - m ,
```

and with $`y = x\,w(z)`$, z = x², this is Gauss's equation
$`z(1-z)w'' + [\kappa - (\alpha+\beta+1)z]\,w' - \alpha\beta\,w = 0`$ with α = (1+s)/2, β = (2+s)/2, κ = (n+1)/2. Its
exponents are 0, 1-κ at z = 0 (so y ~ x or $`x^{2-n}`$; for n > 2 regularity, and for n = 2 parity (y = p - m is odd in
x because m(x) = p(-x), while x⁰ is even), picks $`{}_2F_1(\alpha,\beta;\kappa;z)`$) and 0, κ-α-β = n/2 - 1 - s at z =
1. The connection formula (Abramowitz & Stegun 15.3.6)

```math
{}_2F_1(\alpha,\beta;\kappa;z) = \frac{\Gamma(\kappa)\Gamma(\kappa-\alpha-\beta)}{\Gamma(\kappa-\alpha)\Gamma(\kappa-\beta)}\,{}_2F_1(\alpha,\beta;\alpha+\beta-\kappa+1;1-z)
+ (1-z)^{\kappa-\alpha-\beta}\,\frac{\Gamma(\kappa)\Gamma(\alpha+\beta-\kappa)}{\Gamma(\alpha)\Gamma(\beta)}\,{}_2F_1(\kappa-\alpha,\kappa-\beta;\kappa-\alpha-\beta+1;1-z)
```

holds because κ - α - β is not an integer (s is imaginary and non-zero). The second coefficient is C(n,s). The
Gamma function has no zeros, and its arguments α, β, α+β-κ are not poles because their imaginary parts
are μω/2, μω/2, μω ≠ 0. $`\square`$

</details>

*Check.* At 40 digits (mpmath), the formula satisfies the original first-order equations to 10⁻⁴⁰ for n = 18–1000. For
the fundamental at ω = ω∞, $`\lvert C\rvert = 0.0121,\ 0.0114,\ 0.0124,\ 0.0192,\ 0.0405`$ at n = 18, 38, 58, 200, 1000.
It grows like $`\sqrt n`$, with $`\lvert C\rvert/\sqrt n = 0.00128`$ at n = 1000, tending to
$`2\pi\,2^{-1/2}e^{-\pi\omega}/\lvert\Gamma(\alpha)\Gamma(\beta)\rvert = 0.00126`$. It is small only through the factor
of order $`e^{-\pi\mu\omega/2}`$.

The free wave equation in similarity coordinates has been analysed in 3+1 dimensions before, which contains the D = 4
case[^12], and the coefficient follows from Gauss's connection formula for the hypergeometric function[^13]. What
Proposition 2 adds is the closed-form light-cone coefficient for every D and harmonic.

**What this means.** At leading order the self-similar oscillation is a free scalar wave, and a free wave cannot be both
regular at the centre and analytic at the light cone. The non-analytic piece $`(1-x^2)^{n/2-1-s}`$ is smaller than any
power of 1/n at every fixed x < 1, which is why Proposition 1 never sees it. Gravity, through the O(1/n) couplings, has
to cancel its coefficient harmonic by harmonic. That cancellation is what must select Δ and the profile F. The next two
subsections show that gravity cannot do it while the wave travels to the light cone inside 0 < x < 1, and point to where
it has to happen instead.

## Proposition 3: what gravity does to the non-analytic piece

The non-analytic piece is a fast WKB mode. In the exact solution of Proposition 2 it is $`x^{2-n}(1-x^2)^{n/2-1-s}`$,
which varies on the scale 1/n. Linearize the field equations around the formal solution of Proposition 1 and look for
perturbations of that kind.

**Proposition 3.** Let F(θ) and ω be given and c = 1 - ε F²(1-x²) + O(ε²), as in
Proposition 1. Put

```math
\delta p = e^{-n\Phi(x)}\,\big(A(x,\theta) + O(1/n)\big), \qquad
\delta m = e^{-n\Phi(x)}\,\Big(\frac{1-x}{1+x}\,A(x,\theta) + O(1/n)\Big), \qquad
\Phi(x) = \ln x - \tfrac12 \ln(1-x^2) .
```

This solves the linearized equations on 0 < x < 1 to the order shown if and only if

```math
x(1-x^2)\,\partial_x A - 2\omega x^2\,\partial_\theta A = \big(1 + x - 2x^2F(\theta)^2\big)\,A ,
```

that is, along the characteristics $`\theta = \theta_0 + \omega\ln(1-x^2)`$,

```math
A = A_0(\theta_0)\,\frac{x}{1-x}\,\exp\!\Big(-\int_0^x \frac{2t\,F\big(\theta_0 + \omega\ln(1-t^2)\big)^2}{1-t^2}\,dt\Big) .
```

<details>
<summary>Proof of Proposition 3</summary>

*Proof.* Substitute into the linearized equations. The terms of order n come from $`x(x\mp c)\,\partial_x`$ acting on
$`e^{-n\Phi}`$ and from $`\tfrac n2 c\,(\delta p+\delta m)`$. With B the amplitude of δ m they read

```math
-x(x-1)\,\Phi'\,A = \tfrac12 (A+B), \qquad -x(x+1)\,\Phi'\,B = -\tfrac12 (A+B) .
```

A non-zero solution needs x(1-x²) Φ' = 1, which gives Φ, and then B = A(1-x)/(1+x). At order 1 the
corrections (a₁, b₁) satisfy a linear system with the same singular matrix,

```math
\frac12\begin{pmatrix} \dfrac{1-x}{1+x} & -1 \\[4pt] 1 & -\dfrac{1+x}{1-x} \end{pmatrix}
\begin{pmatrix} a_1 \\ b_1 \end{pmatrix} = \begin{pmatrix} R_p \\ R_m \end{pmatrix},
```

whose left null vector is (1+x, -(1-x)). The right-hand sides collect $`x(x\mp1)\,\partial_x`$ of A and B, the
$`\omega x\,\partial_\theta`$ terms, the $`\mp c`$ terms, and the gravity terms from c = 1 - ε G₁ inside
$`x(x\mp c)\,n\Phi'`$ and $`\tfrac n2 c`$. The perturbations of b and c, and G δ p, are smaller by 1/n and drop
out. Solvability, $`(1+x)R_p - (1-x)R_m = 0`$, multiplied by (1+x)/2, is the transport equation; with
G₁ = F²(1-x²) the gravity terms add up to −2x²F²A. A first-order equation integrates along its characteristics,
and $`\int (1+x)/(x(1-x^2))\,dx = \ln\big(x/(1-x)\big)`$ gives the prefactor. $`\square`$

</details>

Without gravity, a harmonic $`A = \alpha(x)e^{i\mu\theta}`$ gives $`\alpha = x(1-x)^{-1}(1-x^2)^{-s}`$ and
$`\delta p - \delta m = 2x^{2-n}(1-x^2)^{n/2-1-s}`$. That is exactly the second solution of Proposition 2, with its
exponents at the centre and at the light cone.

*Check.* `solver/largeD_fast_transport.py` integrates the linearized equations (b = 1, c = 1 - F²(1-x²)/n,
$`F = 2.72\sin\theta + 0.22\sin3\theta`$, ω = ω∞, 64 points in θ) from x = 0.9 to 0.72, starting
from the WKB data, and compares the result with the transported A:

| n | 100 | 200 | 400 | 800 | 1600 |
|---|---|---|---|---|---|
| relative error, no gravity (F = 0 in c) | 5.6×10⁻² | 2.9×10⁻² | 1.5×10⁻² | 7.5×10⁻³ | 3.8×10⁻³ |
| relative error, with gravity | 0.57 | 0.26 | 0.13 | 0.062 | 0.031 |
| relative error, full background (b, G, p of Proposition 1, with δ b, δ c) | 0.62 | 0.28 | 0.135 | 0.066 | 0.032 |

All fall like 1/n. Over this interval gravity multiplies the fast mode by about 40. The last row is
`solver/largeD_fast_transport_full.py`.

`solver/largeD_transport_sympy.py` repeats the derivation symbolically from the exact equations, with δ b and δ c kept:

- they come out at order $`\varepsilon^{3/2}e^{-n\Phi}`$;
- the half-integer orders vanish;
- the leading order gives B = A(1-x)/(1+x);
- a₁, b₁ drop out of the projection;
- the projected order-1 equation is −2/(1+x) times the transport equation.

**Consequences.**

1. Gravity acts on the non-analytic piece at order 1, not at order 1/n, through a factor that contains every power of
   F². Near the light cone the characteristic winds through all phases, F² averages, and the factor behaves like
   $`(1-x^2)^{\langle F^2\rangle}`$. So the light-cone exponent becomes $`n/2 - 1 - s + \langle F^2\rangle`$. The exact
   local analysis at x = 1 agrees. There $`x - c = -(1-x)\,(1 - c_x(1))`$ with $`c_x(1) = G(1)`$ (because c(1) = 1), m
   enters only one power later, and periodicity in θ gives the exponent
   $`(n/2 - 1 - s + \langle G(1)\rangle)/(1 - \langle G(1)\rangle)`$. On the double-double solutions
   (`hp/largeD_exponent.py`; $`\lvert c_x(1) - G(1)\rvert \le 1.7\times10^{-14}`$):

   | D | 20 | 30 | 40 | 50 | 60 | ∞ (fit in 1/n) |
   |---|---|---|---|---|---|---|
   | $`n\langle G(1)\rangle/2`$ | 2.038 | 2.435 | 2.678 | 2.844 | 2.964 | 3.59–3.70 |
   | $`\langle F^2\rangle`$ | 6.162 | 5.218 | 4.804 | 4.568 | 4.416 | 3.70–3.73 |
   | exponent shift, real part | 2.63 | 2.95 | 3.12 | 3.23 | 3.30 | |

   The two agree only in the limit, where both extrapolate to about 3.70. At finite D the 1/n corrections are large.
   With a shift of about 3.7 at D = ∞, an expansion in the amplitude of the wave is not a route to the selection.
2. The factor never vanishes. Gravity rescales the fast mode along each characteristic, but it cannot cancel it on the
   way to the light cone. The light-cone coefficient is zero only where the mode is never created.
3. Every characteristic $`\theta = \theta_0 + \omega\ln(1-x^2)`$ reaches the centre, and there the fast mode is the
   singular branch $`x^{2-n}`$ (the second solution of Proposition 2). A solution regular at x = 0 therefore has A₀ = 0
   on every characteristic. At any order of this WKB expansion it carries no fast mode on 0 < x < 1. A size argument
   would not exclude an exponentially small A₀, since it only says that $`e^{-n\Phi}`$ is exponentially large for
   $`x < 1/\sqrt2`$. Regularity does. The non-analytic piece comes from a Stokes phenomenon, which the next subsection
   locates.

![The past light cone of the singularity with the solver's node rays, beside the size of the fast mode exp(-n Phi(x)) along x for D = 20, 40 and 60, equal to 1 at x = 1/sqrt 2 for every D](hp/light_cone.svg)

**The light cone and the fast mode** (`hp/plot_light_cone.py`; exact formulas, no data). Left: the singularity at
r = 0, t = t*, its past light cone x = r/(t* − t) = 1, and the rays of the solver's nodes x = 0.3 … 0.7. Right: the
fast mode e^(−nΦ(x)) that carries the selection ([notes/LARGE_D_WALL.md](notes/LARGE_D_WALL.md)) has size exactly 1 at
x = 1/√2 for every D, is huge deeper inside and exponentially small near the light cone. The solver matches at
x = 0.7, where the mode is 10^0.16 at D = 20 and 10^0.50 at D = 60, so its condition sits where the effect is of
order one.

## Proposition 4: late orders of the leading-order series

A divergent series records the exponentially small terms it switches on in its late orders[^14]. If the switched-on term
is $`n^{-g}e^{-n\chi(x)}`$, the coefficients behave like $`y_k \sim K\,Q(x)\,\Gamma(k-g)/\chi(x)^{k-g}`$. At leading
order this can be checked exactly, because the 1/n expansion of $`x\,{}_2F_1`$ from Proposition 2 is explicit.
`solver/largeD_linear_late.py` computes it to order 122 at 90 digits and reads χ and g off consecutive ratios of
$`y_k`$:

| x | χ measured (orders 100–120) | Φ(x) - iπ/2 | g measured |
|---|---|---|---|
| 0.6 | −0.27 − 1.57i to −0.30 − 1.58i | −0.288 − 1.571i | scattered |
| $`1/\sqrt2`$ | 0.0069 - 1.5703i | −1.571i | −0.52 − 4.50i |
| 0.8 | 0.291 - 1.5704i | 0.288 - 1.571i | −0.55 − 4.27i |
| 0.9 | 0.728 - 1.5694i | 0.725 - 1.571i | −0.47 − 4.26i |

So the singulant is χ(x) = Φ(x) - iπ/2 to the accuracy of 120 orders (for about 0.0657 < x < 0.9978; see Proposition 4).

The exponent read off two ratios carries a 1/k error. With the constant below fixed, the data are consistent with
$`g = -(s + \tfrac12) = -0.5 - 3.82i`$ exactly, the power $`n^{s+1/2}`$ that C(n,s) carries for large n.

Below $`x = 1/\sqrt2`$ the readings scatter, for two reasons:

- The next singulant, Φ + iπ/2, has the same modulus but a small weight (8×10⁻⁵ at x = 0.5,
  $`e^{-\pi\omega} \approx 6\times10^{-6}`$ at $`1/\sqrt2`$, $`e^{-2\pi\omega}`$ as x → 1). The two-ratio estimator
  amplifies it by about $`k\,\lvert e^{i\varphi}-1\rvert^2`$.
- At x = 0.6, k ≥ 110 the direct series also loses 70–84 of its 90 digits to cancellation.

The prefactor and the constant are predicted too (next subsection). The full form, with χ = τ₀, is the one stated in
Proposition 4 below. `solver/largeD_dingle_K.py` divides the measured $`y_k`$ (orders 92–122) by that form and
extrapolates in 1/k:

| x | 0.6 | $`1/\sqrt2`$ | 0.8 | 0.9 | 0.95 |
|---|---|---|---|---|---|
| $`K_{\text{measured}}/K`$ | 1.08 + 0.06i | 1.01 - 0.10i | 0.9936 + 0.0022i | 1.0006 - 0.0002i | 1.0010 - 0.0015i |

The first two columns carry the estimator's interference. The singulant, the exponent and the constant are proved:

**Proposition 4 (late orders of the leading-order series).**[^14] Let 0 < x < 1, Φ = ln x − ½ ln(1 − x²),
$`\tau_\ell = \Phi - i\pi(\ell+\tfrac12)`$, and let $`y = x\,{}_2F_1(\alpha,\beta;\kappa;x^2)`$ with κ = (n+1)/2, α =
(1+s)/2, β = (2+s)/2, $`y \sim \sum_k y_k\varepsilon^k`$, ε = 1/n. If $`\lvert\Phi\rvert < (\sqrt3/2)\pi`$ (equivalently
x₋ < x < x₊ with x∓ = (1 + e^(±√3π))^(−1/2), about 0.0657 and 0.9978), then

```math
y_k = x^2(1-x^2)^{-1-s}\,\Gamma(k+s+\tfrac12)\bigg(\frac{K}{\tau_0^{\,k+s+\frac12}} + \frac{K'}{\tau_{-1}^{\,k+s+\frac12}}\bigg)\big(1 + O(1/k)\big), \qquad K = e^{-i\pi(1+s)}\,\frac{2^{-s-1/2}}{\Gamma(\alpha)\Gamma(\beta)}, \quad K' = e^{i\pi(1+s)}\,\frac{2^{-s-1/2}}{\Gamma(\alpha)\Gamma(\beta)} .
```

For μω > 0 the ℓ = 0 term dominates: the ℓ = −1 term is $`e^{-2\mu\omega(\pi - \arg\tau_{-1})}`$ times it in modulus,
for every k, from 8×10⁻⁵ (x = 0.5) to 5×10⁻⁸ (x = 0.95) at μ = 1. For μω < 0 the series is the complex conjugate of the
series at −μ, and the ℓ = −1 term dominates. If $`\lvert\Phi\rvert > (\sqrt3/2)\pi`$ the late orders are governed
instead by the x-independent singularities ±iπ.

<details>
<summary>Proof of Proposition 4 (Euler integral, Watson's lemma, Darboux's method)</summary>

1. *Euler integral.* For Re κ > Re β (n > 1),
   $`{}_2F_1 = \frac{\Gamma(\kappa)}{\Gamma(\beta)\Gamma(\kappa-\beta)}\int_0^1 t^{\beta-1}(1-t)^{\kappa-\beta-1}(1-zt)^{-\alpha}\,dt`$.
   With $`1 - t = e^{-2\tau}`$ and κ = (1 + 1/ε)/2,
   $`y = x\,P(\kappa)\cdot 2\int_0^\infty e^{-\tau/\varepsilon}G(\tau)\,d\tau`$, where
   $`G = e^{(2\beta-1)\tau}(1-e^{-2\tau})^{\beta-1}(1-z+ze^{-2\tau})^{-\alpha}`$, P = Γ(κ)/(Γ(β)Γ(κ−β)) and z = x².
2. *Singularities of G.* Write $`G = \tau^{\beta-1}H`$. H is analytic except where $`1 - z + ze^{-2\tau} = 0`$, i.e.
   $`\tau = \tau_\ell`$ (each a simple zero, so $`H \propto (1-\tau/\tau_\ell)^{-\alpha}`$ there), and at the branch
   points τ = iπm, m ≠ 0, of $`(1-e^{-2\tau})^{\beta-1}`$. On τ > 0, $`1 - z + ze^{-2\tau} > 1 - z > 0`$ and
   $`\lvert G\rvert \le Ce^{\tau}`$, so Watson's lemma gives
   $`2\int_0^\infty e^{-\tau/\varepsilon}G \sim 2\sum_m H_m\Gamma(m+\beta)\varepsilon^{m+\beta}`$, with
   $`H = \sum_m H_m\tau^m`$.
3. *Darboux.* The radius of convergence of $`\sum H_m\tau^m`$ is $`R = \min(\lvert\tau_0\rvert, \pi)`$. If
   $`\lvert\tau_0\rvert < \pi`$, the only singularities on $`\lvert\tau\rvert = R`$ are τ₀ and $`\tau_{-1}`$, both of
   type $`(1-\tau/\tau_\ell)^{-\alpha}`$, so
   $`H_m = \sum_{\ell=0,-1} h_\ell\,\frac{\Gamma(m+\alpha)}{\Gamma(\alpha)\,m!}\,\tau_\ell^{-m}\,(1+O(1/m))`$ with
   $`h_\ell = \lim_{\tau\to\tau_\ell}H(\tau)(1-\tau/\tau_\ell)^{\alpha}`$ (continued along the ray from 0).
4. *Prefactor.* $`P(\kappa)(2\varepsilon)^{\beta}(1+\varepsilon)^{-\beta}\Gamma(\beta) = 1 + \sum_j p_j\varepsilon^j`$,
   from Binet's expansion of ln Γ(κ) − ln Γ(κ−β), whose Borel transform is singular only at τ = iπm;
   $`(1+\varepsilon)^{\beta}`$ converges.
5. *Product.* If $`A = \sum a_k\varepsilon^k`$ has Borel radius $`\rho_A`$ and $`B = \sum b_j\varepsilon^j`$ has
   $`\rho_B > \rho_A`$, then $`(AB)_k = b_0a_k(1+O(1/k))`$, since
   $`\lvert b_ja_{k-j}/a_k\rvert \lesssim (\rho_A/\rho_B)^j\,j!(k-j)!/k!`$. Here b₀ = 1 and the powers
   $`\varepsilon^{\pm\beta}`$ cancel: $`y_k = \frac{x\,2^{1-\beta}}{\Gamma(\beta)}\,\Gamma(k+\beta)H_k\,(1+O(1/k))`$.
6. *Combining.* $`\Gamma(k+\alpha)\Gamma(k+\beta)/\Gamma(k+1) = \Gamma(k+s+\tfrac12)(1+O(1/k))`$. Evaluating h₀ in
   closed form (with $`e^{2\tau_0} = z/(z-1)`$ the factors reduce to $`x^2(1-x^2)^{-1-s}`$ times K) gives the statement.
   If $`\lvert\tau_0\rvert > \pi`$, then R = π and step 3 applies to ±iπ instead. ∎

This proof replaces an earlier derivation by a pole sum in κ and Poisson summation, which left five gaps. Its exactness
was checked numerically. `solver/largeD_linear_poles.py` gives the pole sum equal to the direct series to 10⁻⁴⁹–10⁻⁹¹ at
x = 0.3, 0.5, 0.6, k ≤ 60, and `solver/largeD_linear_poisson.py` splits it into the singulant tower at x = 0.5, k = 30
within 10⁻¹⁹. The integral representation holds for every 0 < x < 1, and the explicit constants settle which singularity
dominates.

</details>

*Check* (`solver/largeD_prop4/euler_late.py`, `solver/largeD_prop4/kcheck.py`,
`solver/largeD_prop4/switch2.py`).

- At x = 0.9, $`y_k`$/prediction − 1 extrapolates to (−0.9 − 2.3i)×10⁻³ over k = 100–122.
- The derived constant equals K to 1 + s(1 − s)/(4k), that is 1 + (3.65 + 0.96i)/k at μ = 1, at x = 0.5, 0.8, 0.9.
- At x = 0.999 and 0.9999 the measured singulant is −3.135i → −iπ, not Φ − iπ/2, as the statement predicts.

Closer to the light cone than x = 0.9978 the late orders are dominated by the x-independent singularities ±iπ, which
come from the Γ-function prefactor and the endpoint factor $`(1-e^{-2\tau})^{\beta-1}`$. Their exponentials
$`e^{\mp i\pi n}`$ are pure phases, not exponentially small terms. So they do not affect the Stokes-line argument below,
which concerns the $`\tau_\ell`$.

What this says:

- $`e^{-n\chi} = e^{in\pi/2}\,x^{-n}(1-x^2)^{n/2}`$ is the fast mode of Proposition 3, and $`x^2(1-x^2)^{-1-s}`$ is its
  transported amplitude at F = 0. The divergence of the 1/n series and the non-analytic piece are the same object.
- χ vanishes only at x = ∞ (Φ(∞) = iπ/2 on this branch). So the fast mode is born at the outer singular point of the
  equations, not in 0 ≤ x ≤ 1.
- Its Stokes line ($`\mathrm{Im}\,\chi = 0`$, $`\mathrm{Re}\,\chi > 0`$) is the real axis x > 1 approached from above,
  where $`\chi = \ln\big(x/\sqrt{x^2-1}\big)`$. On 0 < x < 1, $`\mathrm{Im}\,\chi = -\pi/2`$, so nothing is switched on
  there, as Consequence 3 requires. The Stokes line ends at the light cone, so a loop around x = 1 crosses it. That is
  where the branch $`(1-x^2)^{n/2-1-s}`$ and its coefficient C(n,s), the Stokes multiplier, come from.
  $`\mathrm{Im}\,\chi = 0`$ holds on the imaginary axis too, but there $`\mathrm{Re}\,\chi < 0`$, so it does not switch
  this exponential.
- A direct test agrees. The 1/n series truncated near its smallest term reproduces the exact $`x\,{}_2F_1`$ inside 0 < x
  < 1 to far below the size the singular branch would have there (`solver/largeD_linear_truncation.py`). At x = 0.9, n =
  60 the smallest difference is 4×10⁻⁴⁰ against $`\lvert C\rvert\times\text{branch} = 7\times10^{-21}`$, and at x = 0.8,
  n = 40 it is 10⁻²³ against 2×10⁻⁷. So the regular solution carries no fast mode inside the light cone.

With gravity this suggests a **working hypothesis**, stated precisely:

**Conjecture 1 (selection at D = ∞).** For n = D − 2 let $`F_n(\theta) = \sqrt n\,\partial_xp(0,\theta)`$ and
$`\omega_n = 2\pi/\Delta(D)`$ be the profile and frequency of the critical solution. Assume (H1) $`F_n \to F_\infty`$
uniformly on a strip $`\lvert\mathrm{Im}\,\theta\rvert < \sigma`$ for some σ > 0 and ω_n → ω∞ > 0 (the data give σ ≈
1.4, the harmonic decay rate), and (H2) the formal family of Proposition 1 with data (F_n, ω_n, K_k) is the asymptotic
expansion of the solution uniformly on δ ≤ x ≤ 1 − δ (checked: residuals ∝ n⁻³ through third order). Then
$`S_\nu(F_\infty, \omega_\infty) = 0`$ for every odd ν, where $`S_\nu`$ are the fast-type Stokes multipliers of the
inner problem of the next subsection. Conversely, a zero of S at which the Jacobian with respect to (F, ω), modulo the
phase, is invertible should continue to critical solutions for all large n.

<details>
<summary>The argument for the conjecture, and where rigour fails</summary>

The argument has four links:

- The inner problem resums the outer series' top-degree terms (checked to 2×10⁻¹³ through order 10).
- The outer series' light-cone exponential is fixed by the inner singularity at x = ∞. This is exact in the linear
  case, where the outer late-order constant of Proposition 4 is the inner Weber Stokes constant.
- The switched exponential reaches the light cone through an invertible map.
- Analyticity at the light cone forces C = 0, hence S = 0.

The invertible map S ↦ C is, at leading order in 1/n, a composition of three maps:

1. Inner–outer matching on 1 ≪ x ≪ √n. The inner fast mode
   $`e^{-1/(2\xi^2)}\xi^{2\langle F^2\rangle}e^{\Pi(\theta)}S(\theta_0)`$, θ₀ = θ − 2ω ln ξ, matches the outer WKB mode
   $`e^{-n\Phi}A`$ on the branch above the real axis x > 1, where Φ = ln(x/√(x² − 1)) + iπ/2.
2. The outer transport of Proposition 3 along x > 1 with real θ. It has real coefficients while εx²F² ≪ 1, and it acts
   along real characteristics as multiplication by a non-vanishing function composed with a shift. So it is invertible
   on Fourier sequences of at most exponential growth.
3. The half-monodromy at the regular singular point x = 1. It continues the singular Floquet branch
   $`(1-x)^{\Lambda}\varphi(\theta - \omega'\ln(1-x))`$ (ω' = ω/(1 − ⟨G(1)⟩)) from x > 1 to x < 1, which multiplies
   harmonic μ by $`e^{-i\pi\Lambda}e^{\pm\pi\mu\omega'}`$, a diagonal map with non-zero entries.

So C ≡ 0 ⇔ S ≡ 0 at leading order. In the linear case this is exact (Proposition 2 and the large-n form of C(n,s), with
the constant proved in Proposition 4).

Where rigour fails:

- **(a) Borel summability of the nonlinear series is not proved.** For a fixed number of harmonics it is not needed,
  since the selection theorem below works with actual solutions and fixed-order truncations
  ([proof/B3_borel.md](proof/B3_borel.md) §1). Recomputed in ball arithmetic, the outer late orders show no singularity
  near the positive real axis at one and three harmonics. At three there is an x-independent one near the negative real
  axis (ζ ≈ −1.2), which does not obstruct summation along ℝ⁺ but may approach the origin as the number of harmonics
  grows (B3_borel.md §5).
- **(b) Uniformity in the harmonic index.** The weights $`e^{\pi\lvert\mu\rvert\omega/2}`$ grow like e^{6.0|μ|} while
  F's harmonics decay only like e^{−1.4|μ|}. So an O(1/n) relative error in a high harmonic is amplified when it mixes
  into low harmonics through $`e^{\Pi}`$. The leading-order equivalence holds harmonic by harmonic, but the n at which
  it becomes accurate may grow with the number of harmonics, the same mechanism that defeated fixed-M truncation. A
  proof needs a function-space formulation, e.g. on the strip $`\lvert\mathrm{Im}\,\theta\rvert < \sigma`$ with σ < 1.4
  and the weights in a dual norm.
- **(c) Uniformity at x = 1.** The outer WKB amplitude is singular there (A ∝ (1 − x)⁻¹) and must be matched to the
  Frobenius solution on 1/n ≪ |1 − x| ≪ 1. The exponents agree (Λ = n/2 − 1 − s + ⟨F²⟩ + O(1/n) on both sides), but the
  matching has not been written out.

Status of these gaps ([PROOF.md](PROOF.md)). For a model truncated to M harmonics the selection theorem is written out
lemma by lemma ([proof/C_selection.md](proof/C_selection.md)), on published templates (Xie–Tanveer;
Baldomá–Fontich–Guardia–Seara).

- Gap (c) reduces to Olver's error control up to a routine step.
- The inner half of gap (a) reduces to Braaksma's summability theorem, and the outer half is not needed at fixed M. Its
  status, and that of the one-harmonic theorem, is in [SELECTION.md](SELECTION.md#what-is-open).
- Gap (b) is narrower than stated above ([proof/B_tail.md](proof/B_tail.md)). Stated without harmonics, the condition is
  S(θ₀) ≡ 0 on the real label circle and uses F only on the real line. The weights $`e^{\pi\lvert\nu\rvert\omega/2}`$
  are the linear connection coefficients of each label harmonic and cancel in every tuning equation. The data agree. The
  tuning ratio is the same for every ν to six digits (|q|A² = 0.0633), and the neighbour-family amplitudes fall by
  10⁴–10⁸ per harmonic pair instead of growing.
- The weights do come back under naive Galerkin truncation (σ₆ from a five-harmonic projection is −1371 against −0.0003
  − 0.0011i), so a tail lemma must be stated for the jump-conditioned truncation (`hier.py --schur`). The tail it must
  bound looks provable. It is about 4–6 in r₁ above M = 5 and 0.2–0.35 above M = 7, against about 4 needed for a 10⁻³
  box.

A computer-assisted certificate of the inner zero has a concrete route ([proof/A_certify.md](proof/A_certify.md),
[proof/D_entire.md](proof/D_entire.md)), and for the one-harmonic model it is done.

**Theorem A(M = 1)** ([proof/A_certify.md](proof/A_certify.md) §12.6). Assume Braaksma's 1-summability theorem, the one
fact taken from the literature. Then the one-harmonic selection condition has exactly one zero in the box (2.5421480475,
0.7769940136) ± 10⁻⁹ in (A, ω/ω∞), it is simple, and it lies at A ∈ [2.54214804761338, 2.54214804761975], ω/ω∞ ∈
[0.776994013607438, 0.776994013612010]. Here ω∞ is the codes' reference value 2π/1.64389375, which differs from 2π/Δ∞ by
2.8×10⁻⁹ relative. The proof is computer-assisted in ball arithmetic:
- a validated Lohner integrator and Krawczyk's test certify one jump component at one radius (§9, redone on a lower
  path in §11);
- an independent review checked it ([proof/A_review.md](proof/A_review.md)), and a separate C++ implementation with CAPD
  confirms it and certifies a box ten times larger (§10);
- lemma 6a shows that this component vanishing means the whole jump vanishes (§11);
- lemma 6b shows that the computed solution is the Borel sum: near ξ = 0 by a start-value contraction (§11), and on the
  annulus 0.0624 ≤ |ξ| ≤ 0.2 by a covering with 178 validated Taylor discs (§12).

The disc covering has not yet been independently re-implemented. The model is the one-harmonic truncation, not the full
selection condition.

**Theorem A(M = 3)** ([proof/A_M.md](proof/A_M.md), [proof/A_lemmas_M.md](proof/A_lemmas_M.md) §7). Assume Braaksma's
theorem. Then the three-harmonic selection condition (S₁ = S₃ = 0) has exactly one zero in a box of half-width 10⁻¹⁰
about A = 2.7264758856, ω/ω∞ = 1.0156030949 (with B₃, C₃ about 0.1444194785, 0.0110874259), and it is simple. It lies at
A ∈ [2.72647588563034, 2.72647588563142], ω/ω∞ ∈ [1.01560309485744, 1.01560309485803].

- Unlike the one-harmonic zero, which is 29% from the selected period, this one is 1.6% above ω∞, with the measured
  amplitude (2.70–2.72).
- The same steps carry over. They are a point certificate with four real jump conditions, and lemmas S, 6a, 6b₀ and 6b₁
  for M harmonics, certified on boxes containing it (6a with ρ₆ₐ = 0.034, 6b₁ by 183 discs).
- An independent review ([proof/A_M_review.md](proof/A_M_review.md)) re-derived the Krawczyk inclusion in exact rational
  intervals from the saved box, checked single Lohner steps and the start values against 60–75-digit references,
  confirmed hypotheses H1–H3 and reran lemma 6a. It found no error that changes a number or a verdict.
- Not yet reviewed, here or at M = 1, are the majorant code of lemmas S and 6b₀ and the 6b₁ disc certificates.
- At M = 5 the same certificate fails, because the interval enclosures grow too fast along the arc. A second-order
  design certifies it instead ([proof/A_M2.md](proof/A_M2.md)).
- The first coefficient σ₁ of the untruncated condition is also enclosed rigorously (±3.5×10⁻⁵).

Evidence beyond the linear case comes from the amplitude expansion ([next subsection](#the-inner-problem-at-large-x)).
The conditions $`S_\nu = 0`$ for |ν| ≥ 3 alone predict the echo's shape as extrapolated from the solutions. The
predicted finite harmonic decay rate of about 1.4 agrees with the data, consistent with (H1).

</details>

## The inner problem at large x

Near x = ∞ the large-n expansion is not uniform. At $`x \sim \sqrt n`$:

- ε x²F² = O(1), so c - 1 = O(1) and gravity is no longer weak;
- $`p \approx \varepsilon^{1/2}xF = O(1)`$;
- $`e^{-n\Phi} \to e^{\mp in\pi/2}e^{-n/(2x^2)}`$, so fast and slow modes are no longer separated.

Put $`\xi = x/\sqrt n`$, y = p - m (unscaled, as in Propositions 2 and 4; `Dd` in the scripts),
$`\sigma = \sqrt n\,(p+m)`$, b - 1 = η/n, and $`L = \xi^2\partial_\xi + \omega\xi\,\partial_\theta`$. The difference and
sum of the p, m equations and the b, c equations give, at leading order,

```math
L\,y = c\,\sigma, \qquad
L\,\sigma = c\,\xi\,\partial_\xi{y} + c\,\big(\tfrac12 y^2 - 1\big)\,{y}, \qquad
\xi\,\partial_\xi c = \tfrac12\,c\,{y}^2 , \qquad \eta = \tfrac12 y^2 .
```

No large parameter is left, so this problem is the same for every n. Up to a change of variables it is Rozali and Way's
leading-order large-D system[^6] (see Proposition 5).

The derivation, term by term:

- In the difference equation the terms of order $`\sqrt n`$ are $`x^2\partial_x{y}`$, $`\omega x\,\partial_\theta{y}`$
  and n c (p+m).
- In the sum, the order-1 terms are $`x^2\partial_x(p+m)`$, $`x c\,\partial_x{y}`$, $`\omega x\,\partial_\theta(p+m)`$
  and $`(G - c)\,y`$ with G = cη.
- The b equation becomes algebraic, η = p² + m².

The inner problem's properties (resummation, Kummer, the Borel structure) and the M = 1, 3, 5, 7 computations in
detail are in [notes/INNER_STOKES.md](notes/INNER_STOKES.md).

The large-n form of the light-cone coefficient, from the matching in the second bullet (Λ = n/2 - 1 - s is the
light-cone exponent of Proposition 2):

```math
C(n,s) = -2\pi i\,\frac{2^{-s-1/2}}{\Gamma(\alpha)\Gamma(\beta)}\,(n+1)^{s+1/2}\,e^{-i\pi\Lambda}\,\big(1 + O(s^2/n)\big), \qquad \Lambda = \tfrac n2 - 1 - s .
```

*Check* (`solver/largeD_stokes_C.py`). The ratio of the two sides is 1.00014 at n = 10⁵ for μ = 1 (1.0013 for μ = 3),
with $`n\,(\text{ratio} - 1) \to 13.9 - 7.6i`$, of the size of $`\lvert s^2\rvert = 14.6`$. At D = 20–60 the ratio is
still about 2.1–1.27 for μ = 1, because the asymptotics need μ²ω² ≪ n.

So, asymptotically for large n, the light-cone coefficient of Proposition 2 is the n-independent Stokes constant
$`2^{-s-1/2}/(\Gamma(\alpha)\Gamma(\beta))`$ of a $`{}_2F_0`$ times $`(n+1)^{s+1/2}`$ and a phase.

**First computation with gravity** (harmonics $`\lvert\mu\rvert \le M`$), by two independent implementations that share
no code:

- *Lateral solutions* (`solver/inner_stokes/`). The inner equations are integrated from just above and just below the
  Stokes line and differenced.
- *Borel–Darboux* (`solver/inner_borel/`, ball arithmetic with python-flint). The late orders of the inner series are
  fitted with the predicted fast-mode exponents.

**Without truncation: the amplitude expansion** (`solver/inner_amp/`).

*The inner problem is a Weber (parabolic-cylinder) problem* (derived). With t = 1/ξ and the characteristic coordinate
$`\phi = \theta + \omega\ln t`$, $`L = -\partial_t`$ at fixed φ, and eliminating σ gives

```math
y'' + \Big(c^2t - \frac{c'}{c}\Big)\,y' + c^2\Big[\omega\,\partial_\phi y + \big(1 - \tfrac12 y^2\big)\,y\Big] = 0, \qquad t\,c' + \omega\,\partial_\phi c = -\tfrac12\,c\,y^2
```

Here $`' = \partial_t`$ at fixed φ. Along each characteristic this is a softening anharmonic oscillator with friction
c²t. Without gravity, $`w = t^{-s}y`$ obeys Hermite's equation $`w'' + tw' + (1+s)\,w = 0`$, and $`w = e^{-t^2/4}v`$
gives Weber's $`v'' + (\tfrac12 + s - \tfrac14t^2)\,v = 0`$. By the duplication formula
$`2^{-s-1/2}/(\Gamma(\alpha)\Gamma(\beta)) = 1/(\sqrt{2\pi}\,\Gamma(1+s))`$ (checked numerically for ν = 1, 3), so the
large-n coefficient is

```math
C(n,s) \approx -\,i\,\frac{\sqrt{2\pi}}{\Gamma(1+s)}\,(n+1)^{s+1/2}\,e^{-i\pi\Lambda},
```

This is Weber's classical Stokes constant $`\sqrt{2\pi}/\Gamma(-\nu_W)`$ with $`\nu_W = -1-s`$.

<details>
<summary>The amplitude expansion in detail: every harmonic exact, the shape, the harmonic-1 condition and where its zero is real, the planted test, twenty-two orders</summary>

- *Every harmonic exact.* Put $`F = A\sin\theta + \sum_{\nu\ge3} f_\nu(A)\,e^{i\nu\theta}`$ (+ c.c.). Harmonic μ first
  appears at order $`A^{\lvert\mu\rvert}`$, so keeping $`\lvert\mu\rvert \le K`$ at each order in A is exact. There is
  no truncation error, unlike fixed M (`solver/inner_amp/amp_series.py` matches `solver/largeD_inner.py` to 2–4×10⁻¹⁶ at
  orders 0–3). The
  late orders of each harmonic are normalized by its exact linear form Γ(α + j - δ/2) Γ(β + j - δ/2),
  $`\delta = \langle F^2\rangle`$, and de-mixed by $`e^{-\Pi}`$. Without that, harmonics ≥ 5 never reach their
  asymptotic regime (corrections ~(νω)²/j), which is probably part of why fixed-M truncation misbehaves.
- *The higher-harmonic conditions predict F∞'s shape* (computed; compared with data). Tuning $`f_\nu`$ order by order so
  that $`S_\nu = 0`$ for $`\lvert\nu\rvert \ge 3`$ (residuals ≤ 10⁻⁹ of the linear sizes), at A = 2.72 and ω = ω∞, gives
  $`\lvert F_3/F_1\rvert = 0.055`$ and $`\lvert F_5/F_1\rvert = 0.0031`$ (the f₃ series converges: 0.0855, 0.0131,
  0.0016). The double-double solutions at D = 20–60, extrapolated in 1/n (`hp/largeD_Fratios.py`, polynomials of degree
  2–3), give $`\lvert F_3/F_1\rvert \to 0.0552`$–0.0549 and $`\lvert F_5/F_1\rvert \to 0.0034`$–0.0032 (degree 1: 0.058,
  0.0041). This was the first number the D = ∞ selection rule gave here that can be checked against the solutions, and
  it agrees to the precision of the extrapolation.
- *Leading structure and a prediction* (conjectured). At D = 4, Martín-García and Gundlach found the Fourier
  coefficients of the critical solution to decay exponentially in τ with phases linear in k, and compared them with a
  Poisson-kernel sum (their Sec. IV.2, Eq. (59))[^3]. The tuned ratios are $`f_{\nu+2}/f_\nu \approx q(\omega)\,A^2`$
  with q nearly the same for every ν (at ω∞: q = 0.00850 + 0.00114i, 0.00851 + 0.00085i, 0.00852 + 0.00082i for ν = 1,
  3, 5; roughly 1/q ≈ 8ω² - 4iω - 1.3), so $`F \approx 2\,\mathrm{Re}\big[F_1e^{i\theta}/(1 - qA^2e^{2i\theta})\big]`$
  with singularities at
  $`\lvert\mathrm{Im}\,\theta\rvert \approx \tfrac12\ln\big(1/\lvert q\rvert A^2\big) \approx 1.4`$, well inside πω/2 ≈
  6. If so, F∞ is not entire, and the harmonic decay rate (1.02 at D = 60, growing) levels off near 1.4 instead of
     growing like $`\tfrac14\ln n`$. The data support this. The measured ratios $`\lvert F_{\nu+2}/F_\nu\rvert`$, ν = 1,
     …, 9, are 0.080, 0.106, 0.118, 0.125, 0.129 at D = 60 and extrapolate (degree 3 in 1/n) to 0.055, 0.059, 0.065,
     0.069, 0.072. These are finite, close to each other and to $`\lvert q\rvert A^2 \approx 0.063`$, i.e. a decay rate
     of 1.3–1.45 per harmonic. The extrapolations are not fully converged (they still fall by 0.003–0.004 from degree 2
     to 3).
- *The harmonic-1 condition* (`solver/inner_amp/amp_flint_par.py --fit phys`, python-flint at 640 bits;
  `solver/inner_amp/zero_selection.py`, `arg_crossing.py scan13b`). With the higher harmonics tuned,
  $`S_1/S_1^{(1)} = 1 + \sigma_1A^2 + \sigma_2A^4 + \ldots`$. The late orders of harmonic ν at order k contain every
  neighbour family ν′ with |ν′| ≤ k (they enter through the label θ₀ at relative order 1/j), and the fits must include
  them all. A first basis with only ν′ − ν = ±2, ±4, ±6 (`solver/inner_amp/amp_flint.py`) is good through σ₄, biases σ₅
  by 7×10⁻⁷, and
  from order 13 on mis-tunes the higher harmonics, which wrecked σ₆–σ₈. With all families, at ω∞, J = 750 and 1000 agree
  to about 10⁻¹⁹: σ₁ = 0.74358457992 + 0.52447485276i, σ₂ = 0.11879383784 + 0.39807457035i, σ₃ = −0.05397185243 +
  0.11658742432i, σ₄ = −0.02886475753 + 0.01077835879i, σ₅ = −0.00555413676 − 0.00280595708i, σ₆ = −2.7853745790×10⁻⁴ −
  1.0776628405×10⁻³i, σ₇ = 1.0223846436×10⁻⁴ − 1.4905053530×10⁻⁴i
  (`solver/inner_amp/data/sigF_w1.0000_K15_J750_phys.json`, and `solver/inner_amp/data/sigF_w1.0000_K15_J1000_phys.json`
  for J = 1000).
- *At ω∞ the harmonic-1 condition has a nearly real zero at the measured amplitude.* The coefficients τ_k of $`\ln S_1`$
  in x = A² have arg τ_k/π = 0.878, 0.944, 0.978, 0.986, 0.992, 0.995 for k = 2–7, approaching π, as a real zero x₀
  requires (then $`\tau_k \to -1/(k\,x_0^k)`$; a complex x₀ would turn them with k). Padé approximants [1/5] to [5/1] of
  $`(\ln S_1)'`$ put the zero at A₀ = 2.728–2.756 with Im A₀ = −0.013 to −0.027 (residues 1.05–1.22, ideally 1), and the
  ratio estimates from τ₅/τ₆ and τ₆/τ₇ give 2.744 − 0.026i and 2.748 − 0.013i. The D = ∞ amplitude measured from the
  solutions is 2.70–2.72, so the zero lies within about 1% of it.
- *Across ω: where the zero is exactly real.* Two families of estimates approach from opposite sides (σ₁–σ₁₅ at ω/ω∞ =
  0.99, 1.00, 1.01, K = 31, J = 1000, `solver/inner_amp/scan31J1000/`; σ₁–σ₁₄ at the same ω, K = 29,
  `solver/inner_amp/scan29J1000/`; σ₁–σ₁₂ at the same ω, K = 25, `solver/inner_amp/scan25phys/`; σ₁–σ₁₁ at the same ω,
  K = 23, `solver/inner_amp/scan23phys/`; σ₁–σ₁₀ at the same ω, K = 21, `solver/inner_amp/scan21phys/`; σ₁–σ₉ at the
  same ω, K = 19, `solver/inner_amp/scan19phys/`; σ₁–σ₈ at five ω, 0.98–1.02, `solver/inner_amp/scan17phys/`; σ₁–σ₇ at
  seven ω, 0.97–1.03, `solver/inner_amp/scan15phys/`; earlier coarser scans agree to 10⁻⁴):

| Order k | arg τₖ = π crossing (from above) | ratio τₖ₋₁/τₖ real (from below) | effective exponent c at ω∞ |
|---|---|---|---|
| 5 | 1.0083 | 0.9821 | |
| 6 | 1.0040 | 0.9803 | 1.148 − 0.159i |
| 7 | 1.0021 | 0.9913 | 1.177 − 0.095i |
| 8 | 1.0011 | 0.9946 | 1.077 − 0.059i |
| 9 | 1.0006 | 0.9961 | 1.052 − 0.044i |
| 10 | 1.0003 | 0.9978 | 1.021 − 0.026i |
| 11 | 1.00020 | 0.99919 | 1.017 − 0.012i |
| 12 | 1.00011 | 0.99915 | 1.013 − 0.012i |
| 13 | 1.00005 | 0.99928 | 1.004 − 0.010i |
| 14 | 1.00003 | 0.99977 | 1.000 − 0.004i |
| 15 | 1.00002 | 0.99992 | 1.002 − 0.002i |

  The arg = π criterion assumes x₀ is a simple zero, $`\tau_k \to -1/(k\,x_0^k)`$; the coefficients behave as
  $`-c/(k\,x_0^k)`$ with an effective exponent c (last column, from two consecutive orders) that falls toward 1 as
  orders are added (1.177, 1.077, 1.052, 1.021, 1.017, 1.013, 1.004, 1.000, 1.002), so x₀ is a simple zero and the
  departure of c from 1 is contamination by singularities beyond it. That makes the crossings from above the
  asymptotically correct estimator. Their distance shrinks by a factor of about 0.4–0.7 per order (to 1.000019 at k =
  15, still falling), and Aitken's extrapolations of consecutive triples scatter around 1 (0.99956 to 1.00066). The
  ratio estimates, which let c float, come up from below, dip at k = 12 and rise again (0.9978, 0.99919, 0.99915,
  0.99928, 0.99977, 0.99992 at k = 10–15). Padé approximants of $`(\ln S_1)'`$ put Im A₀ = 0 at ω/ω∞ = 0.981–0.991 with
  seven coefficients, 0.987–0.998 with eight, 0.992–0.998 with nine, and with ten they straddle ω∞: 0.9949–1.0034, the
  mutually consistent [2/7], [6/3] and [4/5] at 0.9995, 1.0000 and 1.0007; with eleven, all nine approximants cross
  between 0.9975 and 1.0008, eight of them within 0.9992–1.0008 (mean 0.9999); with twelve, the five central
  approximants ([3/8] to [7/4]) agree at 0.99987–0.99991, and at ω∞ they are real to |Im A₀| ≈ 1.4×10⁻⁴, at A₀ =
  2.7195–2.7198.
- *Where that leaves it.* At twelve orders the two families give 0.99915–1.00011 (eleven: 0.9992–1.0002, ten:
  0.9978–1.0003, nine: 0.9961–1.0006, eight: 0.9946–1.0011), the twelve-coefficient Padé approximants 0.9999, and a
  third estimator the same: S₁ is numerically an entire function of A² of exponential type, and the series of
  G = e^{−κ̄A²}S₁ (same zeros, no cancellation) puts the real zero at 0.99988, A₀ = 2.7194
  ([proof/D_entire.md](proof/D_entire.md)). The truncation sequence alternates and converges: ω/ω∞ = 0.777,
  1.0156, 0.999228 and 1.000022 at M = 1, 3, 5 and 7, so that Δ is 29% above Δ∞ at M = 1, Δ = 1.619 (1.5% below) at
  M = 3 and Δ = 1.64516 (0.077% above) at M = 5. The limit is 0.999985 ± 2×10⁻⁵, the scatter of M = 7's repeated
  solves, given that the per-pair ratio stays near M = 7's ([proof/B_tail_M7.md](proof/B_tail_M7.md)).
- *How far to trust those estimates.* A planted-truth test ([notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md))
  ran the same estimators, through the same code, on synthetic functions of the same class: Laplace integrals over a
  Borel arc whose coefficients match the real σ₀…σ₁₂ to 10⁻⁵, with the zero planted at ω/ω∞ = 0.996–1.004. The pair
  above is not a bracket: it misses one family of shapes, and its width comes from the ratio estimate, which is
  1.3–5.4×10⁻³ low on every plant. Padé and G are biased in opposite directions by up to 8×10⁻⁴, so their agreement here
  is not evidence of accuracy. The arg crossing is the most reliable (errors −0.8 to +1.9×10⁻⁴). At twelve orders,
  calibrated on the plants, it put the zero at 0.99992–1.00019, provided S₁ has no zeros besides x₀ within |x| ≈ 9;
  twelve coefficients could not exclude those, and functions with exactly the real σ₀…σ₁₂ have their zero anywhere in
  0.996–1.002, the far cases hiding a ring of zeros. The estimates also need every σₖ to about 10⁻¹⁰.
- *Orders fifteen to twenty-two.* At each new order:
  - the new coefficient σ_K converges at 960 or 1280 bits (a 1280-bit run agrees with the 960-bit one to 3×10⁻²⁶ or
    better);
  - the arg crossing keeps falling toward 1;
  - every ring of zeros built from the known coefficients mispredicts the next one and is rejected, while the ring-free
    Borel–Padé sums predict it to 10⁻⁹–10⁻⁷;
  - the estimator range (arc plants, the Borel–Padé family, the ring-free sums, calibrated on planted functions)
    narrows.

  The order-by-order record, with the ring tests, the calibrations and the detectors, is
  [notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md) §7–14. Its numbers:

  | orders | σ_K converged to (relative) | arg crossing | ring-free sums' zero | estimator range |
  |---|---|---|---|---|
  | 15 | 5×10⁻¹³ (960 bits, J = 1000) | 1.000019 | 0.999999 and 1.000002 | 0.999975–1.000018 (arg crossing alone) |
  | 16 | 9×10⁻¹³ | 1.000010 | 1.0000005–1.0000007 | 0.999980–1.000014 |
  | 17 | 1.5×10⁻¹² | 1.0000046 | 0.9999999–1.0000004 | 0.999990–1.000009 |
  | 18 | 2.3×10⁻¹² | 1.0000024 | 0.99999997–1.0000002 | 0.999992–1.000004 |
  | 19 | 4.5–5.6×10⁻¹³ (1280 bits, J = 1250) | 1.0000015 | 0.99999998–1.00000009 | 0.999996–1.000004 |
  | 20 | 6.5–8.1×10⁻¹³ | 1.0000009 | 0.999999997–1.000000028 | 0.999997–1.000002 |
  | 21 | 1.0–1.3×10⁻¹² | 1.0000004 | 0.999999998–1.000000009 | 0.999998–1.000002 |
  | 22 | 1.4–1.7×10⁻¹² | 1.0000002 | 1.0000000019–1.0000000046 | 0.9999988–1.0000004 |

  The twenty-first order in detail. σ₂₁ converges at 1280 bits with J = 1250 (1.0–1.3×10⁻¹² relative at the three ω,
  with the J = 1500 run 1.6×10⁻³¹ away; the two off-centre nodes were computed on a second machine and reproduce the
  first's K = 41 digits at every common order). The arg crossing falls to 1.0000004,
  the factored series stays at 1.0000001 and the central Padé approximants [4/16]–[16/4] lie within 5×10⁻⁷ of 1
  ([3/17] is 1.3×10⁻⁶ below). All ten rings built from σ₀…σ₂₀ are rejected by σ₂₁ by the value detectors, with or
  without the bracket detector (they mispredict σ₂₁ by 4×10⁻⁷–10⁻², the ring-free sums predicted it to 6×10⁻¹⁰–3×10⁻⁸).
  The ring-free sums of σ₀…σ₂₁ put the zero at 0.999999998–1.000000009. Calibrated on the planted functions,
  the arg crossing puts it at 0.999998–1.000002, and the twenty-one-order estimator range (arc plants, the Borel–Padé
  family, the ring-free sums) is 0.999998–1.000002 ([notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md) §13).

  The twenty-second order in detail. σ₂₂ converges at 1280 bits with J = 1250 (1.4–1.7×10⁻¹² relative at the three ω,
  with the J = 1500 run 9.0×10⁻³³ away; a replica on a second machine reproduced the central file in all 23
  coefficients). The arg crossing falls to 1.0000002, the factored series to 0.99999999, and the central Padé
  approximants [4/17]–[17/4] lie within 5×10⁻⁸ of 1 ([3/18] is 2.1×10⁻⁷ below). All nine rings built from σ₀…σ₂₁ are
  rejected by σ₂₂ by the value detectors, with or without the bracket detector (they mispredict σ₂₂ by 5×10⁻⁷–10⁻², the
  ring-free sums predicted it to 3.5×10⁻¹⁰–2.8×10⁻⁸). The ring-free sums of σ₀…σ₂₂ put the zero at
  1.0000000019–1.0000000046. Calibrated on the planted functions, the arg crossing puts it at 0.9999988–1.0000002, and
  the twenty-two-order estimator range is 0.9999988–1.0000004 ([notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md)
  §14).

  Taken together over the last nine orders, **ω*/ω∞ = 0.999975–1.00005, Δ∞ = 1.64387 ± 0.00006 (1.64381–1.64393) from
  the D = ∞ inner equations alone** (the last two orders alone give 0.9999984–1.0000016). This is an estimator range
  over nine orders, the planted functions and the ring-free completions, not a bound. It uses no input from the finite-D
  solutions, and their value, 1.6438937454, lies inside it.

  The range assumes no zeros of S₁ nearer than x₀. Every ring that put zeros there was rejected. The rings just beyond
  x₀ fitted to all the known coefficients put the zero inside the range, and survived one coefficient at a time
  through σ₁₆. They were then rejected by
  σ₁₇, and each rebuilt set by the next coefficient: rebuilt from σ₀…σ₁₇ by σ₁₈, from σ₀…σ₁₈ by σ₁₉, from σ₀…σ₁₉ by σ₂₀
  (one of them by the bracket detector alone), from σ₀…σ₂₀ by σ₂₁, and from σ₀…σ₂₁ by σ₂₂.

  The rule itself is still a conjecture (hypotheses H1–H2, gaps (a)–(c)). Tightening the number needs more orders,
  approximants that model the competing singularity explicitly (differential or algebraic approximants), or M = 7, which
  evaluates the multiplier at real amplitude with no series to resum (done: 1.000022).
- *Shape.* The shape predictions at A = 2.72 are F₃/F₁ = 0.0551, F₅/F₁ = 0.00314 (data: above), and the D = ∞
  relation evaluated at each D's own amplitude and ω tracks the measured F₃/F₁ at D = 20–60 to within 0.004–0.006
  (0.126, 0.099, 0.087, 0.080, 0.075 against 0.130, 0.105, 0.093, 0.085, 0.080; `solver/inner_amp/harm_pred.py`,
  heuristic).

</details>

![The selection rule evaluated from the D = infinity inner problem alone, animated: the order-by-order bracket on omega closing in, the truncation sequence and the effective exponent](solver/selection.svg)

**The selection rule from the inner problem alone** (`solver/plot_selection.py`). The figure is animated: the orders
one at a time, then the truncation sequence, then the effective exponent, and then all of it together.

- **Top:** where the harmonic-1 multiplier has a real zero, order by order in the amplitude expansion. The simple-zero
  estimates (arg τ_k = π) come down from above, the floating-exponent estimates come up from below, and the shaded
  bracket between them narrows onto the line at 1, which is ω∞ from the finite-D solutions. The Padé approximants
  (ranges) and the factored series land inside it through k = 13. At k = 14 and 15 the Padé ranges reach just above its
  top edge, and at k = 15 the factored series lies inside it.
- **Bottom left:** keeping M harmonics, the error alternates in sign and shrinks fifteen- to twentyfold per pair. M = 7
  lands inside the range predicted from M ≤ 5 (dashed).
- **Bottom right:** the effective exponent of the zero tends to 1, a simple zero, which is why the estimates from above
  are the asymptotically correct ones.

The estimates as a log distance from the finite-D answer (solver/selection_zoom.svg) are in
[notes/PLANTED_SELECTION.md](notes/PLANTED_SELECTION.md), its last section.

![The echo's harmonic spectrum: amplitude of each odd harmonic for D = 4 to 60 with the D = infinity prediction, and the decay rate per harmonic against 1/(D-2)](solver/spectrum.svg)

**The prediction against the spectrum** (`solver/plot_spectrum.py`).

- **Left:** the amplitude |F_ν| of each odd harmonic (log scale) for D = 4 to 60, darker for larger D, with the D = ∞
  prediction dashed (F₃ and F₅ computed; beyond that the leading-order ratio |q|A² ≈ 0.063, conjectured).
- **Right:** the decay rate per harmonic, ½ ln|F_ν/F_ν₊₂|, against 1/(D−2), with extrapolations from D ≥ 20. The rate
  grows from about 0.4 at D = 4 to about 1.0 at D = 60 and levels off. For ν = 1 it extrapolates to 1.45, on the
  predicted 1.38–1.45. For ν = 5 and 9 it extrapolates to 1.34–1.37 and 1.29–1.31, still rising with the fit degree, so
  approaching the predicted band but not converged. From D = 35 the double-double runs pin harmonics above 13 to zero,
  so the D = 40 and 60 lines stop at ν = 13.

## Proposition 5: the unstable mode at infinite D is exact

Proposition 1 holds for perturbations too. So the growth rate λ = 1/γ, like ω, is selected beyond all orders, by the
same kind of fast-mode multiplier. The 1/n expansion of growing perturbations $`e^{\lambda\tau}`$ of the formal solution
gives no condition on λ, since Proposition 1's parity induction goes through with every τ-derivative of a perturbation
replaced by $`\lambda + \omega\partial_\theta`$ (`solver/inner_pert/expand_pert.py`, sympy, through order 2).

In the inner problem, though, three growth rates are exact, from symmetries:

- λ = 0, a shift of θ (`solver/inner_pert/pert_check.py`, to 6×10⁻³⁰);
- λ = 1, a shift of the time of the singularity, $`\delta Z = (\xi\partial_\xi + \omega\partial_\theta)Z`$
  (`solver/inner_pert/pert_check2.py`, with gravity, to 10⁻¹⁷⁷). It is the D = ∞ limit of the solver's gauge mode
  $`1 - \langle G(1)\rangle`$;
- λ = 2, the one the data show (λ∞ = 2 to about 10⁻²³ from the large-D γ, [GAMMA.md](GAMMA.md) 1.2;
  [The formula](README.md#the-formula)), which this proposition derives.

Write the inner problem in physical inner variables, ρ = r/√n and the time t, so that ξ = ρ/(−t),
$`L = \rho\,\partial_t`$ at fixed ρ and $`\xi\partial_\xi = \rho\partial_\rho`$ at fixed t, and put

```math
s = \frac{\rho^2}{2} = \frac{r^2}{2n}, \qquad y = \sqrt{s}\,Y, \qquad \sigma = \sqrt2\,s\,S .
```

**Proposition 5.**[^6] (i) In these variables the inner equations are

```math
Y_t = c\,S, \qquad S_t = c\,\Big(Y_s + \frac{Y^3}{4}\Big), \qquad c_s = \frac{c\,Y^2}{4},
```

a nonlinear heat equation in which s = r²/(2n) plays the role of time and t that of space. This is Rozali and Way's
leading-order flat-space system[^6] (their Sec. 2.2) in other variables (proof below). They contain no explicit s
or t, so they are invariant under s-translation, t-translation, the scaling (t, s, Y, S) → (at, a²s, Y/a, S/a²) and the
reparametrizations t → T(t), c → T′c.

(ii) Let (y, σ, c)(ξ, θ) be a discretely self-similar inner solution with frequency ω, regular at ξ = 0, with
y = 2Fξ + O(ξ³) and c = 1 + F²ξ² + O(ξ⁴). Let P(θ) be the periodic solution of P + ωP′ = −2F², and
$`X = \xi\partial_\xi + \omega\partial_\theta`$. Then

```math
\delta y = e^{2\tau}\Big(\frac{\xi y_\xi - y}{\xi^2} + P\,Xy\Big), \qquad
\delta\sigma = e^{2\tau}\Big(\frac{\xi \sigma_\xi - 2\sigma}{\xi^2} + P\,X\sigma\Big), \qquad
\delta c = e^{2\tau}\Big(\frac{c_\xi}{\xi} + (P + \omega P')\,c + P\,Xc\Big)
```

solves the inner equations linearized about it: an exact perturbation with growth rate λ = 2. It is regular at ξ = 0
(δy odd and δc even in ξ), it keeps c = 1 at the centre (δc = 0 at ξ = 0), and its leading profile is
δy = 2f ξ e^{2τ} + O(ξ³) with

```math
f = (2 + \omega\partial_\theta)(F + \omega F') - 2F^3 + P\,(F + \omega F') .
```

(iii) Wherever the fast-type Stokes multipliers of the background are defined (Borel summability, gap (a) below), the
multipliers of this perturbation are obtained from the background's by a linear map, and vanish when they vanish. So if
the D = ∞ critical solution is selected by Conjecture 1, λ = 2 is one of its exact growth rates.

<details>
<summary>Proof of Proposition 5</summary>

*Proof.* (i) Substitute. With ρ∂_ρ = 2s∂_s, the explicit factors of ρ cancel; `solver/inner_pert/heat_form.py` does it
in sympy, with residual 0. No coefficient depends on s or t, which gives the translations. Under the scaling every
term of each equation picks up the same power of a. Under t → T(t), Y and S are scalars and ∂_t picks up T′, which
c → T′c absorbs.

*The same system as Rozali and Way's.* Their metric is −(1−δ)A dt² + dr²/A + r² dΩ², with τ = √D t, A = 1 − A₀/D and δ =
δ₀ at leading order. Their leading-order equations ∂_r δ₀ = −2r(∂_τφ₀)² and ∂_r φ₀ = r(1−δ₀)^{−1/2} ∂_τ[(1−δ₀)^{−1/2}
∂_τφ₀] are posed in r = O(1) at times of order 1/√D, which is the inner region. With their (r, τ) identified with our
(ρ, t) and their 1 − δ₀ with our c², they read φ_s = c⁻¹∂_t(c⁻¹φ_t) and c_s = φ_t²/c in s = ρ²/2. Then Y = 2φ_t/c and S
= Y_t/c satisfy the three equations above identically (`solver/inner_pert/rw_map.py`, sympy). The cubic term's
coefficient 1/4 is not adjusted: it comes out of the map.

(ii) A generator of weight k under the scaling, acting on a self-similar solution, gives a perturbation
$`\propto e^{k\tau}`$. With τ = −ln(−t), ∂_t at fixed ρ is $`e^{\tau}(\partial_\tau + \xi\partial_\xi)`$, which is
$`e^\tau X`$ on a DSS background, and ∂_s = ρ⁻¹∂_ρ = $`e^{2\tau}\xi^{-2}\,\xi\partial_\xi`$ at fixed t. So
s-translation, $`\delta Y = Y_s`$, $`\delta S = S_s`$, $`\delta c = c_s`$, gives the first terms: for instance
$`\sqrt{s}\,\partial_s(y/\sqrt{s}) = \rho^{-2}(\rho y_\rho - y)`$. At ξ = 0 it changes c by $`\lim c_\xi/\xi = 2F^2`$
per unit $`e^{2\tau}`$, which the normalization c(t, 0) = 1 forbids. The infinitesimal reparametrization t → t − η(t)
with $`\eta = e^{\tau}P(\theta)`$ moves the scalars by $`\eta\,\partial_t = e^{2\tau}P X`$ and c by that plus
$`\eta' c = e^{2\tau}(P + \omega P')\,c`$. At ξ = 0, where Xc = 0, the two changes of c cancel exactly when P + ωP′ =
−2F². Harmonic by harmonic this reads $`(1 + i\nu\omega)P_\nu = -2(F^2)_\nu`$, and 1 + iνω ≠ 0, so P exists, is unique
and is as smooth as F². A symmetry maps solutions to solutions, so its generator solves the linearized equations.
Regularity: with $`y = \sum_j d_j\xi^{2j+1}`$ and $`c = \sum_m g_m\xi^{2m}`$, the s-translation part is
$`\sum_{k\ge0} 2(k+1)\,d_{k+1}\,\xi^{2k+1}`$ for y and $`\sum_{m\ge0} 2(m+1)\,g_{m+1}\,\xi^{2m}`$ for c, and X preserves
parity in ξ. The leading coefficient is 2d₁ + 2P(F + ω F'), with d₁ = ω²F'' + 3ω F' + 2F - 2F³
([The inner problem at large x](#the-inner-problem-at-large-x)).

(iii) Write the perturbation as δZ = 𝒟Z, where 𝒟 is a first-order differential operator in (ξ, θ) whose coefficients
(ξ⁻², ξ⁻¹, P(θ), P′(θ), constants, times $`e^{2\tau}`$) are analytic away from ξ = 0. The formal solution regular at
ξ = 0 with a given leading profile and δc(0) = 0 is unique (the same recursion as for the background), so the formal
series of δZ is 𝒟 applied to the background's. Lateral Borel–Laplace sums commute with differentiation and with
multiplication by convergent series, so the jump of δZ across the Stokes line is 𝒟 applied to the background's jump,
which is zero when the background's multipliers vanish. $`\square`$

**Check** (`solver/inner_pert/pert_check3.py 45 11`). The perturbation recursion of `solver/inner_pert/pert.py` includes
gravity, imposes δc(0) = 0 and builds in nothing about symmetries. Run at λ = 2 from the profile f above, it reproduces
the predicted coefficients in every harmonic that the Galerkin truncation resolves, for F = 2.72 sin θ + 0.15 sin 3θ,
through j = 11 at 45 harmonics. The worst relative deviation is 2.1×10⁻¹⁷⁸ (1.3×10⁻¹⁸⁰ at j = 1). With λ = 1.9 or 2.1
the same f misses by 7.5% already at the third order.

</details>

*Consequences.* The mode is physical, not gauge. The time reparametrization is pure gauge, and t-translation (λ = 1)
shifts the accumulation time. But s-translation shifts r², and r is the areal radius. A supercritical evolution
therefore forms its horizon at $`r_{\rm BH}^2 \propto p - p^*`$, so $`r_{\rm BH} \propto (p - p^*)^{1/2}`$ and γ = 1/2.
This is Rozali and Way's estimate (arXiv:1807.10283), which came from the divergence of their oscillating solutions.
Here it is the discretely self-similar counterpart, exact at D = ∞ under the conditions of the corollary below.

**Corollary.** Suppose Conjecture 1 holds, the D = ∞ critical solution has no unstable mode other than λ = 2 and the
gauge mode λ = 1, and λ(D) is continuous at 1/n = 0. Then γ∞ = 1/2.

At finite D the outer region and the 1/n corrections to the inner equations depend on r explicitly, so the symmetry is
broken and the mode survives as an ordinary unstable mode with λ = 2 + O(1/n). The data give λ = 2 + 3.0324/n
(γ = 1/2 − 0.758/n).

**The 1/n coefficients from the inner problem** ([notes/FIRST_ORDER.md](notes/FIRST_ORDER.md)). The inner equations
carry O(1/n) corrections, in integer powers only. In the heat form they are the only place where s = r²/(2n) appears
explicitly, so they are what breaks the r²-shift. Requiring the multiplier of the O(1/n) inner solution to vanish gives
the frequency's coefficient ω₁, since the outer region contributes only invertible factors at this order. First-order
perturbation theory, $`\lambda_1 = -S_{1/n}/\partial_\lambda S`$, gives λ₁. In the M-harmonic truncations, with exact
derivatives (ω = ω* + ω₁/n, Δ = Δ* + Δ₁/n, λ = λ* + λ₁/n):

| | M = 1 | M = 3 | M = 5 | fit to the solutions |
|---|---|---|---|---|
| ω₁ | −21.05 | −23.71 | −24.1485 | −24.123 |
| Δ₁ | 15.00 | 9.886 | 10.402 | 10.375 |
| λ₁ | 7.76 | 3.080 | 3.023 | 3.0324 |

The sequences converge like the truncation sequence of ω* itself, and every fitted value lies between the M = 3 and M =
5 values. At M = 5 the differences are 0.1% (ω₁) and 0.3% (Δ₁, λ₁). This is numerical evidence from truncated models,
conditional on Conjecture 1 carried one order further. M = 7 and an untruncated computation are not done.

![The first 1/D corrections from the D = infinity theory against the measured values, keeping M harmonics](solver/first_order.svg)

**One order further** (`solver/plot_first_order.py`). The graph shows how far each quantity computed from the D = ∞
equations misses the value measured on the solutions, as harmonics are added. The quantities are the echo frequency
itself (to M = 7) and its first 1/D corrections ω₁, Δ₁ and λ₁ (to M = 5). All four fall 10–20 times per pair of
harmonics.

Still open:
- that λ = 2 is the only physical unstable mode at D = ∞;
- the 1/n coefficients without truncation, and a proof of the O(1/n) matching.

The one-harmonic model's root, λ = 1.769, is not a counterexample, for two reasons. Its background is not the D = ∞
solution, and Galerkin truncation does not commute with the gauge step, which multiplies by P(θ). More in
[GAMMA.md](GAMMA.md).

## Other matter at large D

Does the mechanism behind γ∞ = 1/2 carry over to other matter? A literature survey
([matter/LITERATURE.md](matter/LITERATURE.md)) found none, and we know of no large-D study of critical collapse for any
matter other than the real scalar. A symbolic analysis ([matter/STRUCTURE.md](matter/STRUCTURE.md), scripts
`solver/matter/struct_*.py`) works out the large-D structure of several models. The deciding term is a centrifugal or
potential term V/r² in the field equation. In the inner variable s = r²/(2n) it becomes V/(2ns), so a V of order n
leaves an order-one 1/s term that breaks the s-translation of Proposition 5.

| model | D = ∞ inner problem | s-translation | prediction for γ∞ |
|---|---|---|---|
| real scalar | autonomous heat system | yes | 1/2 (Proposition 5; data: 1/2 to 3×10⁻²⁴) |
| complex scalar, axion–dilaton | the same heat system | yes | 1/2; computed for the axion–dilaton to D = 80: 1/2 to about 3×10⁻⁶ |
| scalar multiplet with angular momentum ℓ ≥ 1 | heat equation plus ℓφ/(2s) | broken | not fixed by any symmetry; generically ≠ 1/2 (ℓ = 1 computed to D ≈ 23: not decided) |
| Yang–Mills (type II) | the ℓ = 1 multiplet's | broken | the ℓ = 1 value |
| wave maps (σ-model), coupling η | a sin 2u/(4s) term, η-dependent | broken | η-dependent; the ℓ = 1 value as η → ∞ (its CSS branch ends at D ≈ 8.5; the DSS branch, computed to D ≈ 10.5–11: not yet decided) |

The model equations, the D = ∞ inner problems and the symmetry search are derived and checked symbolically. The
predictions for γ∞ are conjectures, tested numerically as follows.

![The critical exponent gamma against 1/D for the scalar, the axion-dilaton, the l = 1 multiplet and the sigma model's echoing and self-similar branches](solver/matter.svg)

**γ across matter models** (`solver/plot_matter.py`). The scalar and the axion–dilaton, whose large-D equations have the
r²-shift symmetry, rise toward 1/2 at the left edge. The ℓ = 1 multiplet and the σ-model's echoing branch, where the
symmetry is broken, stay well below it as far as they have been computed (D ≤ 9 and ≤ 11), and the σ-model's γ sits
under ℓ = 1's, more so at the smaller coupling. The σ-model's self-similar branch rises past 1/2 and ends at a fold at
D = 8.544. Hollow marks (σ-model, D ≥ 10) are preliminary.

**The free complex scalar.** Its critical solution is the real DSS, not the CSS. The real DSS is critical at every
D checked, 4 to 67: its imaginary sector, a free test field on the DSS metric, has no growing mode, as Gundlach found
at D = 4[^3]. Hirschmann and Eardley's CSS keeps a second, oscillatory pair of unstable modes[^24] at every D checked
up to 80, and at D = ∞, where it is λ = 0.537 ± 7.932i. In their κ-model the CSS can be critical only above a coupling
κ_c(D) where that pair turns stable[^26]: κ_c = 0.0757 at D = 4, 0.110 at D = 40 and 0.114 at D = ∞
([matter/COMPLEX_CRITICAL.md](matter/COMPLEX_CRITICAL.md), [matter/CSS_STABILITY.md](matter/CSS_STABILITY.md),
[`matter/css_critical.csv`](matter/css_critical.csv)).

<details>
<summary>The four models in detail (the model notes in matter/ hold the full record)</summary>

**Axion–dilaton and complex scalar** ([matter/CSS.md](matter/CSS.md)). The critical solution rotates in phase and is
continuously self-similar (CSS), so it solves ordinary differential equations.

- The D = 4 values are reproduced: ω = 1.176952724 and γ = 0.2641066 for the axion–dilaton (Hamadé, Horne and Stewart),
  and ω = 1.9154447 and the oscillatory pair 0.2586698 ± 3.5022488i for the free complex scalar's CSS (Hirschmann and
  Eardley). Its γ = 0.3871055 is 5.5×10⁻⁶ below their 0.387111 ± 0.000003, 1.8 times their stated error.
- Followed to D = 80, the axion–dilaton's γ rises from 0.264 to 0.490. Free fits put λ∞ − 2 at 10⁻⁵ and falling about
  threefold per added power of 1/n, and fits with λ∞ = 2 imposed fit better at every order. They give γ = 1/2 − 0.900/n
  + …, against 1/2 − 0.758/n for the real scalar.
- As predicted, the solution has the real scalar's large-D structure, with weak gravity inside the light cone and an
  n-free inner region at x ~ √n. The inner equations, with the target curvature included, have no explicit s, so the
  r²-shift gives λ = 2.
- A winding-number count finds a single unstable mode besides the gauge mode at D = 4, 10, 20 and 40.
- The selection rule agrees with a second, truncation-free test. The D = ∞ Stokes zero gives ω∞ = 3.1998939 for the
  axion–dilaton and 3.9789695 for the free complex scalar, and the finite-D frequencies extrapolate to 3.1994 and 3.9784
  (agreement 1.6×10⁻⁴ and 1.3×10⁻⁴, relative).
- Clark and Pimentel's large-D CSS solution, whose radius exponents go to 0, is a different solution, a real scalar with
  no regular centre and no analytic light cone. So the γ∞ = 1/2 mechanism needs a regular centre, an analytic light cone
  and the inner scaling, as well as no 1/r² term.

**Scalar multiplet with ℓ = 1** ([matter/ELL.md](matter/ELL.md)). The repository's DSS solver, adapted to the
ℓ-multiplet and checked against the main solver at ℓ = 0 (Δ to 9×10⁻¹⁴), reproduces the published D = 4 values: Δ =
0.4598611 and γ = 0.118904, against 0.460 ± 0.002 and 0.119 ± 0.001 (Olabarrieta, Ventrella, Choptuik and Unruh 2007).
Followed up in D:

| D | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| Δ | 0.4598611 | 0.7833439 | 0.9115281 | 0.9639878 | 0.9837905 | 0.988205 |
| γ | 0.118904 | 0.215509 | 0.265565 | 0.295733 | 0.316203 | 0.331286 |

Beyond D = 9 the period is selected ever more weakly (|dΔ/dF| ≈ 4×10⁵, a level the ℓ = 0 solution does not
reach even at D = 21), and continuation needs steps of 0.05 in D, so the first run stopped there.

Six points do not decide γ∞. Free fits put λ∞ anywhere from 0.55 to 3.95, and fixing λ∞ = 2 fits as well. Compared with
ℓ = 0 at the same D, λ₁ − λ₀ falls roughly like 5.6/n up to D = 9, and windowed fits of its limit gave a heuristic
bracket for λ₁∞ − 2 of 0.09–0.31 (γ ≈ 0.43–0.48). The roots past D = 9 withdraw it
([matter/ELL.md](matter/ELL.md) §7, #1025). λ₁ falls at every D from 10.5 to 23.06, through 2 between D 17 and 17.5
and to 0 near D 23. The branch is not in an asymptotic regime by D 23, so γ∞ for ℓ = 1 is open.

Δ peaks near 0.988 at D ≈ 9, has a minimum near D 12.8, and then rises at every stored D, to 1.1762 at D 23.0625
([matter/ell1_best.csv](matter/ell1_best.csv)), so its limit is not determined either. Following the branch past D 23
would start with an ℓ = 1 background in the double-double solver. At
ℓ = 2, an evolution gives Δ = 0.1193 at D = 4 (published 0.119 ± 0.003), but the periodic solve did not converge.

**σ-model, self-similar (CSS) branch** ([matter/SIGMA.md](matter/SIGMA.md)). The D-dimensional equations are checked
against Bizoń and Wasserman's at D = 4, and the D = 4 values are reproduced: λ ≈ 5.14, γ ≈ 0.18, and the horizon
thresholds. Continued in D at fixed coupling η = 0.14, γ rises from 0.188 at D = 4 to 0.5135 at a fold at D = 8.544,
where the branch ends. In flat space it collapses onto a singular cone (u ≡ π/2) as D → 8, with λ → 2. So this branch
never reaches large D and cannot test γ∞. Its γ ends near 1/2 for a different reason. The test of the prediction needs
the σ-model's DSS branch.

A by-product supports the selection rule in a second model. At η = 0.14 the zero of the D = ∞ Stokes multiplier for the
CSS ground state, A₀ = 1.9225686, matches the finite-D ground state extrapolated to D = ∞, 1.9226 ± 0.0003 (a spread
over the fit's degree).

**σ-model, echoing (DSS) branch** ([matter/SIGMA_DSS.md](matter/SIGMA_DSS.md)). Continued in 1/η from the ℓ = 1
solution (the σ-model's limit as η → ∞), the branch reproduces Husa et al.'s D = 4 values: Δ to 0.6% or better for
η ≥ 0.225 and γ to about 10⁻³, with the DSS–CSS transition at η_c = 0.170 (Lechner et al.: about 0.17), and one
physical unstable mode at D = 6. Continued in D at η = 1 and η = 0.3 (15 Fourier modes; 23 change λ by at most 10⁻⁴),
it shows no fold to D = 10.5 and 11. From D = 4 to 9 its γ lies below the ℓ = 1 value by a nearly D-independent offset,
about −0.003 at η = 1 and −0.015 to −0.017 at η = 0.3, growing as η falls, the direction the prediction expects.
At D = 4 the echoing period Δ(η) is not monotonic: it has a minimum at η = 6.98019, with Δ = 0.45980936174, from a
second solver on the multishoot engine ([matter/SIGMA_DSS.md](matter/SIGMA_DSS.md) §11). It agrees with the Fourier
solver to that solver's truncation (1.2–2.1×10⁻⁹ at k_c = 39), and its own resolution error at M = 48 is about
10⁻¹¹ (the change to M = 64).

γ∞ is not established. Fits of λ(D) on 5 ≤ D ≤ 9 give γ∞ from 0.37 to 0.57 (a spread over fit choices), fit about as
well with λ∞ = 2 imposed, and get worse when D = 10 is added. The points above D ≈ 10 are preliminary, because of a
near-null band in the Jacobian and an unexplained drift of the gauge mode's root.

</details>


[^3]: C. Gundlach, PRD 55, 695 (1997), [gr-qc/9604019](https://arxiv.org/abs/gr-qc/9604019); J. M. Martín-García and
    C. Gundlach, PRD 68, 024011 (2003), [gr-qc/0304070](https://arxiv.org/abs/gr-qc/0304070).
[^6]: M. Rozali and B. Way, JHEP 11 (2018) 106, [arXiv:1807.10283](https://arxiv.org/abs/1807.10283).
[^8]: C. Ecker, F. Ecker and D. Grumiller, PRL 136, 191401 (2026), [arXiv:2601.14358](https://arxiv.org/abs/2601.14358).
[^12]: R. Donninger, J. Evol. Equ. 9, 511 (2009), [arXiv:0809.5177](https://arxiv.org/abs/0809.5177).
[^13]: NIST Digital Library of Mathematical Functions, §15.8 (Gauss's connection formulas),
    [dlmf.nist.gov/15.8](https://dlmf.nist.gov/15.8).
[^14]: R. B. Dingle, *Asymptotic Expansions: Their Derivation and Interpretation*, Academic Press (1973); S. J. Chapman,
    J. R. King and K. L. Adams, Proc. R. Soc. Lond. A 454, 2733 (1998).
[^24]: E. W. Hirschmann and D. M. Eardley, PRD 52, 5850 (1995), [gr-qc/9506078](https://arxiv.org/abs/gr-qc/9506078).
[^26]: E. W. Hirschmann and D. M. Eardley, PRD 56, 4696 (1997), [gr-qc/9511052](https://arxiv.org/abs/gr-qc/9511052).
