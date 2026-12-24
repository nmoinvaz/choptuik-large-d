# A second, blind implementation of the echoing solution as a convergent series at the centre (#361)

Status: this is a numerical check, not a proof. It does not use the branch `wip/i361-convergent`. Section 1 was
committed before any numerics. Sections 2 onward are added as the runs finish.

## 1. The equations, exact in n, in the variable ξ = x/√n

### 1.1 Substitution

Start from the four equations of [LARGE_D.md](../LARGE_D.md#how-the-solution-scales-with-d) (Notation), with
$`G = (n-1)\,c\,(b-1)`$:

```math
x c_x = G, \qquad
x b_x = b\,(p^2+m^2) - (n-1)\,b\,(b-1), \qquad
x(x-c)\,p_x = -\omega x\,p_\theta + (G - c)\,p + \tfrac{n}{2}\,c\,(p+m), \qquad
x(x+c)\,m_x = -\omega x\,m_\theta - (G - c)\,m - \tfrac{n}{2}\,c\,(p+m).
```

Put ε = 1/n, x = ξ/√ε, and new fields

```math
y = p - m, \qquad \sigma = \sqrt n\,(p+m), \qquad \eta = n\,(b-1), \qquad L = \xi^2\partial_\xi + \omega\,\xi\,\partial_\theta .
```

Then $`p = \tfrac12(y + \sqrt\varepsilon\,\sigma)`$, $`m = \tfrac12(\sqrt\varepsilon\,\sigma - y)`$, $`b = 1+\varepsilon\eta`$ and
$`x\partial_x = \xi\partial_\xi`$. The sum $`R_p + R_m`$ and the difference $`R_p - R_m`$ of the two null equations, the
c equation and the b equation become, with no approximation:

```math
\begin{aligned}
L\,y &= c\,\sigma + \varepsilon\,\big[\,c\,\xi\,\sigma_\xi + (G - c)\,\sigma\,\big], \\
L\,\sigma &= c\,\xi\,y_\xi + (G - c)\,y, \\
\xi\,c_\xi &= G = (1-\varepsilon)\,c\,\eta, \\
\varepsilon\,\xi\,\eta_\xi &= (1+\varepsilon\eta)\Big[\tfrac12\,(y^2 + \varepsilon\sigma^2) - (1-\varepsilon)\,\eta\Big].
\end{aligned}
```

`solver/inner_conv/series_second_sympy.py` substitutes the definitions into the original residuals with free
functions y, σ, c, η of (ξ, θ) and checks, as polynomial identities after `expand` and no `simplify`:

| identity | result |
|---|---|
| $`R_c - R_c'`$ | 0 |
| $`R_b - R_b'`$ | 0 |
| $`R_p + R_m - R_\sigma`$ | 0 |
| $`R_p - R_m - \sqrt n\,R_y`$ | 0 |

`--mutate` replaces G by cη (drops the 1−ε) in the σ and y equations and must exit 1; it does.

### 1.2 The limit n → ∞

At ε = 0 the system is the leading-order system of LARGE_D.md ("The inner problem at large x"):
$`Ly = c\sigma`$, $`L\sigma = c\xi y_\xi + c(\tfrac12y^2 - 1)y`$, $`\xi c_\xi = \tfrac12 c y^2`$, $`\eta = \tfrac12 y^2`$.
No parameter is left. It is a closed system for (y, σ, c) at one ω, and y and σ are odd harmonics of θ, c is even.

### 1.3 Gauges, and why the period does not depend on them

* **Phase.** The equations contain θ only through ∂θ, so θ → θ + θ₀ maps solutions to solutions with the same ω. The
  gauge is: the first harmonic of F is A sin θ (no cos θ term), A > 0. The remaining freedom is θ → θ + π, which
  flips the sign of all odd harmonics and is removed by A > 0. The period Δ = 2π/ω is the same for every θ₀.
* **Scale.** If (y, σ, c, η)(ξ, θ) solves the system, so does (y, σ, c/λ, η)(λξ′, θ) in the variable ξ′, for any λ > 0, at
  the same ω and ε. (Written in x: x → λx, c → λc. The sympy check applies it to test functions.) For ε = 0 the
  gauge is c(ξ = 0) = 1: the series starts from c₀ = 1. A different c₀ is the same solution in another ξ-unit.
  For finite n the gauge is the one of LARGE_D.md, c(x = 1, θ) = 1, so the light cone is at ξ₁ = √ε for every θ and
  c(0, θ) is an unknown even function of θ. The period is the same in both gauges because ω does not change under the
  scale map.

Nothing else is fixed. In particular there is no gauge on b or on the time variable: τ = −ln(−t) and θ = ωτ are the
ones of LARGE_D.md.

### 1.4 The series at the centre

y is odd in ξ, σ, c and η are even (the centre series has m(x) = p(−x), so y is the odd part of p and σ/√n the even
part). Write, with every coefficient a function of θ,

```math
y = \sum_{j\ge0} a_j\,\xi^{2j+1}, \quad
\sigma = \sum_{j\ge0} s_j\,\xi^{2j+2}, \quad
c = \sum_{j\ge0} g_j\,\xi^{2j}, \quad
\eta = \sum_{m\ge1} h_m\,\xi^{2m}, \qquad G = \xi c_\xi = \sum_{j\ge1} 2j\,g_j\,\xi^{2j} .
```

Collecting powers (a prime is ∂θ; $`P`$ is the projection onto the harmonics kept, defined in 1.5):

```math
\begin{aligned}
(2j+1)\,a_j + \omega a_j' &= \big(1 + \varepsilon(2j+1)\big)\sum_{i=0}^{j} P(g_i\,s_{j-i}), && j \ge 0, \\
(2j+2)\,s_j + \omega s_j' &= (2j+2)\sum_{i=0}^{j+1} P(g_i\,a_{j+1-i}), && j \ge 0, \\
2m\,g_m &= (1-\varepsilon)\sum_{i=0}^{m-1} P(g_i\,h_{m-i}), && m \ge 1, \\
\big(1-\varepsilon + 2m\varepsilon\big)\,h_m &= Q_m + \varepsilon P(\eta Q)_m - \varepsilon(1-\varepsilon)P(\eta^2)_m, && m\ge1, \\
Q_m &= \tfrac12\sum_{i+k=m-1} P(a_ia_k) + \tfrac\varepsilon2\sum_{i+k=m-2} P(s_is_k) .
\end{aligned}
```

The factors $`1+\varepsilon(2j+1)`$ and $`2j+2`$ come from $`(2(j-i)+2) + (2i-1) = 2j+1`$ and
$`(2(j+1-i)+1) + (2i-1) = 2j+2`$ (the coefficient of $`\xi\sigma_\xi`$ or $`\xi y_\xi`$ plus the coefficient of
G − c). `series_second_sympy.py` does not check these two lines symbolically; the numerical check is that the
residuals of the full ODE system vanish on the series (section 2).

At ε = 0: $`g_0 = 1`$, $`h_m = \tfrac12\sum_{i+k=m-1}P(a_ia_k)`$ and the system is a recursion that gives every
$`a_j, s_j`$ from $`a_0 = 2F`$ and ω. It has no solution unless F is special: the divergent growth $`a_{j+1} \sim j\,a_{j-1}`$ is
the factorial divergence of the general formal series.

### 1.5 The truncation (Galerkin) and the unknowns

The model whose zeros are stored (`solver/inner_stokes/inner_np.py`, `START` of `solver/proof/certify_M.py`) is the
Galerkin model with y, σ on the odd harmonics |μ| ≤ M and c, η on the even harmonics |ν| ≤ M+1, and **every product
projected onto the space of its result**. Because P is linear, $`\sum_i P(g_is_{j-i}) = P(\sum_i g_is_{j-i})`$, so the
series equations above are exactly the series of that model. This code evaluates products on a grid of
N = 4M+8 points (no aliasing: the sum of two degrees is at most 2M+2 and N > 3M+3) and projects by real sine and
cosine sums. Real basis: odd {cos μθ, sin μθ}, M+1 numbers; even {1, cos νθ, sin νθ}, M+2 numbers.

**Unknowns and equations at ε = 0.** Take all of $`a_0..a_J`$ and $`s_0..s_J`$ (each M+1 numbers) and ω as unknowns. The
phase gauge removes one. The equations are the first line for j = 0..J and the second for j = 0..J with
$`a_{J+1} := 0`$ (the tail condition). That is 2(J+1)(M+1) equations for 2(J+1)(M+1) − 1 + 1 unknowns. $`g_j, h_j`$ are
explicit functions of the $`a`$'s. No elimination of s is made, and no polynomial in ξ is integrated.

**Unknowns and equations at finite n.** The same, plus $`g_0(\theta)`$ (M+2 numbers, the value of c at the centre), and
M+2 conditions at the light cone ξ₁ = √ε: $`c(\xi_1,\theta) = 1`$, that is $`\sum_j g_j\,\xi_1^{2j} = 1`$ on the M+2
even numbers. The tail condition $`a_{J+1} = 0`$ stays: it is what selects the solution at every n.
Counts: unknowns 2(J+1)(M+1) − 1 + (M+2) + 1, equations 2(J+1)(M+1) + (M+2). They are equal.

*Correction made after the first run.* The first version of this page also imposed regularity of p at x = c = 1
(the right side of the p equation set to zero there) and had no tail condition at finite n. That is wrong in two ways.
Regularity at the light cone is not a condition on a convergent series: if the series converges at ξ₁ and c(ξ₁, θ) = 1,
the sum is analytic there and the p equation gives 0 = 0 · p_x, so the right side vanishes on its own. In the
equations of 1.4 the leading terms of that right side cancel identically (the first line at j = 0 reads
$`s_0 = a_0 + \omega a_0'`$), which made the condition's Jacobian of order ε² and the system singular to rounding. And
Proposition 1 of LARGE_D.md says every formal 1/n series is analytic at the light cone for any F and ω, so the light
cone alone cannot pick the period. What picks it is that the series at the centre converges, as at n = ∞.

### 1.6 Forecast (written before the first run)

Written 2026-12-24 05:25 UTC (`date -u`), before any run of `series_second.py`.

* At ε = 0 and M = 1 the Newton iteration from the stored zero (A = 2.5421480475, ω/ω∞ = 0.7769940136) should converge
  in a few steps for J = 8..20 and give the stored values to 1e-9 or better, if the claim holds. If the series
  diverges for the selected solution, the converged values will keep changing with J (no plateau) or Newton will not
  converge for J ≥ 30.
* Cost: the columns of the Jacobian by complex step, batched. About 0.5 s per column block at J = 46, M = 21.
* The harmonics of high M: the stored M = 5 zeros differ from M = 3 by about 0.1% in ω, M = 7 by 2e-5. I expect Δ(M)
  to approach 1.6438937 with the error falling about 15 to 20 times per step of M by 2.
* Basin: 10% perturbations of (A, ω, B, C) come back to the same zero in a minority of cases for J large, because the
  initial higher coefficients are not known. A staged J (J = 4, 8, 16, ...) should help.

### 1.7 Control checks run on the equations

* `series_second_sympy.py` exits 0 on the four identities of 1.1 and the two symmetries; `--mutate` (drops the 1−ε in
  G) exits 1.
* `series_second.py odecheck --M 21 --J0 46 --D 100`: the series is put back into the **original** four equations
  of LARGE_D.md, with p, m, b, c and x = √n ξ, products pointwise on a 256-point grid and no projection. The largest
  residual is 1.4e-11 at ξ = 0.05 and 1.6e-13 at the light cone (max |p| = 0.25); at M = 7 and 15 it is 3e-5 and
  9e-9, so what is left is the harmonic truncation. `--mutate omega` (ω × (1 + 10⁻⁶)) gives 1.1e-6 and exits 1.
* `series_second.py selftest` reproduces the M = 1 zero (3e-10) and Δ(D = 100) at M = 11 (1e-6) and exits 0;
  `--mutate=r1`, `--mutate=eps` and `--mutate=h` change one coefficient of the first line, the factor 1+ε(2j+1) and
  the 1/2 of η = y²/2, and each exits 1.

## 2. The solver

`solver/inner_conv/series_second.py` (own code; it imports nothing from `solver/inner_conv/conv.py`, and `conv.py` was
not opened before section 4 was committed).

* **Basis.** Real: odd harmonics cos μθ, sin μθ (M+1 numbers), even 1, cos νθ, sin νθ (M+2 numbers). Products on a grid of
  4M+8 points, projected by real sums (Galerkin: each product projected onto the harmonics of its result).
* **Unknowns.** The series coefficients $`a_j`$ (of y) and $`s_j`$ (of σ) themselves, all of them, and ω. Nothing is
  eliminated: the first line gives $`s_j`$ and the second gives $`a_{j+1}`$, and both stay as equations. The coefficients
  of c and η are explicit functions of the a's and s's (section 1.4). The unknown count is in 1.5.
* **Newton.** The Jacobian is formed exactly by complex step (every operation is real and analytic: matrix products,
  elementwise products and sums, no abs or conj), batched. Rows and columns are equilibrated by the sizes of the
  start vector's blocks, the step is damped, and ω may not change by more than 30% per step. Past J = 80 the unknowns are
  put in the units of the scale symmetry of 1.3 (`--lam 0.2646`, λ² near the radius of convergence), so that they are of
  order one, and the LU is reused between steps in D (`--chord 1`).
* **Starts.** From the stored zero by the explicit forward recursion at a first J (16 + M for the zeros that
  converge from there; 41 and 66 for the excited ones), then J is raised in steps of 2 to 12 by the same recursion from
  the solved orders, and M by padding the vector with zeros and F_M = F_{M−2}²/F_{M−4}.
* **Checks.** `selftest` (with three `--mutate=` controls), `odecheck` (section 1.7), and the tables script (its
  `--mutate`).

Scoring of the forecasts of 1.6: the M = 1 and M = 3 zeros converge from the stored start at J = 14 and 16 to other roots
(ω/ω∞ = 0.826 and 1.039), reach the stored ones to 1e-6 by J = 22 and 24, and settle to 1e-12 by J = 34 and 36. Forecast of the cost: wrong (a Jacobian at M = 21, J = 46 takes 4.5 s, not 0.5 s per block;
the rest of the budget went to J up to 160). The 10%-away forecast (a minority returns): right for M = 5 (8 of 40), wrong for
M = 3 (23 of 40). The differences fall by 20 to 40 per step of 2 in M, as forecast, and stop at 3e-14, the noise of float64
(forecast 15–20; the measured values are in the table below).

## 3. D = ∞ and D = 1000, 250, 100: the known answers

Every number below is written by `series_second.py` and tabulated by `series_second_tables.py` (the commands are in the
docstring of the first). The ± are float64 noise, read as the spread of the same quantity at J = 66…80 (excited zeros) or
J = 34…62 (Δ at D = ∞); none is an enclosure.

#### D = infinity: the zeros against the stored ones

| M | A | ω/ω∞ | A − stored | ω/ω∞ − stored | stored from |
|---|---|---|---|---|---|
| 1 | 2.5421480476166 | 0.7769940136097 | 9.8e-11 | -3.7e-11 | HIER (hier.py, second solve) |
| 3 | 2.7264758856309 | 1.0156030948577 | 1.1e-11 | 1.1e-11 | HIER (hier.py, second solve) |
| 5 | 2.7185791892118 | 0.9992284032066 | -8.5e-13 | -4.4e-12 | HIER (hier.py, second solve) |
| 7 | 2.7192377412370 | 1.0000255631991 | -6.7e-15 | 2.1e-14 | FPM_ZEROS (multiprecision zero) |

The M = 1, 3, 5 and 7 zeros agree with the stored ones to 1e-10 or better (the stored M = 1 and 3 zeros are two hier.py
solves that differ from each other by 2e-11; M = 7 against the multiprecision zero: 7e-15 and 2e-14).

#### Delta(M) at D = infinity, J = 46

Delta_inf = 1.643893745125357. The difference changes sign with M and falls by 20 to 40 per step of 2 until the float64 floor (about 3e-14).

| M | Delta(M, J=46) | Delta(M) − Delta_inf | ratio to the previous M |
|---|---|---|---|
| 1 | 2.11570967241165 | +4.7e-01 |  |
| 3 | 1.61863798793392 | -2.5e-02 | 19 |
| 5 | 1.64516315261325 | +1.3e-03 | 20 |
| 7 | 1.64385172789105 | -4.2e-05 | 30 |
| 9 | 1.64389466342631 | +9.2e-07 | 46 |
| 11 | 1.64389373729014 | -7.8e-09 | 1.2e+02 |
| 13 | 1.64389374485073 | -2.7e-10 | 29 |
| 15 | 1.64389374513836 | +1.3e-11 | 21 |
| 17 | 1.64389374512507 | -2.9e-13 | 45 |
| 19 | 1.64389374512535 | -9.8e-15 | 30 |
| 21 | 1.64389374512533 | -2.8e-14 | 0.35 |

#### Delta(M, J) − Delta_inf, J raised (blank: Newton did not return to the zero)

| M | J=10 | J=14 | J=18 | J=22 | J=26 | J=30 | J=34 | J=38 | J=42 | J=46 | J=50 | J=54 | J=58 | J=62 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 4.3e+00 | 3.5e-01 | 4.8e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 | 4.7e-01 |
| 3 | 1.0e+01 | 1.1e-01 | -3.8e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 | -2.5e-02 |
| 5 | 8.2e-01 | 7.2e-01 | -6.4e-03 | 1.5e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 | 1.3e-03 |
| 7 | 2.9e+01 | 1.0e+00 | -1.7e-03 | 4.6e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 | -4.2e-05 |
| 9 | 9.8e-01 | 1.1e+00 | -5.1e-03 | 1.0e-04 | 1.0e-06 | 9.2e-07 | 9.2e-07 | 9.2e-07 | 9.2e-07 | 9.2e-07 | 9.2e-07 | 9.2e-07 | 9.2e-07 | 9.2e-07 |
| 11 | 9.6e-01 | 9.5e-01 | -4.8e-03 | 1.1e-04 | -9.8e-08 | -8.6e-09 | -7.8e-09 | -7.8e-09 | -7.8e-09 | -7.8e-09 | -7.8e-09 | -7.8e-09 | -7.8e-09 | -7.8e-09 |
| 13 | 9.6e-01 | 8.8e-01 | -4.6e-03 | 1.1e-04 | -5.9e-08 | -1.1e-09 | -2.7e-10 | -2.7e-10 | -2.7e-10 | -2.7e-10 | -2.7e-10 | -2.7e-10 | -2.7e-10 | -2.7e-10 |
| 15 | 9.6e-01 | 8.8e-01 | -4.6e-03 | 1.1e-04 | -4.7e-08 | -9.1e-10 | 1.4e-11 | 1.3e-11 | 1.3e-11 | 1.3e-11 | 1.3e-11 | 1.3e-11 | 1.3e-11 | 1.3e-11 |
| 17 | 9.6e-01 | 8.9e-01 | -4.6e-03 | 1.1e-04 | -5.0e-08 | -9.1e-10 | 8.9e-13 | -2.4e-13 | -2.6e-13 | -2.9e-13 | -2.9e-13 | -2.1e-13 | -2.2e-13 | -2.5e-13 |
| 19 | 9.6e-01 | 8.9e-01 | -4.6e-03 | 1.1e-04 | -5.1e-08 | -9.0e-10 | 1.2e-12 | -2.2e-14 | 1.2e-14 | -1.8e-14 | 5.2e-14 | 3.7e-14 | 3.3e-14 | -2.5e-14 |
| 21 | 9.6e-01 | 8.9e-01 | -4.6e-03 | 1.1e-04 | -5.1e-08 | -9.0e-10 | 1.2e-12 | 4.9e-15 | 1.1e-14 | -2.8e-14 | 8.9e-16 | 4.0e-15 | 2.9e-15 | 1.1e-13 |

J is large enough at D = ∞ from J = 34 (M = 17 and above) and from J = 26–30 (M ≤ 11): the difference no longer moves, to the 1e-14 noise,
when J goes from 34 to 62.

#### The excited zeros at M = 3 (solver/proof/data/excited_echo_zeros_M3.csv)

| zero | J range | A (mean ± spread over J) | A stored | w/winf (mean ± spread) | w stored |
|---|---|---|---|---|---|
| second | 66–80 | 3.7705945805 ± 3e-10 | 3.7705945805 | 1.1285925045 ± 1e-10 | 1.1285925045 |
| third | 66–80 | 4.3241997614 ± 5e-08 | 4.3241997713 | 1.1262555466 ± 4e-08 | 1.1262555495 |

The third zero is limited by float64 (Newton does not converge below a step of 1e-8 at J ≥ 66 at M = 3). The fourth zero (Z2,
A = 5.00361635) was **not reproduced**: from its stored start the iteration ends on other roots for J = 40…72 (once on the
third zero), at J = 80 and 90 it ends at A = 5.0036467 and 5.0036358 (3e-5 and 2e-5 from the stored one, with Newton steps of
4e-8 and 4e-7 that do not converge), and at J = 100 the unscaled vector overflows. With the scaled units (λ = 0.17) the forward
start at J ≥ 70 is worse, not better. The second zero is reproduced only from J = 44 on: from J = 41 the same start ends at
A = 4.0014. These are failures to find the zero from the stored start with this solver, not evidence about the zero.

#### Starts 10% away

* M = 3: 23 of 40 starts return to the same zero; the others end at w/winf = 0.285 (5), 0.222 (4), 0.000 (4), 0.149 (2), 0.271 (1), 0.110 (1), 0 failed.
* M = 5: 8 of 40 starts return to the same zero; the others end at w/winf = 0.187 (8), 0.229 (6), 0.231 (6), 0.141 (4), 0.272 (3), 0.093 (1), 0.315 (1), 0.056 (1), 0.076 (1), 0.174 (1), 0 failed.

The other outcomes are other roots of the truncated system at J = 16 to 40 (static or slow ones with ω/ω∞ below 0.32); they
are real solutions of the M-harmonic series problem, not failures of the iteration. The returns are from the plain forward
start of 2, with no globalization other than the damping.

#### Delta(D) at D = 1000, 250, 100: difference to the stored direct rows

| M | J | D=1000 | D=250 | D=100 |
|---|---|---|---|---|
| 5 | 16 | +8.9e-02 | +1.4e-01 | +2.1e-01 |
| 5 | 24 | +1.3e-03 | +1.1e-03 | -5.5e-03 |
| 5 | 32 | +1.3e-03 | +1.4e-03 | +1.4e-03 |
| 5 | 46 | +1.3e-03 | +1.4e-03 | +1.4e-03 |
| 7 | 16 | +6.6e-02 | +1.2e-01 | +2.9e-01 |
| 7 | 24 | -4.9e-05 | -8.5e-05 | -8.9e-04 |
| 7 | 32 | -4.2e-05 | -4.3e-05 | -3.9e-05 |
| 7 | 46 | -4.2e-05 | -4.3e-05 | -4.0e-05 |
| 9 | 16 | +5.9e-02 | +9.8e-02 | +1.9e-01 |
| 9 | 24 | -1.6e-05 | -1.2e-04 | -3.9e-03 |
| 9 | 32 | +8.9e-07 | +7.6e-07 | +1.4e-06 |
| 9 | 46 | +8.9e-07 | +7.6e-07 | +2.7e-07 |
| 11 | 16 | +6.2e-02 | +1.1e-01 | +2.0e-01 |
| 11 | 24 | -1.6e-05 | -1.1e-04 | -3.8e-03 |
| 11 | 32 | -5.5e-09 | +2.3e-09 | -3.2e-07 |
| 11 | 46 | -5.4e-09 | +3.4e-09 | +2.7e-08 |
| 13 | 16 | +6.3e-02 | +1.1e-01 | +2.1e-01 |
| 13 | 24 | -1.5e-05 | -1.0e-04 | -3.1e-03 |
| 13 | 32 | -3.6e-10 | -7.6e-11 | +3.8e-07 |
| 13 | 46 | -3.6e-10 | -6.5e-10 | -1.2e-09 |
| 15 | 16 | +6.2e-02 | +1.1e-01 | +2.1e-01 |
| 15 | 24 | -1.5e-05 | -1.0e-04 | -3.2e-03 |
| 15 | 32 | +7.3e-12 | +3.9e-10 | +4.7e-07 |
| 15 | 46 | +1.5e-11 | +1.9e-11 | +2.1e-11 |
| 17 | 16 | +6.2e-02 | +1.1e-01 | +2.1e-01 |
| 17 | 24 | -1.5e-05 | -1.1e-04 | -3.3e-03 |
| 17 | 32 | -1.1e-11 | +1.6e-10 | +3.0e-07 |
| 17 | 46 | -2.1e-13 | -1.8e-13 | -1.9e-14 |
| 21 | 16 | +6.2e-02 | +1.1e-01 | +2.1e-01 |
| 21 | 24 | -1.5e-05 | -1.1e-04 | -3.3e-03 |
| 21 | 32 | -9.7e-12 | +2.2e-10 | +3.3e-07 |
| 21 | 46 | +6.9e-14 | +3.4e-14 | +1.9e-13 |

At M = 17, J = 46 the three values agree with the stored direct rows to 2e-13, 2e-13 and 2e-14.


## 4. Where the method stops in D (written before the first comparison with the other implementation)

Data: `series_second.py finite` (the unknowns of 1.5 at finite n, from the D = ∞ solution lifted to D = 100 and then
continued in D with the previous D as start), M = 11, 15 and 21, J = 46 to 110, and from D = 90 on scaled units and
chord steps (`--lam 0.2646 --chord 1`, same equations; the scale only keeps the unknowns of order one at large J, and
the scaled and unscaled runs agree to 1e-12 where both exist). The reference is hp/data/delta_all.csv: direct rows at
D = 1000, 250, 100, and a cubic spline through its dd, qd, pinned and direct rows for D between 15 and 110 (leave-one-out
error 5e-8 above D = 20, worse below, so below D = 20 the stored value is only good to 1e-5).

What the runs show (tables in section 3 and below, from `series_second_tables.py`):

* The error of Δ at fixed J is the sum of an M part (M = 11: 6e-8, M = 15: 1e-11 at D 40–100, M = 21 below the
  noise of 1e-12) and a J part. The J part is zero until D falls below a value that depends on J, then grows by a factor
  of about 10 per 3 in D.
* With J = 46 the series reproduces the stored Δ to 1e-10 down to D = 55 and to 1e-6 down to D = 43; with J = 62 to 1e-10 down
  to D = 38 and 1e-6 to D = 32; with J = 80 to 1e-10 down to D = 31, to 1e-6 down to D = 28 (M = 15 and 21 agree to
  3e-7 there, and the spline error is of that size).
* The J needed grows as D falls. Reading the D at which each J reaches 1e-6: (J, D) = (46, 43), (62, 32), (80, 28). These
  fit J (D − D*) = const with D* between 17 and 18. The tail condition $`a_{J+1} = 0`$ selects only if the
  growing mode that it removes grows faster than the selected series. At finite n that mode's ratio per order tends to
  n (the factor $`1+\varepsilon(2j+1)`$ in the first line), the selected series has ratio $`1/R_\xi^2 \approx 14`$, so the
  suppression per order tends to $`n R_\xi^2`$, which is 1 at $`D = 2 + 1/R_\xi^2 \approx 16`$.
* The radius of convergence is estimated from the ratio |a_j| / |a_{j+1}| (max over harmonics) of the converged
  coefficients: $`R_\xi^2 = 0.07`$–0.08 at every D from ∞ to 19 (D = ∞, M = 21: 0.067–0.072; Padé poles in ξ² at
  −0.047 ± 0.047i, so the nearest singularities are not on the real axis). The light cone is at ξ₁² = ε. The ratio
  ε / R² is 0.13 at D = 100, 0.4 at D = 34, 0.5 at D = 28 and 0.7 at D = 20, and 1 at D about 16. In x the radius is
  √n R_ξ: 2.7 at D = 100, 1.4 at D = 30 and 1.1 at D = 20, against the light cone at x = 1.

The forecast of 1.6 said D about 30–40. The result is that the method works, with J rising, down to D about 20 to 28, and the
wall is where the light cone meets the radius of convergence, D about 16 (the forecast of D 30–40 was too high, and the
forecast reasoning used n/2 where the ratio of the removed mode is n).
