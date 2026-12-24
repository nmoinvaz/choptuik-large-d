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
