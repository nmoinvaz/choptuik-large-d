# A second, blind implementation of the echoing solution as a convergent series at the centre (#361)

Written by Claude for #361; not reviewed. Status: this is a numerical check, not a proof. Sections 1 to 4
were written and committed without opening the branch `wip/i361-convergent`; section 5 compares with it afterwards.
Section 1 was committed before any numerics.

## Verdict

*Status: numerical evidence (float64), one author's second program; nothing here is an enclosure.*

1. **The claim holds numerically at D = ∞.** All coefficients $`a_j, s_j`$ (j ≤ J, odd harmonics up to M) and ω solved
   together by Newton's method with $`a_{J+1} = 0`$, with no Stokes multiplier, give the stored zeros: M = 1, 3, 5 to
   1e-10 (the two stored hier.py solves differ by 2e-11), M = 7 to 7e-15 against the multiprecision zero, the second
   zero at M = 3 (A = 3.7705945805, to 5e-11) and at M = 5, 7, 9, the third zero to 5e-8. The fourth zero was not
   reproduced (3e-5, not converged). Δ(M) − Δ∞ falls from 4.7e-1 (M = 1) by a factor 20 to 40 per step of 2 in M to
   −2.8e-14 at M = 21 (Δ∞ = 1.643893745125357; the float64 floor is 3e-14). The value does not move with J from J = 38
   (to 1e-13 at M = 21, J = 38…62; at J = 34 it is 1e-12 off).
2. **Finite D.** At M = 17, J = 46 Δ agrees with the stored direct rows to 2e-13 (D = 1000), 2e-13 (250) and 2e-14
   (100). With J raised (46, 62, 80, 120, 160; M = 15) it agrees to 1e-10 down to D = 34, to 5e-9 at D = 24 (J = 120)
   and is stable to 1e-6 in J down to **D = 24** (J = 120 against 160: 4e-10). Below D = 22 float64 Newton no longer
   converges at J = 160 and the values are wrong (at D = 21 off by 1.6e-4 with M = 9; the residual stays small). The
   radius of convergence in ξ² is 0.07–0.09 at every D from ∞ to 19; the ratio ε/R² (the light cone against the radius)
   is 0.13 at D = 100, 0.4 at D = 34, 0.6 at D = 24, so the series converges at the light cone over the whole range
   reached, and the wall expected where the two meet, D ≈ 16, was not reached.
3. **The other program is reproduced digit by digit.** D = ∞: at most 1.3e-13 apart at M = 3 … 21. Its finite-D table
   (c(0, θ) = 1) to 3.5e-13 with my `c0const` variant. The reading differs in one place: c(0, θ) = 1 is not a gauge at
   finite n (c(0, θ) runs from 0.937 to 1.000 at D = 100); it changes Δ by 1.95e-6, −8e-8, 2e-9, −3e-11, −5e-13, 1e-13
   at M = 9 … 21, so the converged Δ does not depend on it, but most of its M ≤ 13 errors are this restriction.
4. **Section 4 of its note is sound with a repair.** The backward map as written (s eliminated) is **not compact**: its
   tail does not tend to 0 but to the norm of the multiplier $`c^{-1}-1`$ (0.21 at ρ = 0.02, 0.50 at 0.035, 1.1 at 0.05,
   M = 7, J = 130), because the quasilinear term puts a factor la into S that is divided out only for the target. The
   pair (a, s) with the norm weight $`\tau_j = (\rho(2j+2))^{-1/2}`$ on s is compact with the bound
   $`\lVert c\rVert_\rho/\sqrt{\rho(2j'+1)}`$. The 1/n terms change it by $`2.3\,\varepsilon/\rho`$, not
   $`\varepsilon/\rho`$. At M = 21, J = 46 no block inside the truncation brings the tail below 1/2 (smallest 0.84 at jb
   = 40, ρ = 0.035, in both forms); the block needed is j ≈ 100 to 120 with harmonics up to 9.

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

Then $`p = \tfrac12(y + \sqrt\varepsilon\,\sigma)`$, $`m = \tfrac12(\sqrt\varepsilon\,\sigma - y)`$,
$`b = 1+\varepsilon\eta`$ and $`x\partial_x = \xi\partial_\xi`$. The sum $`R_p + R_m`$ and the difference $`R_p - R_m`$
of the two null equations, the c equation and the b equation become, with no approximation:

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

At ε = 0 the system is the leading-order system of LARGE_D.md ("The inner problem at large x"): $`Ly = c\sigma`$,
$`L\sigma = c\xi y_\xi + c(\tfrac12y^2 - 1)y`$, $`\xi c_\xi = \tfrac12 c y^2`$, $`\eta = \tfrac12 y^2`$. No parameter is
left. It is a closed system for (y, σ, c) at one ω, and y and σ are odd harmonics of θ, c is even.

### 1.3 Gauges, and why the period does not depend on them

* **Phase.** The equations contain θ only through ∂θ, so θ → θ + θ₀ maps solutions to solutions with the same ω. The
  gauge is: the first harmonic of F is A sin θ (no cos θ term), A > 0. The remaining freedom is θ → θ + π, which
  flips the sign of all odd harmonics and is removed by A > 0. The period Δ = 2π/ω is the same for every θ₀.
* **Scale.** If (y, σ, c, η)(ξ, θ) solves the system, so does (y, σ, c/λ, η)(λξ′, θ) in the variable ξ′, for any λ > 0,
  at the same ω and ε. (Written in x: x → λx, c → λc. The sympy check applies it to test functions.) For ε = 0 the gauge
  is c(ξ = 0) = 1: the series starts from c₀ = 1. A different c₀ is the same solution in another ξ-unit. For finite n
  the gauge is the one of LARGE_D.md, c(x = 1, θ) = 1, so the light cone is at ξ₁ = √ε for every θ and c(0, θ) is an
  unknown even function of θ. The period is the same in both gauges because ω does not change under the scale map.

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
$`a_j, s_j`$ from $`a_0 = 2F`$ and ω. It has no solution unless F is special: the divergent growth
$`a_{j+1} \sim j\,a_{j-1}`$ is the factorial divergence of the general formal series.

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

* **Basis.** Real: odd harmonics cos μθ, sin μθ (M+1 numbers), even 1, cos νθ, sin νθ (M+2 numbers). Products on a grid
  of 4M+8 points, projected by real sums (Galerkin: each product projected onto the harmonics of its result).
* **Unknowns.** The series coefficients $`a_j`$ (of y) and $`s_j`$ (of σ) themselves, all of them, and ω. Nothing is
  eliminated: the first line gives $`s_j`$ and the second gives $`a_{j+1}`$, and both stay as equations. The
  coefficients of c and η are explicit functions of the a's and s's (section 1.4). The unknown count is in 1.5.
* **Newton.** The Jacobian is formed exactly by complex step (every operation is real and analytic: matrix products,
  elementwise products and sums, no abs or conj), batched. Rows and columns are equilibrated by the sizes of the start
  vector's blocks, the step is damped, and ω may not change by more than 30% per step. Past J = 80 the unknowns are put
  in the units of the scale symmetry of 1.3 (`--lam 0.2646`, λ² near the radius of convergence), so that they are of
  order one, and the LU is reused between steps in D (`--chord 1`).
* **Starts.** From the stored zero by the explicit forward recursion at a first J (16 + M for the zeros that
  converge from there; 41 and 66 for the excited ones), then J is raised in steps of 2 to 12 by the same recursion from
  the solved orders, and M by padding the vector with zeros and F_M = F_{M−2}²/F_{M−4}.
* **Checks.** `selftest` (with three `--mutate=` controls), `odecheck` (section 1.7), and the tables script (its
  `--mutate`).

Scoring of the forecasts of 1.6: the M = 1 and M = 3 zeros converge from the stored start at J = 14 and 16 to other
roots (ω/ω∞ = 0.826 and 1.039), reach the stored ones to 1e-6 by J = 22 and 24, and settle to 1e-12 by J = 34 and 36.
Forecast of the cost: wrong (a Jacobian at M = 21, J = 46 takes 4.5 s, not 0.5 s per block; the rest of the budget went
to J up to 160). The 10%-away forecast (a minority returns): right for M = 5 (8 of 40), wrong for M = 3 (23 of 40). The
differences fall by 20 to 40 per step of 2 in M, as forecast, and stop at 3e-14, the noise of float64 (forecast 15–20;
the measured values are in the table below).

## 3. D = ∞ and D = 1000, 250, 100: the known answers

Every number below is written by `series_second.py` and tabulated by `series_second_tables.py` (the commands are in the
docstring of the first). The ± are float64 noise, read as the spread of the same quantity at J = 66…80 (excited zeros)
or J = 34…62 (Δ at D = ∞); none is an enclosure.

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

Delta_inf = 1.643893745125357. The difference changes sign with M and falls by 20 to 40 per step of 2 until the float64
floor (about 3e-14).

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

J is large enough at D = ∞ from J = 34 (M = 17 and above) and from J = 26–30 (M ≤ 11): the difference no longer moves,
to the 1e-14 noise, when J goes from 34 to 62.

#### The excited zeros at M = 3 (solver/proof/data/excited_echo_zeros_M3.csv)

| zero | J range | A (mean ± spread over J) | A stored | w/winf (mean ± spread) | w stored |
|---|---|---|---|---|---|
| second | 66–80 | 3.7705945805 ± 3e-10 | 3.7705945805 | 1.1285925045 ± 1e-10 | 1.1285925045 |
| third | 66–80 | 4.3241997614 ± 5e-08 | 4.3241997713 | 1.1262555466 ± 4e-08 | 1.1262555495 |

The third zero is limited by float64 (Newton does not converge below a step of 1e-8 at J ≥ 66 at M = 3). The fourth zero
(Z2, A = 5.00361635) was **not reproduced**: from its stored start the iteration ends on other roots for J = 40…72 (once
on the third zero), at J = 80 and 90 it ends at A = 5.0036467 and 5.0036358 (3e-5 and 2e-5 from the stored one, with
Newton steps of 4e-8 and 4e-7 that do not converge), and at J = 100 the unscaled vector overflows. With the scaled units
(λ = 0.17) the forward start at J ≥ 70 is worse, not better. The second zero is reproduced only from J = 44 on: from J =
41 the same start ends at A = 4.0014. These are failures to find the zero from the stored start with this solver, not
evidence about the zero.

#### Starts 10% away

* M = 3: 23 of 40 starts return to the same zero; the others end at w/winf = 0.285 (5), 0.222 (4), 0.000 (4), 0.149 (2),
  0.271 (1), 0.110 (1), 0 failed.
* M = 5: 8 of 40 starts return to the same zero; the others end at w/winf = 0.187 (8), 0.229 (6), 0.231 (6), 0.141 (4),
  0.272 (3), 0.093 (1), 0.315 (1), 0.056 (1), 0.076 (1), 0.174 (1), 0 failed.

The other outcomes are other roots of the truncated system at J = 16 to 40 (static or slow ones with ω/ω∞ below 0.32);
they are real solutions of the M-harmonic series problem, not failures of the iteration. The returns are from the plain
forward start of 2, with no globalization other than the damping.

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


## 4. Where the method stops in D (written before the first comparison with the other implementation, then amended with the J = 120 and 160 runs)

Data: `series_second.py finite` (the unknowns of 1.5 at finite n, from the D = ∞ solution lifted to D = 100 and then
continued in D with the previous D as start), M = 11, 15 and 21, J = 46 to 160. From D = 90 on the runs use scaled units
and chord steps (`--lam 0.2646 --chord 1`, same equations; the scale only keeps the unknowns of order one at large J,
and the scaled and unscaled runs agree to 1e-12 where both exist). The reference is hp/data/delta_all.csv: direct rows
at D = 1000, 250, 100, and a cubic spline through its dd, qd, pinned and direct rows for D between 15 and 110
(leave-one-out error 5e-8 above D = 20, 6e-6 over the whole range, so below D = 20 the stored value is only good to
about 1e-5).

The tables are in `series_second_tables.py`'s output; the two that matter:

#### Delta(D) down to D = 15: Delta(M, J) − stored (spline; leave-one-out error 6e-06)

| D | M=15 J=46 | M=15 J=62 | M=15 J=80 | M=15 J=120 | M=15 J=160 | M=21 J=46 | M=21 J=80 | ε/R² |
|---|---|---|---|---|---|---|---|---|
| 90 |  |  | +2e-11 | +2e-11 | +2e-11 |  |  | 0.15 |
| 80 |  |  | +2e-11 | +2e-11 | +2e-11 |  |  | 0.16 |
| 74 | +2e-11 | +2e-11 |  |  |  | +2e-15 |  | 0.19 |
| 70 |  |  | +1e-11 | +1e-11 | +1e-11 |  | -4e-13 | 0.18 |
| 69.6878 | +2e-11 | +1e-11 |  |  |  | -1e-14 |  | 0.20 |
| 65.6123 | +3e-11 | +1e-11 |  |  |  | -6e-13 |  | 0.22 |
| 61.7875 | +1e-10 | +7e-12 |  |  |  | -1e-12 |  | 0.23 |
| 60 |  |  | +6e-12 | +5e-12 | +5e-12 |  | -1e-12 | 0.22 |
| 58.1701 | +5e-10 | +3e-12 |  |  |  | +6e-12 |  | 0.25 |
| 54.7461 | +2e-09 | -1e-12 |  |  |  | +1e-10 |  | 0.26 |
| 51.5414 | +1e-08 | -6e-12 |  |  |  | +9e-10 |  | 0.28 |
| 50 |  |  | -1e-11 | -1e-11 | -1e-11 |  | -8e-13 | 0.27 |
| 48.4731 | +6e-08 | -2e-11 |  |  |  | +7e-09 |  | 0.30 |
| 45.6349 | +4e-07 | -2e-11 |  |  |  | +5e-08 |  | 0.33 |
| 45 |  |  | -2e-11 | -2e-11 | -2e-11 |  | +1e-12 | 0.28 |
| 42.8625 | +2e-06 | -3e-11 |  |  |  | +3e-07 |  | 0.35 |
| 40.3414 | +1e-05 | -1e-10 |  |  |  | +2e-06 |  | 0.38 |
| 40 |  |  | -4e-11 | -4e-11 | -4e-11 |  | +4e-12 | 0.33 |
| 37.8739 | +9e-05 | -1e-09 |  |  |  | +2e-05 |  | 0.40 |
| 37 |  |  | -4e-11 | -5e-11 | -5e-11 |  | -2e-12 | 0.37 |
| 35.5932 | +6e-04 | -2e-08 |  |  |  | +1e-04 |  | 0.42 |
| 34 |  |  | -5e-11 | -7e-11 | -5e-11 |  | +2e-11 | 0.40 |
| 33.5097 | +4e-03 | -2e-07 |  |  |  | +5e-04 |  | 0.43 |
| 32 |  |  | -1e-10 | -8e-11 | -3e-11 |  |  | 0.42 |
| 31.4731 | +1e-02 | -4e-06 |  |  |  | +6e-04 |  | 0.44 |
| 31 |  |  | -1e-10 |  |  |  | +6e-11 | 0.44 |
| 30 |  |  | -8e-10 | -3e-10 | -1e-11 |  |  | 0.46 |
| 29.5654 | +2e-02 | -7e-05 |  |  |  | -7e-03 |  | 0.45 |
| 28 |  |  | -7e-08 | +5e-10 | -2e-10 |  | -3e-07 | 0.50 |
| 27.8056 | +1e-02 | -2e-03 |  |  |  | -3e-02 |  | 0.48 |
| 26.0797 | -1e-02 | -1e-01 |  |  |  |  |  | 0.51 |
| 26 |  |  | -2e-05 | +2e-09 | +9e-10 |  |  | 0.54 |
| 25 |  |  | -4e-04 |  |  |  | -3e-03 | 0.56 |
| 24.3297 | -5e-02 | -2e-01 |  |  |  |  |  | 0.55 |
| 24 |  |  | -9e-03 | +5e-09 | +5e-09 |  |  | 0.59 |
| 22.8525 | -8e-02 | -2e-01 |  |  |  |  |  | 0.57 |
| 22 |  |  | -5e-02 | +2e-03 | -2e-07 |  | -1e-01 | 0.62 |
| 21.3501 | -1e-01 | -3e-01 |  |  |  |  |  | 0.58 |
| 21 |  |  | -6e-02 | +1e-02 |  |  |  | 0.66 |
| 20.0437 | -2e-01 | -3e-01 |  |  |  |  |  | 0.60 |
| 20 |  |  | -6e-02 | -1e-02 |  |  |  | 0.70 |
| 19 |  |  | -8e-02 | -5e-02 |  |  |  | 0.68 |
| 18.7864 | -2e-01 | -4e-01 |  |  |  |  |  | 0.63 |
| 18 |  |  | -1e-01 | -1e-01 |  |  |  | 0.74 |
| 17.6295 | -2e-01 | -4e-01 |  |  |  |  |  | 0.66 |
| 17 |  |  | -2e-01 |  |  |  |  | 0.72 |
| 16.5625 | -3e-01 | -5e-01 |  |  |  |  |  | 0.69 |
| 16 |  |  | -2e-01 |  |  |  |  | 0.78 |
| 15.5 | -3e-01 | -5e-01 |  |  |  |  |  | 0.71 |
| 15 |  |  | -3e-01 |  |  |  |  | 0.76 |

#### Smallest D with Delta(M = 15, J) within a tolerance of the stored value, every larger D of the scan within it too

| J | 1e-10 | 1e-8 | 1e-6 | scan ends at |
|---|---|---|---|---|
| 46 | 65.6123 | 54.7461 | 45.6349 | last row computed: D = 15.5 |
| 62 | 40.3414 | 37.8739 | 33.5097 | last row computed: D = 15.5 |
| 80 | 34 | 30 | 28 | last row computed: D = 15 |
| 120 | 32 | 24 | 24 | last row computed: D = 18 |
| 160 | 30 | 24 | 22 | last row computed: D = 22 |

#### M = 9, J = 160 (scaled units, chord steps): the same scan to lower D; M = 9 itself is off by 1e-6 to 1e-4 here

| D | Delta(M=9, J=160) | minus stored (spline) | ε/R² | Newton step at the end |
|---|---|---|---|---|
| 80 | 1.7695679035 | -1.1e-08 | 0.15 | 4e-18 |
| 60 | 1.8098888903 | -5.7e-07 | 0.21 | 5e-17 |
| 50 | 1.8416584260 | -1.1e-06 | 0.26 | 2e-14 |
| 45 | 1.8626129559 | -1.4e-06 | 0.29 | 1e-12 |
| 40 | 1.8885663122 | -1.9e-06 | 0.33 | 5e-13 |
| 36 | 1.9142660751 | -2.3e-06 | 0.36 | 6e-15 |
| 33 | 1.9374201704 | -2.7e-06 | 0.37 | 3e-13 |
| 30 | 1.9649547667 | -3.1e-06 | 0.43 | 6e-14 |
| 28 | 1.9864061871 | -3.4e-06 | 0.49 | 8e-14 |
| 26 | 2.0109668572 | -3.7e-06 | 0.54 | 7e-13 |
| 24 | 2.0393739251 | -3.9e-06 | 0.62 | 5e-13 |
| 22 | 2.0726201184 | -4.0e-06 | 0.64 | 2e-05 |
| 21 | 2.0913085277 | -1.6e-04 | 0.69 | 2e-04 |
| 20 | 2.0470638618 | -6.5e-02 | 0.68 | 6e-05 |
| 19 | 2.0264314023 | -1.1e-01 | 0.69 | 6e-13 |
| 18 | 2.0069133359 | -1.5e-01 | 0.72 | 2e-13 |
| 17 | 1.9854063663 | -2.0e-01 | 0.73 | 1e-05 |

What the runs show:

* The error of Δ at fixed J is the sum of an M part and a J part. The M part is 6e-8 at M = 11, 1e-11 at M = 15 and
  below the noise at M = 21 for D from 100 down to 40, and a few 1e-10 at M = 15 for D about 30, so the columns of M =
  15 are read as J errors down to D = 30 and as an upper bound of the J error below.
* The J part is zero until D falls below a value that depends on J, then grows by a factor of 10 or more per 2 to 3 in
  D. The smallest D within 1e-6 of the stored value is 45.6, 33.5, 28 and 24 for J = 46, 62, 80 and 120 (M = 15). So J
  has to rise as D falls: from 46 at D = 45 to 120 at D = 24, about as 1/(D − 10) over this range (a fit of two
  parameters to four points, not a law).
* **The smallest D at which Δ is stable to 1e-6 in J** (M = 15, J raised by 50% and the two values agreeing to 1e-6): D
  = 28 from the pair J = 80, 120 (7e-8 at D = 28, 1.6e-5 at D = 26) and **D = 24** from the pair J = 120, 160 (4e-10 at
  D = 24, 7e-10 at 26 and 28). At D = 22 the two differ by 1.8e-3 (J = 120 is wrong there), while J = 160 agrees with
  the stored value to 2e-7 and with the M = 9, J = 160 run to 4e-6 (the M = 9 error); a pair (160, 200) was not
  computed, so J-stability is not shown at D = 22. Against the stored values J = 120 agrees to 5e-9 at D = 24 and is off
  by 1.8e-3, 1.4e-2 at D = 22, 21. At D = 21 the M = 9, J = 160 run is off by 1.6e-4 and at D ≤ 20 by 0.06 or more.
  Below D = 28 the Newton iteration at J = 120 and 160 ends its 40 steps at a step of 1e-9 to 1e-3 (each D takes 10 to
  25 minutes): the residual is small and the period is wrong, as the other note warns. At D ≤ 21 the J = 120 values are
  not even monotonic in D (2.106 at D = 21, 2.101 at D = 20, 2.080 at D = 19).
* The radius of convergence is estimated from the ratio |a_j| / |a_{j+1}| (max over harmonics) of the converged
  coefficients: $`R_\xi^2 = 0.07`$–0.09 at every D from ∞ to 19 (D = ∞, M = 21: 0.067–0.072; Padé poles in ξ² at −0.047
  ± 0.047i, so the nearest singularities are not on the real axis). The light cone is at ξ₁² = ε. The ratio ε/R² is 0.13
  at D = 100, 0.4 at D = 34, 0.5 at D = 28, 0.6 at D = 22 and 0.8 at D = 19. In x the radius is √n R_ξ: 2.7 at D = 100,
  1.5 at D = 30 and 1.2 at D = 20, against the light cone at x = 1. So the series converges at the light cone, at a
  ratio of 0.5 to 0.8 per order, over the whole range reached.
* What stops the method in this range is therefore not the radius. A likely cause (an estimate from the series
  equations, not tested): the growing mode that $`a_{J+1} = 0`$ removes grows per order like 2j for j below n/2 and like
  n above (the factor $`1+\varepsilon(2j+1)`$ of the first line), the selected series like $`1/R_\xi^2 \approx 14`$, so
  the suppression per order tends to $`n R_\xi^2`$, which is 1.4 at D = 22 and falls to 1 at D = 2 + 1/R_\xi^2, about
  16, where the light cone reaches the radius. The measured J errors fall more slowly than that estimate gives, so J has
  to grow faster than the estimate says, until the Jacobian's condition number exceeds what float64 keeps (D about 24 at
  J = 120). The wall near D = 16 was **not reached**.

The forecast of 1.6 said D about 30–40. The result is D about 24 to 28 in float64 (at J = 120 to 160), with a wall
expected near D = 16 that this solver does not reach.

## 5. Comparison with the first program (`origin/wip/i361-convergent`, read after sections 1 to 4 were committed)

Read as data: `notes/CONVERGENT_SERIES.md`, `solver/inner_conv/conv.py`, `solver/inner_conv/data/conv_solutions.csv`.
Its code was not run. Every comparison below uses my own code with the changes named.

What the two programs share: the equations at the top of LARGE_D.md, the Galerkin convention of the stored M-harmonic
model (I read `inner_np.py` to fix which products are projected), the reference values (certify_M.py, delta_all.csv),
float64 numpy with Newton and an exact Jacobian. What they do not share: any code, the basis (real sine and cosine
against complex exponentials), the unknowns (a and s both, against a alone with s computed forward), the residual (mine
is not divided by $`\mathrm{la}\,\mathrm{lb}`$ and not scaled by $`\rho^j`$), the Jacobian (complex step against
analytic tangents), the model at finite n (c(0, θ) free and c(ξ₁, θ) = 1 against c(0, θ) = 1), and the way J is raised.

### 5.1 The equations, term by term

Dictionary: its $`D_j, S_j, G_j`$ are my $`a_j, s_j, g_j`$; its
$`\eta = (n-1)(b-1) = (1-\varepsilon)\,\eta_{\rm mine}`$; its $`L = \xi\partial_\xi + \omega\partial_\theta`$ is
$`\xi^{-1}`$ times mine.

| equation | its form | mine | same? |
|---|---|---|---|
| y | $`\xi L y = c\sigma + \tfrac cn(\xi\sigma_\xi + (\eta-1)\sigma)`$ | $`Ly = c\sigma + \varepsilon[c\xi\sigma_\xi + (G-c)\sigma]`$, $`G = c\eta_{\rm its}`$ | yes |
| σ | $`\xi L\sigma = c\xi y_\xi + c(\eta-1)y`$ | $`L\sigma = c\xi y_\xi + (G-c)y`$ | yes |
| c | $`\xi c_\xi = c\eta`$ | $`\xi c_\xi = G = (1-\varepsilon)c\eta_{\rm mine}`$ | yes |
| η | $`\eta + \tfrac{\xi\eta_\xi}{n-1} = P + \tfrac{\eta(P-\eta)}{n-1}`$ | $`\varepsilon\xi\eta_\xi = (1+\varepsilon\eta)[P - (1-\varepsilon)\eta]`$ | yes (substitute $`\eta_{\rm its} = (1-\varepsilon)\eta_{\rm mine}`$) |
| series, first line | $`(1+\varepsilon(2j+1))S_j = (2j+1+i\mu\omega)D_j - \dots`$ with weights $`1+\varepsilon(2l+1)`$ and $`\varepsilon\cdot 2(j-l)`$ on $`S_lG_{j-l}`$ | $`(1+\varepsilon(2j+1))\sum_i g_i s_{j-i} = (2j+1+i\mu\omega)a_j`$ | yes (the two weights add to $`1+\varepsilon(2j+1)`$) |
| series, second line | weights $`2l`$ on $`D_lG_{j+1-l}`$ and 1 on $`D_lC_{j+1-l}`$, $`C = 2mG`$ | $`(2j+2)\sum_i g_ia_{j+1-i}`$ | yes (weights add to $`2j+2`$) |
| backward factor | $`D_{j,\mu} = 2(j+1)D_{j+1,\mu}/((2j+1+i\mu\omega)(2j+2+i\mu\omega)) + \dots`$ | same, 1.4 and 4.6 | yes |

There is one difference. Its finite-n model sets $`G_0 = 1`$, that is c(0, θ) = 1 for **every** θ, and calls it a gauge.
In my equations the scale symmetry (1.3) fixes only a constant: the true $`c(0,\theta)`$ is not constant (at D = 100 it
runs from 0.937 to 1.000 over θ) and is fixed by $`c(\xi_1,\theta) = 1`$. So in a truncated model $`G_0 = 1`$ gives
other numbers at finite n. At n = ∞ the two agree (c(0) is a constant there).

**Correction by a separate agent.** For the exact equations c(0, θ) = 1 is a gauge at every n, and the word
"restriction" in this note holds for the truncated model only. Besides the scale there is the clock: a new time T(t),
with −T = e^(−τ)g(τ) and g periodic, gives τ′ = τ − ln g, x′ = x/g and c′ = c/(g − g_τ), with p, m and b unchanged, and
all four equations keep their form (*checked symbolically*, `gauge_check.py`; `--mutate` exits 1). The choice g(τ) =
∫₀^∞ e^(−s) c(0, τ+s) ds makes c′(0, ·) = 1: the new time is the proper time at the center. The light cone then moves in
x′, and the period does not change. A cut at M harmonics does not commute with this change of θ, which is why the
numbers differ at M ≤ 13 and agree to 1e-13 at M = 21.

### 5.2 Values, digit by digit

At D = ∞ (its `conv_solutions.csv`, `first`, against `data/series_second_build46.csv`): Δ at M = 3, 5, 7, 9, 11, 13, 15,
17, 21 is 1.6186379879340, 1.6451631526132, 1.6438517278910, 1.6438946634262, 1.6438937372902, 1.6438937448506,
1.6438937451384, 1.6438937451250 and 1.6438937451253 there; mine are 1.61863798793392, 1.64516315261325,
1.64385172789105, 1.64389466342631, 1.64389373729014, 1.64389374485073, 1.64389374513836, 1.64389374512507 and
1.64389374512533. The largest difference is 1.3e-13 (M = 13). Its A and ω/ω∞ at M = 21 (2.7192053326, 1.0000000030)
agree with mine (2.7192053326354, 1.0000000029653).

Second zero by raising M from M = 3 (J = 66, its `KNOWN`): A = 3.6619102406, 3.6685430927, 3.6686070589 and ω/ω∞ =
1.1029741827, 1.0977175184, 1.0989768110 at M = 5, 7, 9. Mine: 3.6619102405917, 3.6685430926551, 3.6686070589173 and
1.1029741826964, 1.0977175184939, 1.0989768109454. Its note quotes 1.0989768109 for its own value and 1.0989768110 for
the multiprecision one; mine is between them (the float64 noise is 1e-10).

At finite D the program is reproduced by my solver with `c0const` (c(0, θ) = 1, no light-cone condition), to the digit:

| D | M | J | its Δ | mine with c(0, θ) = 1 | difference |
|---|---|---|---|---|---|
| 100000 … 100 (9 values) | 13 | 44 | 1.6439974948659 … 1.7450264854007 | | at most 3.5e-13 |
| 100 | 9 | 80 | 1.7450287051491 | 1.7450287051489 | 2e-13 |
| 70 | 9 | 80 | 1.7869374097408 | 1.7869374097407 | 6e-14 |
| 50 | 9 | 80 | 1.8416623150947 | 1.8416623150941 | 6e-13 |
| 40 | 9 | 70 / 80 | 1.8885706329841 | 1.8885706329676 | 2e-11 (J differs) |
| 35 | 9 | 70 / 80 | 1.9215684156674 | 1.9215683781009 | 4e-8 (J differs) |
| 30 | 9 | 70 / 80 | 1.9653565497414 | 1.9649549822151 | 4.0e-4 (J differs) |
| 27 | 9 | 80 | 1.9803532979167 | 1.9803532972030 | 7e-10 |
| 24 | 9 | 80 | 1.8120798377776 | 1.9651207143341 | 0.15 (neither is converged) |

So the two programs solve the same model, and the finite-D table of its section 2 is reproduced. What the table means
differs from its text. Against the stored direct rows:

* Its M = 13 errors (−2.7e-10 at D = ∞ to 1e-3, +4e-11 at D = 250, +1.0e-9 at D = 100) are what the restricted model
  gives. The model with c(0, θ) free (mine, M = 13, J = 46) has −3.6e-10, −6.5e-10, −1.2e-9 at D = 1000, 250, 100. The
  restriction changes Δ at D = 100 by +1.95e-6, −8.3e-8, +2.2e-9, −2.7e-11, −5.2e-13, +1.2e-13 at M = 9, 11, 13, 15, 17,
  21 (`c0test`). So it is a gauge in the limit M → ∞ (the converged Δ does not depend on it, to 1e-13), but at M = 9 it
  accounts for 1.95e-6 of the 2.2e-6 error of its D = 100 value, and at M = 13 for 2.2e-9 of 9.7e-10 + 1.2e-9. Its
  sentence "the differences have the size of the harmonics left out" is right as a size at large D and mixes two causes
  at D ≤ 250.
* Its low-D lines (D = 70 at M = 9: 2.6e-6 above the stored value) are the same: 90% of it is the restriction.
* At D = 30 its value (J = 70) is 4e-4 above mine at J = 80 (M = 9 and also M = 15 with c(0, θ) = 1: 1.9649633, which is
  5e-6 from the stored one). At J = 80 the restricted model is less accurate than the model with c(0, θ) free at M = 15
  (5e-6 against 8e-10 at D = 30), so the light-cone condition is not idle at finite J.
* Its D = 27 value (1.98035, "wrong") is the M = 9 value. With M = 15 and c(0, θ) = 1 at J = 80 the value is 2.00060 and
  with c(0, θ) free about 1.9987 by linear interpolation between D = 28 and 26 (1.98641, 2.01095). So the failure at D =
  27 of its run is a failure of M = 9, not of the radius of convergence: the wall for this solver is D about 16 and for
  J = 80 at M = 15 D about 26.

### 5.3 Its sentences, sections 1 to 3

| sentence | verdict |
|---|---|
| Certified theorems keep M harmonics and need each $`S_\nu = 0`$; the weights $`e^{\pi\lvert\nu\rvert\omega/2}`$ grow faster than the harmonics decay (★). | not checked here (about P6_scope.md) |
| At D = ∞ the formal series diverges factorially for a general F and ω. | right: forward recursion from the M = 7 zero with ω changed by 1e-6, 1% or 10% has ratio $`\lvert a_j\rvert/\lvert a_{j+1}\rvert`$ = 0.0125, 0.010 at j = 40, 50, that is 1/(2j) |
| When every multiplier vanishes the series should converge. | numerical evidence: $`R_\xi^2 = 0.07`$ (D = ∞, M = 21), J-stability to 1e-14, stored zeros reproduced |
| The equations at the top of section 1. | right (5.1) |
| The gauge is c = 1 at the center, which does not change Δ. | right at D = ∞ (scale symmetry); at finite n c(0, θ) = 1 is a restriction, harmless as M → ∞, not harmless at M ≤ 13 (5.2) |
| Forward gives the formal series; backward gives $`D_j`$ from $`D_{j+1}`$ with the stated factor. | right; but the factor is only the displayed linear term (section 6) |
| Closed from above by $`D_{J+1} = 0`$ and solved by Newton for all D and ω. | right: it is what `series_second.py` does, with the same results |
| High harmonics help convergence here, where in (★) they hurt. | not shown: Newton converges at M = 21 in 3 to 8 steps from the M−2 solution, and the tail in J is independent of M (section 6), but (★) was not tested |
| The light cone is at u = 1/n up to the gauge. | right for the full model; in the c(0, θ) = 1 model the light cone is not at a fixed u |
| The extra demand is that the series converges beyond the light cone, "which is analyticity at the light cone". | partly wrong: convergence beyond u = 1/n is sufficient for analyticity at the light cone, not necessary (the radius of a function analytic on [0, 1] can be below 1). What is right: the method needs 1/n below the radius, and it fails there (section 4) |
| Table of section 2 (M = 1 zero, first M = 7, second M = 3, second M = 9, Δ at M = 21, the sequence in M). | right, to the digits quoted, as are the third solution at M = 7 (not converged, not rechecked) and the second at M = 5, 7, 9 |
| Table of D = 10⁵ … 100 at M = 13. | right (reproduced to 3.5e-13 with c(0, θ) = 1); the reading of the differences is in 5.2 |
| Controls of `conv.py check`. | not run |
| M = 9, D = 70 differs by 2.6e-6, "the size of the harmonics left out". | the number is right; 90% of it is the c(0, θ) = 1 restriction (5.2) |
| The runs go on smoothly to D = 30, not yet compared with stored values. | right, and compared: D = 30 is 4e-4 off (J = 70); D ≥ 35 is within 4e-8 of the converged value |
| At D = 27 and 24 Newton ends at a small residual on a wrong period; the residual does not show it, so a value counts only when stable in J. | right (the scaled residual of my wrong J = 80 values at D = 22 is 1e-60 while Δ is wrong by 0.05). D = 27 is wrong because of M = 9 (5.2) |
| The radius in u falls with A: 0.07, 0.049, 0.036. | right: 0.07 (M = 21), 0.048–0.049 (second), 0.040 (third) by the root test; the third differs by 10% |
| More powers J are needed, about 2/ρ. | right: J = 34 / 44 / 56–60 for the three, against 2/ρ = 29 / 41 / 56 |
| The scaled system has singular values near $`e^{-1/(2\rho)}`$, so ρ should be close to the radius. | not tested |

## 6. Section 4 of its note, as a skeptic

Notation as in 1.4. $`\mathrm{la}_j(\mu) = 2j+1+i\mu\omega`$, $`\mathrm{lb}_j(\mu) = 2j+2+i\mu\omega`$,
$`m_j = (2j+2)/\mathrm{lb}_j`$, so $`\lvert m_j\rvert \le 1`$. The norm is
$`\lVert z\rVert = \sum_{j,\mu}\lvert z_{j,\mu}\rvert\rho^j e^{s\lvert\mu\rvert}`$. At n = ∞ the two lines are

```math
\mathrm{la}_j\,a_j = (c\star s)_j, \qquad \mathrm{lb}_j\,s_j = (2j+2)\,(c\star a)_{j+1}, \qquad c = c[a] .
```

**The map of the other program.** Eliminate s by the first line, $`S = c^{-1}\star(\mathrm{la}\,a)`$, and divide the
second by $`\mathrm{la}_j\mathrm{lb}_j`$:
$`R_j(a) = (c^{-1}\star(\mathrm{la}\,a))_j/\mathrm{la}_j - 2(j+1)(c\star a)_{j+1}/(\mathrm{la}_j\mathrm{lb}_j)`$ and
$`T = a - R`$. This is its map (`series_second_backward.py` builds $`T' = I - R'`$ exactly by complex step; its entries
agree with the Schur complement of my full Jacobian to 1e-11 at J = 12, 18).

### 6.1 Compact at 1/n = 0? No, as written

Two terms. The displayed one, $`2(j+1)/(\mathrm{la}_j\mathrm{lb}_j)\,a_{j+1}`$, is a weighted backward shift with norm
$`\sup 2(j+1)/(\rho\,\lvert\mathrm{la}_j\mathrm{lb}_j\rvert) \approx 1/(2\rho j)`$ at large j and low μ: small for j ≳
1/ρ, but 2.98 at ρ = 0.05 (j = 1, μ = 1). The other,
$`(c^{-1}\star(\mathrm{la}\,a))_j/\mathrm{la}_j = \sum_k (c^{-1})_k\,(\mathrm{la}_{j-k}/\mathrm{la}_j)\,a_{j-k}`$, has
$`\mathrm{la}_{j-k}/\mathrm{la}_j \to 1`$ at fixed k: it tends to the multiplication by $`c^{-1}`$. The factor
$`\mathrm{la}`$ that the quasilinear term $`c\,\xi y_\xi`$ puts into S is divided out only for the target index, so the
gain $`1/\mathrm{la}`$ of the diagonal is spent. Hence

```math
T'_{\text{tail}} \;\to\; 1 - c^{-1}\star \quad (j\to\infty), \qquad \text{norm } \lVert c^{-1}-1\rVert_{\rho,s} > 0 .
```

A bounded multiplication is not compact (counterexample: the unit vectors $`e_{j,\mu}`$, j → ∞, are mapped to vectors
that do not tend to 0). Numbers (`series_second_backward.py`, `series_second_pair.py`): $`\lVert c^{-1}-1\rVert`$ =
0.22, 0.54, 1.18 at ρ = 0.02, 0.035, 0.05 (s = 0, M = 7). The tail norm of $`T'`$ at M = 7, J = 130 (outside the block j
≤ jb, all μ):

| ρ | jb = 8 | 16 | 24 | 32 | 40 | 60 | 80 | 100 | limit (fit $`a+b/jb`$) | $`\lVert c^{-1}-1\rVert`$ |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.020 | 3.06 | 1.79 | 1.30 | 1.04 | 0.88 | 0.66 | 0.55 | 0.48 | 0.21 | 0.22 |
| 0.035 | 2.22 | 1.43 | 1.13 | 0.97 | 0.88 | 0.75 | 0.69 | 0.65 | 0.50 | 0.54 |
| 0.050 | 2.34 | 1.69 | 1.46 | 1.35 | 1.28 | 1.20 | 1.16 | 1.13 | 1.08 | 1.18 |

The limit is the norm of the multiplier. At M = 21, J = 46, s = 0 the tail (blocks with μ ≤ 9 or 21, which gives the
same number) is 0.88 (ρ = 0.020) and 0.87 (ρ = 0.035) at jb = 40, the same as at M = 7: it does not depend on M. With s
= 0.35 it is 0.98 and 1.08. The tail inside the truncation falls below 1/2 only at jb = 44 of J = 46 (0.63, 0.40), which
is an end effect of the truncation (two powers left).

### 6.2 What is true, and the repair

* **Tail below 1/2 without compactness.** $`T'_{\text{tail}}`$ has norm about
  $`\lVert c^{-1}-1\rVert_\rho + 1/(\rho\,j)\cdot\text{const}`$, so it is below 1/2 for ρ ≲ 0.03 and a block j ≥ j*, j*
  ≈ 100 at ρ = 0.02 (the table), with $`\lvert\mu\rvert \le 9`$ (at jb = 40 the blocks μ ≤ 9 and μ ≤ 21 give the same
  tail, μ ≤ 5 gives 1.2). For ρ ≥ 0.035 no block works. This is enough for a Newton–Kantorovich step on the tail, but
  the statement "compact" must become "the tail has norm ≈ ‖c⁻¹ − 1‖ < 1/2 for ρ ≲ 0.03".
* **Compact form.** Do not eliminate s. Take the pair (a, s) with $`a = (1/\mathrm{la})(c\star s)`$,
  $`s = m\,(c\star a)_{+1}`$ and the norm
  $`\sum(\lvert a_{j,\mu}\rvert\rho^j + \tau_j\lvert s_{j,\mu}\rvert\rho^{j+1})e^{s\lvert\mu\rvert}`$,
  $`\tau_j = (\rho(2j+2))^{-1/2}`$. Then the linear part of the Jacobian has every column sum at most

  ```math
  \lVert c\rVert_{\rho,s}\,/\sqrt{\rho\,(2j'+1)}, \qquad \lVert c\rVert_{\rho,s} = \sum_k \lVert c_k\rVert_s\rho^k ,
  ```

  (the $`a\leftarrow s`$ block has norm $`\le \lVert c\rVert/(\rho\tau_{j'}\lvert\mathrm{la}\rvert)`$, the
  $`s\leftarrow a`$ block $`\le \tau\lVert c\rVert`$, both $`\le \lVert c\rVert/\sqrt{\rho(2j'+1)}`$). It tends to 0
  with $`j'`$, uniformly in μ: compact, with the tail $`\sim j^{-1/2}`$, and < 1/2 for
  $`j' > 2\lVert c\rVert^2/\rho - 1/2`$. With $`\lVert c\rVert = 1.456`$ at ρ = 0.035 that is j′ > 121. The computed
  tail (M = 7, J = 130, ρ = 0.035): 1.75, 1.30, 1.08, 0.94, 0.84, 0.69, 0.60, 0.53, 0.49 at jb = 8, 16, 24, 32, 40, 60,
  80, 100, 120; at ρ = 0.02 (‖c‖ = 1.2, predicted 144) 0.54 at jb = 120. At M = 21, J = 46: 1.76, 1.30, 1.08, 0.94, 0.84
  at jb = 8…40 (the same, to 1%, as M = 7). The terms that vary c with a are small at large j′ (a factor 1/(2i) from
  $`\xi c_\xi = c\eta`$).
* **The answer to "which block makes it below 1/2" at M = 21, J = 46.** None inside the truncation, in either form
  (smallest 0.84–0.87 at jb = 40). The block needed is j ≈ 100 (the map of the other program, ρ = 0.02) or j ≈ 120 (pair
  form, ρ = 0.035), harmonics up to 9, so the finite-block computation needs J of 150 or more, not 46. The coefficients
  at that J are of order $`R^{-2J}`$ = 1e170 unless the scaled units of 1.3 are used.

### 6.3 Do the 1/n terms change it by $`O(1/(n\rho))`$? Yes, with a constant of about 2.3

The first line becomes $`a_j = (1+\varepsilon(2j+1))\,\mathrm{la}_j^{-1}[\dots]`$. The factor
$`(1+\varepsilon(2j+1))/\mathrm{la}_j(\mu)`$ tends to ε instead of 0 at large j: it does not gain a power of j. The
change of the displayed term is bounded by

```math
\sup_{j,\mu}\frac{2(j+1)}{\rho}\frac{\varepsilon(2j+1)}{\lvert\mathrm{la}_j\mathrm{lb}_j\rvert} \le \varepsilon/\rho ,
```

and the couplings add the same factor times $`\lVert c\rVert`$-sums. Measured (`series_second_tails_d.py`, M = 15, J =
46, ρ = 0.035, s = 0, model of the other program, norm over the whole truncated space):
$`\lVert T'_D - T'_\infty\rVert`$ = 0.12, 0.39, 0.72, 1.01, 1.38, 1.69 at D = 1000, 250, 100, 70, 50, 40, that is 4.2,
3.4, 2.5, 2.4, 2.3, 2.3 times $`\varepsilon/\rho`$. So the claim is right in form, and the constant is 2.3, not 1: the
perturbation is below 1/2 only for $`n\rho > 4.6`$, n > 130 at ρ = 0.035 and n > 230 at ρ = 0.02, which is D > 130 to
230, not "dimensions that are computed directly" (D ≤ 260 directly; the series method itself, section 4, works down to D
= 20). The implicit-function step as sketched covers D ≳ 150, the numerics reach D ≈ 20 to 28 (J = 80 to 160) by
continuation in D, and the wall is where $`n R_\xi^2 \approx 1`$, D ≈ 16. The $`1/(n\rho)`$ scale and the numerical wall
agree (ρ ≲ R² = 0.07 gives n ≳ 14); the constants differ by a factor 10.

### 6.4 Is the quasilinear term harmless? Yes for derivative loss, no for compactness

Its coefficient in the second line is $`(2(j+1-i)+1) + (2i-1) = 2j+2`$ on $`g_i a_{j+1-i}`$ in total and each part is
non-negative, so after division by $`\mathrm{lb}_j`$ the factor is $`\le 1`$: nothing is lost. But in the map of the
other program it is the reason the c-terms are not compact (6.1); in the pair form it is harmless.

### 6.5 Verdict on section 4

Sound with a repair. (1) "Compact" is false for the map $`T = a - R`$ with s eliminated; the tail tends to
$`\lVert c^{-1}-1\rVert_\rho`$, which is below 1/2 only for ρ ≲ 0.03; the pair form is compact with the explicit bound
$`\lVert c\rVert_\rho/\sqrt{\rho(2j+1)}`$. (2) The block needed is j ≈ 100 to 120 and harmonics ≤ 9 at M = 21, J = 46's
solution, which is outside the J = 46 truncation. (3) The 1/n step is
$`O(1/(n\rho))$ with constant 2.3, which gives D ≳ 150, not the whole range. (4) Nothing here is an interval bound;
the numbers are float64 norms of the truncated Jacobian, and the tails over $`j > J`$
and $`\lvert\mu\rvert > M`$ are not included (they add to the tail). Its own list of what is not shown stands.

## 7. What is not done, and the limits

* No interval arithmetic; every ± is float64 noise or a spread over J, not an enclosure.
* The fourth excited zero is not reproduced. The third is reproduced to 5e-8 only.
* The wall near D = 16 is not reached: float64 Newton stops converging below D = 22 at J = 160 (conditioning), and a run
  at J = 240 was killed after the ramp took more than an hour. The estimate D ≈ 16 is from the radius, not from a failed
  run.
* The tails over j > J and |μ| > M are not part of the norms of section 6. The block sizes quoted there (j ≈ 100 to 120)
  are extrapolations of the computed tails in J = 130 (M = 7) to jb = 100 and 120.
* The tail of the 1/n argument (the constant 2.3) is measured for the model with c(0, θ) = 1 at M = 15, J = 46, ρ =
  0.035.
* The solver was not run at D < 15 and not for ω other than the selected one beyond the basin runs of section 3.
