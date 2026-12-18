# The scalar ℓ-multiplet in D dimensions: critical solutions and γ

This page computes the discretely self-similar (DSS) critical solution of a massless scalar ℓ-multiplet in D = n + 2
dimensions, with the periodic boundary-value method of the main solver, and follows Δ and γ = 1/λ in D. The question
is the one raised in [GAMMA.md](../GAMMA.md) and [STRUCTURE.md](STRUCTURE.md): for the ℓ = 0 scalar, γ → 1/2 because
the D = ∞ inner problem has an exact s-translation (λ = 2); a centrifugal term ∝ n/r², which is ∝ 1/s in inner
variables, breaks it. Does γ(D) of the ℓ = 1 multiplet still tend to 1/2?

Contents

- [1. Model and equations](#1-model-and-equations)
- [2. Boundary conditions and symmetry](#2-boundary-conditions-and-symmetry)
- [3. Numerical method](#3-numerical-method)
- [4. Validation](#4-validation)
- [5. D = 4: comparison with Olabarrieta et al.](#5-d--4-comparison-with-olabarrieta-et-al)
- [6. ℓ = 1 across D](#6-ℓ--1-across-d)
- [7. Extrapolation to D = ∞](#7-extrapolation-to-d--)
- [8. ℓ = 2](#8-ℓ--2)
- [9. Open issues](#9-open-issues)
- [10. Scripts and data](#10-scripts-and-data)

## 1. Model and equations

Take real massless scalars $`\phi_m = \psi(t,r)\,Y_m`$, where the $`Y_m`$ are real degree-ℓ harmonics on $`S^n`$ normalised so
that $`\sum_m Y_m^2 = 1`$; then $`\sum_m \nabla Y_m\cdot\nabla Y_m`$ is proportional to the sphere metric and the summed
stress tensor is spherically symmetric. With the main solver's normalisation, $`G_{ab} = 2n\sum_m\big(\partial_a\phi_m\partial_b\phi_m - \tfrac12 g_{ab}(\partial\phi_m)^2\big)`$,
ℓ = 0 is the single field Y = 1 and reproduces [`solver/dss.py`](../solver/dss.py) exactly. In polar-areal gauge,
$`ds^2 = -\alpha^2dt^2 + a^2dr^2 + r^2d\Omega_n^2`$, with $`\Phi = \psi_r`$, $`\Pi = (a/\alpha)\psi_t`$, c = α/a and

```math
L = \ell(\ell + n - 1),
```

the field equations are

```math
\frac{a_r}{a} = r(\Phi^2+\Pi^2) + \frac{L a^2\psi^2}{r} + \frac{(n-1)(1-a^2)}{2r}, \qquad
\frac{\alpha_r}{\alpha} = r(\Phi^2+\Pi^2) - \frac{L a^2\psi^2}{r} + \frac{(n-1)(a^2-1)}{2r},
```
```math
\partial_t\Phi = \partial_r(c\,\Pi), \qquad \partial_t\Pi = r^{-n}\partial_r\big(r^n c\,\Phi\big) - \frac{L\,\alpha a\,\psi}{r^2}, \qquad \psi_t = c\,\Pi .
```

In the self-similar variables of the solver, τ = −ln(−t), x = r/(−t), p = r(Φ + Π), m = r(Φ − Π), and with ψ itself
as a fifth field:

```math
x a_x = \tfrac{a}{2}\big[p^2+m^2 + 2La^2\psi^2 + (n-1)(1-a^2)\big], \qquad
x c_x = c\big[(n-1)(a^2-1) - 2La^2\psi^2\big], \qquad x\psi_x = \tfrac12(p+m),
```
```math
p_\tau + (x-c)\,p_x = c_x p - \frac{cp}{x} + \frac{nc\,(p+m)}{2x} - \frac{L c a^2\psi}{x}, \qquad
m_\tau + (x+c)\,m_x = -c_x m + \frac{cm}{x} - \frac{nc\,(p+m)}{2x} + \frac{L c a^2\psi}{x} .
```

**Checks** ([`solver/matter/ell_equations.py`](../solver/matter/ell_equations.py), sympy, all residuals 0):

- the Einstein tensor of the metric and the stress tensor of explicit harmonic multiplets, for (n, ℓ) = (2, 1),
  (2, 2), (3, 1), (3, 2), (4, 1): tt, rr and tr components give the constraints above and $`a_t = 2r\alpha\Phi\Pi`$, the
  mixed and off-diagonal angular components of the summed stress tensor vanish, and $`\Box\phi_m = 0`$ is the Π equation
  with L = ℓ(ℓ + n − 1);
- the self-similar equations follow from the (t, r) ones, and at L = 0 they are the solver's;
- at n = 2 they are Eqs. (15)–(18) of Olabarrieta, Ventrella, Choptuik and Unruh, PRD 76, 124014 (2007)
  ([arXiv:0708.0513](https://arxiv.org/abs/0708.0513)), with $`\psi = \sqrt{(2\ell+1)/2}\;\psi_{\rm OVCU}`$;
- with ψ = r^ℓ χ, in flat space the ℓ-mode operator in D dimensions is the radial operator in D + 2ℓ dimensions, and
  the χ-form equations used by the evolution code ([`ell_collapse.py`](../solver/matter/ell_collapse.py)) follow from the
  equations above.

The same equations were derived independently in [STRUCTURE.md](STRUCTURE.md) (§2), which agrees term by term.

## 2. Boundary conditions and symmetry

- **Centre.** The regular solution has ψ ≈ q(τ) x^ℓ and p ≈ m ≈ ℓ q x^ℓ. In the centre series the order-k system for
  $`(P_k, M_k)`$, after eliminating $`\Psi_k = (P_k+M_k)/(2k)`$, has determinant $`-c_0^2(k-1)(k-\ell)(k+\ell+n-1)/k`$ (sympy).
  At k = ℓ the null vector is $`P_\ell = M_\ell`$: the free data are q(τ) and c₀(τ) = c(τ, 0), as for ℓ = 0 (p₁, c₀).
  Orders below ℓ vanish; the root k = 1 for ℓ ≥ 2 would carry Π(τ, 0) ≠ 0, which the constraint below forbids.
- **The ψ constraint.** $`K = \psi_\tau + \tfrac12(p+m) - c\,(p-m)/(2x)`$ is ψ_t = cΠ in self-similar form. It is
  x-independent by the equations (sympy) and vanishes in the centre series. At the horizon it reads K = ψ_τ + m, so
  ψ(τ, 1) is a third free horizon datum (with m and a), and the matching of ψ at the last node enforces K = 0
  everywhere: unknowns and conditions balance. For ℓ = 0, ψ(τ, 0) is fixed by K = 0 at the centre and ψ decouples.
- **Horizon** (x = 1, c = 1): the p equation degenerates and regularity gives
  $`p_\tau + (1 - c_x(1) - n/2)\,p = \tfrac n2 m - La^2\psi`$, with $`c_x(1) = (n-1)(a^2-1) - 2La^2\psi^2`$ (sympy).
- **Symmetry.** The equations are invariant under (p, m, ψ) → −(p, m, ψ), so the ansatz p, m, ψ odd and a, c even
  under τ → τ + Δ/2 is consistent. The near-critical evolutions show it (the centre value of ψ changes sign every
  half period, with equal spacing in ln(T* − T)), and every solution below was found with it.

## 3. Numerical method

[`solver/matter/dss_ell.py`](../solver/matter/dss_ell.py), class `DSSEll(DSSSpec)`: the main solver's dealiased Fourier
discretisation in τ (harmonics up to k_c, N ≥ 3k_c points), multiple shooting in x with 12 interior nodes
(0.02 … 0.9), RK4, centre and horizon Taylor series generated order by order (the horizon series in the fast O(K²)
form of `solver/fast.py`), now with five fields and parities (odd, odd, even, even, odd). Changes relative to the ℓ = 0
solver:

- **Every derivative by complex step**: the Jacobian, ∂F/∂n (the continuation tangent) and the growth-mode matrix
  M(λ) are exact to rounding.
- **RK step counts from the stiffness of the actual solution.** The transport terms have rates $`k_c\omega/|x \mp c|`$;
  for ℓ ≥ 1 the centre lapse c(τ, 0) dips far below the ℓ = 0 values (to 0.068 at D = 4), and the ℓ = 0 rule (step ∝ 1/ω
  only) under-resolves the centre. Each segment's count is fixed from max $`k_c\omega/|x-c|`$ along it (times x in
  ln x, times 1 − x in ln(1 − x)) with target hλ ≤ κ, frozen while Newton iterates.
- **The ψ constraint as a resolution diagnostic.** K is not imposed; its size on the converged solution, relative to
  max |p|, measures τ-truncation and integration error. It exposed the first problem below.
- **Initial guess from evolution** ([`ell_collapse.py`](../solver/matter/ell_collapse.py),
  [`ell_bisect.py`](../solver/matter/ell_bisect.py), [`ell_guess.py`](../solver/matter/ell_guess.py)): the project's
  ℓ = 0 collapse code adapted to χ = ψ/r^ℓ, evolved in central proper time (α(t, 0) = 1) because the lapse collapses
  strongly; bisection on the amplitude of a Gaussian shell; the self-similarity horizon is the periodic orbit of
  dx_c/dτ_c = x_c − c_c in central-time similarity variables, found as the fixed point of the one-period map; one
  period of slices is Fourier-fitted onto the BVP unknowns.
- **Continuation in D** ([`ell_march.py`](../solver/matter/ell_march.py)): tangent predictor dz/dD = −J⁻¹∂F/∂n with a
  quadratic term from the previous point, adaptive steps landing on target D; Levenberg–Marquardt with one SVD per
  Jacobian. Above D = 8 the LM steps use weighted damping: each step minimises the linearised residual plus
  μ² times the (k/k_c)⁴-weighted step, with μ = 10⁻⁷ σ_max, so the near-null high harmonics of the centre datum (the
  "junk" directions of [solver/notes.md](../solver/notes.md)) are not moved, while the iteration still converges to an
  exact zero of F (no bias). The tangent is solved with the same weighting. RK step counts are re-frozen during the
  iteration only if one changes by more than 15% (each change moves the discrete residual by ~10⁻⁸).
- **Growth rate**: λ is the real root of det M(λ), bracketed around the value extrapolated from neighbouring D and
  refined by brentq; γ = 1/λ is the exponent of the black-hole radius (in D = 4 also the mass exponent; in D dimensions
  the mass exponent is (D − 3)γ).

## 4. Validation

**ℓ = 0 reproduces the main solver** ([`ell_validate.py`](../solver/matter/ell_validate.py),
`data/ell0_validation.jsonl`). The stored 4-field solutions are converted (ψ = 0, which decouples at L = 0) and
re-solved by `DSSEll` on the same layout (x_K = 0.6 long horizon series, frozen RK steps):

| D | k_c | Δ, DSSEll | Δ, stored solution | λ, DSSEll | λ, stored |
|---|---|---|---|---|---|
| 4 | 39 | 3.4454554891937152 | 3.4454554891937237 | 2.6740837626423 | 2.6740837626424 |
| 8 | 23 | 2.7117900432302107 | 2.7117900432302644 | 2.2385567932663 | 2.2385–2.2390 (notes.md) |

The agreement is to rounding (≤ 9×10⁻¹⁴). The k_c = 39 value at D = 4 lies 3×10⁻⁶ above the accepted
3.445452402(3) (Martín-García & Gundlach 2003); that is the stored solution's own τ truncation (k_c = 47 gives
3.44545268), not a difference between the codes. γ = 1/λ = 0.373960 at D = 4.

**The ψ constraint as a check.** On every ℓ ≥ 1 solution, K is x-independent to rounding from the first node out, as
the analysis requires; its size is a resolution measure (table in §5).

## 5. D = 4: comparison with Olabarrieta et al.

**Reference values.** Olabarrieta, Ventrella, Choptuik and Unruh, PRD 76, 124014 (2007), Table III (checked against
[arXiv:0708.0513](https://arxiv.org/abs/0708.0513)): Δ₁ = 0.460 ± 0.002, γ₁ = 0.119 ± 0.001, Δ₂ = 0.119 ± 0.003,
γ₂ = 0.0453 ± 0.0002, with Δ measured in central proper time (the same invariant period as ours) and error bars from
the spread over six initial-data families. Their γ is the mass exponent, which in D = 4 equals our radius exponent.

**Evolution** (ℓ = 1, Gaussian shell in χ, central slicing, dx = 6×10⁻⁴; `data/bisect_n2_l1_dx0.0006.jsonl`). Bisection
to a relative bracket of 8×10⁻¹³ gives 8 consecutive zero-crossing triples of ψ's centre value with
Δ = 0.4594 and T* = 7.6493 (central proper time), and subcritical runs whose peak 2m/r converges to 0.688. One caveat
found on the way: the ℓ = 0 code's black-hole flag (max 2m/r ≥ 0.95) and its time normalised at r_max are both wrong
here. The flag trips before a horizon forms, so a bisection on it tunes to a different threshold, and the lapse
collapses so far that central proper time barely advances in outer time.

**BVP** (`data/l1_D4_kc*.jsonl`), from that guess, with the ψ constraint as the resolution measure:

| k_c | Δ | ψ-constraint |
|---|---|---|
| 11 | 0.46077 | 0.26 |
| 23 | 0.4598654552 | 1.5×10⁻² |
| 31 | 0.4598612002 | 1.7×10⁻³ |
| 39 | 0.4598611019 | 2.0×10⁻⁴ |

The k_c = 11 solution satisfies its discrete equations to 10⁻¹⁵ and is still wrong by 10⁻³ in Δ: the centre lapse
c(τ, 0) dips to 0.068 once per half period, the centre data carry (q_τ + q)/c₀, and their τ spectrum falls only like
$`e^{-0.3k}`$. The constraint is what showed it. The differences shrink by a factor of ~40 from k_c = 31 to 39, so

```math
\Delta_{\ell=1}(D=4) = 0.4598611 \pm 3\times10^{-7}
```

(the error bar is dominated by the RK step size, estimated at D = 8 from κ = 0.5 against κ = 1).
The growth rate, converged in k_c (#811), is λ = 8.410158 at k_c = 47 on the table's settings (κ = 0.7, horizon
series from u = 0.04, 30 terms), i.e.

```math
\gamma_{\ell=1}(D=4) = 0.1189038 ,
```

found by bracketing det M(λ) around the published value (a full scan over [0.3, 20] was started and lost to a time
limit); the gauge rate is 0.895. From k_c 39 to 47, λ moves by 1.6×10⁻⁷. Changing the settings to κ = 0.5, u = 0.01
and 16 terms moves it by 6×10⁻¹⁰. At k_c = 23, the least resolved of all points (constraint 1.5%), λ was 8.410420
(γ = 0.118900), 2.6×10⁻⁴ above the converged value. Both numbers agree with Olabarrieta et al.
within their error bars.

## 6. ℓ = 1 across D

**Continuation.** From D = 4 the solution changes fast: ‖dz/dD‖ = 18 against ‖z‖ ≈ 10, and dΔ/dD = +0.50. A first
pass at k_c = 15 (steps 0.02 → 0.3; `data/march_l1_kc15.jsonl`) reached D = 9.3, but its ψ-constraint grew from
8×10⁻⁴ (D = 6) to 5×10⁻² (D = 9.3) as the centre data's high harmonics drifted (|q₁₁| = 0.15 > |q₃| at D = 9): the
"junk" of [solver/notes.md](../solver/notes.md), here a k_c = 15 truncation artefact. All values below are k_c = 23,
re-solved from those points (D ≤ 8) or continued at k_c = 23 (D ≥ 8; `data/march_l1_kc23m.jsonl`), with κ = 0.7,
horizon series from u = 0.04 (30 terms), every point converged to the residual shown. The D = 4 row is the k_c = 47
solution on these settings (#811). The D = 5 row is the exception: its stored residual is recovered only with κ = 0.5
and the horizon series from u = 0.01 (16 terms) (#810).

| D | n | Δ | λ = 1/γ | γ | (D − 3)γ | abs(F) | ψ-constraint |
|---|---|---|---|---|---|---|---|
| 4 | 2 | 0.4598611 | 8.410158 | 0.118904 | 0.118904 | 2×10⁻¹⁵ | 3×10⁻⁵ (k_c 47) |
| 5 | 3 | 0.7833439 | 4.640174 | 0.215509 | 0.431018 | 2×10⁻¹⁵ | 3×10⁻⁴ |
| 6 | 4 | 0.9115281 | 3.765555 | 0.265565 | 0.796695 | 7×10⁻¹³ | 2×10⁻⁵ |
| 7 | 5 | 0.9639878 | 3.381429 | 0.295733 | 1.182932 | 3×10⁻¹³ | 2×10⁻⁵ |
| 8 | 6 | 0.9837905 | 3.162529 | 0.316203 | 1.581013 | 1×10⁻¹² | 2×10⁻⁶ |
| 9 | 7 | 0.988205 | 3.018537 | 0.331286 | 1.987718 | 1×10⁻¹¹ | 2×10⁻⁶ |

Additional Δ points from the k_c = 23 continuation: Δ(8.15) = 0.9851763, Δ(8.375) = 0.9867067, Δ(8.7125) = 0.9879556,
Δ(9.05) = 0.9881824. (D − 3)γ is the mass exponent. Data: `data/l1_kc23r.jsonl`, `data/l1_D4_kc*.jsonl`,
`data/l1_kc23_gamma.jsonl`; table from [`ell_table.py`](../solver/matter/ell_table.py). A k_c = 23 continuation past
D = 9 (`data/march_l1kc23hi.jsonl`, D 9.05 to 10.5) and its solution at D = 10 in `data/ell_gamma.jsonl` (κ = 0.7,
Δ = 0.9849793, λ = 2.914966, abs(F) 1.4×10⁻¹³) are **not converged in k_c at this table's accuracy**, and are left out
(#660, raw `I660-mac/`). At D = 10, re-solved from the same state (κ = 0.7, horizon series from u = 0.04, 30 terms):

| k_c | Δ | λ | abs(F) | ψ-constraint |
|---|---|---|---|---|
| 23 | 0.9849793 | 2.914966 | 6×10⁻¹⁴ | 8×10⁻⁵ |
| 31 | 0.9849767 | 2.914953 | 2×10⁻¹² | 2×10⁻⁶ |
| 39 | 0.9849760 | 2.914949 | 2×10⁻¹² | 2×10⁻⁷ |

From k_c 23 to 31, Δ moves by 2.7×10⁻⁶ and λ by 1.3×10⁻⁵, against the 1×10⁻⁶ and 3×10⁻⁶ this table claims (the bar of
#660, set before the run). From 31 to 39 the changes are about a quarter of that, 7×10⁻⁷ and 3.5×10⁻⁶, so the
truncation converges, but k_c 23 is too low at D = 10. abs(dΔ/dF) is 1.4×10⁶ at every k_c. A rerun of the march
reproduces its Δ to 3×10⁻⁹ but not its ψ-constraint (8×10⁻⁵ against the stored 1.4×10⁻⁵ at D = 10), so at k_c 23 near
D = 10 the constraint is not a stable diagnostic. The march's points beyond D = 10, where the constraint reaches
1.9×10⁻⁴ and the march stopped, are not checked.

**The table's convergence in k_c (#810, raw `I810-mac/`).** Each row was re-solved from its stored state at k_c 23, 31
and 39 (its own settings, tol 10⁻¹³) and tested against #660's bars, 1×10⁻⁶ in Δ and 3×10⁻⁶ in λ. The bar applies to
the change from the row's k_c to the next, and the change after must be smaller:

| D | Δ: 23 → 31 | 31 → 39 | λ: 23 → 31 | 31 → 39 | ψ-constraint at 23 / 31 / 39 | the row's values |
|---|---|---|---|---|---|---|
| 4 | −4.3×10⁻⁶ | −9.8×10⁻⁸ | **−2.6×10⁻⁴** | −6.5×10⁻⁶ | 2×10⁻² / 2×10⁻³ / 2×10⁻⁴ | regenerated at k_c 47 (#811): 39 → 47 moves λ by −1.6×10⁻⁷ and Δ by −2×10⁻⁹; converged |
| 5 | −9×10⁻⁹ | +7×10⁻¹⁰ | −5.5×10⁻⁷ | −5.5×10⁻⁹ | 3×10⁻⁴ / 1.5×10⁻⁵ / 7×10⁻⁷ | converged |
| 6 | +6.8×10⁻⁸ | — | −2.6×10⁻⁷ | — | 2×10⁻⁵ / 3×10⁻⁷ / — | within the bar (k_c 39 not run) |
| 7 | +1.7×10⁻⁷ | +4.5×10⁻⁸ | −5.6×10⁻⁷ | −1.5×10⁻⁷ | 2×10⁻⁵ / 1.4×10⁻⁷ / 4×10⁻⁸ | converged |
| 8 | +3.6×10⁻⁷ | +9.7×10⁻⁸ | −8.4×10⁻⁷ | −2.3×10⁻⁷ | 2×10⁻⁶ / 2×10⁻⁷ / 9×10⁻⁸ | converged |
| 9 | −5.7×10⁻⁷ | −1.5×10⁻⁷ | +2.6×10⁻⁶ | +6.7×10⁻⁷ | 2×10⁻⁶ / 3×10⁻⁷ / 1.2×10⁻⁷ | converged (λ at 0.86 of its bar) |

#810 found every tabulated value converged in k_c to the table's accuracy except λ at D = 4, with γ and (D − 3)γ
there, whose k_c 23 value was 2.6×10⁻⁴ above the k_c 39 one. #811 replaced that row by the k_c 47 solution on the
table's settings, whose λ is 1.6×10⁻⁷ from k_c 39's (bar 3×10⁻⁶), so every value of the table is now converged in k_c.
The ψ-constraint falls with k_c at every D, and the table's states give back their stored constraint on re-solve.

#660's stored and rerun constraints differ because the converged states at k_c 23 near D = 10 are not isolated. The
Jacobian there has four near-null directions, with singular values 2×10⁻¹² to 1×10⁻¹¹ against 5.5. Along each, Newton
re-converges to abs(F) ≈ 6×10⁻¹⁴ at states whose constraint differs by 1–3×10⁻⁵ while Δ moves by less than 10⁻⁹. The
strongest direction returns to the start (`ell_constraint_dirs.py --resolve`).

**Accuracy.** τ truncation: k_c 23 → 31 changes Δ by 9×10⁻⁹ to 5.7×10⁻⁷ and λ by 2.6×10⁻⁷ to 2.6×10⁻⁶ at D = 5–9,
by 2.7×10⁻⁶ and 1.3×10⁻⁵ at D = 10, and λ by 2.6×10⁻⁴ at D = 4 (the table above). RK steps: at D = 8, κ = 1 → 0.5
moves Δ by 3.4×10⁻⁶ (∝ κ⁴), so κ = 0.7 carries ~1×10⁻⁶; horizon start u = 0.01 → 0.04 moves it by 4×10⁻⁷
(`data/ell_tests.jsonl`). Selection: see below; at D = 9 it adds ~4×10⁻⁶ to Δ. So Δ is good to ~1×10⁻⁶ for
D = 5–8 and ~5×10⁻⁶ at D = 9; λ to ~10⁻⁶ relative (the RK error of λ was not measured separately).

**How the solution changes with D.** Δ rises steeply from D = 4, has a maximum Δ ≈ 0.98821 near D ≈ 9.0, and then
decreases (dΔ/dD ≈ −4×10⁻⁴ at D = 9.05). γ rises monotonically, 0.119 → 0.331. The centre lapse dip relaxes,
min c(τ, 0) = 0.068, 0.25, 0.40, 0.46 at D = 4, 6, 8, 9, and with it the τ spectrum narrows: the ψ-constraint at fixed
k_c falls by two orders of magnitude from D = 4 to 8. The gauge rate (horizon relabelling) falls slowly, 0.895 → 0.826,
far from λ. At D = 5 a scan of det M(λ) over [1, 12] (k_c = 15) finds exactly one real root, λ = 4.6403, the one
followed here; at the other D the root was followed by bracketing around its extrapolation, so further real roots
were not searched for there, and complex roots were never searched for.

**The selection weakens fast, and stops the double-precision continuation at D ≈ 9.** The sensitivity of Δ to the
residual, abs(dΔ/dF) = ‖J⁻ᵀe_Δ‖, is 1.0×10⁵ (D = 8.15), 1.5×10⁵ (8.375), 2.5×10⁵ (8.71), 3.8×10⁵ (9.0), i.e. ×~5
per unit D. For the ℓ = 0 scalar the same quantity is ~10² at D = 8 and 2×10⁵ only at D = 21
([solver/notes.md](../solver/notes.md)). Re-solving the D = 9 point from abs(F) = 5.5×10⁻¹¹ to 9.7×10⁻¹² moved Δ by
1.8×10⁻⁵, as that sensitivity predicts. Past D = 9 the Newton basin becomes tiny along the weak directions
(σ_min/σ_max ≈ 2×10⁻¹² of the Jacobian): a tangent step of 0.2 stalls at abs(F) = 1.6×10⁻⁹ off the branch, a step of
0.05 still converges to 4×10⁻¹⁵ (`data/ell_tests.jsonl`). Continuing would cost ~2 h per unit of D at this rate and
then hit the same wall as the ℓ = 0 scalar at D ≈ 26 (rounding against selection), much earlier. Both facts fit
[STRUCTURE.md](STRUCTURE.md): for ℓ ≥ 1, gravity at x = O(1) is O(n^(−ℓ−1)) instead of O(1/n), so the beyond-all-orders
selection is weaker at a given D.

**Past D = 17: the mode matrix's singular-value ladder (#1025, raw `I1025-mac/`, numerical evidence).** #1025 continued
the branch to D ≈ 19.5 (`ell_leap.py`) and took λ₁ from the sign changes of det M(λ) (`ell_refine.py`, M =
`DSSEll.mode_matrix`). Past D = 17 at k_c 55–63 that sign is noise, and λ₁ is established only to D = 17. The cause is a
ladder in M's small singular values:

- **The ladder.** At D = 13, k_c 31 the singular values below 3×10⁻⁹ σ_max come in pairs. At λ₁ − 0.01 the pair means
  are 9.8×10⁻¹⁴, 4.1×10⁻¹³, 1.2×10⁻¹², 2.7×10⁻¹², 5.0×10⁻¹², 8.9×10⁻¹², 1.6×10⁻¹¹, 3.3×10⁻¹¹, 7.1×10⁻¹¹, 1.8×10⁻¹⁰,
  5.2×10⁻¹⁰ and 2.0×10⁻⁹ of σ_max, and further pairs lie above. Neighbouring pairs differ by a factor of 1.8–4.2, and
  they barely move with λ (`svdiso_control_note.log`).
- **What the ladder is.** At k_c 55, D = 17 the 34 directions below 10⁻¹⁵ σ_max take 99.3% of their input weight from
  the centre block's free data, and their output lies in the last two shooting blocks, half in each (`floormap.log`).
  They are modes regular at the centre that decay outward and reach the outer conditions only at the size of their
  singular value. The count grows with k_c and D: 4 values below 10⁻¹² σ_max at k_c 31, D = 13; 48 at k_c 55, D = 17;
  54–56 at k_c 63, D = 16.5–17.5, the smallest at 10⁻¹⁷–10⁻²⁰. Whether these deeper floors are also paired was not
  checked.
- **λ₁'s zero sits at the bottom of the ladder.** At D = 13, λ₁'s own singular value falls with a slope of about
  2.5×10⁻⁶ σ_max per unit λ: 7.8×10⁻⁸, 2.5×10⁻⁸, 6.9×10⁻⁹ and 2.7×10⁻⁹ at λ₁ + 0.03, 0.01, 0.003 and 0.001. On its way
  down it passes through the ladder and splits each pair; at each crossing its singular vector shares weight with the
  partner (overlaps 0.88 and 0.47). Near the root the value that goes to zero is the ladder's bottom member: 6.2×10⁻¹⁴,
  2.4×10⁻¹⁴ and 4.8×10⁻¹⁵ at λ₁ − 10⁻⁵, −3×10⁻⁶ and −10⁻⁶, and 5.7×10⁻¹⁵ at λ₁, while its partner rises to 2.7×10⁻¹³.
  So det M changes sign at λ₁ through the ladder's bottom member.
- **Why the sign fails past D = 17.** At D = 13 the bottom (10⁻¹³) is well above rounding, so the sign is resolved. At
  k_c 55, D = 18 the bottom lies below rounding, and det M flips sign 5 times over λ = 1.77–1.96 with every matrix
  finite and log|det M| ≈ −1620 (`detscan_kc55_D18.log`). The sign of LU(QM)·sign(det Q) for random orthogonal Q disagrees
  with LU(M)'s there and at k_c 63, D = 17.5; it agrees at k_c 55, D = 17 and k_c 63, D = 16.5 (`signtest.py`). That
  test checks the LU's rounding, not the error made in building M. So a record whose floor already reaches below
  rounding (k_c 55 at D = 17, smallest 1.6×10⁻¹⁷; k_c 63 at D = 16.5, 6×10⁻¹⁹) is resolved for the computed M, which is
  weaker than resolved for the exact one.
- **Why the floor lift moved λ₁ by a fixed amount.** The lift M + σ_max U_f V_fᵀ (`ell_lam.py`,
  `ell_eigs.floor_lift`) replaces the 40 singular directions below 10⁻¹⁴ σ_max at a reference λ. Those include the
  bottom members that carry the zero, so the lifted determinant's root is set by what is left. At k_c 55, D = 17 it is
  2.040111 against M's own 2.025719, a shift of +1.4392×10⁻², +1.4393×10⁻² and +1.4392×10⁻² with references 0.1, 0.01
  and 0.001 from the root. A lift that only removed rounding noise would move the root by an amount that shrinks with
  the reference's distance (the prediction in `lift_offset_prediction.log`, written before the runs); this one does
  not. The lift passed every planted test, and none of them had a ladder carrying the zero.
- **Why a fit of λ₁'s singular value fails.** Fitting σ(λ) ≈ s′|λ − λ₁| needs a stretch of λ where that value is
  isolated from the others. At D = 13 there is none: the pairs lie closer than a factor 9 everywhere from 10⁻¹³ to above
  10⁻⁷, so no value is a factor 3 from both neighbours. A fit through the crossings is biased: in a planted case with
  D = 13's mixing, the fitted roots miss det M's zero by −4.4×10⁻⁴ and +1.1×10⁻⁴. Two tests posed this way stopped on
  their D = 13 controls (`svdtrack_criteria.log`, `svdiso_criteria.log` and the notes beside them).
- **Consequences.** The eigenvalue scans of `ell_eigs.py` (a contour-integral method) fail for the same reason: their
  moment matrices are set by the ladder, not by eigenvalues inside the contour. A working route either resolves the
  ladder's bottom, with the mode matrix in double-double (to about 10⁻³² σ_max), or removes the ladder, by integrating
  the decaying modes in their stable direction or by orthonormalizing the shooting basis at each node.

**The mode matrix in double-double (#1025 route (c), `ell_ddm.py`, raw `I1025-mac/`, numerical evidence).** The dd build
reproduces blocks 0–11 of `DSSEll.mode_matrix` to 8.2×10⁻¹⁵ at D = 13, k_c 31. Its horizon series meets the x-ODE
(evaluated in mpmath) to 4×10⁻²⁵ there. The findings so far:

- **The float64 horizon block carries a rounding error, and the λ records carry it with it.** The float64 horizon
  series recursion amplifies rounding, from 10⁻¹⁶ at order 0 to 3×10⁻¹⁰ at order 5, so block 12 is good to only
  about 10⁻¹¹ at D = 13. The float64 record at D = 13, k_c 31 lies 3.3×10⁻⁷ above the dd root. With the dd block 12
  swapped in, the float64 M's root lies 2.3×10⁻¹¹ from the dd root (`dd_B2_swap.log`).
- **At k_c 55, D = 17.5 float64's sign noise comes from that block.** Over λ = 1.935–1.965 the dd M reads − throughout,
  while float64 changes sign at least 9 times. A hybrid (float64 blocks 0–11, dd block 12) matches the dd M's sign at
  all six λ and its ln|det M| to 2.5×10⁻⁵ (`dd_hybrid.log`). The hybrid changes sign once over 1.89–1.965, between 1.925
  and 1.93, which brackets λ₁ (`dd_hybrid_bracket.log`, not yet confirmed by the dd M). The double-precision horizon
  blocks are off by about 10⁻¹⁰ and move ln|det M| by 0.1–2.5. Random noise of that size on block 12 moves it 10–100×
  less and flips no sign up to 10⁻⁹, so their error lies along the directions det M is most sensitive to
  (`dd_b12_cause_note.log`, `dd_b12_noise_note.log`). The dd sign test's control (the same build in double arithmetic)
  did not flip the sign, so that test's reading is void.
- **The horizon series' truncation grows with k_c.** At the solvers' u₀ = 0.04 and Ks = 30, the series' worst tangent
  residual is 9×10⁻¹⁵ at k_c 31, D = 13. At D = 16 it is 9.4×10⁻¹⁰, 1.0×10⁻⁷ and 5.7×10⁻⁶ at k_c 47, 55 and 63, and
  at k_c 55 it falls slowly with D (1.8×10⁻⁷ at D = 14.5, 1.4×10⁻⁸ at D = 19). It scales as u³⁰, so it is the cut at
  order 30 of a convergent series (5.7×10⁻¹⁵ at u = 0.02). Both builds share it (`dd_b12_noise_note.log`,
  `lane_a2u.log`, `lane_a2k.log`). At k_c 55, D = 16 it moves λ by 1.0×10⁻⁵: with Ks = 45 (residual 9.9×10⁻¹⁹) on a
  re-solved state, the hybrid root moves from 2.2440428 to 2.2440328 (`u0resolve_note.log`, `lane_slotA2.log`). Moving
  u₀ to 0.02 moves the root by −8.1×10⁻⁴ instead, but that re-solve's discrete system differs (3078 steps against 2565,
  Δ by −3.0×10⁻⁶), so the shift belongs to the horizon segment, not the cut. At k_c 63 the effect is not measured.

## 7. Extrapolation to D = ∞

**Direct fits of λ(D)** ([`ell_fit.py`](../solver/matter/ell_fit.py), `data/ell_fit.json`), D = 5–9, with λ∞ free and with
λ∞ = 2 imposed (same number of fitted coefficients). The command is
`nice -n 10 python3 ell_fit.py l1_kc23r 5,6 3`, run in `solver/matter/`; it writes the six fits below and prints
`lambda_inf free 2.65761` for the first row (the default arguments, `6,8,10` and `5`, fit other windows). A rerun
differs from the stored file in the last digits of about half its numbers: the rounding of `numpy`'s `lstsq`, which
depends on the platform's BLAS.

| variable | points | free coefficients | λ∞ free | rms, λ∞ free | rms, λ∞ = 2 |
|---|---|---|---|---|---|
| 1/n | D = 5–9 | 3 | 2.658 | 6.6×10⁻³ | 1.8×10⁻³ |
| 1/n | D = 5–9 | 4 | 2.146 | 1.1×10⁻⁴ | 3.4×10⁻⁴ |
| 1/n | D = 6–9 | 3 | 2.458 | 1.0×10⁻³ | 6.5×10⁻⁴ |
| 1/D | D = 5–9 | 3 | 3.953 | 1.6×10⁻² | 7.0×10⁻³ |
| 1/D | D = 5–9 | 4 | 0.555 | 1.3×10⁻³ | 6.5×10⁻⁴ |
| 1/D | D = 6–9 | 3 | 3.039 | 2.3×10⁻³ | 7.5×10⁻⁴ |

With n = 3–7 the free limit ranges from 0.55 to 3.95, and imposing λ∞ = 2 fits as well or better in five of six cases.
**These fits do not determine λ∞**; the points are far from the asymptotic regime (for ℓ = 0 the fits needed
D ≳ 10–20), and the roots past D = 9 (below) show that the ℓ = 1 branch is not in it by D = 23 either.

**Against the ℓ = 0 scalar.** A sharper test subtracts the known ℓ = 0 growth rate at the same D, λ₀(D) → 2 with
λ₀ − 2 ≈ 3.03/n ([GAMMA.md](../GAMMA.md); values from `solver/data/scan_ne6_lowD_kc39_rk2.jsonl` and `gamma_rust.jsonl`):

| D | n | λ₀ | δ = λ₁ − λ₀ | n δ |
|---|---|---|---|---|
| 5 | 3 | 2.420564 | 2.219610 | 6.659 |
| 6 | 4 | 2.325152 | 1.440403 | 5.762 |
| 7 | 5 | 2.272773 | 1.108657 | 5.543 |
| 8 | 6 | 2.238557 | 0.923972 | 5.544 |
| 9 | 7 | 2.213933 | 0.804605 | 5.632 |

δ falls like ~5.6/n over n = 4–7. Its limit c = λ₁∞ − λ₀∞ from consecutive windows:

| window | c from c + a/n | c from c + a/n + b/n² |
|---|---|---|
| n = 3–4 / 3–5 | −0.897 | +0.800 |
| n = 4–5 / 4–6 | −0.218 | +0.438 |
| n = 5–6 / 5–7 | +0.001 | +0.308 |
| n = 6–7 | +0.088 | – |

The two-term estimates rise and the three-term estimates fall. If both kept converging monotonically, they would
bracket

```math
\lambda_{\ell=1,\infty} - 2 \in (0.09,\ 0.31), \qquad \gamma_{\ell=1,\infty} \in (0.43,\ 0.48) ,
```

and geometric extrapolation of the two sequences gives ~0.15 and ~0.23. This bracket was a heuristic, not an error bar:
it rested on monotone convergence over four points at n ≤ 7. **The roots past D = 9 contradict that premise, so the
bracket does not hold.** δ stops falling like 1/n and changes sign near D 16.6 ([F198](../FINDINGS.md#f198)), and λ₁
then falls below 2.

**The ℓ = 1 roots past D = 9 (#1025, numerical evidence).** [`ell1_roots.csv`](ell1_roots.csv) holds every root of
det M(λ) found for the ℓ = 1 family from D 10.5 to 23.0625, with its k_c, build, state and raw folder.
[`ell1_best.csv`](ell1_best.csv) holds λ₁ at the highest k_c of each D. Both are made by
[`ell1_roots.py`](../solver/matter/ell1_roots.py) from the `I1025-*` folders of the raw-data repository at a742d119b.

- **κ and method.** Every root is at κ = 0.7. The CSV has no κ column, but the record of every root's state (the
  `l1kc*.jsonl` files of the `I1025-*` folders) gives κ 0.7. Up to D 17.5 the roots are float64 roots
  (`ell_refine.py`), and from D 17.75 on they are sign changes of the hybrid determinant (§6). No root from D 17.75 to
  18.5 is ruled to be λ₁ (`ell1_root_kinds.csv`).
- **What err is.** A best row's err is the largest of the k_c step (taken from the nearest D within 0.1 where a D lacks
  one), the spread between builds or between states at one k_c, the estimator's half-range and, from D 19.5 on, a
  floor of 0.0026 for one regrid's reproducibility; its err_kind names which. So err is a spread over resolutions,
  builds and states, not an enclosure. It leaves out the Runge–Kutta step error at κ = 0.7, which near D 23 is larger
  ([F297](../FINDINGS.md#f297)).

Some rows of `ell1_best.csv`:

| D | λ₁ | err | err from | k_c | Δ |
|---|---|---|---|---|---|
| 10.5 | 2.8730 | 2.2×10⁻⁵ | k_c step 39 → 47 | 47 | 0.9818 |
| 13 | 2.6842 | 3.4×10⁻⁵ | k_c step 31 → 39 | 39 | 0.9658 |
| 15 | 2.4196 | 1.4×10⁻³ | k_c step 55 → 63 (across builds) | 63 | 0.9841 |
| 17 | 2.0379 | 0.016 | build spread at k_c 47 | 71 | 1.0224 |
| 17.5 | 1.9745 | 0.091 | k_c step 47 → 63 (across builds) | 63 | 1.0334 |
| 19 | 1.5401 | 7.7×10⁻⁴ | build spread at k_c 87 | 95 | 1.0678 |
| 21 | 0.9134 | 0.0026 | regrid reproducibility | 103 | 1.1182 |
| 22 | 0.5473 | 0.0026 | regrid reproducibility | 103 | 1.1456 |
| 23 | 0.0393 | 0.013 | k_c step 103 → 111 (across builds) | 111 | 1.1743 |
| 23.0625 | −0.0125 | 0.016 | k_c step 103 → 111 | 111 | 1.1762 |

- **λ₁ falls through 2 between D 17 and 17.5.** All five λ₁ roots at D 17 lie above 2 (2.0257–2.0526, k_c 47–71, two
  builds), and all three at D 17.5 lie below it (1.8832–1.9745, k_c 47–63). The k_c 55 one is not robust: its scan
  changed sign twice. The D 17.5 roots are float64 roots past D 17, where §6 finds the float64 sign unreliable. The
  hybrid determinant at k_c 55 changes sign between 1.925 and 1.93 there (§6), also below 2. By D 19, λ₁ is 1.5401
  (k_c 95). λ₁ passes #994's D = ∞ value ([F187](../FINDINGS.md#f187)) in the same interval.
- **λ₁ reaches 0 near D 23 at κ = 0.7.** In `ell1_best.csv` λ₁ is 0.0393 at D 23 and −0.0125 at D 23.0625, both at
  k_c 111. The κ 0.7 zeros by k_c, up to k_c 143, are [F274](../FINDINGS.md#f274). Its rungs above k_c 111 reached
  the raw-data repository after a742d119b, so they are not in the CSVs, and `ell1_root_kinds.csv` has no ruling for
  them yet. [F298](../FINDINGS.md#f298) withdraws those zeros as the threshold, since at κ 0.7 the Runge–Kutta step
  error dominates λ₁ there (F297). After the κ correction the zero is likely at about D 23.17–23.23 (F298). That range
  is an estimate, not a measured zero.
- **No extrapolation in 1/n.** λ₁ falls at every stored D, and its fall steepens over the range (the table;
  [F189](../FINDINGS.md#f189) at D 13–14). So the branch is not in an asymptotic regime in 1/n anywhere up to D 23,
  and no fit in 1/n is made from these points.

**Δ.** Δ₁ has a local maximum 0.98821 near D ≈ 9 (§6) and a minimum near D 12.8 (F189). From there it rises at every
stored D, to 1.1762 at D 23.0625 (the table). The ℓ = 0 period falls towards Δ₀∞ = 1.6439 from above
(Δ₀(9) = 2.60). Δ₁∞ is not determined by these data.

**Verdict.**
- γ∞ for ℓ = 1: not determined. The D 5–9 comparison with ℓ = 0 suggested λ₁∞ slightly above 2. The roots past
  D = 9 contradict that: λ₁ falls below 2 between D 17 and 17.5 and reaches 0 near D 23. The finite-D data neither
  confirm nor exclude #994's D = ∞ value (F187) as the limit, since they are not in an asymptotic regime. If that value
  is this family's limit, λ₁ has to turn and rise again past D 23.
- Δ∞ for ℓ = 1: not determined. Δ₁ is still rising at D 23.0625, and whether its limit differs from the ℓ = 0 limit
  1.6439 is open.

## 8. ℓ = 2

Only D = 4 was reached, and only partly.

- **Evolution** (`data/bisect_n2_l2_dx0.0006_r150.jsonl`, `pstar_n2_l2_dx0.0006_r150.json`). With γ₂ ≈ 0.045 the
  unstable mode grows like $`e^{22\tau}`$, so even tuning to 10⁻¹² gains only ~1.3 e-folds of scale: the self-similarity
  horizon stays at r ≈ 40–60 during the echoing, and the grid has to reach r_max = 150. (A first bisection with
  r_max = 30 and t_end = 15 was limited by t_end: black-hole times reached 14.97, so its last verdicts were
  undecided.) The r_max = 150 bisection to a relative bracket of 7×10⁻¹³ gives 12 consecutive consistent crossing
  triples with Δ = 0.1193 and T* = 23.70, against Olabarrieta et al.'s Δ₂ = 0.119 ± 0.003.
- **BVP.** From one fitted period (fit residuals 1–6%), k_c = 15, the residual fell from 2.2×10⁻² to 5.3×10⁻⁵ in two
  Jacobians (Δ = 0.11961 at that iterate) before the run was stopped: at ω ≈ 53 each Jacobian took ~6 min, and the
  machine was then shared by other jobs. The ℓ = 1 experience at D = 4 says a converged value needs k_c ≳ 31 with ~4×
  the ℓ = 1 step counts. **No converged ℓ = 2 solution and no γ₂ were obtained**, so the question whether the
  departure from λ = 2 grows with ℓ is not addressed here.

## 9. Open issues

- **Larger D.** λ∞ is not settled (§7). The ℓ = 1 roots reach D 23.0625 (`ell1_roots.csv`), where λ₁ is still
  falling and near 0. From D 20 on the open questions are those of the zero near D 23, each with its issue and
  findings:
  - the Runge–Kutta step error at κ 0.7 and the path dependence of the states: #1101
    ([F291](../FINDINGS.md#f291), [F293](../FINDINGS.md#f293), [F297](../FINDINGS.md#f297),
    [F299](../FINDINGS.md#f299));
  - the same RK steps at every k_c: #1104 (no finding yet);
  - why k_c must exceed 120 there: #1103 ([F294](../FINDINGS.md#f294));
  - the horizon start u₀ and the offsets of the stored states: #1105 ([F295](../FINDINGS.md#f295),
    [F296](../FINDINGS.md#f296), [F301](../FINDINGS.md#f301));
  - whether the equations pin λ₁ at all: #1109 ([F308](../FINDINGS.md#f308)). At k_c 127, D 23 converged states do
    not fix it ([F310](../FINDINGS.md#f310), [F325](../FINDINGS.md#f325); [ELL_EIG.md](ELL_EIG.md)).
    [F316](../FINDINGS.md#f316) (#1116) puts the cause there in the background's precision, and
    [F371](../FINDINGS.md#f371) (#1147) argues for the formulation. Neither reading was tested: the test needs an ℓ = 1
    background in double-double, and the double-double solver `hp/` has only the ℓ = 0 fields (F371). Which one
    holds is open.

  These issues and the D = ∞ port #1044 were closed as not planned on 2026-12-18 (Nathan): the ℓ = 1 work at D 23
  stops, and this section is their record. Following the branch past D 23 would start with an ℓ = 1 background in
  `hp/` (#1147's route).
- **Growth-rate checks.** λ(D = 4) is converged in k_c at k_c = 47 (#811): γ(4) = 0.118904, against 0.118900 at
  k_c 23. The RK error of λ was not measured on its own. Complex growth rates were never searched for, and real ones
  only near the followed root for D ≥ 6.
- **ℓ = 2 across D** was not attempted beyond D = 4.

## 10. Scripts and data

All in [`solver/matter/`](../solver/matter/); data in `solver/matter/data/`.

| Script | What it does |
|---|---|
| `ell_equations.py` | sympy: Einstein tensor and multiplet stress tensor for explicit harmonics, self-similar form, ℓ = 0 limit, OVCU07 equations, centre determinant, horizon condition, ψ constraint, χ form (`--chi`: that part only) |
| `dss_ell.py` | `DSSEll`: the 5-field periodic BVP (series, shooting, complex-step Jacobian, ∂F/∂n and M(λ), stiffness-frozen RK steps), LM solvers (plain and weighted-damping), growth-rate root finding |
| `ell_validate.py` | ℓ = 0 against stored 4-field solutions (`ell0_validation.jsonl`) |
| `ell_collapse.py`, `ell_bisect.py` | evolution of the multiplet (χ = ψ/r^ℓ, central slicing) and amplitude bisection (`bisect_*.jsonl`, `pstar_*.json`) |
| `ell_guess.py`, `ell_make_guess.py` | near-critical slices → self-similar data → Fourier-fitted BVP guess |
| `ell_scan.py`, `ell_march.py` | D-continuation (fixed list / adaptive with tangent predictor) |
| `ell_refine.py`, `ell_gamma.py`, `ell_gamma_series.py` | re-solve at higher k_c, growth rates |
| `ell_regtest.py`, `ell_spectrum.py` | sensitivity to prior, κ and horizon start; harmonic content and constraint |
| `ell_constraint_dirs.py` | the ψ-constraint along the Jacobian's weakest directions: straight moves, and Newton re-converged (`--resolve`); the strongest direction as the control (#810) |
| `ell_fit.py`, `ell_table.py` | large-D fits (λ∞ free / = 2, λ₁ − λ₀) and the results table |

Main data: `l1_D4_kc{11,23,31,39}.jsonl` (D = 4 k_c convergence), `l1_kc23r.jsonl` (Δ, λ at D = 5–9),
`l1_kc23_gamma.jsonl` (λ at D = 4), `march_l1_kc15.jsonl` / `march_l1_kc23m.jsonl` (continuations, with dz/dD, dΔ/dD,
abs(dΔ/dF)), `ell_tests.jsonl` (accuracy and convergence tests), `ell_fit.json`, `ell_gamma.jsonl`; solutions
`sol_*.npy` (DSSEll layout, `NODES_STD`).
