# The echoing solution as a convergent series at the center (#361)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction; not reviewed. Status words as in
[AGENTS.md](../AGENTS.md). Everything in sections 2 and 3 is *numerical evidence*, section 4 is an argument and not a
proof. Code: `solver/inner_conv/conv.py`,
`conv_v.py`. Table: `solver/inner_conv/data/conv_solutions.csv`.

## 1. The idea

The certified theorems keep M harmonics and ask that the Stokes multipliers $`S_\nu`$ vanish. Every harmonic brings its
own multiplier, with a weight e^{π|ν|ω/2} that grows faster than the harmonics decay
([P6_scope.md](P6_scope.md), inequality (★)).

The same condition can be asked without any multiplier. At D = ∞ the solution has a formal power series at the center.
For a general F(θ) and ω its terms grow like factorials. When every multiplier vanishes nothing is left to make them
grow, and the series should converge. So **the unknowns are all the coefficients of the series together with ω, and the
condition is that the coefficients go to zero.**

**Equations.** With n = D − 2, x = √n ξ, y = p − m, p + m = σ/√n, η = (n−1)(b−1) and L = ξ∂_ξ + ω∂_θ, the equations at
the top of [LARGE_D.md](../LARGE_D.md) become, with no approximation,

```math
\xi L y = c\,\sigma + \tfrac{c}{n}\big(\xi\sigma_\xi + (\eta-1)\sigma\big), \qquad
\xi L \sigma = c\,\xi y_\xi + c\,(\eta-1)\,y, \qquad \xi c_\xi = c\,\eta,
```
```math
\eta + \tfrac{1}{n-1}\,\xi\eta_\xi = P + \tfrac{1}{n-1}\,\eta\,(P-\eta), \qquad P = \tfrac12\big(y^2 + \sigma^2/n\big).
```

At 1/n = 0 they are the inner problem of [PROOF.md](../PROOF.md). Put y = Σ D_j ξ^{2j+1}, σ = Σ S_j ξ^{2j+2},
c = Σ G_j ξ^{2j}, u = ξ². The gauge is c = 1 at the center, which does not change Δ.

**Read forward,** the equations give D_{j+1} from D_0, …, D_j: the formal series, which grows.

**Read backward,** they give D_j from D_{j+1}, with a factor that is small for high powers and for high harmonics alike:

```math
D_{j,\mu} = \frac{2(j+1)\,D_{j+1,\mu}}{(2j+1+i\mu\omega)(2j+2+i\mu\omega)} + \dots
```

So the truncated system is closed from above, D_{J+1} = 0, and solved by Newton's method for all D_{j,μ} (j ≤ J,
|μ| ≤ M) and ω at once. High harmonics help convergence here, where in (★) they hurt.

**Finite dimension.** The past light cone lies at u_h(θ) = x_h(θ)²/n, with x_h the periodic solution of ωx′ = x − c
(at D = 45 the mean of x_h is 1.084). A regular solution always has a series at the
center. The extra demand is that it converges beyond the light cone, up to a fixed u = ρ > 1/n, which is analyticity at
the light cone. The method therefore needs 1/n below the radius of convergence.

## 2. Checks against known values

All in float64, `python3 conv.py zero ...` and `conv.py go ...`, a few seconds each on one cloud machine.

| case | this method | known | difference |
|---|---|---|---|
| M = 1 zero, ω/ω∞ | 0.7769940136 | 0.7769940136 (*certified*) | 1×10⁻¹¹ |
| first solution, M = 7, A | 2.7192377412 | 2.7192377412 (multiprecision) | 4×10⁻¹¹ |
| second solution, M = 3, A | 3.7705945806 | 3.7705945805 (*certified*) | 6×10⁻¹¹ |
| second solution, M = 9, ω/ω∞ | 1.0989768109 | 1.0989768110 (multiprecision) | 6×10⁻¹¹ |
| third solution, M = 7, A (J = 64, not converged in J) | 4.3591215051 | 4.3591215184 | 1×10⁻⁸ |
| **Δ at D = ∞, M = 21** | **1.6438937451253** | 1.6438937451254 (20 full solves, D = 250 to 8000) | below 10⁻¹³ |

At D = ∞ the period settles as harmonics are added: 1.6438937448506 (M = 13), 1.6438937451384 (15), 1.6438937451250
(17), 1.6438937451253 (21).

At finite D with M = 13:

| D | Δ, this method | Δ, direct solve | difference |
|---|---|---|---|
| 100000 | 1.6439974948659 | 1.6439974951401 | −2.7×10⁻¹⁰ |
| 10000 | 1.6449309894807 | 1.6449309897503 | −2.7×10⁻¹⁰ |
| 1000 | 1.6542408539280 | 1.6542408541459 | −2.2×10⁻¹⁰ |
| 250 | 1.6849552059860 | 1.6849552059416 | 4×10⁻¹¹ |
| 100 | 1.7450264854007 | 1.7450264844328 | 1.0×10⁻⁹ |

The differences have the size of the harmonics left out at M = 13 (2.7×10⁻¹⁰ at D = ∞).

**Controls.** `conv.py check` passes in 4 s. Each of three planted errors makes it fail: a dropped quasilinear term
(`--mutate=quasi`), a dropped 1/n term (`--mutate=kinetic`) and a wrong entry of the Jacobian (`--mutate=jac`).

## 3. Where it stops

- **Low D, series in u.** The nearest singularities lie at |u| = 0.09 to 0.10, about 127° away from the positive axis
  (three-term fits of the coefficients, D = 100 to 28). The light cone moves out to u = 0.036 to 0.060 at D = 30, and
  the number of powers needed grows fast: at D = 30, M = 9, the period moves from 1.96536 (J = 70) to 1.96496 (J = 84).
  At D = 27 with J = 80 Newton ends at a small residual on a wrong period. The residual does not show this failure.
- **Low D, series in v = u/(u + a).** This variable maps 0 ≤ u < ∞ onto 0 ≤ v < 1, and a ≤ −2 Re u_* keeps the
  singularities outside |v| = 1, so the light cone is always inside. `conv_v.py` solves the same equations in it, with
  the coefficients of both fields as unknowns. At D = 12 it gives 2.389188591 (M = 13, J = 80) against the stored
  2.389188554, and at D = 10 2.521085 (M = 9, J = 110) against 2.521079.
- **Higher solutions.** The radius in u falls as the amplitude A grows: 0.07 for the first solution, 0.049 for the
  second, 0.036 for the third. More powers J are needed, about 2/ρ.
- **Precision.** The scaled system has singular values near e^{−1/(2ρ)}, so ρ should be close to the radius.

## 4. What it could prove, and what is missing

**At D = ∞ (all harmonics).** Work in the space of coefficients with norm Σ |D_{j,μ}| ρ^j e^{s|μ|}. The backward map is
compact there: the diagonal gains 1/|2j+1+iμω| and the c-terms are bounded multiplications. If so, a Newton-Kantorovich
argument with a finite block and explicit tail bounds would give a solution with every harmonic, with no Stokes
multiplier and without Braaksma's theorem.

**At finite n.** The 1/n terms gain one power of j and the diagonal loses one, so they change the map by a bounded
amount of order 1/(nρ), although they look singular in the differential equation. The solution at D = ∞ would then
continue to every large n by the implicit function theorem, with |Δ(D) − Δ∞| ≤ C/n. The threshold would be set by ρ, not
by exponentials, and small steps in 1/n could carry it down to dimensions that are computed directly.

**Not shown yet.**

1. The bounds. No interval arithmetic has been run. The tail in μ falls only like 1/(2ρωμ) times the norm of c.
2. That the solution found this way is the one the numerical family converges to. The table is evidence for it.
3. The converse and uniqueness: a solution whose radius shrinks to zero as n grows is not excluded.
4. An independent review of the equations in section 1 and a second implementation.
5. The closest prior work has not been read for this method (Reiterer and Trubowitz's proof at D = 4 first), so nothing
   here is claimed to be new.
