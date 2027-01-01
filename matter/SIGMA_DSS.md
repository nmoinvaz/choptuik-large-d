# The σ-model's echoing (DSS) critical solution in D dimensions

[SIGMA.md](SIGMA.md) built the D-dimensional self-gravitating hedgehog σ-model (wave map into $`S^{D-1}`$, coupling
η = 4πGf²) and followed its continuously self-similar (CSS) critical solution, which ends at a fold at D = 8.544
(η = 0.14) and so cannot test the large-D exponent. This page computes the other critical solution, the discretely
self-similar (DSS, echoing) one, as a periodic boundary-value problem: validated at D = 4 against Husa et al. and Lechner
et al., then continued in D at η = 1 and η = 0.3. The question is the one of [STRUCTURE.md](STRUCTURE.md): at fixed η the
D = ∞ inner problem has the term sin 2u/(4s), which breaks the s-translation behind γ∞ = 1/2 for the scalar, so γ∞ need
not be 1/2 and should depend on η, tending to the ℓ = 1 multiplet's value as η → ∞.

Notation as in the README and SIGMA.md: D = n + 2, x = r/(−t), τ = −ln(−t), s = r²/(2n), γ = 1/λ the radius exponent
(the mass exponent is (D − 3)γ). Statements are marked **computed** (numerical, with its checks), **argued**, or
**not established**.

Contents

- [1. Summary](#1-summary)
- [2. Equations](#2-equations)
- [3. Method](#3-method)
- [4. Validation in D = 4](#4-validation-in-d--4)
- [5. Continuation in D](#5-continuation-in-d)
- [6. Checks along the branch](#6-checks-along-the-branch)
- [7. Large D: what the data allow](#7-large-d-what-the-data-allow)
- [8. Verdict](#8-verdict)
- [9. Open issues and a proposed local-machine task](#9-open-issues-and-a-proposed-local-machine-task)
- [10. Scripts and data](#10-scripts-and-data)
- [11. Δ(η) at D = 4 on the multishoot kernel](#11-δη-at-d--4-on-the-multishoot-kernel)
- [12. References](#12-references)

## 1. Summary

- **Solver (computed).** The ℓ-multiplet agent's periodic DSS solver, copied and extended by the σ-model terms. At
  η = ∞ (in the field normalisation ψ = √(η/n) u) the σ-model is exactly the ℓ = 1 multiplet, so the DSS solution is
  reached by continuation in η⁻¹ from the ℓ = 1 solution at any D.
- **D = 4 validation (computed).** Δ(η) for 0.18 ≤ η ≤ 10 agrees with Husa et al.'s Table I to 0.6% or better for
  η ≥ 0.225 and 1–2% at η = 0.2; γ = 0.11563 at η = 1 and 0.11551 at η = 0.3 against their 0.1163/0.1155 and
  0.1152/0.1146; at η = ∞, γ = 0.11878 against the large-η limit 0.1185 ± 0.0005. The DSS–CSS transition fits
  η_c = 0.1702 with a slope 2/a = 5.6 (LTHA02: η_c ≈ 0.17, slope ≈ λ_CSS = 5.14). The half-period symmetry
  u(τ + Δ/2) = −u(τ) is the published one and is stable: without it imposed, Newton returns to it (D = 6).
- **Δ(D), γ(D) (computed; D ≥ 10 preliminary, see next item).** One branch, continued without folds from D = 4 to D = 10
  at η = 1 and η = 0.3, with k_c = 23 checks at D = 6, 9, 10 (λ agrees to 10⁻⁴ or better); growth rates in the table
  below, Δ in §5. One real unstable mode besides the gauge mode (the real roots of det M in 0.2 ≤ λ ≤ 7.4 at D = 6 are
  the gauge rate and λ, nothing else). Δ(D) rises from 0.46 and levels off near 1.03 (η = 1) and 1.15–1.17 (η = 0.3)
  for D ≈ 8–10.
- **Above D ≈ 10 (preliminary).** The Jacobian has a near-null band in the high harmonics of the centre datum (the main
  solver's "junk" directions: s/s_max = 1.5×10⁻¹⁰ at D = 9, 1.1×10⁻¹¹ at D = 10.25, no Δ component). A continuation
  that ignores it stalls at D ≈ 10.5; with a smoothness prior in both the Newton solve and the tangent it passes
  D = 10.5. At η = 0.3 the branch stays smooth to D = 11 and λ(D) turns: 3.0814, 3.0685, 3.1127 at D = 10, 10.5, 11
  (γ = 0.3245, 0.3259, 0.3213), unchanged to 10⁻⁴ under k_c = 23, a ten times weaker prior and a longer horizon series.
  Without the prior, though, Δ at these states moves by 10⁻³ or more, and the walks have not settled (§11, #892), so the
  turn rests on the prior.
  At η = 1 the solver's two values at D = 10.475 (Δ = 0.9935 and 1.0340) are not two solutions. Both converge on the
  kernel to its one solution there, Δ = 1.0201048, from which the band displaced them (§11, #845). So η = 1 above
  D ≈ 10.25 is not reliable in this solver. No fold direction was seen. sigdss's gauge root drifts away from its exact
  value above D ≈ 8 (by 0.25 at D = 11), and the kernel's does not (§6, #918). So above D 9 the growth rates are the
  kernel's (§11).
- **γ∞ (not established).** Free fits of λ = λ∞ + Σ c_k n⁻ᵏ to D ≤ 9 give λ∞ = 1.76, 2.74, 2.14, 2.31 (η = 1) and 1.87,
  2.66, 2.15, 2.34 (η = 0.3) for 1–4 powers (D ≥ 5); imposing λ∞ = 2 fits about as well (residuals within a factor 2,
  except a fragile factor 7 at η = 1 with four powers). A planted control shows the method would separate λ∞ = 2.3 from
  2 on these D if three powers described the data, but on the real data the three-power residuals alternate in sign at
  5×10⁻⁴, so the truncation is not adequate. Adding D = 10 makes the fits worse (λ(D) changes curvature near
  D ≈ 9.5), and the preliminary points beyond turn over (η = 0.3: γ = 0.3259 at D = 10.5, 0.3213 at D = 11). The D ≤ 9
  extrapolations allow γ∞ anywhere in about 0.37–0.57; the turn at D ≈ 10.5, if it is the branch and not the
  discretization, would put γ∞ below 1/2 at η = 0.3. Neither is established, so γ∞ ≠ 1/2 is not tested.
- **What the data do show (computed).** At every D from 4 to 9, γ of the σ-model lies below the ℓ = 1 multiplet's by an
  amount that depends on η and is nearly D-independent: −0.0028 to −0.0033 at η = 1, and −0.0146 to −0.0165 at η = 0.3
  for D = 6–9. This is the η-dependence the prediction expects, in the direction η → ∞ → ℓ = 1, but whether the offset
  survives to D = ∞ is an extrapolation of five points (fits: −0.003 to −0.005 at η = 1, −0.008 to −0.022 at η = 0.3).

| D | 4 | 5 | 5.5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|
| γ, η = 1 | 0.11563 | 0.21265 | 0.24130 | 0.26273 | 0.29274 | 0.31307 | 0.32798 | 0.3425 |
| γ, η = 0.3 | 0.11551 | 0.20568 | 0.23136 | 0.25097 | 0.27949 | 0.29966 | 0.31493 | 0.3245 |
| γ, ℓ = 1 (η = ∞) | 0.11890 | 0.21551 | | 0.26557 | 0.29573 | 0.31620 | 0.33129 | |

(k_c = 15 for the σ-model; the ℓ = 1 row is the ℓ-multiplet agent's k_c = 23 values, copied with attribution to
`data/sigdss_l1_reference.jsonl`. k_c = 23 checks at D = 6, 9, 10 agree to 10⁻⁴ in λ or better, §6. Preliminary,
with the stronger prior: γ = 0.3444 (η = 1, D = 10.5), 0.3259 and 0.3213 (η = 0.3, D = 10.5 and 11).)

## 2. Equations

The model, the coupling η = 4πGf² and the self-similar equations are those of [SIGMA.md §2](SIGMA.md#2-equations)
(checked there by 48 sympy checks in [`sigma_eqs.py`](../solver/matter/sigma_eqs.py)). In the first-order form of
[`solver/dss.py`](../solver/dss.py), with the field normalised as the main solver's scalar,

```math
\psi = \sqrt{\eta/n}\;u, \qquad p, m = \sqrt{\eta/n}\;r(\Phi\pm\Pi), \qquad \kappa^2 = \frac{n}{\eta},
\qquad \sigma(\psi) = \frac{\sin\kappa\psi}{\kappa}, \qquad g(\psi) = \cos\kappa\psi ,
```

the equations are (η sin²u = nσ², and √(ηn) sin 2u/2 = nσg)

```math
x a_x = \tfrac a2\big[p^2+m^2 + 2na^2\sigma^2 + (n-1)(1-a^2)\big], \qquad
x c_x = c\big[(n-1)(a^2-1) - 2na^2\sigma^2\big], \qquad x\psi_x = \tfrac12(p+m),
```
```math
p_\tau + (x-c)\,p_x = c_xp - \frac{cp}{x} + \frac{nc\,(p+m)}{2x} - \frac{nca^2\sigma g}{x}, \qquad
m_\tau + (x+c)\,m_x = -c_xm + \frac{cm}{x} - \frac{nc\,(p+m)}{2x} + \frac{nca^2\sigma g}{x} .
```

At κ = 0 (η = ∞ at fixed ψ) σ = ψ and g = 1, and these are exactly the ℓ = 1 multiplet's equations with
L = ℓ(ℓ + n − 1) = n: the hedgehog becomes a multiplet of D − 1 free scalars. So 1/η = κ²/n is a homotopy parameter
from the ℓ = 1 critical solution to the σ-model's, at every D.

**Boundary conditions.** As for ℓ = 1: at the centre ψ ≈ q(τ)x and p ≈ m ≈ q(τ)x (u ≈ κq(τ)x, the hedgehog's
regularity condition u = O(x)), with free data q(τ) and c₀(τ) = c(τ, 0); at the self-similarity horizon x = 1 (c = 1)
free data m, a, ψ and p from regularity. The equations are invariant under (p, m, ψ) → −(p, m, ψ), i.e. u → −u, and the
solution is sought with p, m, ψ odd and a, c even under τ → τ + Δ/2 (checked in §4).

**Series.** The Taylor series at both ends are generated order by order as in the ℓ-multiplet solver, with the series of
σ(ψ) and g(ψ) built from dσ = g dψ, dg = −κ²σ dψ. At the centre σ₀ = 0, so the order-k coefficient of σg enters the
order-k system for (P_k, M_k) with the same coefficient as ψ_k does for ℓ = 1; the matrix of that system is unchanged.

## 3. Method

[`sigdss_solver.py`](../solver/matter/sigdss_solver.py), class `SigDSS`, is a copy of the ℓ-multiplet agent's
`DSSEll` (worktree `agent-a5bec5ffdf3db4330`, `solver/matter/dss_ell.py`, itself built on this repository's
[`solver/spec.py`](../solver/spec.py)) with the σ-model terms of §2. Nothing is imported from that worktree. As there:
dealiased Fourier series in τ up to harmonic k_c (N ≥ 3k_c points), parities imposed, multiple shooting in x from the
centre series (order 9) and the horizon series (order 16, evaluated at u = 1 − x = 0.01) through 12 nodes
0.02 … 0.9 with RK4, step counts frozen from the stiffness k_cω/|x ∓ c| of the solution (target κ_RK = 0.5 at D = 4 and
0.7 above), phase fixed by Im q̂₁ = 0, every derivative (Jacobian, growth-mode matrix, ∂F/∂n, ∂F/∂η⁻¹) by complex step,
Levenberg–Marquardt with one SVD per Jacobian. Changes:

- **The σ-model terms**, with σ(ψ) and g(ψ) evaluated as entire functions of κ²ψ² (Taylor series for |κ²ψ²| below 0.5)
  so that complex steps in η⁻¹ and n stay exact at η⁻¹ = 0. Checks: at η = ∞ the residual of the ℓ-agent's D = 4,
  k_c = 23 solution is 1.57×10⁻¹⁵, as in their code; ∂F/∂η⁻¹ and ∂F/∂n against central differences agree to
  2–9×10⁻⁹ (the difference error); Jacobian columns against central differences to 2–5×10⁻¹⁰.
- **Speed.** NumPy has no BLAS path for a complex array times a real matrix (it is about 20 times slower). Splitting the
  complex-step arrays into real and imaginary parts before each spectral matrix product makes the complex-step residual
  11 times faster; the Jacobian and the mode matrix gain about as much. (The ℓ-multiplet code has the same bottleneck.)
- **Continuation** in η⁻¹ at fixed D and in D at fixed η (tangent predictor from the last Newton Jacobian, quadratic
  correction from the previous point, adaptive steps landing on target values; [`sigdss_run.py`](../solver/matter/sigdss_run.py)).
- **Growth rate** λ of the unstable mode: real root of det M(λ), with M the linearised matching map for perturbations
  e^{λτ} × (periodic, same parity). |det M| varies exponentially in λ, so a secant on det crawls; the root is taken
  from the model log|det M| = log|λ − λ₀| + a + bλ through the last three evaluations (5–7 evaluations from a guess
  within a few per cent; a sign-change bracket with Brent's method as fallback). The guess is extrapolated in γ = 1/λ.
- **Smoothness prior** (from D = 9 at η = 1, D = 8 at η = 0.3): Levenberg–Marquardt minimises |F|² + μ²|Wz|², with
  W = (k/k_c)⁴ on each spectral unknown of harmonic k and μ = 10⁻⁸ or 10⁻⁷ times the largest singular value of the
  Jacobian (the ℓ-agent's `_lm_reg`, after the main solver's `smooth_junk`); the continuation tangent solves the same
  augmented least-squares system. It fixes the near-null high centre harmonics (§6).
- **Diagnostics** per point: |F|, the ψ-constraint K = ψ_τ + (p + m)/2 − c(p − m)/(2x) relative to max|p| (zero for an
  exact solution, not imposed: it measures τ-truncation and integration error), the gauge rate
  λ_g = mean(1 − c_x(τ, 1)), and max|u| over the nodes.

## 4. Validation in D = 4

**Published values.** Husa, Lechner, Pürrer, Thornburg and Aichelburg [HLPTA00, Table I] list, for two families of
initial data, the echoing period of 2m/r, which they call Δ/2, and the mass exponent γ (in D = 4 the mass and radius
exponents coincide). Their Table I was read twice from the arXiv HTML version in this session (identical both times):
for η = 0.18, 0.2, 0.225, 0.25, 0.3, 0.4, 0.5, 1, 2, 5, 10, 100, Δ/2 = 0.5522/0.5478, 0.4367/0.4327, 0.3464/0.3472,
0.3043/0.3046, 0.2668/0.2675, 0.2452/0.2445, 0.2386/0.2386, 0.2314/0.2313, 0.2295/0.2305, 0.2304/0.2308, 0.2293/0.2312,
0.2302/0.2311 and γ = 0.1063/0.1028, 0.1091/0.1150, 0.1207/0.1169, 0.1173/0.1173, 0.1152/0.1146, 0.1132/0.1139,
0.1152/0.1130, 0.1163/0.1155, 0.1179/0.1167, 0.1183/0.1178, 0.1186/0.1182, 0.1187/0.1182 (family 3.1/family 3.2). At large
η, "Δ/2 asymptotes to 0.2300 ± 0.0003" and γ to 0.1185 ± 0.0005. They note that at η = 0.18 the evolution is only
approximately DSS. Lechner, Thornburg, Husa and Aichelburg [LTHA02] place the DSS–CSS transition at η_c ≈ 0.17 with
Δ ≈ −a ln(η − η_c) + b, a ≈ 2/λ_CSS (λ_CSS ≈ 5.14), fitted on 0.1726 ≤ η ≤ 0.195. The η → ∞ limit is the ℓ = 1 multiplet:
Δ₁ = 0.460 ± 0.002, γ₁ = 0.119 ± 0.001 [OVCU07, via LITERATURE.md], and the ℓ-agent's periodic solution at k_c = 39 has
Δ = 0.4598611, λ = 8.41042 at k_c = 23 (γ = 0.11890).

**The half-period symmetry.** HLPTA00 measure Δ/2 from the maxima of 2m/r, which is even in u, and give the full period
of the field as Δ = 0.46 at η = 1 (their Fig. 2); LTHA02 note that the near-CSS episodes alternate between +u_CSS and
−u_CSS. Both say that u(τ + Δ/2) = −u(τ), which is the ansatz used here. The computed full periods agree with twice
their Δ/2 at every η (below), and at D = 6 the symmetric solution is an isolated solution of the problem without the
symmetry (§6).

**Computed** (k_c = 15, continuation in η⁻¹ from the ℓ = 1 solution at η = ∞; `data/sigdss_d4eta15.jsonl`,
`data/sigdss_lam_d4b.jsonl`):

| η | Δ here | 2 × (Δ/2) [HLPTA00] | λ here | γ = 1/λ here | γ [HLPTA00] | max abs u | constraint |
|---|---|---|---|---|---|---|---|
| ∞ | 0.460021 | 0.4600 ± 0.0006 (limit) | 8.41903 | 0.11878 | 0.1185 ± 0.0005 (limit) | — | 1.2e-1 |
| 10 | 0.459963 | 0.4586 / 0.4624 | | | 0.1186 / 0.1182 | 0.19 | 1.1e-1 |
| 5 | 0.459956 | 0.4608 / 0.4616 | | | 0.1183 / 0.1178 | 0.27 | 9.6e-2 |
| 2 | 0.460277 | 0.4590 / 0.4610 | | | 0.1179 / 0.1167 | 0.44 | 7.4e-2 |
| 1 | 0.462226 | 0.4628 / 0.4626 | 8.64838 | 0.11563 | 0.1163 / 0.1155 | 0.64 | 4.8e-2 |
| 0.5 | 0.474696 | 0.4772 / 0.4772 | | | 0.1152 / 0.1130 | 0.97 | 1.3e-2 |
| 0.4 | 0.488419 | 0.4904 / 0.4890 | | | 0.1132 / 0.1139 | 1.12 | 6.0e-3 |
| 0.3 | 0.533562 | 0.5336 / 0.5350 | 8.65735 | 0.11551 | 0.1152 / 0.1146 | 1.33 | 4.4e-3 |
| 0.25 | 0.608074 | 0.6086 / 0.6092 | | | 0.1173 / 0.1173 | 1.50 | 4.8e-3 |
| 0.225 | 0.694164 | 0.6928 / 0.6944 | | | 0.1207 / 0.1169 | 1.59 | 6.2e-3 |
| 0.2 | 0.880336 | 0.8734 / 0.8654 | | | 0.1091 / 0.1150 | 1.73 | 1.0e-2 |
| 0.18 | 1.276195 | 1.1044 / 1.0956 (approximately DSS) | | | 0.1063 / 0.1028 | 1.84 | 3.0e-2 |

- **Δ agrees with HLPTA00** for 0.225 ≤ η ≤ 10 to 0.6% or better (differences ≤ 0.0025), mostly inside the spread of
  their two families (at η = 0.5 both of theirs are 0.5% above ours), and to 1–2% at η = 0.2. At η = 0.18 it does not
  (1.276 against 1.10): there Δ varies as dΔ/dη ≈ −a/(η − η_c) ≈ −37, the published value lies on our curve at
  η ≈ 0.186, and HLPTA00 say their evolution is only approximately DSS there.
- **γ agrees** at the two couplings computed: 0.11563 at η = 1 (theirs 0.1163/0.1155) and 0.11551 at η = 0.3
  (0.1152/0.1146). The η = ∞ value 0.11878 is within the large-η limit 0.1185 ± 0.0005 and OVCU07's 0.119 ± 0.001.
- **Resolution.** At η = ∞ the k_c = 15 values differ from the ℓ-agent's high-resolution ones by +1.6×10⁻⁴ in Δ
  (k_c = 39) and +0.0086 in λ (k_c = 23), i.e. −1.2×10⁻⁴ in γ. The constraint diagnostic is 2.5 to 27 times smaller at
  η ≤ 1 than at η = ∞, so these are upper estimates of the k_c = 15 error at D = 4. Both are far below the scatter of the
  evolution data.
- **The DSS–CSS transition.** A fit of Δ(η) = −a ln(η − η_c) + b to the 7 points with η ≤ 0.195
  ([`sigdss_etac.py`](../solver/matter/sigdss_etac.py), `data/sigdss_etac_d4.json`) gives η_c = 0.1702 and a = 0.359
  (largest relative residual 1.8×10⁻⁴); with η ≤ 0.21 and 0.23, a = 0.334 and 0.305. LTHA02 find η_c ≈ 0.17 and a within
  7% of 2/λ_CSS = 0.389 (λ_CSS = 5.1428 at η = 0.17, SIGMA.md §4). Here a rises toward 0.389 as the fit window narrows
  (8% short at η ≤ 0.195), consistent with the heteroclinic picture: near η_c the DSS orbit spends a time
  (1/λ_CSS) ln 1/(η − η_c) near each of ±u_CSS per period. The fits are
  `nice -n 10 python3 sigdss_etac.py 0.195`, run in `solver/matter/`: it writes the keys `"0.195"`, `"0.21"` and
  `"0.23"` of `data/sigdss_etac_d4.json` and prints `eta_c = 0.17022` for the first (without the argument the first key
  is `"0.2"`). A rerun matches the stored `"0.195"` entry to the last few digits; the other two entries stop at
  `least_squares`' default `ftol` of 10⁻⁸, so their later digits follow the machine's float64 rounding.
- **Not monotonic at large η.** At k_c = 23 and 39, Δ(η) falls below its η = ∞ value, has its minimum between
  η = 6 and 8.5 (near η ≈ 7.2 at k_c = 39), and rises back to Δ(∞) from below; the neighbouring differences are
  resolved against their change between the two k_c (#623, #630, #631, #633; notes/REVIEW_GHMG25.md D9). The left
  panel is the k_c = 15 branch from η_c to ∞, the right one Δ(η) − Δ(∞) at k_c = 15, 23 and 39
  ([`plot_sigma_delta.py`](../solver/matter/plot_sigma_delta.py), from the raw folders I623-win to I633-win).

![Δ(η) at D = 4: the DSS branch from η_c to ∞, and the minimum near η = 7](sigma_delta_eta.svg)

## 5. Continuation in D

**Path.** The D = 4 continuation in η⁻¹ is §4. For D ≥ 5 the ℓ = 1 agent's k_c = 15 solution at D = 5 was continued
in η⁻¹ to η = 1 and η = 0.3 (`data/sigdss_d5eta15*.jsonl`; at D = 5, Δ = 0.78335 → 0.80584 → 0.96431 for
η = ∞, 1, 0.3), and from there in D at fixed η with k_c = 15 (`data/sigdss_m1up*.jsonl`, `data/sigdss_m03up*.jsonl`;
the marches were restarted several times, after root-finder fixes and container restarts, always from saved
solutions). Above D = 9 (η = 1) and from D = 8 on (η = 0.3) the Newton solves use the main solver's smoothness prior
on the high harmonics (`--reg 1e-8`, as in the ℓ-agent's code; §6) and accept |F| below 10⁻⁶. At η = 1 the prior
moves Δ at D = 10 by 3×10⁻³ to 5×10⁻³ (§11). **Computed:**

| D | η = 1: Δ | λ | γ | constraint | max abs u | λ_g | η = 0.3: Δ | λ | γ | constraint | max abs u |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 4 | 0.462226 | 8.64838 | 0.115629 | 4.8e-2 | 0.64 | 0.8981 | 0.533562 | 8.65735 | 0.115509 | 4.4e-3 | 1.33 |
| 5 | 0.805845 | 4.70247 | 0.212654 | 1.9e-3 | 0.67 | 0.8684 | 0.964306 | 4.86186 | 0.205683 | 9.3e-4 | 1.31 |
| 5.5 | 0.890368 | 4.14422 | 0.241300 | 5.2e-4 | 0.63 | 0.8574 | 1.059871 | 4.32227 | 0.231360 | 3.5e-4 | 1.21 |
| 6 | 0.944491 | 3.80622 | 0.262728 | 2.1e-4 | 0.63 | 0.8485 | 1.115282 | 3.98458 | 0.250968 | 2.8e-4 | 1.19 |
| 7 | 1.001249 | 3.41596 | 0.292744 | 2.6e-4 | 0.58 | 0.8359 | 1.163078 | 3.57795 | 0.279490 | 1.7e-4 | 1.09 |
| 8 | 1.022509 | 3.19414 | 0.313073 | 1.8e-4 | 0.54 | 0.8283 | 1.171733 | 3.33713 | 0.299658 | 3.1e-5 | 1.01 |
| 9 | 1.026904 | 3.04893 | 0.327984 | 6.0e-5 | 0.51 | 0.8243 | 1.164945 | 3.17532 | 0.314930 | 1.6e-5 | 0.95 |
| 10 | 1.026142 | 2.91980 | 0.342490 | 1.6e-3 | 0.48 | 0.8222 | 1.154559 | 3.08142 | 0.324525 | 1.6e-3 | 0.89 |
| 10.5 (prior 10⁻⁷; η = 1 uncertain, see text) | 0.994292 | 2.90366 | 0.344392 | 1.6e-3 | | | 1.139115 | 3.06853 | 0.325888 | 1.7e-3 | |
| 11 (prior 10⁻⁷) | | | | | | | 1.117461 | 3.11265 | 0.321271 | 1.8e-3 | |

(λ_g = mean over τ of 1 − c_x(τ, 1), the growth rate of the gauge mode that relabels the light cone; max abs u is over
the nodes 0.02 ≤ x ≤ 0.9 and the light cone.)

- **γ rises monotonically** at both couplings, like the ℓ = 1 multiplet's and the scalar's, and stays below the ℓ = 1
  values at every D (§7).
- **Δ is nearly flat above D ≈ 8.** At η = 1, Δ rises from 0.462 (D = 4) to 1.0269 at D = 9, dips to 1.0244 at
  D = 9.71 and rises again (1.0261 at D = 10, confirmed at k_c = 23 to 10⁻⁶; 1.0270 at 10.1). At η = 0.3 it peaks at
  1.1717 near D = 8 and decreases to 1.1545 at D = 10 and 1.1517 at 10.1. The ℓ = 1 multiplet's Δ(D) levels off in the
  same way (0.9838, 0.9882 at D = 8, 9, k_c = 23; their k_c = 15 march turns over near D = 9).
- **λ(D) changes its curvature near D ≈ 9.5 at η = 1.** Its second differences at unit spacing are 0.168, 0.077, 0.016
  (D = 6–8, 7–9, 8–10), against 0.166, 0.079, 0.068 at η = 0.3; the D = 10 values are confirmed at k_c = 23 (§6), so this
  is not a resolution effect.
- **The amplitude** max|u| on 0 ≤ x ≤ 1 decreases with D (0.67 → 0.48 at η = 1, 1.31 → 0.89 at η = 0.3), and grows as η
  decreases, as expected from u = κψ with ψ ∼ n^(−1/2) at fixed x. The O(1) nonlinearity that distinguishes the σ-model
  from the multiplet at D = ∞ sits in the inner region x ∼ √n, outside the light cone (SIGMA.md §6.1), which the
  periodic problem on 0 ≤ x ≤ 1 sees only through the analyticity condition at x = 1.
- **No fold up to D = 10.** The secant tangent |dz/dD| falls smoothly from 0.91 (D = 6.1) to 0.23 (D = 9.7), with a
  small Δ component. The first marches stopped at D = 10.475 (η = 1) and 10.597 (η = 0.3) because of the near-null
  band (§6), not because the branch ends: between D = 10 and the stop the tangent grows from 0.3 to 6 (η = 1) and to
  200–300 (η = 0.3), almost entirely in the centre datum q(τ) at harmonics 3–15, whose amplitudes grow from a few 10⁻²
  to the size of the fundamental; Δ then jumps between neighbouring points (η = 0.3: 1.108–1.125 at D = 10.592–10.598),
  which a smooth branch does not do. The tangent was computed without the smoothness prior, so it fed the near-null
  directions. With the prior also in the tangent (`sigdss_run.py` now does this) and a stronger prior (10⁻⁷), the
  centre harmonics stay small and the marches pass D = 10.5 (`data/sigdss_m1hi.jsonl`, `data/sigdss_m03hi.jsonl`;
  stopped there to keep the runs short). At η = 0.3 the continuation is smooth (Δ = 1.1517, 1.1486, 1.1400, 1.1391 at
  D = 10.1, 10.25, 10.475, 10.5). At η = 1 it is not: Δ = 1.0270, 1.0295 at D = 10.1, 10.25, then 0.9935 at 10.475,
  while the first march had found 1.0340 at the same D. Two different solutions at D = 10.475 mean that at η = 1 above
  D ≈ 10.25 the solver does not follow a single smooth branch, and the η = 1 values there are not reliable (at D = 10.25
  the weakest Jacobian directions are still the junk band, s/s_max = 1.1×10⁻¹¹ at harmonics 9–11 with Δ components
  ≤ 4×10⁻⁵, `data/sigdss_svd.jsonl`, so no isolated fold direction was seen).
- **λ(D) falls through D = 11; sigdss's turn at D ≈ 10.5 is withdrawn.** sigdss gave λ = 3.0814, 3.0685 and 3.1127
  at D = 10, 10.5 and 11 (η = 0.3), a minimum near 10.5 that survived its k_c, prior and horizon-series checks (§6).
  On the kernel λ falls at every step from D 9 to 11 at both couplings, resolved to 5×10⁻¹⁴ in M and in the nodes
  (§11, #918). At η = 0.3 it falls from 3.1753 (D 9) to 3.0099 (10.5) and 2.9675 (11), and at η = 1 from 3.0483 to
  2.8633. So sigdss's rates lie 0.023, 0.059 and 0.145 above the kernel's at D = 10, 10.5 and 11, and the turn was
  sigdss's. Above D 9, λ and γ are the kernel's (§11's table). At η = 1 sigdss's D = 10.5 value
  rested on the 1.0340 state at D = 10.475, which the kernel moves to 1.0201048 (§11, #845). Δ keeps decreasing
  smoothly at η = 0.3 (1.1391, 1.1300, 1.1175 at D = 10.5, 10.75, 11). The kernel, without the prior, puts Δ at
  D = 10.5 and η = 0.3 at 1.1429810, 3.9×10⁻³ above sigdss's 1.1391, the same at M = 24, 32 and 48 to 10⁻²¹ (§11,
  #913, #915). So sigdss's Δ there is off by more than the prior moves it. On the kernel's chain from D 9 to 11
  (#916) Δ(D) is smooth, and sigdss's offset from it is not uniform: −4×10⁻⁴ at D 9, −3.7×10⁻³ at 10, +3.9×10⁻³ at
  10.5 and +1.7×10⁻² at 11. From D 10.1 to 11 sigdss's Δ falls by 0.034 and the kernel's by 0.015, so the extra bend
  in sigdss's Δ there is sigdss's own.

## 6. Checks along the branch

- **Resolution, k_c = 23 against 15** ([`sigdss_run.py refine`](../solver/matter/sigdss_run.py),
  `data/sigdss_refine_kc23.jsonl`). D = 6, η = 1: Δ = 0.94449116 against 0.94449059, λ = 3.8062216 against 3.8062242
  (7×10⁻⁷ relative); constraint 2×10⁻⁶ against 2×10⁻⁴. D = 9, η = 1 (with the prior): λ = 3.048509 against 3.048927
  (1.4×10⁻⁴ relative); Δ = 1.02703 against 1.02690, but at k_c = 23 Δ was still drifting by 10⁻⁵ per Newton step at
  |F| = 2×10⁻¹⁰, along the near-null directions below, so it is determined only to about 10⁻⁴ there. D = 10 (with the
  prior): η = 1, Δ = 1.0261425 against 1.0261416 and λ = 2.919835 against 2.919800 (1.2×10⁻⁵ relative); η = 0.3,
  Δ = 1.15452 against 1.15456 and λ = 3.081100 against 3.081424 (1.0×10⁻⁴). The constraint at k_c = 23 is 8×10⁻⁶ and
  8×10⁻⁵, against 1.6×10⁻³ at k_c = 15: at D = 10 the k_c = 15 constraint overstates the error of Δ and λ, which sits
  in the high centre harmonics that Δ and λ hardly feel. D = 10.5 (prior 10⁻⁷): η = 0.3, λ = 3.068523 at k_c = 23
  against 3.068528 (2×10⁻⁶ relative), Δ = 1.1391179 against 1.1391146; η = 1, λ = 2.903687 against 2.903657 (10⁻⁵),
  Δ = 0.994302 against 0.994292. **Prior strength** at D = 10.5, η = 0.3 (k_c = 15): with 10⁻⁸ instead of 10⁻⁷,
  λ = 3.068601 (2×10⁻⁵ relative) and Δ = 1.138994 (10⁻⁴). D = 11, η = 0.3: λ = 3.112655 (k_c = 15), 3.112436
  (k_c = 23), 3.112305 (k_c = 15 with horizon series of order 30 evaluated at u = 0.04 instead of order 16 at 0.01); at
  D = 10 the longer horizon series gives 3.081369 against 3.081424. So the D = 10.5 and 11 values do not depend on
  resolution, prior or horizon treatment beyond about 10⁻⁴. At η = 1 the two D = 10.475 values are one solution
  displaced along the band, at Δ = 1.0201048 on the kernel (§11, #845).
- **The gauge root drifts above D ≈ 8** (`data/sigdss_roots.jsonl`). The horizon-relabelling mode has the exact rate
  λ_g = mean(1 − c_x(τ, 1)), and det M vanishes there to 5×10⁻⁷ at D = 6. At η = 0.3 the real root near λ_g lies at
  0.80907 (λ_g = 0.80916, D = 8), 0.80872 (0.80787, D = 9), 0.87131 (0.80683, D = 10) and 1.06271 (0.81164, D = 11), and
  no other root lies in 0.05 ≤ λ ≤ 1.6 at D = 10 and 11. The departure, 9×10⁻⁵, 9×10⁻⁴, 0.064, 0.25, is the same with the
  longer horizon series (1.06371 at D = 11), so it is not a horizon-series artifact. Either the mode matrix becomes
  inaccurate in this direction above D ≈ 9, growing roughly tenfold per unit D like the near-null band, or a real mode
  crosses near λ_g and the two mix. The kernel settles it: its gauge root lies within 5×10⁻¹⁴ of λ_g at all 20 states
  from D 6 to 11, and a scan of 35 rates on 0.2 ≤ λ ≤ 7 at D 11 finds only the gauge root and λ (#918). So the drift
  is sigdss's mode matrix, not a second mode.
- **The near-null band** ([`sigdss_svd.py`](../solver/matter/sigdss_svd.py), `data/sigdss_svd.jsonl`). At D = 9, η = 1
  the smallest singular values of the Jacobian are 1.5×10⁻¹⁰, 6.6×10⁻¹⁰, 1.8×10⁻⁹, 5.3×10⁻⁹ relative (in Re/Im pairs),
  with singular vectors almost entirely in the centre datum q(τ), harmonics k = 7–11, and Δ components below 10⁻⁶. This
  is the "junk" band of the main solver (solver/notes.md: evanescent high-harmonic perturbations near the centre), here
  already at D ≈ 9 for the hedgehog. It is why Newton stalls at |F| ≈ 10⁻⁸ above D ≈ 9 without the smoothness prior,
  why the k_c = 15 constraint grows above D ≈ 9.7, and why the first marches stopped near D = 10.5 (§5). The prior
  itself moves the solution little: re-converging the D = 9 (η = 1) and D = 8 (η = 0.3) solutions with it changes Δ by
  1.4×10⁻⁸ and 1×10⁻⁹. The ℓ = 1 agent's k_c = 23 march with the prior stalls at D ≈ 9.2–9.8 in the same way (their
  `logs/march_l1_kc23m.log`).
- **Half-period symmetry** ([`sigdss_parity.py`](../solver/matter/sigdss_parity.py), `data/sigdss_parity.jsonl`). At
  D = 6, η = 1 the symmetric solution is moved to a layout in which every field carries all harmonics 0 … 15 (2016
  unknowns instead of 1015). Its residual is the same (1.7×10⁻¹⁰). The harmonics forbidden by u(τ + Δ/2) = −u(τ) were
  then perturbed by 2×10⁻² (relative 10⁻³ per field) and Newton run without the symmetry: it returns to |F| = 7×10⁻¹⁵
  with the forbidden harmonics at 5×10⁻¹⁰ and Δ unchanged to 3×10⁻¹⁰. So the symmetric solution is an isolated solution
  of the unrestricted problem, as the evolutions of HLPTA00 and LTHA02 indicate.
- **Unstable modes** (`data/sigdss_roots.jsonl`). At D = 6, η = 1 the sign changes of det M(λ) on 0.2 ≤ λ ≤ 7.4 (10
  grid points, refined) are λ = 0.848495, equal to the gauge rate λ_g = 0.8484955, and λ = 3.806224: one physical real
  unstable mode. Not checked: complex growth rates, and real ones of the opposite parity sector (perturbations that
  break the half-period symmetry); an argument-principle count over a strip of height 2ω, prepared in
  [`sigdss_count.py`](../solver/matter/sigdss_count.py), was too expensive for the shared machine (§9). At D = 4,
  Lechner's thesis reports one unstable mode of the DSS solution, and the γ found here matches the evolutions, which
  select the solution with one unstable mode.
- **Growth-rate root finding.** The first version of the root finder (a secant on det M) stopped at its iteration cap
  at two points, 3% and 8% from the root (D = 4 and 5.5 at η = 1); those values are discarded (records with
  `last_step` above 10⁻³ in the jsonl files) and were recomputed.

## 7. Large D: what the data allow

**Fits of λ(D)** ([`sigdss_fit.py`](../solver/matter/sigdss_fit.py); `data/sigdss_fit_lam_eta1.json`,
`data/sigdss_fit_lam_eta0.3.json`, `data/sigdss_fit_lam_l1ref.json`), D ≤ 9, λ = λ∞ + Σ_{k ≤ m} c_k n⁻ᵏ free, against
λ = 2 + Σ_{k ≤ m+1} c_k n⁻ᵏ (same number of parameters), rms residuals:

| coupling | D range | m | λ∞ (free) | rms free | rms with λ∞ = 2 |
|---|---|---|---|---|---|
| η = 1 | 5–9 (6 points) | 1 | 1.758 | 6.8e-2 | 5.0e-2 |
| | | 2 | 2.736 | 8.9e-3 | 2.1e-3 |
| | | 3 | 2.141 | 4.7e-4 | 8.4e-4 |
| | | 4 (1 dof) | 2.311 | 1.8e-5 | 1.3e-4 |
| | 6–9 (4 points) | 1 | 2.019 | 1.6e-2 | 1.6e-2 |
| η = 0.3 | 5–9 (6 points) | 1 | 1.870 | 5.5e-2 | 4.5e-2 |
| | | 2 | 2.660 | 7.7e-3 | 2.2e-3 |
| | | 3 | 2.147 | 5.3e-4 | 9.1e-4 |
| | | 4 (1 dof) | 2.337 | 6.5e-5 | 9.8e-5 |
| | 6–9 (4 points) | 1 | 2.081 | 1.2e-2 | 1.5e-2 |
| ℓ = 1 (reference) | 5–9 (5 points) | 1 | 1.731 | 6.6e-2 | 4.6e-2 |
| | | 2 | 2.658 | 6.6e-3 | 1.8e-3 |

- **The free λ∞ moves by ±0.5 with the number of terms**, and imposing λ∞ = 2 fits as well or better at m ≤ 2 and is
  within a factor 1.8 at m = 3. With four powers (one degree of freedom left) the free fits give 2.31 (η = 1) and 2.34
  (η = 0.3) and the λ∞ = 2 fits are 7 and 1.5 times worse; but at η = 1 the factor drops to 2 (λ∞ = 2.29) when the D = 9
  value is replaced by its k_c = 23 value, a change of 4×10⁻⁴, so this is not robust. The spread over fit choices,
  λ∞ ≈ 1.7–2.7, i.e. γ∞ ≈ 0.37–0.57, is the honest range; it is not a statistical error bar.
- **Adding D = 10 makes it worse** (`data/sigdss_fit_lam_eta1_D10.json`, `..._eta0.3_D10.json`): with D = 5–10 the free
  λ∞ is 1.82, 2.59, 1.91, 1.34 (η = 1) and 1.95, 2.65, 2.41, 3.19 (η = 0.3) for m = 1–4, with residuals of 3–5×10⁻³ at
  m = 3–4, ten times those on D ≤ 9. The D = 10 values are accurate (k_c = 23), so this is the curvature change of λ(D)
  near D ≈ 9.5 (§5): low-order expansions in 1/n do not describe λ(D) across D = 5–10.
- **Planted control** (same code path, same D grid, Gaussian noise 10⁻⁴; `--plant`): data made from
  λ = 2.3 + 6.5/n − 3/n² + 12/n³ give free λ∞ = 2.154, 2.444, 2.297 for m = 1, 2, 3, and the λ∞ = 2 fit is rejected at
  m = 3 (rms 7.6×10⁻⁴ against 5.8×10⁻⁵); data made with λ∞ = 2 (2 + 8.5/n − 8/n² + 15/n³) give 2.037, 2.180, 1.997
  and the λ∞ = 2 fit is as good (6.3×10⁻⁵ against 5.8×10⁻⁵). So the method separates λ∞ = 2.3 from 2 on D ≤ 9 when
  three powers of 1/n describe the data. On the real data they do not: the three-power free fit leaves residuals of
  5×10⁻⁴ that alternate in sign from point to point (truncation, not noise; the resolution error of λ is 3×10⁻⁶ at
  D = 6 and 4×10⁻⁴ at D = 9, from the k_c = 23 checks), so higher powers matter and the extrapolation is not
  controlled. The scalar needed D ≥ 24 and seven powers for 10⁻⁵ (GAMMA.md); D ≤ 9 is far from
  that.
- **The difference from the ℓ = 1 multiplet** ([`sigdss_diff.py`](../solver/matter/sigdss_diff.py),
  `data/sigdss_diff.json`) is smoother than either curve:

| D | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|
| γ(η = 1) − γ(ℓ = 1) | −0.00327 | −0.00286 | −0.00284 | −0.00299 | −0.00313 | −0.00330 |
| γ(η = 0.3) − γ(ℓ = 1) | −0.00339 | −0.00983 | −0.01460 | −0.01624 | −0.01654 | −0.01636 |

At η = 1 the offset is −0.003 at every D from 4 to 9; at η = 0.3 it grows to −0.0165 by D = 8 and is flat or slightly
decreasing in magnitude at D = 9. Fits in 1/n over D ≥ 5, 6, 7 with 0–2 powers give d∞ between −0.0030 and −0.0048 at
η = 1 and between −0.008 and −0.022 at η = 0.3 (spread over fit choices; the two-power fits on 4–5 points are the least
reliable). The ℓ = 1 values are another agent's work in progress at k_c = 23; the σ-model's k_c = 15 values differ from
k_c = 23 by at most 4×10⁻⁴ in λ (5×10⁻⁵ in γ) at D ≤ 9, well below the offsets.

## 8. Verdict

**Does γ∞ differ from 1/2 for the σ-model?** Not settled by these data.

- The DSS branch exists and was continued, without a fold, from D = 4 to D = 10 at η = 1 and η = 0.3, with one real
  unstable mode where this was checked (D = 6) and k_c = 23 checks at D = 6, 9, 10 (computed); at η = 0.3 it continues
  smoothly to D = 10.5 (preliminary). Unlike the CSS branch (fold at D = 8.544 for η = 0.14, SIGMA.md) it shows no sign
  of ending, so it is the candidate for a D = ∞ limit, as STRUCTURE.md expected. Its survival to large D is not
  established: above D ≈ 10 the near-null band of the centre data makes the solver unreliable. At D = 10.475 for
  η = 1 it gave two values of Δ for one solution (§11, #845).
- γ(D) rises monotonically, 0.116 → 0.342 (η = 1) and 0.116 → 0.325 (η = 0.3) between D = 4 and 10 by sigdss (the
  kernel gives 0.3397 and 0.3270 at D = 10, #918), with a change of
  curvature near D ≈ 9.5. On the kernel it keeps rising at every step to D = 13, to 0.352532 (η = 0.3) and 0.364048
  (η = 1), with λ's slope there −0.054 and −0.048 per unit D and still easing (§11, #918, #928); sigdss's maximum near
  D = 10.5 was its own. Extrapolations from
  D ≤ 9 give γ∞ anywhere in about 0.37–0.57, fits with λ∞ = 2 imposed are as good as free ones, and adding D = 10 makes
  all fits worse. So γ∞ = 1/2 is neither confirmed nor excluded (not established). The kernel's points do not show
  where λ levels off, so γ∞ needs a fit to them with its own planted test.
- What the data do support is the structural half of the prediction at finite D: the σ-model's γ(D) depends on η and
  lies below the ℓ = 1 multiplet's by an amount that is nearly independent of D for 6 ≤ D ≤ 9 (−0.003 at η = 1, −0.016 at
  η = 0.3) and grows as η decreases, i.e. it vanishes in the direction η → ∞ where the σ-model becomes the multiplet.
  If these offsets persisted to D = ∞, the σ-model and the multiplet could not both have γ∞ = 1/2, which is the
  prediction's content (γ∞ is not protected and depends on η). The persistence is an extrapolation from D ≤ 9 (argued,
  not established).

## 9. Open issues and a proposed local-machine task

- **Larger D.** The decisive data are γ(D) for D ≈ 10–30 at two or more couplings. With k_c = 15 the solver becomes
  unreliable above D ≈ 10 (§5–6), and the near-null centre-harmonic band appears already at D ≈ 9. Proposed for the
  local machine (several hours, 2–4 threads, one process each): continue `sigdss_run.py cont ... --reg 1e-7` (prior in
  the tangent too) at k_c = 23 and 31 from the saved solutions (`data/sigdss_sol_m1up_D10.0000_eta1.0000.npy`,
  `data/sigdss_sol_m03hi_D11.0000_eta0.3000.npy`), with the long horizon series of `solver/spec_long.py` (matching node
  0.6, Ks ≥ 60) that carried the scalar to D ≈ 30; compare two prior strengths (10⁻⁸, 10⁻⁷) at each target, since the
  prior acts in the same harmonics as the near-null band; and run the ℓ = 1 multiplet (η = ∞) on the same grid with the
  same code so that the offsets of §7 can be extrapolated. Pilot: η = 1 from D = 10 to 10.5 at k_c = 23, which must
  reproduce a single smooth branch (the k_c = 15 runs gave two values at D = 10.475, one solution on the kernel, #845);
  stop condition: two solutions at the same D, constraint above 10⁻³, or three failed steps in a row.
- **λ(D) past D = 13.** On the kernel λ falls through D = 13 at both couplings (§11, #928), and sigdss's turn and
  gauge-root drift were sigdss's (§5, §6, #918). Whether λ(D) keeps falling toward 2 (γ rising toward 1/2), or levels
  off, needs the chain past D = 13 and a fit with a planted test.
- **Mode count.** Complex growth rates and the opposite parity sector were not counted (§6). `sigdss_count.py`
  (argument principle over Re λ ∈ [0.05, 12], −ω/2 ≤ Im λ ≤ 3ω/2, light-cone resonance poles removed) is ready but not
  run or tested; at k_c = 15 it needs a few hundred complex mode matrices.
- **D = ∞ inner selection** (task item 4) was not attempted.
- **η → ∞ check at large D.** The offsets of §7 use the ℓ = 1 agent's values; a run of this solver at η = ∞ (it
  reproduces their D = 4 solution to 10⁻¹⁵) would make the comparison self-contained.
- **η_c(D).** The DSS–CSS transition was located only at D = 4 (η_c = 0.170). Where it goes with D, and whether the DSS
  branch at fixed small η meets the CSS branch, was not followed.

## 10. Scripts and data

All in [`solver/matter/`](../solver/matter/), run from that directory with `nice -n 10 python3 <script>`, single process.
Data in `solver/matter/data/` (prefix `sigdss_`).

| Script | What it does |
|---|---|
| `sigdss_solver.py` | the σ-model DSS solver (class `SigDSS`), root finders for λ (`lam_model`, `lam_root`), `make` |
| `sigdss_run.py cont TAG SEED --par eps or D ...` | continuation in η⁻¹ or D, with λ at target points (`sigdss_{TAG}.jsonl`, `sigdss_sol_{TAG}_*.npy`, `sigdss_{TAG}.npz`) |
| `sigdss_run.py lam`, `roots`, `refine` | growth rate near a guess; all real roots on a grid; regrid to another k_c, re-solve, λ |
| `sigdss_parity.py SOL D eps kc` | the half-period symmetry check (§6) |
| `sigdss_svd.py SOL D eps kc` | weakest Jacobian directions (§6) |
| `sigdss_count.py SOL D eps kc` | argument-principle mode count (prepared, not run) |
| `sigdss_etac.py 0.195` | D = 4 fit of Δ(η) near η_c; the argument is the largest η of the first window (§4) |
| `sigdss_fit.py FILES --eps E [--plant ...]` | fits of λ(D) with λ∞ free and fixed, planted controls |
| `sigdss_diff.py` | γ(σ) − γ(ℓ = 1) and its fits |
| `sigdss_tables.py` | tables from all jsonl files; `sigdss_tables.py tangent`: secant tangents and centre harmonics along the marches (§5) |

Data: `sigdss_d4eta15.jsonl` (D = 4 against η), `sigdss_lam_d4b.jsonl`, `sigdss_lam_pts.jsonl` (growth rates at D = 4,
5, 5.5), `sigdss_m1up*.jsonl` and `sigdss_m03up*.jsonl` (the D marches at η = 1 and 0.3), `sigdss_m1hi.jsonl` and
`sigdss_m03hi.jsonl` (D = 10–11 with the stronger prior), `sigdss_refine_kc23.jsonl`, `sigdss_refine_reg8.jsonl`,
`sigdss_refine_ks30.jsonl`, `sigdss_lam_kc23.jsonl` (the checks of §6),
`sigdss_parity.jsonl`, `sigdss_roots.jsonl`, `sigdss_svd.jsonl`, `sigdss_fit_*.json`, `sigdss_diff.json`,
`sigdss_etac_d4.json`, `sigdss_l1_reference.jsonl` (the ℓ = 1 agent's values, copied), `sigdss_seed_*.npy` (their
solutions used as seeds, copied), solutions `sigdss_sol_*.npy`, logs `sigdss_log_*.txt`. The record files from before
the root-finder fix (`sigdss_lam_d4.jsonl`, `sigdss_m1up_part1.jsonl`) contain two unconverged growth rates, marked by
`last_step` above 10⁻³.

## 11. Δ(η) at D = 4 on the multishoot kernel

#639 recomputed Δ(η) at D = 4 with a second solver that shares no code with `sigdss_solver.py`. It solves the
equations of §2 on the multishoot engine in double-double, as hp does for the scalar. Raw output is in the raw-data
repository's `I639-mac/` (commit 09204498). Its results are numerical evidence.

**The kernel.** [`sigma_ms/`](sigma_ms/) is a crate of its own (`sigmams`), copied from hp's `model.rs` and adapted;
hp is not touched. It carries five fields (p, m, a, c, ψ) on the half τ-grid of M collocation points, which holds the
odd harmonics up to M − 1. Products are not truncated.

- Between 21 nodes, from x = 0.001 to 0.98, the solution is carried by Taylor steps in x of order 36. The steps are
  planned so that each step's last terms stay below 10⁻³².
- The centre series (ψ ≈ qx, p ≈ m ≈ qx, the ℓ = 1 order-k system of §2) is summed at x = 0.001, and the horizon series
  at u = 0.02. Both run to order 80, and their tails are below 10⁻⁵⁵.
- σ and γ enter the Taylor recursion through dσ = γ dψ and dγ = −κ²σ dψ. Their order-0 values come from the series of
  sin s/s and cos s in s² = κ²ψ², so η = ∞ is the same code with σ = ψ.
- The Jacobian is exact, by forward-mode duals. Newton runs in double-double, with the exact Jacobian at M = 32 and with
  the f64 Jacobian in staircase storage at M = 48 and 64. The f64 Jacobian has the same root, at a contraction of 10⁻⁶ or
  better per step near it.
- The Taylor steps are planned again after each Newton step. A seed that is not a solution has singular components near
  the horizon, where x − c is small. So its plan has about 550 steps, against 233 at the solution (M = 32).
- Each coupling is seeded by the secant in ε = 1/η through the two couplings before it (`chain.py`). A run takes 3–6
  Newton steps and 3–22 minutes on 2–4 threads.

**Planted truth** (`sigma_ms/planted.py`, M = 8). The manufactured fields are polynomials in x with τ-dependent
coefficients, with ψ = qx. Their sources are formed in mpmath from the closed forms σ² = (1 − cos 2βx)/(2κ²) and
σγ = sin(2βx)/(2κ), β = κq, so they share no code with the recursions. The planted state solves the discrete system
to max |F| = 6.8×10⁻³², which checks the centre series, the Taylor recursion and the horizon series term by term. From
a 10⁻³ perturbation, Newton reaches |F| = 9.9×10⁻³² in 7 steps, with max |z − z*| = 1.5×10⁻²⁹ and
Δ − Δ* = 1.5×10⁻²⁹. Each of four controls makes the check fail:

| control | what fails |
|---|---|
| κ² of γ's recursion in the Taylor steps scaled by 1 + 2⁻³⁰ | Δ − Δ* = −6.2×10⁻¹² |
| 2n of a³σ² in 2x a_x scaled by 1 + 2⁻³⁰ | Δ − Δ* = 1.3×10⁻¹⁰ |
| one Jacobian column without its block derivative | linear convergence: \|F\| = 1.65×10⁻²⁸ after 10 steps |
| the quad-double residual reading the state in double-double | the quad-double \|F\| stops at 5.8×10⁻³³ |

The quad-double Newton on the planted problem reaches |F| = 1.3×10⁻⁵⁸, and its Δ is within 1.7×10⁻²⁹ of the
double-double one. The planted truth itself is exact only to double-double rounding (cond J ≈ 8×10³ here). At M = 16
the unmutated check passes as well: 7 Newton steps, max |z − z*| = 2.0×10⁻²⁹, Δ − Δ* = −7.0×10⁻³⁰.
These figures are `data/planted.csv`, on multidouble 10.11.0.

**Results** (`sigma_ms/data/delta_eta.csv`, from `sigma_ms/tables.py`). Every run converged to max |F| ≤ 2.7×10⁻²⁹.
The ψ-constraint is not imposed. It is 1.2×10⁻¹⁴ to 3.5×10⁻¹⁴ of max |p| at every point, against 1.5×10⁻⁴ to
2.0×10⁻⁴ for sigdss at k_c = 39.

| η | Δ, M = 32 | Δ, M = 48 | M = 48 − 32 | sigdss, k_c = 39 | M = 48 − k_c 39 | k_c 39 − 23 |
|---|---|---|---|---|---|---|
| 5 | 0.45981785434 | 0.45981784128 | −1.31×10⁻⁸ | 0.4598178425 | −1.2×10⁻⁹ | −3.35×10⁻⁶ |
| 6 | 0.45981081171 | 0.45981079389 | −1.78×10⁻⁸ | 0.4598107952 | −1.3×10⁻⁹ | −3.50×10⁻⁶ |
| 7 | 0.45980938401 | 0.45980936217 | −2.18×10⁻⁸ | 0.4598093636 | −1.4×10⁻⁹ | −3.62×10⁻⁶ |
| 8.5 | 0.45981108547 | 0.45981105877 | −2.67×10⁻⁸ | 0.4598110603 | −1.5×10⁻⁹ | −3.74×10⁻⁶ |
| 10 | 0.45981421418 | 0.45981418368 | −3.05×10⁻⁸ | 0.4598141853 | −1.6×10⁻⁹ | −3.83×10⁻⁶ |
| 14 | 0.45982261021 | 0.45982257284 | −3.74×10⁻⁸ | 0.4598225746 | −1.7×10⁻⁹ | −3.98×10⁻⁶ |
| 20 | 0.45983156970 | 0.45983152655 | −4.32×10⁻⁸ | 0.4598315284 | −1.9×10⁻⁹ | −4.09×10⁻⁶ |
| ∞ | 0.45986115865 | 0.45986109977 | −5.89×10⁻⁸ | 0.4598611019 | −2.1×10⁻⁹ | −4.35×10⁻⁶ |

- **The resolution error.** M = 32 → 48 changes Δ by −1.3×10⁻⁸ to −5.9×10⁻⁸, the error of the M = 32 values.
  M = 48 → 64 changes it by 2.5×10⁻¹¹ at η = ∞ and 9.5×10⁻¹² at η = 7, the error estimate of the M = 48 values. That
  estimate is the next M's change, not a bound.
- **η = ∞.** M = 48 lies 2.1×10⁻⁹ below sigdss's k_c = 39 value 0.4598611019 and the ℓ = 1 multiplet's 0.4598611019.
  That solver's own k_c = 31 → 39 change is −9.83×10⁻⁸ (`data/l1_D4_kc31.jsonl`, `kc39`). If its k_c sequence is
  geometric, its limit lies 2.3×10⁻⁹ below k_c = 39, where M = 48 lies.
- **Against sigdss.** At every η, M = 48 lies 1.2×10⁻⁹ to 2.1×10⁻⁹ below sigdss's k_c = 39, 2,000 to 2,800 times
  less than sigdss's k_c = 23 → 39 change. The two solvers converge to the same Δ(η).
- **Two starts.** η = 7 at M = 32 started from sigdss's k_c = 39 state (raw `I639-mac/checks/`) and from the ε chain
  gives the same Δ to 6.2×10⁻³² (`sigma_ms/data/checks.csv`).
- **Quad double.** At η = 7 and M = 32, quad-double Newton (the quad-double residual, the f64 Jacobian) converges in
  three steps and moves Δ by 1.2×10⁻³¹, so the residual's double-double evaluation does not limit Δ at these M. The
  kernel's constants stay double-double in this run. Each stored state therefore solves the rounded equations of its
  own build, and the exact equations only to 6×10⁻³⁵. The limit is the double-double D matrix of the centre series.
  The effect of that rounding on Δ has not been measured.

  | max \|F\| | state solved on 4.2.1 | state solved on 10.11.0 |
  |---|---|---|
  | residual on multidouble 4.2.1, all rows | 1.1×10⁻⁵⁸ | 2.3×10⁻⁴¹ |
  | residual on multidouble 10.11.0, all rows | 2.3×10⁻⁴¹ | 1.0×10⁻⁵⁸ |
  | centre series' block, constants exact | 6.1×10⁻³⁵ | 6.1×10⁻³⁵ |
  | centre series' block, D in double-double, the rest exact | 1.8×10⁻³⁶ | 1.8×10⁻³⁶ |

  The two builds differ in the double-double division that gives the centre series' 1/det, which multidouble 9.0.0
  changed. The program that judges both divisions against exact arithmetic, with its `--mutate` control, is
  `I1326-msup-mm5/division/judge.py` in the raw-data repository
  [choptuik-large-d-raw2](https://github.com/nmoinvaz/choptuik-large-d-raw2).
  [`qd_floor.py`](sigma_ms/qd_floor.py) gives the table (`sigma_ms/data/qd_floor.csv`). From the repository root, with
  that repository cloned beside the checkout and `PYTHONPATH` on a build of the kernel:

  ```
  R=../choptuik-large-d-raw2/I1326-msup-mm5
  python3 matter/sigma_ms/qd_floor.py 10.11.0 4.2.1=$R/sm_old_eta/eta7_qd/sm_eta7_M32_qd.npz 10.11.0=$R/sm_new/eta7_qd/sm_eta7_M32_qd.npz [--mutate]
  ```

  The 4.2.1 rows come from the same command with `4.2.1` as the first argument and `PYTHONPATH` on a kernel built at
  2ef2876bc, before the move to multishoot 16.0.0.
- **The minimum.** The equations are entire functions of κ² = nε, so where the Jacobian is regular Δ is analytic
  in ε = 1/η (implicit function theorem), at ε = 0 too. So `sigma_ms/fit_min.py` fits polynomials in ε of degree 4–7
  through the eight couplings (the degree-6 one is quoted) and takes their minimum on 5 ≤ η ≤ 10. The fit was first
  run on planted data with a known minimum and noise of 10⁻⁹ (`fit_min.py --selftest`), where it returned the minimum
  within the spread over degrees. Two controls fire: a minimum outside the window gives no minimum, and one point
  shifted by 10⁻⁷ gives a residual twenty times the noise.

| | M = 32 | M = 48 | spread over degrees 4–7 (M = 48) |
|---|---|---|---|
| η_min | 6.97851 | 6.98019 | 6.9801938 to 6.9801973 |
| Δ_min | 0.45980938351 | 0.45980936174 | within 8×10⁻¹² |

  On the M = 48 data the degree-6 fit's largest residual is 1.9×10⁻¹⁶. The two error bars are of different kinds, and
  neither is an enclosure. The spread over degrees is an estimator range, 3.5×10⁻⁶ in η_min. The change between the
  M = 32 and M = 48 fits, 1.7×10⁻³ in η_min and −2.2×10⁻⁸ in Δ_min, is the resolution error of the M = 32 fit; for
  M = 48 it is an upper estimate. The M = 48 → 64 change is −4.3×10⁻⁴ times the M = 32 → 48 one at both η = 7 and
  ∞. If it keeps that shape at the other couplings, which were not run at M = 64, the M = 48 fit would move by about
  −7×10⁻⁷ in η_min and +9×10⁻¹² in Δ_min. #650 ran the other six couplings at M = 64 (macm3, raw `I650-macm3/`
  7f5b5cb1): |Δ(M = 64) − Δ(M = 48)| is 4.6×10⁻¹² to 1.93×10⁻¹¹, and the degree-6 fit's η_min moves to 6.9801930, by
  −8.8×10⁻⁷, with Δ_min moving by +9.4×10⁻¹², as projected. The parabolas of #633 through η = 6, 7 and 8.5 give 7.198, 7.089 and 6.983
  in η, ln η and 1/η at M = 48. The one in 1/η, the variable Δ is analytic in, is the closest, and the spread of
  6.94–7.20 quoted in notes/REVIEW_GHMG25.md D9 is mostly the three-point model's.

**Commands** (from the repository root). Build first with `PY=<python3> SITE=<dir> matter/sigma_ms/build.sh` and run
with `PYTHONPATH=<dir>`; the runs need the raw-data repository cloned beside the checkout
(`git clone https://github.com/nmoinvaz/choptuik-large-d-raw ../choptuik-large-d-raw`, and the same for
`choptuik-large-d-raw2`) and write into `OUT`:

```
python3 matter/sigma_ms/planted.py --M 8 [--mutate gamma|sigma_h|dropcol|qd_state]
python3 matter/sigma_ms/planted_band.py [--mutate noband|easy|root|gamma]
python3 matter/sigma_ms/fit_min.py --selftest
python3 matter/sigma_ms/run_eta.py --eta inf --M 32 --sigdss ../choptuik-large-d-raw/I623-win/data/sigdss_sol_ref_i623_kc39_etainf_D4.0000_etainf.npy --kc_seed 39 --out OUT --tag etainf_M32
python3 matter/sigma_ms/chain.py --M 32 --start OUT/sm_etainf_M32.npz --etas 20,14,10,8.5,7,6,5 --out OUT
python3 matter/sigma_ms/chain.py --M 48 --resample_from 32 --etas inf,20,14,10,8.5,7,6,5 --out OUT --extra "--jac mixed --jac_final mixed"
python3 matter/sigma_ms/tables.py ../choptuik-large-d-raw --csv matter/sigma_ms/data/delta_eta.csv --planted ../choptuik-large-d-raw2/I1326-msup-mm5/planted/planted_records.jsonl
python3 matter/sigma_ms/fit_min.py --records ../choptuik-large-d-raw/I639-mac/data/sm_records.jsonl --out matter/sigma_ms/data/fit_min.json
python3 matter/sigma_ms/chain_table.py ../choptuik-large-d-raw
python3 matter/sigma_ms/chain_table.py ../choptuik-large-d-raw --folder I917-mac --eta 1 --also I652-mac --Dmin 10 --D0 10.475 --ref I652-mac,I845-mac,I913-mac --sigdss solver/matter/data/sigdss_m1up.jsonl,solver/matter/data/sigdss_m1hi.jsonl
python3 matter/sigma_ms/chain_table.py ../choptuik-large-d-raw --folder I928-mac --eta 0.3 --also I916-mac --D0 11 --ref I916-mac --csv matter/sigma_ms/data/delta_D_eta0.3.csv
python3 matter/sigma_ms/chain_table.py ../choptuik-large-d-raw --folder I928-mac --eta 1 --also I652-mac,I917-mac --Dmin 10 --D0 11 --ref I917-mac --sigdss solver/matter/data/sigdss_m1up.jsonl,solver/matter/data/sigdss_m1hi.jsonl --csv matter/sigma_ms/data/delta_D_eta1.csv
python3 matter/sigma_ms/mode_check.py ../choptuik-large-d-raw/I652-mac/out/sm_eta1_D9_M32.npz [--mutate sigma_h|real_solve|vtau|rate_horizon|rate_lu|rate_centre|rate_steps]
python3 matter/sigma_ms/mode_lam.py ../choptuik-large-d-raw/I916-mac/out/sm_eta0.3_D9_M32.npz ../choptuik-large-d-raw/I916-mac/out/sm_eta0.3_D9.5_M32.npz --out OUT --guess 3.175316
python3 matter/sigma_ms/mode_table.py ../choptuik-large-d-raw [--mutate gauge|sigdss]
python3 matter/sigma_ms/mode_table.py ../choptuik-large-d-raw --folder I928-mac --also I918-mac --Dfine 11 --csv matter/sigma_ms/data/lam_D.csv [--mutate gauge|sigdss]
python3 matter/sigma_ms/mode_table.py ../choptuik-large-d-raw --folder I928-mac --also I918-mac --Dfine 11 --Dspread 13 [--mutate spread]
```

The runs of #639 took the same steps by other routes (the η = ∞ state at M = 48 from M = 32, then the ε chain at
M = 48 from it; η = 5 and 6 at M = 48 resampled from M = 32); the solutions do not depend on the route (two starts at
η = 7 agree to 6.2×10⁻³²).

**The chain in D at η = 1 (#652; xfkappa, raw `I652-mac/` 5a3d24b4, `table.md`).** The kernel's chain at M = 32 went
from D 4 to 10.475 with every point converged (|F| ≤ 4.2×10⁻²⁹, constraint ≤ 1.2×10⁻¹⁴) and no branch lost; 18
failed runs from D 8 on were recovered by halving the step, the smallest 1/128 at D 9.5625. Its Δ agrees with
sigdss's within 2.4×10⁻⁶ at D 5–8, then parts from it by +1.8×10⁻⁴ at D 9 and −2.7×10⁻³ at D 10. sigdss carried
its smoothness prior at D 10 but not at D 9 (reg 0 there, #846). Δ peaks near D 9 at 1.02708 and is 1.0201048000 at
D 10.475, between §5's two f64 values there (1.0340 and 0.9935). With `newton_solve` neither of those, nor a zero-order
seed from the chain's D 10.4375, converges at 10.475: each walks along §6's near-null band (smallest pivots 10⁻⁸ to
10⁻¹¹). With the deflated Newton below both converge, to the chain's point.

```
python3 matter/sigma_ms/chain.py --M 32 --start <D 7.0625 state> --start2 <D 7 state> --eta 1 --D_from 7.0625 \
    --D_to 10.475 --out OUT
```

**A deflated Newton for starts on the band (#845; raw `I845-mac/`).** `smdriver.newton_band` is a Lyapunov–Schmidt
corrector with a line search: Keller's Method III with his bordering algorithm [K87], design 2 of
[notes/LIT_REVIEW.md](../notes/LIT_REVIEW.md)'s addendum of #527. Each iteration takes Newton's exact step and an
f64 SVD of the dense Jacobian. The singular vectors below 10⁻⁶ of the largest singular value span the band. The
residual splits into the band's part B and the resolved rows' part S, and the step into its band part and the rest:

- While S exceeds a tenth of B, the step is Newton's without its band part, halved until S falls.
- After that a band step is added, limited in length. Up to ten chord steps, each without its band part, remove
  what the move leaves in the resolved rows. The step is accepted when B has fallen, and shortened otherwise.

Two refinements came from start A below, where Newton's band step is 10² to 10⁴ long:

- **The split has a floor.** The f64 vectors span the band to about 10⁻¹⁴, so removing a band step of length ℓ leaves
  E ≈ 1.5×10⁻¹⁴ ℓ in the resolved rows. E is computed from the image of the held-back band step, formed in
  double-double, and S is asked to come down to 2E, not below it. Each chord step proposes the held-back band step
  again, and that part is taken off exactly before the rest is projected.
- **The band step is damped inside the band.** The band gets its own basis from the reduced Jacobian UᵀJV, formed in
  double-double, with reduced singular values s_i from 3.6×10⁻¹⁰ down to 6×10⁻¹⁸. The step in direction i is Newton's
  times s_i²/(s_i² + μ²), with μ set by the length limit: the directions the Jacobian resolves best move first. At
  start A the four best-resolved directions hold 97% of B² and 0.2% of the squared length of Newton's band step.
  Scaled as a whole, that step spends its length on the deepest directions: a run that did so gained 2.4% of B per
  iteration and was stalling after 29, and the damped step converged in 11 band iterations.

No term is added to the equations: near the root the steps are Newton's own, and a converged state has max |F| below
10⁻²⁸ in the chain's system. A step judged by |F| cannot walk the band. A move of length δ along it lowers B by σδ and
leaves a residual cδ² in the resolved rows, c their curvature. So |F|² falls only while δ³ < 2Bσ/c², a bound that
shrinks as B falls, and the walk slows without end. A first version, a trust region on |F|₂ in the singular basis,
stalled on the toy below in this way. sigdss's Levenberg–Marquardt walks (below) judge their steps by |F| too, so this
may be how they stall (*inferred*).

[`planted_band.py`](sigma_ms/planted_band.py) plants a root in a toy of 12 unknowns whose Jacobian has three singular
values of 10⁻⁸ to 10⁻¹⁰, with a start from which Newton's step is 2.7×10⁶ long (`data/planted_band.json`):

| check, as planned before the runs | result |
|---|---|
| A, `newton_band` converges within 40 iterations, max \|z − z\*\| < 10⁻¹⁸ | 9 iterations, max \|F\| 6.2×10⁻⁴⁶, max \|z − z\*\| 2.2×10⁻³⁶ |
| B, `newton_solve` stalls | stops at its first step: no decrease down to λ = 2⁻¹⁰, as starts A and B of #652 did |
| C, the control with nothing deflated does not converge in 40 iterations | max \|F\| 2.6×10⁻⁴, band coordinates walked from 0.3 to 1.7 |
| D, the kernel's planted problem (M = 8) through the deflated path | 7 iterations, 8 directions deflated, max \|z − z\*\| 1.4×10⁻²⁹, \|ΔΔ\| 1.4×10⁻²⁹ |

Its four mutations each fail the test: `noband` fails A, `easy` (no band in the toy) fails B and C, `root` fails A,
and `gamma` (the kernel's recursion mutated) fails D with max |z − z\*| = 6.2×10⁻¹². C's criterion was rewritten after
its first run, and the script's header says how. The planted test covers the deflation, the chord corrections and the convergence
test. It does not see the damping inside the band, the split's floor, the held-back step taken off a chord step, or
B's fall in the acceptance rule: four mutations of these pass it (#922, F1). A converged state is still judged by its
residual alone, so no value rests on them.

**Starts A and B at D 10.475 both converge to the chain's solution (#845; raw `I845-mac/`).** §5's two sigdss states
at η = 1, taken to the kernel at M = 32 with `run_eta.py --solver band`:

| start | sigdss's Δ | iterations | max \|F\| | Δ | minus the chain's |
|---|---|---|---|---|---|
| B | 0.9934860 | 2 resolved, 16 band | 6.3×10⁻²⁹ | 1.020104800025154887012 | −3.2×10⁻²⁰ |
| B, one more Newton step | | | 1.4×10⁻³¹ | 1.020104800025154887044169 | +6.7×10⁻²⁴ |
| A | 1.0340058 | 5 resolved, 11 band | 6.5×10⁻²⁹ | 1.020104800025154886997 | −4.7×10⁻²⁰ |
| A, one more Newton step | | | 9.9×10⁻³² | 1.020104800025154887044174 | +1.1×10⁻²³ |
| the chain (#652) | | | 1.4×10⁻³¹ | 1.020104800025154887044163 | |

So neither is a second solution: each lies on the band of the chain's solution, and the walks carried Δ by +0.0266
and −0.0139 to it. The two agree with each other to 4.6×10⁻²⁴ in Δ after the extra step. This does not show that
D 10.475 has no other solution, only that §5's two values do not mark one. The band is 32 singular values below 10⁻¹⁰
of the largest, then a gap to 10⁻⁴. 32 is M, 89% of the band lies in the centre datum q, and its largest Δ component
is 0.071 at the solution (0.059 to 0.083 over the D 10.475 runs; #922). At the converged states q is fixed only to 5×10⁻¹⁶ (A, B and the chain differ by that much there, at
residuals of 10⁻³¹), while c₀ agrees to 5×10⁻²⁰, the rest of the state to 2×10⁻¹⁷ and Δ to 10⁻²³.

Start B converged with the first version of the band step, Newton's band step scaled as a whole, which was 2 to 9
long there. Start A's is 1.2×10⁴ long at the seed and 73 when the band steps begin. Run 4, with the two refinements
above, took these band steps (S, E and B before the step, lengths in |z|₂, where |z|₂ = 35.5):

| iteration | S | E | B | band step taken, of Newton's | Δ after |
|---|---|---|---|---|---|
| 5 | 5.2×10⁻¹² | 1.1×10⁻¹² | 8.11×10⁻¹¹ | 0.36 of 73 | 1.0187254 |
| 6 | 5.7×10⁻¹³ | 1.4×10⁻¹³ | 2.26×10⁻¹¹ | 0.72 of 8.9 | 1.0209673 |
| 7 | 5.5×10⁻¹³ | 1.2×10⁻¹³ | 7.54×10⁻¹² | 1.4 of 7.3 | 1.0209605 |
| 8 | 1.7×10⁻¹³ | 1.0×10⁻¹³ | 6.69×10⁻¹² | 1.4 of 5.7 | 1.0201206 |
| 9 | 2.7×10⁻¹³ | 7.1×10⁻¹⁴ | 4.53×10⁻¹² | 1.4 of 4.6 | 1.0201124 |
| 10 | 8.6×10⁻¹⁴ | 5.2×10⁻¹⁴ | 2.67×10⁻¹² | 1.4 of 3.5 | 1.0200891 |
| 11 | 4.3×10⁻¹⁴ | 3.6×10⁻¹⁴ | 1.51×10⁻¹² | 1.4 of 2.2 | 1.0200695 |
| 12 | 1.6×10⁻¹⁴ | 1.3×10⁻¹⁴ | 1.28×10⁻¹² | 0.88, all of it | 1.0200926 |
| 13 | 8.7×10⁻¹⁶ | 7.3×10⁻¹⁶ | 3.49×10⁻¹³ | 0.047, all | 1.0201047 |
| 14 | 1.2×10⁻¹⁷ | 1.3×10⁻¹⁷ | 1.23×10⁻¹⁵ | 7.9×10⁻⁴, all | 1.0201048 |
| 15 | 1.2×10⁻²¹ | 1.3×10⁻²¹ | 1.85×10⁻¹⁹ | 7.8×10⁻⁸, all | 1.0201048 |

B is 5.8×10⁻²⁸ after the last step. Three earlier runs of start A were stopped (raw `I845-mac/README.md`): run 1 on the
code that solved B (11 iterations, S at the split's floor, 2% of B per iteration, Δ at 1.02997), run 2 on a left space
taken from J·V, which mixed S into B (4 iterations), and run 3 with the floor but the band step scaled as a whole (29
iterations, B from 8.1×10⁻¹¹ to 4.4×10⁻¹¹ and stalling, Newton's band step grown to 170, Δ at 1.02072).

**sigdss seeded from the kernel's chain (#846, #859; winb, raw `I846-winb/` eea37726 and `I859-winb/` e94d22a0).**
[`sigma_ms/to_sigdss.py`](sigma_ms/to_sigdss.py) maps a kernel state onto sigdss's nodes and harmonics. Its round
trip of sigdss's D 9 solution returns it to 2×10⁻¹⁶, and a τ shift or a wrong parity fails. The kernel's D 9 and 10
states solve sigdss's k_c = 15 system to |F| = 6.1×10⁻⁷ and 7.6×10⁻⁷. From them sigdss's Levenberg–Marquardt walks
along §6's near-null band and stalls before it converges. [`sigdss_band.py`](../solver/matter/sigdss_band.py) bounds
how far Δ can still move at a state's residual by W = g|F|, with g = |e_Δᵀ J⁻¹|. W at the walks' ends is 1.0×10⁻⁵ to
1.2×10⁻³, against the 10⁻⁶ that would count as settled, so these values are numerical evidence:

| D | k_c 15, from the kernel | k_c 23, from the kernel | the kernel, M = 32 | sigdss's march, k_c 15 |
|---|---|---|---|---|
| 9 | 1.0269062 | 1.0270514 | 1.0270833 | 1.0269044 (no prior) |
| 10 | 1.0220820 | 1.0232026 | 1.0234372 | 1.0261416 (prior 10⁻⁸) |

- **At D 9 the two solvers have the same solution, and the gap is sigdss's τ truncation.** The k_c = 15 walk ends
  1.8×10⁻⁶ from sigdss's own root, and its Newton step lands on it (1.0269044). The two lie 1.4×10⁻³ apart in the
  state but 1.8×10⁻⁶ apart in Δ, so the band moves the high harmonics, not Δ. The gap to the kernel, 1.77×10⁻⁴, falls
  5.5 times from k_c = 15 to 23.
- **At D 10 the prior moved sigdss's Δ by 3×10⁻³ to 5×10⁻³.** The march's state has |F| = 4.1×10⁻⁹ in the system
  without the prior, with a Newton step of −4.4×10⁻³ in Δ. Without the prior the k_c = 15 walk ends 4.06×10⁻³ below
  the march's value (W = 1.2×10⁻³). The gap to the kernel falls 5.8 times from k_c = 15 to 23. So §5's η = 1 values
  at D 10 and 10.5 carry the prior's bias, and the kernel's chain is the better value there.

**At η = 0.3, without the prior (#892; rpi5, raw `I892-rpi5/` 11007115).** The march's states at η = 0.3 were taken into
the system without the prior: `width` at each, then a walk of up to 150 Jacobians from each prior-carrying state. The
control at D 8.0, solved without the prior, holds: its walk moves Δ by 6.2×10⁻¹⁰ against W = 6.6×10⁻⁸.

| state (§5) | prior | march Δ | \|F\| without it | W | walk's end − march | reading |
|---|---|---|---|---|---|---|
| D 9.0 | 10⁻⁸ | 1.164945055 | 3.4×10⁻¹² | 1.7×10⁻⁶ | −2×10⁻¹⁶ (settled) | prior-free |
| D 10.0 | 10⁻⁸ | 1.154559202 | 3.2×10⁻⁹ | 5.0×10⁻³ | −8.1×10⁻⁴ after 150, still falling | undecided |
| D 10.5 | 10⁻⁸ | 1.112502242 | 8.4×10⁻⁷ | 6.1 | +2.6×10⁻³, still rising | prior-held |
| D 10.5, branch m03hi | 10⁻⁷ | 1.139109365 | 2.6×10⁻⁹ | 6.3×10⁻³ | −1.4×10⁻³, stalled | prior-held |
| D 11.0, branch m03hi | 10⁻⁷ | 1.117461404 | 1.2×10⁻⁸ | 0.46 | −1.5×10⁻³, stalled | prior-held |

The two m03hi walks ended on a stall while Δ still moved by about 2×10⁻⁵ per Jacobian, so their ends are not settled
values, and their readings rest on the 10⁻³ line inside the march states' W. At D 10, Newton's step from the walk's end
adds about −2×10⁻³. So from D 10 on, §5's η = 0.3 points depend on the prior by 10⁻³ or more, and the turn of λ(D)
near D 10.5, computed at these states, is not established. The walk's stop rule now needs three quiet Jacobians in a
row (`sigdss_band.py --settle`).

The walks continued from those ends (#897; winb, raw `I897-winb/` 75c41860; up to 400 Jacobians, `--settle 3`) did not
settle either. Those at D 10.0 and 10.5 (m03up) used all 400 Jacobians with Δ still moving by −1.6×10⁻⁶ and +9.9×10⁻⁶
per Jacobian. Those on the m03hi branch stopped on a stall. No end reached W ≤ 10⁻⁴, so all four read prior-held.
Newton's steps from the ends, estimates rather than measurements, point to about 1.15177 at D 10.0 (march 1.154559),
and to about 1.1380 at D 10.5 from both branches, which start 2.7×10⁻² apart (march 1.112502 on m03up and 1.139109 on
m03hi). So the system without the prior seems to have one solution near 1.138 at D 10.5, 1.1×10⁻³ below the m03hi
value that §5 quotes, and none near m03up's.

800 more Jacobians (#907; winb, raw `I907-winb/` e331ca7a) leave that undecided. The D 10.5 m03up walk ends at
1.125743, 3.6×10⁻⁴ above where a geometric tail would put it (1.12538) and below 1.130. Its step is still shrinking
(+4.3×10⁻⁶), but more slowly, by 1 part in 1085 per Jacobian against 1 in 730 before. Newton's estimate from that end
is 1.137754. The D 10.0 walk stopped on its |F| rule after 149 Jacobians, at 1.152421. The width's |F| of 3.6×10⁻⁶ at
#897's end comes from re-freezing the integration steps at that state, while the walk's frozen steps give 1.6×10⁻⁸
there. A walk cannot tell a slow approach to 1.138 from a second solution near 1.126. A profile of the least |F| at
fixed Δ can.

That profile (#909; rpi5, raw `I909-rpi5/` cd97ace6, `sigdss_band.py profile`) holds Δ and relaxes the other unknowns
for each Δ from 1.120 to 1.142, in steps of 0.002. Sweep A starts from the m03up end and sweep B from the m03hi end.
Their least |F| differ by more than a factor 3 at half the points, so by the rule fixed before the run the branch
decides, and Δ alone does not fix the residual. Holding Δ leaves singular values near 6×10⁻¹⁰ (the Mac's test), and
every point stopped on the 1% rule after 3 to 5 Jacobians. Both profiles have one smooth minimum, though. Sweep A's lies
at 1.134 (1.01×10⁻⁸) and sweep B's at 1.136 (1.29×10⁻⁹), and neither has a feature near 1.126. A finer grid
tests whether that location is the system's (#910).

It does not settle it (#910; rpi5, raw `I910-rpi5/` 2cbbb1c3; Δ from 1.130 to 1.140 in steps of 0.001, up to 60
Jacobians). A parabola through each sweep's three lowest points puts sweep A's minimum at 1.133391 and sweep B's at
1.136895. They are 0.0035 apart, between the frozen marks of 0.002 (agrees) and 0.004 (differs), so no estimate is
given. Sweep B's minimum is sharp: a change of 0.1% in each |F| moves it by 1×10⁻⁵. Sweep A's is flat, its three lowest
points within 0.36%, and the same change moves it from 1.1331 to 1.1452. So sweep A cannot locate a minimum. Sweep B's
lies 0.0009 below Newton's estimates from the walks' ends. This f64 solver at kc 15 gives no prior-free η = 0.3 value
at D 10.5. The kernel, whose band solver fixed Δ to 10⁻²³ at η = 1 (#845), is the route to one.

**The kernel at η = 0.3, D 10.5: one solution, Δ = 1.1429810 (#913; raw `I913-mac/` 51c08f6b).** `run_eta.py --solver
band` took the three f64 states there to the kernel at M = 32, each followed by one more Newton step:

| start | sigdss's Δ | iterations | max \|F\| | Δ |
|---|---|---|---|---|
| the m03hi walk's end (#897) | 1.1373236 | 2 resolved, 6 band | 1.05×10⁻³¹ | 1.142980986472450205537241 |
| the m03up walk's end (#907) | 1.1257430 | 4 resolved, 7 band, 1 Newton | 1.17×10⁻³¹ | 1.142980986472450205537250 |
| §5's march state (m03hi, prior 10⁻⁷) | 1.1391146 | 2 resolved, 6 band | 1.31×10⁻³¹ | 1.142980986472450205537226 |

The three agree in Δ to 2.3×10⁻²³, and to 8.8×10⁻²¹ before the extra step, so on the kernel the two branch ends and
the march state are one solution. Their states agree to 2×10⁻¹⁹ in c₀ and 4×10⁻¹⁷ elsewhere, except in q (10⁻¹⁵),
which the band leaves free. The band is as at η = 1: 32 singular values below 10⁻¹⁰ of the largest, 89% of it in q.
The control, start B of #845 with the same code, reached the chain's value at D 10.475 again, to 2.7×10⁻²³, in 10
iterations against 18.

The kernel's value lies above every f64 number at this point:

| f64 number | value | the kernel's minus it |
|---|---|---|
| §5's march value (m03hi) | 1.1391146 | +3.9×10⁻³ |
| Newton's estimate from the m03up walk's end (#907) | 1.137754 | +5.2×10⁻³ |
| the profile's sharp minimum, sweep B (#910) | 1.136895 | +6.1×10⁻³ |
| the profile's flat minimum, sweep A (#910) | 1.133391 | +9.6×10⁻³ |
| the m03up march value | 1.112502 | +3.0×10⁻² |

So 1.1429810 is the prior-free value of the kernel's system. At η = 1 and D 10 the kernel lies 1.4×10⁻³ above
sigdss's k_c = 15 walk and 2.3×10⁻⁴ above its k_c = 23 walk (the table above), so a gap of 4×10⁻³ to 6×10⁻³ at D 10.5
may be sigdss's τ truncation again (*inferred*, not tested at η = 0.3).

**The kernel's value does not depend on M (#915; raw `I915-mac/` 509ff844).** The M = 32 states, resampled in τ to
M = 24 and 48 and solved again, each followed by one more Newton step:

| point | M | max \|F\| | Δ | minus Δ(32) |
|---|---|---|---|---|
| η = 0.3, D 10.5 | 24 | 1.54×10⁻³¹ | 1.142980986472450205538266 | +1.0×10⁻²¹ |
| | 32 (#913) | 1.05×10⁻³¹ | 1.142980986472450205537241 | |
| | 48 | 1.42×10⁻³¹ | 1.142980986472450205537212 | −2.9×10⁻²³ |
| η = 1, D 10.475 | 24 | 1.29×10⁻³¹ | 1.020104800025154886837944 | −2.1×10⁻¹⁹ |
| | 32 (#652's chain) | 1.4×10⁻³¹ | 1.020104800025154887044163 | |
| | 48 | 1.41×10⁻³¹ | 1.020104800025154887044211 | +4.8×10⁻²³ |

At η = 0.3, D 10.5 the kernel gives Δ = 1.14298098647245020554 at M = 48, with a spread of 2.9×10⁻²³ against M = 32.
That is the level to which the band lets a converged double-double state fix Δ: #913's three M = 32 states spread
over 2.3×10⁻²³. M = 24 is already within 10⁻²¹. The centre datum's harmonics fall by about 400 per six harmonics (0.79
at k = 1, 6×10⁻¹² at k = 25), and the ones a coarser grid drops are the band's, which Δ sees through singular values of
10⁻¹⁰ and below. The spread is in M only: the x direction was the same in every run (21 nodes, Taylor steps planned
to 10⁻³², series orders 36, 80, 80).

**The x direction, and the kernel's chain from D 9 to 11 at η = 0.3 (#916; raw `I916-mac/` d02cf151).** At D 10.5
the M = 32 state was carried to 27 nodes by the kernel's own integration ([`renode.py`](sigma_ms/renode.py)) and
solved again, and solved on the 21 nodes with the Taylor steps planned to 10⁻²⁸. The node set changes Δ by
9.5×10⁻³¹. The looser plan changes it by 3.6×10⁻²³, or 4.7×10⁻²⁴ with the plan kept between Newton steps, which is
the level to which the band lets a converged state fix Δ. With the looser plan the residual stays at the plan's own
error, 1.2×10⁻³⁰ to 4×10⁻²⁹, and does not reach 10⁻³⁰. So the kernel's states spread in Δ by about 3×10⁻²³, and
neither M nor the x direction adds to that. That is a spread, not a bound. The first-order bound on Δ's error at a
converged state is 8.7×10⁹ max |F| at D 10.5: 8.7×10⁻¹⁹ at the runs' tolerance, and 8.7×10⁻²² after the extra Newton
step (#922, SIGMA_BAND_review.md F2). The chain tables' 16 digits are within it.

The chain ([`chain.py --eta 0.3`](sigma_ms/chain.py), every point with the band solver) ran from that solution down
to D 9 and up to D 11 in steps of 0.0625, 35 points with three at sigdss's own D. Every point converged, to max |F| ≤
2.0×10⁻³¹ after one more Newton step at six of them, and no step was halved. D 10.5 solved again from the chain's
D 10.375 and 10.4375 agrees with #913's three states to 1.6×10⁻²³. Thirty points took Newton's own steps only, 5 to
7 of them. [`chain_table.py`](sigma_ms/chain_table.py) makes the table (`sigma_ms/data/delta_D_eta0.3.csv`):

| D | Δ, kernel | sigdss's Δ (march, prior) | kernel minus sigdss |
|---|---|---|---|
| 9 | 1.164546055264371 | 1.1649451 (m03up, 10⁻⁸) | −4.0×10⁻⁴ |
| 9.759375 | 1.154489539614204 | 1.1549598 (m03up, 10⁻⁸) | −4.7×10⁻⁴ |
| 10 | 1.150875101002367 | 1.1545592 (m03up, 10⁻⁸) | −3.7×10⁻³ |
| 10.1 | 1.149332344023925 | 1.1517462 (m03hi, 10⁻⁷) | −2.4×10⁻³ |
| 10.25 | 1.146981042060820 | 1.1486373 (m03hi, 10⁻⁷) | −1.7×10⁻³ |
| 10.475 | 1.143384871611671 | 1.1400188 (m03hi, 10⁻⁷) | +3.4×10⁻³ |
| 10.5 | 1.142980986472450 | 1.1391146 (m03hi, 10⁻⁷) | +3.9×10⁻³ |
| 10.75 | 1.138904641730661 | 1.1299686 (m03hi, 10⁻⁷) | +8.9×10⁻³ |
| 11 | 1.134776574571409 | 1.1174614 (m03hi, 10⁻⁷) | +1.7×10⁻² |

The kernel's Δ(D) is smooth through D 10 to 11. Its slope goes from −0.0116 at D 9 to −0.0166 at D 11, and its
second derivative from −5.8×10⁻³ to −5.7×10⁻⁴, with third and fourth differences of one sign each. sigdss's offset is
not uniform in D. Its values lie above the kernel's curve up to D 10.25 and below it from D 10.475 on, and from D 10.1
to 11 sigdss's Δ falls by 0.0343 where the kernel's falls by 0.0146. At D 9, where sigdss needs no prior (#892), the
two differ by 4×10⁻⁴.

**The kernel's chain at η = 1 from D 10.475 to 11 (#917; raw `I917-mac/` bd4f3d47).** From the end of #652's chain,
`chain.py --eta 1` with the band solver ran to D 10.5 and on to D 11 in steps of 0.0625. All 9 points converged, to max
|F| ≤ 1.0×10⁻³⁰ after one more Newton step at four of them, and no step was halved. Every point from D 10.5625 on
took the band solver's deflated steps, two resolved and three band steps each. #652's chain with plain Newton had 18
failed runs and steps halved down to 1/128 below D 10.475. D 10.475 solved again from the new D 10.5 and 10.5625
agrees with #652's, #845's and #913's states to 1.7×10⁻²³. `chain_table.py --eta 1` joins the new points to #652's
from D 10 on (`sigma_ms/data/delta_D_eta1.csv`):

| D | Δ, kernel | sigdss's Δ (march, prior) | kernel minus sigdss |
|---|---|---|---|
| 10 | 1.023437249542784 | 1.0261416 (m1up, 10⁻⁸) | −2.7×10⁻³ |
| 10.1 | 1.022800653369061 | 1.0269908 (m1hi, 10⁻⁷) | −4.2×10⁻³ |
| 10.25 | 1.021777377751899 | 1.0295102 (m1hi, 10⁻⁷) | −7.7×10⁻³ |
| 10.3796875 | 1.020832176522758 | 1.0298300 (m1up, 10⁻⁸) | −9.0×10⁻³ |
| 10.474609375 | 1.020107834653079 | 1.0340058 (m1up, 10⁻⁸) | −1.4×10⁻² |
| 10.475 | 1.020104800025155 | 0.9934860 (m1hi, 10⁻⁷) | +2.7×10⁻² |
| 10.5 | 1.019909692894059 | 0.9942924 (m1hi, 10⁻⁷) | +2.6×10⁻² |
| 10.75 | 1.017868267483358 | | |
| 11 | 1.015682192797883 | | |

The kernel's Δ(D) at η = 1 falls smoothly from D 10 to 11, with slope −0.0063 at D 10 and −0.0089 at D 11 and a
second derivative from −3.8×10⁻³ to −2.0×10⁻³. sigdss's values rise from D 10 to 10.4746 on one march and lie 0.04
lower on the other at D 10.475, so above D 10 they do not follow the kernel's curve at η = 1 either. sigdss has no
η = 1 value above D 10.5.

### The growth rate on the kernel (#918)

Raw `I918-mac/` 4108d6af. The kernel has a mode matrix now. `model.rs` gives every τ derivative of a perturbation
e^{λτ} g(τ, x) its rate, in the Taylor steps, the centre series and the horizon series, whose periodic solves are
factored with the shift, as hp's `model.rs` does. The engine's `mode_matrix` assembles M(λ) from them, with Δ and the
phase row held fixed. [`mode_lam.py`](sigma_ms/mode_lam.py) takes a growth rate as the sign change of det M from the
double-double LU, refined by scipy's brentq as in §3. It does not iterate on (mode, λ), since the near-null band (§6)
is in M at every λ.

[`mode_check.py`](sigma_ms/mode_check.py) checks M at a state, with bounds fixed before its first run. At D 9, η = 1:

| check | bound | result |
|---|---|---|
| M(0) against the Jacobian's leading block | 10⁻²⁸ of the largest entry | the same bits |
| dM/dλ at λ = 1.7, real rates against a complex one | 10⁻⁷ | 5.1×10⁻¹¹ |
| the τ-translation mode v = ∂_τ z, \|M(0) v\| over \|M(0)\| \|v\| | 10⁻⁹ | 1.0×10⁻¹³ |
| the gauge root against λ_g = mean(1 − c_x(τ, 1)) | 10⁻¹⁰ | within 5.0×10⁻¹⁴ |

The last is the check of the rate itself. The mode that relabels the light cone grows at exactly λ_g (§6), so det M
must change sign there, and it does so only if the rate enters every τ derivative. Seven mutations each make their
check fail. The rate left out of the horizon series, of its solves' factors or of the Taylor steps removes the sign
change within 1% of λ_g, and left out of the centre series it moves the root by 3.4×10⁻³.

Rates at M = 32 ([`mode_table.py`](sigma_ms/mode_table.py), `sigma_ms/data/lam_D.csv`):

| η | D | λ_g | λ | γ = 1/λ | sigdss's λ | kernel minus sigdss |
|---|---|---|---|---|---|---|
| 1 | 6 | 0.848495392 | 3.806221096 | 0.262727775 | 3.806222 (k_c 23) | −5.0×10⁻⁷ |
| 1 | 9 | 0.824242706 | 3.048323164 | 0.328049208 | 3.048509 (k_c 23) | −1.9×10⁻⁴ |
| 1 | 10 | 0.822557498 | 2.943442641 | 0.339738232 | 2.919835 (k_c 23) | +2.4×10⁻² |
| 1 | 10.475 | 0.822379890 | 2.902932743 | 0.344479218 | | |
| 1 | 10.75 | 0.822425635 | 2.881573903 | 0.347032571 | | |
| 1 | 11 | 0.822551296 | 2.863317652 | 0.349245219 | | |
| 0.3 | 9 | 0.808005759 | 3.175331722 | 0.314927726 | 3.175316 (k_c 15) | +1.6×10⁻⁵ |
| 0.3 | 9.5 | 0.808267508 | 3.112288835 | 0.321306939 | | |
| 0.3 | 10 | 0.808933366 | 3.057696912 | 0.327043533 | 3.081100 (k_c 23) | −2.3×10⁻² |
| 0.3 | 10.25 | 0.809391376 | 3.033019318 | 0.329704461 | | |
| 0.3 | 10.5 | 0.809921140 | 3.009854092 | 0.332242019 | 3.068523 (k_c 23) | −5.9×10⁻² |
| 0.3 | 10.75 | 0.810515169 | 2.988055282 | 0.334665830 | | |
| 0.3 | 11 | 0.811166800 | 2.967495609 | 0.336984492 | 3.112436 (k_c 23) | −1.4×10⁻¹ |

- **λ(D) falls at every step from D 9 to 11, at both couplings**, and γ = 1/λ rises to 0.336984 (η = 0.3) and
  0.349245 (η = 1) at D 11. At η = 0.3 the slope eases from −0.126 to −0.082 per unit D, and at η = 1 from −0.105 to
  −0.073. sigdss's rise between D 10.5 and 11 (§5) is not on the kernel. At η = 0.3 sigdss lies 0.023 above the kernel
  at D 10, 0.059 at D 10.5 and 0.145 at D 11, the range where its Δ is off as well (#916). At η = 1, D 10 it lies
  0.024 below.
- The gauge root lies within 5.0×10⁻¹⁴ of λ_g, the width of the root search, at all 20 states from D 6 to 11.
  sigdss's root near λ_g leaves it by 0.064 at D 10 and by 0.25 at D 11 (§6). On the kernel there is no such drift,
  so it is an error of sigdss's mode matrix above D 9 and not a second mode.
- Against sigdss where it needs no prior or has two resolutions, each bound written into `mode_table.py` before the
  kernel's rate was computed: at D 9, +1.6×10⁻⁵ (η = 0.3) and −1.9×10⁻⁴ (η = 1) against 4.2×10⁻⁴; at D 6, η = 1,
  −5.0×10⁻⁷ against 2.6×10⁻⁶; at D 4, −1.5×10⁻³ (η = 1) and −2.3×10⁻⁴ (η = ∞) against 8.6×10⁻³.
- Resolution in τ: at D 10.5 and D 11 (η = 0.3) and at D 10.475 (η = 1), the sign change of det M at M = 24, 32 and
  48 lies in one interval of 5×10⁻¹⁴. In x: at D 10.5, η = 0.3, so does the sign change on #916's 27 nodes.
- Other real roots: at D 11, η = 0.3, det M changes sign twice on 0.2 ≤ λ ≤ 7 (35 rates, 0.2 apart), between 0.8 and
  1.0 at the gauge rate and between 2.8 and 3.0 at λ. Two roots closer than 0.2 would not show.
- D = 4 is coarser in τ, and there the gauge root shows it. At η = ∞ the centre datum's top harmonic is 5.5×10⁻⁴ at
  M = 32, 1.9×10⁻⁶ at M = 48 and 4.4×10⁻⁸ at M = 64 (2.4×10⁻¹³ at D 9, M = 32), and the gauge root lies 1.5×10⁻⁴,
  1.5×10⁻⁹ and 5.1×10⁻¹¹ from λ_g. So the bound of 10⁻¹⁰ is met at D 4 only at M = 64, and `mode_check.py`'s
  translation check reads 3.6×10⁻⁷ at M = 32, above its 10⁻⁹. The rates there: λ = 8.410189 at M = 32 and 8.410158 at
  M = 48 at η = ∞ (γ = 0.118904 at M = 48; the ℓ = 1 solver's k_c = 23 value is 8.410420, §4), and λ = 8.646844 at
  η = 1, M = 32 (γ = 0.115649), where the gauge root is 1.3×10⁻⁶ from λ_g.

### The chain and the growth rate past D 11 (#928)

Raw `I928-mac/` 5dfa9ba9. The chains of #916 and #917 go on from D 11 to 13 in steps of 0.0625 at both couplings, with
a rate at every point.

In double-double the chain converges to max |F| ≤ 10⁻²⁸ up to D 12.46875 at η = 0.3 and D 12.34375 at η = 1. Past
that the band solver stalls between 10⁻²⁸ and 10⁻²⁷. The residual is still accurate there: it agrees with its
quad-double evaluation to 1.3×10⁻³¹. What is lost is the band. Its smallest singular value falls from 8.6×10⁻¹⁹ of
the largest at D 11.06 to 3.5×10⁻²¹ at D 12.5, so a displacement along it moves the band rows by less than the
residual's rounding, and the step along it is noise. The displacement left behind, 3×10⁻¹³ in the centre datum's top
harmonics, costs about 10⁻²⁷ at second order in the other rows.

From there the points are quad-double (`run_eta.py --qd --qd_accept`). The double-double band solver runs to 3×10⁻²⁷
or to its stall, and Newton with the exact quad-double Jacobian finishes, in 2 or 3 steps. The switch is at D 12.5
for η = 0.3 and at D 12.375 for η = 1. A quad-double point is accepted on its Newton's history, by a rule set with the
coordinator and kept in the raw folder's `qd_protocol.md` with the two checks that came before it:

- max |F| is at most 10⁻²⁸ within 4 steps;
- it does not rise after the first step, and at the first step by at most a factor of 10;
- from the second step on max |F|, and after the first step the step's size max |dz|, is at most 10¹⁰ times the
  square of the step before.

The first step is treated apart because a displacement along the band shows in the residual only at second order: that
step is quadratic in dz, not in |F|. The allowance of a rise at the first step was added after the rule had rejected
one point, D 12.5625 at η = 0.3, whose first step raised max |F| by a factor of 1.5 and was followed by quadratic
convergence. It was not fixed in advance.

All 20 quad-double points are accepted, with a final max |F| of 4.7×10⁻⁵⁷ or below at η = 0.3 and 3.6×10⁻⁵⁶ or below
at η = 1. They were handed over at 1.1×10⁻²⁸ to 2.5×10⁻²⁶, and the first step changed max |F| by a factor of 0.036 to
5.3. At D 12.375, η = 0.3, where both arithmetics have a state, Δ agrees to 1.1×10⁻²¹; the double-double Δ near its
stop is good to about 10⁻²⁰.

Every fourth point ([`chain_table.py`](sigma_ms/chain_table.py), [`mode_table.py`](sigma_ms/mode_table.py); all
points in `sigma_ms/data/delta_D_eta0.3.csv`, `delta_D_eta1.csv` and `lam_D.csv`). The differences of λ are over the
grid's step of 0.0625, per unit D and per unit D²:

| η | D | Δ | arithmetic | λ | γ = 1/λ | first difference of λ | second difference |
|---|---|---|---|---|---|---|---|
| 0.3 | 11 | 1.134776574571 | double-double | 2.967495609 | 0.336984 |  |  |
| 0.3 | 11.25 | 1.130617116738 | double-double | 2.948063543 | 0.339206 | −0.07613 | +0.0168 |
| 0.3 | 11.5 | 1.126443099051 | double-double | 2.929660914 | 0.341336 | −0.07215 | +0.0154 |
| 0.3 | 11.75 | 1.122268448954 | double-double | 2.912200951 | 0.343383 | −0.06850 | +0.0141 |
| 0.3 | 12 | 1.118104678981 | double-double | 2.895606654 | 0.345351 | −0.06514 | +0.0130 |
| 0.3 | 12.25 | 1.113961287633 | double-double | 2.879809445 | 0.347245 | −0.06205 | +0.0120 |
| 0.3 | 12.5 | 1.109846089628 | quad-double | 2.864748026 | 0.349071 | −0.05919 | +0.0111 |
| 0.3 | 12.75 | 1.105765488930 | quad-double | 2.850367435 | 0.350832 | −0.05655 | +0.0103 |
| 0.3 | 13 | 1.101724705242 | quad-double | 2.836618231 | 0.352532 | −0.05409 | +0.0096 |
| 1 | 11 | 1.015682192798 | double-double | 2.863317652 | 0.349245 |  |  |
| 1 | 11.25 | 1.013376361537 | double-double | 2.846060689 | 0.351363 | −0.06761 | +0.0149 |
| 1 | 11.5 | 1.010972115315 | double-double | 2.829713327 | 0.353393 | −0.06410 | +0.0136 |
| 1 | 11.75 | 1.008487782561 | double-double | 2.814196730 | 0.355341 | −0.06088 | +0.0124 |
| 1 | 12 | 1.005939127155 | double-double | 2.799441306 | 0.357214 | −0.05794 | +0.0114 |
| 1 | 12.25 | 1.003339724005 | double-double | 2.785385365 | 0.359017 | −0.05522 | +0.0105 |
| 1 | 12.5 | 1.000701274604 | quad-double | 2.771974017 | 0.360754 | −0.05272 | +0.0097 |
| 1 | 12.75 | 0.998033873052 | quad-double | 2.759158241 | 0.362429 | −0.05041 | +0.0090 |
| 1 | 13 | 0.995346231042 | quad-double | 2.746894109 | 0.364048 | −0.04826 | +0.0083 |

- **λ falls at every one of the 32 steps from D 11 to 13, at both couplings**, and γ = 1/λ rises to 0.352532
  (η = 0.3) and 0.364048 (η = 1) at D 13. The first difference eases from −0.0794 to −0.0541 per unit D at η = 0.3 and
  from −0.0705 to −0.0483 at η = 1, and the second from +0.0176 to +0.0096 and from +0.0156 to +0.0083, each
  monotonically. By the rule written into `mode_table.py` before these rates were computed the reading is "falling":
  no first difference is positive, and the last is 68% of the first in size, far from the 1% that would read "flat".
- The gauge root lies within 10⁻¹² of λ_g at all 70 points past D 11, by two determinants at λ_g ± 10⁻¹².
- Δ(D) is smooth on the whole chain (`chain_table.py`: third and fourth differences of one sign each), and the
  closures at D 11 agree with #916's and #917's values to 8.0×10⁻²⁴ and 3.2×10⁻²³. At η = 1, Δ passes below 1
  between D 12.5 and 12.75.
- Resolution in τ at D 13. At η = 0.3 the rates at M = 24 and 48 have their sign change in the same interval of
  5×10⁻¹⁴ as M = 32, with Δ(24) − Δ(32) = 7.4×10⁻²⁴ and Δ(48) − Δ(32) = 2.9×10⁻³¹. At η = 1 the same holds for M = 24,
  with Δ(24) − Δ(32) = −6.3×10⁻²². The M = 48 state at η = 1 was not obtained. Its double-double stage wanders
  between 3×10⁻²⁵ and 6×10⁻²⁴; handed over at 4.6×10⁻²⁵, its first quad-double step raised max |F| by a factor of 87,
  which the rule rejects, and no further attempt was made. So `mode_table.py --Dspread 13` fails on that one state
  and exits 1.
- These points do not show where λ levels off. A value for D → ∞ needs a fit with its own planted test (§8).

## 12. References

- [HLPTA00] S. Husa, C. Lechner, M. Pürrer, J. Thornburg, P. C. Aichelburg, PRD 62, 104007 (2000),
  [gr-qc/0002067](https://arxiv.org/abs/gr-qc/0002067). Table I and the quoted sentences were read from the arXiv HTML
  version in this session.
- [LTHA02] C. Lechner, J. Thornburg, S. Husa, P. C. Aichelburg, PRD 65, 081501 (2002),
  [gr-qc/0112008](https://arxiv.org/abs/gr-qc/0112008). Read from the arXiv HTML version: η_c, the fit form and range,
  γ_DSS ≈ 0.11, and the direct construction of the DSS solution "following Gundlach"; the values of Δ in their Fig. 1
  are not given in the text.
- [L01] C. Lechner, PhD thesis, University of Vienna (2001), [gr-qc/0507009](https://arxiv.org/abs/gr-qc/0507009). Only
  the abstract and chapters 1–3 could be read at first ("For large couplings we construct a DSS solution. Both
  solutions have one unstable mode."); chapter 4, the DSS construction, was read in its arXiv source on 2026-11-13
  (notes/REVIEW_GHMG25.md D9).
- [OVCU07] I. Olabarrieta, J. F. Ventrella, M. W. Choptuik, W. G. Unruh, PRD 76, 124014 (2007),
  [arXiv:0708.0513](https://arxiv.org/abs/0708.0513), as summarised in [LITERATURE.md](LITERATURE.md).
- The ℓ-multiplet agent's solver and results (worktree `agent-a5bec5ffdf3db4330`, work in progress), as described in §3
  and §7.
- [K87] H. B. Keller, *Lectures on Numerical Methods in Bifurcation Problems*, TIFR Lectures on Mathematics and
  Physics 79 (Springer, 1987). Method III (Lyapunov–Schmidt) and §4.11 (the bordering algorithm), as read in full for
  [notes/LIT_REVIEW.md](../notes/LIT_REVIEW.md)'s addendum of #527.
