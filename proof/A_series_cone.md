# A_series_cone: the series at the light cone, and the count of data (#1329)

Status words as in [AGENTS.md](../AGENTS.md). Code `proof/check_series_cone.py`. This note is a draft in parts: section 1
is written, the rest follows the steps of the task.

## 1. Prior work

Nothing here is claimed as new. Sources read for this note (2026-12-30): Gundlach, PRL 75, 3214 (1995), gr-qc/9507054 (the
ar5iv page); Gundlach, PRD 55, 695 (1997), gr-qc/9604019 (the PDF, Sec. II and Appendices A and B); Reiterer and
Trubowitz, arXiv:1203.3766 v1 (the PDF, abstract, introduction and Sec. 1). The rows of
[LIT_REVIEW.md](../notes/LIT_REVIEW.md) (R1, R2, R3 of the #361 entry) record earlier readings of the same papers.

### 1.1 Gundlach's count

Gundlach 1997 writes the equations for a, g, X₊, X₋ in ζ = ln(r/t) − ξ₀(τ) and τ = ln(−t) with the period Δ and the
clock function ξ₀(τ) as unknowns, imposes a₀ = g₀ = 1 at the center, and looks for solutions periodic in τ.

| | What it says | Where |
|---|---|---|
| Free at the center | Two periodic functions, Y₁(τ) and ξ₀(τ). ξ₀ "parameterizes the class of spacetime coordinates we use", and with Y₁ gives the scalar field's data at r = 0. The rest of the series in e^ζ follows from them | App. A, (A1)–(A5) |
| The cone | ζ = 0 is a characteristic (a "self-similarity horizon" or "sonic line"). A regular solution needs the numerator of the X₋ equation to vanish there, (25). The equation for X₋ near ζ = 0 is (26), X₋,ζ = (A X₋ − X₋,τ + C)/(ζ B). Its solution is a particular periodic one from (29), "unique, unless the average value of A vanishes", plus a homogeneous part ζ^{Â₀/B̂₀} times an arbitrary periodic function F. With Â₀, B̂₀ both negative, F ≠ 0 gives a solution that is C⁰ and not C¹ | Sec. II, (24)–(30) |
| Free at the cone | X₊₀(τ) and ξ₀(τ). The clock condition is D₀ = 1 (A9). The constraint at order 0 is a first-order nonlinear ODE for a₀ given X₊₀ (A10), and its periodic solution is unique. (A11) is a linear ODE for X₋₀. Then a₁, D₁, X₊₁ are algebraic and X₋₁ is another linear ODE (A15). "We have used explicitly only the zeroth order of the constraint (19), but the first and second orders are satisfied identically as expected" | App. A, (A6)–(A15) |
| The count | "Its Cauchy data are values for the four fields a, g, X₊ and X₋, up to one constraint, and up to a translation invariance in τ, plus the unknown value of Δ and the unknown function ξ₀(τ). The count is therefore 4∞ − ∞ − 1 + 1 + ∞ = 4∞." It is balanced by "two boundary conditions at ζ = −∞ and two at ζ = 0": "One would therefore expect this boundary value problem to have at most a discrete set of solutions" | Sec. II, after (27)–(30) |
| What fixes Δ | The number Δ is one unknown beside the free functions, and the translation in τ is one freedom taken out. No equation for Δ alone is written. The solution found numerically is "locally unique" | Sec. II |
| Linear modes | The same count for perturbations: free δY₁, δg₀, δX₋₀ at the ends, the fields δg, δX₊, δX₋ must match at a middle point, "the fourth, δa, will match automatically by virtue of the linearized constraint" | the perturbation section, after (70) |

The 1995 letter has the same count in shorter form: "three free functions in the boundary data, minus one degree of
freedom corresponding to translations in φ, plus Δ as the eigenvalue of the problem", and it enforces analyticity "simply
by expanding in powers of ζ".

What these do not contain, as read: the recursion at every order k, the exponent of the X₋ equation at order k, a
statement about resonance beyond order 0 ("unless the average value of A vanishes"), a convergence proof of the series at
ζ = 0, or a statement that the linear part of the matching map is invertible or Fredholm. Existence and isolation of
the solution are numerical there.

### 1.2 Reiterer and Trubowitz

At D = 4 they prove, with computer assistance, the existence of a real analytic solution on an open neighborhood of
the past light cone, with the period an unknown and enclosed to 10⁻⁸⁰ (their abstract and Eq. (3)). Their coordinates
(τ, ξ) put the central geodesic at ξ = 0 and the critical cone at ξ = 1 by (6), u_σ = −(1 + σξ)e^{−μτ}, so the null
directions are fixed by the coordinates and the cone is a coordinate line of the domain. They write that the method
"disposes of the geometric boundaries (central geodesic and especially the critical light cone) in a seamless way, and
one does not specify initial data anywhere". So there is no expansion at the cone and no count of free functions in
their proof. The solution space contains analyticity across the cone. The theorem does not say how many functions are
free at the cone for other solutions of the equations, and it is for D = 4 only.

### 1.3 The theorem class for the first-order system at u = 0

The system (section 2) has the form u ∂_u F = A(τ) F + B(τ) ∂_τ F + … at u = 1 − x = 0, with one field (m) regular and
free and the others solving τ-equations. [A_series_convergence.md](A_series_convergence.md) section 1 lists the
theorems for nonlinear Fuchsian equations (Gérard–Tahara 1993 as Theorem 1 of Tahara arXiv:2110.08433, Baouendi–
Goulaouic 1973, Kichenassamy and Rendall's introductions) and says which of them cover its center equation. For the
cone, the closest statement is Gérard–Tahara's: a unique holomorphic solution of (t∂_t)^m u = F(t, x, (t∂_t)^i ∂_x^α u)
when no characteristic exponent is a positive integer, which applies to a scalar equation with a variable x, here τ,
and not to a system with a periodic first-order τ equation whose exponent is the mean of a function. This note proves
the statement it needs directly (section 3), as A_series_convergence.md does for the center, and cites those theorems as
the context, not as the proof.

Existing statements in this repository that this note builds on, not repeats:

- hp's horizon block (`horizon_lus` in `hp/src/model.rs`) already solves the p equation at order k by the factors of
  ω D + diag κ_k with κ_k = (c₁ + 1)k + c₁ + 1 − n/2 and c₁ = (n − 1)(1 − a_h²). Section 2 derives it.
- [FACTORED_HORIZON.md](../notes/FACTORED_HORIZON.md) 3.3 gives the recurrence of B = 1/a² in u. Section 2 gives the
  same quantity at the cone by the constraint.
- [C_selection.md](C_selection.md) (Lemma B6, the light-cone exponents) is for the M-harmonic model, not for the full
  system.
- [RT_FORMULATION.md](../notes/RT_FORMULATION.md) 17.5 says that the solutions at the cone other than the series go as
  (1 − ξ)^s with s = −(σ + ⟨κ_i⟩ + im)/μ, for the linearized modes. Section 2.4 compares it with the exponent found here.
