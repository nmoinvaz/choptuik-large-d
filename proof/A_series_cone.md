# A_series_cone: the series at the light cone, and the count of data (#1329)

Status words as in [AGENTS.md](../AGENTS.md). Code `proof/check_series_cone.py`, and a second route to the same series,
`proof/check_series_cone_second.py`. Sections: 1 prior work, 2 the series at the cone, 3 its convergence, 4 the count,
5 numbers, 6 commands and controls, 7 what is not shown.

## 1. Prior work

Nothing here is claimed as new. Sources read for this note (2026-12-30): Gundlach, PRL 75, 3214 (1995), gr-qc/9507054
(the ar5iv page); Gundlach, PRD 55, 695 (1997), gr-qc/9604019 (the PDF, Sec. II and Appendices A and B); Reiterer and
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
freedom corresponding to translations in φ, plus Δ as the eigenvalue of the problem", and it enforces analyticity
"simply by expanding in powers of ζ".

What these do not contain, as read: the recursion at every order k, the exponent of the X₋ equation at order k, a
statement about resonance beyond order 0 ("unless the average value of A vanishes"), a convergence proof of the series
at ζ = 0, or a statement that the linear part of the matching map is invertible or Fredholm. Existence and isolation of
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
  (1 − ξ)^s with s = −(σ + ⟨κ_i⟩ + im)/μ, for the linearized modes. Section 2.4 compares it with the exponent found
  here.

## 2. The series at the cone

### 2.1 Equations

Variables as in hp: x = r/(−t), τ = −ln(−t), c = α/a (lapse over a), p and m the two characteristic fields of the
scalar, n = D − 2, and ∂_τ = ω∂_θ on functions of period 2π in θ (Δ = 2π/ω). With G := (n − 1)c(a² − 1) the equations
are

```
(E1)  x c_x = G
(E2)  2x a_x = a(p² + m²) + (n − 1)(a − a³)
(E3)  x(x − c) p_x = −x p_τ + G p − c p + (n/2) c (p + m)
(E4)  x(x + c) m_x = −x m_τ − G m + c m − (n/2) c (p + m)
(M)   M := a_τ + x a_x − a c (p² − m²)/(2x) = 0
```

`check_series_cone.py sym` checks symbolically (sympy) that (E1) to (E4) give x M_x = −½[(n − 1)(3a² − 1) − p² − m²] M.
So M = 0 on one circle x = const gives M = 0 on all of them, in either direction. The clock is fixed by c(τ, 1) = 1, so
the cone is the line x = 1 for every τ. With this clock the factor x − c in (E3) vanishes on the cone, and (E3) is
singular there. In (E4) the factor x + c = 2 is regular.

Put u = 1 − x and write each field as a series F = Σ F_k(θ) u^k with F_k periodic.

### 2.2 The recursion

Derived here, from (E1) to (E4) with x = 1 − u and ∂_x = −∂_u. The factor (1 − u) c_u = −G of (E1) gives

```
(k + 1) c_{k+1} = k c_k − G_k,       G_k = (n − 1) [c (a² − 1)]_k,       c_0 = 1.
```

So c_1 = −G_0 = −γ with γ := (n − 1)(a_0² − 1), the value of c_x on the cone. Likewise (E2) gives

```
2(k + 1) a_{k+1} = 2k a_k − H_k,     H_k = [a (p² + m²)]_k + (n − 1) (a − a³)_k.
```

For (E3), x − c = −u e with e = 1 + c_1 + c_2 u + … , and x(x − c)p_x = u q p_u with q = (1 − u)e. At order k the
terms in p_k are (1 − γ)k p_k + p_{k,τ} − (γ − 1 + n/2) p_k, so

```
ω p_k' + κ_k p_k = (n/2) m_k + ω p_{k−1}' − Σ_{j<k} q_{k−j} j p_j
                    + Σ_{i=1..k} (G_i − c_i) p_{k−i} + (n/2) Σ_{i=1..k} c_i (p + m)_{k−i},
κ_k(θ) = (k + 1)(1 − γ(θ)) − n/2,
```

where the sum over j and the convolutions use only orders below k, except for m_k, which is known from (E4) before p_k.
The first-order τ-equation for p_k has a unique periodic solution if and only if ⟨κ_k⟩ ≠ 0 (⟨·⟩ is the mean over θ). The
(E4) equation is regular. With r = (1 − u)(x + c) = 2 + (c_1 − 3)u + … it gives

```
2(k + 1) m_{k+1} = ω m_k' − ω m_{k−1}' − Σ_{j<k} r_{k−j} (j + 1) m_{j+1}
                    + [G m]_k − [c m]_k + (n/2) [c (p + m)]_k.
```

So m_0 is free and every m_{k+1} is algebraic in the lower orders and their θ-derivatives. The hp code for the horizon
block uses the same κ_k with c₁ + 1 = 1 − γ.

### 2.3 Order 0 and the constraint

At order 0, (M) is ω a_0' − a_1 − a_0 (p_0² − m_0²)/2 = 0 with a_1 = −H_0/2. The field p_0 drops out:

```
ω a_0' + a_0 m_0² + (n − 1)(a_0 − a_0³)/2 = 0.
```

With b = 1/a_0² this is ω b' = A b − (n − 1), A = 2m_0² + n − 1 > 0. The solution periodic in θ is unique and positive,
b(θ) = (n − 1)/ω ∫₀^∞ exp(−(1/ω) ∫_{θ−s}^{θ} A) ds. The clock condition c_0 = 1 and m_0 are therefore the only free data
on the cone: one periodic function. Then (E3) at order 0 gives p_0 from ω p_0' + κ_0 p_0 = (n/2) m_0, and every later
p_k, m_k, a_k, c_k follows. The orders k ≥ 1 of (M) need no choice. With x = 1 − u the transport identity of 2.1 reads
(1 − u) M_u = ½ [(n − 1)(3a² − 1) − p² − m²] M, so (k + 1) M_{k+1} = k M_k + (a combination of M_0, …, M_k with
coefficients from the series), and M_0 = 0 gives M_k = 0 for every k. The identity is checked symbolically; section 5
tests the series' own M_k numerically (numerical evidence).

### 2.4 The mean exponent, and resonance

On the cone γ = c_x(1) = (n − 1)(a_0² − 1), and

```
⟨κ_k⟩ = (k + 1)(1 − ⟨c_x⟩) − n/2 = (k + 1)(1 − (n − 1)(⟨a²⟩ − 1)) − n/2,     a², c_x taken on the cone.
```

It vanishes at k exactly when ⟨c_x⟩ = 1 − n/(2(k + 1)), that is ⟨a²⟩ = 1 + (1 − n/(2(k + 1)))/(n − 1). The right side is
positive for every k and every n > 1, so a resonance is possible at every k and every n > 1 (one real condition for each
k). For n = 2 it reads ⟨a²⟩ = 2 − 1/(k + 1). For n = 1 (D = 3) G = 0, κ_k = k + 1/2 and it never vanishes. If ⟨c_x⟩ < 1
there is at most one resonant order, k = s with s := n/(2(1 − ⟨c_x⟩)) − 1 when that is a non-negative integer. If ⟨c_x⟩
≥ 1, ⟨κ_k⟩ < 0 for every k and there is none.

The homogeneous solutions of (E3) near the cone go as u^s f(θ) with f periodic and s + 1 = n/(2(1 − ⟨c_x⟩)): put p = u^s
f in the leading terms, u(1 − γ) p_u + p_τ = (γ − 1 + n/2) p, and ask for a periodic f. So the series is the solution
with that part set to zero, and s is the order where it would resonate. If s is positive and not an integer, a solution
with that part is C^⌊s⌋ and not smoother at the cone. In Gundlach's words (his (26) to (30), where the exponent is
negative or small) such a part gives a solution that is C⁰ and not C¹, and the series is the smooth one.
RT_FORMULATION.md 17.5 has the same structure for the linearized modes, (1 − ξ)^s with s = −(σ + ⟨κ_i⟩ + im)/μ: an
exponent that is a mean rate over a rate. I did not check how its κ_i, μ correspond to γ and n/2 here, so this is a
comparison of structure and not an identification.

At solution 1 of D = 4 (`in/d4.npz`) ⟨γ⟩ = 0.38614 (section 5), the mean exponents for k = 0, 1, … are −0.386, 0.228,
0.842, 1.455, …, and s = 0.629. There is no resonance, and a solution with the homogeneous part is C⁰ and not C¹ at the
cone.

## 3. Convergence

Status: *proved* by hand below, with the constants not made explicit. No code evaluates the majorant. Section 5 tests
the radius numerically (*numerical evidence*).

**Hypotheses.** n > 1, ω > 0, and m_0 real analytic and 2π-periodic. (H): max over real θ of γ(θ) < 1, where γ = (n −
1)(a_0² − 1) and a_0 is the solution of 2.3. (N): ⟨κ_k⟩ ≠ 0 for every k, that is s of 2.4 is not a non-negative integer.

**Theorem.** Under (H) and (N) there is one formal solution of (E1) to (E4) of the form F = Σ F_k(θ) u^k with periodic
F_k and c_0 = 1, m_0 given. Its coefficients are analytic in a strip |Im θ| < ρ, and the series converges for |u| < r in
the strip |Im θ| < ρ/2, with r > 0 depending on n, ω, ρ, the norm of m_0 and the constants δ₁ and k₀ below.

*Proof.* Take ρ > 0 so small that a_0 is analytic in the strip S_ρ = {|Im θ| < ρ}. This is possible because A =
2m_0² + n − 1 has Re A ≥ (n − 1)/2 near the real axis, so the integral of 2.3 converges there, and Re b > 0 stays true.
By (H) and continuity there is δ₁ > 0 with Re(1 − γ) ≥ δ₁ on S_ρ, after shrinking ρ. Let ‖·‖_ρ be the sup norm on S_ρ.

*Two lemmas for ω f' + κ f = r, κ and r analytic and periodic on S_ρ, no loss of strip width.*

1. If Re κ ≥ κ_min > 0 on S_ρ then f(θ) = (1/ω) ∫₀^∞ exp(−(1/ω)∫_{θ−s}^{θ} κ) r(θ − s) ds is the periodic solution, the
   integral runs along the horizontal line through θ, and ‖f‖_ρ ≤ ‖r‖_ρ/κ_min.
2. If ⟨κ⟩ ≠ 0 (a real number, since γ is real on the real axis), write κ = ⟨κ⟩ + ω Φ' with Φ periodic. Then f = e^{−Φ} g
   with ω g' + ⟨κ⟩ g = e^{Φ} r, and g(θ) = (1/ω) ∫₀^{2π} W(s) (e^{Φ} r)(θ − s) ds with W(s) = e^{−⟨κ⟩ s/ω}/(1 −
   e^{−2π⟨κ⟩/ω}). The integral of |W| over a period is ω/|⟨κ⟩|, so ‖f‖_ρ ≤ e^{2‖Re Φ‖_ρ} ‖r‖_ρ/|⟨κ⟩|.

With κ = κ_k = (k + 1)(1 − γ) − n/2: Re κ_k ≥ (k + 1)δ₁ − n/2 ≥ (k + 1)δ₁/2 for k + 1 ≥ n/δ₁. So for k ≥ k₀ := n/δ₁
lemma 1 gives ‖p_k‖ ≤ 2‖r‖/((k + 1)δ₁), a gain of 1/k. For k < k₀ lemma 2 applies by (N), with a constant C_k that does
not depend on the later orders. (With only (N) and not (H) lemma 2 at large k has e^{2‖Re Φ‖} with Φ ~ k times the
oscillation of γ, which grows like e^{ck}.)

*Scaling.* Set F̃_k = ε^k F_k for p, m, a, c, and for the series G, H, q, r of 2.2. The recursions become

```
(k + 1) c̃_{k+1} = ε (k c̃_k − G̃_k),        2(k + 1) ã_{k+1} = ε (2k ã_k − H̃_k),
2(k + 1) m̃_{k+1} = ε [ω m̃_k' − ε ω m̃_{k−1}' + …]  (the other terms of the m equation: convolutions of order ≤ k, each times ε),
ω p̃_k' + κ_k p̃_k = (n/2) m̃_k + ε ω p̃_{k−1}' − Σ_{j<k} q̃_{k−j} j p̃_j + Σ_{i=1..k} (G̃_i − c̃_i) p̃_{k−i} + (n/2) Σ_{i=1..k} c̃_i (p̃ + m̃)_{k−i}.
```

Only order 0 carries no ε. For i ≥ 1 the scaled series c̃_i, ã_i, G̃_i = (n − 1)[c̃(ã² − 1)]_i, q̃_i = −(c̃_i + G̃_i)/(i
+ 1), with a further −ε at i = 1, and r̃_i are each ε times a quantity built from lower orders (c̃_i and ã_i by the
recursions above; G̃_i because the term with c̃_0 = 1 has ã_i or (ã²)_i, and the others have a factor c̃_l, l ≥ 1), and
m̃_k (k ≥ 1) is ε times lower orders. So every term on the right side of the order k ≥ 1 equations has a factor ε or a
factor of order ≥ 1 of c̃, ã, G̃, q̃, m̃.

*Induction.* Let N_j(δ), 0 < δ < ρ, be the sup over S_{ρ−δ} of the largest of |p̃_j|, |m̃_j|, |ã_j|, |c̃_j|. Let A bound
the order-0 data on S_ρ (including 1 and n). Claim: N_0 ≤ A, and N_j(δ) ≤ ε B (j + 1)^{−2} δ^{−j} for j ≥ 1, with B a
polynomial in A and constants of n, ω, ρ, δ₁ and the C_k of lemma 2, k < k₀, and ε ≤ 1/B.

- A τ-derivative of order j − 1 costs, by Cauchy's estimate on discs of radius d = δ/j, a factor j/δ and moves δ to δ −
  d, which multiplies δ^{−(j−1)} by at most e. The division by κ_j (≥ jδ₁/2 for j ≥ k₀) or by 2j removes the factor j.
  These terms are ≤ ε (2e ω/δ₁) max(A, ε B) (j + 1)^{−2} δ^{−j}, up to an absolute factor.
- A product Σ_{i+l=j} X̃_i Ỹ_l of two classes with a factor of order ≥ 1 gives ≤ ε B (A + ε B) C₁ (j + 1)^{−2} δ^{−j},
  by Σ_{i+l=j} (i + 1)^{−2} (l + 1)^{−2} ≤ C₁ (j + 1)^{−2}. The terms with an extra factor l in the sum (q̃_{j−l} l p̃_l
  in the p equation, (l + 1) m̃_{l+1} r̃_{j−l} in the m equation) give (j + 1)^{−1} instead, since Σ_{l<j} (j − l +
  1)^{−2}(l + 1)^{−1} ≤ C₂ (j + 1)^{−1}, and the division by κ_j ~ j or by 2(j + 1) removes the lost power. The
  algebraic recursions for c̃ and ã divide by j + 1 and lose nothing.

Collecting, N_j(δ) ≤ ε C₃ (1 + A + ε B)³ (j + 1)^{−2} δ^{−j} with C₃ depending on n, ω, δ₁, ρ and the C_k. Take B = C₃
(2 + A)³ and ε ≤ 1/B, so that ε B ≤ 1: the right side is ≤ ε B (j + 1)^{−2} δ^{−j} and the induction closes. Undoing the
scaling, ‖F_j‖_{ρ−δ} ≤ B ε^{1−j} δ^{−j}, so the series converges for |u| < ε δ in the strip S_{ρ−δ}. Take δ = ρ/2.
Uniqueness: at each order the equation has one periodic solution by (N): lemmas 1 and 2 give existence, and the
homogeneous equation has no periodic solution when ⟨κ_k⟩ ≠ 0. ∎

**What the proof uses and where it breaks.**

- The gain 1/k from dividing by κ_k beats the loss k of the τ-derivative. That needs Re κ_k ≳ k on the strip, which is
  (H).
- If γ reaches 1 on the real axis while ⟨γ⟩ < 1, the integrating factor of lemma 2 is e^{O(k)} at order k and the
  estimate composes to C_k ~ e^{c k²}: there is no radius from this proof. The statement may still be true, and this
  note does not know.
- At ⟨γ⟩ = 1 the mean exponent is −n/2 for every k, and the gain in k is lost.
- At a resonance, (N) fails: the equation of order k = s has no solution unless its right side has zero mean against the
  adjoint periodic solution, or it has a one-parameter family when it does (the logarithmic terms of a Fuchsian system).
- The radius in u is at most 1 (the center x = 0 is a singular point of (E1)), and the proof gives ε δ, small.

## 4. The count

### 4.1 The table

Clock: τ = −ln(−t) with the time coordinate chosen so that the cone is x = 1 at every τ, that is c(τ, 1) = 1. This uses
up the one free function of the time coordinate.

| | Free data | Where it enters | Fixed by |
|---|---|---|---|
| Center (A_series_convergence.md) | p₁(θ) and c₀(θ): 2 periodic functions | the series in x at x = 0, with a₀ = 1, a₁ = 0 | the choice of solution |
| Cone (section 2) | m₀(θ): 1 periodic function | the series in u = 1 − x at x = 1 | the choice of solution; the clock c₀ = 1 is a gauge; a₀ from the constraint, p₀ from (E3) |
| Middle circle x = x_m | p, m, c from each side must agree: 3 periodic functions | 3 equations of functions | a agrees by the constraint (4.2) |
| Numbers | ω (Δ = 2π/ω) as an unknown; the shift of τ | | ω: no equation fixes it alone; the shift: a symmetry, a phase condition removes it |

So: 3 free functions against 3 conditions, and one number ω against one number, the phase. The clock was used on the
cone, which is why c₀ at the center is a free function and not a gauge there. It is Gundlach's ξ₀(τ): he puts it at the
cone and at the center together because ζ = ln(r/t) − ξ₀(τ) has both ends. In this note's variables the cone is fixed
and ξ₀ appears as c₀(θ) at the center. Counted that way, p₁ and c₀ at the center and m₀ at the cone are his Y₁, ξ₀ and
X₊₀ (the fields' names differ, and I did not check the identification beyond the count).

### 4.2 Why the fourth function agrees

Each side's series satisfies (E1) to (E4) on its side, and M = 0 on it (at the center by A_series_convergence.md, at the
cone by 2.3). Suppose p, m, c agree at x_m (as functions of θ) and call the two values of a a_L and a_R. At x_m, (E2)
gives x a_x = H/2 and M = 0 becomes an equation in τ alone:

```
a_τ = −½ [a (p² + m²) + (n − 1)(a − a³)] + a c (p² − m²)/(2x).
```

With b = 1/a² it is linear: ω b' = A b − (n − 1), A(θ) = p²(1 − c/x) + m²(1 + c/x) + n − 1. On the cone, x = c = 1, A =
2m² + n − 1, the equation of 2.3. The difference d = b_L − b_R solves ω d' = A d, so d = d(0) exp((1/ω)∫₀^θ A), which is
periodic only if d = 0 or ⟨A⟩ = 0. So a agrees whenever ⟨A⟩ ≠ 0 at x_m. *Proved*, with that condition. It is a condition
on the values of p, m, c at x_m, and `check_series_cone.py state` prints ⟨A⟩ at x_m = 0.4 for solution 1 (section 5). It
is not implied by the count. This is the one place where "a follows from the constraint" has a hypothesis.

### 4.3 What follows and what does not

Follows (*proved*, by counting): the system is square in functions, with the number ω against the phase. If the matching
map F(p₁, c₀, m₀; ω) is continuously differentiable between function spaces, the solutions are isolated modulo the shift
wherever the bordered linear part (a phase row added) is invertible, by the implicit function theorem, and discrete
solutions are what one expects: Gundlach's statement, reached from the series at both ends.

Does not follow:

- Existence of any solution (the argument says nothing about whether F = 0 has a solution).
- That the linear part is invertible at a given solution (section 5 gives numbers for solution 1 at D = 4 only).
- Uniqueness, and the choice of ω: other solutions have other ω and the count does not select among them.
- That F is a C¹ map of a fixed space. The solution maps of the transport lose strip width (a Cauchy–Kovalevskaya type
  argument), and the series in x at the center has radius set by the data (about 0.017 in x for solution 1 here, section
  5).

### 4.4 Fredholm index 0 between spaces of functions analytic in strips: not shown

What is missing:

- A space on which the linear part is a bounded map. The estimates of section 3 lose no strip width at the cone, but I
  did not write the same for the solution of the linearized (E3) and (E4) along x from a circle near the center to x_m,
  nor the radius of the series at the center for the perturbed data, so the composed map is not shown to be bounded on
  one space.
- The index. A bounded invertible principal part plus a compact term gives index 0. In the Fourier basis each of the
  three unknown functions meets a first-order operator ω∂_θ plus the means ⟨κ_k⟩, but I did not show that the cross
  terms are compact.
- The numbers of section 5 give the shape on truncations (*numerical evidence*, solution 1 at D = 4): with the rows
  taken to three times the harmonics of the unknowns, the smallest singular value of the bordered matrix falls slowly in
  H (about 1/H), and with rows only up to H it falls fast. A map that gains derivatives in the high harmonics looks like
  that, and a bounded inverse between spaces that differ by a few derivatives allows it. The weighted columns do not
  settle it (section 5.4). It is not a proof of index 0.

## 5. Numbers

Every number here is in a CSV file of `proof/` or in the output of the command beside it (section 6). The state is the
stored solution 1 at D = 4 (n = 2, ω = 1.8236169227346546, 161 radial nodes, 192 samples of τ).

### 5.1 The series for a test function

m₀ = 0.25 + 0.08 cos θ, n = 2, ω = 1.5, 127 samples of θ, orders 0 to 40, at 220 and 320 bits
([series_cone_test.csv](series_cone_test.csv)). *Numerical evidence* that the recursion of 2.2 solves (E1) to (E4) and
the constraint, on exact data:

| Quantity | Value | Bar |
|---|---|---|
| constraint M, every order, relative to (k + 2) times the largest coefficient so far | 3.60e-63 | 1e-20 |
| E3 residual, the same scaling | 6.45e-63 | 1e-20 |
| mean exponent, from the equation against the formula, k = 0..40 | 0 (equal to double precision) | 1e-8 |
| mean exponent, from the equation against the one used by the recursion | 0 | 1e-8 |
| root test of the radius in u at k = 10, 20, 30, 40 | 0.123936, 0.120294, 0.118549, 0.117516 | none |
| root test ρ_k, relative difference between 220 and 320 bits, k ≥ 20 | 0.0 | 1e-6 |

The root test is ρ_k = N_k^(−1/k), with N_k the largest sup norm of the order-k coefficients of p, m, a and c. It is an
estimate of the radius of convergence in u from finite order, not a bound. The test function is an exact input, so it
has no state error to compare with.

A second route, `python3 proof/check_series_cone_second.py`, does not use the recursion of 2.2: it finds each
coefficient from the residuals of (E1) to (E4) themselves, in float64. At n = 2 and n = 3.5 the operator on p_k acts on
a constant as (k + 1)(1 − γ) − n/2 for k ≤ 5 (at most 8.9e-10 off, bar 1e-7), and the constraint holds at orders 0 to 8
(2.9e-10, bar 1e-7). At n = 2 its root test at order 10 is 0.123936, as in the table (4.8e-8 apart, bar 1e-6). The two
programs share the equations and the test function. `--mutate=order0` and `--mutate=e3` exit 1.

### 5.2 The series against the stored state

The series is built from the state's own m₀ on the cone (35 harmonics, 383 samples of θ so that products of 35 harmonics
are not aliased, orders 0 to 44, 220 and 320 bits), then evaluated at u = 1 − x and compared with the state at the same
x ([series_cone_state_compare.csv](series_cone_state_compare.csv), relative max difference of each field):

| x | p | m | a | c |
|---|---|---|---|---|
| 0.90 | 2.35e-11 | 1.61e-11 | 1.52e-12 | 2.42e-13 |
| 0.80 | 1.84e-10 | 1.13e-10 | 5.06e-12 | 1.02e-12 |
| 0.70 | 1.42e-11 | 2.56e-11 | 1.13e-12 | 2.00e-13 |

The state's own error, from carrying the stored state at x = 0.9 to 0.8 and to 0.7 by the equations (rtol 1e-12) and
comparing with the stored state there: 2.23e-10. The bar is max(1e-8, 2.23e-10) = 1e-8, and the worst difference at x =
0.9 is 2.35e-11: **met**. The differences are of the size of the state's own error at x = 0.8 (1.84e-10 against
2.23e-10), not below it. They are differences of two things made by different code from the same state and are not an
enclosure.

The constraint and E3 residuals of this series are 7.40e-24 and 3.79e-24 (bar 1e-20, met). On 127 samples of θ the same
command fails them (constraint 1.33 relative), because products of 35 harmonics alias on 127 samples; with 15 harmonics
on 127 samples it gives constraint 2.08e-8, E3 1.97e-6 and a difference of 1.37e-8 in a at x = 0.9 (the bar missed).
Those two runs are kept in the raw folder. So the grid size is part of the check, and 383 samples is its default.

The mean exponents of solution 1 ([series_cone_state_series.csv](series_cone_state_series.csv), k = 0..44, the equation
against the formula agree to 0 at every k, bar 1e-8; ⟨γ⟩ = ⟨c_x⟩ = 0.38614):

| k | mean exponent from the equation | from the formula (k+1)(1−⟨γ⟩) − n/2 |
|---|---|---|
| 0 | -0.3861447252 | -0.3861447252 |
| 1 | 0.2277105497 | 0.2277105497 |
| 2 | 0.8415658245 | 0.8415658245 |
| 3 | 1.4554210993 | 1.4554210993 |
| 4 | 2.0692763741 | 2.0692763741 |
| 5 | 2.6831316490 | 2.6831316490 |
| 10 | 5.7524080231 | 5.7524080231 |
| 20 | 11.8909607714 | 11.8909607714 |
| 30 | 18.0295135197 | 18.0295135197 |
| 40 | 24.1680662679 | 24.1680662679 |

No exponent vanishes: the resonance condition of 2.4, k + 1 = n/(2(1 − ⟨γ⟩)) = 1.629, is not an integer. The homogeneous
solutions go as u^0.629, so a perturbation that excites them is continuous at the cone and not C¹, which is why the
smoothness at the cone is a real condition. The root test of the state's series at 220 and 320 bits (equal): k = 10, 20,
30, 44: 1.085185, 0.799166, 0.770070, 0.801921; the estimate of the radius in u is about 0.8, which covers x = 0.7 (u =
0.3). The mean of A at x = 0.4, used in 4.2, is 1.6407 (range 0.79 to 2.18), not zero.

### 5.3 The matching map's linear part

Unknowns: harmonics up to H of p₁ and c₀ at the center (center series at x = 0.006, 30 orders) and of m₀ at the cone
(cone series at x = 0.8, 40 orders), and ω. Rows: the mismatch of p, m and c at x = 0.4 (center series carried 0.006 →
0.4, cone series 0.8 → 0.4, by the linearized equations about the stored state), as harmonics up to 3H. The columns are
tangents of the series computed by mpfr differences at ε = 1e-25 and 160 bits. The border row is the direction of the
shift of τ: the θ-derivative of the three base functions, in harmonics, so that the perturbations are taken orthogonal
to a translation in θ. The series against the state before anything is carried: center 1.50e-6 at x = 0.006, cone
7.33e-8 at x = 0.8 (bars 1e-5 and 1e-6, met).

The linear transport of the columns against a finite difference of the nonlinear flow (`tangent`, one center column and
one cone column, ε = 1e-6): relative max difference at most 1.60e-5 (bar 1e-4, met); with the linearization scaled by
0.99 (`--mutate=tangent`) 4.4e-2 and 2.9e-2, exit 1. This is the check that the columns are tangents of the flow, and it
is what the rows rest on.

Smallest singular value of the matrix with the border row, in the sector of odd harmonic numbers for p₁ and m₀ and even
for c₀ ([series_cone_iso_sym.csv](series_cone_iso_sym.csv)):

| H | unknowns | rows to H | rows to 2H | rows to 3H | 3H, weight (1+h) | 3H, weight (1+h)² | shift leak \|Jz\|/\|z\| |
|---|---|---|---|---|---|---|---|
| 3 | 11 | 3.131e-3 | 4.447e-3 | 4.750e-3 | 2.152e-2 | 1.459e-1 | 6.27e-2 |
| 5 | 17 | 1.340e-3 | 3.712e-3 | 3.808e-3 | 1.497e-2 | 1.348e-1 | 3.78e-2 |
| 7 | 23 | 6.636e-4 | 2.750e-3 | 2.878e-3 | 1.007e-2 | 9.194e-2 | 2.44e-2 |
| 9 | 29 | 3.086e-4 | 1.949e-3 | 1.966e-3 | 8.425e-3 | 6.384e-2 | 1.68e-2 |
| 11 | 35 | 1.372e-4 | 1.418e-3 | 1.430e-3 | 7.823e-3 | 5.413e-2 | 1.19e-2 |
| 13 | 41 | 6.235e-5 | 1.133e-3 | 1.148e-3 | 7.517e-3 | 4.209e-2 | 8.76e-3 |
| 15 | 47 | 2.942e-5 | 9.472e-4 | 9.525e-4 | 7.355e-3 | 3.229e-2 | 6.55e-3 |

All harmonics, no symmetry assumed ([series_cone_iso_all.csv](series_cone_iso_all.csv)):

| H | unknowns | rows to H | rows to 2H | rows to 3H | 3H, weight (1+h) | 3H, weight (1+h)² | shift leak \|Jz\|/\|z\| |
|---|---|---|---|---|---|---|---|
| 2 | 15 | 4.254e-3 | 8.843e-3 | 1.081e-2 | 5.195e-2 | 2.475e-1 | 1.06e-1 |
| 4 | 27 | 1.743e-3 | 4.530e-3 | 4.674e-3 | 1.935e-2 | 1.063e-1 | 5.39e-2 |
| 6 | 39 | 7.982e-4 | 3.152e-3 | 3.241e-3 | 1.520e-2 | 5.052e-2 | 3.06e-2 |
| 8 | 51 | 4.337e-4 | 2.291e-3 | 2.324e-3 | 1.015e-2 | 4.813e-2 | 1.95e-2 |
| 10 | 63 | 2.225e-4 | 1.680e-3 | 1.690e-3 | 8.470e-3 | 4.341e-2 | 1.31e-2 |
| 12 | 75 | 1.003e-4 | 1.263e-3 | 1.277e-3 | 7.820e-3 | 3.761e-2 | 9.25e-3 |
| 14 | 87 | 4.217e-5 | 1.055e-3 | 1.062e-3 | 7.500e-3 | 3.385e-2 | 6.79e-3 |

Reading (*numerical evidence*, one solution, truncations):

- The smallest singular value is nowhere near zero: at H = 15 it is 9.5e-4 (rows to 3H) in the symmetric sector and at H
  = 14 it is 1.06e-3 with no symmetry assumed. The script's test for a singular matrix is 1e-12 on the rows-to-H column,
  whose smallest entry is 2.9e-5. No singular matrix is seen.
- It is not constant. Rows to 3H: 4.75e-3 at H = 3 to 9.52e-4 at H = 15, a fall by a factor 5 over a factor 5 in H, as
  1/H would (H times the value runs between 1.4e-2 and 2.0e-2). Rows only to H make it fall by a factor 0.68 per
  harmonic (0.46 per step of 2 in H), which is an artifact of cutting the rows: the high rows are what the high columns
  reach.
- The forecast of 1e-3 to 1e-1, falling slowly, was met at H ≤ 13 and missed at H = 15 by 5% (9.5e-4).
- With rows weighted by (1 + h) the value stops falling (7.5e-3, 7.4e-3 at H = 13, 15); with (1 + h)² it still falls
  (0.146 at H = 3, 4.2e-2 at H = 13, 3.2e-2 at H = 15). So the value depends on the norm in which the rows are measured,
  and a clean reading "smooths by exactly one derivative" is not supported. Whether the linear part has a bounded
  inverse on any single space of analytic functions is not decided here.
- The shift of τ is a near null direction of the unbordered matrix: |Jz|/|z| = 6.5e-3 at H = 15 (symmetric) and falls
  with H, which says that the matching map is invariant under the shift to the accuracy of the truncation, and so that
  the phase condition of 4.1 is needed. The border does not change the smallest singular value much (rows to 3H:
  bordered 9.52e-4, unbordered 9.49e-4 at H = 15), so the smallest singular direction is not the shift.
- The a row evaluated on the null vector ("a-row on null" in the CSV) is 3.1e-5 at H = 15 and 7.8e-5 at H = 9 (1.1e-3 at
  H = 3): the a-mismatch is small where the other three rows are, as 4.2 says it should be, to the accuracy of the
  truncation.

## 6. Commands and controls

From the repository root, with the stored state `d4.npz` as `--state=PATH`. Each command exits 0 on a pass and 1 on a
failed bar. The venv of #1326s5 (python 3.14.10, numpy 2.5.4, scipy 1.18.1, gmpy2 2.3.2, sympy). The script needs mpfr
(gmpy2) and does not need 80-bit longdouble.

| Command | Checks | Exit | Control (`--mutate=`) | Exit |
|---|---|---|---|---|
| `test --csv=proof/series_cone_test.csv` | constraint, E3 and exponents on the test function | 0 | exponent: wrong mean exponent | 1 |
| | | | constraint: broken constraint | 1 |
| | | | clock: the clock condition dropped | 1 |
| `sym` | M obeys x M_x = −½[…]M by (E1) to (E4) | 0 | symbol: n/2 changed to n/3 in (E3) | 1 |
| `state --state=PATH --csv=… --csv_state=…` | series against the state at x = 0.9, 0.8, 0.7 | 0 | exponent, constraint, clock | 1, 1, 1 |
| `tangent --state=PATH` | linearized transport against a finite difference | 0 | tangent: linearization × 0.99 | 1 |
| `iso --state=PATH --sector=sym …` | series against the state, no singular matrix, shift is a near null direction | 0 | exponent, constraint, clock: cone series wrong | 1, 1, 1 |
| | | | nofix: no phase condition | 1 |

The decisive lines of the controls: `test --mutate=exponent`: FAIL constraint, E3 residual, exponent used;
`state --mutate=exponent`: FAIL constraint, E3 residual, exponent used (p differs from the state by 7.93e-03 at x =
0.9); `iso --mutate=clock`: cone series differs from the state by 9.4e-03; `iso --mutate=nofix`: no phase condition, the
border row is zero.

## 7. What is not shown

- Existence of a solution of the matching, its invertibility, uniqueness: 4.3.
- Fredholm index 0 in strip spaces: 4.4.
- Explicit constants in the radius of the cone series (3): the proof gives a positive radius; the radius seen for
  solution 1 is about 0.8 in u (5.2), a number of the root test at 45 orders and not a bound.
- The case ⟨γ⟩ ≥ 1 somewhere, or a resonance: the proof of 3 does not cover it. Solution 1 at D = 4 has γ between 0.2696
  and 0.5033 on the cone (the `state` output) and no resonance.
- That the center series (A_series_convergence.md) and the cone series are the only solutions near their circles. The
  count assumes each end is described by these series.
- That Gundlach's identification of the three free functions holds beyond the count, and the comparison of the exponent
  with RT_FORMULATION.md 17.5 (the identification of its κ_i with γ and n/2 is not checked).
- Other D, other solutions than solution 1 at D = 4.
