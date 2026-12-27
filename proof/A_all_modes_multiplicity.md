# A_all_modes_multiplicity: at finite D a counted mode's order is its multiplicity (#361, S1)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction. Reviewed once: no error that changes a statement, and
this text includes the four repairs ([A_all_modes_multiplicity_review.md](A_all_modes_multiplicity_review.md)). Status
words as in [AGENTS.md](../AGENTS.md). Code `solver/inner_conv/mode_multiplicity.py`. Notation of
[A_all_modes_box.md](A_all_modes_box.md) 1 and [A_all_modes_smooth.md](A_all_modes_smooth.md) 1, 2: e = 1/n, n = D − 2,
e₁ = e/(1 − e), I f = ½∫₀^u f, u = e x², τ = −ln(−t), and **T = π/ω** the time of one echo (the Euler operator is
written u∂_u, never T).

## The statement in plain words

[A_all_modes_box.md](A_all_modes_box.md) counts the zeros of 1 − K(λ, e) with Re λ > −0.1 in one strip: three, each with
the multiplicity of Gohberg and Sigal. That is a count of a function's zeros. The thresholds need a count of dimensions:
how many independent solutions e^{λτ}·(polynomial in τ)·(periodic) the linearized flow has there. This note shows the
two numbers are equal for every real D ≥ 10026/13, mode by mode. Then the Riesz projection P of the monodromy M_E on the
three has rank 3, and λ = 0, λ = 1 and the growing mode are each simple: no Jordan block, no second eigenvector.

## Theorem

Let D ≥ 10026/13, e = 1/(D − 2), and let (Y, ω) be the certified solution. Let L_e be the linearization of the equations
about it (section 1), 𝒫 = 𝒜₁(ρ)², 𝒢(λ) ⊂ 𝒫 the span of all chains of L_e at λ, and M_E the monodromy of the linearized
flow over one echo on the analytic space E of [A_all_modes_smooth.md](A_all_modes_smooth.md) 2.

1. For every λ₀ with Re λ₀ > −0.1 (strip −ω < Im λ₀ ≤ ω): the order of the zero of 1 − K(λ, e) at λ₀, in the sense of
   Gohberg and Sigal, is dim 𝒢(λ₀). The partial multiplicities are the sizes of the Jordan blocks of L_e on 𝒢(λ₀).
2. 𝒢(λ₀) is mapped one to one onto the root space of M_E at μ₀ = e^{λ₀T}, and the Jordan blocks go to Jordan blocks.
   No eigenvalue of M_E lies on |μ| = e^{−0.1T}.
3. rank P = 3 for P the Riesz projection of M_E on |μ| > e^{−0.1T}. The eigenvalues are 1, e^T and e^{λ₃T}, λ₃ > 1.5
   real, each of algebraic multiplicity 1.

*Status:* *proved*, from the inputs of section 6: the certified count of A_all_modes_box.md, Theorem A of smooth,
Theorem 2 of [A_all_modes_disc.md](A_all_modes_disc.md) with its certified numbers, and the quoted theory of Gohberg and
Sigal. Where the proof uses one of them it says so. The numerical check (section 7) is *numerical evidence* for the
identity of section 1.

## 1. The operator L_e and the identity (step 1)

**The equations.** With P = ½(Y² + e u Z²) and c = exp(½∫₀^u E), the solution satisfies (A_all.md 1)

    (2u∂_u + 1 + ∂_τ)Y = (1 + e(2u∂_u + 1))(cZ),
    u(2u∂_u + 2 + ∂_τ)Z = 2u∂_u(cY),
    (1 + e₁(2u∂_u + 2))E = P + e₁uE(P − E).

A perturbation e^{λτ}(h, k)(u, ωτ) of (Y, Z) turns ∂_τ into λ + ω∂_θ. Its perturbed E is d and its perturbed c is c·I d.
On the coefficient (j, μ) put D₁ = 2j + 1 + iμω, D₂ = D₁ + 1, a = 1 + e(2j + 1), H = 1/(1 + e₁(2j + 2)), (Qf)_j = 2(j +
1)f_{j+1} (in the scaled coefficients f[j, μ] = f_{jμ}ρ^j of second.md 1, 2(j + 1)/ρ), W = cY, G = cZ, and Y₁, Z₁, R₁ as
in box.md 1. Linearizing the E equation gives (1 − HR₁)d = H(Y₁h + Z₁k). R₁ carries a factor u, so HR₁ raises the power
of u by at least one, and (1 − HR₁)⁻¹ = Σ(HR₁)^m is a finite sum on each coefficient. So define, coefficientwise on 𝒫,

    d(h, k) = (1 − HR₁)⁻¹H(Y₁h + Z₁k),
    L_e(h, k) = ( −D₁h + a(G·I d + c k),  −D₂k + Q(W·I d + c h) ).

Then e^{λτ}v is a perturbation of the equations iff L_e v = λv: λ enters once, on the left. This is the L of second.md 1
at e = 0 (there H = 1, Y₁ = Y, Z₁ = R₁ = 0, a = 1).

**Where e > 0 differs from D = ∞.** (i) The weight a = 1 + e(2j + 1) multiplies the whole bracket of the first row. (ii)
d is not Yh: H ≠ 1, Y₁ = (1 + e₁uE)Y ≠ Y, and d depends on k through Z₁ and on itself through R₁. (iii) So k enters the
first row through G·I d_k, and the second row has a k–k coupling Q W I d_k, where d_h = (1 − HR₁)⁻¹HY₁, d_k = (1 −
HR₁)⁻¹HZ₁. The second diagonal block is no longer diagonal. (iv) Everything stays analytic in λ for Re λ > −1, the poles
being at Re λ ≤ −1 (first row) and Re λ ≤ −2 (second).

**Proposition 1** (*proved*). Write λ − L_e = [[P₁₁, P₁₂], [P₂₁, P₂₂]] in the blocks (h, k), so that P₂₂ = λ + D₂ −
QWId_k. (a) P₂₂ = (λ + D₂)(1 − B_λ W I d_k), and 1 − B_λWId_k raises the power of u by at least one, so P₂₂ is
invertible coefficientwise for Re λ > −2. On 𝒜(s), s = r, ρ, with Re λ ≥ −0.1 and q(s) < 1 of disc.md 4.2, ‖B_λWId_k‖ ≤
½β‖Z₁‖‖W‖/(1 − ‖R₁‖) < 1, so P₂₂⁻¹ and P₂₂⁻¹P₂₁ = −(1 − B_λWId_k)⁻¹B_λ(WId_h + c) are bounded and analytic in λ, and
agree with the coefficientwise solution. (b) The Schur complement Σ(λ) = P₁₁ − P₁₂P₂₂⁻¹P₂₁ is

    Σ(λ) = (λ + D₁)(1 − K(λ, e)),  K(λ, e) the operator of box.md 1,

coefficientwise, where on 𝒜(s) the operators K, 1/(λ + D₁) (norm ≤ 1/(1 + σ), σ = −0.1) and (λ + D₁)⁻¹P₁₂ = −A(c +
GId_k) (A = a/(λ + D₁) is bounded although a is not) are bounded and analytic in λ.

*Proof.* (a) P₂₂ = λ + D₂ − QWId_k and (λ + D₂)⁻¹Q = B_λ. Z₁ and I raise the power by at least 1, Q lowers it by 1, and
(1 − HR₁)⁻¹ does not lower it, so B_λWId_k raises it by at least 1. The norm bounds are those of disc.md 4.2: ‖H‖ ≤ 1,
‖I‖ ≤ s/2, ‖B_λ‖ ≤ β/s, and q = ½β‖Z₁‖‖W‖ + ‖R₁‖. (b) For h ∈ 𝒜(s) let k = −P₂₂⁻¹P₂₁h and d = d(h, k). Then k solves the
second row, k = B_λ(WId + ch), and d = H(Y₁h + Z₁k + R₁d): these are the two equations that define K in box.md 1. The
first row of (λ − L_e)(h, k) is (λ + D₁)h − a(GId + ck) = (λ + D₁)(h − A(GId + ck)) = (λ + D₁)(1 − K)h, because A = a/(λ
+ D₁). ∎

So λ − L_e = [[1, P₁₂P₂₂⁻¹], [0, 1]]·diag(Σ, P₂₂)·[[1, 0], [P₂₂⁻¹P₂₁, 1]]. At D = ∞ this is Lemma 1 of second.md.

*Checked* (*numerical evidence*, `mode_multiplicity.py`, D = 1000 and 2002, box j ≤ 23, |μ| ≤ 17 plus 12 harmonics of
room): (1) L_e built from pilot's field matrices through (1 − HR₁)⁻¹, its Schur complement against K of `mode_pilot.py`,
at two complex λ: 4.4×10⁻¹⁶ and 4.7×10⁻¹⁶ (D = 1000), 7.0×10⁻¹⁶ and 5.0×10⁻¹⁶ (D = 2002). (2) (λ − L_e)(h, k) against
the derivative of the nonlinear residual of the equations, taken by the trapezoid rule on a circle |ε| = 10⁻² of 16
points in the step, for random h, k with j ≤ 2, |μ| ≤ 1: 2.5×10⁻¹⁵ and 8.4×10⁻¹⁶. Check (2) shares with (1) only the
recurrences of `mode_pilot.fields` for E and c. The residual's own weight 1 + e(2j + 1) and the elimination are written
again.

## 2. Chains and root functions (step 2)

Put ε = λ − λ₀, N = L_e − λ₀. A **chain** at λ₀ is v₁, …, v_m ∈ 𝒫 with N v₁ = 0, N v_i = v_{i−1}, the equations holding
coefficientwise (each coefficient of L_e v is a finite sum of continuous functionals of v ∈ 𝒫). 𝒢(λ₀) is the span of all
chains. N maps every chain vector into 𝒢, so N acts on 𝒢.

**Gohberg–Sigal.** For Ξ(λ) = 1 − K(λ, e) analytic on Re λ > −0.1, Fredholm there (a finite-rank change of an invertible
operator, box.md 2) and invertible at large Re λ, Ξ⁻¹ is meromorphic, with a pole of some finite order p at λ₀ (analytic
Fredholm theorem, *quoted*). A **root function** of order m is an analytic φ with φ(λ₀) ≠ 0 and Ξφ = O(ε^m). A
**canonical system** is built by taking φ₁ of the largest order κ₁, then φ₂ of the largest order κ₂ among those with
φ(λ₀) outside span φ₁(λ₀), and so on until the φ_j(λ₀) span ker Ξ(λ₀). The **multiplicity** of λ₀ is M(Ξ; λ₀) = Σκ_j,
and does not depend on the choices (Gohberg and Sigal 1971; *quoted*, definition and independence: the count of box.md 2
is a count of this number, by their Rouché theorem, which box.md Lemma 1 uses). The orders are at most p: if φ has order
m then φ = Ξ⁻¹·O(ε^m) and φ(λ₀) = 0 for m > p.

**Proposition 2** (*proved*). (a) If v₁, …, v_m is a chain of L_e at λ₀ and h_i the h-part of v_i, then φ = Σ ε^{i−1}h_i
is a root function of Ξ of order ≥ m. (b) If φ is a root function of order m, v = (φ, −P₂₂⁻¹P₂₁φ) = Σ ε^{i−1}v_i +
O(ε^m), then v₁, …, v_m is a chain. In both, φ(λ₀) = h₁ and v₁ = (h₁, k(h₁)). (c) dim 𝒢(λ₀) = M(Ξ; λ₀), and the numbers
κ_j are the sizes of the Jordan blocks of N on 𝒢(λ₀).

*Proof.* Since λ enters (λ − L_e)v only through λv, for v(λ) = Σ_{i≥1}ε^{i−1}v_i (convergent in 𝒫, and L_e applied
termwise) (λ − L_e)v(λ) = εv(λ) − Nv(λ) has the coefficient v_s − Nv_{s+1} at ε^s (v₀ = 0). So the first m equations of
a chain are exactly (λ − L_e)v(λ) = O(ε^m) coefficientwise, and for a chain of length m, (λ − L_e)Σ_{i≤m}ε^{i−1}v_i =
ε^m v_m. (a) Put r = (λ − L_e)v(λ) = ε^m v_m, so r ∈ 𝒫 and r = O(ε^m) in 𝒫. By Proposition 1(a), k = P₂₂⁻¹(r₂ − P₂₁h),
and the first row gives Σh = r₁ − P₁₂P₂₂⁻¹r₂. With Proposition 1(b) this is Ξφ = ε^m[(λ + D₁)⁻¹(v_m)_h + A(c +
GId_k)P₂₂⁻¹(v_m)_k]: bounded operators applied to elements of 𝒜, so Ξφ = O(ε^m) in 𝒜. φ(λ₀) = h₁ ≠ 0: if h₁ = 0 then
P₂₂k₁ = 0, so k₁ = 0 and v₁ = 0. (b) (λ − L_e)v = (Σφ, 0) = ((λ + D₁)Ξφ, 0) = O(ε^m) coefficientwise, so the first m
equations hold. The v_i are in 𝒫: Ξ(λ₀)h_i = −Σ_{l≥1}Ξ^{(l)}(λ₀)h_{i−l}/l! is in 𝒜(ρ) when h₁, …, h_{i−1} are, so Lemma
4.1 gives h_i ∈ 𝒜(ρ), and then k_i ∈ 𝒜(ρ) by Proposition 1(a). (c) By (a) and (b), a chain of length m starting at x ∈
ker N is the same as a root function of order ≥ m with φ(λ₀) = h(x); x ↦ h(x) is a bijection ker N → ker Ξ(λ₀) (its
inverse is h ↦ (h, −P₂₂⁻¹P₂₁h)). Let V_s = {x ∈ ker N: a chain of length s starts at x} = ker N ∩ N^{s−1}𝒢. Chains have
length ≤ p, so N^p = 0 on 𝒢. Put G_s = {v ∈ 𝒢: N^sv = 0}; N maps G_s into G_{s−1} with kernel ker N, which is finite
dimensional (≅ ker Ξ(λ₀), Fredholm), so dim 𝒢 = dim G_p ≤ p·dim ker N < ∞. x ∈ V_s iff x = N^{s−1}y for some y ∈ 𝒢 (then
y, Ny, …, N^{s−1}y is a chain). The canonical system picks, one after the other, vectors of largest index in the
decreasing filtration V₁ ⊃ V₂ ⊃ …, outside the span of the earlier ones; a vector of V_s is chosen until those span V_s,
so #{j: κ_j ≥ s} = dim V_s. A Jordan block of size b contributes one dimension to V_s for each s ≤ b. So the κ_j are the
block sizes and Σκ_j = Σ_s dim V_s = dim 𝒢. ∎

This is part 1 of the Theorem. It is the direct proof the task asked for. It uses only the linearity of λ − L_e in λ and
Proposition 1; the Gohberg–Sigal theory enters through the definition of M and the count of box.md.

## 3. From L_e to M_E (step 3)

**The flow.** [A_all_modes_smooth.md](A_all_modes_smooth.md) 1 writes the linearized flow of (Y, Z) as one transport
equation for R = Y − exZ on |x| ≤ √(r/e), x = √(u/e): R_τ + (x + c)R_x = (zero order terms), the zero-order terms being
bounded operators. The equation was *checked symbolically* there, and again here at D = 1000
(`mode_smooth_check.py transport` exit 0, residual 1.3×10⁻⁸ of terms to 25). E is the space of the R continuous on the
closed disc and analytic inside, which is the pair (Y, Z) of functions of u on |u| ≤ r: Y and Z are the even part of R
and −(odd part)/(ex), with the bounds ‖Y‖, ‖Z‖ ≤ max(1, 1/(eR))‖R‖ by the maximum principle. Take r ∈ (e m², ρ), so that
the closed disc |u| ≤ r is inside the open disc of convergence. By Theorem A of smooth (*proved* there from the
certified numbers, for D ≥ 10026/13) the solution operator U(τ, τ₀) is bounded on E and M_E = S U(T, 0) is compact, with
S = −1 (the background has (Y, Z)(τ + T) = −(Y, Z)(τ), and the equation is invariant under (Y, Z) ↦ −(Y, Z)). U(τ, 0)y
is the unique solution in C([0, τ₁]; E) of the Volterra equation along the rays, and is a classical solution in the open
disc for y ∈ E (the integrand is continuous along the ray, and R_x is jointly continuous by Cauchy's estimate).

**The map Θ.** Let v ∈ 𝒢(λ₀), Re λ₀ ≥ −0.1, and define δ_v(τ) = e^{λ₀τ}(e^{τN}v)(·, ωτ), a function of (τ, u), |u| ≤ ρ.
Since v ∈ 𝒫, its two components are continuous in θ with values in 𝒜(ρ) ⊂ E. The equation of a chain is (D₁ + λ₀)h_i =
a[GId + ck]_i − h_{i−1}, whose right side is in 𝒜(r′) for every r′ < ρ (a grows with j, so not in 𝒜(ρ)), and |D₁ + λ₀| ≥
max(2j + 1 + Re λ₀, |μω + Im λ₀|), so Σ(j + |μ|)|h_{i,jμ}|r′^j < ∞, and the same for k_i. So h_i and k_i are C¹ in θ and
in u for |u| < ρ, and δ_v is a classical solution of the linearized equations on |u| < ρ: for a chain vector v_i, the
product rule gives ∂_τ[e^{λ₀τ}p_i(τ)v_i] = e^{λ₀τ}[(λ₀p_i + p_i′)v_i + ωp_i∂_θv_i] and the equations give L_ev_i = λ₀v_i
+ v_{i−1}, so the equation holds iff p_i′ = p_{i+1}, p_m′ = 0, which is p_i = τ^{m−i}/(m − i)! = the coefficient of
e^{τN}. Put Θv = δ_v(0) = v(·, 0) ∈ E.

**Proposition 3** (*proved*, with Theorem A). (a) δ_v(τ) = U(τ, 0)Θv for τ ≥ 0, and M_EΘ = μ₀ΘE_N on 𝒢(λ₀) with μ₀ =
e^{λ₀T} and E_N = e^{TN}. Hence Θ𝒢 ⊂ V_E(μ₀), the generalized eigenspace, and (M_E − μ₀) = μ₀(E_N − 1) there, with the
same kernel chains as N. (b) Θ is injective. (c) Θ is onto V_E(μ₀). So dim 𝒢(λ₀) = dim V_E(μ₀) and the Jordan blocks
agree.

*Proof.* (a) δ_v is continuous in τ into E and satisfies the equation, so it satisfies the Volterra equation along the
rays (differentiate along them), and the solution in C([0, T]; E) is unique, so δ_v(τ) = U(τ, 0)δ_v(0). At τ = T: v has
odd harmonics, v(·, π) = −v(·, 0), so δ_v(T) = −e^{λ₀T}(e^{TN}v)(·, 0), and M_EΘv = −δ_v(T) = μ₀Θ(e^{TN}v). Since N is
nilpotent on the finite-dimensional 𝒢, E_N − 1 = TNφ(TN) with φ(x) = Σx^k/(k + 1)! invertible, so (E_N − 1)^k has the
kernel of N^k. (b) Let v ≠ 0 in 𝒢 with Θv = 0, and k ≥ 1 least with N^kv = 0. By (a) δ_v ≡ 0 for τ ≥ 0, that is
Σ_{l<k}(τ^l/l!)(N^lv)(u, ωτ) = 0. Divide by τ^{k−1} and let τ → ∞: (N^{k−1}v)(u, ωτ) → 0, each N^lv being bounded for
|u| ≤ r. It is a continuous 2π/ω-periodic function of τ, so it is 0 for every θ and u, so N^{k−1}v = 0, against the
choice of k. (c) Let z ∈ V = V_E(μ₀), finite-dimensional by Riesz–Schauder (M_E compact, μ₀ ≠ 0). M_E|_V = μ₀e^{S₀} with
S₀ nilpotent, a polynomial in M_E − μ₀. Put w_z(τ) = U(τ, 0)e^{−S₀τ/T}z, v_z(τ) = e^{−λ₀τ}w_z(τ), 0 ≤ τ ≤ T. Then w_z(T)
= U(T, 0)e^{−S₀}z = −M_Ee^{−S₀}z = −μ₀z, so v_z(T) = −z = −v_z(0), and v_z extends to an antiperiodic function of τ,
continuous, piecewise C¹ and Lipschitz, of θ = ωτ. Its Fourier coefficients are in odd μ. Differentiating, w_z′ = 𝔏w_z −
T⁻¹w_{S₀z}. With w = e^{λ₀τ}v_z one has w′ − 𝔏w = e^{λ₀τ}(λ₀ − L_e)v_z, since 𝔏 acting on e^{λ₀τ}v is e^{λ₀τ}(L_e +
ω∂_θ)v. So (L_e − λ₀)v_z = T⁻¹v_{S₀z} = v_{S′z}, S′ = S₀/T. The equation holds almost everywhere in θ and v_z is
Lipschitz, so it holds for the Fourier coefficients. By Lemma 4.2 and the application after it, v_z ∈ 𝒫 for every z ∈ V.
Then v_z, v_{S′z}, v_{S′²z}, … is a chain (S′ nilpotent), so v_z ∈ 𝒢(λ₀), and Θv_z = v_z(0) = z. ∎

## 4. The spaces (step 4)

**Lemma 4.1** (the inhomogeneous form of Theorem 2 of disc.md, *proved*). Suppose q(s) < 1 and e‖c‖_s² < s for s = r and
s = ρ, Re λ ≥ −0.1, h ∈ 𝒜(r) with Ξ(λ)h = f, f ∈ 𝒜(ρ). Then h ∈ 𝒜(ρ).

*Proof.* Lemmas 3 and 4 of disc.md give J, M with ‖K_tt‖_s < 1 in 𝒜(s), s = r, ρ (the tail beyond j > J, |μ| > M). The
tail of h solves t = K_tt t + K_th h_h + P_tf. The right side is in 𝒜(ρ) (h_h has finitely many coefficients, K bounded
on 𝒜(ρ)), so there is a solution in 𝒜(ρ). Since 𝒜(ρ) ⊂ 𝒜(r) it is a solution in 𝒜(r), and so is the tail of h; ‖K_tt‖_r
< 1 makes it unique there. ∎

**Lemma 4.2** (the sum over the harmonics, *proved*; this is the step of smooth 2 added on 27 December, checked here).
Let V(τ, u) be a pair (Y, Z) of functions that is T-antiperiodic in τ, with V(τ, ·) ∈ E for each τ, and Lipschitz in τ
on the disc |u| ≤ r″ < r, uniformly in u, with constant C′ in θ = ωτ. Then V, as a function of (u, θ = ωτ), is in 𝒜(r′)²
for every r′ < r″.

*Proof.* The coefficient of u^j is V_j(θ) = (2πi)⁻¹∮_{|u|=r″}V u^{−j−1}du. Hence sup|V_j| ≤ C r″^{−j}, C =
sup_{|u|≤r″}|V|, and V_j is Lipschitz in θ with constant C′r″^{−j}. V_j is antiperiodic, so its Fourier coefficients are
in odd μ and Σμ²|V_{jμ}|² = (1/2π)∫|V_j′|²dθ ≤ C′²r″^{−2j}. By Cauchy–Schwarz Σ_μ|V_{jμ}| ≤ (Σ_{μ
odd}μ^{−2})^{1/2}C′r″^{−j} = (π/2)C′r″^{−j}, and Σ_jΣ_μ|V_{jμ}|r′^j ≤ (π/2)C′Σ_j(r′/r″)^j < ∞. ∎

*Application to v_z.* For |x| ≤ R″ = √(r″/e) < R, Cauchy's estimate gives |R_x| ≤ ‖R‖_E/(R − R″), and the zero-order
terms of smooth 1 are bounded on E (Theorem A step 2). So by w_z′ = 𝔏w_z − T⁻¹w_{S₀z}, sup_{|u|≤r″}|∂_τ v_z| ≤ C(‖w_z‖_E
+ ‖w_{S₀z}‖_E), uniformly on [0, T], by continuity of τ ↦ w_z(τ) ∈ E (and the same on the next period by
antiperiodicity). So v_z is Lipschitz in θ there, and Lemma 4.2 gives v_z ∈ 𝒜(r′)² for every r′ < r″. **The later
vectors of a chain are covered**: the term −T⁻¹w_{S₀z} is one more bounded term, and S₀z ∈ V. (Smooth 2 writes the
argument for an eigenvector and cites the chains of disc 1.3. For a later vector the bound of V_τ has this extra term,
and the last step is Lemma 4.1 in place of Theorem 2. Both are a line.) Now take e m² < r′ < r″ < r < ρ, with r the
radius of E, and induct on the nilpotency index of S₀ on z. If S₀z = 0, v_z satisfies L_ev_z = λ₀v_z in 𝒜(r′)² (the
equation holds coefficientwise because the coefficients of v_z are summable, and the Fourier coefficient of the
Lipschitz v_z is as above), hence Ξ(λ₀)h = 0 for its h-part, and Theorem 2 (or Lemma 4.1 with f = 0) gives h ∈ 𝒜(ρ);
then k = −P₂₂⁻¹P₂₁h ∈ 𝒜(ρ) by Proposition 1(a) and the uniqueness of the coefficientwise solution. In general (L_e −
λ₀)v_z = v_{S′z} ∈ 𝒫 (induction), so (λ₀ − L_e)v_z = −v_{S′z} =: r. By Proposition 1(b) Ξ(λ₀)h = (λ₀ + D₁)⁻¹(r₁ −
P₁₂P₂₂⁻¹r₂) =: f ∈ 𝒜(ρ), because (λ₀ + D₁)⁻¹ and (λ₀ + D₁)⁻¹P₁₂ = −A(c + GId_k) are bounded on 𝒜(ρ), as is P₂₂⁻¹. Lemma
4.1 gives h ∈ 𝒜(ρ), and k = P₂₂⁻¹(r₂ − P₂₁h) ∈ 𝒜(ρ) the same way. So v_z ∈ 𝒫. The step of smooth 2 is right as written
for an eigenvector.

## 5. The conclusion (step 5)

*Proof of the Theorem.* 1 is Proposition 2 for λ₀ with Re λ₀ > −0.1. 2: Proposition 3, for λ₀ in the strip. A mode with
a given μ₀ is one λ₀ of the strip (second.md Lemma 2: λ₀ and λ₀ + 2iω have isomorphic root spaces, by multiplication by
e^{2iθ}). If M_E had an eigenvalue with |μ₀| = e^{−0.1T}, Proposition 3(c) would give a nonzero 𝒢(λ₀) with Re λ₀ = −0.1,
so 1 − K(λ₀, e) would be singular on the line, against box.md 2, where it is invertible for every e of the box. (Lemma
4.1 and Theorem 2 hold at Re λ = −0.1: the constants of disc.md 1.1 are for Re λ ≥ σ = −0.1.) 3: M_E is compact, so the
spectrum outside 0 is eigenvalues of finite multiplicity, and rank P = Σ over the eigenvalues with |μ| > e^{−0.1T} of
their algebraic multiplicities = Σ over the zeros of 1 − K in the strip with Re λ > −0.1 of dim 𝒢 = Σ of the
Gohberg–Sigal multiplicities = 3 (box.md, *certified*). The zeros λ = 0 and λ = 1 are two of them: h = ∂_θY and h =
(2u∂_u + 1 + ω∂_θ)Y are nonzero elements of 𝒜₁(ρ) with h = K(λ, e)h at every e (box.md 1, checked by
`mode_box.py check`; second.md 2 has the same vectors at D = ∞). The third, λ₃ > 1.5, is real (box.md 2). The three are
distinct, each has multiplicity ≥ 1 and the sum is 3, so each is 1. By 2 the three eigenvalues 1, e^T and e^{λ₃T} of M_E
have algebraic multiplicity 1: the eigenvalue is simple, its eigenspace is one-dimensional, and there is no Jordan
block. ∎

**The space F.** Take r ∈ (eX², ρ], X = 1.6, so that R = √(r/e) > X and the restriction E → F is defined; eX² ≤
3.33×10⁻³ < ρ = 41/1024. Let F be the energy space of [A_all_modes_energy.md](A_all_modes_energy.md) 5 with k ≥ k1(D),
so that M_F is bounded and r_ess(M_F) < e^{−0.1T} (Theorem E there, *proved*, quoted here). With r_ess(M_E) = 0 the
region Ω of Lemma B of smooth contains |μ| ≥ e^{−0.1T}, so M_F has the same eigenvalues there as M_E, with the same
algebraic multiplicities, and j maps the root spaces onto each other. So rank P_F = 3 and each of the three is simple in
F too.

**Corollary** (the splitting, *proved* from the Theorem, Theorem E and Lemma B). For D ≥ 10026/13 and k ≥ k1(D) there is
a constant C(D, k) with ‖M_F^m(1 − P_F)‖ ≤ C e^{−0.1Tm} for every m ≥ 0, and P_F has rank 3 and commutes with M_F. C is
not computed, and nothing here is uniform in D. *Proof.* r_ess(M_F) < e^{−0.1T}, so the points of σ(M_F) with |μ| ≥
e^{−0.1T} are finitely many eigenvalues. By Lemma B and part 2 none is on the circle, and those outside are the three.
So the rest of the spectrum is a closed set inside the open disc
|μ| < e^{−0.1T}, and the spectral radius of M_F(1 − P_F) is below e^{−0.1T}. Gelfand's formula gives the bound. ∎ C is not
computed.

**A solution whose count is higher.** The same proof gives rank P = Σ of the counted multiplicities for every solution
that has a certified count at finite D with the inputs of section 6: the sum over the eigenvalues of M_E outside the
circle of their algebraic multiplicities equals the count. It does not give simplicity. Each of the modes λ = 0 and λ =
1 has dim 𝒢 ≥ 1 for any solution, and for the others the count says only that the multiplicities add up. A count of c
with k known modes leaves c − k to distribute among the others: a double zero may be one Jordan block or two
eigenvectors, and Proposition 2 says only that the order of a zero is the dimension of its root space. It does not
compute that dimension, and the count does not separate the cases.

## 6. What it rests on, and what it does not cover

*Rests on.* (1) The box count of box.md: three zeros with Re λ > −0.1 in the strip, 1 − K invertible on the line, each
of the three boxes of its table (*certified*). (2) Theorem 2 of disc.md and its certified numbers, q(s) < 1 and e‖c‖_s²
< s for s = r, ρ, every r ∈ (e m², ρ] and every D ≥ 200 (*certified* inputs, *proved* theorem). It also needs the fields in 𝒜(ρ₁) for a ρ₁ > ρ (Lemma H′ of [A_all_spacetime_review.md](A_all_spacetime_review.md) 3), and its proof holds for Re λ ≥ −0.1. The box count is a count
in 𝒜(s) for one s ∈ [r, ρ]; by Lemma 4.1 and Proposition 2 the root spaces, hence the multiplicities, are the same for
every such s. (3) Theorem A of smooth: U bounded on E, M_E compact, from the same numbers (*proved* there; sections 1
and 2 of smooth are reviewed in A_all_modes_energy_review.md). (4) The transport equation of smooth 1 as the linearized
flow (*checked symbolically*, and `transport` above). (5) The theory of Gohberg and Sigal: the definition of the
multiplicity by canonical systems and its use in box.md Lemma 1; the analytic Fredholm theorem; Riesz–Schauder. All
*quoted*, not re-proved, with no theorem numbers checked against the text (no access). (6) Theorem E of energy and Lemma
B of smooth, for the statement about F only.

*Does not cover.* (a) D = ∞: the corresponding statement is Lemma I of A_all_modes_cut.md 13. (b) Non-spherical modes.
(c) Completeness: that every perturbation is a sum of the modes. Only the root spaces are identified. (d) The identity
of section 1 is checked to rounding on one truncation (box j ≤ 23, |μ| ≤ 17). There it is algebra, so the check tests
the written formulas and not a truncation error, and the planted cases test the counting of orders and nullities. No
bound is claimed. (e) Modes with Re λ < −0.1: Lemma 4.1 and Theorem 2 are used only for Re λ ≥ −0.1, and nothing is said
of the root spaces further left. (f) I did not re-derive Theorem A's step (3) (the Volterra equation along the rays)
beyond reading it; Proposition 3 uses only that U is bounded, unique and classical in the open disc.

## 7. The check and its controls

From `solver/inner_conv`, states from `conv.py` as in smooth 6 (`conv.py go inf17.npz 17:46:0.05:D --out=st`, D = 1000
and 2002):

    mode_multiplicity.py st_17_46_1000.npz        # about 1 minute; exit 0

It builds L_e from the fields of `mode_pilot.Modes` (dense, odd harmonics for h and k, even for d) and checks, each able
to fail:

| check | D = 1000 | D = 2002 |
|---|---|---|
| Schur K of L_e against `mode_pilot.K`, two λ | 4.4×10⁻¹⁶, 4.7×10⁻¹⁶ | 7.0×10⁻¹⁶, 5.0×10⁻¹⁶ |
| (λ − L_e)(h, k) against the derivative of the nonlinear residual | 2.5×10⁻¹⁵ | 8.4×10⁻¹⁶ |
| winding of det(1 − K) on circles of radius 0.25 round 0, 1 and the third zero, pilot's K and the Schur K | 1, 1, 1 at 0, 1, 2.003022 | 1, 1, 1 at 0, 1, 2.001522 |
| eigenvalues of L_e inside the circles; with Re > −0.1 in the strip | 1, 1, 1; −0.0003, 0.9996, 2.0030 | 1, 1, 1; −0.0002, 0.9997, 2.0015 |
| planted double root, one Jordan block: winding, eigenvalues inside, nullity of 1 − K and of λ − L | 2, 2, 1, 1 | same |
| planted double root, two independent vectors | 2, 2, 2, 2 | same |

The eigenvalues are those of the truncated L_e, so the exact modes 0 and 1 are off by the truncation (4×10⁻⁴ at most).
The winding and the count are of the same pencil by Proposition 1, and the check is that two different routes to them
(pilot's K on its box, the eigenvalues of the dense L_e) give the same integer. *Controls* (each exits 1; D = 1000):
`--mutate=afac` (the weight 1 + e(2j + 1) left out of L_e; the identity fails at 2.4×10⁻² and the linearization at
8.7×10⁻⁵), `z1` (Z₁ left out; 4.0×10⁻⁴ and 2.2×10⁻⁵), `factor` (a j-dependent term in the factor λ + D₁; 1.8 and 1.2),
`planted` (a Jordan block of size 3 where 2 is expected), `nokern` (the nullity test off by one). *What the two sides
share*: the fields c, E, W, G, Y₁, Z₁, R₁ from the state, and the recurrences for E and c. They share no code for the
elimination, the order of a zero, or the root space. Float64 only, and no bound is claimed.
