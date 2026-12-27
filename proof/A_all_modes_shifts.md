# A_all_modes_shifts: the blow-up time and the phase of the echo in the data (#361, S2)

Written by Claude (Anthropic) under Nathan Moinvaziri's direction, 2026-12-27. Reviewed once
([A_all_modes_shifts_review.md](A_all_modes_shifts_review.md)): the formulas stand, eight repairs are made here, and two
gaps stay open (sections 4 and 5). Status words as in [AGENTS.md](../AGENTS.md). Code
`solver/inner_conv/shift_action.py`. Notation of [A_all_modes_box.md](A_all_modes_box.md) 1,
[A_all_modes_energy.md](A_all_modes_energy.md) 1 and 5 and [A_all_modes_multiplicity.md](A_all_modes_multiplicity.md): n
= D − 2, e = 1/n, e₁ = e/(1 − e), u = e x², τ = −ln(−t), T = π/ω, Π = Y, Ψ = e x Z; the Euler operator is written u∂_u,
never T. Step S2 of [notes/THRESHOLD_THEOREM.md](../notes/THRESHOLD_THEOREM.md) 2. No claim that anything here is new:
the group is the time translation and the scaling of the equations, and the loss of a derivative under a change of the
blow-up time is the one the note names.

## Verdict

The two shifts act on solutions by an exact formula (section 1, *proved*) whose derivatives at solution 1 are the modes
λ = 0 and λ = 1 with the constants ω and −1. On data at a time slice, the blow-up time acts as a dilation of x, which is
continuous on F_k, C¹ from F_(k+1) to F_k, and not differentiable on F_k (section 3, *proved*). Solution 1 is analytic,
so its orbit under the two shifts is analytic into every F_k. The 2 × 2 matrix of the components on the two modes is
invertible on F_k(X) (section 4, *proved*, from S1, the step of
[notes/THRESHOLD_THEOREM.md](../notes/THRESHOLD_THEOREM.md) 2 proved in the multiplicity note). A proof by degree or by
Brouwer's theorem needs only the continuity, and what is lost in the derivative stops a Lipschitz or unique manifold in
F_k (section 5). Nothing here touches the nonlinear flow (L6 of the note), so every statement about a solution near
solution 1 is about the data map, not about the solution map.

| statement | where | status |
|---|---|---|
| S_{b,s} maps solutions to solutions: Y, Z, E, c of weights 1, 2, 2, 0 | 1 | *proved*; residual 3.5×10⁻⁸ at D = 2002 against 3.2×10⁻⁸ for the state (*numerical evidence*) |
| ∂_s = ω × (mode λ = 0), ∂_b = −1 × (mode λ = 1), at the slice | 1 | *proved*; linearized residual 3.1×10⁻⁸ and 2.4×10⁻⁸ |
| a data point in the frame of blow-up b is Λ_p of a frame-0 point, p = 1/(1 + b e^(τ₀)); the domain is [0, X/p] | 2 | *proved* |
| (b, s, w) ↦ data is continuous on F_k, C¹ from F_(k+1) to F_k, analytic at w = 0 into every F_k | 3 | *proved*, with Theorem E |
| not differentiable on F_k | 3 | *proved* (the generator's domain) |
| ‖P_iΛ_py‖² on [0, X′] = p^(2i+1−n)‖P_iy‖² on [0, pX′], so ‖Λ_p‖ ≤ max_i p^(i − (n−1)/2) | 3 | *proved*; the identity checked in exact arithmetic |
| the 2 × 2 matrix is diag(ω, −1) in the basis of the two eigenvectors, on F_k(X) | 4 | *proved*, from S1; on F_k(X₀), where 𝒟 lands, *open* |
| a Brouwer-type argument for (b, s): needs only the continuity | 5 | *plan* |
| a Lipschitz manifold or uniqueness in F_k | 5 | not available: the dilation loses a derivative |

## 1. The action of the two shifts (item 1)

**The autonomous form.** Put t = −e^(−τ), R = u e^(−2τ) (R is the squared radius in the units where u = R/t²), Ŷ = e^τ
Y, Ẑ = e^(2τ) Z, Ê = e^(2τ) E. Since ∂_t = e^τ ∂_τ at fixed R and ∂_τ|_R = ∂_τ + 2u∂_u, the equations of A_all.md 1
become

    ∂_t Ŷ = (1 + e(2R∂_R + 1))(cẐ),   ∂_t Ẑ = 2∂_R(cŶ),   (1 + e₁(2R∂_R + 2))Ê = P̂ + e₁RÊ(P̂ − Ê),
    P̂ = ½(Ŷ² + eRẐ²),   c = exp(½∫₀^R Ê dR′),

with no explicit t. At e = 0 this is the system of A_all_modes_second.md 2. The gauge c(R = 0) = 1 makes t the proper
time of the center. The equations are invariant under the time translation Ŷ(t, R) ↦ Ŷ(t − a, R) and under the scaling Ŷ
↦ κ⁻¹Ŷ(t/κ, R/κ²), Ẑ ↦ κ⁻²Ẑ(t/κ, R/κ²), c ↦ c(t/κ, R/κ²) (R∂_R is scale free, and ∫Ê dR is invariant).

**The formula.** Let κ = e^s and apply the scaling after the translation. Write the result in the variables (τ, u) of
the blow-up at t = 0. With b = aκ, the new solution blows up at t = b, and with p = 1/(1 + b e^τ),

```math
(S_{b,s}f)(u,\tau)=p^{\,w}\,f\big(p^{2}u,\ \tau+s+\ln p\big),\qquad w=1,2,2,0\ \text{ for }Y,Z,E,c,
```

and c, G = cZ, W = cY, P inherit weights 0, 2, 1, 2. *Proof that S maps solutions to solutions.* Put u′ = p²u, τ′ = τ +
s + ln p, and write F for the old field at (u′, τ′). Since p′ = −b e^τ p² and 1 + p′/p = p, one has 2u f_u + w f + f_τ =
p^(w+1)(2u′F_u′ + wF + F_τ′). So the operator 2u∂_u + w + ∂_τ is covariant with the factor p^(w+1), and (2u∂_u + 1) and
∂_u only change the factor by p^0 and p². Equation 1, (2u∂_u + 1 + ∂_τ)Y = (1 + e(2u∂_u + 1))G, becomes p² times itself
at (u′, τ′); equation 2, (2u∂_u + 2 + ∂_τ)Z = 2∂_uW, becomes p³ times itself; the E equation, p² times itself (P^new =
p²P, and u E^new(P^new − E^new) = p²u′E(P − E)); and c_u = ½Ec becomes p² times itself. ∎ (*Proved*.) The group is (b,
s) ↦ S_{b,s} with b the blow-up time and s the echo phase: the scaling by κ = e^s is the translation τ → τ + s of the
profile (in θ = ωτ the phase shift ωs). S_{b,s} = F_b ∘ T_s with (T_sf)(τ) = f(τ + s) and F_b the change of frame of
section 2.

**The derivatives at (b, s) = (0, 0).** From p = 1 − b e^τ + …, ln p = −b e^τ + …:

    ∂_s S f = f_τ = ω ∂_θ f,        ∂_b S f = −e^τ (2u f_u + w f + f_τ) = −e^τ (2u∂_u + w + ω∂_θ) f.

For the pair (Y, Z): ∂_s = (ω∂_θY, ω∂_θZ), and ∂_b = −e^τ((2u∂_u + 1 + ω∂_θ)Y, (2u∂_u + 2 + ω∂_θ)Z). The equations 1
and 2 turn the second into −e^τ(h₁, k₁) with **h₁ = (1 + e(2u∂_u + 1))G** (coefficient a_jG_j, a_j = 1 + e(2j + 1)) and
**k₁ = 2∂_uW**: at e = 0 this is (G, (2j + 2 + iμω)Z) of A_all_modes_second.md 2. The two are the modes of
A_all_modes_box.md 1:

| generator | perturbation of (Y, Z) | mode | exact constant |
|---|---|---|---|
| s (echo phase) | e^(0·τ)(ω∂_θY, ω∂_θZ) | λ = 0, v₀ = (∂_θY, ∂_θZ) | ω |
| b (blow-up time) | −e^τ((2u∂_u + 1 + ω∂_θ)Y, (2u∂_u + 2 + ω∂_θ)Z) | λ = 1, v₁ = ((2u∂_u + 1 + ω∂_θ)Y, (2u∂_u + 2 + ω∂_θ)Z) | −1 |

with δ_v(τ) = e^(λτ)v(·, ωτ) as in the multiplicity note, so that ∂_sS = ω δ_{v₀} and ∂_bS = −δ_{v₁}. The perturbed E
and c are the derivatives of the same formulas (weights 2 and 0): ∂_s: (ω∂_θE, ω∂_θc), ∂_b: −e^τ((2u∂_u + 2 + ω∂_θ)E,
(2u∂_u + ω∂_θ)c).

*Check* (`shift_action.py`, states of `conv.py` at D = 1000 and 2002, 17 harmonics, 46 powers, ρ = 0.05; *numerical
evidence*). The table has D = 2002. At D = 1000 every row is in the same decade (residuals 3.5×10⁻⁸, 3.2×10⁻⁸, 3.7×10⁻⁸,
3.0×10⁻⁸; ratios 3.95, 3.96, 3.96, 3.95; max c on [0, 1.6] 1.017).

| check | value | bound |
|---|---|---|
| residual of the four equations, unshifted state, 40 random points | 3.2×10⁻⁸ (eq 2; the state's error) | 10⁻⁶ |
| the same for S_{0.07,0.4}(Y, Z, E, c), derivatives by a 5-point stencil of the shifted function | 3.5×10⁻⁸ | 10⁻⁵ |
| error of the first-order formula at ε and ε/2, ε = 4×10⁻³: ratio for Y, Z, E, c | 3.95, 3.96, 3.96, 3.95 | 4 ± 0.2 |
| the same, error over the first-order term at ε = 2×10⁻³, worst of Y, Z, E, c | 0.025 | 0.1 |
| the equations linearized about the state (own linearization), mode λ = 0 | 3.1×10⁻⁸ | 10⁻⁵ |
| the same, mode λ = 1 | 2.4×10⁻⁸ | 10⁻⁵ |

The shifted points have p between 0.78 and 0.96 and τ′ − τ between 0.15 and 0.36. *Controls*, each exits 1 (D = 2002):
`--mutate=weight` (Z of weight 1: the equations fail, 1 check), `lnp` (τ + s − ln p, the sign of the time shift: the
residual is 18, 1 check), `bsign` (the b term of the first-order formula with the wrong sign: 8 checks), `one` (without
the weight term w f: 7), `nophase` (without f_τ in the b term: 9). The residual of the shifted fields is a test of the
time argument only because the derivatives are taken of the shifted function and not by the chain rule: with the chain
rule, any argument passes, since the old fields solve the equations at every point. The first version of the check did
that, and `lnp` passed.

## 2. The data at a time slice, and where the domain goes (item 1)

**Frames.** A solution of the (t, R) system that blows up at t = b has its own variables τ_b = −ln(b − t),
u_b = R e^(2τ_b). Its fields in the frame of blow-up 0 are, with p = 1/(1 + b e^τ) and e^(−τ_b) = e^(−τ)/p:

```math
Y_0(u,\tau)=p\,Y_b(p^2u,\ \tau+\ln p),\qquad Z_0=p^2Z_b(p^2u,\ \tau+\ln p),\qquad (\Pi,\Psi)_0(x)=p\,(\Pi,\Psi)_b(px).
```

This is F_b of section 1. At the slice τ₀ (t₀ = −e^(−τ₀)), put **Λ_p (Π, Ψ)(x) = p (Π, Ψ)(px)** and q = 1 + b e^(τ₀) =
1/p. The data in the frame of blow-up b, taken at its own time τ₀ + ln p, are mapped to the data in the frame of blow-up
0 at τ₀ by Λ_p. The family of data near the orbit of solution 1 is

```math
\mathcal D(b,s,w)=\Lambda_p\big[\,y_1(\tau_0+s+\ln p)+w\,\big],\qquad y_1(\tau)=(Y_1,Z_1)(\cdot,\tau),\quad w\in F_k,
```

that is: the profile at the shifted phase (here Y₁, Z₁ are the fields of solution 1, not the Y₁ of A_all_modes_box.md 1)
plus a perturbation w, both in the frame of the blow-up time b. For w = 0 it is S_{b,s}y₁ at τ₀: the shifted orbit. For
w ≠ 0 it is S_{b,s} applied to a perturbed solution whose perturbation at the shifted time τ₀ + s + ln p is w. That time
is not τ₀, so S_{b,s} of the *data at τ₀* would need the flow between the two times, backward when s + ln p < 0, which
does not exist on F_k. **For data at a fixed slice the family 𝒟 is the one to use**: the unknown is w at the shifted
time, and the flow enters only through the shifted profile y₁.

**The domain.** (Λ_py)(x) needs y on [0, px]. Data in F_k(X) (on [0, X]) give Λ_py on [0, X/p] = [0, qX]. In physical
terms the frame of blow-up b has the data on the ball r ≤ X(b − t₀) = qX|t₀|. So:

| sign | q | p | output domain | the data of frame b determine frame 0 on |
|---|---|---|---|---|
| b > 0 (later blow-up) | > 1 | < 1 | [0, qX] ⊃ [0, X] | all of [0, X] |
| b < 0 (earlier blow-up) | < 1 | > 1 | [0, qX] ⊊ [0, X] | only [0, qX] |

For b < 0 the data of frame 0 on (qX, X] are not determined by the data of frame b. So F_k lives on a family of
intervals. **Choice**: take parameters |b|e^(τ₀) ≤ β₀ and the output space F_k(X₀) with X₀ = (1 − β₀)X, the input
F_k(X). Then 𝒟: ℝ² × F_k(X) → F_k(X₀). At X = 1.6, β₀ = 0.03 gives X₀ = 1.552. The conditions for the flow on F_k(X₀)
are those of Theorem E at X₀ in place of X: the flux at X₀ has the good sign iff X₀ ≥ sup c on [0, X₀], and the
certified m = 1.5376 < 1.552. The check gives, at D = 2002, max c on [0, 1.55] = 1.00792 and on [0, 1.6] = 1.00843 (D =
1000: 1.01572, 1.01674), and min over θ of X′ − c(X′) = 0.54 and 0.59. The sup of c_x and the other inputs of Theorem E
are sups over [0, X′], which do not grow when X′ decreases, so I expect Theorem E at X₀ with the same k1(D), but
**Theorem E is not re-proved for X₀ here** (the energy note fixes X = 1.6). The solution-level S_{b,s} at fixed output
time has the same domain condition in terms of the old solution on [0, pX] at the time τ₀ + s + ln p, which for p > 1
lies beyond X. The domain of determinacy of [0, X] at τ₀ grows only at the speed x − c (≥ 0.54 at X, the check), and pX
moves at the speed X per unit of ln p, so at s = 0 it misses pX by c(p − 1) > 0 to first order. For p < 1 with s + ln p
< 0 the flow is backward and is not defined. So S_{b,s} acting on *data at τ₀* is defined on no neighborhood of (b, s) =
(0, 0): it needs s ≥ s_min(b) with s_min(b) > 0 for b < 0. This is the reason for 𝒟 and X₀.

## 3. Regularity (item 2)

**Λ_p on F_k.** Since d and d* are homogeneous of degree 1 under x ↦ px (energy 4), P_i(Λ_py)(x) = p^(1+i)(P_iy)(px).
With the measure xⁿdx, for any X′ with pX′ ≤ X,

```math
\|P_i\Lambda_p y\|^2_{L^2(x^n dx,[0,X'])}=p^{\,2i+1-n}\,\|P_i y\|^2_{L^2(x^n dx,[0,pX'])}.
```

*Checked* in exact arithmetic for n = 7, i ≤ 3 (relative error 1.1×10⁻¹⁵; `--mutate=dil`, the exponent 2i − n, exits 1).
So

    ‖Λ_p‖_{F_k(X) → F_k(X/p)} ≤ max_{i ≤ k} p^(i − (n−1)/2) = p^(−(n−1)/2) for p < 1, p^(k − (n−1)/2) for p > 1,

with k > (n − 1)/2 (energy 4), so the exponent in the second case is positive. The constants are exponential in n|ln p|,
so the neighborhood in b is of size 1/n times a constant in every statement that uses the norm of Λ_p, not 1.

(a) **Continuity** (*proved*). For y a polynomial in x² (dense in F_k for n ≥ 3, energy 7 (O1)), p ↦ Λ_py is continuous
into F_k(X′) by dominated convergence. With the bound above on a compact set of p, (p, y) ↦ Λ_py is jointly continuous
on F_k, and so is 𝒟 on ℝ² × F_k(X) → F_k(X₀) (y₁(τ) is continuous in τ into F_k, in fact analytic: (c)).

(b) **C¹ from F_(k+1) to F_k** (*proved*). x∂_xΛ_py = Λ_p(x∂_xy), so ∂_pΛ_py = p⁻¹Λ_p[(1 + x∂_x)y], which is continuous
in p into F_k when (1 + x∂_x)y ∈ F_k. This holds for y ∈ F_(k+1): P_i(x∂_xy) = x∂_xP_iy + iP_iy (energy 2), and for g =
P_iy of type S, x g′ = x(dg); for type V, x g′ = −x(d*g) − n g. So ‖x∂_xy‖_(k) ≤ (X + n + k)‖y‖_(k+1). Λ_p is also
continuous in p in the operator norm from F_(k+1) to F_k: Λ_p − Λ_p′ = ∫_{p′}^p r⁻¹Λ_r(1 + x∂_x)dr. The map (b, s, w) ↦
𝒟 is then C¹ from ℝ² × F_(k+1) to F_k(X₀), with the derivative

    ∂_b𝒟 = −e^(τ₀) p Λ_p[(1 + x∂_x)(y₁(τ_*) + w) + ∂_τy₁(τ_*)],   ∂_s𝒟 = Λ_p[∂_τy₁(τ_*)],   ∂_w𝒟 = Λ_p,   τ_* = τ₀ + s + ln p.

(c) **At solution 1** (*proved*, with the analyticity of the fields). For w = 0 the map (b, s) ↦ 𝒟(b, s, 0) is analytic
into E(r), r < ρ (the fields are analytic in u for |u| < ρ and in τ in a strip, by the weights of Lemma H′ of
A_all_spacetime_review.md 3; (b, s, u) ↦ pY₁(p²u, τ₀ + s + ln p) is bounded and analytic for complex small (b, s) and
|u| ≤ r with p²r < ρ, so it is analytic into the Banach space E(r)). E(r) → F_k(X₀) is bounded for R = √(r/e) > X, so r must be
at least eX² (finding 3 of the review of the multiplicity note). So the orbit is **analytic, hence C¹ into every F_k**,
with no loss. The two derivatives at (0, 0) are those of section 1 at τ₀.

(d) **Why not better** (*proved*). For p ≤ 1 the maps y ↦ Λ_py restricted to [0, X] form a C₀ semigroup on F_k(X) (p =
e^(−σ), σ ≥ 0), and its orbit is differentiable at p = 1 exactly on the domain of the generator, {y: x∂_xy ∈ F_k}. That
is not all of F_k: take y ∈ F_k with P_ky discontinuous at some x₀ ∈ (0, X) (the k-th derivative of the data has a jump
there, and P_(k+1)y is a delta), e.g. Π = (x − x₀)₊^k φ, Ψ = 0, with φ smooth, φ = 1 near x₀ and 0 on [0, x₀/2]: P_iΠ is
bounded for i ≤ k and P_kΠ jumps by k! at x₀; then x∂_xP_ky ∉ L². So **a change of the blow-up time costs one
derivative**: the map is C¹ only on F_(k+1) → F_k. (The solution-level part s of S_{b,s} costs one derivative too,
through the generator of the flow: the linearized flow U(σ, τ₀) is bounded on every F_k, k ≥ k1, by Theorem E, and
∂_σU(σ, τ₀)y = 𝔏U(σ, τ₀)y is in F_k for y ∈ F_(k+1) since 𝔏 is first order and its nonlocal terms are bounded on F_k for
k ≥ k₁ (energy 4, Lemma P). This is the linearized flow; the nonlinear flow is L6 and is not claimed.)

## 4. The 2 × 2 matrix (item 3)

Let M = M_F be the one-echo map of the linearized flow on F_k based at τ₀: M = −U(τ₀ + T, τ₀), k ≥ k1(D). Let m₀ =
δ_{v₀}(τ₀) and m₁ = δ_{v₁}(τ₀) ∈ E ⊂ F_k be the data of the two modes at the slice. Then ∂_s𝒟(0) = ω m₀ and ∂_b𝒟(0) =
−m₁ (section 1).

**Claim.** m₀ and m₁ are eigenvectors of M for 1 and e^T, nonzero; the Riesz projection P of M on |μ| > e^(−0.1T) has
rank 3, Ran P = ℝm₀ ⊕ ℝm₁ ⊕ ℝm₃ with m₃ the third eigenvector (λ₃ > 1.5 real), and with the coordinate functionals ℓ_i ∈
F_k^* (ℓ_i(m_j) = δ_ij, ℓ_i = (the i-th coordinate)∘P) the matrix of the components on the two modes,

```math
\mathfrak M=\begin{pmatrix}\ell_0(\partial_s\mathcal D)&\ell_0(\partial_b\mathcal D)\\ \ell_1(\partial_s\mathcal D)&\ell_1(\partial_b\mathcal D)\end{pmatrix}=\begin{pmatrix}\omega&0\\0&-1\end{pmatrix},\qquad\det\mathfrak M=-\omega\neq 0 .
```

*Proof* (*proved* from the multiplicity note). (i) δ_{v_j}(τ + T) = −e^{λ_jT}δ_{v_j}(τ) (odd harmonics), so M m_j =
−U(τ₀ + T, τ₀)δ_{v_j}(τ₀) = e^{λ_jT}m_j. The root space of λ = 0 and of λ = 1 is one-dimensional (the Theorem, parts 1
and 3), so m_j spans the eigenspace and there is no generalized vector. The nonzero spectrum and the Jordan structure of
M_{τ₀} do not depend on τ₀: M_{τ₀+σ}U(τ₀ + σ, τ₀) = U(τ₀ + σ, τ₀)M_{τ₀}, and the same with the factors in the other
order for T − σ (AB and BA). (ii) m_j ≠ 0: the mode vectors are nonzero elements of 𝒜₁(ρ) (the note, section 5) and Θ is
injective (Prop 3 (b)): if m_j vanished at the slice, δ_{v_j} would vanish for all τ ≥ τ₀ by uniqueness and v_j = 0 by
periodicity. (iii) The eigenvalues 1, e^T, e^(λ₃T) are distinct and each simple (S1), so m₀, m₁, m₃ are independent, and
rank P = 3 means they span Ran P. Then ℓ_i are defined, ℓ_0(m₀) = 1 and the others vanish. ∎

**Open (finding 2 of the review).** M, P and ℓ_i belong to F_k(X), and 𝒟 lands in F_k(X₀), which does not determine an
element of F_k(X). So the matrix is that of functionals on a space 𝒟 does not reach. Theorem E at X₀ would close this:
its proof uses X through the flux sign and through sups that fall with X, and the three modes are analytic, so they are
the same. That is not proved here.

**Where simplicity is used.** The matrix is invertible whenever m₀ and m₁ are nonzero eigenvectors for distinct
eigenvalues. What S1 adds is the meaning of "the components on the two modes along P". The count 3 of box.md is a count
of zeros of a function: without S1 a zero of order 2 could be a Jordan block of M, or two eigenvectors, and the rank of
P could differ from three. With S1, Ran P is exactly ℝm₀ ⊕ ℝm₁ ⊕ ℝm₃, so the data's component on Ran P splits into the
two shift components and one growing component, with nothing else (no generalized vector of 1 or e^T, which would grow
like a polynomial in m). In the linear problem the data whose growing part is only a shift have co-dimension rank P − 2
= 1.

## 5. What a proof in the style of Glogić, Hilditch and Wallauch needs (item 4)

What the note says of their Lemma 4.3 and of MRRS Lemma 3.6 ([notes/THRESHOLD_THEOREM.md](../notes/THRESHOLD_THEOREM.md)
section 2, verdict 2 and S2): they "correct the data along the growing modes, for a flow in continuous time"; "the
proofs show that corrected data exist (a continuous map of a ball to itself, Brouwer's theorem)", and "neither shows
that they are unique or form a Lipschitz manifold"; GHW Lemma 4.3 "writes the data as a function of T and c whose
derivatives are the two symmetry modes". I did not read the papers. From 1 to 3 such a proof gets:

| ingredient | from | status |
|---|---|---|
| data written as 𝒟(b, s, w), continuous on ℝ² × F_k(X) → F_k(X₀), \|b\|e^(τ₀) ≤ β₀ | 3 (a) | *proved* |
| the derivatives at the base are the modes λ = 0 and λ = 1, constants ω and −1 | 1 | *proved* |
| the matrix of the two components is invertible, and Ran P has the growing direction as its only other part | 4 | *proved* |
| ‖M^m(1 − P)‖ ≤ C e^(−0.1Tm) (stable part) | Corollary of the multiplicity note | *proved*, C not computed |
| the nonlinear map on F_k (L6) | not here; [notes/L6_REMAINDER.md](../notes/L6_REMAINDER.md): C¹ with no loss is not supported | *plan* |

**For existence by degree** (the continuous-map step; *plan*, not carried out here). Put G_w(b, s) = (ℓ₀, ℓ₁)(𝒟(b, s,
w)). G₀ is C¹ at 0 with the derivative 𝔐, so for a small disc of radius δ its degree is ±1 (the sign of det 𝔐 = −ω in
the order (s, b)); only that it is not 0 is used, and |G₀(b, s) − a| ≥ c₀δ on the boundary for a target a with |a| <
c₀δ. Λ_p is Lipschitz with a constant L (section 3), so |G_w − G₀| ≤ ‖ℓ‖Lε_w uniformly on the disc for ‖w‖_(k) ≤ ε_w. If
‖ℓ‖Lε_w < c₀δ − |a|, the degree persists, and for every such w there are (b, s) with (ℓ₀, ℓ₁)(𝒟(b, s, w)) = a. This is a
statement about the family of data. For a given datum d the unknowns are (b, s) in w(b, s) = Λ_{1/p}d − y₁(τ₀ + s + ln
p), with the functionals of M at that shifted time on F_k(pX₀); that problem is not carried out (finding 3 of the
review). The step above uses the continuity of 𝒟 in F_k and the base Jacobian, and no derivative of 𝒟 at w ≠ 0. L
carries the factor e^(O(nβ₀)) of section 3, so ε_w is small in n β₀, which is the size of the neighborhood and not a
question of existence.

**For uniqueness or a Lipschitz manifold** one needs in addition:
1. A **C¹ (or Lipschitz) dependence of the data on (b, s), uniform for w in a ball of F_k**. It fails: ∂_b𝒟 contains
   Λ_p(x∂_xw), of size ‖w‖_(k+1), not ‖w‖_(k) (section 3 (b), (d)). So the implicit function theorem for (b, s) as
   functions of w is available only from F_(k+1) to F_k, and the manifold obtained is C¹ over F_(k+1) in the F_k
   topology, not a Lipschitz graph over F_k. Routes that avoid the loss, none carried out here: do the construction in
   the frame of blow-up b as dynamical parameters (the dilation then does not act on w); or run the argument in F_(k+1)
   and F_k together, which needs F_(k+2) → F_(k+1) at the next level (the loss repeats); or accept a manifold that is
   only continuous over F_k.
2. The **nonlinear map** C¹ on F_k with no loss, which the first test of L6 does not support
   ([notes/L6_REMAINDER.md](../notes/L6_REMAINDER.md)): the stable manifold theorem for a map (Hadamard–Perron) is
   applied to the echo map, with the splitting of section 4 and the rate of the Corollary. The linear part is in hand.
3. The nonautonomy of the linearization (the profile depends on τ): the echo map M_F is what S1 and the Corollary
   give, so the stable manifold is that of the echo map, or of the extended system with θ as a state (a periodic orbit).
4. The restriction of data to [0, X₀], with Theorem E checked at X₀ (section 2).

## 6. Commands and controls
From `solver/inner_conv` (`conv.py zero first 46 0.05 3,7,13,17 --out=inf17.npz`, then
`conv.py go inf17.npz 17:46:0.05:D --out=st` for D = 1000, 2002; each a few seconds to 20 s):

    shift_action.py st_17_46_2002.npz        # about 5 s; exit 0

Exit 1, each (D = 2002): `--mutate=weight`, `lnp`, `bsign`, `one`, `nophase`, `dil`. Float64 only; no np.longdouble. The
numbers of section 1 are the state's own error level, not bounds. The states were made by the commands above in a
scratch folder.
