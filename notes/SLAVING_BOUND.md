# SLAVING_BOUND: a D-uniform bound for form S's slaving solve (#1128, question 1)

In form S the metric function B = 1/a² is slaved at each x to p, m and c by a periodic linear solve in θ. This note
proves a bound on that solve's inverse that depends on D only through n − 1 and on q only through its extremes, in the
L², sup and weighted-Fourier norms, for B and for its first and second derivatives in p, m and c. It checks the bounds
against the stored form-S states at D 250 to 32000. It does not bound the rest of form S's linearization (section 6).

Status words are AGENTS.md's. **Every proof here is *proved* by hand;** [SLAVING_REVIEW.md](SLAVING_REVIEW.md)
is a second reading of them with its own code. The symbolic identities are
*checked symbolically* by `solver/lit_gaps_dss/slaving_bound.py`. No claim here is new: the L² estimate is the energy
estimate for a first-order ODE and the sup estimate is its maximum principle. What
[LIT_GAPS_DSS.md](LIT_GAPS_DSS.md) already holds is in section 0.

## Verdicts

| Question | Answer | Status |
|---|---|---|
| L² norm of L⁻¹ | 1/rms(μ) ≤ ‖L⁻¹‖₂ ≤ 1/(n − 1 + q_min), μ = n − 1 + q. Two-sided, and exact for the collocation matrix | proved; holds in all 54 solves |
| Sup norm of L⁻¹ | continuous operator: ‖L⁻¹‖_∞ = max B/(n − 1) ≤ 1/(n − 1 + q_min), and L⁻¹ is order-reversing | proved; checked on the continuous solve of each state's q |
| The collocation matrix's own ∞-norm | **not bounded by that**: 1.72/(n − 1) at D 250 and 1.02/(n − 1) at D 20000 | numerical evidence |
| Analytic norms | on the strip \|Im θ\| ≤ σ in sup norm: 1/(n − 1 + min Re q); in the weighted ℓ¹ norm: 1/(n − 1 + q̄ − ‖q − q̄‖_σ) | proved; exact on the grid for the ℓ¹ norm |
| What q must satisfy | one inequality, q_min > −(n − 1); the ℓ¹ bound also needs ‖q − q̄‖_σ < n − 1 + q̄. On the states q_min ≥ −4.8×10⁻⁶ against n − 1 ≥ 247, and q = O(1/n) | proved (lemma); numerical evidence (the nodes) |
| Inside the light cone, from the regularity at the centre | q ≥ −½(c² − x²)₊(p + m)²/x² everywhere, and q ≥ −2x²(ω∂_θp₁)²/(n² − 1) + O(x³) near the centre | checked symbolically |
| The horizon | q = 2m_h² ≥ 0, so the bound is 1/(n − 1) with no hypothesis, and B_h ≤ 1 | proved |
| First and second derivatives of B | ‖∂B‖ ≤ (n − 1)W₁/m₀², ‖∂²B‖ ≤ (n − 1)/m₀² [W₂ + 2W₁²/m₀] (section 3) | proved; formulas checked symbolically; bounds hold at every node |
| Sign and size of B | B > 0 if and only if n − 1 + q̄ > 0. B − 1 = O(n⁻²) on the states | proved; numerical evidence |
| Certificate | gives the slaving block of the Jacobian and of its second derivative, explicitly (∂B/∂p is O(n^{−3/2})). **Does not** give the p, m, c blocks (section 6) | |

## 0. What LIT_GAPS_DSS.md already holds

[LIT_GAPS_DSS.md](LIT_GAPS_DSS.md) §2 derives (S) in these variables, checks it on stored form-A states
(`mc_states.py`) and measures (n − 1)‖L⁻¹‖₂ = 0.9987 to 1.0000 at D 68 to 264 from the singular values. Lead 5 of that
note gives, in a two-line argument, ‖L⁻¹‖ ≤ 1/(n − 1 − ‖q‖) in a weighted ℓ¹ norm. This note adds:

- the L² and sup bounds with the exact constant 1/(n − 1 + q_min), which needs no bound on ‖q‖ above, only q's sign
  at its lowest;
- the two-sided L² statement, so that the measured 0.9987 to 1.0000 is explained and not only observed;
- the order-reversing property, which gives B's two-sided bounds, and the condition for B > 0;
- the analytic strip, the mean-shifted ℓ¹ bound (an improvement of lead 5's), and the grid version of both;
- the first and second derivatives, the horizon, the centre and the c equation;
- a measurement on the form-S states of D 250 to 32000, which are not the states of `mc_states.py`.

## 1. The equation

The metric is ds² = −α²dt² + a²dr² + r²dΩ_n² with n = D − 2, and the scalar is normalized so that
G_ab = 2n(∂_aφ ∂_bφ − ½g_ab(∂φ)²). With Φ = φ_r, Π = aφ_t/α, c = α/a, p = r(Φ + Π), m = r(Φ − Π), s = −t, r = xs
and τ = −ln s, so that ∂_t = (∂_τ + x∂_x)/s and r∂_r = x∂_x, the momentum constraint (G_tr = n a_t/(ra),
T_tr = φ_tφ_r) and the Hamiltonian constraint (G^t_t) read

```
(a_τ + x a_x)/a = 2 r s c Π Φ = c (p² − m²)/(2x)         x a_x/a = ½[p² + m² + (n − 1)(1 − a²)]
```

The two Einstein-tensor components are those of `solver/matter/struct_common.py`, which `struct_eqs.py` checks against
the brute-force tensor; `slaving_bound.py --einstein=1` repeats that check for n = 2 and 3. Subtracting, a_τ/a =
c(p² − m²)/(2x) − ½[p² + m² + (n − 1)(1 − a²)]. For B = a⁻², B_τ = −2B a_τ/a, so with q := p² + m² − c(p² − m²)/x
= ((x − c)p² + (x + c)m²)/x

```
B_τ = [(n − 1) + q] B − (n − 1),   i.e.   L(B − 1) = q,   L = ω∂_θ − (n − 1) − q,   ω∂_θ = ∂_τ,   ω = 2π/Δ     (S)
```

*Checked symbolically* (`slaving_bound.py`, check `derive`): the right side derived from the two constraints equals
(S) with the code's q, and the swapped q of `hp/form_s.py --mutate flux` does not. The same check proves the
linearization identities of section 3 and q's derivatives. Because L B = −(n − 1), L⁻¹1 = −B/(n − 1).

The fields p and m are odd and B, c, q even under θ → θ + π, so the periodic problem is on the half period. Its
Fourier frequencies are even and the slowest nonzero one is 2. At the horizon x = c = 1 (the gauge c(τ, 1) = 1), so
(x − c)p² vanishes for any bounded p and q_h = 2m_h². At the centre B = 1, q = 0 and L_c = ω∂_θ − (n − 1).

## 2. The lemmas

Notation: T is the circle (or the half-period circle) with coordinate θ, ω > 0, n − 1 > 0, q real, μ := n − 1 + q,
m₀ := min μ = n − 1 + q_min, q̄ the mean of q, q̃ = q − q̄, and ‖f‖_σ = Σ_k |f̂_k| e^{σ|k|} the weighted Fourier norm.

**Lemma 1 (energy and maximum principle).** Let q be continuous and real with m₀ > 0. Then

1. L : H¹ → L² is a bijection and 1/rms(μ) ≤ ‖L⁻¹‖_{L²→L²} ≤ 1/m₀.
2. L⁻¹ is order-reversing on C(T): f ≥ 0 ⟹ L⁻¹f ≤ 0. Hence ‖L⁻¹‖_{C→C} = ‖L⁻¹1‖_∞ = max B/(n − 1) ≤ 1/m₀.
3. The slaved B = 1 + L⁻¹q satisfies (n − 1)/(n − 1 + q_max) ≤ B ≤ (n − 1)/(n − 1 + q_min).

*Proof.* (1) For u ∈ H¹, Re⟨ωu′, u⟩ = 0 (periodicity), so Re⟨Lu, u⟩ = −∫μ|u|² ≤ −m₀‖u‖². Hence ‖Lu‖ ≥ m₀‖u‖ and
L is injective with closed range. The adjoint L* = −ω∂_θ − μ satisfies the same estimate, so its kernel is zero, the
range of L is dense, and L is onto. Then ‖L⁻¹‖ ≤ 1/m₀. For the lower bound, L1 = −μ, so ‖L⁻¹‖ ≥ ‖1‖/‖μ‖ =
1/rms(μ).
(2) Let f be continuous and u = L⁻¹f; then u ∈ H¹ ⊂ C and ωu′ = μu + f is continuous, so u ∈ C¹. If u had a positive
maximum at θ₀, then u′(θ₀) = 0 gives μ(θ₀)u(θ₀) = −f(θ₀) ≤ 0, against μ > 0, u > 0. So u ≤ 0. For any f, ‖f‖_∞ ∓ f ≥ 0
gives |L⁻¹f| ≤ −‖f‖_∞L⁻¹1 = ‖f‖_∞B/(n − 1), with equality for f = 1. Here L(B/(n − 1)) = −1 from L B = −(n − 1).
(3) B ∈ C¹ is periodic with ωB′ = μB − (n − 1). At a minimum θ*, B′ = 0, so μ(θ*)B(θ*) = n − 1, which forces
μ(θ*) > 0 and gives B_min = (n − 1)/μ(θ*) ≥ (n − 1)/(n − 1 + q_max). The maximum is the same, with
μ(θ**) ≥ m₀. ∎

*Remark (the sign of B without m₀ > 0).* Let q be continuous and real. If n − 1 + q̄ > 0 the periodic solution is
B(θ) = ((n − 1)/ω)∫₀^∞ exp(−ω⁻¹∫_θ^{θ+s}μ) ds, which converges and is positive. If n − 1 + q̄ < 0 it is
B(θ) = −((n − 1)/ω)∫₀^∞ exp(ω⁻¹∫_{θ−s}^{θ}μ) ds, which is negative (q ≡ −2(n − 1) gives B ≡ −1). If n − 1 + q̄ = 0 there
is none. So B > 0 if and only if n − 1 + q̄ > 0, which is weaker than m₀ > 0.

*Remark (the discrete operator).* The collocation derivative D_e of `hp/form_s.py` is antisymmetric (the cot matrix is,
and the fold keeps that), so (1) holds for the matrix ωD_e − diag(μ) with the grid inner product, exactly, and ωD_e·1 =
0 gives the lower bound too. Parts (2) and (3) do not carry over: the matrix's own ∞-norm is larger than 1/m₀
(section 5), and the collocation B can leave the interval of (3) by the collocation error.

*Remark (the shifted operator).* For perturbations ∝ e^{λτ} the slaving operator is L_λ = ω∂_θ + λ − (n − 1) − q. The
same energy estimate gives ‖L_λ⁻¹‖₂ ≤ 1/(n − 1 + q_min − Re λ) when this is positive.

**Lemma 2 (strip, sup norm).** Let q be real-analytic and bounded in |Im θ| ≤ σ and let
m_σ := n − 1 + min Re q over the closed strip be positive. Then for f analytic and bounded in the strip, u = L⁻¹f
extends analytically to it and sup_strip |u| ≤ sup_strip |f|/m_σ.

*Proof.* On the real line, u(θ) = −ω⁻¹∫₀^∞ f(θ + s) exp(−ω⁻¹∫_θ^{θ+s}μ) ds (the periodic solution; the integrand
decays like e^{−m₀s/ω}). Along each horizontal line Im θ = y the modulus of the exponential is bounded by
exp(−m_σ s/ω), so the integral converges locally uniformly and u is analytic. On the line, u_y = u(· + iy)
solves ωu_y′ = μ_y u_y + f_y with complex μ_y. At a maximum of |u_y|², Re(ūu′) = 0, so Re(μ_y)|u|² = −Re(ūf) ≤ |u||f|
and |u| ≤ |f|/Re μ_y ≤ |f|/m_σ. Re q is harmonic and periodic, so its minimum over the strip is on the boundary
lines. ∎

**Lemma 3 (weighted ℓ¹).** Let q̄ + n − 1 =: μ̄ > ‖q̃‖_σ. Then L is invertible on ℓ¹_σ and
‖L⁻¹‖_σ ≤ 1/(μ̄ − ‖q̃‖_σ). The same holds, with the same constant, for the collocation matrix on the grid, where
‖f‖_σ is the weighted norm of the grid's discrete Fourier coefficients.

*Proof.* Write L = L̄ − q̃ with L̄ = ω∂_θ − μ̄, diagonal in Fourier with symbol iωk − μ̄ and |iωk − μ̄| ≥ μ̄. So
‖L̄⁻¹‖_σ ≤ 1/μ̄. The norm ‖·‖_σ is an algebra norm: ‖fg‖_σ ≤ ‖f‖_σ‖g‖_σ, because e^{σ|k₁+k₂|} ≤ e^{σ|k₁|}e^{σ|k₂|}. So
‖L̄⁻¹q̃‖_σ ≤ ‖q̃‖_σ/μ̄ < 1 and the Neumann series gives L⁻¹ = (1 − L̄⁻¹q̃)⁻¹L̄⁻¹ with the stated norm. On the
grid of M points per half period, products are cyclic convolutions, and reducing k₁ + k₂ modulo the grid gives a
representative of smaller or equal modulus, so the weight is still submultiplicative. The collocation derivative is
diagonal in the discrete Fourier basis with symbol 2il (zero at the Nyquist index), so |symbol − μ̄| ≥ μ̄ again. ∎

The bound improves lead 5's 1/(n − 1 − ‖q‖) by the mean q̄ and by ‖q̃‖ ≤ 2‖q‖. The gauge L = e^Φ(ω∂_θ − μ̄)e^{−Φ} with
Φ′ = q̃/ω gives e^{‖q̃‖_σ/ω}/μ̄ on the continuous operator, since the even sector's slowest frequency is 2. It is weaker
than Lemma 3 for μ̄ > ω, which holds here (ω ≈ 3.8) and does not carry to the grid.

**What q must satisfy.** Lemmas 1 and 2 need only m₀ > 0, that is q_min > −(n − 1). Lemma 3 needs ‖q̃‖_σ < μ̄. Four
facts about q follow from algebra and regularity.

1. *Outside the cone,* x ≥ c: q = (1 − c/x)p² + (1 + c/x)m² ≥ 0, so m₀ ≥ n − 1 and every bound is 1/(n − 1).
2. *Inside the cone,* x < c. With d = p − m and s = p + m, q = ½[(d − (c/x)s)² + (1 − c²/x²)s²] ≥ −½(c² − x²)₊ s²/x². So
   q can be negative only where p + m = 2rφ_r ≠ 0, and the negative part is at most ½(c² − x²)(s/x)². With c ≤ 1 this is
   at most ½(1 − x²)‖(p + m)/x‖²_∞, so m₀ > 0 follows from any bound ‖(p + m)/x‖_∞ < √(2(n − 1)/(1 − x²)). The states
   have sup|p|/x and sup|m|/x = 2.6/√n (SLAVING_REVIEW.md §6), so this holds with room.
3. *At the centre,* p = xp₁ + x²p₂ + …, m = −xp₁ + x²m₂ + …, c = c₀ + c₁x + … (the regular solution of the p and m
   equations of `solver/dss.py`; p₀ = m₀ = 0 and m₁ = −p₁ are the regularity, and p − m = O(x)). The order-x terms of
   the two equations give p₂ + m₂ = 2(p₁ + p₁′)/((n + 1)c₀), with p₁′ = ω∂_θp₁, and then
   ```
   q = x² [ 2(n − 1)/(n + 1) · (p₁ − p₁′/(n − 1))² − 2 p₁′²/(n² − 1) ] + O(x³)  ≥  −2x² p₁′²/(n² − 1) + O(x³)
   ```
   (*checked symbolically*, `derive`; c₁ drops out, and the order-x⁰ terms force m₁ = −p₁). So q = O(x²) at the
   centre, and its negative part is at most 2x²p₁′²/(n² − 1), which is O(x²/n²).
4. *At the horizon,* q_h = 2m_h² ≥ 0 and m₀ ≥ n − 1: the bound is 1/(n − 1) with no hypothesis, B_h ≤ 1 (a_h ≥ 1) and
   B_h ≥ (n − 1)/(n − 1 + 2 max m_h²). On the strip, Re 2m_h² = 2(Re m_h)² − 2(Im m_h)², so m_σ ≥ n − 1 − 2 sup|Im
   m_h|². The horizon series (hp/src/form_s.rs, `horizon_series_s`) solves (ω∂_θ − (n − 1) − q₀)B_k = Σ_{j<k} q_{k−j}B_j
   with the one operator L_h at every order k, so the bound on L_h⁻¹ holds at every order. It says nothing on the growth
   of the right side with k.

**Ball version.** If (p′, m′, c′) differs from (p, m, c) by at most r in sup norm, then
|q′ − q| ≤ ρ(r) := (1 + (‖c‖ + r)/x)(2‖p‖ + 2‖m‖ + 2r)r + r(‖p‖² + ‖m‖²)/x, so Lemma 1 holds on the whole ball with
m₀ replaced by m₀ − ρ(r). Lemma 1 therefore holds along a Newton–Kantorovich ball whose radius keeps ρ(r) < m₀.
ρ(r) has a factor 1/x, so near the centre the ball is taken in sup|·|/x.

## 3. The derivatives

Write w_p = 2(x − c)p/x, w_m = 2(x + c)m/x, w_c = −(p² − m²)/x (the partial derivatives of q; at the horizon
w_{m_h} = 4m_h). At a fixed x the unknown B depends on p, m, c as functions of θ.

**Lemma 4.** With δq = w_pδp + w_mδm + w_cδc and δ₁δ₂q the bilinear form
(2(x − c)/x)δ₁pδ₂p + (2(x + c)/x)δ₁mδ₂m − (2p/x)(δ₁pδ₂c + δ₁cδ₂p) + (2m/x)(δ₁mδ₂c + δ₁cδ₂m) (all third derivatives
of q are constants, and δ_ω is below):

```
L δB = B δq                                              L δ₁δ₂B = B δ₁δ₂q + δ₁q δ₂B + δ₂q δ₁B
```

*Checked symbolically* (`derive`; they are the first and second derivative of (S) in two parameters). Then, in the
sup norm of Lemma 1, with W₁ = ‖w_p‖ + ‖w_m‖ + ‖w_c‖ and
W₂ = 2‖(x − c)/x‖ + 2‖(x + c)/x‖ + 4‖p/x‖ + 4‖m/x‖, for directions of norm at most 1 in max(‖δp‖, ‖δm‖, ‖δc‖):

```
‖δB‖ ≤ (n − 1) W₁ / m₀²        ‖δ₁δ₂B‖ ≤ (n − 1)/m₀² · [ W₂ + 2 W₁²/m₀ ]        ‖δ(x c_x/c)‖ ≤ W₁ (n − 1 + q_max)²/m₀²
```

The same bounds hold with the L² norm for B-weighted multipliers: ‖∂B/∂p‖_{2→2} ≤ ‖B w_p‖_∞/m₀, and likewise for m, c
and m_h. In the weighted ℓ¹ norm they hold with 1/m₀ replaced by 1/(μ̄ − ‖q̃‖_σ), ‖·‖_∞ by ‖·‖_σ, and ‖B‖_σ ≤ 1 +
‖q‖_σ/(μ̄ − ‖q̃‖_σ).

*Proof.* Differentiate (S): L(B − 1) = q gives (δL)(B − 1) + LδB = δq with δL = −δq, so LδB = δq(1 + B − 1) = Bδq.
Differentiate LδB₂ = Bδq₂ again. Then ‖δB‖ ≤ ‖B‖‖δq‖/m₀ with ‖B‖_∞ ≤ (n − 1)/m₀ (Lemma 1(3)) and
‖δq‖ ≤ W₁. For the second derivative, ‖δ₁δ₂B‖ ≤ m₀⁻¹[‖B‖W₂ + 2‖δB‖W₁] = m₀⁻¹[(n − 1)W₂/m₀ + 2(n − 1)W₁²/m₀²]. For
the c equation, x c_x/c = −(n − 1)(B − 1)/B has derivative −(n − 1)δB/B², and B ≥ (n − 1)/(n − 1 + q_max). ∎

The ω-derivative follows from ωB_θ = μ(B − 1) + q: L B_ω = −B_θ, so B_ω = −L⁻¹B_θ and ‖B_ω‖ ≤ ‖B_θ‖/m₀. With
Δ = 2π/ω, B_Δ = −(ω/Δ)B_ω.

**What these say in n.** With p, m = O(n^{−1/2}) and c − 1 = O(1/n), w_p, w_m = O(n^{−1/2}) and w_c = O(1/n). So
∂B/∂(p, m) = O(n^{−3/2}) in the stored variables and ∂B/∂(√n p, √n m) = O(n⁻²). The c equation's slaved factor
n − 1 does not survive: δ(x c_x/c) = O(W₁) with no factor n. This is the quantitative form of
[LIT_GAPS_DSS.md](LIT_GAPS_DSS.md) §2's "the metric sector is better conditioned as D grows".

## 4. B − 1 and the sign of B

By Lemma 1(3), −q_max/(n − 1 + q_max) ≤ B − 1 ≤ −q_min/(n − 1 + q_min), so |B − 1| ≤ max|q|/(n − 1 − Q₋) where Q₋ =
max(0, −q_min). B > 0 when n − 1 + q̄ > 0 (the remark after Lemma 1), and then a = B^{−1/2} is real. Where q ≥ 0
(outside the cone and at the horizon) B ≤ 1, so a ≥ 1. Inside the cone B can exceed 1 only at points where q < 0 and
by at most Q₋/(n − 1 − Q₋). From (n − 1)(B − 1) = −q + ωB′ − q(B − 1) the first correction is
B − 1 = −q/(n − 1) − ωq′/(n − 1)² + O(‖q‖²/n² + ω²‖q″‖/n³) (formal). With q = O(1/n) on the states,
B − 1 = O(n⁻²).

## 5. The check on the stored states

`python3 solver/lit_gaps_dss/slaving_bound.py ~/states/release_ls_h*_D*.npz --rows=1` reads the nine form-S states (D
250, 300, 519, 1000, 2000, 4000, 8000, 20000, 32000; M 32 up to D 519 and M 48 above; nodes x = 0.3, 0.4, 0.5, 0.6 and
0.7 to 0.707; eight-part numbers summed in float64; ω = 2π/Δ). For each node and the horizon it builds L by the state's
own folded collocation (`hp/form_s.py`'s `dmat_even`, in float64), so 54 solves in all. The state files are
`I1098-mac-a/ladder_records/D<D>/release_ls_h<h>_D<D>.0000.npz` of the raw-data repository (h 31 at D 250, 300 and
1000, h 25 at D 2000, h 23 at the others). The run took under 11 minutes on one process and its log is
`I1128-sprite2/final_run.log` there. Every number below is from that log. All checks pass (exit 0); L is
well conditioned (σ_max/σ_min of the matrix ≤ 1.10 at every node), so a plain float64 inverse and SVD are used.

**Size of q and of B − 1.** (n − 1) q_max rises slowly from 12.5 at D 250 to 13.3 at D 32000, so q = O(1/n) on this
family, and (n − 1)² max|B − 1| follows it. The lemma's hypothesis q_min > −(n − 1) holds with a margin of at least
5×10⁷ (q_min = −4.8×10⁻⁶ at D 250) at every node (q_min is the worst over the nodes and the horizon). From D 2000 up q ≥
0 at every node.

The minima in the table are over the stored grid, so they are no lower bounds of q. Between the grid points q goes
lower: −4.82×10⁻⁶ at D 250 and −7.5×10⁻⁸ at D 1000 (`solver/newmath/paper_review_phys_minq.py`). The sign of q between
the nodes from D 2000 up is not shown. Near D = 4 the hypothesis fails: q_min is −1.81 at D 4 and −1.38 at D 4.25, below
−(n − 1), and it holds at the eleven dimensions checked from D 4.5 to 1000 (`paper_review_phys_minq.csv`). The lemmas
are unaffected.

| D | n − 1 | q_min | q_max | (n − 1) q_max | (n − 1)² max\|B − 1\| |
|---|---|---|---|---|---|
| 250 | 247 | -4.81e-06 | 5.070e-02 | 12.5228 | 12.5183 |
| 300 | 297 | -2.79e-06 | 4.258e-02 | 12.6466 | 12.6442 |
| 519 | 516 | -4.85e-07 | 2.503e-02 | 12.9140 | 12.9143 |
| 1000 | 997 | -2.87e-08 | 1.313e-02 | 13.0948 | 13.0956 |
| 2000 | 1997 | +7.21e-09 | 6.607e-03 | 13.1940 | 13.1945 |
| 4000 | 3997 | +7.89e-09 | 3.313e-03 | 13.2439 | 13.2443 |
| 8000 | 7997 | +5.01e-09 | 1.659e-03 | 13.2691 | 13.2692 |
| 20000 | 19997 | +2.26e-09 | 6.643e-04 | 13.2841 | 13.2842 |
| 32000 | 31997 | +1.45e-09 | 4.153e-04 | 13.2879 | 13.2880 |

**L².** Each measured value lies in [1/rms μ, 1/m₀] (scaled by n − 1), as Lemma 1(1) says. The gap to 1 is the mean of q
over n − 1.

| D | (n − 1)‖L⁻¹‖₂ measured, smallest | largest | lower bound (n − 1)/rms μ, smallest | upper bound (n − 1)/m₀, largest | worst measured/upper |
|---|---|---|---|---|---|
| 250 | 0.999896967542 | 0.999988915959 | 0.999885628762 | 1.000000019472 | 0.999988911882 |
| 300 | 0.999928031742 | 0.999992361509 | 0.999920098352 | 1.000000009386 | 0.999992359298 |
| 519 | 0.999975651646 | 0.999997488861 | 0.999972958072 | 1.000000000940 | 0.999997488533 |
| 1000 | 0.999993386368 | 0.999999330816 | 0.999992652998 | 1.000000000029 | 0.999999330795 |
| 2000 | 0.999998339025 | 0.999999833672 | 0.999998154608 | 0.999999999996 | 0.999999833676 |
| 4000 | 0.999999583802 | 0.999999958539 | 0.999999537562 | 0.999999999998 | 0.999999958541 |
| 8000 | 0.999999895831 | 0.999999989650 | 0.999999884254 | 0.999999999999 | 0.999999989650 |
| 20000 | 0.999999983321 | 0.999999998345 | 0.999999981467 | 1.000000000000 | 0.999999998346 |
| 32000 | 0.999999993484 | 0.999999999354 | 0.999999992759 | 1.000000000000 | 0.999999999354 |

**Weighted ℓ¹ (Lemma 3).** The measured norm of the grid matrix on the weighted coefficient space, and the bound
1/(μ̄ − ‖q̃‖_σ), both times n − 1. They agree to the digits shown because q̃ is small. σ = 0.5 is not shown: the
weighted norm of a float64 matrix carries rounding noise of order e^{σM} ε, which at M = 48 and σ = 0.5 is above the
bound's own distance from 1/(n − 1), and the script refuses the comparison there (it fails on `noise > 1e-6 bound`).

| D | σ = 0: measured, bound | σ = 0.1: measured, bound | σ = 0.25: measured, bound | max ‖q − q̄‖_σ at σ = 0, 0.1, 0.25 |
|---|---|---|---|---|
| 250 | 1.000000005, 1.000000036 | 1.000029102, 1.000029202 | 1.000089924, 1.000090095 | 2.8e-02, 3.5e-02, 5.1e-02 |
| 300 | 1.000000006, 1.000000023 | 1.000020362, 1.000020411 | 1.000062886, 1.000062969 | 2.4e-02, 3.0e-02, 4.2e-02 |
| 519 | 1.000000006, 1.000000010 | 1.000006911, 1.000006916 | 1.000021324, 1.000021334 | 1.4e-02, 1.8e-02, 2.5e-02 |
| 1000 | 1.000000003, 1.000000004 | 1.000001880, 1.000001881 | 1.000005800, 1.000005801 | 7.3e-03, 9.2e-03, 1.3e-02 |
| 2000 | 1.000000001, 1.000000001 | 1.000000473, 1.000000473 | 1.000001458, 1.000001458 | 3.7e-03, 4.6e-03, 6.6e-03 |
| 4000 | 1.000000000, 1.000000000 | 1.000000118, 1.000000118 | 1.000000366, 1.000000365 | 1.8e-03, 2.3e-03, 3.3e-03 |
| 8000 | 1.000000000, 1.000000000 | 1.000000030, 1.000000030 | 1.000000092, 1.000000091 | 9.3e-04, 1.2e-03, 1.7e-03 |
| 20000 | 1.000000000, 1.000000000 | 1.000000005, 1.000000005 | 1.000000015, 1.000000015 | 3.7e-04, 4.7e-04, 6.6e-04 |
| 32000 | 1.000000000, 1.000000000 | 1.000000002, 1.000000002 | 1.000000006, 1.000000006 | 2.3e-04, 2.9e-04, 4.1e-04 |

**Sup norm and B, continuous operator.** The slaved B is solved again from q's trigonometric interpolant by integrating
ωu′ = μu + q backward in θ (scipy Radau, rtol 10⁻¹²). max B is then (n − 1)‖L⁻¹‖_{∞→∞} by Lemma 1(2), and a random
f with max|f| = 1 never gives a larger max|L⁻¹f| (one f per solve, same tolerance as the bound). The last column of the
table is the difference of this B from the collocation B.

| D | max B | bound (n − 1)/(n − 1 + q_min) | min B | bound (n − 1)/(n − 1 + q_max) | collocation (n − 1)‖L⁻¹‖_∞ | collocation B vs continuous B |
|---|---|---|---|---|---|---|
| 250 | 0.999999999351 | 1.000000019532 | 0.999794803585 | 0.999794774875 | 1.722854 | 5.6e-12 |
| 300 | 0.999999999688 | 1.000000009400 | 0.999856655320 | 0.999856641351 | 1.634648 | 7.7e-13 |
| 519 | 0.999999999963 | 1.000000001045 | 0.999951494710 | 0.999951493112 | 1.402438 | 6.2e-12 |
| 1000 | 0.999999999996 | 1.000000000076 | 0.999986823506 | 0.999986823389 | 1.366339 | 0.0e+00 |
| 2000 | 1.000000000000 | 1.000000000005 | 0.999996690665 | 0.999996690658 | 1.188987 | 1.3e-10 |
| 4000 | 1.000000000000 | 1.000000000000 | 0.999999170749 | 0.999999170749 | 1.095606 | 0.0e+00 |
| 8000 | 1.000000000000 | 1.000000000000 | 0.999999792447 | 0.999999792447 | 1.048035 | 0.0e+00 |
| 20000 | 1.000000000000 | 1.000000000000 | 0.999999966768 | 0.999999966768 | 1.019262 | 0.0e+00 |
| 32000 | 1.000000000000 | 1.000000000000 | 0.999999987017 | 0.999999987017 | 1.012046 | 0.0e+00 |

The **collocation matrix's own ∞-norm** is the third table's "collocation" column: **1.72/(n − 1) at D 250, 1.40 at D
519, 1.19 at D 2000, 1.02 at D 20000, 1.01 at D 32000.** Lemma 1(2) does not hold for the matrix: the kernel of L⁻¹ has
width ω/(n − 1), which the grid's spacing 2π/N overtakes as D grows, and the grid operator then smooths over a few
points. No estimate in the sup norm of the collocation matrix can use 1/(n − 1). The L² and ℓ¹_σ estimates do, and they
hold on the matrix.

**Strip (Lemma 2), σ = 0.25.** The slaved equation is integrated along Im θ = 0.25 with the continued q (complex
Radau, split into real and imaginary parts), and the maximum of |u| is compared with sup|q|/m_σ, with m_σ from the
minimum of Re q over the lines Im θ = 0 and 0.25. The second column is (n − 1)/m_σ: the strip costs a relative
2×10⁻⁵ in the constant at D 250 and 1.3×10⁻⁹ at D 32000, at σ = 0.25.

| D | worst max\|u\|/bound on Im θ = 0.25 | (n − 1)/m_σ |
|---|---|---|
| 250 | 0.999856465 | 1.000020908702 |
| 300 | 0.999899291 | 1.000014614645 |
| 519 | 0.999965602 | 1.000004951713 |
| 1000 | 0.999990597 | 1.000001346357 |
| 2000 | 0.999997630 | 1.000000338316 |
| 4000 | 0.999999405 | 1.000000084797 |
| 8000 | 0.999999851 | 1.000000021227 |
| 20000 | 0.999999976 | 1.000000003399 |
| 32000 | 0.999999991 | 1.000000001328 |

**First and second derivatives (Lemma 4).** The L² norm of each Jacobian block L⁻¹ diag(B w) against ‖B w‖_∞/m₀ (a bound
that uses the measured grid B, not the a priori one), worst over the six solves per D; and for four random directions
per solve, the second derivative from the closed form against its bound λ‖B‖_∞[‖δ₁δ₂q‖ + λ(‖δ₁q‖_∞‖δ₂q‖ + ‖δ₂q‖_∞‖δ₁q‖)]
(ratio), and against central differences of the slaving solve (agreement 2×10⁻⁸ to 1.2×10⁻⁶, the differences' own
error). The bounds are not slack, because B − 1 is tiny. The last column is the c equation's derivative (n −
1)‖diag(1/B²) L⁻¹ diag(B w_m)‖₂, which stays O(1) in n as section 3 says.

| D | worst ‖∂B/∂p‖₂: measured, bound | ‖∂B/∂m‖₂ | ‖∂B/∂c‖₂ | ‖∂B_h/∂m_h‖₂ | second-derivative ratio | ‖∂(x c_x/c)/∂m‖₂ |
|---|---|---|---|---|---|---|
| 250 | 9.037e-04, 9.087e-04 | 2.208e-03, 2.221e-03 | 2.016e-06, 2.043e-06 | 2.562e-03, 2.578e-03 | 0.982 | 5.456e-01, 5.487e-01 |
| 300 | 6.886e-04, 6.918e-04 | 1.681e-03, 1.689e-03 | 1.168e-06, 1.181e-06 | 1.955e-03, 1.965e-03 | 0.983 | 4.993e-01, 5.018e-01 |
| 519 | 3.037e-04, 3.045e-04 | 7.399e-04, 7.419e-04 | 2.265e-07, 2.278e-07 | 8.647e-04, 8.671e-04 | 0.995 | 3.818e-01, 3.828e-01 |
| 1000 | 1.138e-04, 1.140e-04 | 2.769e-04, 2.773e-04 | 3.170e-08, 3.177e-08 | 3.247e-04, 3.251e-04 | 0.997 | 2.761e-01, 2.765e-01 |
| 2000 | 4.031e-05, 4.033e-05 | 9.817e-05, 9.823e-05 | 4.005e-09, 4.007e-09 | 1.151e-04, 1.151e-04 | 0.999 | 1.960e-01, 1.962e-01 |
| 4000 | 1.426e-05, 1.426e-05 | 3.472e-05, 3.473e-05 | 5.006e-10, 5.007e-10 | 4.072e-05, 4.073e-05 | 1.000 | 1.388e-01, 1.388e-01 |
| 8000 | 5.043e-06, 5.044e-06 | 1.230e-05, 1.230e-05 | 6.306e-11, 6.306e-11 | 1.441e-05, 1.441e-05 | 1.000 | 9.832e-02, 9.833e-02 |
| 20000 | 1.276e-06, 1.276e-06 | 3.112e-06, 3.112e-06 | 4.042e-12, 4.042e-12 | 3.646e-06, 3.646e-06 | 1.000 | 6.222e-02, 6.222e-02 |
| 32000 | 6.305e-07, 6.305e-07 | 1.538e-06, 1.538e-06 | 9.871e-13, 9.871e-13 | 1.801e-06, 1.801e-06 | 1.000 | 4.920e-02, 4.920e-02 |

**The centre.** q₂ is the coefficient of x² from the formula of section 2, with p₁ the state's first M numbers
(odd on the half period) and p₁′ = ω∂_θp₁ from the full-grid spectral derivative. At the first node (x = 0.3) the
state's own q_max is within 0.7% of x² q₂,max at D 250, 0.3% at D 519, 0.2% at D 1000 and 0.1% from D 2000: the
series is the right size at 0.3. q₂
dips below zero at D ≤ 1000, by no more than the bound.

| D | max\|p₁\| | max\|ω∂p₁\| | q₂ min | q₂ max | bound −2 max\|ω∂p₁\|²/(n² − 1) | first node's max q/(x² q₂ max) |
|---|---|---|---|---|---|---|
| 250 | 0.1663 | 0.7933 | -9.686e-06 | 5.4852e-02 | -2.047e-05 | 0.993 |
| 300 | 0.1513 | 0.7216 | -6.629e-06 | 4.5476e-02 | -1.173e-05 | 0.994 |
| 519 | 0.1143 | 0.5444 | -1.919e-06 | 2.6003e-02 | -2.218e-06 | 0.997 |
| 1000 | 0.0819 | 0.3903 | -2.827e-07 | 1.3399e-02 | -3.058e-07 | 0.998 |
| 2000 | 0.0578 | 0.2752 | +6.064e-08 | 6.6732e-03 | -3.795e-08 | 0.999 |
| 4000 | 0.0408 | 0.1944 | +8.208e-08 | 3.3301e-03 | -4.727e-09 | 1.000 |
| 8000 | 0.0288 | 0.1373 | +5.414e-08 | 1.6634e-03 | -5.898e-10 | 1.000 |
| 20000 | 0.0182 | 0.0868 | +2.482e-08 | 6.6497e-04 | -3.770e-11 | 1.000 |
| 32000 | 0.0144 | 0.0686 | +1.601e-08 | 4.1555e-04 | -9.202e-12 | 1.000 |

**The c equation (an independent state check).** x c_x/c = −(n − 1)(B − 1)/B, with B slaved and c(1) = 1. The check
integrates the Lagrange interpolant of the right side through the five nodes and the horizon from each node to x = 1
and compares with −ln c at the node, per θ. It uses the state's own p, m, c and ties q's sign of the c term to the
data, which the symbolic check does not. The bar is 10⁻⁵ of max|ln c|, fixed after D 250's first run (7×10⁻⁷) and before
the controls (3×10⁻² for the swapped q).

| D | c-equation residual (relative to max\|ln c\|) |
|---|---|
| 250 | 7.28e-07 |
| 300 | 4.34e-07 |
| 519 | 8.90e-08 |
| 1000 | 1.29e-08 |
| 2000 | 1.63e-09 |
| 4000 | 2.06e-10 |
| 8000 | 2.54e-11 |
| 20000 | 1.94e-12 |
| 32000 | 1.56e-12 |

**Planted cases.** (1) q ≡ 0.37 at n − 1 = 247, ω = 3.7, M = 32: L is diagonal in Fourier, so (n − 1)‖L⁻¹‖₂ and the ℓ¹
norm are exactly (n − 1)/(n − 1 + q) and B is the constant (n − 1)/(n − 1 + q): the script reproduces them to 10⁻¹³ (L²)
and 10⁻⁹ (ℓ¹ at σ = 0.25, rounding of the weights). (2) q = 0.2 + 0.9 cos 2θ: B from the Green formula by
`scipy.integrate.quad` agrees with the collocation B to 2×10⁻¹⁴, and max B/(n − 1)·(n − 1) = 1.00283875777 ≤
1.00284206253, the bound.

**Controls.** Each makes the script exit 1 (`--fast=1` skips the continuous solves).

| `--mutate=` | what it breaks | exit | checks that fire |
|---|---|---|---|
| `flux` | q's (x − c) and (x + c) swapped | 1 | `derive` (symbolic), `cnode` (0.033 of \|ln c\| at D 250, 0.008 at D 1000), and the second-derivative formula against differences |
| `nm1` | 1 in place of n − 1 | 1 | `cnode` (0.55). The bounds still hold, since they use the same n − 1 throughout |
| `bound` | the bounds use μ_max in place of μ_min | 1 | the L² interval, 12 checks |
| `planted` | the planted answers moved by 10⁻⁶ | 1 | planted constant and cosine, 4 checks |

The third `flux` check is partly an artifact: the mutant swaps q only in the slaving solve and not in the closed-form
derivatives. `derive` and `cnode` are the independent catches.

**The forecast, written before the first run** (`I1128-sprite2/forecast.md`). q's range had been printed at every D,
including 8000 and 32000, before it was written, so the forecast was blind in the norms only.

| item | forecast | result |
|---|---|---|
| (n − 1)‖L⁻¹‖₂ at D 8000, 32000 | 1 − value ≤ 10⁻⁷ and ≤ 10⁻⁸; none above 1 + 10⁻¹² | D 8000: smallest 1 − 1.04×10⁻⁷ (**missed** the 10⁻⁷ by 4%, at the horizon, whose q_max = 1.7×10⁻³ was known and not used; the forecast took q_mean/(n − 1) as 10⁻⁹); D 32000: 1 − 6.5×10⁻⁹ (met); largest 1 − 1.0×10⁻⁸ and 1 − 6.5×10⁻¹⁰, none above 1 |
| measured/bound at D 8000, 32000 in [1 − 10⁻⁶, 1] | yes | met: 0.99999998965 at D 8000 and 0.99999999935 at D 32000 |
| q_min/(n − 1) below 10⁻⁸ in size at every node and D | yes | **missed at D 250** (1.9×10⁻⁸, already known); met from D 300 (9×10⁻⁹) to 32000 |
| ℓ¹ bound holds up to the grid's limit | yes | holds at σ ≤ 0.25 and wherever ‖q̃‖_σ < μ̄ (0.5 at least); the *measurement* is float64-noise-limited at σ = 0.5, which was not foreseen |
| run time under 30 s | yes | under 11 minutes, because the continuous solves were added after the forecast |

## 6. What this gives for a certificate, and what it does not

**Gives.** Form S has no a-equation, so the metric sector enters the Newton system only through the map
S : (p, m, c, ω) ↦ B at each x. Lemma 4 bounds its derivative and second derivative with explicit constants:

- ‖∂B‖ ≤ (n − 1)W₁/m₀² = O(n^{−3/2}) in the stored variables and O(n⁻²) in √n p, √n m. The table above shows the rate:
  the ‖∂B/∂p‖₂ column falls by 1434 from D 250 to D 32000, against (32000/250)^{3/2} = 1448;
- the c equation x c_x = −(n − 1)c(B − 1)/B loses its factor n − 1 in the derivative (the last column of that table);
- one hypothesis, q_min > −(n − 1), checkable by interval arithmetic at one D, and a ball version for the radius of a
  Newton–Kantorovich ball (section 2).

*For a certificate at one D* (PROOF.md §7, stage 7, the Reiterer–Trubowitz route of LIT_GAPS_DSS.md lead 5) the slaving
block of the Z₁ and Z₂ bounds is therefore explicit. It should be taken in L² or in the weighted ℓ¹ norm
(both hold for the Galerkin or collocation matrix) and not in the sup norm of a collocation matrix, whose ∞-norm is
1.7/(n − 1) at D 250. This note's numbers are float64 and are not enclosures: a certificate redoes q_min, ‖q̃‖_σ and
the three norms in interval arithmetic. Nothing here has been done in `solver/proof/`.

*For all large D* the constants depend on D only through n − 1 and q's extremes. They are uniform in D provided q_min ≥
−Q with Q < n − 1 for all x, which follows from p/x, m/x = O(n^{−1/2}) and c ≤ 1 by the second fact of section 2. That
is not proved here: it is numerical evidence on nine D ((n − 1)q_max = 12.5 to 13.3), and a property of the solution
family that this note does not prove.

**Does not give.** The rest of form S's linearization stays unbounded:

1. *The scalar's fast mode.* The O(n) terms of the p and m equations are nS_x and (n/2)c(p + m); the fast mode
   grows like e^{nS₀} = ((1 − z)/z)^{n/2}, z = x² (FACTORED_FORM_S.md §1–2). The slaving has no part in it.
2. *The horizon element.* The regular singular point at x = 1 has the exponent σ = (N − 1 + g − iλ)/(1 − g) and the
   series needs about 1.5n + 20 orders in the Möbius variable. Lemma 4 bounds L_h⁻¹, which is the operator at every
   order, but not the growth of the right side Σ q_{k−j}B_j with k.
3. *The centre.* The exponents are 1 and 1 − n; the singular solution grows like x^{1−n}. The slaving gives
   B = 1 + O(x²) there and does not control p, m, c.
4. *Δ and the near-null directions.* The p, m, c Jacobian has near-null directions through which the Newton step grows
   by 10³⁰ to 10⁴⁰ (FORM_S_NK.md §1). The lemma gives ∂B/∂ω = −L⁻¹B_θ only, norm ≤ ‖B_θ‖/m₀.
5. *The θ-truncation.* Lemma 3 handles weights in a fixed strip, and says nothing on the tail beyond M harmonics of
   the p, m, c unknowns.
6. *Between the nodes.* The check covers five nodes and the horizon. The hypothesis for every x ∈ (0, 1) follows from
   the second fact of section 2 once (p + m)/x is bounded, but that bound is the solution's, not the lemma's.
7. *Perturbations.* For δ ∝ e^{λτ} the slaving operator is L_λ = ω∂_θ + λ − (n − 1) − q. The energy estimate gives
   ‖L_λ⁻¹‖₂ ≤ 1/(n − 1 + q_min − Re λ), uniform in D for Re λ ≤ n − 1 − δ. The pole at Re λ ≈ n − 1 of LIT_GAPS_DSS.md
   G3 is where this bound ends.

## 7. Reproduction

```
python3 solver/lit_gaps_dss/slaving_bound.py ~/states/release_ls_h*_D*.npz --rows=1              # exit 0, under 11 min
python3 solver/lit_gaps_dss/slaving_bound.py ~/states/release_ls_h31_D250.0000.npz --fast=1 --einstein=1   # exit 0
python3 solver/lit_gaps_dss/slaving_bound.py ~/states/release_ls_h31_D250.0000.npz ~/states/release_ls_h31_D1000.0000.npz --fast=1 --mutate=flux      # exit 1
```

`--mutate=nm1`, `bound` and `planted` also exit 1. The script needs numpy, scipy and sympy; no hpkernel.
