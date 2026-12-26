# A weighted mean-square norm for the all-harmonics certificate below D 150 (#89)

Status words as in [AGENTS.md](../AGENTS.md). Numbers are *numerical evidence* (float64, `solver/inner_conv/far_weighted.py`, states of
`conv.py`) unless a status word says otherwise. Nothing here is a certificate. Proofs are by hand and written out.

## Verdict

*(Step 2 of the task, paper part. The verdict is written after the numbers of steps 3 and 4.)*

## 0. The space

Scaled coefficients F[p, μ] of u^p e^{iμθ} times r^p (r = ρ of the certificate), p ≥ 0, μ ∈ ℤ, |m|₁ = p + |μ|. For s > 1 and
J₀ ≥ 1 let w(p, μ) = (1 + (p + |μ|)/J₀)^s and |F|_w² = Σ |F[p, μ]|² w². J₀ = 1 is the weight (1 + p + |μ|)^s of the task.
Write T(f) for sup |f(x, θ)| over |x| = 1 and all θ, with x = u/r, and for j ≥ 0

```math
\varepsilon_s(f;j)=\sum_m|f(m)|\big(e^{s|m|_1/(J_0+j)}-1\big),\qquad M_s(f;j)=T(f)+\varepsilon_s(f;j).
```

## 1. Lemma A (embedding and product), *proved*

(1) |F|₁ ≤ |w⁻¹|₂ |F|_w with |w⁻¹|₂² = Σ w⁻². (2) |fg|_w ≤ K |f|_w |g|_w with K² = sup_n w(n)² Σ_m w(m)⁻² w(n−m)⁻²
(Cauchy–Schwarz in the convolution at each n, then sum the squares over n), and K ≤ 2^{s+1/2} |w⁻¹|₂.

*Proof.* (1) Cauchy–Schwarz. (2) |(fg)(n)| w(n) ≤ w(n) Σ_m |f(m)||g(n−m)| ≤ [w(n)² Σ_m w(m)⁻² w(n−m)⁻²]^{1/2}
(Σ_m |f w|²(m) |g w|²(n−m))^{1/2}, and Σ_n Σ_m |f w|²(m) |g w|²(n−m) = |f|_w² |g|_w². For the bound: 1 + |n|₁/J₀ ≤ a + b − 1 <
2 max(a, b) with a = 1 + |m|₁/J₀, b = 1 + |n−m|₁/J₀, so w(n)² w(m)⁻² w(n−m)⁻² ≤ 2^{2s} min(a, b)^{−2s} ≤ 2^{2s}(a^{−2s} +
b^{−2s}), and each sum over m is at most |w⁻¹|₂². ∎ This is the Sobolev-algebra argument for s > d/2 (d = 2 here, s > 1).

## 2. Lemma B (multiplier), *proved*

If g is supported on p ≥ j then |fg|_w ≤ M_s(f; j) |g|_w.

*Proof.* On ℓ² without weight, multiplication by f is the multiplication on L²(𝕋²) restricted to the Hardy subspace (f has
only p ≥ 0), so its norm is at most T(f), and p ≥ j is preserved. With n = n′ + m, n′ in the support, w(n)/w(n′) = ((J₀ + |n|₁)/
(J₀ + |n′|₁))^s. Above, |n|₁ ≤ |n′|₁ + |m|₁ gives at most e^{sa}, a = |m|₁/(J₀ + j). Below, |n|₁ ≥ |n′|₁ − |m|₁ gives 1 − (1 −
a′)^s ≤ s a′ ≤ e^{sa} − 1 for a′ ≤ 1 (Bernoulli, s ≥ 1), and 1 ≤ e^{sa} − 1 for a′ > 1. So W C_f W⁻¹ − C_f has a kernel
bounded by |f(m)|(e^{sa} − 1), a function of n − n′ in ℓ¹, and Young's inequality gives the norm ε_s. ∎

*Rigorous T(f).* T(f) ≤ (maximum over an N_g × N_g grid) + (π/N_g) Σ(p + |μ|)|f(m)|, by the Lipschitz constants in x and θ.
*Diagonal operators and shifts.* A diagonal multiplier has the same norm in H as in ℓ². On vectors supported at p ≥ j the shift u and
½∫₀ᵘ multiply the norm by at most r e^{s/(J₀+j)} and r e^{s/(J₀+j)}/(2(j+1)). B lowers p, so |B|_w ≤ 1/r. |A|_w ≤ e + 1/(2j+1)
on p ≥ j, and |𝒟| ≤ 1.

## 3. Lemma C (high powers, replaces Lemma 7), *proved*

Let m_X = M_s(X; J+1) for X ∈ {Y, c, Z, E, P − 2E}, sg = e^{s/(J₀+J+1)}, rh = r sg/(2(J+3)), α = e + 1/(2J+3), k = 1 + e₁ r sg m_E,
g = e₁ r sg m_{P−2E}, den = 1 − g − k e sg m_Z m_Y m_c rh. If den > 0, then for h supported on p ≥ J+2, |dΦ h|_w ≤ Op |h|_w with

```math
x_E=\frac{k(m_Y+e\,sg\,m_Zm_c)}{den},\quad x_c=rh\,m_cx_E,\quad x_Z=\frac{m_Yx_c+m_c}{r},\quad Op=\alpha(m_Zx_c+m_cx_Z).
```

*Proof.* The supports of Lemma 7 are h ≥ J+2, dP ≥ J+2, dE ≥ J+2, dc ≥ J+3, dZ ≥ J+1, so Lemma B applies to every product with
j = J+1 and the shifts have the factors above. Taking norms in dP = Yh + e u Z dZ, dE = 𝒟[(1+e₁uE)dP + e₁u(P−2E)dE], dc = c·½∫dE,
dZ = B(dc Y + c h), dΦ = A(dc Z + c dZ) and eliminating dP, dZ, dc gives (1 − g − k e sg m_Z m_Y m_c rh)|dE| ≤ k(m_Y + e sg m_Z m_c),
and the rest. As in Lemma 3 the causal iteration has each iterate equal to the solution below its power, so the bound passes to
the limit. ∎ The leading term is α m_c²/r, and T(c)² α/r is the floor of every norm built from the values of c. The two diagonal
factors are α (the A of rows ≥ J+1: e + 1/(2J+3)) and the factor 1/r of B, which are the same in every weight.

## 4. Lemma D (rows beyond the computed columns), *proved*

Lemma 8 of A_all_box_second.md holds with the sum of Φ^abs replaced by |Φ^abs|_w, because |·|_w is a lattice norm: |f| ≤ |g|
coefficientwise gives |f|_w ≤ |g|_w. A harmonic shift k costs the weight ratio e^{s k/J₀} at most, and with the one-sided weight
e^{−σμ} on inputs the multiplication by f has the norm T of f(x, θ − iσ) (the weight is a character, so the commutator is the
same ε_s of the coefficients f(m)e^{−σ m_μ}). So the cut terms |X′A|·Op_σ·e^{−σk} of A_far_inverse.md hold with Op_σ built from
the strip sup T_σ(c) = sup |c(x, θ − iσ)|.

## 5. Lemma E (block and rest), *proved*

Let X = X_B ⊕ X_F, with X_B the block (ℓ¹ or ℓ²) and X_F ⊂ H the rest, and T = 1 − A†DF cut as [[a, b], [c, d]]: a = |T_BB|,
c = |T_FB| = the largest |·|_w of the far part of a block column, b = |T_BF| = (Σ_n (colsum_n / w_n)²)^{1/2}, colsum_n the ℓ¹ sum of
the column n of A_B P dΦ, over the far inputs n, and d the operator norm on X_F (Lemmas C and D). Then c is finite because a
block column is in H (its coefficients decay like r^p e^{−σ|μ|}), and b is finite because colsum_n decays geometrically in |ν|
(Lemma 8) and w⁻¹ ∈ ℓ². With the norm max(|x_B|, λ|x_F|_w), |T| ≤ max(a + b/λ, λc + d); with the sum norm |x_B| + λ|x_F|_w, |T| ≤
max(a + λc, b/λ + d). Both have a λ with |T| < 1 exactly when a, d < 1 and b c < (1 − a)(1 − d). So neither mixed norm is better:
what matters is the product b c, and λ moves the large b = |A_B|·(leak) against c.

## 6. Lemma F (ω), *proved*

dΦ gains (∂_ωA)(cZ) and dZ gains (∂_ωB)(cY): the factor −iμ/(2p+k+iμω), a diagonal operator of norm ≤ 1/ω̲ in every weight. The cost of ω
is the H norm of the arrays cZ and cY of the centre, and the change of ω in the diagonal factors of the far space is q/(1−q) as in
Lemma 2. The weight does not see μ; only the diagonal does.

## 7. Lemma G (quadratic term), *proved* given Lemma A

Put |f|_* = K |f|_w, a submultiplicative norm (|fg|_* ≤ |f|_* |g|_*). A product of a centre field f and a quantity that depends on
v costs M_s(f; 0), a product of two quantities that depend on v costs K, as above. So Lemmas 1, 3, 3a and 9 of A_all_box_second.md
hold with |·|_* for the quantities that depend on v and M_s(·; 0) for the constants of the centre. The test is that of section 5
there with Y₀ = K |A†F(x̄)|_w and the other numbers unchanged: **the price of the weight is the factor K on Y₀**, K ≈ 2 J₀
(table in section 8).

## 8. The choice

Pending numbers (steps 3 and 4).
