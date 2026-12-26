# Theorem B(1): closing the chain (P1)

This note is the work of item P1 of [notes/PROOF_QUEUE.md](../notes/PROOF_QUEUE.md): the links of
[C_selection.md](C_selection.md) §13.1 that were missing for Theorem B(1), the selection theorem for the one-harmonic
model. It was written by Claude (Anthropic) under Nathan Moinvaziri's direction and has not been checked by a
mathematician. Status words as in [AGENTS.md](../AGENTS.md): *proved* (by hand), *checked symbolically*, *certified*
(computer-assisted, trusted code named), *conditional* (hypothesis named), *numerical evidence*. Scripts are in
`solver/proof/`.

Contents

- [0. Summary](#0-summary)
- [1. The matching radius can be held fixed](#1-the-matching-radius-can-be-held-fixed)
- [2. Lemma L: labels of fast-type solutions on the Stokes line](#2-lemma-l-labels-of-fast-type-solutions-on-the-stokes-line)
- [3. Lemma B5(2) with constants](#3-lemma-b52-with-constants)
- [4. B8's normalization](#4-b8s-normalization)
- [5. The 1/n rate](#5-the-1n-rate)
- [6. The light cone: what Theorem B(1) needs there](#6-the-light-cone-what-theorem-b1-needs-there)
- [7. The outer jump is determined by its label](#7-the-outer-jump-is-determined-by-its-label)
- [8. Lemma P, B7 and Theorem B(1)](#8-lemma-p-b7-and-theorem-b1)
- [9. Discrepancies with the existing notes](#9-discrepancies-with-the-existing-notes)
- [10. What the independent review (P2) should check](#10-what-the-independent-review-p2-should-check)
- [11. Reproduce](#11-reproduce)
- [12. P1L: plan for the light-cone hypotheses](#12-p1l-plan-for-the-light-cone-hypotheses)
- [13. Lemma LC: the solution up to the light cone in the light-cone gauge (certified)](#13-lemma-lc-the-solution-up-to-the-light-cone-in-the-light-cone-gauge-certified)
- [14. Lemma J: the outer jump is determined by its label (certified)](#14-lemma-j-the-outer-jump-is-determined-by-its-label-certified)
- [15. Theorem B(1) (certified, assuming Braaksma's theorem)](#15-theorem-b1-certified-assuming-braaksmas-theorem)
- [16. The exact-flow form of B5(1) at M = 1 (#366)](#16-the-exact-flow-form-of-b51-at-m--1-366)
- [17. The exact flow and continuity (#366)](#17-the-exact-flow-and-continuity-366)

## 0. Summary

**Theorem B(1) is certified for M = 1, assuming Braaksma's theorem (§§15 to 17).** For every n ≥ n₀ = e^{62.5}, exactly
one parameter in Theorem A's box gives a light-cone-gauge solution that is analytic at the light cone, within
e^{41.12}/n of Theorem A's zero; the threshold is chain E7's of [B1_ustar.md](B1_ustar.md). §§2 to 15 are the first
chain, with n₀ = e^{89.75} and e^{67.84}/n; §16 replaces one of its links, the majorant of the outer jump, by the exact
flow, at a larger u* (n₀ = e^{84.60}, e^{62.71}/n), and §17 carries the flow further (n₀ = e^{79.55}, e^{58.29}/n). Two
independent reviews of the first chain ([P2_review.md](P2_review.md), [P2b_review.md](P2b_review.md)) re-implement B7,
Lemma LC and Lemma J; the rest of §10's code is audited or not yet reviewed (C_selection.md §13.1). §16 is reviewed in
[B_chain_review16.md](../notes/B_chain_review16.md), and §17's threshold rests on a second implementation of the flow
([B1_path_review.md](B1_path_review.md), n₀ = e^{79.40}), since 17.6's own run takes one tube constant at the zero's
centre only.

The certified links of the first chain (python-flint; trusted code named in each section):
- *B5(2)* with constants (§§2–3). The label of the outer jump at the fixed point u* = 0.0081 of the Stokes line is
  $`(I + R)S + E`$, S the inner multiplier, with ‖R‖ ≤ 0.353 and |E| ≤ e^{76.94}/n, for every n ≥ e^{73.89} and every
  normalization |c(0) − c^K(0)|₁ ≤ 10⁷n⁻⁵. The new ingredient is lemma L, on fast-type solutions of the inner secant
  equation and their labels.
- *B8's normalization* (§4). B8 and (H8) hold for |c(0) − c^K(0)|₁ ≤ 10⁷n⁻⁵.
- *The 1/n rate* (§5) follows from the fixed evaluation point; S^{(1)} is not needed.
- *Lemma P and B7* (§8). For every n ≥ e^{89.75}, exactly one parameter in Theorem A's box makes the label of the outer
  jump vanish, within e^{67.84}/n of Theorem A's zero.
- *Lemma LC* (§13; P1L (a) and (b)). B8 is continued into the light-cone disc in the exact gauge c(1) = 1, as a
  contraction (θ = 0.74) with constants per band. It gives the light-cone-gauge solution for n ≥ e^{73.89}: unique
  near the formal series, holomorphic in the parameters, C¹ up to x = 1, with gauge offset
  |c(0) − c^K(0)|₁ ≤ 3.59×10⁶n⁻⁵. So (H-LC) and (H-G) hold.
- *Lemma J* (§14; P1L (c)). The jump vanishes if its label does: a contraction (θ = 0.18) in a norm weighted by half
  the fast exponent. So (H-J) holds.

The plan of P1L is §12. Discrepancies with the earlier notes are listed in §9, and the review list for P2 in §10.

## 1. The matching radius can be held fixed

C_selection.md §10.2 and B5_inner.md put the outer edge of the matching domain at $`\lvert u\rvert = \kappa_1/\ln n`$
with κ₁ fixed, and B5(2) evaluates the jump at $`u_* = \kappa_1/\ln n`$. That choice makes the evaluation point move
toward the inner arc as n grows, and it is the only reason for the factor $`n^{1/(2\kappa_1)}(\ln n)^{\dots}`$ in
B5(2)'s error and for the rate $`O(n^{-1+1/(2\kappa_1)})`$ of §13.1 item 5. The certificates allow a fixed point
instead.

**Lemma D′ (proved).** Let Z_B := R′_{n₀}²/n₀ for the certified run of B8 (κ = 0.3, κ₁ = 0.6, ln n₀ = 73.89, so
Z_B = κ₁/(cos κ ln n₀) = 0.0085). Then for every n ≥ n₀ the conclusions of Lemma B8(1) (B8_constants.md §6) hold, with
the same constants h, on the domain

```math
\mathcal D'_n = \{x : \lvert x\rvert^2 \le Z_B\,n,\ 0 \le \arg x \le \pi/4 + \kappa/2\} \setminus \{\lvert x - 1\rvert \lt \delta/2\},
```

and (H8) of B5(1) holds for every n ≥ n₀ with the same δ.

*Proof.* `b8m_bounds.py` uses the outer radius only through ρ_max = (1 + R′)²/n, the upper bound of ρ = (1 + |x|)²/n
on the far region F; every other quantity is a sum of terms c X^a θ^b n^e with e ≤ 0 on region boxes that do not depend
on n, evaluated at n = n₀ (B8_constants.md Lemma D). On 𝒟′_n, ρ ≤ (1 + (Z_B n)^{1/2})²/n, which decreases in n, so
ρ ≤ ρ_max(n₀) on F for every n ≥ n₀. The kernel constants of Lemma K use the domain only through the same bound:
N_F = (1 − 1/n₀)/(ρ_max q_F) is a lower bound of (n − 1)r²/Q_r for r ≥ x_F and any r with (1 + r)²/n ≤ ρ_max, and
|D_r| ≤ r² q_F^{1/2} ≤ n ρ_max q_F^{1/2}; on the region N the cell bounds use n₀ − 1 ≤ n − 1 in the direction that
makes them valid for n ≥ n₀. The (H8) bounds use B8's h and the inner arc |x| = n^γ only. ∎

**Consequence.** B5(1) (certified for the working domain |z| ≤ Z = 0.0085, B5_inner.md §5), B8 and (H8) together give,
for every n ≥ n₀ = e^{73.89}, the bound $`\lvert W_j(z)\rvert \le x_j m_j(z)/n`$ on the matching domain with the *fixed*
outer edge

```math
\mathcal M^+_n = \{z : r_n \le \lvert z\rvert \le Z\cos\kappa,\ 0 \le \arg z \le \pi/2 + \kappa\},\qquad Z\cos\kappa = 0.008120 .
```

The working domain 𝒲⁺_n of B5_inner.md §3 built from this 𝓜⁺_n lies in |z| ≤ Z (B5_inner.md Lemma 4.1), the ε-parts of
B5(1) are monotone in n, and B8 delivers analyticity on 𝒟′_n ⊃ 𝒲⁺_n by Lemma D′. The jump is then evaluated at the
fixed point u* = 0.0081 of the Stokes line, for every n ≥ n₀.

*Confirmation runs* (not needed for the proof): `b8m_scan.py` at κ₁ = 0.85, ln n₀ = 104.68 (the run the queue asked
for; ρ_max is the same 0.0085) and at the fixed-radius parametrization κ₁ = Z cos κ ln n₀ with ln n₀ = 90
(`b8m_scan_K4_k0.85.log`, `b8m_scan_K4_fixedZ.log`); see §3.3.

## 2. Lemma L: labels of fast-type solutions on the Stokes line

*Script: `solver/proof/b5_label.py` (certificate, `b5_label.json`, `b5_label.log`).*

### 2.1 Setting

On the Stokes line z = ξ² > 0 the inner system at ε = 0, in the state (P, Φ, C) of B5_inner.md §1, reads

```math
P' = \frac{\Phi}{2z},\qquad \Phi' = \frac{\Phi}{2z^2} + G^0(z, P, \Phi, C),\qquad C' = \tfrac12[C\hat E_0],\qquad \hat E_0 = \tfrac12[PP],
```

with z G⁰ analytic at z = 0 (`b5_formulas.zG0`). For p in the complex parameter box 𝒦 of B5(1) (§5.1 there), let
Y⁺ be the inner lateral sum (lemma S over 𝒦, as rerun by `b5_bounds.py`) and Y⁻(z; p) = σ(Y⁺(z; p̄)) the lower one
(σ: μ ↦ −μ and complex conjugation). The inner jump ψ = Y⁺ − Y⁻ solves exactly the **secant equation**

```math
\psi_P' = \frac{\psi_\Phi}{2z},\qquad \psi_\Phi' = \frac{\psi_\Phi}{2z^2} + \frac{J_P\psi_P + J_F\psi_\Phi + J_C\psi_C}{z},\qquad \psi_C' = K_P\psi_P + K_C\psi_C,
```

where $`J = \int_0^1 D(zG^0)(Y^- + s\psi)\,ds`$ and K the same for the C-row. These are fixed functions of z. Lemma S's
enclosure of the inner solution contains Y⁺, Y⁻ and the segment between them on the real axis, because its η-ball and
the formal series are σ-symmetric (the weights are symmetrized, lemma6_sector.py). So the Jacobian blocks of
`b5_formulas.jac_blocks`, evaluated on that enclosure, enclose J and K.

**The transport generator.** At z = 0, $`J_F(0) = \mathcal G := [F^2\,\cdot\,] - \tfrac32 - s`$ (s = iμω), a 2 × 2
matrix with eigenvalues ⟨F²⟩ − 3/2 ± i(ω² − A⁴/16)^{1/2} = 1.7313 ± 2.4918i at the zero of Theorem A(M = 1). Write
$`\mathcal G = V\Lambda V^{-1}`$ (columns of V of unit length; V is analytic in p on 𝒦). The fast modes of the jump are
$`e^{-1/(2z)}z^{\mathcal G}`$ in the Φ-component: with $`\mathcal G`$'s real part ⟨F²⟩ − 3/2, not ⟨F²⟩ as B5_inner.md §7
and `b5_threshold.py` assumed (see §3.2).

**The label map.** For a state Y at z on the Stokes line, $`L_z(Y) := e^{1/(2z)}z^{-\mathcal G}Y_\Phi \in \mathbb C^2`$.

### 2.2 Statement

**Lemma L (M = 1; certified).** Let Z_L = 0.0081. For every p ∈ 𝒦:

1. *(Fast-type solutions.)* For every k ∈ ℂ² the secant equation has a solution Ψ(z)k on (0, Z_L] with
   $`L_z(\Psi k) = (I + R(z))k`$, $`R(z) = V\tilde R(z)V^{-1}`$ and

```math
\lVert\tilde R(z)\rVert_\infty \le \varepsilon_L(z) := \exp\Big(\int_0^z g\Big) - 1,\qquad \varepsilon_L(Z_L) \le 0.3527 .
```

   Ψ(z)k is O(e^{−1/(2z)}) in every component as z → 0, and k ↦ Ψk is injective.
2. *(Identification.)* The inner jump is one of them: ψ = Ψ k(p) for a unique k(p) ∈ ℂ², and
   $`k(p) = \lim_{z\to0}L_z(\psi)`$. This k(p) is the Stokes multiplier vector; it is holomorphic in p on 𝒦. For real p,
   σψ = −ψ gives $`k_{-1} = -\overline{k_{+1}}`$, and the one-harmonic selection condition y⁺ ≡ y⁻ of Theorem A(M = 1)
   is k₊₁(p) = 0.

### 2.3 Proof

*Part 1.* Put $`\psi_\Phi = e^{-1/(2z)}Vz^\Lambda\tilde a(z)`$ with ã continuous on (0, Z_L], ã(0⁺) = V⁻¹k, and define
the slow components by integration from 0:

```math
\psi_P(z) = V\tilde p(z),\quad \tilde p(z) = \int_0^z e^{-1/(2t)}t^{\Lambda}\tilde a(t)\,\frac{dt}{2t},\qquad
\psi_C(z) = \int_0^z U_C(z, t)K_P(t)\psi_P(t)\,dt ,
```

with U_C the propagator of $`\psi_C' = K_C\psi_C`$. Then ψ solves the secant equation if and only if

```math
\tilde a' = z^{-\Lambda}\,V^{-1}\frac{J_F - \mathcal G}{z}V\,z^{\Lambda}\,\tilde a + z^{-\Lambda}V^{-1}\,e^{1/(2z)}\,\frac{J_P\psi_P + J_C\psi_C}{z} .
```

Bounds, with |·| the ∞-norm and A(z) = sup over (0, z] of |ã|:
- $`(J_F - \mathcal G)/z`$ is analytic (`b5_label.jf_div`, the identity below), and the entries of
  $`z^{-\Lambda}Mz^{\Lambda}`$ are $`M_{ij}z^{\lambda_j - \lambda_i}`$, of modulus ≤
  $`\lvert M_{ij}\rvert z^{-\delta}`$, δ := max |Re(λ₁ − λ₂)| over 𝒦 (δ ≤ 4.1×10⁻⁵). The first term is at most
  $`\gamma_F z^{-\delta}A`$.
- $`\int_0^z e^{-1/(2t)}t^q\,dt \le 2z^{q+2}e^{-1/(2z)}`$ for q + 2 ≥ 0 (substitute u = 1/t). So
  $`\lvert\tilde p_j(z)\rvert \le A\,e^{-1/(2z)}z^{\mathrm{Re}\lambda_j+1}`$, and the P-term is at most
  $`\gamma_P z^{-\delta}A`$.
- $`\lvert\psi_C(z)\rvert \le 2e^{\kappa_C z}\kappa_P A\,z^{\mu_- + 3}e^{-1/(2z)}`$, μ₋ = min Re λ (for z < 1
  the largest of the $`z^{\mathrm{Re}\lambda_j + 1}`$ is at the smallest Re λ, and K_P mixes the components). With
  $`\lvert z^{-\lambda_i}\rvert \le z^{-\mu_+}`$ the C-term is at most $`2\gamma_C\kappa_P e^{\kappa_C z}z^{2-\delta}A`$
  (the exponents do not cancel; P2 finding F5, effect on $`\int_0^{Z_L}g`$ below 10⁻⁸).

Here γ_F, γ_P, γ_C are suprema of $`\lVert V^{-1}\tfrac{J_F - \mathcal G}{z}V\rVert`$, $`\lVert V^{-1}J_PV\rVert`$,
$`\lVert V^{-1}J_C\rVert`$, and κ_P, κ_C of $`\lVert K_PV\rVert`$, $`\lVert K_C\rVert`$ (∞-norms), over 60 cells of (0,
Z_L] and over 𝒦. So $`\lvert\tilde a'(t)\rvert \le g(t)A(t)`$ with
$`g(t) = t^{-\delta}(\gamma_F + \gamma_P) + 2\gamma_C\kappa_P e^{\kappa_C t}t^{2-\delta}`$. The map ã ↦ V⁻¹k + ∫₀^z
(right-hand side) is a Volterra operator with an integrable kernel bound, so it has a unique fixed point in the bounded
continuous functions, and Grönwall's inequality gives $`A \le \lvert\tilde a(0)\rvert e^{\int g}`$ and
$`\lvert\tilde a(z) - \tilde a(0)\rvert \le \lvert\tilde a(0)\rvert(e^{\int_0^z g} - 1)`$. Finally
$`L_z(\Psi k) = V\tilde a(z)`$. Each component of Ψk carries the factor e^{−1/(2z)}, and ã(0⁺) = V⁻¹k gives injectivity.

The identity used for $`(J_F - \mathcal G)/z`$: with Ct = (C − 1)/z, Ct₂ = (Ct − Ct(0))/z and dQ = 𝒞⁻¹dΦ,

```math
\frac{(J_F - \mathcal G)\,d\Phi}{z} = \tfrac12[Ct[Ct\,d\Phi]] + [Ct_2\,d\Phi] - \tfrac12\big([Ct\,D_2\,dQ] - D_2[Ct\,dQ]\big) + \tfrac12[C\hat E_0\,dQ] ,
```

which follows from jac_blocks' Φ-block, $`\mathcal C - I = z\,[Ct\,\cdot]`$ and
$`\mathcal G = [Ct(0)\,\cdot] - (D_2 + D)/2`$.

*Part 2.* Lemma 6a's flat estimate (A_certify.md §11.5, step 1; `lemma6_sector.flat_estimate`, unchanged), run on
lemma S over 𝒦 at Z_f = 0.004489, gives ‖T₀‖ ≤ 0.1794 < 1 in the weighted norm sup z^{−k_j}|·| (k = 12). Every
solution χ of the secant equation on (0, Z_f] with finite weighted norm satisfies χ = b(β) + T₀χ, where
β = v_χ(Z_f) ∈ ℂ², so χ = (I − T₀)⁻¹b(β): this space has dimension at most 2. It contains every Ψk (exponentially
small), and k ↦ Ψk is injective, so it is exactly {Ψk}. The jump ψ = η⁺ − σ(η⁺(p̄)) lies in it (lemma S's ball),
so ψ = Ψk on (0, Z_f], and on (0, Z_L] by uniqueness for the linear equation. The limit formula follows from part 1;
holomorphy in p from that of ψ and of 𝒢. For real p, σψ = −ψ and σ commutes with $`z^{\mathcal G}`$ (𝒢 is
σ-symmetric for real p), so $`k_{-1} = -\overline{k_{+1}}`$. y⁺ ≡ y⁻ ⇔ ψ ≡ 0 ⇔ k = 0 ⇔ k₊₁ = 0. ∎

### 2.4 Numbers and checks

`b5_label.py` (python-flint, 192 bits; lemma S at 320; 1 s): lemma S contraction 0.9519; flat estimate 0.1794;
‖V‖ ≤ 1.243, ‖V⁻¹‖ ≤ 1.481; sups γ_F ≤ 21.33, γ_P ≤ 16.21, γ_C ≤ 42.56, κ_P ≤ 2.544, κ_C ≤ 6.463;
$`\int_0^{Z_L}g \le 0.3021`$, ε_L(Z_L) ≤ 0.3527.

| check | result | mutation → result |
|---|---|---|
| identity for (J_F − 𝒢)/z vs jac_blocks at random complex states (mpmath, 50 digits) | 9.9×10⁻⁴⁹ | [Ct₂ ·] term dropped → 0.72, caught |
| certified ε_L(z) vs the label variation of a double-precision integration of the linearized inner system (from z₀ = 10⁻⁴, not rigorous) | 0.054 ≤ 0.353 at z = 0.0081 (every z checked) | every coupling enclosure × 0.01 → bound 0.0035 < 0.054, caught |

The enclosures of the inner solution and of the Jacobian blocks on cells are those of `b5_bounds.py`, whose point
containment checks (`b5_bounds.py check`) cover them.

## 3. Lemma B5(2) with constants

*Script: `solver/proof/b5_jump.py` (`b5_jump.json`, `b5_jump.log`).*

### 3.1 Statement

Let Ψ_out = Y⁺_out − Y⁻_out be the outer jump on the Stokes line, in the inner variables (P, Φ, C, ϑ) of B5_inner.md
§1, Y⁻_out(z; p) = σ(Y⁺_out(z; p̄)), and u* = 0.0081.

**Lemma B5(2) (M = 1; certified, conditional only on what B5(1), B8 and (H8) assume).** For every n ≥ n₀ = e^{73.89}
and every p ∈ 𝒦,

```math
V^{-1}L_{u_*}(\Psi_{\rm out}) = (I + \tilde R)\,V^{-1}k(p) + \tilde E,\qquad \lVert\tilde R\rVert_\infty \le 0.3527,\qquad \lvert\tilde E\rvert_\infty \le \frac{C_E}{n},\quad C_E = e^{76.916} .
```

This is for B8's gauge c(0) = c^K(0). For every normalization c(0) = c^K(0) + d with $`\lvert d\rvert_1 \le 10^7n^{-5}`$
(§4) the same holds with C_E = e^{76.942} (`b5_jump_d0_1e7.json`); for |d|₁ ≤ 10⁶n⁻⁵, C_E = e^{76.918}.

R̃ and Ẽ are holomorphic in p on 𝒦. For real p with |p − x̂| ≤ 10⁻⁶ (componentwise), Cauchy's estimate on the polydisc
of radius 10⁻⁶ gives $`\lvert\partial_j\tilde E\rvert \le 10^6C_E/n`$ and
$`\lVert\partial_j\tilde R\rVert \le 10^6\cdot0.3527`$.

In the form of C_selection.md §10.3: the label of the outer jump at u* is $`S + R_n`$ with S = k(p) the inner
multiplier, $`R_n = R(u_*)S + E`$; the first part is multiplicative (it vanishes with S and changes the Jacobian of S by
at most a factor 1 ± 0.353 in the eigen-coordinates), the second additive and O(1/n).

### 3.2 Proof

$`L_{u_*}(\Psi_{\rm out}) = L_{u_*}(\psi_{\rm in}) + L_{u_*}(W^+ - W^-)`$, with W^± = Y^±_out − Z^±_in, and
$`L_{u_*}(\psi_{\rm in}) = (I + R(u_*))k`$ by lemma L. B5(1) (with §1) bounds
$`\lvert W^+_{\Phi,\mu}(u_*)\rvert \le x_{\Phi,\mu}u_*/n`$ on the Stokes segment of 𝒲⁺_n, and by reflection
$`\lvert W^-_{\Phi,\mu}\rvert \le x_{\Phi,-\mu}u_*/n`$. In eigen-coordinates
$`V^{-1}L_{u_*}(Y) = e^{1/(2u_*)}u_*^{-\Lambda}V^{-1}Y_\Phi`$ and $`\lvert u_*^{-\lambda_i}\rvert \le u_*^{-\mu_+}`$, μ₊
= max Re λ (u* < 1, so the largest Re λ gives the largest factor; P2 finding F6). So

```math
\lvert\tilde E\rvert_\infty \le \frac{e^{1/(2u_*)}\,u_*^{1-\mu_+}\,\lVert V^{-1}\rVert_\infty\,(x_{\Phi,-1} + x_{\Phi,+1})}{n} .
```

x_Φ is the B5(1) super-solution for the (H8) data certified by B8, δ = (8.3×10⁻⁵, 79.04, 3.232, 6.464), by
superposition of the certified super-solutions (B5_inner.md §5.2): x_Φ = (39861, 38849) for μ = (−1, +1). With
e^{1/(2u*)} = e^{61.728}, $`u_*^{1-\mu_+}`$ = 33.84 and ‖V⁻¹‖ ≤ 1.481, C_E = 2.54×10³³ = e^{76.916}. ∎

**Correction to B5_inner.md §7 and `b5_threshold.py`.** Their model of the relative error,
$`x_\Phi n^{-1+1/(2\kappa_1)}(\ln n/\kappa_1)^{\langle F^2\rangle}`$, has two inaccuracies:
- the fast mode of the Φ-component is $`e^{-1/(2z)}z^{\mathcal G}`$ with Re 𝒢 = ⟨F²⟩ − 3/2 = 1.73, not ⟨F²⟩ = 3.23;
- the bound on W_Φ carries the weight m_Φ = |z|, a further factor u*.

Together these make the true error smaller by about $`u_*^{5/2}`$, i.e. 10⁻⁵·⁰ at u* = 0.008. The estimate's margin 10⁻⁷
was also not derived from the implicit function theorem; §8 replaces it.

### 3.3 Numbers

| ln n | 73.89 | 80 | 85 | 90 | 95 | 100 | 105 |
|---|---|---|---|---|---|---|---|
| bound on \|Ẽ\| | 21 | 4.6×10⁻² | 3.1×10⁻⁴ | 2.1×10⁻⁶ | 1.4×10⁻⁸ | 9.4×10⁻¹¹ | 6.3×10⁻¹³ |

Check: the superposition of the certified super-solutions reproduces the super-solution certified directly for the
reference data to 3.1×10⁻³ (dropping the forcing term gives 0.30, `--mutate=sum`, caught).

## 4. B8's normalization

*Scripts: `b8m_bounds.py --d0=...` (new option), `b8m_scan.py`, `b8m_h8.py`; logs `b8m_scan_K4_d0.log`,
`b8m_h8_K4_L73.89_d0_1e6.log`, `b8m_h8_K4_L73.89_d0_1e7.log`.*

B8 was certified in the gauge c(0) = c^K(0). B8_constants.md §8.4 proves by hand that the bootstrap is unchanged for
c(0) = c^K(0) + d with $`\lvert d\rvert_1 \le d_0n^{-K-1}`$, except that R_V(0) = [d·2F] and R_c(0) = d enter the slow
integrals: P_V and P_c increase by $`\lvert 2F\rvert_1d_0 \le 4\max_\mu\lvert F_\mu\rvert\,d_0`$ and d₀, since
ρ^{K+1} ≥ n^{−K−1} everywhere. `b8m_bounds.py --d0` adds exactly these two terms.

**Result (certified; K = 4, κ = 0.3, κ₁ = 0.6, ln n₀ = 73.89, B5(1)'s box):**

| d₀ | closes | h = (h_V, h_S, h_β, h_c) | P(h)/h | (H8): δ = (δ_P, δ_Φ, δ_C, δ_ϑ) |
|---|---|---|---|---|
| 0 (certified before) | yes | (2.41×10⁶, 6.27×10⁶, 6.17×10⁵, 1.67×10⁵) | ≤ 0.990 | (8.3×10⁻⁵, 79.04, 3.232, 6.464) |
| 10⁵ | yes | (3.00×10⁶, 6.58×10⁶, 6.72×10⁵, 2.80×10⁵) | ≤ 0.983 | not run |
| 10⁶ | yes | (1.07×10⁷, 1.45×10⁷, 1.45×10⁶, 1.37×10⁶) | ≤ 0.988 | (8.3×10⁻⁵, 82.18, 3.232, 6.464) |
| 10⁷ | yes | (9.71×10⁷, 1.20×10⁸, 1.13×10⁷, 1.28×10⁷) | ≤ 0.989 | (8.3×10⁻⁵, 122.31, 3.232, 6.464) |
| 10⁸ | no (c lower bound lost) | | | |

So B8(1) and (H8) hold for every normalization $`\lvert c(0) - c^K(0)\rvert_1 \le 10^7n^{-5}`$, n ≥ e^{73.89}, with δ ≤
δ_ref.

**What this does and does not settle.** The run is what §13.1 item 4 asked for. It does not show that the exact
light-cone gauge c(1) = 1 lies in that range, and nothing in B8_constants.md or C_selection.md shows it either: c(1) is
the value at the light cone, inside the disc |x − 1| < δ/2 that B8 excludes, so it needs control of the solution there
(§6). As a formal estimate (numerical evidence, `b8m_formal.formal`): the gauge that makes c(1) = 1 order by order
differs from c^K(0) by $`\sum_{k\ge5}\varepsilon^kc_k(0)`$ with $`\lvert c_5(0)\rvert_1 = 1.227\times10^5`$, and the
next coefficients grow by about 12–13 per order ($`\lvert c_6(0)\rvert_1 = 1.52\times10^6`$,
$`\lvert c_7(0)\rvert_1 = 1.95\times10^7`$), so for n ≥ e^{73.89} the expected offset is about 1.23×10⁵ n⁻⁵, a factor 8
inside d₀ = 10⁶.

## 5. The 1/n rate

§13.1 item 5 said that without the refinement by S^{(1)} the branch converges like
$`O(n^{-1+1/(2\kappa_1)}(\ln n)^{3.23})`$. That rate comes only from evaluating the jump at $`u_* = \kappa_1/\ln n`$.
With the fixed u* = 0.0081 of §1, B5(2) (§3) gives an additive error $`\lvert\tilde E\rvert \le C_E/n`$ and a C¹ bound
$`10^6C_E/n`$, uniformly on the box, for every n ≥ e^{73.89}. The implicit function theorem (§8) then gives
$`\lvert(A_n, \omega_n) - (A_*, \omega_*)\rvert \le C_7/n`$ with an explicit C₇. So the O(1/n) rate of Theorem B needs
no S^{(1)}.

What S^{(1)} would add: the coefficient of 1/n. Replacing Z_in by Z_in + n⁻¹Z^{(1)} in B5(1) makes the forcing of the
W-system O(n⁻²), and the jump becomes $`S + n^{-1}S^{(1)} + O(e^{1/(2u_*)}n^{-2})`$, so
$`(A_n, \omega_n) = (A_*, \omega_*) - n^{-1}DS^{-1}S^{(1)} + O(n^{-2})`$. It would also lower n₀, since C_E = e^{76.9}
is dominated by e^{1/(2u*)} times the O(1/n) data of (H8), which Z^{(1)} absorbs. That needs Z^{(1)} as a certified
lateral solution of the linearized inner problem with forcing (a lemma-S-type fixed point for an inhomogeneous linear
problem, then its own validated integration for S^{(1)}). It was not attempted: it is not needed for Theorem B(1) as
stated.

## 6. The light cone: what Theorem B(1) needs there

Items 4 and 5 of the queue asked for B6's block-diagonalization with constants and for the transport of the jump along
x > 1. Working them through shows that the chain needs something different, and harder, than either. This section
states it.

**What the chain uses.** Theorem B(1) is about solutions *analytic at the light cone*. The certified links (B8, B5(1),
B5(2), lemma L, lemma P, B7) all concern the centre-regular solution on the sector 𝒟′_n, which excludes the disc
|x − 1| < δ/2, and its outer jump $`\Psi_{\rm out} = Y^+ - Y^-`$ on the Stokes segment, Y^± the continuations around that
disc through the upper and lower half planes. To connect them one needs:

**(E)** *For n ≥ n₀ and real p in the box, the solution in the light-cone gauge is analytic at x = 1 if and only if
Ψ_out ≡ 0 on the Stokes segment.*

*(H-LC), (H-G) and (H-J) were open when this section was written; §§13–14 prove them for M = 1.*

**Hypothesis (H-LC).** For n ≥ n₀ and real p in Theorem A's box, the centre-regular solution in the light-cone
gauge (H-G below):
1. continues analytically from (0, 1 − δ/2] to the real segment (0, 1) and to the open half-discs
   $`H^\pm = \{0 \lt \lvert x - 1\rvert \lt \delta/2,\ \pm\mathrm{Im}\,x \gt 0\}`$, and is bounded there;
2. has continuations Y^± that are C¹ up to x = 1 from within $`\overline{H^\pm}`$, with the same value and derivative at
   x = 1, so that $`\lvert\Psi_{\rm out}(x)\rvert \le C(x - 1)`$ on (1, 1 + δ/2).

**Hypothesis (H-G).** There is a normalization c(0) = c^K(0) + d with $`\lvert d\rvert_1 \le 10^7n^{-5}`$ (the range
in which B8 and (H8) are certified, §4) for which c(x) → 1 as x → 1⁻ on every harmonic.

*Proof of (E) given (H-LC).* (⇐) If Ψ_out ≡ 0, put Y = Y⁺ on H⁺ and Y = Y⁻ on H⁻. Both continue the real solution across
(1 − δ/2, 1) and agree across (1, 1 + δ/2), so Y is holomorphic on the punctured disc; it is bounded by (H-LC)(1), so x
= 1 is a removable singularity. (⇒) If Y is analytic on |x − 1| < r, then on H⁺ ∩ {|x − 1| < r} it coincides with the
continuation into H⁺ (both continue the real solution from (1 − r, 1)). The region 𝒟′_n ∪ H⁺ is simply connected and Y
is analytic on it (B8 and (H-LC)(1)), so the continuation around the arc and the one through H⁺ agree on (1, 1 + r): Y⁺
= Y there, and likewise Y⁻ = Y. So Ψ_out = 0 on (1, 1 + r), and on the whole Stokes segment by uniqueness for the ODE,
which is regular there (B8's lower bounds on D). ∎

**Why B6′ and B8 do not give (H-LC).**
- *B8* excludes the disc |x − 1| < δ/2. Its remainder system (B8_constants.md §4) contains $`D^{-1}`$, which is
  O(1/(x − 1)) at the light cone. In the exact equation $`xDS' = AS - x^2BV`$ the combination
  $`D^{-1}(AS - x^2BV) = xS'`$ is bounded for a solution regular at x = 1, but B8's bound algebra estimates the two
  terms separately (`G1` and `W2` in `b8m_bounds.improve` use `iD`), and its lower bound on D vanishes at x = 1. In the
  B8 gauge the singular points x_± (where x is an eigenvalue of C(x)) also move off x = 1, by
  $`O(\lvert R_c(1)\rvert)`$.
- *B6′* (C_selection.md §12) is a Volterra bound for the *linearized* system along a background that is assumed
  analytic up to x = 1. It does not control the nonlinear solution itself, and the block-diagonalization it relies on
  is not written. With (H-LC) in hand, B6′ would only be needed for the light-cone *coefficient* (the factor
  κ_{n,μ}), which Theorem B(1) does not need (§8.4).

**Closest tools.** For the linear part, Olver's error-controlled Liouville–Green approximation up to a regular singular
point (*Asymptotics and Special Functions*, Ch. 10–12); C_selection.md §12's Volterra bound is of this type. For the
nonlinear statement, a bootstrap of B8's kind on H⁺ with three changes: the fast kernel near x = 1 is
$`\lvert(x-1)/(s-1)\rvert^{(n-1)/2}`$ along progressive paths (B8.1's paths reach H⁺ and keep Re Φ monotone); the
remainder system is rewritten so that $`D^{-1}(AS - x^2BV)`$ enters as $`xS'`$; and the gauge is imposed by integrating
R_c from x = 1 (a contraction mapping rather than a continuation in |x|). The analogous step in the rigorous finger
selection proofs is Xie and Tanveer's treatment near the finger tip (Xie, arXiv:1610.00076, as summarized in
C_selection.md §2); those papers were not read for this note.

**Done in §13** (Lemma LC), by the bootstrap route described above with the gauge imposed at x = 1 and a
contraction in place of B8's continuation argument.

## 7. The outer jump is determined by its label

**Hypothesis (H-J)** (proved for M = 1 in §14). For n ≥ n₀ and real p in the box: if $`L_{u_*}(\Psi_{\rm out}) = 0`$
then Ψ_out ≡ 0 on the Stokes segment.

This is what C_selection.md §10.3's "both jumps are fast-type" asserted for the outer jump (now corrected there). For
the inner jump the corresponding statement is proved (lemma L, §2.2): the solutions of the inner secant equation that
are flat at z = 0 form a two-dimensional space on which $`L_z`$ is injective. For the outer jump nothing certified so
far sees its exponential smallness: B5(1) bounds W^± separately by O(1/n), and B8's remainder bounds are polynomial.

*Route.* An outer analogue of lemma 6a's flat estimate on the Stokes segment (1, √(n u*)]: for a solution v of the
outer secant equation that tends to 0 as x → 1⁺, write v = b + T₀v, with the fast components integrated backward from
x* = √(n u*) (the kernel $`e^{-n(w(s) - w(x))}`$, w = −½ ln(1 − x⁻²), is at most 1 for s ≤ x) and the slow ones
forward from x = 1⁺ with zero boundary values; then ‖T₀‖ < 1 in a norm weighted by the fast mode gives v = 0 when its
fast part at x* vanishes. Its inputs are B8's bounds on [1 + δ/2, √(nZ)], lemma L's inner bounds near x*, and (H-LC)
near x = 1 (for v = Ψ_out to tend to 0 there). So (H-J) rests on (H-LC).

**Where the transport of the jump (queue item 5) stands.** Conclusions (2) and (3) of Theorem B(1) do not need the
transport of the jump along x > 1 with error control, nor the factor κ_{n,μ}: once the selection function is
$`L_{u_*}(\Psi_{\rm out})`$, the chain is (E) + (H-J) + B5(2) + B7. Conclusion (1) in the form
"$`C_{n,\mu} = \kappa_{n,\mu}[S_\mu + R]`$" (the Frobenius coefficient at the light cone) would need it, together with
B6 for the nonlinear solution; Theorem B(1) is restated in §8.4 without it.

## 8. Lemma P, B7 and Theorem B(1)

*Scripts: `solver/proof/b7_adjoint.py` (Lemma P), `solver/proof/b7_ift.py` (B7). Outputs `b7_box.json`,
`b7_adjoint.json`, `b7_ift.json`, logs `b7_box.log`, `b7_adjoint.log`, `b7_ift.log`, `b7_checks.log`.*

### 8.1 Why a further link is needed

B7 needs the Jacobian of the multiplier S = k₊₁ (the quantity B5(2) delivers), but Theorem A(M = 1) certifies the
Jacobian of a different function: the D-component of the jump at ξ = 0.3, $`J_D(p) = \psi_{D,+1}(0.3; p)`$. Lemma 6a
gives J_D = 0 ⇔ k = 0, a qualitative statement. The quantitative link is a forward propagation of fast-type solutions
from small z up to ξ = 0.3, over which the fast mode grows by about e^{56}. The notes did not list it.

### 8.2 Lemma P (certified)

Let $`X_{\mathbb C} = \hat x + [-1.1\times10^{-8}, 1.1\times10^{-8}]^2 + i[-10^{-8}, 10^{-8}]^2`$ in (A, ω/ω∞), a
complex box containing a polydisc of radius 10⁻⁸ around every point of Theorem A's box X = x̂ ± 10⁻⁹, and contained in
B5(1)'s box 𝒦.

**Lemma P.** For every p ∈ X_ℂ, $`J_D(p) = \chi(p)^T\psi(0.09; p)`$ in the variables (D, S, C) of `validated_int.py`,
where χ(p) is holomorphic and lies in the enclosure of `b7_adjoint.json` (entries about 10²⁵,
relative radius 1.95×10⁻⁴).

*Proof.* The backward run starts from the hull of {y⁺(0.3; p), y⁻(0.3; p) : p ∈ X_ℂ} (the lower-path run over X_ℂ,
`b7_adjoint.py box`, state radius 8.3×10⁻⁹; y⁻ = σ(y⁺(p̄)) and X_ℂ is conjugation-invariant) and integrates along the
real axis from 0.3 to 0.09 with validated_int's QR-Lohner integrator (196 steps). At step k the Lohner set X_k is a
parallelepiped containing y^±(ξ_k; p) and the segment between them, and the integrator encloses the step Jacobian over
X_k in an interval matrix J_k. By the mean value theorem in integral form, $`\psi(\xi_{k+1}) = \bar B_k\psi(\xi_k)`$
with $`\bar B_k = \int_0^1 D\Phi_k(y^- + s\psi)\,ds \in J_k`$ (dynamic 7 × 7 block; y⁺ and y⁻ carry the same
parameters). So $`J_D = e^T\bar B_0^{-1}\cdots\bar B_{K-1}^{-1}\psi(0.09)`$ and
$`\chi_{k+1} = \bar B_k^{-T}\chi_k \in J_k^{-T}\chi_k`$, χ₀ = e_{D,+1}, carried as a QR-Lohner set. The backward steps
shrink the fast modes of ψ, so χ grows in the dual fast direction, where the QR-Lohner representation keeps relative
accuracy. χ is holomorphic in p because every B̄_k is. ∎

**With lemma L.** At ξ = 0.09, z = u* = 0.0081, lemma L gives ψ in terms of S̃ = V⁻¹k:
$`\psi_\Phi = e^{-1/(2u_*)}Vu_*^{\Lambda}(I + \tilde R)\tilde S`$, and the slow components ψ_P, ψ_C bounded by lemma L's
estimates. With D = ξP, S = zQ and $`\psi_S = u_*\mathcal C^{-1}(\psi_\Phi + D\psi_P - [\psi_C Q^-])`$ this gives

```math
J_D(p) = \tilde\ell(p)\,\tilde S(p),\qquad \tilde\ell = \tilde\ell_0(I + \tilde R) + \tilde\ell_{\rm rest},\qquad \tilde\ell_0 = u_*e^{-1/(2u_*)}\chi_S^T\mathcal C^{-1}Vu_*^{\Lambda},
```

with $`\sup_{X_{\mathbb C}}\lVert\tilde\ell\rVert_1 \le 1.626\times10^{-6}`$ (ℓ̃₀ part 1.139×10⁻⁶, remainder 8.4×10⁻⁸),
and by Cauchy $`\lvert\partial_j\tilde\ell\rvert \le 162.6`$ on X (`b7_ift.ell_bound`).

**Checks.** χ at the box centre agrees with an independent double-precision forward integration of the variational
equation along y⁺ (`b7_adjoint.py check`): every entry lies in its ball (relative agreement about 10⁻⁸). Mutation:
$`J_k^{-1}`$ in place of $`J_k^{-T}`$ (`--mutate=transpose`) gives a relative excess of 5.6, caught.

### 8.3 B7 (certified, given the lemmas)

With F(p) := J_D(p) + Q(p), $`Q := \tilde\ell(I + \tilde R)^{-1}\tilde E`$, and real p ∈ X:

1. *Zeros of the selection condition are zeros of F.* If L_{u*}(Ψ_out) = 0, B5(2) gives
   $`\tilde S = -(I + \tilde R)^{-1}\tilde E`$, so $`J_D = \tilde\ell\tilde S = -Q`$.
2. *F has exactly one zero p_n in X* by Krawczyk's test with Theorem A's data: J_D(x̂) (point run) and the interval
   Jacobian J(X) over X (box run, `lemma6_path_box_1e-9.json`), widened by bounds on DQ from the product rule
   ($`\lvert D\tilde\ell\rvert`$ by Lemma P, $`\lVert D\tilde R\rVert \le 0.353\times10^6`$,
   $`\lvert D\tilde E\rvert \le 10^6C_E/n`$, B5(2)). Its zero satisfies
   $`\lvert p_n - p_*\rvert_\infty \le \lVert J(X)^{-1}\rVert\,\sup\lvert Q\rvert`$, with ‖J(X)⁻¹‖ ≤ 44.4.
3. *Existence.* The homotopy $`g_t = [V((I + t\tilde R)\tilde S + t\tilde E)]_{+1}`$ runs from g₀ = k₊₁ = S to g₁ =
   [L_{u*}(Ψ_out)]₊₁. S has exactly one zero in X, at p*, and it is simple: S = 0 ⇔ J_D = 0 (lemma L and lemma 6a), and
   DJ_D(p*) = ℓ(p*)DS(p*) with DJ_D(p*) invertible, so DS(p*) is injective. So deg(g₀, X, 0) = ±1. On ∂X,
   $`\lvert g_t\rvert \ge (1 - \lVert R\rVert)\lvert k_{+1}\rvert - \lVert V\rVert\lvert\tilde E\rvert`$ with ‖R‖ ≤
   ‖V‖‖V⁻¹‖ε_L = 0.649 (harmonic coordinates), and
   $`\lvert k_{+1}\rvert = \lvert k\rvert_\infty \ge \lvert J_D\rvert/(\lVert\tilde\ell\rVert\,\lVert V^{-1}\rVert)`$
   with min_{∂X}|J_D| ≥ 2.63×10⁻¹¹ (from J_D(x̂) + J(X)(p − x̂) on 160 boundary segments). When this is positive, g₁ has
   a zero in X; for real p, L_{u*}(Ψ_out) is antisymmetric, so it vanishes there.

**Result** (`b7_ift.log`, with B5(2) for the (H8) data of d₀ = 10⁷, so for every normalization |d|₁ ≤ 10⁷n⁻⁵):

| ln n | 86 | 88 | 89 | 89.75 | 90 | 92 | 95 |
|---|---|---|---|---|---|---|---|
| Krawczyk | fails | fails | passes | passes | passes | passes | passes |
| degree condition | fails | fails | fails | passes | passes | passes | passes |
| bound on \|p_n − p*\|_∞ | | | 6.4×10⁻¹⁰ | 3.0×10⁻¹⁰ | 2.4×10⁻¹⁰ | 3.2×10⁻¹¹ | 1.6×10⁻¹² |

The scan runs over ln n ∈ [74, 110] in steps of 0.25. n enters only through |Ẽ| ≤ C_E/n: the Krawczyk test is
inclusion-monotone in the widths |Q|, |DQ| (both increasing in C_E/n), and the degree condition is monotone in C_E/n, so
passing at n₀ gives every n ≥ n₀ (the script also checks that every later row of the scan passes). So for every n ≥
n₀ = e^{89.75} exactly one p_n ∈ X satisfies L_{u*}(Ψ_out) = 0, and $`\lvert p_n - p_*\rvert_\infty \le C_7/n`$ with
C₇ = 2.90×10²⁹ = e^{67.84}. With B5(2) for the data of d₀ = 0 and 10⁶ the threshold is the same and
C₇ = 2.8265×10²⁹ and 2.8318×10²⁹, both below e^{67.82} (`b7_ift_d0_0.log`, `b7_ift_d0_1e6.log`). Mutation: J_D(x̂)
shifted by 5×10⁻¹¹ (a wrong input that moves the zero of J_D out of X) fails at every n of the scan (`--mutate=JD`),
caught.

### 8.4 Theorem B(1)

*Superseded by §15: (H-LC), (H-G) and (H-J) are now proved for M = 1. The threshold below is the first chain's; the
certified one is e^{62.5} (§0).*

**Theorem B(1) (M = 1; conditional on (H-LC), (H-G), (H-J) and on Braaksma's theorem).** For every n ≥ n₀ = e^{89.75} (D
= n + 2) there is exactly one p_n = (A_n, ω_n/ω∞) in Theorem A's box X = x̂ ± 10⁻⁹ for which the centre-regular solution
of the one-harmonic model with profile A_n sin θ, frequency ω_n and the light-cone gauge is analytic at the light cone,
and $`\lvert p_n - p_*\rvert_\infty \le e^{67.84}/n`$. In particular, every such sequence converges to the zero p* of
Theorem A(M = 1) at the rate 1/n.

*Proof.* (E) of §6 (from (H-LC), (H-G)) and (H-J) make "analytic at the light cone" equivalent to L_{u*}(Ψ_out) = 0;
§8.3 does the rest. (H-G) must supply the gauge as c(0) = c^K(0) + d(p) with d holomorphic on B5(1)'s complex box and
$`\lvert d\rvert_1 \le 10^7n^{-5}`$, the range in which B8, (H8), B5(1) and B5(2) are certified (§4). ∎

What is certified without the hypotheses: for every n ≥ e^{89.75} and every normalization c(0) = c^K(0) + d(p) as above,
exactly one p ∈ X makes the label of the outer jump at u* = 0.0081 vanish, within e^{67.84}/n of p*.

Relative to Theorem B(M) of C_selection.md §6: conclusion (2) is the statement above; conclusion (3) (a limit of
selected parameters is a zero of S) holds for limits in X; conclusion (1) in the form "the light-cone coefficient is
κ_{n,μ}[S_μ + R]" is replaced by "the label of the outer jump at u* is (I + R)S + E", which is what (2) and (3) use.

## 9. Discrepancies with the existing notes

Reported, and corrected only in C_selection.md §10.3, §10.4, §11, §13 (the canonical status, as asked) and in
annotations to B5_inner.md and `b5_threshold.py`:

1. **The outer jump was asserted to be fast-type** (C_selection.md §10.3, "Both jumps are fast-type"): unproved; now
   hypothesis (H-J), resting on the light cone (H-LC).
2. **`b5_threshold.py`'s error model** used the exponent ⟨F²⟩ = 3.23 for the fast mode, where the Φ-component's is
   Re 𝒢 = ⟨F²⟩ − 3/2 = 1.73, and omitted the weight m_Φ = |z|: its estimates (ln n ≳ 285, ≳ 104.7) are about 10⁵ too
   pessimistic in the error, and its margin 10⁻⁷ was not derived from the implicit function theorem.
3. **The moving evaluation point** κ₁/ln n is unnecessary (Lemma D′): the certificates already cover a fixed u*, which
   gives the O(1/n) rate without S^{(1)} (§13.1 item 5 is resolved this way, not by S^{(1)}).
4. **B8's normalization** (§13.1 item 4): the run of §8.4's extension does not settle the exact light-cone gauge, which
   needs the solution at x = 1; that is (H-G).
5. **B6** was described as "proved up to a routine block-diagonalization". The chain needs control of the nonlinear
   solution near x = 1, (H-LC), which B6′ (linear) does not give; and B6's light-cone coefficient is not needed.
6. **B7** needed a link the notes did not list, from Theorem A's Jacobian of J_D(0.3) to the Jacobian of the multiplier:
   Lemma P (§8.2).
7. **notes/PROOF_QUEUE.md, P7 row** quotes "certified threshold n ≥ e^{62}–e^{74}, estimated ln n ≳ 105–285" for
   Theorem B(1). The chain's threshold is now n₀ = e^{89.75} (§15). That row is left to the coordinator.
8. **B8's gauge statement.** C_selection.md §11 and B8_constants.md call c(0) = c^K(0) "the light-cone gauge up to
   O(n⁻⁵)". This is true (§13: |d| ≤ 3.59×10⁶n⁻⁵), but the notes gave no proof, and the formal argument alone does not
   give it.
9. **The S-mode at the light cone is attracting toward x = 1** (|E(x, s)| ≤ (|x − 1|/|s − 1|)^{N_L}, N_L ≈ n/2). In the
   exact gauge the light cone helps the estimates rather than obstructing them. The notes treated it through the
   linear B6/B6′ (C_selection.md §12), which are not needed.

## 10. What the independent review (P2) should check

New certificate code and the claims it carries. P2 ([P2_review.md](P2_review.md)) and P2b
([P2b_review.md](P2b_review.md)) re-implemented B7, Lemma LC and Lemma J and audited lemma L, B5(2) and Lemma P. (H8),
B5(1) and B8 beyond `--d0` are confirmed by independent computations ([notes/P2_remaining.md](../notes/P2_remaining.md)
§§5–7). P2 also read the hand proofs below: Lemmas LC, J, P and L, B5(2) and §15 hold (P2_review.md 2).

| file | claim | shares machinery with |
|---|---|---|
| `b5_label.py` | lemma L (L1): the Volterra/Grönwall bound ε_L(0.0081) ≤ 0.3527; the identity for (J_F − 𝒢)/z (`jf_div`); the 2 × 2 eigen-decomposition over 𝒦 (`eigen`); (L2) via `lemma6_sector.flat_estimate` on lemma S over 𝒦 | `b5_bounds.py` (inner enclosures on cells), `b5_formulas.py` (Jacobian blocks), `lemma6_sector.py`, `fixed_point.py` |
| `b5_jump.py` | B5(2): C_E = e^{76.942} (d₀ = 10⁷ data), the superposition of B5(1)'s super-solutions | the B5(1) certificate JSON, the (H8) logs |
| `b8m_bounds.py --d0` | the two added terms of B8_constants.md §8.4 | B8 (unchanged otherwise) |
| `b8m_lc.py` | Lemma LC: the closure with constants per band and the region L (`build_L`: the bounded forms of §13.3; `kernel_lc`: N_L; the S-, c- and d-formulas on L in `evaluate`); the Lipschitz matrix (`lipschitz`: ball-mode secants per candidate, the sum hypotheses on the ray parts, the perturbation of the derivative bounds through `CONTAINS`, the floor of the entries) and the Perron check (`contraction_check`) | `b8m_bounds.py` (`known`, the atoms), `b8_alg.py` (the up/lo functions are swapped for ball-mode versions; `b8_alg` itself is unchanged) |
| `b8m_lcj.py` | Lemma J: the forward differentiation `DQ` (the secant coefficients, inverses with frozen lower bounds, the v_c′ pseudo-component on L), the gain matrix Γ and its derivation (§14), the endpoint at x* | `b8m_lc.py`, `b8m_bounds.py` |
| `b7_adjoint.py` | Lemma P: `start_data_c` (fixed_point.start_data for complex boxes), `AdjLohner.step` (validated_int's step plus the adjoint block), the secant argument B̄_k ∈ J_k | `validated_int.py`, `fixed_point.py`, `lemma6_common.py` |
| `b7_ift.py` | B7: `ell_bound` (the pairing and its remainder terms), the Krawczyk assembly, `min_bd_JD`, the degree condition | Theorem A's saved runs |

Hand proofs to check:
- Lemma D′ (§1), including that `b8m_bounds.py` uses the outer radius only through ρ_max;
- lemma L's proof (§2.3);
- B5(2) (§3.2);
- (E) given (H-LC) (§6);
- Lemma P (§8.2);
- the B7 logic and the degree argument (§8.3);
- Lemma LC (§13): the fixed-point formulation, the bounded forms near x = 1, the L kernel, the majorant-derivative
  argument for the Lipschitz matrix, and the double-sector symmetry;
- Lemma J (§14): the secant system, the label endpoint, the gain matrix, and the a priori argument.
A second implementation of lemma L's bound (for example a validated integration of the label equation) and of the
adjoint (for example a forward Lohner run of the variational equation in the growing direction, or CAPD) would be the
natural independent checks.

## 11. Reproduce

In `solver/proof/` (times on the shared 2-core machine under load):

```
python3 b5_label.py --json=b5_label.json            # lemma L, ~2 s (b5_label.log)
python3 b5_label.py check                           # formula + numerical label variation (b5_label_check.log)
python3 b5_label.py check --mutate=Ct2              # must be caught (also --mutate=scale; b5_label_mutations.log)
python3 b5_jump.py --json=b5_jump.json              # B5(2), d0 = 0 data (b5_jump.log)
python3 b5_jump.py --mutate=sum                     # must be caught
python3 b8m_scan.py 4 73.89 --d0=1e7 --rA=2e-6 --rW=2e-6 --log=b8m_scan_K4_d0_1e7.log   # B8 with the offset, ~1 min
python3 b8m_h8.py 4 73.89 --log=b8m_scan_K4_d0_1e7.log --d0=1e7 > b8m_h8_K4_L73.89_d0_1e7.log   # (H8), a few min
python3 b5_jump.py --h8log=b8m_h8_K4_L73.89_d0_1e7.log --json=b5_jump_d0_1e7.json   # (same for 1e6)
for d0 in 1e5 1e6 1e7 1e8 1e9; do python3 b8m_scan.py 4 73.89 --d0=$d0 --rA=2e-6 --rW=2e-6 --log=b8m_scan_K4_d0.log; done   # the table of section 4; 1e8 and 1e9 do not close
python3 b8m_scan.py 4 104.68 --kappa1=0.85 --rA=2e-6 --rW=2e-6 --log=b8m_scan_K4_k0.85.log   # confirmation only
python3 b8m_h8.py 4 104.68 --log=b8m_scan_K4_k0.85.log --kappa1=0.85 > b8m_h8_K4_L104.68_k0.85.log   # its (H8)
python3 b8m_scan.py 4 90 --kappa1=0.7308324141810887 --rA=2e-6 --rW=2e-6 --log=b8m_scan_K4_fixedZ.log   # kappa1 = Z cos(kappa) ln n0, confirmation only
python3 b7_adjoint.py box --hr=1.1e-8 --hi=1e-8 --out=b7_box.json             # ~6 min
python3 b7_adjoint.py adjoint --box=b7_box.json --out=b7_adjoint.json         # ~1-2 min
python3 b7_adjoint.py point --out=b7_box_point.json                           # ~6 min
python3 b7_adjoint.py adjoint --box=b7_box_point.json --out=b7_adjoint_point.json
python3 b7_adjoint.py check --adj=b7_adjoint_point.json --start=b7_box_point.json
python3 b7_adjoint.py adjoint --box=b7_box_point.json --out=b7_adjoint_point_mutT.json --mutate=transpose
python3 b7_adjoint.py check --adj=b7_adjoint_point_mutT.json --start=b7_box_point.json --mutate=transpose   # caught
python3 b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e7.json --json=b7_ift.json    # n0 = e^89.75 (b7_ift.log)
python3 b7_ift.py --adj=b7_adjoint.json --jump=b5_jump_d0_1e7.json --mutate=JD         # caught (b7_ift_mutJD.log)
python3 b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --lip --log=b8m_lc_K4.log   # Lemma LC, ~4 + 8 min (b8m_lc_K4.out)
python3 b8m_lc.py --lipcheck=b8m_lc_lip.json        # contraction constant from the saved matrix: theta = 0.7355
python3 b8m_lc_liprep.py                            # the saved matrix is the same from run to run, ~6 min
python3 b8m_lc_liprep.py --mutate=nofloor           # must fail: without the floor, 636 entries differ
python3 b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --mutate=rho2L --log=b8m_lc_K4_mut_rho2L.log   # mutated certificate
python3 b8m_lc_numcheck.py 1000 --log=b8m_lc_K4_mut_rho2L.log --mutlc   # must fail (b8m_lc_numcheck_mut.log)
python3 b8m_lc_numcheck.py 1000 --log=b8m_lc_K4.log # numerical check at n = 1e3 (b8m_lc_numcheck_n1e3.log)
python3 b8m_lc_numcheck.py 1000 --log=b8m_lc_K4.log --mutate=d0      # caught (also --mutate=weight)
python3 b8m_lcj.py --log=b8m_lc_K4.log --json=b8m_lcj.json   # Lemma J, ~1 min (b8m_lcj.log)
python3 b8m_lcj.py --log=b8m_lc_K4.log --mutate=kernel     # caught (also --mutate=Om; b8m_lcj_mutations.log)
```

`b8m_scan.py` and `b8m_lc.py` append their records to `--log`, and every reader takes the last matching record.
`bash b8_chain_regen.sh` runs the commands from `b8m_atoms.py` on, without the `b7_adjoint.py` runs, and writes each
stored output afresh, with its logs emptied first, in about 20 min on the Mac. It adds a line `exit N`, the command's
exit status, to the stored logs that end with one.

These commands, with those of B5_inner.md §10 and B8_constants.md §13, were rerun on aarch64 Linux (Raspberry Pi 5,
python-flint 0.9.0, FLINT 3.6.0; #882, raw `I882-rpi5/` 4168e06f), on the code before #885. All 64 commands end as
documented: 35 runs exit 0, 27 controls give their verdicts, and the two scans exit 1 as stated. B5's contraction
0.9519, n₀ = e^89.75, C₇ = 2.8959×10²⁹ (the stored value then; 2.8991×10²⁹ since the regeneration of 2026-12-03)
and θ = 0.7355 equal the stored values in every printed digit. Of the 42 stored logs, 29 are equal in every digit, and
13 differ only in float noise, in ball radii (all 112 balls overlap) or in where
an iteration stopped. The 8 appended records close as the stored ones do. The scan record at L0 = 62 that was stored
then had 70 iterations against the code's 67, since it predated that code. The Pi's adjoint, jump and lemma LC log
pass on the Mac: `b7_ift.py` gives n₀ = e^89.75, the adjoint check passes, and lemma J gives θ = 0.17593.

They were rerun on Windows x86-64 too (a Surface laptop, Python 3.14, python-flint 0.9.0, FLINT 3.6.0; #893, raw
`I893-winb/` 4356a65c), on the code after #885 and #887 and before the floor of #891. The 64 commands end as documented,
and B5's contraction, n₀, C₇, θ and lemma J's θ are reproduced. The scan and ρ₂L records, the B5 jumps and lemma LC's
matrix equal those of the same code on the Mac (`I887-mac/`) in every number. `b7_ift.json` differs in 506 of its
1024 numbers, by at most 1.7×10⁻⁵, since it reads Windows's own adjoint where the Mac's rerun read the stored one.
Windows's adjoint, jumps and matrix pass on the Mac (n₀ = e^89.75, C₇ = 2.8959×10²⁹ then, 2.8991×10²⁹ since
2026-12-03, θ = 0.7355).

The stored outputs of the B8 chain are those of the code after #885, #887 and #891 (`b8_chain_regen.sh`, #890, raw
`I890-mac/`). The script reproduces them on aarch64 (#896, raw `I896-rpi5/` ce074867). Of the 35 files, 23 are equal
there byte for byte, 9 differ only in a time field, and 3 differ in doubles at 1.1×10⁻¹⁴ or in the roundoff-level jump
of the numerical check. Lemma LC's matrix is equal in all 1600 entries. Of its 35 files, 12 equal the earlier ones
byte for byte, and in the others the numbers differ by at most 1.7×10⁻¹¹, with five exceptions:

- the scan record at L0 = 62, which stops after 67 iterations where the earlier one took 70, with h within 4.2×10⁻⁷;
- the Lipschitz matrix, which has its floor (§13);
- the record of the mutated certificate `--mutate=rho2L`, within 4×10⁻³;
- the weights that lemma J's `Om` mutation prints, within 4×10⁻⁷;
- `b7_ift_d0_0.log` and `b7_ift_d0_1e6.log`, whose earlier versions predated the fix F6 of P2b_review.md
  (C₇ = 2.8233×10²⁹ and 2.8286×10²⁹, against 2.8228 and 2.8280).

A second run of the script gives the same 35 files, apart from their wall times.

## 12. P1L: plan for the light-cone hypotheses

*The plan as written before the work (queue item P1L). Outcome: (a) and (b) are Lemma LC (§13); (c) is Lemma J (§14).
Risk R1 did not materialize, because constants per band give |d| ≤ 3.59×10⁶n⁻⁵. Risk R2 was handled by exact secants
of the convex majorant (§13.4). Risk R3 was avoided by a norm weighted by half the fast exponent, which needs no
inner-variable piece (§14).*

### 12.1 What the precedents give

- **Reiterer–Trubowitz** (D = 4; read through a summary of arXiv:1203.3766, §§1–3; their §4 estimates not seen). The
  light cone is the coordinate line ξ = 1, interior to the domain of analyticity (a Fourier–Chebyshev space on
  |ξ| < 41/40), and the operator they invert, J = (1 + ξ)∂_ξ + 1, is the transport along the null direction transverse
  to it, so nothing is divided by the coefficient that vanishes there; no boundary condition is imposed. Two things
  carry over: fix the light cone at a coordinate value for all harmonics (here the exact gauge c(1) = 1), and write the
  singular equation so that only the S-block sees the vanishing coefficient, in Fuchsian form. One thing does not:
  their space contains only functions analytic across the light cone, i.e. only the selected solution, whereas
  Theorem B(1)'s uniqueness needs control of the centre-regular solution for every p in the box, which for p ≠ p_n has
  a $`(x-1)^{\Lambda}`$ branch (Re Λ ≈ n/2). A Chebyshev-type space is also out of reach at n ≈ e^{90}.
- **Briot–Bouquet.** In the exact gauge, x = 1 is a regular singular point for S only: with t = x − 1,
  $`tS' = \hat\Lambda(t)\,(S - S_*(t, V, \beta, c))`$, $`\hat\Lambda(0) = \tfrac{n-2}2 + \mathfrak B - \Omega + O(1)`$,
  and V, β, c are regular. The exponents have imaginary parts ∓ω + O(1/n) ≠ 0, so no resonance, and the analytic
  solutions form a family parametrized by (V(1), β(1)). The plan uses this structure through the inward Fuchsian kernel,
  rather than through an explicit majorant series and a matching: a matching at a point x₁ = 1 − δ/2 would have to
  resolve the gauge offset d = c(0) − c^K(0) (about 1.2×10⁵ n⁻⁵) from B8's enclosure, whose radius there is about 10¹⁰
  n⁻⁵, so it would need a variational bootstrap in d anyway.
- **Olver / B6′.** Volterra bounds at a regular singular point of a linear system: the near-x = 1 piece of (c).

### 12.2 Why (a) and (b) are one certificate

In B8's gauge (c(0) = c^K(0) + d with d not the exact offset) the singular points are where x is an eigenvalue of
C(x): x_± = c₀ ± (c₂c₋₂)^{1/2}, split by O(|R_c(1)|), real for real p and complex for complex p. B8's bound algebra
divides by D = x² − C², whose lower bound vanishes near both, so B8 cannot be continued into the light-cone disc
before the gauge is fixed. In the exact gauge, R_c(1) = 0, so δD := D − D^K = −(C^KR_C + R_CC^K + R_C²) is O(|x − 1|),
D = (x − 1)D̃ and D^K = (x − 1)D̃^K with D̃, D̃^K invertible near x = 1, and every D⁻¹ in Lemma R can be rewritten in
bounded form:
- δD D⁻¹ = (δD/(x − 1))D̃⁻¹, with |δD/(x − 1)| bounded by sup|R_c′| on the segment [1, x];
- $`xW_2 = \Lambda G_2`$, $`G_2 = (A^K)^{-1}D^KD^{-1}(CM_hS + x^2M_hC^{-1}Y)`$, with D^KD⁻¹ = D̃^KD̃⁻¹;
- q = ℓ((n − 1)I + Λ)⁻¹ and xq′ are already bounded.

So the S-equation becomes $`xR_S' = \Lambda(R_S + G_1 + G_2)`$ with G₁, G₂ bounded up to x = 1. But the gauge condition
is imposed at x = 1 while centre-regularity is imposed at x = 0, so the problem becomes a two-point problem, and B8's
continuation argument (Lemma B8.b, an initial-value argument) is replaced by a fixed-point argument.

### 12.3 Lemma LC (target; gives (H-LC) and (H-G))

Setting: M = 1, K = 4, κ = 0.3, κ₁ = 0.6, δ = 0.05, the complex parameter box 𝒦, and the domain
$`\hat{\mathcal D}_n = \mathcal D'_n \cup \overline{H^+}`$ (B8's fixed-radius domain together with the closed upper
half-disc at x = 1, including the real segment [1 − δ/2, 1 + δ/2]).

**Statement.** There are n_LC and constants ĥ such that for every n ≥ n_LC and p ∈ 𝒦:
1. exactly one centre-regular solution Z of the reduced system with Z − Z^K in the class (B_ĥ) on $`\hat{\mathcal D}_n`$
   satisfies c(x) → 1 as x → 1 in $`\overline{H^+}`$;
2. Z is holomorphic in p, and d(p) := c(0) − c^K(0) satisfies |d(p)|₁ ≤ d̂ n⁻⁵;
3. Z and xZ′ are bounded on $`\overline{H^+}\setminus\{1\}`$ and extend continuously to x = 1.

From these, Y⁺ = Z on H⁺ and Y⁻ = σZ(p̄) on H⁻ give (H-LC)(1)–(2), and part 2 gives (H-G). If d̂ ≤ 10⁷, then by
uniqueness for the initial-value problem Z is B8's solution with normalization d(p), so (H8), B5(1), B5(2) and B7 apply
as certified. Otherwise (H8) is rerun from ĥ, followed by `b5_jump.py` and `b7_ift.py` (minutes).

**Route.** Reuse `b8m_bounds.improve`, with these changes:
1. *c from x = 1.* $`R_c(x) = R_c(0) + \int_{Q_x}`$ with $`R_c(0) = -\int_0^1(\text{(I4) forcing})\,ds/s`$, and R_V(0) =
   [R_c(0)·2F], as in the `--d0` extension, but with d self-consistent rather than given. The explicit part ρ₄ is
   integrated exactly.
2. *New region L* = $`\overline{H^+}`$, using the bounded forms of §12.2, and a lower bound on D̃.
3. *Paths.*
   - S: P_{x′} to the radial projection x′ of x on the arc |x − 1| = δ/2, then radially toward 1. Along this path
     |1 − s⁻²| is non-increasing (d/dr ln|1 − s⁻²| ≥ 1/r − 1/(2 − r) − 2/(1 − r) > 0 for r ≤ δ/2), so the kernel is
     $`\lvert E(x,s)\rvert \le \lvert (x-1)/(s-1)\rvert^{(n-1)/2 - \lVert\eta\rVert/2 - \dots}`$, with gain ≈ |x −
     1|/(n/2) after integration by parts.
   - β: radial from 0 at angle arg x (|s| increasing; the path stays in $`\hat{\mathcal D}_n`$).
4. *Fixed point.* Closure P̂(ĥ) < ĥ shows that the integral operator T maps the class into itself. In addition, a
   Lipschitz bound in the ĥ-weighted norm, with value and x-derivative components (the derivative is needed because of
   the integration by parts), shows T is a contraction. This gives existence, uniqueness and holomorphy in p. Planned
   certificate: P̂ is built from operations that are majorants with non-negative coefficients (sums, products, 1/(1 −
   ‖E‖), suprema), so t ↦ P̂(tĥ) is convex and $`DP̂(\hat h)\hat h \le (P̂((1+\eta)\hat h) - P̂(\hat h))/\eta`$. Each
   operation will be checked for this property before relying on it; otherwise explicit difference bounds will be used.

*Checks.*
- the rewritten identities, in mpmath at random complex points near x = 1, with a mutation (as `b8m_identities.py`);
- a high-precision numerical solution at moderate n (shooting for c(1) = 1, integrating into H⁺) compared with the
  bound, and its d compared with the formal 1.2×10⁵ n⁻⁵ (numerical evidence);
- closure and contraction mutations (drop the L-region kernel exponent, or the R_c(0) term): must fail.

### 12.4 Lemma J (target; gives (H-J))

**Statement.** For n ≥ n_J and real p ∈ X, let v solve the outer secant equation on the Stokes segment (1, x*],
x* = (n u*)^{1/2}, with coefficients $`\int_0^1Df(Y^- + s(Y^+ - Y^-))\,ds`$. If v(x) → 0 as x → 1⁺ and L_{u*}(v) = 0,
then v ≡ 0. Applied to v = Ψ_out, this gives (H-J); Lemma LC supplies v → 0 at 1⁺.

**Route.** A flat estimate (the outer analogue of lemma 6a): v = T₀v, where:
- the growing fast components (S near x = 1, Φ in inner variables) are integrated backward from x*, where the label
  condition gives zero data; the kernel is $`\lvert e^{(n-1)(\Phi(x)-\Phi(y))}\rvert \le 1`$ for x < y;
- the slow components (V, c) and the decaying b-mode are integrated forward from 1⁺ with zero data.

Then ‖T₀‖ < 1 in a norm weighted by $`m(x) = \lvert e^{(n-1)\Phi(x)}\rvert\,x^{-a}(x-1)^{-b}`$. A rough count: the
slow→fast gain is about sup‖B‖/(a − 1), the fast→slow gain about |ω|x²/n ≤ |ω|u*, so the loop gain is small. It runs on
cells in three pieces:
- (1, 1 + δ/2]: Fuchsian, with coefficients from Lemma LC;
- [1 + δ/2, n^γ]: B8;
- [n^γ, x*]: inner variables, with B5(1)'s enclosures and lemma L's eigen-coordinates.

*Checks.* A numerical 2 × 2 matrix from light-cone amplitudes to labels at moderate n (numerical evidence), and a
mutation of the kernel weight.

### 12.5 Order, cost, and when to stop

**Order:**
1. LC identities and region-L kernel lemma;
2. LC closure;
3. LC contraction;
4. consequences, with (H8), B5(2) and B7 rerun if needed;
5. Lemma J;
6. Theorem B(1) without (H-LC), (H-G) and (H-J).

**Cost.** Each LC or J run is expected to take minutes on the shared 2-core machine, as B8's scans did; nothing
long-running is foreseen.

**When to stop and report:**
- (R1) LC does not close because the self-consistent d is too large. Global constants give |d| ≲ h_c(4/n)⁵ ≈ 10⁸ n⁻⁵,
  about 10³ times the formal value, and B8 itself does not close at d₀ = 10⁸. The remedy is constants per radial
  band on |x| ≤ 1.5 together with the exact integral of ρ₄. If that fails too, report.
- (R2) The contraction bound fails, or needs more than the majorant argument.
- (R3) Lemma J's weighted norm does not contract across the transition between the outer and inner pieces.

Braaksma's theorem remains assumed throughout.

## 13. Lemma LC: the solution up to the light cone in the light-cone gauge (certified)

*Script: `solver/proof/b8m_lc.py` (log `b8m_lc_K4.log`, output `b8m_lc_K4.out`, Lipschitz matrix `b8m_lc_lip.json`);
numerical check `solver/proof/b8m_lc_numcheck.py`. This gives (H-LC) and (H-G) of §6 for M = 1.*

### 13.1 Statement

Let Σ_n = {0 ≤ arg x ≤ α, |x| ≤ R′_n} be B8's closed sector (α = π/4 + κ/2, κ = 0.3; R′_n for κ₁ = 0.6, fixed outer
radius as in Lemma D′), *with* the light-cone disc: Σ_n = 𝒟′_n ∪ L, L = {|x − 1| ≤ δ/2, Im x ≥ 0}, δ = 0.05. The bands
are:
- N0: |x| ≤ 0.05;
- Na: 0.05 ≤ |x| ≤ 1.5, outside the disc;
- L;
- Nb: 1.5 ≤ |x| ≤ 20;
- F: |x| ≥ 20.

The paths use the ray parts Ra and Rb and the arc Ac = {|x − 1| = δ/2} ∩ Σ_n. Let w₁ = ρ^{K+1} and w = θρ^{K+1} (K = 4).

For constants h (per band, for R_V, R_S, R̂_β, R_c) and h_Sp, let 𝒦_h be the set of U = (R_V, R_S, R̂_β, R_c) that are
analytic in the interior of Σ_n, continuous with x-derivative on Σ_n ∖ {0}, and satisfy:
- on each band r, |R_V| ≤ h_{V,r}w₁, |R_S| ≤ h_{S,r}w, |R̂_β| ≤ h_{β,r}w and |R_c| ≤ h_{c,r}w₁;
- R_c(1) = 0 (it makes δD/(x − 1) bounded on L, §13.3);
- the x-derivative bounds D₀(h) that the equations give (pass 1 of B8_constants.md Lemma B8.a; on L,
  |xR_S′| ≤ h_Sp n w). Where a bound of |xc′| enters (the derivatives of C⁻¹ and D⁻¹), it is the class bound
  |xc^K′| + |xR_c′|, not the c-equation;
- on L, the second-derivative bound |x(xR_c′)′| ≤ D₀,cc(h), the bound of |xF_c(U)′| that these derivative bounds give
  (it enters (δD/(x − 1))′ through R_c″).

T preserves the last two conditions: T_c(U)(1) = 0 and x(xT_c(U)′)′ = xF_c(U)′. (These three points are P2's findings
F1–F3; the certificate's numbers with them are in §13.4.)

**Lemma LC (M = 1; certified).** Take the constants of `b8m_lc_K4.log`, any n ≥ n₀ = e^{73.89} and any p in B8's
complex parameter box (A, ω/ω∞ within 2×10⁻⁶(1 + i) of B5's centre, which contains 𝒦).
1. Exactly one U ∈ 𝒦_h makes Z = Z^K + U a centre-regular solution of the reduced system with c(x) → 1 as x → 1 (the
   light-cone gauge, on every harmonic).
2. U is holomorphic in p. The gauge offset d(p) := c(0) − c^K(0) satisfies |d(p)|₁ ≤ d₀n⁻⁵ with d₀ = 3.59×10⁶.
3. Z and xZ′ are bounded on L and continuous up to x = 1.

The same holds on the double sector Σ_n ∪ Σ̄_n, slit along the Stokes segment (1, R′_n] (the mirror estimates are
those for p̄, which lies in the same box). For real p the solution there is σ-symmetric.

**Consequences.**
- *(H-G)* holds with d(p) holomorphic and |d|₁ ≤ 3.59×10⁶ n⁻⁵ ≤ 10⁷ n⁻⁵. The centre-regular solution with a given
  c(0) is unique, so on 𝒟′_n, Z coincides with B8's solution for the normalization d(p). Hence B8, (H8) (the data of
  d₀ = 10⁷, §4), B5(1), B5(2) (C_E = e^{76.94}) and B7 (n ≥ e^{89.75}) apply to the light-cone-gauge solution.
- *(H-LC)* (1): Z is analytic and bounded on H⁺ (and its mirror on H⁻). (2): Y⁺ := Z|_{Σ_n} and Y⁻ := Z|_{Σ̄_n} are
  C¹ up to x = 1, and both continue the same solution on [0, 1). So they have the same value and derivative at x = 1,
  and |Ψ_out(x)| ≤ C(x − 1) on (1, 1 + δ/2).

### 13.2 The fixed-point formulation

For U ∈ 𝒦_h put F_c(U) = [R_cβ] + [c^KR_β] − ρ₄ (the (I4) forcing, R_β = R̂_β + qR_S) and

```math
d(U) = -\int_0^1 F_c(U)\,\frac{ds}{s},\qquad T_c(U)(x) = d(U) + \int_{Q_x}F_c(U)\,\frac{ds}{s},\qquad
T_V(U)(x) = [d(U)\,2F] + \int_{Q_x}\Omega R_S\,\frac{ds}{s},
```
```math
T_\beta(U)(x) = \int_{Q_x}(s/x)^{n-1}\,\hat g(U)\,\frac{ds}{s},\qquad
T_S(U)(x) = \int_{\hat P_x}E(x,s)\Big[\frac{\Lambda(s)}{s}G(U)(s) + W(U)(s)\Big]ds .
```

Here G = G₁ and W = W₂ off L, and G = G₁ + G₂ with W = 0 on L (§13.3). The S-path P̂_x is B8's P_x off L. For x ∈ L it
is P_{x′} to the radial projection x′ of x on the arc Ac, then the segment toward 1. The integrands are analytic and the
sector is simply connected, so the integrals do not depend on the path, and T(U) is analytic.

A fixed point is a solution: by Lemma R it satisfies (I2)–(I4) with zero defects. It is centre-regular, with S(0) = 0,
β(0) = 0, c(0) = c^K(0) + d and V(0) = [c(0)2F]. Its c(1) is c^K(1) + d + ∫₀¹F_c ds/s = 1.

### 13.3 The light-cone region

Since R_c(1) = 0, δD := D − D^K = −(C^KR_C + R_CC^K + R_C²) vanishes at x = 1, so D = (x − 1)D̃ and
D^K = (x − 1)D̃^K with D̃^K = (x + 1)(I − Γ). Every D⁻¹ of Lemma R then takes a bounded form:
- δD D⁻¹ = (δD/(x − 1))D̃⁻¹, with |δD/(x − 1)| ≤ (2|c^K| + |R_c|) sup_{[1,x]}|R_c′| (the segment [1, x] lies in L);
- xW₂ = ΛG₂ with G₂ = (A^K)⁻¹D̃^KD̃⁻¹(CM_hS + x²M_hC⁻¹Y);
- q·xgS = ℓx⁻²(I + e)⁻¹ε₁A^K(G₁ + G₂).

The lower bound of D̃ is (2 − δ/2)(1 − ‖Γ‖) − sup|δD/(x − 1)| = 1.975. On L the S-equation is xR_S′ = Λ(R_S + G).

*Kernel.* Along a segment toward 1, d/dr ln|1 − s⁻²| ≥ 1/r − c₁ with c₁ = 1/(2 − δ/2) + 2/(1 − δ/2), and
|λ|‖H′‖ ≤ η_L/r. Therefore |E(x, s)| ≤ (|x − 1|/|s − 1|)^{N_L}, where

```math
N_L = \frac{(n_0-1)(1 - c_1\delta/2)}{2} - \eta_L \approx 5.8\times10^{31},\qquad \eta_L = 6.17 .
```

*S on L.* With u = R_S + G, u′ = (Λ/x)u + G′ on the segment, so

```math
R_S(x) = -G(x) + E(x,x')\,u(x') + \int_{x'}^xE(x,s)\,G'(s)\,ds ,
```

with |∫| ≤ sup|G′|·|x − 1|/(N_L − 1). The value u(x′) = G₂(x′) + ∫_{P_{x′}}E(G₁′ + W₂) comes from B8's integration by
parts at x′. Hence |xR_S′| = ‖Λ‖|u| ≤ ‖(D̃^K)⁻¹A^K‖·(|u(x′)|/(δ/2) + sup|G′|/(N_L − 1)): bounded up to x = 1, which is
part 3.

*c on L.* |R_c(x)| ≤ |x − 1| sup_L|R_c′|.

### 13.4 Invariance and contraction (certified, `b8m_lc_K4.log`)

**Closure.** P̂(h) < h holds for every component and band (ratios ≤ 0.990), with

| band | h_V | h_S | h_β | h_c |
|---|---|---|---|---|
| N0 | 1.84×10⁷ | 3.84×10³ | 21.7 | 3.62×10⁶ |
| Na | 1.84×10⁷ | 5.15×10⁴ | 3.74×10⁴ | 3.64×10⁶ |
| L | 1.84×10⁷ | 2.06×10³ | 1.75×10³ | 63.7 |
| Nb | 1.85×10⁷ | 1.70×10⁵ | 1.97×10⁵ | 3.67×10⁶ |
| F | 3.41×10⁷ | 4.12×10⁷ | 4.12×10⁶ | 4.63×10⁶ |

and h_Sp = 6.0×10⁻⁷. The gauge offset is d₀ = 3.59×10⁶, of which the explicit residual ρ₄ contributes 1.90×10⁵
(computed exactly; the formal value |c₅(0)|₁ is 1.23×10⁵). Constants per band are what make d small: with B8's
single constant per component, |d| would be bounded only by about 10⁸ n⁻⁵.

So T maps 𝒦_h into itself:
- the value bounds follow from the closure;
- the derivative bounds follow from pass 1 with own values ≤ h.

**Contraction.** Use the norm N(U) = max over components and bands of sup|U|/(hw) and sup|xU′|/(h′m), where
m = nw (nw/X² on F) for S and β, m = w for V and c, and h′ = sup D₀/m, together with sup_L|x(xR_c′)′|/(h_cc nw)
for the second-derivative condition of §13.1. That component enters T only through (δD/(x − 1))′ in G′ on L, with
factors 1/(N_L − 1) and n₀⁻¹; the certificate's 40 × 40 matrix leaves it out, and with it the matrix has the same
Perron root (P2_review.md §3.2; the second implementation's 41 × 41 matrix, P2b_review.md).

*Why the matrix below bounds the Lipschitz constant.* By induction over the bound algebra (sums, products, inverses
with ‖g⁻¹ − g̃⁻¹‖ ≤ ‖g⁻¹‖‖g̃⁻¹‖‖g − g̃‖, and the integral operators, which are linear), the difference of any node at
U, Ũ ∈ 𝒦_h is bounded by the derivative of its majorant along the perturbed input. Each output is a maximum of
candidates. Each candidate is a sum of term-wise suprema of power series in the perturbation t with non-negative
coefficients, hence convex in t. So its slope at t = 0 is at most the secant (M(η) − M(0))/η.

*Computation.* The secant is computed exactly, in ball mode with no outward rounding between the two runs (η = 10⁻⁶).
This gives a 40 × 40 matrix (values and derivatives × 4 components × 5 bands), with spectral radius 0.705. The weights
v = (I − M/λ)⁻¹1 at λ = 0.755 give Mv ≤ θv with θ = 0.7355 (recomputed in arb from the saved upper bounds,
`b8m_lc.py --lipcheck=b8m_lc_lip.json`).

Most of the secants are rounding noise, and they play no part in θ. 1108 of the 1600 are secants of bounds that do
not depend on the perturbed input: the difference of two 256-bit evaluations of one number, divided by η. They are at
most 2.3×10⁻⁶⁹. They scale as 1/η, and as 2⁻⁶⁴ when 64 bits are added, and they change with the last digits of the
inputs, so two runs can differ in them by a quarter (raw `I885-mac/`, #885).

So `lipschitz` writes every entry below 10⁻⁵⁰ as 10⁻⁵⁰, which is still an upper bound, and the certified matrix is the
one saved. 1204 entries are at this floor: the 1184 below 10⁻⁶⁰ and 20 bounds between 10⁻⁶⁰ and 10⁻⁵⁰. They add at most
2.4×10⁻⁴⁸ to a row sum weighted with the certificate's weights, against θ = 0.7355. Two runs whose centres A\* differ by
10⁻¹⁷ then agree to 5.3×10⁻¹¹ in every entry, which is the change of h_β in the band N0, and without the floor 636
entries differ by more than 10⁻⁹ (`b8m_lc_liprep.py` and its `--mutate=nofloor`, raw `I891-mac/`, #891). The same script
runs the certificate's command once more without the floor and checks the floor itself: no entry may be lowered, entries
above the floor must equal their unfloored values, and the rest must be the floor. Its control `--mutate=cap` writes
every entry as the floor, which agrees with itself from run to run and gives θ ≈ 0. Only this check catches it: 396
entries are lowered (#894's F1).

So T is a contraction on the complete set 𝒦_h. This gives existence and uniqueness. Holomorphy in p follows because
the iterates T_p^k(0) are holomorphic in p and converge uniformly. This proves parts 1–2.

*Double sector.* On Σ_n ∪ Σ̄_n slit along (1, R′_n], define T on the upper part as above and on the lower part as its
mirror; the c-offset is the shared integral over [0, 1]. Off the slit, the upper and lower paths to a point of (0, 1)
are homotopic, so T(U) is analytic across (0, 1). The estimates are those for p and p̄, so T is a contraction there
too. Its unique fixed point restricts to the solution above on each half. For real p, its mirror image is also a fixed
point, so it is σ-symmetric.

*Arc mode.* `b8m_lc.py --outer=arc` cuts Σ_n at |x| = n^0.3, as B8's arc mode does. At ln n₀ = 50 it closes with
ratios at most 0.990, d₀ = 3.59×10⁶ and θ = 0.0479 (raw `I366-mac/followups/F3_lc_arc_L50.log`), so the lemma holds
on that sector for every n ≥ e⁵⁰ with the same bound |d|₁ ≤ 10⁷n⁻⁵. d₀ is unchanged, since it comes from the bands
N0, Na and L, which the far region does not enter. It closes at every integer ln n₀ from 40 to 45 with d₀ = 3.59×10⁶
and θ at most 0.0494 (raw `I366-mac/lc_40_45/`). With that offset (`--d0=1e7`) B8 in arc mode closes there, and
(H8)(ii) is proved at 45 and 50 and fails from 40 to 44 (raw `I366-mac/lc_chain/`, `I366-mac/lc_40_45/`), so the B8
side holds from ln n₀ = 45. The arc sector does not contain the segment (1, x*] of §14, since x*/n^0.3 = u*^{1/2}n^{0.2}
grows, so Lemma J does not apply to the arc-mode certificate and `b8m_lcj.py` refuses an arc record. `b8m_lc.py` checks
Lemma F's structural zeros at the centre before it runs. The arc mode was reviewed by reading it against
`b8m_bounds.py`'s arc mode (#366); it has no second implementation.

### 13.5 Checks

The checks are run by `b8m_lc_numcheck.py` at n = 10³, at the box centre. They compare against the light-cone-gauge
solution integrated with mpmath residuals in double precision (not rigorous): the remainder equation is integrated
along the real axis to 1 − 0.02, then around the circle |x − 1| = 0.02 through both half planes.

The results (`b8m_lc_numcheck_n1e3.log`; spline interpolation errors 2.7×10⁻³ on the real axis and 3×10⁻¹² on the
circle):
1. *The gauge.* The light-cone-gauge offset is |d|₁n⁵ = 1.21×10⁵ (formal orders 5–8; the c₅(0) part is 1.23×10⁵),
   below the certified d₀ = 3.59×10⁶. The Cauchy mean on the circle gives R_c(1) = 4.9×10⁻⁸|d|, the size of the
   omitted formal orders. The continuations through the two half planes agree at 1 + 0.02 to 10⁻²⁰.
2. *The bounds.* |R|/bound is at most 0.43 per band and component (largest: β on L 0.43, S on N0 0.23, S on L 0.20).
   The derivative bound on L, re-evaluated at n = 10³, gives 0.026. Its O(1/n) term supGd/(N_L − 1) is evaluated at
   the actual N_L = 461; at n₀ the certified h_Sp has N_L ≈ 5.8×10³¹.

The certificate is for n ≥ e^{73.89}, so this tests the form of the bounds, not their constants.

*Mutations* (`b8m_lc_numcheck_mut.log`), all caught:
- the bound d₀ replaced by 0: check 1 fails;
- the weight ρ⁶ instead of ρ⁵: check 2 fails (ratios up to 205);
- the residual ρ₂ dropped from G on L (`b8m_lc.py --mutate=rho2L`): the mutated certificate still closes, with
  h_{S,L} = 3×10⁻⁸, but check 2 fails on L (ratio 1.4×10¹⁰).

`b8m_lc_numcheck.py 1000 --outer=arc` on the arc record at ln n₀ = 45 passes all three checks (raw
`I366-mac/lc_40_45/gap1/numcheck_arc_L45.out`).

## 14. Lemma J: the outer jump is determined by its label (certified)

*Script: `solver/proof/b8m_lcj.py` (`b8m_lcj.log`, `b8m_lcj.json`, mutations `b8m_lcj_mutations.log`). This gives
(H-J) of §7.*

**Lemma J (M = 1; certified).** For every n ≥ e^{73.89} and real p in the box, let Y^± be the light-cone-gauge
solution of Lemma LC and its mirror, and Ψ_out = Y⁺ − Y⁻ on the Stokes segment (1, x*], x* = (nu*)^{1/2}. If
$`L_{u_*}(\Psi_{\rm out}) = 0`$, then Ψ_out ≡ 0.

*Proof.* v = Ψ_out = R⁺ − R⁻ solves the differences of the remainder equations (in the bounded form of §13.3):

```math
xv_V' = \Omega v_S,\qquad xv_S' = \Lambda\,(v_S + \delta G),\qquad xv_\beta' + (n-1)v_\beta = \delta\hat g,\qquad xv_c' = \delta F_c .
```

*Coefficients.* Both R⁺ and R⁻, and every point of the segment between them, lie in 𝒦_h on the Stokes segment. So the
secant coefficients are bounded locally, |δG(x)| ≤ Σ_j ℓ_{G,j}(x)|v_j(x)|, and likewise for δĝ and δF_c. The ℓ are
computed by forward differentiation of the bound algebra (`DQ`), with the inverses' lower bounds held fixed. On L,
the term δD/(x − 1) brings in the pseudo-component sup_{[1,x]}|v_c′|, which is bounded through δF_c.

*Label condition.* L_{u*}(v) = 0 means Φ⁺ = Φ⁻ at u* in B5's variables, with Φ = C⁻¹(xY′ − [xc′P]). Since
δ(xY′) = Ωv_S + Λ(v_S + δG), this gives

```math
\Lambda(v_S + \delta G)(x_*) = -\Omega v_S + \delta C\,\Phi^- + \delta[xc'P] .
```

*The map T₀.* It takes the fast component backward from x*, with that endpoint value, and the slow components and the
b-mode forward from 1 with zero data. Use the norm N(v) = max_j sup|v_j|/(s_j m), with m = e^{(n−1)Φ(x)/2} (half the
fast exponent) and the nondecreasing shapes s_S = 1, s_V = s_c = ρ, s_β = ρ/n + ρ².

Backward, ‖E(x, y)‖ ≤ e^{−(n−1)(1−h_H)(Φ(y)−Φ(x))}, with h_H = sup‖H′‖ = 0.108 on the segment. Forward,
∫₁^x m dy/y ≤ m(x)·2(x² − 1)/(n − 1). Hence N(T₀v)_i ≤ Σ_j Γ_ij N_j(v), with

```math
\Gamma_{S,j} = \frac{1 + h_H}{1/2 - h_H}\sup(\ell_{G,j}s_j) + e_j s_j(x_*),\quad \Gamma_{V,S} = \frac{2\lvert\omega\rvert n}{n-1},\quad
\Gamma_{c,j} = \frac{2n}{n-1}\sup(\ell_{F_c,j}s_j),\quad \Gamma_{\beta,j} = \frac{n}{n-1}\sup\frac{\ell_{\hat g,j}s_j}{n s_\beta} ,
```

where e_j are the endpoint coefficients (‖Λ⁻¹(x*)‖ ≤ 9.5×10⁻³, |Φ⁻| ≤ 2.0). The certified matrix
(`b8m_lcj.log`) has a Perron weight with θ = 0.176 < 1. The largest loops are S → V → S (5.9 × 1.4×10⁻³) and the
self-coupling of S (0.046). So T₀ is a contraction.

*Ψ_out lies in the space.* On (1, 1 + δ/2], with m = 1, the affine map with the actual endpoint value v_S(1 + δ/2) is
a contraction in both norms (θ₀ = 5.8×10⁻⁵). Ψ_out is bounded and tends to 0 at x = 1 (Lemma LC), so it is the sum of
the Neumann series there. That series converges in N as well, so N(Ψ_out) < ∞.

Ψ_out = T₀Ψ_out with N(Ψ_out) < ∞, and T₀ is a contraction, so Ψ_out = 0. ∎

*Mutations* (`b8m_lcj_mutations.log`), both caught:
- the backward kernel without decay (Γ_S multiplied by n₀): θ = 10³⁰;
- |ω| multiplied by 10⁴: θ = 283.

## 15. Theorem B(1) (certified, assuming Braaksma's theorem)

*The first chain's threshold; the certified one is e^{62.5} (§0 and below).*

**Theorem B(1) (M = 1).** For every n ≥ n₀ = e^{89.75} (D = n + 2) there is exactly one p_n = (A_n, ω_n/ω∞) in
Theorem A's box X = x̂ ± 10⁻⁹ for which the light-cone-gauge solution of Lemma LC (the unique centre-regular solution
of the one-harmonic model with c(1) = 1 whose remainder lies in 𝒦_h, a neighbourhood of the formal series) is analytic
at the light cone x = 1. Moreover
$`\lvert p_n - p_*\rvert_\infty \le e^{67.84}/n`$, where p* is Theorem A(M = 1)'s zero of the inner multiplier.

*Proof.*
- (H-LC) and (H-G) hold by Lemma LC (§13), and (H-J) by Lemma J (§14).
- By (E) (§6), the solution is analytic at x = 1 if and only if Ψ_out ≡ 0.
- By (H-J) and (E), that holds if and only if L_{u*}(Ψ_out) = 0.
- By B5(2) (§3, with the data of d₀ = 10⁷) and B7 (§8.3, with d(p) holomorphic by Lemma LC), exactly one p ∈ X
  satisfies L_{u*}(Ψ_out) = 0, within e^{67.84}/n of p*. ∎

**The lower thresholds (§§16, 17).** [B1_ustar.md](B1_ustar.md) proves the theorem for every n ≥ e^{62.5}, with |p_n −
p*|_∞ ≤ e^{41.12}/n, at a larger u*. Here it holds for every n ≥ e^{79.55}, with |p_n − p*|_∞ ≤ e^{58.29}/n (17.6), and
so with §16's weaker constants, n ≥ e^{84.60} and e^{62.71}/n. The proof of §16 is the same at u* = 0.00850084, with the
links of §16.4: (H-LC) and (H-G) by Lemma LC and (H-J) by Lemma J at Z_B = 0.0089 (both from n ≥ e^{73.89}), and B5(2)
and B7 with the exact flow's bound in place of the majorant's.

**What it rests on.**
- Braaksma's theorem, through Theorem A(M = 1) and lemma S.
- Certificate code: B7, Lemma LC and Lemma J re-implemented independently (P2, P2b); the rest of §10 audited or not
  yet reviewed.

Uniqueness holds among light-cone-gauge solutions in the class 𝒦_h, a neighbourhood of the formal series. That is the
sense of "the" centre-regular solution in the light-cone gauge.

## 16. The exact-flow form of B5(1) at M = 1 (#366)

*Scripts: `solver/proof/b5_flow.py` (new) and its second computation `b5_flow_check.py`; new options `--flow --b5` of
`b5_jump.py`, `--ce_deriv --label --step` of `b7_ift.py`, `--xil` of `b7_adjoint.py` and `--ustar` of `b8m_lcj.py`,
`hj_probe.py` and `b5_label.py check`, which leave the stored commands' output as it was. The statements of §§2 to 8 do
not change; §15 takes its lower thresholds from here and §17. Reviewed in
[B_chain_review16.md](../notes/B_chain_review16.md).*

**The proof below has the gap of 17.1; its statement holds by 17.6.** Step (3) bounds the tube on a disc of the path
variable. The arc ends at arg z = 0, so discs near its end reach Im z < 0, outside lemma S's domain. Theorem B(1) for n
≥ e^{84.60} with e^{62.71}/n follows from 17.6, whose two constants are smaller.

### 16.1 Verdict

- **Certified** (python-flint; assumptions in 16.2), conditional on Braaksma's theorem: for every n ≥ e^{84.60} (the
  first point of a grid of 0.05 in ln n; e^{84.75} on the grid of 0.25), exactly one p_n in X has L_{u*}(Ψ_out) = 0,
  within e^{62.71}/n of p* (§15: e^{89.75} and e^{67.84}), at **u\* = 0.00850084** (ξ = 0.0922, Z = Z_B = 0.0089). The
  new link is the flow: |W_{Φ,μ}(u*)| ≤ x_{Φ,μ}u*/n with Σ_μ x_{Φ,μ} = **8605.2**, where the majorant gives 304 484
  (÷35.4) and the double-precision flow of B3_scope.md 13 gives 5003.5 (the certified bound is ×1.72 above it, the loss
  of the panel recursion and of the quadrature). C_E = e^{71.757}, C₇ = 1.7136×10²⁷ = e^{62.709}; the majorant at this
  u* would give C_E = e^{75.32} (e^{76.94} at 0.0081).
- The quadrature of the forcing integral uses pieces of 0.1 in U on the rays and 0.002 rad on the arcs (8.3 min). The
  pieces of 0.5 and 0.01 give 9616.3, C_E = e^{71.868} and n₀ = e^{84.70}: the finer pieces move n₀ by 0.10.
- At the old u* = 0.0081 the flow alone (pieces 0.5 and 0.01) gives n₀ = e^{87.50} (C_E = e^{74.79}, sum 9385.0); the
  other 2.80 come from moving u* to the edge of what B5(1)'s majorant can still support as the crude ball: Λ = 0.966,
  0.9969, 1.012 at Z = 0.0085, 0.0089, 0.0091.
- **Not further:** u* ≤ 0.0086 while the crude ball is the majorant's (Λ < 1 up to Z ≈ 0.0090), u* ≤ 0.0091 from Lemma
  LC (16.4). With a continuity argument in place of the crude ball (not written): ln n₀ ≈ 80.9 at 0.0091
  (*conjecture*).
- Status: *certified, conditional on Braaksma's theorem*, reviewed (notes/B_chain_review16.md: a second computation of
  the flow, `b5_flow_check.py`, and a rerun of every record). The input R of the review's reading, B5(1) at the outer
  radius, is a lemma (B5_inner.md §4, fixed outer edge), with its working radius checked in the code. The review did not
  recompute the forcing constants R_Φ, R_C, T_F, did not rederive Lemma 3's residual and did not use Lean. The code
  after its repairs (the radius of B5′, the Jacobian check, the controls) is not reviewed again.

### 16.2 What is proved

**Theorem F.** Let n ≥ e^{L₀} (L₀ = 85 at u* = 0.0081, 84 at 0.00850084), p in K_f (half-width 1.2×10⁻⁹ round x̂,
containing X), z₀ = 0.002, α = π/2 + 0.3, γ the ray arg z = α from |z| = z₀ to u* and then the arc |z| = u* down to arg
z = 0, W = Y⁺_out − Z⁺_in. Assume (H8) with the δ of the record `b8m_h8_K4_L73.89_d0_1e7_zb0.0089.json`. Then n|W| ≤ x
on γ, x the vector of `b5_flow_u0.0085.json`.

*Proof.* (1) On γ ⊂ 𝒲⁺, W′ = F_ε(Y_in + W) − F_0(Y_in) exactly: [F_0(Y_in + W) − F_0(Y_in)] + eps-parts + εf, f the
residual of Lemma 3. (2) B5(1) at Z = Z_B (certified) gives the crude ball |W_j| ≤ x^c_j m_j/n, R_Φ, R_C, T_F and ℓ on
the region of its edge Z_B cos κ = 0.0085025, which holds the ray to u* and the arc |z| = u* (u* = 0.00850084 ≤ Z_B cos
κ, checked by `b5_flow.py` in ball arithmetic; it exits 1 otherwise). The forcing has them as B5(1)'s matrix L does: Φ
rows (R_Φ + Σℓx^c)/|z|; C rows R_C + ε₀(10 + 1)Σx^c + ½|C|x^c_ϑ (x^c_ϑ from the b-mode bound). Nothing is dropped: the
eps-parts move the sum by 8×10⁻¹³ (`--mutate=noeps`). (3) *The bootstrap ball and the second derivative.* The first
bracket is (∫DF_0(Y_in + tW)dt)W. DF_0 is taken at Y_N, the formal series, in exact series arithmetic; the difference to
DF_0 at Y_in + tW (the tube η of lemma S and the ball x^cε) is bounded by Cauchy's estimate on a polydisc of radius r_Y
= 0.2, with the sup over the polydisc and a disc of the path variable (which also bounds the tail of the series): ≤
9×10⁻¹⁰ per entry. (4) On a panel (ray: 16 in U = 1/|z|; arc: 0.15 rad) the flow X′ = X(aE_Φ + B), a = (dz/ds)/(2z²)
exact, is a Taylor series with tail e^{∫‖A_m‖σ^m}; |W(z_end)| ≤ |T||W(z_start)| + ∫|X|Fb|ds|, T = X(h). (5) Induct from
z₀, where |W| ≤ x′m/n by Lemma B5(1) with the fixed outer edge z₀ (B5_inner.md §4). Its working radius is Z′ = z₀/cos κ
= 0.00209350…, rounded up to Z′ = 0.0020936 (`b5_bounds.py --Z=0.0020936 --n0exp=L₀ --rhoW=1e6`, superposed for δ;
record `b5_bounds_k0.3_Z0.0020936.json`, Λ = 0.4117). The ray arg z = α reaches |z| = Z′ cos κ = 0.0020001 ≥ z₀ in that
region; `b5_flow.py` checks this in ball arithmetic and exits 1 otherwise (`--mutate=oldradius`, Z′ = z₀, reaches only
0.00191). Z′ = 0.0020935 would fail it (0.0020935 cos κ = 0.00199999694 < z₀). ∎

The flow holds on K_f ⊇ X only, so B7 takes the value |Ẽ| ≤ C_E/n from it and the derivative from the majorant (Cauchy
on B5(1)'s box, as before): `--ce_deriv`. Both readings give the same n₀.

### 16.3 Checks and controls (`b5_flow.py`, at u* = 0.0081 and 0.0085; exit codes)

| check | 0.0081 | 0.0085 | bar |
|---|---|---|---|
| x ≥ n0_flow's value (`--cert`) | 9385.0 vs 5082.5 | 8605.2 vs 5003.5 | ≥ 0.995 × |
| x ≥ actual \|Z₁\| at the 37 panel ends (7 components) | min 1.16 | 1.17 | ≥ 1 − 10⁻⁴ |
| forcing density ≥ \|f_true\|\|dz/ds\| at the midpoints | min 2.15 | 2.26 | ≥ 1 − 10⁻³ |
| sup Mc of \|B\| ≥ B at 12 points of the disc, state moved 0.9 r_Y | max 0.775 | 0.773 | ≤ 1 |
| Jacobian against central differences of the field, 20 points, 9 blocks, series and cell matrix: worst relative error | 2.2×10⁻²¹ | 1.3×10⁻²⁰ | ≤ 10⁻¹² |
| the start of the path in the region of B5′: Z′ cos κ − z₀ | 9.2×10⁻⁸ | 9.2×10⁻⁸ | > 0 |
| the path in the region of B5(1): Z_B cos κ − u* | 2.0×10⁻⁵ | 1.7×10⁻⁶ | > 0 |

The Jacobian check compares the matrix the flow uses (the panel's series at σ = 0, h/2, h in turn, and the cell matrix
of the sup bound) with central differences (step 10⁻²⁰) of the field of `b5_formulas.zG0`, P′ = Φ/(2z) and C′ = [C
E₀]/2, at the box centre, block by block (P, Φ, C rows and columns). The 10⁻²⁰ of the series at σ > 0 is the midpoint of
ball arithmetic at second order in the box width: it does not change with 140 terms instead of 80, and is 3×10⁻³⁶ with a
box of 10⁻³⁰.

Controls at 0.0085, pieces 0.5 and 0.01 (exit 1 = caught): `fastsign` (x = 5×10¹²), `noC` (C-row forcing dropped),
`droppanel` (a hole in γ), `q10` (Mc, the second derivative, /10), `oldradius` (Z′ = z₀: the start is outside the
region), `dropCC` (the C ← C block of the Jacobian dropped: the Jacobian check gives 1.0 at C ← C), `dropPF` (the P ← Φ
coupling dropped: 1.0 at P ← Φ), `rcf09` (`--rcf=0.9`, a series disc inside the panel; every `--rcf` ≤ 1 is refused);
`noeps` exits 0 by design. B7 `--mutate=JD` and B5(2) `--mutate=sum` are caught at 0.0085. The second computation
`b5_flow_check.py` (no shared code with `b5_flow.py`; a value with a step-halving difference, not a certificate) on the
record of 0.0085: chain 8375.0 and exact flow 5535.7, both below the record's 8605.2 (record/chain 1.027, record/exact
flow 1.554; step halving changes them by 2.7×10⁻⁹; `b5_flow_check_u0.0085.json`, exit 0). Its controls `fastsign`,
`noforce`, `dropP` and `hole` exit 1 on this record.

### 16.4 The chain at u\* = 0.00850084 (every step with its record; all exit 0)

| link | rerun | result |
|---|---|---|
| B8 and (H8), κ₁ = 0.6282493 (ρ_max = 0.0089), d₀ = 10⁷ | `b8m_scan.py`, `b8m_h8.py` | closes, ratios ≤ 0.990; δ = (8.2×10⁻⁵, 145.55, 3.231, 6.463) ≤ δ_ref |
| B5(1), Z = 0.0089 | `b5_bounds.py --kappa1=0.6282493` | Λ = 0.9969, x_Φ(δ_ref) = 3.4×10⁵; R_Φ, R_C, T_F = 97.1, 3.44, 4.22 |
| B5(1), fixed edge z₀, Z′ = 0.0020936 | inside `b5_flow.py` (`--b5p`) | `b5_bounds_k0.3_Z0.0020936.json`: Λ = 0.4117; x′_P at z₀ 2.91 (2.76 at Z′ = z₀) |
| Lemma LC at Z_B = 0.0089 | `b8m_lc.py 4 73.89 --rA=2e-6 --rW=2e-6 --zb=0.0089 --lip --log=b8m_lc_K4_zb0.0089.json --lipout=b8m_lc_lip_zb0.0089.json` (appends to a new log) | record `b8m_lc_K4_zb0.0089.json`: closes (0.990), θ = 0.7870, d₀ = 3.59×10⁶ n⁻⁵ |
| Lemma J | `b8m_lcj.py --log=b8m_lc_K4_zb0.0089.json --L0=73.89 --zb=0.0089 --ustar=0.00850084` | PROVED, θ = 0.1878 (`b8m_lcj_zb0.0089_u0.0085.json`) |
| Lemma L | `b5_label.py --ZL=0.00850084`; `b5_label.py check --ZL=0.00850084` | ε_L = 0.373 (0.353); numerical 0.0565 ≤ certified 0.3744 |
| Lemma P | `b7_adjoint.py adjoint --xil=0.0922` | χ entries ~10²² |
| the flow, B5(2), B7 | `b5_flow.py`, `b5_jump.py --flow`, `b7_ift.py --step=5` | 8605.2, C_E = e^{71.757}, n₀ = e^{84.60}, C₇ = e^{62.709} |

B8 and (H8) ran with κ₁ = 0.6282493 (Z_B = 0.00889999947), Lemma LC and J with `--zb=0.0089` (κ₁ = 0.62824934). Nothing
depends on the difference: the path needs only |z| ≤ u*/cos κ = 0.008898.
(`hj_probe.py route2 73.89 --zb=0.0089 --ustar=0.00850084` runs the two lemma scripts in one command.) Lemma J reads u*
only through u* ≤ Z_B and u* n₀ > x_F²; the record carries its u*.

Missing for u\* up to 0.0091: the crude ball without the majorant (continuity along γ); Lemma LC and J at Z_B up to
0.0095 (they close to 0.0095 at ln 45 and fail at 0.0101; at 0.0098 and ln 80 a singular matrix); the lemma S
disc ends at 0.00914 (κ = 0.3, r_p = 0.14), so u* ≤ 0.0087; ε_L = 0.404 at 0.0091 (B7 needs ‖V‖‖V⁻¹‖ε_L < 1, so u* ≤
0.0115).

### 16.5 What stops u\* and what it would give

Double-precision flow (`data/n0_flow*.csv`, sampled forcing): Σx_Φ/u* = 2689, 2666, 2653 at 0.0081, 0.0087, 0.0091.
`python3 b5_flow.py estimate` moves the certified n₀ of the 0.0081 chain by the terms that change with u* (1/(2u*), (1 −
μ₊) ln u*, the flow sum, −ln(1 − R); adjoint, J(X), B8 held): **83.4 at 0.0087, 80.9 at 0.0091** (*conjecture*; the
chain here gives 84.60 at 0.0085).

### 16.6 Found on the way (reported, not fixed)

- B3_scope.md 10.6 and `n0_levers.py` use ‖R‖ = r; B7 certifies with ‖V‖‖V⁻¹‖ε_L (1.09 at 0.0125): the M = 1 rows from
  0.0125 to 0.04 (60.5 to 32.3) have no B7 test.
- Panels of interval matrices do not certify: the radius of a signed product of 7 × 7 interval matrices grows like
  e^{∫|A|} with the number of panels, so finer panels gave a worse bound (the first version). Exact Taylor series for B
  and ∫|A| ≤ 20 per panel avoid it. The arc step 0.15 is not the best: 0.2 rad gives 7799.8 at u* = 0.0081
  (`data/b5_flow.csv`, r_Y = 0.05, ∫|A| ≤ 26, made before B5′ had its working radius), which would lower C_E by 0.18;
  larger steps lose the bound to the radius.
- `data/b5_flow.csv` rows with Zp = 0.002 are the runs whose start lay outside the region of B5′; they are marked ok =
  False. The Zp = 0.0020936 rows are the repaired runs.
- The quadrature pieces are not at their limit: a run with pieces of 0.05 and 0.001 was not made.

### 16.7 Reproduce

From `solver/proof`; the 0.0081 chain is the same with
`--L0=85 --ustar=0.0081 --b5=b5_bounds_k0.3_Z0.0085.json --h8log=b8m_h8_K4_L73.89_d0_1e7.log --flowcsv=data/n0_flow.csv`
(pieces 0.5 and 0.01, 2.5 min; `--b5p=b5_bounds_k0.3_Z0.0020936_L85.json`), `b5_label.json`, `b7_adjoint.json` and
`--step=5`. The defaults of `b5_flow.py` are the options below; the first command takes 8.3 min on one core.

```
python3 b5_flow.py --node=0.1 --nodearc=0.002 --b5p=b5_bounds_k0.3_Z0.0020936.json --flowcsv=data/n0_flow_u0.0085.csv \
   --json=b5_flow_u0.0085.json --csv=data/b5_flow.csv
python3 b5_jump.py --b5=b5_bounds_k0.3_Z0.0089.json --label=b5_label_u0.0085.json --ustar=0.00850084 \
   --h8log=b8m_h8_K4_L73.89_d0_1e7_zb0.0089.json --flow=b5_flow_u0.0085.json --json=b5_jump_flow_u0.0085.json
python3 b7_ift.py --adj=b7_adjoint_u0.0085.json --label=b5_label_u0.0085.json --jump=b5_jump_flow_u0.0085.json \
   --ce_deriv=b5_jump_u0.0085.json --step=5 --json=b7_ift_flow_u0.0085.json
python3 b5_flow.py --jaconly                    # the Jacobian check alone, 10 s
python3 b5_flow.py --mutate=oldradius           # exit 1 (also dropCC, dropPF, rcf09, fastsign, noC, droppanel, q10)
python3 b5_flow_check.py --out=check.json       # the second computation, exit 0
```

## 17. The exact flow and continuity (#366)
*Scripts: `b5_labelflow.py` (new); options `--cont --r1 --xball --rp` of `b5_flow.py`, `--cont` of `b5_jump.py`, `--rp`
of `b5_label.py`, `--vtlip` of `b5_bounds.py`; `b7_ift.py` reads a flow label. Stored commands give the same output. §§2
to 16 are unchanged. An independent review ([B1_flow_review.md](B1_flow_review.md)) confirms the numbers and finds one
gap, closed in 17.6.*

### 17.1 Verdict
**Certified** (python-flint), conditional on Braaksma's theorem: Theorem B(1) holds for
every n ≥ **e^{79.60}**, |p_n −
p\*|_∞ ≤ **e^{58.301}**/n (§16: e^{84.60}, e^{62.709}), at u\* = 0.00919681 (ξ = 0.0959, Z_B = 0.0092, r_p = 0.141; grid
0.05). Steps 2 to 5 ran as far as lemma S's domain allows; the first inequality that stops u\* is lemma S's (17.4).

| | §16 | A | B | C |
|---|---|---|---|---|
| u\*, Z_B, r_p | 0.00850084, 0.0089, 0.14 | 0.00898704, 0.0090, 0.14 | 0.00908209, 0.0091, 0.14 | 0.00919681, 0.0092, 0.141 |
| ε_L: Groenwall → flow (harmonic ‖R‖) | 0.373 (0.687) | 0.398 → 0.0837 (0.154) | 0.403 → 0.0846 (0.156) | 0.409 → 0.0857 (0.158) |
| Σx_Φ/u\*: K_f; polydisc box | 8605 (arc) | polydisc only: 29012 | 18486; 30540 | 17405; 31383 |
| C_E (K_f) | e^{71.757} | e^{69.750} | e^{68.709} | e^{67.953} |
| ln n₀, ln C₇ | 84.60, 62.709 | 81.40, 60.091 | 80.35, 59.054 | 79.60, 58.301 |

Records: `b7_ift_cont_u0.00898704.json` (A), `b7_ift_cont_Kf_u0.00908209.json` (B),
`b7_ift_cont_Kf_L79_u0.00919681.json` (C), with the `b5_flow_cont*`, `b5_jump_cont*`, `b5_labelflow_*`, `b7_adjoint_u*`,
`b8m_*zb*` files of the same u\*. Of the 5.00 in ln n₀, ln C_E gives −4.45 (1/(2u\*)), −0.06 (u\*^{1−μ}) and +0.70 (the
flow sum, ×2.0); B7's (1 − ‖R‖), 0.31 → 0.84, and ‖ℓ̃‖(1 + ε) give −1.21; the rest is the 0.05 grid. ε_L no longer
limits u\*.

**The review's gap** (Δ = Y⁺ − Y_N is bounded only on lemma S's domain D, and the Cauchy discs of Lemma L′ and Theorem
F′ left it) is closed in 17.6: Δ is read on the path only, which lies in D, and the rerun without discs gives
e^{79.55} and e^{58.281}, so the numbers above hold.

**Status.** *Certified, conditional on Braaksma's theorem*: Theorem F′ (by hand) and the certified numbers rest on it,
as in §16; the forcing constants R_Φ, R_C, T_F and Lemma 3's residual are those of B5(1), not recomputed. The review's
own code agrees with the numbers and is not a second certificate. The code's checks: the raw label matrix of the
certified transport agrees with a double-precision flow to 1.4×10⁻⁸ (inside the ball), ε_flow ≥ the numerical label
variation (0.0600 against 0.0846 at 0.0091), and in the flow x ≥ the actual |Z₁| (min 1.17), the forcing ≥ the true
forcing (min 2.29), the Jacobian equals central differences to 2×10⁻¹⁸, and the sampled |B| is below its sup (max
ratio 0.986).

### 17.2 Lemma L with the exact flow
**Lemma L′ (certified).** Let 0 < u\* ≤ 0.0092 (the real segment (0, u\*] lies in lemma S's domain D) and p ∈ K_f
(half-width 1.2×10⁻⁹ about x̂, complex). In the coordinates of §2, ‖R̃(u\*)‖_∞ ≤ ε_flow = ‖H₁ − I‖ + ‖H₁‖ε₁ + ‖H₂s‖, and
the slow components of ψ at u\* are at most `flow_pt`, `flow_psC` per unit ‖ã(0)‖. On B5(1)'s box ‖R̃‖ ≤ ε_L (§2), which
B7 keeps for Cauchy's estimate (`epsL_deriv`).

*Proof.* (1) §2 on (0, z₁], z₁ = 0.0005: ‖ã(z₁) − ã(0)‖ ≤ ε₁‖ã(0)‖, ε₁ = 0.01888, and φ = e^{1/(2z)}ψ has |φ_P| ≤
1.2×10⁻⁹, |φ_C| ≤ 1.3×10⁻¹⁵ per unit |ã(0)|. (2) On [z₁, u\*] φ' = (A_sec − 1/(2z²))φ, the stiff term −1/2 per unit of
U = 1/z on the P and C rows only; A_sec = A_N + Δ, A_N = dF₀ at the formal series Y_N (exact series arithmetic), Δ the
tube of lemma S, read at the real points of the segment only. On a panel, X' = X(Ā + E) and T = X(h): Ā is the Taylor
polynomial of A_N (exact, K ≤ 40 terms); E holds the series tail of A_N (Cauchy on the disc |σ| ≤ 2h for Y_N alone,
which has no tube) and the effect of Δ (Cauchy in the state, on the polydisc r_Y = 0.2 about Y_N(z), at the real
points of the panel). |E_ij| ≤ ε is enclosed, and Lemma Π (17.6) gives T = X̄(h) + (G − I)X̄(h) with ‖G − I‖ ≤ ε_G (at
most 3.2×10⁻¹⁴ here). (3) ã(u\*) = H₁ã(z₁) + H₂s₁, H₁ = u\*^{−Λ}V⁻¹T_ΦΦVz₁^Λ, H₂ = u\*^{−Λ}V⁻¹T_{Φ,(P,C)}. ∎

The ± is an enclosure
(ball radius ≤ 4.6×10⁻³ in the raw label). The double-precision label variation is 0.0565, 0.0600 at 0.00850, 0.0091 and
0.0735, 0.1159, 0.1563, 0.1904 at 0.0115, 0.02, 0.03, 0.04 (`b5_label_numeric_far.json`, not bounds: Y± has no enclosure
there). Over the polydisc box of 10⁻⁶ the balls blow up (ε = 5.6, `b5_labelflow_u0.00898704_polydisc.json`): T and
z^{±Λ} both depend on p and ball arithmetic does not cancel it. So K_f carries the value and Groenwall the derivative.

### 17.3 The crude ball by continuity (`b5_flow.py --cont --r1`)
**Theorem F′ (proved; numbers certified).** γ′: the ray arg z = α = π/2 + κ from |z| =
z₀ = 0.002 to |z| = r₁, then the spiral |z| = u\*e^{−cθ}, c = ln(u\*/r₁)/α, θ from α to 0; |z| does not decrease on γ′.
Let n ≥ e^{L₀}, p ∈ K (K_f, or the box of radius 10⁻⁶ about X). Assume (a) lemma S on γ′ (which lies in D: 17.6);
(b) B5(1)'s constants R_Φ, R_C, T_F, ℓ, J_max, vt_lip over |z| ≤ Z_B ≥ u\* (no super-solution, no Λ); (c) (H8)(i) on
{|z| ≤ Z_B, 0 ≤ arg z ≤ α} (B8, Lemma D′, ρ_max = Z_B), and (H8)(ii) only through B5(1) at the edge z₀ (§16.2 (5)). Then
n|W_j| ≤ x_j on γ′.

*Proof.* Let s\* be the sup of s with |W_j| ≤ 2x_jm_j/n on γ′ up to s; s\* > 0 since W is analytic and the start data
are below x. On [0, s\*] the (P, Φ, C) system is §16.2 (1) to (4), with (4) by Lemma Π (17.6), and second-order terms
over the ball 2x ≤ XBALL = 2×10⁷ (the record checks XBALL ≥ 20 max x_j/m_j; margins 513 to 934). The b-mode: W_ϑ(s) =
K W_ϑ(s₀) + ∫K(dz/dt)Ξ dt, where |K| = (ρ_t/ρ_s)^{(n+1)/2}. As ρ does not decrease and dρ/ds = sin φ|dz/ds|, sin φ =
c/√(1 + c²) on the spiral and 1 on the ray, the integral is at most (2T_F/(n+1) + 2ε₀ vt_lip max|W|/m)/sin φ (only the
last window of relative length 10⁻³⁰ counts: the kernel is (1 − 10⁻³⁰)^{n/2} before it), and the start term decays:
x_ϑ = x′_v + 2T_F/sin φ + … = 22.3 on the ray and 298 on the spiral at c = 0.03, entering the C row as ½|C|x_ϑ. So
|W_j| ≤ x_j < 2x_j at s\*, the end. ∎

On an arc (c = 0) |K| = 1 and that integral is not small: §16 needed the crude ball for it. A steep
path grows the fast mode where tan θ < c. Coarse sums at u\* = 0.00850084 (K_f; the arc gives 9616.3) for c = 0.0057,
0.0121, 0.0252, 0.0501, 0.1, 0.15: 17514, 15536, 17157, 19359, 28062, 45520 (`b5_flow_cont_cscan_r*.json`). Continuity
costs ×1.6 at best (c ≈ 0.012) and ×1.8 at c = 0.025, +0.5 and +0.6 in ln n₀; the chains use c = 0.03. Tube ≤ 2.7×10⁻¹⁶
on the path, radB ≤ 3.6×10⁻⁷.

### 17.4 Past lemma S: the first inequality, and what the stored discs give
- **Lemma S's contraction** at r_p = 0.140, 0.141, 0.142, 0.143, 0.144: 0.9519, 0.9719, 0.9942, **1.0121**, 1.0332;
  domain |z| ≤ 0.00914, 0.00928, 0.00941, 0.00954, 0.00967 (`b5_bounds_rp_scan.txt`). So u\* < 0.00941 at best; at
  0.0115 and beyond there is no Y_N + η.
- **(H8)(ii)** δ_Φ at Z_B = 0.0090, 0.0091, 0.0092, 0.0093: 155.3, 168.1, 187.5, **281.1** against δ_ref,Φ = 200. B8 and
  Lemmas LC, J close at 0.0090 to 0.0092 (θ_LC = 0.8012, 0.8161, 0.8318; θ_J = 0.1909, 0.1940, 0.1972; B8 ratios ≤
  0.990). LC and J read the outer solution on (1, x\*], x\*² = n u\*: they need Z_B ≥ u\* in full mode, and B8's arc
  mode (|x| ≤ n^0.3) has neither that segment nor the matching path.
- **Lemma 6b₁'s discs** (A_certify.md 12.3) cover |z| from 0.00382 to 0.0528, arg z from 0 to 3π/4; the arc |z| = 0.0115
  is in row 7 (r = 16, n = 60). They are for the real box X only (start-box radius up to 1.8×10⁻⁵), in lemma D's
  variables (P, V, C), as Taylor coefficients per disc: B(σ) can be formed from them, but there is no complex polydisc
  for dR̃, dẼ and no formal-series tube. The gap is §§17.2 and 17.3 on discs, and lemma D over a complex box. Not
  attempted.

### 17.5 Chain C, controls, reported
The commands of chain C are in the header of `b5_labelflow.py` (the flows take 6 min each; `--tube=disc` makes the
records of 17.1 to 17.5). Every link exits 0 but `b5_bounds.py`, which exits 1: B5(1)'s super-solution is not
certified at Z_B = 0.0092 (Λ ≤ 1.0197). Theorem F′ takes only the constants of that record, and `b5_flow.py --cont`
and `b5_jump.py --cont` refuse a record without lemma S, the exact polynomials or the domain (r_p = 0.143: exit 1 in
both). A second run of the chain on the same machine gave every number bit for bit (17.6: also both flows of the path
code). Lemma P uses `--xil=0.0959` (u\* = 0.0959²; B7 does not check it). **Controls** (exit codes; unmutated runs
exit 0): `b5_labelflow.py --mutate=dropP|sign|cover|eps1` (P ← Φ term dropped; wrong sign of the exponent; discs past
lemma S's domain; ε₁ = 0): 1, 1, 1, 1. `b5_flow.py --cont` at u\* = 0.00898704, pieces 0.5, 0.01:
`--mutate=dropPF|dropCC|fastsign|noC|q10|droppanel|ball1` (ball1: XBALL = 1× the record's max x/m) all 1;
`--ustar=0.0092` (a path leaving Z_B) 1. `b5_jump.py --cont` with the flow of another u\*: 1. `b7_ift.py --mutate=JD`:
0 (its convention for "caught"). **Reported, not fixed:** §16's `b5_flow.py` (the disc code, the default without
`--cont`) adds the tube to A₀ as one ball for all σ and has discs that leave D (17.6); `--tube=path` removes both, but
§16's records were not rerun. The README, PROOF.md and C_selection.md quote 17.6's constants
since the second implementation agreed (2026-12-23).

### 17.6 The tube on the path only (closes the gap of 17.1)
*Code: `b5_flow.py --tube=path` (the default of `--cont`) and `b5_labelflow.py --tube=path` (the default);
`--tube=disc` is the old code and makes 17.1 to 17.5. New records: `b5_flow_cont_path_*`, `b5_labelflow_path_*`,
`b5_jump_cont_path_*`, `b7_ift_cont_path_*`. Y_N is a polynomial, so B_N has a Taylor series on every disc. Δ = Y⁺ −
Y_N is never expanded: it is read at points of the path.*

**The path lies in D.** D = {1/z ∈ U₀ + K} = {Im(1/z) ≤ 0, Im(1/z) ≤ Re(1/z) − U₀}, U₀ = √2/r_p² (A_certify.md 11.3);
for z = ρe^{iθ}: 0 ≤ θ ≤ π and U₀ρ ≤ cos θ + sin θ. D is closed and the bound holds on it, real segment included. Both
scripts test every panel in ball arithmetic and exit 1 when one leaves D (`in_domain_polar`: sin θ ≥ 0 and the
inequality at both ends of the panel, the right side being concave on [−π/4, 3π/4]; `in_domain_point`: the cone test
on the real segment, 1/z = U). At r_p = 0.141, γ′ has U₀ρ/(cos θ + sin θ) ≤ 0.9413 (at the corner r₁) and the real
segment has U₀u\* = 0.654. Only |Δ| ≤ ρ|z|^k is used, never Δ′: Φ/z, (C − 1)/z, S/(2z²) are algebraic in the state.

**Lemma Π.** Let Ā, E be continuous 7 × 7 matrices on [0, h], |E_ij| ≤ ε, and X̄' = X̄Ā, X' = X(Ā + E), X̄(0) = X(0) =
I. Then X = G X̄, ‖G(σ) − I‖ ≤ exp(∫₀^σ q) − 1 with q = 7ε‖X̄‖‖X̄⁻¹‖, and |X − X̄|_ij ≤ ‖G − I‖‖X̄‖ (‖·‖ the row-sum
norm). *Proof.* G = XX̄⁻¹ has G' = X(Ā + E)X̄⁻¹ − XX̄⁻¹X̄ĀX̄⁻¹ = G·X̄EX̄⁻¹, G(0) = I, and ‖X̄EX̄⁻¹‖ ≤ q. From G − I =
∫G X̄EX̄⁻¹: ‖G‖ ≤ exp∫q (Groenwall), then ‖G − I‖ ≤ ∫exp(∫₀^τ q)q dτ = exp∫q − 1. ∎ The stiff rows (P, C in L′: 1/2
per unit of U; Φ in F′: 1/2 on the ray, 1/(2u) on the arc) make ‖X̄⁻¹‖ = ‖Φ(s ← end)‖ large, so the lemma is used
**inside one panel**, never across panels: ‖X̄⁻¹‖ ≤ 20.6 in L′ and 8.9×10³ on the arcs of F′ (‖X̄‖ ≤ 2.2, 4.8), from
the Taylor model (X̄⁻¹' = −ĀX̄⁻¹, the same majorant) on 8 pieces of the panel.

**Use.** On a panel X' = X(Ā + E), Ā the Taylor polynomial of B_N plus the fast term, solved exactly. At the real
points σ ∈ [0, h], E is bounded by the sum of the series tail of B_N (Cauchy on |σ| ≤ rcf h for Y_N alone: no tube, no
ball), the tail of the fast term, and the effect of the tube and of the ball W (Cauchy in the state, on the polydisc
r_Y about Y_N(z), z on the panel). T = X̄(h) + (G − I)X̄(h); the forcing sums use |X̄| + ε_G‖X̄‖. On L′'s segment Y⁻ =
σ(Y⁺) on a box σ preserves.

**Every use of Δ** (16.2, 17.2, 17.3). (i) L′ (1), §2's Groenwall part, `b5_label.py` at z₁ and u\* (for
`epsL_deriv`): real cells (0, z], z ≤ u\* < 1/U₀, in D, no disc. (ii) L′ (2): the real segment, by Π. (iii) F′ (a):
γ′, by Π. (iv) F′ (b), B5(1)'s R_Φ, R_C, T_F, ℓ, J_max, vt_lip: ball enclosures over cells of {|z| ≤ Z_B, 0 ≤ arg z ≤
α} ⊂ D (Z_B = 0.0092 ≤ R₊ sin(3π/4 − α) = 0.00928). The cell at 0 is a square holding points of Im z < 0, but it only
encloses the sector's values; no estimate is made on it. (v) Second-order terms, Jacobian in p: Cauchy in the state
and in p (box 10⁻⁶), never in z. (vi) §16.2 (3), the disc of the path variable: none now.

| | 17.1 to 17.5 (discs) | path |
|---|---|---|
| ‖R̃(u\*)‖ ≤ ε_flow | 0.0856767070 | 0.0856767070 |
| largest entrywise E on a panel of F′ (K_f) | 3.56×10⁻⁷ | 3.73×10⁻⁸ (series tail 1.9×10⁻¹¹) |
| largest ε_G: F′ K_f (box) / L′ | none | 6.9×10⁻⁵ (1.1×10⁻⁴) / 3.2×10⁻¹⁴ |
| Σ_μ x_Φ/u\*, K_f (polydisc box) | 17404.7 (31383.2) | 17055.2 (29770.6) |
| ln C_E, ln n₀, ln C₇ | 67.953, 79.60, 58.301 | 67.932, 79.55, 58.281 |

Same panels, so only the treatment of Δ and of the series tail changed. The F′ sum falls by 2.0% (K_f) because E is
smaller: the old radius took Mc over the disc and the polydisc together. Unchanged checks: x ≥ the actual |Z₁| (min
1.184), forcing ≥ true forcing (2.557), Jacobian 7×10⁻²¹, sampled |B| ≤ sup (0.998). Two runs of each flow agree in
every key but the time.

**Controls** (1 = caught; unmutated 0). `b5_flow.py pertcheck`, a planted system with E aligned at the bound, in
double precision: observed 2.0×10⁻³ against the bound 0.83, 0; `--mutate=pertdiv` (ε_G/1000) 1. `b5_flow.py --cont`
(chain C, pieces 0.5, 0.01): `pathout` (last panel 0.02 rad below the axis), `dropPF`, `dropCC`, `fastsign`, `noC`,
`q10`, `droppanel`, `ball1`, `--ustar=0.0093`: all 1. `b5_labelflow.py`: `pathout`, `dropP`, `sign`, `eps1` and
(`--tube=disc`) `cover`: all 1. New, `--mutate=tube1e12` (the tube × 10¹²) moves the ball: F′ is refused (ε_G =
8×10²¹, 1); L′ gives ε_flow = 24.8 against 0.0857 (1). With `--tubefac=1e6`: F′ moves by 0.27%, L′ by 1.2×10⁻⁴.

**Status.** The gap is closed: L′ and F′ are *certified* (python-flint; Π by hand), conditional on Braaksma's theorem
only, at u\* = 0.00919681, L₀ = 79, n₀ = e^{79.55}, C₇ = e^{58.281} (17.1's e^{79.60} and e^{58.301} are weaker and
hold). Lemma Π, the test of D and their use in both scripts were read a second time (2026-12-23) and the runs repeated;
**A second implementation agrees** ([B1_path_review.md](B1_path_review.md); it shares none of this code): ε_flow =
0.0789, Σx_Φ = 13791, n₀ = e^{79.40}, C₇ = e^{58.103}. **The tube's constants:** both scripts take lemma S's η at the
zero's centre, for every p in K_f. Over K_f lemma S proves only a bound 10¹³ times larger, and with it `b5_flow.py`
stops (ε_G = 0.108). So the certificate of e^{79.55} and e^{58.281} over K_f is the second implementation's, which uses
the constants of the 2×10⁻⁶ box. The review's independent flow (`b5_flow_review.py flow`, exit 0) stays below
the path record (true/x ≤ 0.999 at the trace points). §16's records are the disc code, whose arcs reach arg z < 0: not
covered here; its flow with `--tube=path` gives 8602.4 against 8605.2 (`b5_flow_path_u0.00850084.json`; B5(2) and B7 not
rerun).
