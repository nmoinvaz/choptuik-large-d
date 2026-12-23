# B7(3), second reader (#364)

Status: draft. Step 1 below was written before `b7_M3.py` and B7_M3.md §§3 to 4 were opened.

## 1. The implicit function step in ℝ⁴, by hand (written blind)

**Coordinates.** p = p̂ + T H ξ, ξ ∈ B = [−1, 1]⁴ (Theorem A(3)'s parallelepiped X; H = diag(10⁻¹⁰, 10⁻¹⁰, 4×10⁻¹⁶,
4×10⁻¹⁶), T the tilt). g(p) = (Re J₁, Im J₁, Re J₃, Im J₃) = J_D, J_ν = D⁺_ν − conj D⁺_{−ν} at ξ = 0.3. Data of A(3): J_D(x̂)
and an interval matrix 𝒥 ⊇ ∂J_D/∂ξ over B (scaled). Polydisc 𝒫_r = {ξ ∈ ℂ⁴ : dist(ξ, B) ≤ r}. Cauchy: |∂_j f| ≤
sup_{𝒫_r}|f| / r.

**Objects.** Lemma P: J_ν = χ_ν·ψ(√u\*) with χ_ν ∈ ℂ¹³ holomorphic on 𝒫_r. Lemma L: ψ_Φ = e^{−1/2u\*} V u\*^Λ (I+R̃) S̃,
S̃ = V⁻¹k; the slow part of ψ is linear in S̃. Hence J_ν = ℓ̃_ν S̃ with ℓ̃ = ℓ̃₀(I+R̃) + ℓ̃_rest a 2 × 4 holomorphic
matrix, L := sup max_ν ‖ℓ̃_ν‖₁. B5(2): V⁻¹ L(Ψ_out) = (I+R̃) S̃ + Ẽ with |Ẽ|_∞ ≤ E_n = C_E/n. N := sup ‖(I+R̃)⁻¹‖_∞ ≤
1/(1−ε) for ε = sup ‖R̃‖_∞ < 1. Real p: everything is as certified. **Complex p (the polydisc) is needed for DQ only**
(below); call "κ-hypothesis" that ℓ̃, R̃, Ẽ are holomorphic on 𝒫_r with the sups L_r, ε_r, E_r above.

**(i) Reduction.** If L(Ψ_out) = 0 then S̃ = −(I+R̃)⁻¹Ẽ, so F := J_D + Q = 0 with Q := ℓ̃(I+R̃)⁻¹Ẽ. Uses N < 1/(1−ε) only
(no antisymmetry). |Q_ν| ≤ L N E_n =: Q_b on B (real p).

**(ii) Krawczyk and uniqueness.** F is C¹ on B if Q is. Q is holomorphic on 𝒫_r by the κ-hypothesis, so each real partial
of Re/Im Q_ν is bounded by D_Q := (L_r N_r E_r / r)(2 + N_r ε_r) (product rule; D(I+R̃)⁻¹ = −(I+R̃)⁻¹ DR̃ (I+R̃)⁻¹;
the 2 is Dℓ̃ and DẼ). F'(B) ⊂ 𝒥 + [−D_Q, D_Q]·𝟙𝟙ᵀ. With Y ≈ mid(𝒥)⁻¹ and F̂ = J_D(x̂) + [−Q_b, Q_b]⁴, for every row i
```
|(Y J_D(x̂))_i| + Q_b ‖Y_i‖₁ + Σ_j mag(I − Y𝒥)_ij + 4 D_Q ‖Y_i‖₁  <  1        (K(B) ⊂ int B)
```
gives exactly one zero ξ_n of F in B. Every selection zero is a zero of F by (i), so at most one p ∈ X solves L(Ψ_out) =
0. Error: 0 = J_D(ξ_n) + Q(ξ_n), J_D(ξ\*) = 0, so ξ_n − ξ\* = −M̄⁻¹Q with M̄ ∈ conv 𝒥 and ‖M̄⁻¹‖_∞ ≤ ‖Y‖/(1 − ‖I − Y𝒥‖).
So |ξ_n − ξ\*|_∞ ≤ ‖Y‖ Q_b/(1 − ‖I − Y𝒥‖), then multiply by T H. In a 2 × 2 code the inverse of an interval matrix is
taken by its determinant. In ℝ⁴ that is not available: use this Neumann form. ‖Y𝒥 − I‖ < 1 is implied by the test when Q = 0.
n enters through E_n only and Q_b, D_Q increase with it: passing at n₀ passes every n ≥ n₀.

**(iii) Existence by degree.** Let k = V S̃ be the label, k_{−ν} = −conj k_ν for real p (A1). Put M := V R̃ V⁻¹, so
L(Ψ_out) = (I+M) k + V Ẽ. g_t := [(I + tM) k + t V Ẽ]_{+ rows} : B → ℂ² ≅ ℝ⁴, t ∈ [0,1], continuous in (t, ξ).
*t = 0.* g₀ = k₊. k₊ = 0 ⇔ k = 0 (A1) ⇔ S̃ = 0 ⇒ J_D = 0, so g₀ has the single zero ξ\*. It is simple: DJ_D(ξ\*) =
ℓ̃ DS̃(ξ\*) because S̃(ξ\*) = 0, DJ_D is invertible (A(3)), so DS̃ and Dk are injective on ℝ⁴; Dk₋ = −conj Dk₊ (A1), so Dk₊
is injective. deg(g₀, B, 0) = ±1.
*Boundary.* For ξ ∈ ∂B, row ν of g_t: |g_{t,ν}| ≥ |k_ν| − t Σ_j |M_νj| |k_j| − t Σ_j |V_νj| E_n, and |k_j| ≤ |k₊|_∞ for all
four j by (A1). Let ρ₊ := max over the + rows of Σ_j |M_νj| (all four columns, the matrix **without** I). Then
|g_t|_∞ ≥ (1 − ρ₊)|k₊|_∞ − ‖V₊‖ E_n, ‖V₊‖ := max over + rows of Σ_j |V_νj|. And J_ν = ℓ̃_ν V⁻¹ k gives |k₊|_∞ ≥
max_ν |J_ν| / (‖ℓ̃_ν‖₁ ‖V⁻¹‖_∞) ≥ m_∂ / (L ‖V⁻¹‖_∞), m_∂ := min_{∂B} max_ν |J_ν|. In ℝ⁴ this min is not got by
subdividing 8 faces: with Y as in (ii), |J_D|_∞ ≥ |Y J_D|_∞ / ‖Y‖, and on the face ξ_j = ±1 the j-th entry of Y J_D(ξ) is ±1 + (Y J_D(x̂))_j + [(Y𝒥 − I)(ξ − ξ̂)]_j, so m_∂ ≥ (1 − |Y J_D(x̂)|_∞ − ‖Y𝒥−I‖_∞)/‖Y‖.
**Degree condition:** (1 − ρ₊) m_∂ / (L ‖V⁻¹‖) > ‖V₊‖ E_n. Then g_t ≠ 0 on ∂B for all t, deg(g₁) = ±1, g₁ has a zero in
B. g₁ = [L(Ψ_out)]₊; for real p, L(Ψ_out)₋ = −conj L(Ψ_out)₊ (A2), so L(Ψ_out) = 0 there.

**Where antisymmetry is used.** A1 (k = inner multiplier, real p): zeros of k₊ are zeros of k; Dk₊ injective; |k_j| ≤
|k₊|_∞ in the boundary estimate; |k₊|_∞ = |k|_∞ in the lower bound from J_D. A2 (the outer label, real p): only at
t = 1, to pass from [L]₊ = 0 to L = 0. Neither is needed for (i), (ii).

**The k-frame replacement is allowed, with one condition on what is bounded.** The bound |g_t| uses |(Mk)_ν| ≤ Σ_j|M_νj|
|k|_∞, so what must be < 1 is ρ₊, the abs row sum of the + rows of M = VR̃V⁻¹, entries both ++ and +−. The old test used
‖V‖‖V⁻¹‖‖R̃‖ ≥ ρ₊, a sufficient crude bound. It may be replaced by ρ₊ itself. A bound on the + rows of I + M would not do:
the identity cannot be moved into the estimate, because (1−t)I + t(I+M) = I + tM and its lower bound is 1 − tρ₊. Only if
"row sums at most 0.759" means ρ₊ ≤ 0.759 of M (not of I + M) is B7_M3.md's claim supported. Checked in step 3.
The tail of R̃ (Groenwall on (0, z_s]) is known only in ‖·‖_∞ in the S̃ frame, so it enters ρ₊ as ε_tail ‖V₊‖‖V⁻¹‖.
