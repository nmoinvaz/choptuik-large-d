import Mathlib

/-!
# Lemma B2(M) for the M-harmonic model (paper/math def:Mmodel and Lemma B2(M); FORMAL.md row 11; #1135)

def:Mmodel truncates p and m to the odd harmonics |μ| ≤ M (the space V) and b and c to the even harmonics |μ| ≤ M + 1
(the space W). Its products are the projected convolutions [c p] = `Meo c p`, [c b] = `Mee c b` and [p q] = `Moo p q`,
and ∂_θ is `Dθ`. With Y = (p, m, b, c), n = D − 2, A = x² − x[c ·] and B = x² + x[c ·] the model is

  x c_x = (n − 1)[c (b − 1)],   x b_x = [b [p² + m²]] − (n − 1)[b (b − 1)],
  A p_x = −ω x p_θ + (n − 1)[[c (b − 1)] p] − [c p] + (n/2)[c (p + m)],
  B m_x = −ω x m_θ − (n − 1)[[c (b − 1)] m] + [c m] − (n/2)[c (p + m)].

The sections `Model` to `Eigenbasis` hold for any normed spaces V, W over ℝ or ℂ and any continuous bilinear products
(`Products`). The section `Harmonic` builds def:Mmodel's products on the coefficients. What is proved:

1. `rhs_eqs`, `rhs_split`, `F1_slow`: `rhs` solves the four equations where A and B are invertible; rhs = n 𝓕₁ + 𝓕₀
   exactly; 𝓕₁ = 0 at (p, −p, 1, c) for every p and c.
2. `hasFDerivAt_F1`: if [1 b] = b and A, B are invertible, the Fréchet derivative of 𝓕₁ at (p, −p, 1, c) is `jac`.
3. `charpoly_jac`: charpoly 𝒥 = charpoly Λ_u · (X + 1/x)^{dim W} · X^{dim V + dim W}, Λ_u = ½(A⁻¹ − B⁻¹)[c ·].
4. `ell_jac`, `jac_right`: x δu + 2[[c δb] p] moves by Λ_u and δb by −1/x (left coordinates); 𝒥 maps the direction
   (δu, δv) = ([c a], x a) to the one of Λ_u a, multiplies `Yb β` by −1/x and kills (ν, −ν, 0, κ).
5. `jac_eq_zero_iff`, `jac_sq_eq_zero`: if x ≠ 0 and [c ·] is injective on V, the kernel of 𝒥 is δu = 0, δb = 0, and
   𝒥²h = 0 implies 𝒥h = 0, so the eigenvalue 0 is semisimple.
6. `lamU_of_eigenbasis`, `charpoly_jac_of_eigenbasis`, `charpoly_jac_const`: if [c ·] has a basis of eigenvectors with
   eigenvalues γᵢ and x² ≠ γᵢ², Λ_u has the same basis with eigenvalues λ_u(γᵢ) = γᵢ²/(x(x² − γᵢ²)) (`lam`), and
   charpoly 𝒥 = ∏ᵢ (X − λ_u(γᵢ)) · (X + 1/x)^{dim W} · X^{dim V + dim W}. For [c ·] = γ the first factor is
   (X − λ_u(γ))^{dim V}.
7. `harm`, `harm_one`, `cmat_herm`, `harm_eig`: def:Mmodel's products on V = ℂ^{odd |μ| ≤ M} and W = ℂ^{even |μ| ≤ M + 1}
   (`Od`, `Ev`); [1 b] = b; for real c (c₋ₖ = c̄ₖ, `IsReal`) the matrix (c_{μ−ν}) of [c ·] on V is Hermitian, and its
   eigenvectors are eigenvectors of [c ·].
8. `lemmaB2M`, `lemmaB2M_kernel`: for real c, x ≠ 0 and x² ≠ γᵢ², with γᵢ the eigenvalues of (c_{μ−ν}), the derivative
   of 𝓕₁ at (p, −p, 1, c) is `jac`, with characteristic polynomial ∏ᵢ (X − λ_u(γᵢ)) · (X + 1/x)^{#even} ·
   X^{#odd + #even}; if no γᵢ is 0, the kernel is (ν, −ν, 0, κ) and the eigenvalue 0 is semisimple. `card_Od_3`,
   `card_Ev_3`: #odd = 4 and #even = 5 at M = 3.

So Lemma B2(M) holds harmonic by harmonic only when [c ·] is a multiple of the identity, as for constant c. For c that
depends on θ, [c ·] couples the harmonics (`control_not_diagonal`), and λ_u is taken at the eigenvalues γᵢ of
(c_{μ−ν}). The count is dim V values λ_u, dim W values −1/x and dim V + dim W zeros, not one λ_u, one λ_b and two
zeros per harmonic (`control_count`).

`FastEigenvaluesMReal.lean` proves the rest of Lemma B2(M): the real system's Jacobian is the real form of `jac`
(`lemmaB2M_real`), #odd = M + 1 and #even = M + 2 for every odd M (`card_Od`, `card_Ev`), and min c ≤ γᵢ ≤ max c
(`eig_bounds`). Here they are evaluated at M = 1 and 3 only (`card_Od_1`, `card_Ev_1`, `card_Od_3`, `card_Ev_3`).

Controls, mutated statements proved false: `control_not_diagonal` (a real c with [c e^{iθ}] not a multiple of
e^{iθ}), `control_kernel_needs_injective` (at c = 0 the kernel is larger than δu = 0, δb = 0) and `control_count`
(no number k of harmonics gives the characteristic polynomial (X − λ_u)^k (X + 1/x)^k X^{2k} at M = 1).
-/

namespace DSS.FastEigenvaluesM

open Polynomial

noncomputable section

section Charpoly

variable {R M₁ M₂ ι : Type*} [Field R] [AddCommGroup M₁] [Module R M₁] [FiniteDimensional R M₁]
  [AddCommGroup M₂] [Module R M₂] [FiniteDimensional R M₂]

/-- **Block-triangular characteristic polynomial, lower form.** If f maps 0 × M₂ into 0 × M₂, its characteristic
polynomial is the product of those of its two diagonal blocks. -/
theorem charpoly_prod_of_snd (f : M₁ × M₂ →ₗ[R] M₁ × M₂) (h : ∀ y, (f (0, y)).1 = 0) :
    f.charpoly = (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂).charpoly *
      (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂).charpoly := by
  classical
  let b₁ := Module.finBasis R M₁
  let b₂ := Module.finBasis R M₂
  rw [← LinearMap.charpoly_toMatrix f (b₁.prod b₂),
    ← LinearMap.charpoly_toMatrix (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂) b₁,
    ← LinearMap.charpoly_toMatrix (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂) b₂]
  have hm : LinearMap.toMatrix (b₁.prod b₂) (b₁.prod b₂) f = Matrix.fromBlocks
      (LinearMap.toMatrix b₁ b₁ (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂)) 0
      (LinearMap.toMatrix b₁ b₂ (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂))
      (LinearMap.toMatrix b₂ b₂ (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂)) := by
    ext (i | i) (j | j) <;>
      simp [LinearMap.toMatrix_apply, Module.Basis.prod_repr_inl, Module.Basis.prod_repr_inr, Module.Basis.prod_apply, h]
  rw [hm, Matrix.charpoly_fromBlocks_zero₁₂]

/-- **Block-triangular characteristic polynomial, upper form.** If f maps M₁ × 0 into M₁ × 0, its characteristic
polynomial is the product of those of its two diagonal blocks. -/
theorem charpoly_prod_of_fst (f : M₁ × M₂ →ₗ[R] M₁ × M₂) (h : ∀ x, (f (x, 0)).2 = 0) :
    f.charpoly = (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂).charpoly *
      (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂).charpoly := by
  classical
  let b₁ := Module.finBasis R M₁
  let b₂ := Module.finBasis R M₂
  rw [← LinearMap.charpoly_toMatrix f (b₁.prod b₂),
    ← LinearMap.charpoly_toMatrix (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂) b₁,
    ← LinearMap.charpoly_toMatrix (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂) b₂]
  have hm : LinearMap.toMatrix (b₁.prod b₂) (b₁.prod b₂) f = Matrix.fromBlocks
      (LinearMap.toMatrix b₁ b₁ (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inl R M₁ M₂))
      (LinearMap.toMatrix b₂ b₁ (LinearMap.fst R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂)) 0
      (LinearMap.toMatrix b₂ b₂ (LinearMap.snd R M₁ M₂ ∘ₗ f ∘ₗ LinearMap.inr R M₁ M₂)) := by
    ext (i | i) (j | j) <;>
      simp [LinearMap.toMatrix_apply, Module.Basis.prod_repr_inl, Module.Basis.prod_repr_inr, Module.Basis.prod_apply, h]
  rw [hm, Matrix.charpoly_fromBlocks_zero₂₁]

/-- A map with a basis of eigenvectors has the characteristic polynomial ∏ (X − dᵢ). -/
theorem charpoly_of_eigenbasis [Fintype ι] [DecidableEq ι] (b : Module.Basis ι R M₁) (f : M₁ →ₗ[R] M₁) (d : ι → R)
    (h : ∀ i, f (b i) = d i • b i) : f.charpoly = ∏ i, (X - C (d i)) := by
  rw [← LinearMap.charpoly_toMatrix f b]
  have hm : LinearMap.toMatrix b b f = Matrix.diagonal d := by
    ext i j
    simp [LinearMap.toMatrix_apply, h, Matrix.diagonal_apply, Finsupp.single_apply, eq_comm]
    split_ifs with hij <;> simp_all
  rw [hm, Matrix.charpoly_diagonal]

/-- The characteristic polynomial of a • id is (X − a)^dim. -/
theorem charpoly_smul_id (a : R) : (a • LinearMap.id : M₁ →ₗ[R] M₁).charpoly = (X - C a) ^ Module.finrank R M₁ := by
  classical
  rw [charpoly_of_eigenbasis (Module.finBasis R M₁) _ (fun _ => a) (fun i => by simp),
    Finset.prod_const, Finset.card_univ, Fintype.card_fin]

end Charpoly


section Model

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]

/-- The data of def:Mmodel on the truncated spaces: V holds p and m (odd harmonics), W holds b and c (even harmonics).
`Meo c p = [c p]`, `Mee c b = [c b]` and `Moo p q = [p q]` are the projected products, `one` is the constant 1 of W and
`Dθ` is ∂_θ on V. -/
structure Products (𝕜 V W : Type*) [RCLike 𝕜] [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W]
    [NormedSpace 𝕜 W] where
  Meo : W →L[𝕜] V →L[𝕜] V
  Mee : W →L[𝕜] W →L[𝕜] W
  Moo : V →L[𝕜] V →L[𝕜] W
  one : W
  Dθ : V →L[𝕜] V

variable (P : Products 𝕜 V W)

/-- The operator x² − x[c ·] on the left of the p equation. -/
def Aop (x : 𝕜) (c : W) : V →L[𝕜] V := x ^ 2 • 1 - x • P.Meo c

/-- The operator x² + x[c ·] on the left of the m equation. -/
def Bop (x : 𝕜) (c : W) : V →L[𝕜] V := x ^ 2 • 1 + x • P.Meo c

/-- (p_x, m_x, b_x, c_x) of the M-harmonic model, Y = (p, m, b, c): the p and m equations are solved with
`Ring.inverse` of their left operators (the model's equations where those are invertible, `rhs_eqs`). -/
def rhs (n x ω : 𝕜) (Y : V × V × W × W) : V × V × W × W :=
  (Ring.inverse (Aop P x Y.2.2.2) (-(ω * x) • P.Dθ Y.1 + (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.1
      - P.Meo Y.2.2.2 Y.1 + (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1)),
   Ring.inverse (Bop P x Y.2.2.2) (-(ω * x) • P.Dθ Y.2.1 - (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.2.1
      + P.Meo Y.2.2.2 Y.2.1 - (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1)),
   x⁻¹ • (P.Mee Y.2.2.1 (P.Moo Y.1 Y.1 + P.Moo Y.2.1 Y.2.1) - (n - 1) • P.Mee Y.2.2.1 (Y.2.2.1 - P.one)),
   x⁻¹ • ((n - 1) • P.Mee Y.2.2.2 (Y.2.2.1 - P.one)))

/-- 𝓕₁, the coefficient of n in `rhs`. -/
def F1 (x : 𝕜) (Y : V × V × W × W) : V × V × W × W :=
  (Ring.inverse (Aop P x Y.2.2.2) (P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.1
      + (1 / 2 : 𝕜) • P.Meo Y.2.2.2 (Y.1 + Y.2.1)),
   Ring.inverse (Bop P x Y.2.2.2) (-P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.2.1
      - (1 / 2 : 𝕜) • P.Meo Y.2.2.2 (Y.1 + Y.2.1)),
   -(x⁻¹ • P.Mee Y.2.2.1 (Y.2.2.1 - P.one)),
   x⁻¹ • P.Mee Y.2.2.2 (Y.2.2.1 - P.one))

/-- 𝓕₀, the rest of `rhs`. -/
def F0 (x ω : 𝕜) (Y : V × V × W × W) : V × V × W × W :=
  (Ring.inverse (Aop P x Y.2.2.2) (-(ω * x) • P.Dθ Y.1 - P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.1
      - P.Meo Y.2.2.2 Y.1),
   Ring.inverse (Bop P x Y.2.2.2) (-(ω * x) • P.Dθ Y.2.1 + P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.2.1
      + P.Meo Y.2.2.2 Y.2.1),
   x⁻¹ • (P.Mee Y.2.2.1 (P.Moo Y.1 Y.1 + P.Moo Y.2.1 Y.2.1) + P.Mee Y.2.2.1 (Y.2.2.1 - P.one)),
   -(x⁻¹ • P.Mee Y.2.2.2 (Y.2.2.1 - P.one)))

/-- `rhs` solves def:Mmodel's four equations where x ≠ 0 and the left operators are invertible:
x²p_x − x[c p_x] = …, x²m_x + x[c m_x] = …, x b_x = …, x c_x = …. -/
theorem rhs_eqs (n x ω : 𝕜) (Y : V × V × W × W) (hx : x ≠ 0) (hA : IsUnit (Aop P x Y.2.2.2))
    (hB : IsUnit (Bop P x Y.2.2.2)) :
    x ^ 2 • (rhs P n x ω Y).1 - x • P.Meo Y.2.2.2 (rhs P n x ω Y).1
        = -(ω * x) • P.Dθ Y.1 + (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.1
          - P.Meo Y.2.2.2 Y.1 + (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1) ∧
      x ^ 2 • (rhs P n x ω Y).2.1 + x • P.Meo Y.2.2.2 (rhs P n x ω Y).2.1
        = -(ω * x) • P.Dθ Y.2.1 - (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.2.1
          + P.Meo Y.2.2.2 Y.2.1 - (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1) ∧
      x • (rhs P n x ω Y).2.2.1
        = P.Mee Y.2.2.1 (P.Moo Y.1 Y.1 + P.Moo Y.2.1 Y.2.1) - (n - 1) • P.Mee Y.2.2.1 (Y.2.2.1 - P.one) ∧
      x • (rhs P n x ω Y).2.2.2 = (n - 1) • P.Mee Y.2.2.2 (Y.2.2.1 - P.one) := by
  have ha : ∀ v, Aop P x Y.2.2.2 (Ring.inverse (Aop P x Y.2.2.2) v) = v := fun v => by
    simpa using DFunLike.congr_fun (Ring.mul_inverse_cancel _ hA) v
  have hb : ∀ v, Bop P x Y.2.2.2 (Ring.inverse (Bop P x Y.2.2.2) v) = v := fun v => by
    simpa using DFunLike.congr_fun (Ring.mul_inverse_cancel _ hB) v
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [← ha (-(ω * x) • P.Dθ Y.1 + (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.1
      - P.Meo Y.2.2.2 Y.1 + (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1))]
    simp [Aop, rhs]
  · rw [← hb (-(ω * x) • P.Dθ Y.2.1 - (n - 1) • P.Meo (P.Mee Y.2.2.2 (Y.2.2.1 - P.one)) Y.2.1
      + P.Meo Y.2.2.2 Y.2.1 - (n / 2) • P.Meo Y.2.2.2 (Y.1 + Y.2.1))]
    simp [Bop, rhs]
  · simp [rhs, smul_smul, hx]
  · simp [rhs, smul_smul, hx]

/-- **The order-n part.** rhs = n 𝓕₁ + 𝓕₀ for every n, x, ω and Y. -/
theorem rhs_split (n x ω : 𝕜) (Y : V × V × W × W) : rhs P n x ω Y = n • F1 P x Y + F0 P x ω Y := by
  simp only [rhs, F1, F0, Prod.smul_mk, Prod.mk_add_mk]
  refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext ?_ ?_)) <;> dsimp only
  · rw [← (Ring.inverse (Aop P x Y.2.2.2)).map_smul n, ← (Ring.inverse (Aop P x Y.2.2.2)).map_add]
    congr 1
    module
  · rw [← (Ring.inverse (Bop P x Y.2.2.2)).map_smul n, ← (Ring.inverse (Bop P x Y.2.2.2)).map_add]
    congr 1
    module
  · module
  · module

/-- **The slow manifold.** 𝓕₁ vanishes at b = 1, m = −p, for every p and c. -/
theorem F1_slow (x : 𝕜) (p : V) (c : W) : F1 P x (p, -p, P.one, c) = 0 := by
  simp [F1]

/-- [[c δb] p], the coupling of δb into the p and m equations. -/
def Kop (c : W) (p : V) : W →L[𝕜] V := (P.Meo.flip p).comp (P.Mee c)

/-- The Jacobian of 𝓕₁ at (p, −p, 1, c), with A⁻¹, B⁻¹ the inverses of the left operators:
(δp, δm, δb, δc) ↦ (A⁻¹(K δb + ½[c(δp + δm)]), B⁻¹(K δb − ½[c(δp + δm)]), −δb/x, [c δb]/x). -/
def jac (x : 𝕜) (p : V) (c : W) : (V × V × W × W) →L[𝕜] (V × V × W × W) :=
  let πp := ContinuousLinearMap.fst 𝕜 V (V × W × W)
  let πm := (ContinuousLinearMap.fst 𝕜 V (W × W)).comp (ContinuousLinearMap.snd 𝕜 V (V × W × W))
  let πb := (ContinuousLinearMap.fst 𝕜 W W).comp
    ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp (ContinuousLinearMap.snd 𝕜 V (V × W × W)))
  ((Ring.inverse (Aop P x c)).comp ((Kop P c p).comp πb + (1 / 2 : 𝕜) • (P.Meo c).comp (πp + πm))).prod
    (((Ring.inverse (Bop P x c)).comp ((Kop P c p).comp πb - (1 / 2 : 𝕜) • (P.Meo c).comp (πp + πm))).prod
      (((-x⁻¹) • πb).prod (x⁻¹ • (P.Mee c).comp πb)))

theorem jac_apply (x : 𝕜) (p : V) (c : W) (h : V × V × W × W) :
    jac P x p c h = (Ring.inverse (Aop P x c) (P.Meo (P.Mee c h.2.2.1) p + (1 / 2 : 𝕜) • P.Meo c (h.1 + h.2.1)),
      Ring.inverse (Bop P x c) (P.Meo (P.Mee c h.2.2.1) p - (1 / 2 : 𝕜) • P.Meo c (h.1 + h.2.1)),
      -(x⁻¹ • h.2.2.1), x⁻¹ • P.Mee c h.2.2.1) := by
  simp [jac, Kop]

end Model

section Deriv

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)

/-- **The Jacobian.** At (p, −p, 1, c), where [1 · w] = w on W and the left operators x² ∓ x[c ·] are invertible, the
Fréchet derivative of 𝓕₁ is `jac x p c`. -/
theorem hasFDerivAt_F1 [FiniteDimensional 𝕜 V] (x : 𝕜) (p : V) (c : W) (hone : ∀ w, P.Mee P.one w = w)
    (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c)) :
    HasFDerivAt (F1 P x) (jac P x p c) (p, -p, P.one, c) := by
  have : CompleteSpace V := FiniteDimensional.complete 𝕜 V
  set Y₀ : V × V × W × W := (p, -p, P.one, c) with hY₀
  have hp : HasFDerivAt (fun Y : V × V × W × W => Y.1) (ContinuousLinearMap.fst 𝕜 V (V × W × W)) Y₀ :=
    hasFDerivAt_fst
  have hm : HasFDerivAt (fun Y : V × V × W × W => Y.2.1)
      ((ContinuousLinearMap.fst 𝕜 V (W × W)).comp (ContinuousLinearMap.snd 𝕜 V (V × W × W))) Y₀ :=
    ((ContinuousLinearMap.fst 𝕜 V (W × W)).comp (ContinuousLinearMap.snd 𝕜 V (V × W × W))).hasFDerivAt
  have hb : HasFDerivAt (fun Y : V × V × W × W => Y.2.2.1)
      ((ContinuousLinearMap.fst 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))) Y₀ :=
    ((ContinuousLinearMap.fst 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))).hasFDerivAt
  have hc : HasFDerivAt (fun Y : V × V × W × W => Y.2.2.2)
      ((ContinuousLinearMap.snd 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))) Y₀ :=
    ((ContinuousLinearMap.snd 𝕜 W W).comp ((ContinuousLinearMap.snd 𝕜 V (W × W)).comp
        (ContinuousLinearMap.snd 𝕜 V (V × W × W)))).hasFDerivAt
  have hAd : DifferentiableAt 𝕜 (fun Y : V × V × W × W => Aop P x Y.2.2.2) Y₀ := by
    unfold Aop; fun_prop
  have hBd : DifferentiableAt 𝕜 (fun Y : V × V × W × W => Bop P x Y.2.2.2) Y₀ := by
    unfold Bop; fun_prop
  have hAi := ((differentiableAt_inverse (𝕜 := 𝕜) hA).comp Y₀ hAd).hasFDerivAt
  have hBi := ((differentiableAt_inverse (𝕜 := 𝕜) hB).comp Y₀ hBd).hasFDerivAt
  have hcb := P.Mee.hasFDerivAt_of_bilinear hc (hb.sub_const P.one)
  have hs1 := (P.Meo.hasFDerivAt_of_bilinear hcb hp).add
    ((P.Meo.hasFDerivAt_of_bilinear hc (hp.add hm)).const_smul (1 / 2 : 𝕜))
  have hs2 := ((P.Meo.hasFDerivAt_of_bilinear hcb hm).neg).sub
    ((P.Meo.hasFDerivAt_of_bilinear hc (hp.add hm)).const_smul (1 / 2 : 𝕜))
  have h1 := hAi.clm_apply hs1
  have h2 := hBi.clm_apply hs2
  have h3 := ((P.Mee.hasFDerivAt_of_bilinear hb (hb.sub_const P.one)).const_smul x⁻¹).neg
  have h4 := hcb.const_smul x⁻¹
  refine (h1.prodMk (h2.prodMk (h3.prodMk h4))).congr_fderiv ?_
  clear h1 h2 h3 h4 hs1 hs2 hcb hAi hBi hAd hBd hp hm hb hc
  refine ContinuousLinearMap.ext fun h => ?_
  simp only [hY₀]
  simp [jac_apply, hone]

end Deriv

section Spectrum

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)

/-- The change of variables (δp, δm, δb, δc) ↦ ((δu, δb), (δv, δc)), δu = δp + δm, δv = δp − δm. -/
def Φ : (V × V × W × W) ≃ₗ[𝕜] (V × W) × (V × W) where
  toFun Y := ((Y.1 + Y.2.1, Y.2.2.1), (Y.1 - Y.2.1, Y.2.2.2))
  invFun Z := ((2 : 𝕜)⁻¹ • (Z.1.1 + Z.2.1), (2 : 𝕜)⁻¹ • (Z.1.1 - Z.2.1), Z.1.2, Z.2.2)
  map_add' a b := by
    refine Prod.ext (Prod.ext ?_ rfl) (Prod.ext ?_ rfl) <;> dsimp only [Prod.fst_add, Prod.snd_add] <;> abel
  map_smul' t a := by
    refine Prod.ext (Prod.ext ?_ rfl) (Prod.ext ?_ rfl) <;> simp [smul_add, smul_sub]
  left_inv Y := by
    refine Prod.ext ?_ (Prod.ext ?_ rfl) <;> dsimp only <;> module
  right_inv Z := by
    refine Prod.ext (Prod.ext ?_ rfl) (Prod.ext ?_ rfl) <;> dsimp only <;> module

/-- Λ_u = ½(A⁻¹ − B⁻¹)[c ·], the fast block of δu = δp + δm. -/
def lamU (x : 𝕜) (c : W) : V →L[𝕜] V :=
  (1 / 2 : 𝕜) • ((Ring.inverse (Aop P x c) - Ring.inverse (Bop P x c)).comp (P.Meo c))

/-- **The characteristic polynomial of the full block.** For every x, p and c:
charpoly 𝒥 = charpoly Λ_u · (X + 1/x)^{dim W} · X^{dim V + dim W}. -/
theorem charpoly_jac [FiniteDimensional 𝕜 V] [FiniteDimensional 𝕜 W] (x : 𝕜) (p : V) (c : W) :
    (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W)).charpoly =
      (lamU P x c : V →ₗ[𝕜] V).charpoly * (X - C (-x⁻¹)) ^ Module.finrank 𝕜 W *
        X ^ (Module.finrank 𝕜 V + Module.finrank 𝕜 W) := by
  set J' := (Φ (𝕜 := 𝕜) (V := V) (W := W)).conj (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W))
    with hJ'
  have h0 : LinearMap.snd 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inr 𝕜 (V × W) (V × W) = 0 := by
    refine LinearMap.ext fun z => ?_
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]
  have h1 : LinearMap.fst 𝕜 V W ∘ₗ (LinearMap.fst 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inl 𝕜 (V × W) (V × W)) ∘ₗ
      LinearMap.inl 𝕜 V W = (lamU P x c : V →ₗ[𝕜] V) := by
    refine LinearMap.ext fun u => ?_
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply, lamU]
    module
  have h2 : LinearMap.snd 𝕜 V W ∘ₗ (LinearMap.fst 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inl 𝕜 (V × W) (V × W)) ∘ₗ
      LinearMap.inr 𝕜 V W = (-x⁻¹) • LinearMap.id := by
    refine LinearMap.ext fun b => ?_
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]
  have h3 : ∀ u, ((LinearMap.fst 𝕜 (V × W) (V × W) ∘ₗ J' ∘ₗ LinearMap.inl 𝕜 (V × W) (V × W)) (u, 0)).2 = 0 := by
    intro u
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]
  rw [← LinearEquiv.charpoly_conj (Φ (𝕜 := 𝕜) (V := V) (W := W)), ← hJ', charpoly_prod_of_snd J',
    charpoly_prod_of_fst _ h3, h0, h1, h2, charpoly_smul_id, LinearMap.charpoly_zero, Module.finrank_prod]
  · rintro ⟨v, w⟩
    simp [hJ', LinearEquiv.conj_apply, Φ, jac_apply]

end Spectrum

section Eigen

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)

theorem inverse_apply_cancel {T : V →L[𝕜] V} (hT : IsUnit T) (v : V) : Ring.inverse T (T v) = v := by
  simpa using DFunLike.congr_fun (Ring.inverse_mul_cancel _ hT) v

theorem apply_inverse_cancel {T : V →L[𝕜] V} (hT : IsUnit T) (v : V) : T (Ring.inverse T v) = v := by
  simpa using DFunLike.congr_fun (Ring.mul_inverse_cancel _ hT) v

/-- A⁻¹[c v] = x A⁻¹ v − v/x, from x[c v] = x² v − A v. -/
theorem invA_C (x : 𝕜) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (v : V) :
    Ring.inverse (Aop P x c) (P.Meo c v) = x • Ring.inverse (Aop P x c) v - x⁻¹ • v := by
  have h : P.Meo c v = x • v - x⁻¹ • Aop P x c v := by
    have hA' : Aop P x c v = x ^ 2 • v - x • P.Meo c v := by simp [Aop]
    rw [hA', smul_sub, smul_smul, smul_smul, show x⁻¹ * x ^ 2 = x by field_simp,
      inv_mul_cancel₀ hx, one_smul]
    abel
  rw [h, map_sub, map_smul, map_smul, inverse_apply_cancel hA]

/-- B⁻¹[c v] = v/x − x B⁻¹ v, from x[c v] = B v − x² v. -/
theorem invB_C (x : 𝕜) (c : W) (hx : x ≠ 0) (hB : IsUnit (Bop P x c)) (v : V) :
    Ring.inverse (Bop P x c) (P.Meo c v) = x⁻¹ • v - x • Ring.inverse (Bop P x c) v := by
  have h : P.Meo c v = x⁻¹ • Bop P x c v - x • v := by
    have hB' : Bop P x c v = x ^ 2 • v + x • P.Meo c v := by simp [Bop]
    rw [hB', smul_add, smul_smul, smul_smul, show x⁻¹ * x ^ 2 = x by field_simp,
      inv_mul_cancel₀ hx, one_smul]
    abel
  rw [h, map_sub, map_smul, map_smul, inverse_apply_cancel hB]

/-- [c ·] commutes with A⁻¹. -/
theorem Meo_invA (x : 𝕜) (c : W) (hA : IsUnit (Aop P x c)) (w : V) :
    P.Meo c (Ring.inverse (Aop P x c) w) = Ring.inverse (Aop P x c) (P.Meo c w) := by
  obtain ⟨u, rfl⟩ : ∃ u, w = Aop P x c u := ⟨_, (apply_inverse_cancel hA w).symm⟩
  have hcomm : P.Meo c (Aop P x c u) = Aop P x c (P.Meo c u) := by simp [Aop]
  rw [inverse_apply_cancel hA, hcomm, inverse_apply_cancel hA]

/-- [c ·] commutes with B⁻¹. -/
theorem Meo_invB (x : 𝕜) (c : W) (hB : IsUnit (Bop P x c)) (w : V) :
    P.Meo c (Ring.inverse (Bop P x c) w) = Ring.inverse (Bop P x c) (P.Meo c w) := by
  obtain ⟨u, rfl⟩ : ∃ u, w = Bop P x c u := ⟨_, (apply_inverse_cancel hB w).symm⟩
  have hcomm : P.Meo c (Bop P x c u) = Bop P x c (P.Meo c u) := by simp [Bop]
  rw [inverse_apply_cancel hB, hcomm, inverse_apply_cancel hB]

/-- x δu + 2[[c δb] p], the left coordinate of the λ_u block (the paper's x δu + 2cp δb). -/
def ell (x : 𝕜) (p : V) (c : W) (h : V × V × W × W) : V :=
  x • (h.1 + h.2.1) + (2 : 𝕜) • Kop P c p h.2.2.1

/-- **Left coordinates.** x δu + 2[[c δb] p] moves by Λ_u, and δb by −1/x. -/
theorem ell_jac (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (h : V × V × W × W) :
    ell P x p c (jac P x p c h) = lamU P x c (ell P x p c h) ∧ (jac P x p c h).2.2.1 = (-x⁻¹) • h.2.2.1 := by
  refine ⟨?_, by simp [jac_apply]⟩
  simp [ell, jac_apply, lamU, Kop, invA_C P x c hx hA, invB_C P x c hx hB]
  module

/-- The λ_b direction, δu = −(2/x) K β, δv = 0, δb = β, δc = −[c β]. -/
def Yb (x : 𝕜) (p : V) (c : W) (β : W) : V × V × W × W :=
  (-(x⁻¹ • Kop P c p β), -(x⁻¹ • Kop P c p β), β, -P.Mee c β)

/-- The λ_u directions, (δu, δv) = ([c a], x a), δb = δc = 0. -/
def Yu (x : 𝕜) (c : W) (a : V) : V × V × W × W :=
  ((1 / 2 : 𝕜) • (P.Meo c a + x • a), (1 / 2 : 𝕜) • (P.Meo c a - x • a), 0, 0)

/-- **Right eigenvectors.** 𝒥 Y_u(a) = Y_u(Λ_u a), 𝒥 Y_b(β) = −Y_b(β)/x, and 𝒥 kills (ν, −ν, 0, κ) (δv and δc). -/
theorem jac_right (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c)) :
    (∀ a, jac P x p c (Yu P x c a) = Yu P x c (lamU P x c a)) ∧
    (∀ β, jac P x p c (Yb P x p c β) = (-x⁻¹) • Yb P x p c β) ∧
    (∀ ν κ, jac P x p c (ν, -ν, 0, κ) = 0) := by
  refine ⟨fun a => ?_, fun β => ?_, fun ν κ => by simp [jac_apply]⟩
  · refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext (by simp [Yu, jac_apply]) (by simp [Yu, jac_apply])))
    · simp [Yu, jac_apply, lamU, Meo_invA P x c hA, Meo_invB P x c hB, invA_C P x c hx hA, invB_C P x c hx hB]
      module
    · simp [Yu, jac_apply, lamU, Meo_invA P x c hA, Meo_invB P x c hB, invA_C P x c hx hA, invB_C P x c hx hB]
      module
  · refine Prod.ext ?_ (Prod.ext ?_ (Prod.ext (by simp [Yb, jac_apply]) (by simp [Yb, jac_apply])))
    · simp [Yb, jac_apply, Kop, invA_C P x c hx hA]
      match_scalars <;> field_simp <;> ring
    · simp [Yb, jac_apply, Kop, invB_C P x c hx hB]
      match_scalars <;> field_simp <;> ring

end Eigen

section Kernel

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)

/-- Λ_u is injective when [c ·] is: Λ_u a = 0 gives A z = B z for z = B⁻¹[c a], so 2x[c z] = 0. -/
theorem lamU_injective (x : 𝕜) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (hC : Function.Injective (P.Meo c)) : Function.Injective (lamU P x c) := by
  refine (injective_iff_map_eq_zero (lamU P x c)).2 fun a ha => ?_
  set w := P.Meo c a with hw
  set z := Ring.inverse (Bop P x c) w with hz
  have hBz : Bop P x c z = w := apply_inverse_cancel hB w
  have hAz : Ring.inverse (Aop P x c) w = z := by simpa [lamU, sub_eq_zero] using ha
  have hAz' : Aop P x c z = w := by rw [← hAz, apply_inverse_cancel hA]
  have hCz : P.Meo c z = 0 := by
    have h2 : Aop P x c z - Bop P x c z = (-(2 * x)) • P.Meo c z := by
      simp [Aop, Bop]
      module
    rw [hAz', hBz, sub_self] at h2
    exact (smul_eq_zero.1 h2.symm).resolve_left (by simp [hx])
  have hz0 : z = 0 := hC (by rw [hCz, map_zero])
  have hw0 : w = 0 := by rw [← hBz, hz0, map_zero]
  exact hC (by rw [map_zero]; exact hw0)

/-- **The kernel.** If [c ·] is injective, 𝒥 h = 0 exactly when δp + δm = 0 and δb = 0: the kernel is the set of
(ν, −ν, 0, κ), the directions δv and δc. -/
theorem jac_eq_zero_iff (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (hC : Function.Injective (P.Meo c)) (h : V × V × W × W) :
    jac P x p c h = 0 ↔ h.1 + h.2.1 = 0 ∧ h.2.2.1 = 0 := by
  constructor
  · intro h0
    have hb : h.2.2.1 = 0 := by
      have := congrArg (fun Y : V × V × W × W => Y.2.2.1) h0
      simpa [jac_apply, hx] using this
    have hl := (ell_jac P x p c hx hA hB h).1
    rw [h0] at hl
    have hl0 : ell P x p c h = 0 :=
      lamU_injective P x c hx hA hB hC (by rw [← hl, map_zero]; simp [ell])
    have h3 : x • (h.1 + h.2.1) = 0 := by
      simpa only [ell, hb, map_zero, smul_zero, add_zero] using hl0
    exact ⟨(smul_eq_zero.1 h3).resolve_left hx, hb⟩
  · rintro ⟨hu, hb⟩
    simp [jac_apply, hu, hb]

/-- **The eigenvalue 0 is semisimple.** If [c ·] is injective, 𝒥² h = 0 implies 𝒥 h = 0. -/
theorem jac_sq_eq_zero (x : 𝕜) (p : V) (c : W) (hx : x ≠ 0) (hA : IsUnit (Aop P x c)) (hB : IsUnit (Bop P x c))
    (hC : Function.Injective (P.Meo c)) (h : V × V × W × W) (hh : jac P x p c (jac P x p c h) = 0) :
    jac P x p c h = 0 := by
  obtain ⟨hu, hb⟩ := (jac_eq_zero_iff P x p c hx hA hB hC _).1 hh
  have hb' : h.2.2.1 = 0 := by simpa [jac_apply, hx] using hb
  have e : (jac P x p c h).1 + (jac P x p c h).2.1 = lamU P x c (h.1 + h.2.1) := by
    simp [jac_apply, hb', lamU]
    module
  rw [e] at hu
  exact (jac_eq_zero_iff P x p c hx hA hB hC h).2
    ⟨lamU_injective P x c hx hA hB hC (hu.trans (map_zero _).symm), hb'⟩

end Kernel

section Eigenbasis

variable {𝕜 : Type*} [RCLike 𝕜]
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace 𝕜 V] [NormedAddCommGroup W] [NormedSpace 𝕜 W]
variable (P : Products 𝕜 V W)

/-- An operator with a basis of eigenvectors and no zero eigenvalue is a unit, and its inverse divides each
eigenvector by its eigenvalue. -/
theorem isUnit_of_eigenbasis [FiniteDimensional 𝕜 V] {ι : Type*} [Fintype ι] (e : Module.Basis ι 𝕜 V)
    (T : V →L[𝕜] V) (d : ι → 𝕜) (hT : ∀ i, T (e i) = d i • e i) (hd : ∀ i, d i ≠ 0) :
    IsUnit T ∧ ∀ i, Ring.inverse T (e i) = (d i)⁻¹ • e i := by
  let S : V →L[𝕜] V := LinearMap.toContinuousLinearMap (e.constr 𝕜 fun i => (d i)⁻¹ • e i)
  have hS : ∀ i, S (e i) = (d i)⁻¹ • e i := fun i => e.constr_basis 𝕜 (fun i => (d i)⁻¹ • e i) i
  have hTS : T * S = 1 := by
    apply ContinuousLinearMap.coe_injective
    refine e.ext fun i => ?_
    simp [hS, hT, smul_smul, hd i]
  have hST : S * T = 1 := by
    apply ContinuousLinearMap.coe_injective
    refine e.ext fun i => ?_
    simp [hS, hT, smul_smul, hd i]
  let u : (V →L[𝕜] V)ˣ := ⟨T, S, hTS, hST⟩
  have hinv : Ring.inverse T = S := by
    rw [show T = (u : V →L[𝕜] V) from rfl, Ring.inverse_unit]
    rfl
  exact ⟨⟨u, rfl⟩, fun i => by rw [hinv, hS]⟩

/-- The fast eigenvalue λ_u(γ) = γ²/(x (x² − γ²)) at an eigenvalue γ of [c ·]. -/
def lam (x γ : 𝕜) : 𝕜 := γ ^ 2 / (x * (x ^ 2 - γ ^ 2))

/-- **Λ_u on an eigenbasis of [c ·].** If [c eᵢ] = γᵢ eᵢ, x ≠ 0 and x² ≠ γᵢ², the left operators are invertible and
Λ_u eᵢ = λ_u(γᵢ) eᵢ. -/
theorem lamU_of_eigenbasis [FiniteDimensional 𝕜 V] {ι : Type*} [Fintype ι] (e : Module.Basis ι 𝕜 V) (x : 𝕜)
    (c : W) (γ : ι → 𝕜) (hC : ∀ i, P.Meo c (e i) = γ i • e i) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ γ i ^ 2) :
    IsUnit (Aop P x c) ∧ IsUnit (Bop P x c) ∧ ∀ i, lamU P x c (e i) = lam x (γ i) • e i := by
  have h1 : ∀ i, x - γ i ≠ 0 := fun i h => hγ i (by rw [sub_eq_zero.1 h])
  have h2 : ∀ i, x + γ i ≠ 0 := fun i h => hγ i (by rw [eq_neg_of_add_eq_zero_left h]; ring)
  have hAe : ∀ i, Aop P x c (e i) = (x * (x - γ i)) • e i := fun i => by
    simp [Aop, hC, smul_smul]
    module
  have hBe : ∀ i, Bop P x c (e i) = (x * (x + γ i)) • e i := fun i => by
    simp [Bop, hC, smul_smul]
    module
  obtain ⟨hA, hAi⟩ := isUnit_of_eigenbasis e _ _ hAe fun i => mul_ne_zero hx (h1 i)
  obtain ⟨hB, hBi⟩ := isUnit_of_eigenbasis e _ _ hBe fun i => mul_ne_zero hx (h2 i)
  refine ⟨hA, hB, fun i => ?_⟩
  have hl : lamU P x c (e i) = (1 / 2 : 𝕜) • (Ring.inverse (Aop P x c) (P.Meo c (e i))
      - Ring.inverse (Bop P x c) (P.Meo c (e i))) := rfl
  have := h1 i
  have := h2 i
  have : x ^ 2 - γ i ^ 2 ≠ 0 := sub_ne_zero.2 (hγ i)
  rw [hl, hC, map_smul, map_smul, hAi, hBi]
  unfold lam
  match_scalars
  field_simp
  ring

/-- **Lemma B2(M), eigenvalues.** If [c ·] has a basis of eigenvectors with eigenvalues γᵢ, x ≠ 0 and x² ≠ γᵢ², the
Jacobian of 𝓕₁ at (p, −p, 1, c) has the characteristic polynomial
∏ᵢ (X − λ_u(γᵢ)) · (X + 1/x)^{dim W} · X^{dim V + dim W}. -/
theorem charpoly_jac_of_eigenbasis [FiniteDimensional 𝕜 V] [FiniteDimensional 𝕜 W] {ι : Type*} [Fintype ι]
    [DecidableEq ι] (e : Module.Basis ι 𝕜 V) (x : 𝕜) (p : V) (c : W) (γ : ι → 𝕜)
    (hC : ∀ i, P.Meo c (e i) = γ i • e i) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ γ i ^ 2) :
    (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W)).charpoly =
      (∏ i, (X - C (lam x (γ i)))) * (X - C (-x⁻¹)) ^ Module.finrank 𝕜 W *
        X ^ (Module.finrank 𝕜 V + Module.finrank 𝕜 W) := by
  rw [charpoly_jac, charpoly_of_eigenbasis e _ (fun i => lam x (γ i))
    (fun i => (lamU_of_eigenbasis P e x c γ hC hx hγ).2.2 i)]

/-- **Constant c.** If [c ·] = γ on V (c constant in θ, γ = c₀), the characteristic polynomial is
(X − λ_u(γ))^{dim V} (X + 1/x)^{dim W} X^{dim V + dim W}: per odd harmonic (λ_u, 0), per even harmonic (λ_b, 0). -/
theorem charpoly_jac_const [FiniteDimensional 𝕜 V] [FiniteDimensional 𝕜 W] (x : 𝕜) (p : V) (c : W) (γ : 𝕜)
    (hC : ∀ v, P.Meo c v = γ • v) (hx : x ≠ 0) (hγ : x ^ 2 ≠ γ ^ 2) :
    (jac P x p c : (V × V × W × W) →ₗ[𝕜] (V × V × W × W)).charpoly =
      (X - C (lam x γ)) ^ Module.finrank 𝕜 V * (X - C (-x⁻¹)) ^ Module.finrank 𝕜 W *
        X ^ (Module.finrank 𝕜 V + Module.finrank 𝕜 W) := by
  classical
  rw [charpoly_jac_of_eigenbasis P (Module.finBasis 𝕜 V) x p c (fun _ => γ) (fun i => hC _) hx (fun _ => hγ),
    Finset.prod_const, Finset.card_univ, Fintype.card_fin]

end Eigenbasis

section Harmonic

open Matrix

/-- A bilinear map of finite-dimensional spaces as a continuous bilinear map. -/
def bil {X Y Z : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X] [FiniteDimensional ℂ X]
    [NormedAddCommGroup Y] [NormedSpace ℂ Y] [FiniteDimensional ℂ Y] [NormedAddCommGroup Z] [NormedSpace ℂ Z]
    (f : X →ₗ[ℂ] Y →ₗ[ℂ] Z) : X →L[ℂ] Y →L[ℂ] Z :=
  LinearMap.toContinuousLinearMap (LinearMap.toContinuousLinearMap.toLinearMap ∘ₗ f)

/-- The odd harmonics |μ| ≤ M of p and m. -/
def Od (M : ℕ) : Finset ℤ := (Finset.Icc (-(M : ℤ)) M).filter Odd

/-- The even harmonics |μ| ≤ M + 1 of b and c. -/
def Ev (M : ℕ) : Finset ℤ := (Finset.Icc (-(M : ℤ) - 1) (M + 1)).filter Even

/-- The coefficients of p and m: the odd harmonics. -/
abbrev Vo (M : ℕ) := EuclideanSpace ℂ (Od M)

/-- The coefficients of b and c: the even harmonics. -/
abbrev We (M : ℕ) := EuclideanSpace ℂ (Ev M)

theorem zero_mem_Ev (M : ℕ) : (0 : ℤ) ∈ Ev M := by
  simp only [Ev, Finset.mem_filter, Finset.mem_Icc]
  exact ⟨⟨by omega, by omega⟩, ⟨0, rfl⟩⟩

/-- The coefficient of e^{ikθ} of a truncated field: a's entry at k ∈ S, and 0 off S. -/
def ext0 (S : Finset ℤ) (a : EuclideanSpace ℂ S) (k : ℤ) : ℂ := if h : k ∈ S then a ⟨k, h⟩ else 0

/-- The matrix of b ↦ [a b] from the harmonics T to the harmonics U: entry (μ, ν) is a's coefficient at μ − ν. -/
def cmatL (S T U : Finset ℤ) : EuclideanSpace ℂ S →ₗ[ℂ] Matrix U T ℂ where
  toFun a := Matrix.of fun μ ν => ext0 S a (μ - ν)
  map_add' a a' := by
    ext μ ν
    simp only [ext0, Matrix.of_apply, Matrix.add_apply]
    split_ifs <;> simp
  map_smul' r a := by
    ext μ ν
    simp only [ext0, Matrix.of_apply, Matrix.smul_apply, RingHom.id_apply]
    split_ifs <;> simp

/-- The projected product [a b] of def:Mmodel: a on the harmonics S, b on T, the result kept on U. -/
def prodL (S T U : Finset ℤ) : EuclideanSpace ℂ S →L[ℂ] EuclideanSpace ℂ T →L[ℂ] EuclideanSpace ℂ U :=
  bil (Matrix.toEuclideanLin.toLinearMap ∘ₗ cmatL S T U)

theorem prodL_apply (S T U : Finset ℤ) (a : EuclideanSpace ℂ S) (b : EuclideanSpace ℂ T) (μ : U) :
    prodL S T U a b μ = ∑ ν : T, ext0 S a (μ - ν) * b ν := by
  simp [prodL, bil, cmatL, Matrix.mulVec, dotProduct]

/-- **def:Mmodel's products** on the truncated harmonics: V holds p, m on the odd |μ| ≤ M, W holds b, c on the even
|μ| ≤ M + 1; `one` is the constant 1 and Dθ multiplies e^{iμθ} by iμ. -/
def harm (M : ℕ) : Products ℂ (EuclideanSpace ℂ (Od M)) (EuclideanSpace ℂ (Ev M)) where
  Meo := prodL (Ev M) (Od M) (Od M)
  Mee := prodL (Ev M) (Ev M) (Ev M)
  Moo := prodL (Od M) (Od M) (Ev M)
  one := EuclideanSpace.single ⟨0, zero_mem_Ev M⟩ 1
  Dθ := LinearMap.toContinuousLinearMap
    (Matrix.toEuclideanLin (Matrix.diagonal fun μ : Od M => Complex.I * ((μ : ℤ) : ℂ)))

/-- [1 b] = b. -/
theorem harm_one (M : ℕ) (w : EuclideanSpace ℂ (Ev M)) : (harm M).Mee (harm M).one w = w := by
  ext μ
  change prodL _ _ _ _ _ μ = _
  rw [prodL_apply]
  have h : ∀ ν : Ev M, ext0 (Ev M) (harm M).one ((μ : ℤ) - ν) = if ν = μ then 1 else 0 := fun ν => by
    simp only [ext0, harm]
    split_ifs with h1 h2 h2
    · subst h2
      simp
    · have h4 : (μ : ℤ) - ν ≠ 0 := fun h => h2 (Subtype.ext (sub_eq_zero.1 h).symm)
      simp [h4]
    · exact absurd (by simpa [h2] using zero_mem_Ev M) h1
    · rfl
  simp [h]

/-- The real fields: c_{−k} = conj c_k. -/
def IsReal (S : Finset ℤ) (a : EuclideanSpace ℂ S) : Prop := ∀ k, ext0 S a (-k) = star (ext0 S a k)

/-- For a real c the matrix (c_{μ−ν}) of [c ·] on the odd harmonics is Hermitian. -/
theorem cmat_herm (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) :
    (cmatL (Ev M) (Od M) (Od M) c).IsHermitian := by
  ext μ ν
  simp only [Matrix.conjTranspose_apply, cmatL, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply]
  rw [← hc, neg_sub]

/-- [c ·] on the eigenvectors of its Hermitian matrix. -/
theorem harm_eig (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) (j : Od M) :
    (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis j) =
      ((cmat_herm M c hc).eigenvalues j : ℂ) • (cmat_herm M c hc).eigenvectorBasis j := by
  have h := (cmat_herm M c hc).mulVec_eigenvectorBasis j
  ext μ
  have h2 := congrFun h μ
  change prodL _ _ _ _ _ μ = _
  rw [prodL_apply]
  simp only [Matrix.mulVec, dotProduct, cmatL, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply,
    Pi.smul_apply] at h2
  refine h2.trans ?_
  simp [Complex.real_smul]
  congr 1

/-- An operator with a basis of eigenvectors and no zero eigenvalue is injective. -/
theorem injective_of_eigenbasis {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [FiniteDimensional ℂ V]
    {ι : Type*} [Fintype ι] (e : Module.Basis ι ℂ V) (T : V →L[ℂ] V) (d : ι → ℂ) (hT : ∀ i, T (e i) = d i • e i)
    (hd : ∀ i, d i ≠ 0) : Function.Injective T := by
  have hU := (isUnit_of_eigenbasis e T d hT hd).1
  intro a b hab
  rw [← inverse_apply_cancel hU a, hab, inverse_apply_cancel hU b]

/-- **Lemma B2(M) for def:Mmodel.** Let c be real on the even harmonics |μ| ≤ M + 1, γᵢ the eigenvalues of the
Hermitian matrix (c_{μ−ν}) of [c ·] on the odd harmonics |μ| ≤ M, x ≠ 0 and x² ≠ γᵢ². At (p, −p, 1, c) the M-harmonic
model's 𝓕₁ has the derivative `jac`, with the characteristic polynomial
∏ᵢ (X − λ_u(γᵢ)) · (X + 1/x)^{#even} · X^{#odd + #even}. -/
theorem lemmaB2M (M : ℕ) (x : ℂ) (p : EuclideanSpace ℂ (Od M)) (c : EuclideanSpace ℂ (Ev M))
    (hc : IsReal (Ev M) c) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ ((cmat_herm M c hc).eigenvalues i : ℂ) ^ 2) :
    HasFDerivAt (F1 (harm M) x) (jac (harm M) x p c) (p, -p, (harm M).one, c) ∧
      (jac (harm M) x p c : (Vo M × Vo M × We M × We M) →ₗ[ℂ] (Vo M × Vo M × We M × We M)).charpoly =
        (∏ i, (X - C (lam x ((cmat_herm M c hc).eigenvalues i : ℂ)))) * (X - C (-x⁻¹)) ^ (Ev M).card *
          X ^ ((Od M).card + (Ev M).card) := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  obtain ⟨hA, hB, -⟩ := lamU_of_eigenbasis (harm M) _ x c _ hC hx hγ
  refine ⟨hasFDerivAt_F1 _ x p c (harm_one M) hA hB, ?_⟩
  rw [charpoly_jac_of_eigenbasis (harm M) _ x p c _ hC hx hγ]
  simp [finrank_euclideanSpace]

/-- **The kernel of Lemma B2(M) for def:Mmodel.** If moreover no γᵢ is 0, the kernel is the set of (ν, −ν, 0, κ) and
the eigenvalue 0 is semisimple. -/
theorem lemmaB2M_kernel (M : ℕ) (x : ℂ) (p : EuclideanSpace ℂ (Od M)) (c : EuclideanSpace ℂ (Ev M))
    (hc : IsReal (Ev M) c) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ ((cmat_herm M c hc).eigenvalues i : ℂ) ^ 2)
    (hγ0 : ∀ i, (cmat_herm M c hc).eigenvalues i ≠ 0) :
    (∀ h, jac (harm M) x p c h = 0 ↔ h.1 + h.2.1 = 0 ∧ h.2.2.1 = 0) ∧
      ∀ h, jac (harm M) x p c (jac (harm M) x p c h) = 0 → jac (harm M) x p c h = 0 := by
  have hC : ∀ i, (harm M).Meo c ((cmat_herm M c hc).eigenvectorBasis.toBasis i) =
      ((cmat_herm M c hc).eigenvalues i : ℂ) • (cmat_herm M c hc).eigenvectorBasis.toBasis i := fun i => by
    simpa using harm_eig M c hc i
  obtain ⟨hA, hB, -⟩ := lamU_of_eigenbasis (harm M) _ x c _ hC hx hγ
  have hI := injective_of_eigenbasis _ _ _ hC fun i => by exact_mod_cast hγ0 i
  exact ⟨jac_eq_zero_iff (harm M) x p c hx hA hB hI, jac_sq_eq_zero (harm M) x p c hx hA hB hI⟩

theorem card_Od_3 : (Od 3).card = 4 := by decide
theorem card_Ev_3 : (Ev 3).card = 5 := by decide

end Harmonic

section Controls

theorem card_Od_1 : (Od 1).card = 2 := by decide
theorem card_Ev_1 : (Ev 1).card = 3 := by decide

theorem mem_Ev_neg (M : ℕ) (k : ℤ) : -k ∈ Ev M ↔ k ∈ Ev M := by
  simp only [Ev, Finset.mem_filter, Finset.mem_Icc, even_neg]
  constructor <;> rintro ⟨⟨h1, h2⟩, h3⟩ <;> exact ⟨⟨by omega, by omega⟩, h3⟩

/-- Control: [c ·] is not diagonal on the harmonics. For c = 2 cos 2θ, [c e^{iθ}] has the component 1 at e^{−iθ}. -/
theorem control_not_diagonal :
    ¬ ∀ c : We 1, IsReal (Ev 1) c → ∃ γ : ℂ,
      (harm 1).Meo c (EuclideanSpace.single (⟨1, by decide⟩ : Od 1) (1 : ℂ)) =
        γ • EuclideanSpace.single (⟨1, by decide⟩ : Od 1) (1 : ℂ) := by
  intro h
  let c : We 1 := EuclideanSpace.single (⟨2, by decide⟩ : Ev 1) (1 : ℂ) +
    EuclideanSpace.single (⟨-2, by decide⟩ : Ev 1) (1 : ℂ)
  have hc : IsReal (Ev 1) c := by
    intro k
    simp only [ext0, c, mem_Ev_neg]
    split_ifs with hk
    · simp only [PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      split_ifs <;> simp <;> omega
    · simp
  obtain ⟨γ, hγ⟩ := h c hc
  have h2 := congrArg (fun v : Vo 1 => v ⟨-1, by decide⟩) hγ
  simp only at h2
  change prodL _ _ _ _ _ _ = _ at h2
  rw [prodL_apply] at h2
  simp [ext0, c] at h2
  exact h2 (by decide)

/-- Control: Lemma B2(M)'s kernel needs [c ·] injective. At c = 0, x = 1 the direction (e^{iθ}, e^{iθ}, 0, 0) has
δu ≠ 0 and is killed by 𝒥. -/
theorem control_kernel_needs_injective :
    ¬ ∀ (x : ℂ) (p : Vo 1) (c : We 1) (h : Vo 1 × Vo 1 × We 1 × We 1), x ≠ 0 → IsUnit (Aop (harm 1) x c) →
      IsUnit (Bop (harm 1) x c) → (jac (harm 1) x p c h = 0 ↔ h.1 + h.2.1 = 0 ∧ h.2.2.1 = 0) := by
  intro H
  let e : Vo 1 := EuclideanSpace.single (⟨1, by decide⟩ : Od 1) (1 : ℂ)
  have hA : IsUnit (Aop (harm 1) 1 0) := by simp [Aop]
  have hB : IsUnit (Bop (harm 1) 1 0) := by simp [Bop]
  have h0 : jac (harm 1) 1 0 0 (e, e, 0, 0) = 0 := by simp [jac_apply]
  have h1 := ((H 1 0 0 (e, e, 0, 0) one_ne_zero hA hB).1 h0).1
  have h2 := congrArg (fun v : Vo 1 => v ⟨1, by decide⟩) h1
  simp [e] at h2

/-- Control: the count of Lemma B2(M) read as one λ_u, one λ_b and two zeros per harmonic. At M = 1, c = 0, x = 1 the
characteristic polynomial has degree #odd·2 + #even·2 = 10, which is not 4k. -/
theorem control_count :
    ¬ ∃ k : ℕ, (jac (harm 1) 1 0 0 : (Vo 1 × Vo 1 × We 1 × We 1) →ₗ[ℂ] (Vo 1 × Vo 1 × We 1 × We 1)).charpoly =
      (X - C (lam 1 0)) ^ k * (X - C (-(1 : ℂ)⁻¹)) ^ k * X ^ (2 * k) := by
  rintro ⟨k, hk⟩
  have hd : ((X - C (lam 1 0)) ^ k * (X - C (-(1 : ℂ)⁻¹)) ^ k * X ^ (2 * k) : ℂ[X]).natDegree = 4 * k := by
    rw [Monic.natDegree_mul (((monic_X_sub_C _).pow k).mul ((monic_X_sub_C _).pow k)) (monic_X.pow _),
      Monic.natDegree_mul ((monic_X_sub_C _).pow k) ((monic_X_sub_C _).pow k)]
    simp only [natDegree_pow, natDegree_X_sub_C, natDegree_X]
    ring
  have h := congrArg natDegree hk
  rw [LinearMap.charpoly_natDegree, hd] at h
  simp [Module.finrank_prod, finrank_euclideanSpace, card_Od_1, card_Ev_1] at h
  omega

end Controls

end

end DSS.FastEigenvaluesM
