import DSS.FastEigenvaluesM

/-!
# Lemma B2(M): the real system, the counts and min c ≤ γᵢ ≤ max c (paper/math Lemma B2(M); FORMAL.md row 11; #1135)

`FastEigenvaluesM.lean` proves Lemma B2(M) over the complex coefficients, with γᵢ the eigenvalues of the Hermitian
matrix (c_{μ−ν}) of [c ·] on the odd harmonics. This file adds what that file leaves out. What is proved:

1. `card_Od`, `card_Ev`: for odd M, #odd = M + 1 and #even = M + 2; `card_Od_even`, `card_Ev_even`: for even M, M and
   M + 1.
2. `integral_e`, `integral_sum_ee`: ∫₀^{2π} e^{ikθ} dθ = 2π [k = 0] for k ∈ ℤ, and for finite sums.
3. `quad_eq`: with c(θ) = Σ_k c_k e^{ikθ} and a(θ) = Σ_μ a_μ e^{iμθ} (`field`), ⟨a, Ca⟩ = (1/2π)∫₀^{2π} c|a|² dθ for
   every c and a; `star_field_of_isReal`: c(θ) is real when c₋ₖ = c̄ₖ.
4. `eig_bounds`, `eig_iInf_iSup`: for real c, m ≤ c(θ) ≤ m' for every θ gives m ≤ γᵢ ≤ m', so
   ⨅_θ c(θ) ≤ γᵢ ≤ ⨆_θ c(θ).
5. `cj`, `isReal_iff_cj`, `coef_field`, `isReal_iff_field`: with (cj a)ₖ = conj a₋ₖ on a set of harmonics closed under
   k ↦ −k, the field Σ aₖ e^{ikθ} is real for every θ iff a₋ₖ = āₖ (`IsReal`) iff cj a = a.
6. `fixSub`, `charpoly_fix`: for an antilinear involution J and a ℂ-linear T, the restriction TR of T to the real form
   Fix J has charpoly TR, mapped to ℂ[X], equal to charpoly T, and dim_ℝ Fix J = dim_ℂ V (an ℝ-basis of Fix J is a
   ℂ-basis of V).
7. `harm_real`, `RealProducts.F1`, `RealProducts.jac`, `RealProducts.rhs`, `F1_mem`, `jac_mem`, `rhs_mem`:
   def:Mmodel's products, 1 and ∂_θ commute with cj, so for real n, x, ω the model's right side and 𝓕₁ map real fields
   to real fields, and so does 𝒥 at a real point (p, c).
8. `lemmaB2M_real`, `lemmaB2M_real_odd`: **Lemma B2(M) for the real system.** On the real fields (`realY`,
   `mem_realY_field`) 𝓕₁ (`F1R`) has at (p, −p, 1, c) the real Fréchet derivative `jacR`, the restriction of 𝒥, whose
   characteristic polynomial over ℝ is ∏ᵢ (X − λ_u(γᵢ)) · (X + 1/x)^{#even} · X^{#odd + #even}, on a real space of
   dimension 2(#odd + #even). For odd M = 2N − 1 that is 8N + 2 unknowns, the 2N eigenvalues λ_u(γᵢ), −1/x with
   multiplicity 2N + 1 and 0 with multiplicity 4N + 1. A characteristic polynomial does not depend on the basis
   (`LinearEquiv.charpoly_conj`), so the same holds in the cos/sin coordinates of def:Mmodel.

The hypotheses are those of `lemmaB2M`: p and c real, x ≠ 0 real, x² ≠ γᵢ². The kernel statement `lemmaB2M_kernel`
is not restated for the real system.

Controls, mutated statements proved false: `control_sampled` (m ≤ c ≤ m' at θ = 0 and π only does not bound the γᵢ:
c = 2 cos 2θ at M = 1), `control_no_i` (∂_θ without its i, a ↦ (μ a_μ), does not keep real fields real) and
`control_nonsym` (on the set {1}, not closed under k ↦ −k, the fixed points of cj have real dimension 0, not 1).
-/

namespace DSS.FastEigenvaluesM

open Real Matrix

noncomputable section

theorem Od_odd (M : ℕ) (hM : Odd M) :
    Od M = (Finset.range (M + 1)).image (fun k : ℕ => 2 * (k : ℤ) - M) := by
  obtain ⟨r, rfl⟩ := hM
  ext z
  simp only [Od, Finset.mem_filter, Finset.mem_Icc, Finset.mem_image, Finset.mem_range]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨s, rfl⟩⟩
    exact ⟨(s + r + 1).toNat, by push_cast at h1 h2 ⊢; omega, by push_cast at h1 h2 ⊢; omega⟩
  · rintro ⟨k, hk, rfl⟩
    exact ⟨⟨by push_cast; omega, by push_cast; omega⟩, ⟨k - r - 1, by push_cast; ring⟩⟩

theorem card_Od (M : ℕ) (hM : Odd M) : (Od M).card = M + 1 := by
  rw [Od_odd M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M = 2 * (b : ℤ) - M := h
    omega), Finset.card_range]

theorem Ev_odd (M : ℕ) (hM : Odd M) :
    Ev M = (Finset.range (M + 2)).image (fun k : ℕ => 2 * (k : ℤ) - M - 1) := by
  obtain ⟨r, rfl⟩ := hM
  ext z
  simp only [Ev, Finset.mem_filter, Finset.mem_Icc, Finset.mem_image, Finset.mem_range]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨s, rfl⟩⟩
    exact ⟨(s + r + 1).toNat, by push_cast at h1 h2 ⊢; omega, by push_cast at h1 h2 ⊢; omega⟩
  · rintro ⟨k, hk, rfl⟩
    exact ⟨⟨by push_cast; omega, by push_cast; omega⟩, ⟨k - r - 1, by push_cast; ring⟩⟩

theorem card_Ev (M : ℕ) (hM : Odd M) : (Ev M).card = M + 2 := by
  rw [Ev_odd M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M - 1 = 2 * (b : ℤ) - M - 1 := h
    omega), Finset.card_range]

theorem Od_even (M : ℕ) (hM : Even M) :
    Od M = (Finset.range M).image (fun k : ℕ => 2 * (k : ℤ) - M + 1) := by
  obtain ⟨r, rfl⟩ := hM
  ext z
  simp only [Od, Finset.mem_filter, Finset.mem_Icc, Finset.mem_image, Finset.mem_range]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨s, rfl⟩⟩
    exact ⟨(s + r).toNat, by push_cast at h1 h2 ⊢; omega, by push_cast at h1 h2 ⊢; omega⟩
  · rintro ⟨k, hk, rfl⟩
    exact ⟨⟨by push_cast; omega, by push_cast; omega⟩, ⟨k - r, by push_cast; ring⟩⟩

theorem card_Od_even (M : ℕ) (hM : Even M) : (Od M).card = M := by
  rw [Od_even M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M + 1 = 2 * (b : ℤ) - M + 1 := h
    omega), Finset.card_range]

theorem Ev_even (M : ℕ) (hM : Even M) :
    Ev M = (Finset.range (M + 1)).image (fun k : ℕ => 2 * (k : ℤ) - M) := by
  obtain ⟨r, rfl⟩ := hM
  ext z
  simp only [Ev, Finset.mem_filter, Finset.mem_Icc, Finset.mem_image, Finset.mem_range]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨s, rfl⟩⟩
    exact ⟨(s + r).toNat, by push_cast at h1 h2 ⊢; omega, by push_cast at h1 h2 ⊢; omega⟩
  · rintro ⟨k, hk, rfl⟩
    exact ⟨⟨by push_cast; omega, by push_cast; omega⟩, ⟨k - r, by push_cast; ring⟩⟩

theorem card_Ev_even (M : ℕ) (hM : Even M) : (Ev M).card = M + 1 := by
  rw [Ev_even M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M = 2 * (b : ℤ) - M := h
    omega), Finset.card_range]

theorem e_mul (j k : ℤ) (θ : ℝ) :
    Complex.exp ((j : ℂ) * Complex.I * θ) * Complex.exp ((k : ℂ) * Complex.I * θ) =
      Complex.exp (((j + k : ℤ) : ℂ) * Complex.I * θ) := by
  rw [← Complex.exp_add]; push_cast; ring_nf

theorem integral_e (k : ℤ) :
    ∫ θ in (0 : ℝ)..(2 * π), Complex.exp ((k : ℂ) * Complex.I * θ) = if k = 0 then (2 * π : ℂ) else 0 := by
  split_ifs with hk
  · subst hk; simp
  · have hc : (k : ℂ) * Complex.I ≠ 0 := mul_ne_zero (by exact_mod_cast hk) Complex.I_ne_zero
    rw [integral_exp_mul_complex hc]
    have h1 : Complex.exp ((k : ℂ) * Complex.I * (2 * (π : ℂ))) = 1 := by
      rw [← Complex.exp_int_mul_two_pi_mul_I k]; ring_nf
    simp [h1]

/-- e^{ikθ}. -/
def ee (k : ℤ) (θ : ℝ) : ℂ := Complex.exp ((k : ℂ) * Complex.I * θ)

theorem continuous_ee (k : ℤ) : Continuous (ee k) := by
  unfold ee; fun_prop

theorem ee_mul (j k : ℤ) (θ : ℝ) : ee j θ * ee k θ = ee (j + k) θ := e_mul j k θ

theorem star_ee (k : ℤ) (θ : ℝ) : star (ee k θ) = ee (-k) θ := by
  unfold ee
  change (starRingEnd ℂ) _ = _
  rw [← Complex.exp_conj]
  congr 1
  simp [Complex.conj_ofReal]

/-- **Orthogonality, summed.** ∫₀^{2π} Σᵢ fᵢ e^{i nᵢ θ} dθ = 2π Σ_{nᵢ = 0} fᵢ. -/
theorem integral_sum_ee {ι : Type*} [Fintype ι] (f : ι → ℂ) (n : ι → ℤ) :
    ∫ θ in (0 : ℝ)..(2 * π), ∑ i, f i * ee (n i) θ = 2 * π * ∑ i, if n i = 0 then f i else 0 := by
  rw [intervalIntegral.integral_finsetSum fun i _ =>
    ((continuous_ee (n i)).const_mul (f i)).intervalIntegrable _ _]
  simp only [intervalIntegral.integral_const_mul, ee, integral_e, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  split_ifs <;> ring

/-- The field Σ_{k ∈ S} a_k e^{ikθ} of the coefficients a on the harmonics S. -/
def field (S : Finset ℤ) (a : S → ℂ) (θ : ℝ) : ℂ := ∑ k : S, a k * ee k θ

theorem ext0_eq_sum (S : Finset ℤ) (a : EuclideanSpace ℂ S) (j : ℤ) :
    ext0 S a j = ∑ k : S, if (k : ℤ) = j then a k else 0 := by
  unfold ext0
  split_ifs with h
  · rw [Fintype.sum_eq_single ⟨j, h⟩ fun k hk => by
      simp only [ite_eq_right_iff]
      exact fun h' => absurd (Subtype.ext h') hk]
    simp
  · refine (Finset.sum_eq_zero fun k _ => ?_).symm
    simp only [ite_eq_right_iff]
    exact fun h' => absurd (h' ▸ k.2) h

/-- The quadratic form of [c ·] as an integral: ⟨a, Ca⟩ = (1/2π)∫₀^{2π} c(θ)|a(θ)|² dθ. -/
theorem quad_eq (S T : Finset ℤ) (c : EuclideanSpace ℂ S) (v : T → ℂ) :
    star v ⬝ᵥ (cmatL S T T c *ᵥ v) =
      (2 * π : ℂ)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π), field S c θ * (field T v θ * star (field T v θ)) := by
  have hexp : ∀ θ, field S c θ * (field T v θ * star (field T v θ)) =
      ∑ x : S × T × T, (c x.1 * v x.2.1 * star (v x.2.2)) * ee (x.1 + x.2.1 - x.2.2) θ := fun θ => by
    simp only [field, star_sum, star_mul', star_ee]
    rw [Finset.sum_mul_sum, Finset.sum_mul_sum]
    simp only [Finset.mul_sum, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun ν _ => Finset.sum_congr rfl fun μ _ => ?_
    rw [show ee (k + ν - μ) θ = ee k θ * (ee ν θ * ee (-μ) θ) by rw [ee_mul, ee_mul]; ring_nf]
    ring
  simp_rw [hexp]
  rw [integral_sum_ee, ← mul_assoc, inv_mul_cancel₀ (by exact_mod_cast Real.two_pi_pos.ne'), one_mul]
  simp only [dotProduct, Matrix.mulVec, cmatL, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply, Pi.star_apply,
    ext0_eq_sum, Finset.sum_mul, Finset.mul_sum, Fintype.sum_prod_type]
  rw [Finset.sum_comm]
  conv_rhs => rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun ν _ => ?_
  conv_rhs => rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun μ _ => Finset.sum_congr rfl fun k _ => ?_
  split_ifs with h1 h2 h2
  · ring
  · omega
  · omega
  · ring

theorem continuous_field (S : Finset ℤ) (a : S → ℂ) : Continuous (field S a) :=
  continuous_finsetSum _ fun k _ => continuous_const.mul (continuous_ee k)

theorem norm_ee (k : ℤ) (θ : ℝ) : ‖ee k θ‖ = 1 := by
  rw [ee, show (k : ℂ) * Complex.I * θ = ((k * θ : ℝ) : ℂ) * Complex.I by push_cast; ring]
  exact Complex.norm_exp_ofReal_mul_I _

theorem norm_field_le (S : Finset ℤ) (a : S → ℂ) (θ : ℝ) : ‖field S a θ‖ ≤ ∑ k, ‖a k‖ :=
  (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => by rw [norm_mul, norm_ee, mul_one])

theorem mem_Od_neg (M : ℕ) (k : ℤ) : -k ∈ Od M ↔ k ∈ Od M := by
  simp only [Od, Finset.mem_filter, Finset.mem_Icc, odd_neg]
  constructor <;> rintro ⟨⟨h1, h2⟩, h3⟩ <;> exact ⟨⟨by omega, by omega⟩, h3⟩

/-- k ↦ −k on a set of harmonics closed under negation. -/
def negE (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) : S ≃ S where
  toFun k := ⟨-k, (hS k).2 k.2⟩
  invFun k := ⟨-k, (hS k).2 k.2⟩
  left_inv k := by simp
  right_inv k := by simp

/-- The conjugate of a field: conj Σ a_k e^{ikθ} = Σ conj(a₋ₖ) e^{ikθ}. -/
theorem star_field (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) (θ : ℝ) :
    star (field S a θ) = ∑ k : S, star (ext0 S a (-k)) * ee k θ := by
  rw [field, star_sum, ← Equiv.sum_comp (negE S hS)]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [star_mul', star_ee, negE, Equiv.coe_fn_mk, ext0, dite_eq_left ((hS k).2 k.2), neg_neg]

/-- A real c (c₋ₖ = c̄ₖ) on a symmetric set of harmonics has a real field. -/
theorem star_field_of_isReal (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S)
    (ha : IsReal S a) (θ : ℝ) : star (field S a θ) = field S a θ := by
  rw [star_field S hS]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [ha, star_star, ext0, dite_eq_left k.2]

theorem ext0_one (M : ℕ) (j : ℤ) : ext0 (Ev M) (harm M).one j = if j = 0 then 1 else 0 := by
  simp only [ext0, harm]
  split_ifs with h1 h2 h2
  · subst h2; simp
  · simp [h2]
  · exact absurd (h2 ▸ zero_mem_Ev M) h1
  · rfl

theorem one_isReal (M : ℕ) : IsReal (Ev M) (harm M).one := fun k => by
  simp only [ext0_one, neg_eq_zero]
  split_ifs <;> simp

theorem cmat_one (M : ℕ) : cmatL (Ev M) (Od M) (Od M) (harm M).one = 1 := by
  ext μ ν
  simp only [cmatL, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply, ext0_one, Matrix.one_apply, sub_eq_zero,
    Subtype.ext_iff]

theorem field_one (M : ℕ) (θ : ℝ) : field (Ev M) (harm M).one θ = 1 := by
  rw [field, Fintype.sum_eq_single ⟨0, zero_mem_Ev M⟩ fun k hk => by
    have h := ext0_one M k
    rw [ext0, dite_eq_left k.2, ite_eq_right fun h' => hk (Subtype.ext h')] at h
    rw [h, zero_mul]]
  have h := ext0_one M 0
  rw [ext0, dite_eq_left (zero_mem_Ev M), ite_eq_left rfl] at h
  rw [h, ee]
  simp

/-- The real part of the quadratic form of a real c: (1/2π)∫₀^{2π} Re c(θ)|a(θ)|² dθ. -/
theorem quad_re (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) (v : Od M → ℂ) :
    (star v ⬝ᵥ (cmatL (Ev M) (Od M) (Od M) c *ᵥ v)).re =
      (2 * π)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π), (field (Ev M) c θ).re * Complex.normSq (field (Od M) v θ) := by
  rw [quad_eq]
  have h : ∀ θ, field (Ev M) c θ * (field (Od M) v θ * star (field (Od M) v θ)) =
      (((field (Ev M) c θ).re * Complex.normSq (field (Od M) v θ) : ℝ) : ℂ) := fun θ => by
    have h1 := star_field_of_isReal (Ev M) (mem_Ev_neg M) c hc θ
    have h2 : (field (Ev M) c θ).im = 0 := Complex.conj_eq_iff_im.1 h1
    rw [Complex.star_def, Complex.mul_conj]
    apply Complex.ext <;> simp [h2]
  simp_rw [h]
  rw [intervalIntegral.integral_ofReal, show ((2 * π : ℂ))⁻¹ = (((2 * π)⁻¹ : ℝ) : ℂ) by push_cast; ring,
    ← Complex.ofReal_mul, Complex.ofReal_re]

/-- **min c ≤ γᵢ ≤ max c (Lemma B2(M)).** If m ≤ c(θ) ≤ m' for every θ, every eigenvalue γᵢ of the Hermitian matrix
(c_{μ−ν}) of [c ·] on the odd harmonics lies in [m, m']. -/
theorem eig_bounds (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) (m m' : ℝ)
    (hm : ∀ θ, m ≤ (field (Ev M) c θ).re) (hm' : ∀ θ, (field (Ev M) c θ).re ≤ m') (i : Od M) :
    m ≤ (cmat_herm M c hc).eigenvalues i ∧ (cmat_herm M c hc).eigenvalues i ≤ m' := by
  set b := (cmat_herm M c hc).eigenvectorBasis i
  have hγ : (cmat_herm M c hc).eigenvalues i = (star b.ofLp ⬝ᵥ (cmatL (Ev M) (Od M) (Od M) c *ᵥ b.ofLp)).re :=
    (cmat_herm M c hc).eigenvalues_eq i
  rw [quad_re M c hc] at hγ
  have h1 : (star b.ofLp ⬝ᵥ (cmatL (Ev M) (Od M) (Od M) (harm M).one *ᵥ b.ofLp)).re = 1 := by
    rw [cmat_one, Matrix.one_mulVec, dotProduct_comm, ← EuclideanSpace.inner_eq_star_dotProduct,
      inner_self_eq_norm_sq_to_K, (cmat_herm M c hc).eigenvectorBasis.orthonormal.1 i]
    simp
  rw [quad_re M _ (one_isReal M)] at h1
  simp only [field_one, Complex.one_re, one_mul] at h1
  have hcont : Continuous fun θ => Complex.normSq (field (Od M) b.ofLp θ) :=
    Complex.continuous_normSq.comp (continuous_field _ _)
  have hcre : Continuous fun θ => (field (Ev M) c θ).re := Complex.continuous_re.comp (continuous_field _ _)
  have hpi : (0 : ℝ) ≤ 2 * π := Real.two_pi_pos.le
  have hpi' : (0 : ℝ) ≤ (2 * π)⁻¹ := inv_nonneg.2 hpi
  constructor
  · calc m = (2 * π)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π), m * Complex.normSq (field (Od M) b.ofLp θ) := by
          rw [intervalIntegral.integral_const_mul, mul_left_comm, h1, mul_one]
      _ ≤ (2 * π)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π),
          (field (Ev M) c θ).re * Complex.normSq (field (Od M) b.ofLp θ) := by
        refine mul_le_mul_of_nonneg_left (intervalIntegral.integral_mono_on hpi
          ((continuous_const.mul hcont).intervalIntegrable _ _) ((hcre.mul hcont).intervalIntegrable _ _)
          fun θ _ => mul_le_mul_of_nonneg_right (hm θ) (Complex.normSq_nonneg _)) hpi'
      _ = _ := hγ.symm
  · calc (cmat_herm M c hc).eigenvalues i = (2 * π)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π),
          (field (Ev M) c θ).re * Complex.normSq (field (Od M) b.ofLp θ) := hγ
      _ ≤ (2 * π)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π), m' * Complex.normSq (field (Od M) b.ofLp θ) := by
        refine mul_le_mul_of_nonneg_left (intervalIntegral.integral_mono_on hpi
          ((hcre.mul hcont).intervalIntegrable _ _) ((continuous_const.mul hcont).intervalIntegrable _ _)
          fun θ _ => mul_le_mul_of_nonneg_right (hm' θ) (Complex.normSq_nonneg _)) hpi'
      _ = m' := by rw [intervalIntegral.integral_const_mul, mul_left_comm, h1, mul_one]

/-- **min c ≤ γᵢ ≤ max c**, with the infimum and supremum of c(θ) over θ. -/
theorem eig_iInf_iSup (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) (i : Od M) :
    ⨅ θ, (field (Ev M) c θ).re ≤ (cmat_herm M c hc).eigenvalues i ∧
      (cmat_herm M c hc).eigenvalues i ≤ ⨆ θ, (field (Ev M) c θ).re := by
  have hb : ∀ θ, |(field (Ev M) c θ).re| ≤ ∑ k, ‖c k‖ := fun θ =>
    (Complex.abs_re_le_norm _).trans (norm_field_le _ _ θ)
  exact eig_bounds M c hc _ _
    (fun θ => ciInf_le ⟨-∑ k, ‖c k‖, by rintro _ ⟨θ', rfl⟩; exact neg_le_of_abs_le (hb θ')⟩ θ)
    (fun θ => le_ciSup ⟨∑ k, ‖c k‖, by rintro _ ⟨θ', rfl⟩; exact le_of_abs_le (hb θ')⟩ θ) i

/-- The conjugation of coefficients: (cj a)_k = conj a₋ₖ, whose fixed points are the real fields. -/
def cj (S : Finset ℤ) : EuclideanSpace ℂ S →ₗ⋆[ℂ] EuclideanSpace ℂ S where
  toFun a := WithLp.toLp 2 fun k => star (ext0 S a (-k))
  map_add' a b := by
    ext k
    simp only [ext0, PiLp.add_apply]
    split_ifs <;> simp
  map_smul' r a := by
    ext k
    simp only [ext0, PiLp.smul_apply, smul_eq_mul]
    split_ifs <;> simp

theorem cj_apply (S : Finset ℤ) (a : EuclideanSpace ℂ S) (k : S) : cj S a k = star (ext0 S a (-k)) := rfl

theorem ext0_cj (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) (j : ℤ) :
    ext0 S (cj S a) j = star (ext0 S a (-j)) := by
  by_cases h : j ∈ S
  · rw [ext0, dite_eq_left h, cj_apply]
  · rw [ext0, dite_eq_right h, ext0, dite_eq_right fun h' => h ((hS j).1 h'), star_zero]

theorem ext0_self (S : Finset ℤ) (a : EuclideanSpace ℂ S) (k : S) : ext0 S a k = a k := by
  rw [ext0, dite_eq_left k.2]

theorem isReal_iff_cj (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) :
    IsReal S a ↔ cj S a = a := by
  constructor
  · intro ha
    ext k
    rw [cj_apply, ha, star_star, ext0_self]
  · intro ha k
    have h := ext0_cj S hS a (-k)
    rwa [ha, neg_neg] at h

theorem cj_cj (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) : cj S (cj S a) = a := by
  ext k
  rw [cj_apply, ext0_cj S hS, star_star, neg_neg, ext0_self]


section RealForm

variable {V : Type*} [AddCommGroup V] [Module ℂ V] [Module ℝ V] [IsScalarTower ℝ ℂ V]

theorem ofReal_smul (r : ℝ) (v : V) : (r : ℂ) • v = r • v := algebraMap_smul ℂ r v

/-- The fixed points of an antilinear map, an ℝ-subspace. -/
def fixSub (J : V →ₗ⋆[ℂ] V) : Submodule ℝ V where
  carrier := {v | J v = v}
  add_mem' {a b} ha hb := by
    change J (a + b) = a + b
    rw [map_add, ha, hb]
  zero_mem' := map_zero J
  smul_mem' r v hv := by
    change J (r • v) = r • v
    rw [← ofReal_smul, LinearMap.map_smulₛₗ, hv, Complex.conj_ofReal]

theorem mem_fixSub (J : V →ₗ⋆[ℂ] V) (v : V) : v ∈ fixSub J ↔ J v = v := Iff.rfl

theorem coe_sum_smul (J : V →ₗ⋆[ℂ] V) {ι : Type*} [Fintype ι] (b : ι → fixSub J) (g : ι → ℝ) :
    ((∑ i, g i • b i : fixSub J) : V) = ∑ i, (g i : ℂ) • (b i : V) := by
  rw [Submodule.coe_sum]
  exact Finset.sum_congr rfl fun i _ => by rw [Submodule.coe_smul, ofReal_smul]

/-- A real basis of the fixed points of an antilinear involution is a complex basis. -/
theorem linIndep_fix (J : V →ₗ⋆[ℂ] V) {ι : Type*} [Fintype ι] (b : Module.Basis ι ℝ (fixSub J)) :
    LinearIndependent ℂ fun i => (b i : V) := by
  have hR : ∀ g : ι → ℝ, ∑ i, (g i : ℂ) • (b i : V) = 0 → ∀ i, g i = 0 := fun g hg => by
    rw [← coe_sum_smul] at hg
    exact Fintype.linearIndependent_iff.1 b.linearIndependent g (Subtype.ext hg)
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  have hJ : ∑ i, star (g i) • (b i : V) = 0 := by
    have h := congrArg J hg
    simp only [map_sum, LinearMap.map_smulₛₗ, map_zero] at h
    have hb : ∀ i, J (b i : V) = b i := fun i => (b i).2
    simpa [hb] using h
  have h1 := hR (fun i => 2 * (g i).re) (by
    simp only [← Complex.add_conj, add_smul, Finset.sum_add_distrib, hg, zero_add]
    exact hJ)
  have h2 := hR (fun i => 2 * (g i).im) (by
    have h : Complex.I • ∑ i, ((2 * (g i).im : ℝ) : ℂ) • (b i : V) = 0 := by
      simp only [Finset.smul_sum, smul_smul, mul_comm Complex.I, ← Complex.sub_conj, sub_smul,
        Finset.sum_sub_distrib, hg, zero_sub, neg_eq_zero]
      exact hJ
    exact (smul_eq_zero.1 h).resolve_left Complex.I_ne_zero)
  apply Complex.ext
  · simpa using h1 i
  · simpa using h2 i

/-- The same basis spans: v = ½(v + Jv) + i·(−i/2)(v − Jv), both parts fixed by J. -/
theorem span_fix (J : V →ₗ⋆[ℂ] V) (hJ : ∀ v, J (J v) = v) {ι : Type*} [Fintype ι]
    (b : Module.Basis ι ℝ (fixSub J)) : ⊤ ≤ Submodule.span ℂ (Set.range fun i => (b i : V)) := by
  intro v _
  have hR : ∀ r : fixSub J, (r : V) ∈ Submodule.span ℂ (Set.range fun i => (b i : V)) := fun r => by
    rw [← b.sum_repr r, coe_sum_smul]
    exact Submodule.sum_mem _ fun i _ => Submodule.smul_mem _ _ (Submodule.subset_span ⟨i, rfl⟩)
  have h1 : (1 / 2 : ℂ) • (v + J v) ∈ fixSub J := by
    rw [mem_fixSub, LinearMap.map_smulₛₗ, map_add, hJ]
    simp only [map_div₀, map_one, map_ofNat]
    module
  have h2 : (-Complex.I / 2) • (v - J v) ∈ fixSub J := by
    rw [mem_fixSub, LinearMap.map_smulₛₗ, map_sub, hJ]
    simp only [map_div₀, map_neg, Complex.conj_I, map_ofNat, neg_neg]
    module
  have hv : v = (1 / 2 : ℂ) • (v + J v) + Complex.I • ((-Complex.I / 2) • (v - J v)) := by
    rw [smul_smul, show Complex.I * (-Complex.I / 2) = 1 / 2 by
      rw [mul_div_assoc', mul_neg, Complex.I_mul_I, neg_neg]]
    module
  rw [hv]
  exact add_mem (hR ⟨_, h1⟩) (Submodule.smul_mem _ _ (hR ⟨_, h2⟩))

/-- **The real form.** If T is ℂ-linear and TR is its restriction to the fixed points of an antilinear involution J,
then charpoly TR, mapped to ℂ[X], is charpoly T, and the fixed points have real dimension dim_ℂ V. -/
theorem charpoly_fix [FiniteDimensional ℂ V] [FiniteDimensional ℝ V] (J : V →ₗ⋆[ℂ] V) (hJ : ∀ v, J (J v) = v)
    (T : V →ₗ[ℂ] V) (TR : fixSub J →ₗ[ℝ] fixSub J) (hT : ∀ r, (TR r : V) = T r) :
    TR.charpoly.map (algebraMap ℝ ℂ) = T.charpoly ∧ Module.finrank ℝ (fixSub J) = Module.finrank ℂ V := by
  let b := Module.finBasis ℝ (fixSub J)
  let bC : Module.Basis _ ℂ V := Module.Basis.mk (linIndep_fix J b) (span_fix J hJ b)
  have hbC : ∀ i, bC i = b i := fun i => Module.Basis.mk_apply _ _ i
  have hM : LinearMap.toMatrix bC bC T = (LinearMap.toMatrix b b TR).map (algebraMap ℝ ℂ) := by
    ext i j
    have hs : T (bC j) = ∑ k, ((b.repr (TR (b j)) k : ℝ) : ℂ) • bC k := by
      simp only [hbC]
      rw [← hT, ← coe_sum_smul, b.sum_repr]
    rw [LinearMap.toMatrix_apply, Matrix.map_apply, LinearMap.toMatrix_apply, hs, Module.Basis.repr_sum_self]
    rfl
  refine ⟨?_, ?_⟩
  · rw [← LinearMap.charpoly_toMatrix TR b, ← Matrix.charpoly_map, ← hM, LinearMap.charpoly_toMatrix]
  · rw [Module.finrank_eq_card_basis bC, Fintype.card_fin]

end RealForm


theorem ext0_neg (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) (k : S) :
    ext0 S a (-k) = a ⟨-k, (hS k).2 k.2⟩ := by
  rw [ext0, dite_eq_left]

/-- The projected product of real fields is real: [ā b̄] = conj [a b] on symmetric sets of harmonics. -/
theorem prodL_cj (S T U : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (hT : ∀ k, -k ∈ T ↔ k ∈ T)
    (hU : ∀ k, -k ∈ U ↔ k ∈ U) (a : EuclideanSpace ℂ S) (b : EuclideanSpace ℂ T) :
    prodL S T U (cj S a) (cj T b) = cj U (prodL S T U a b) := by
  ext μ
  rw [prodL_apply, cj_apply, ext0_neg U hU, prodL_apply, star_sum, ← Equiv.sum_comp (negE T hT)]
  refine Finset.sum_congr rfl fun ν _ => ?_
  rw [ext0_cj S hS, cj_apply, star_mul', ext0_neg T hT]
  simp only [negE, Equiv.coe_fn_mk, neg_neg, Subtype.coe_eta]
  rw [show -((μ : ℤ) - -(ν : ℤ)) = -(μ : ℤ) - ν by ring]

theorem Dθ_apply (M : ℕ) (v : EuclideanSpace ℂ (Od M)) (μ : Od M) :
    (harm M).Dθ v μ = Complex.I * ((μ : ℤ) : ℂ) * v μ := by
  simp [harm, Matrix.toEuclideanLin, Matrix.mulVec_diagonal]

theorem Dθ_cj (M : ℕ) (v : EuclideanSpace ℂ (Od M)) :
    (harm M).Dθ (cj (Od M) v) = cj (Od M) ((harm M).Dθ v) := by
  ext μ
  rw [Dθ_apply, cj_apply, cj_apply, ext0_neg _ (mem_Od_neg M), ext0_neg _ (mem_Od_neg M), Dθ_apply]
  simp only [star_mul', Complex.star_def, Complex.conj_I, Int.cast_neg, map_neg, map_intCast]
  ring

theorem cj_one (M : ℕ) : cj (Ev M) (harm M).one = (harm M).one := by
  ext k
  rw [cj_apply, ext0_one, ← ext0_self, ext0_one]
  simp only [neg_eq_zero]
  split_ifs <;> simp

/-- Ring.inverse commutes with an antilinear map that commutes with T. -/
theorem inverse_conj {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] (J : V →ₗ⋆[ℂ] V) (T : V →L[ℂ] V)
    (hT : ∀ v, T (J v) = J (T v)) (v : V) : Ring.inverse T (J v) = J (Ring.inverse T v) := by
  by_cases hU : IsUnit T
  · calc Ring.inverse T (J v) = Ring.inverse T (J (T (Ring.inverse T v))) := by rw [apply_inverse_cancel hU]
      _ = Ring.inverse T (T (J (Ring.inverse T v))) := by rw [hT]
      _ = J (Ring.inverse T v) := inverse_apply_cancel hU _
  · simp [Ring.inverse_non_unit _ hU]

section Conj

variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W] [NormedSpace ℂ W]

/-- The conjugation of all four fields. -/
def conjY (Jv : V →ₗ⋆[ℂ] V) (Jw : W →ₗ⋆[ℂ] W) :
    (V × V × W × W) →ₗ⋆[ℂ] (V × V × W × W) where
  toFun Y := (Jv Y.1, Jv Y.2.1, Jw Y.2.2.1, Jw Y.2.2.2)
  map_add' Y Z := by simp
  map_smul' r Y := by simp

theorem conjY_apply (Jv : V →ₗ⋆[ℂ] V) (Jw : W →ₗ⋆[ℂ] W) (Y : V × V × W × W) :
    conjY Jv Jw Y = (Jv Y.1, Jv Y.2.1, Jw Y.2.2.1, Jw Y.2.2.2) := rfl

/-- The products, 1 and ∂_θ commute with the conjugations Jv, Jw. -/
structure RealProducts (P : Products ℂ V W) (Jv : V →ₗ⋆[ℂ] V) (Jw : W →ₗ⋆[ℂ] W) : Prop where
  meo : ∀ c p, P.Meo (Jw c) (Jv p) = Jv (P.Meo c p)
  mee : ∀ c b, P.Mee (Jw c) (Jw b) = Jw (P.Mee c b)
  moo : ∀ p q, P.Moo (Jv p) (Jv q) = Jw (P.Moo p q)
  one : Jw P.one = P.one
  dθ : ∀ p, P.Dθ (Jv p) = Jv (P.Dθ p)

variable {P : Products ℂ V W} {Jv : V →ₗ⋆[ℂ] V} {Jw : W →ₗ⋆[ℂ] W}

theorem RealProducts.invA (hP : RealProducts P Jv Jw) (x : ℝ) (c : W) (hc : Jw c = c) (v : V) :
    Jv (Ring.inverse (Aop P x c) v) = Ring.inverse (Aop P x c) (Jv v) := by
  refine (inverse_conj Jv _ (fun w => ?_) v).symm
  simp only [Aop, _root_.sub_apply, _root_.smul_apply, one_apply_eq_self, map_sub, LinearMap.map_smulₛₗ, ← hP.meo,
    hc, map_pow, Complex.conj_ofReal]

theorem RealProducts.invB (hP : RealProducts P Jv Jw) (x : ℝ) (c : W) (hc : Jw c = c) (v : V) :
    Jv (Ring.inverse (Bop P x c) v) = Ring.inverse (Bop P x c) (Jv v) := by
  refine (inverse_conj Jv _ (fun w => ?_) v).symm
  simp only [Bop, _root_.add_apply, _root_.smul_apply, one_apply_eq_self, map_add, LinearMap.map_smulₛₗ, ← hP.meo,
    hc, map_pow, Complex.conj_ofReal]

/-- 𝓕₁ commutes with the conjugation where c is real, for real x. -/
theorem RealProducts.F1 (hP : RealProducts P Jv Jw) (x : ℝ) (Y : V × V × W × W)
    (hc : Jw Y.2.2.2 = Y.2.2.2) :
    F1 P x (conjY Jv Jw Y) = conjY Jv Jw (F1 P x Y) := by
  obtain ⟨p, m, b, c⟩ := Y
  simp only at hc
  simp only [conjY_apply, DSS.FastEigenvaluesM.F1, hc, hP.invA x c hc, hP.invB x c hc, map_add, map_sub, map_neg,
    _root_.sub_apply, LinearMap.map_smulₛₗ, ← hP.meo, ← hP.mee, hP.one, map_div₀, map_one, map_ofNat, map_inv₀,
    Complex.conj_ofReal]

/-- `jac` commutes with the conjugation at a real point (p, c), for real x. -/
theorem RealProducts.jac (hP : RealProducts P Jv Jw) (x : ℝ) (p : V) (c : W) (hp : Jv p = p) (hc : Jw c = c)
    (h : V × V × W × W) : jac P x p c (conjY Jv Jw h) = conjY Jv Jw (jac P x p c h) := by
  obtain ⟨a, m, b, d⟩ := h
  simp only [jac_apply, conjY_apply, hP.invA x c hc, hP.invB x c hc, map_add, map_sub, map_neg,
    LinearMap.map_smulₛₗ, ← hP.meo, ← hP.mee, hc, hp, map_div₀, map_one, map_ofNat, map_inv₀, Complex.conj_ofReal]

/-- `rhs` commutes with the conjugation where c is real, for real n, x, ω. -/
theorem RealProducts.rhs (hP : RealProducts P Jv Jw) (n x ω : ℝ) (Y : V × V × W × W)
    (hc : Jw Y.2.2.2 = Y.2.2.2) : rhs P n x ω (conjY Jv Jw Y) = conjY Jv Jw (rhs P n x ω Y) := by
  obtain ⟨p, m, b, c⟩ := Y
  simp only at hc
  simp only [conjY_apply, DSS.FastEigenvaluesM.rhs, hc, hP.invA x c hc, hP.invB x c hc, map_add, map_sub,
    map_neg, _root_.sub_apply, LinearMap.map_smulₛₗ, ← hP.meo, ← hP.mee, ← hP.moo, ← hP.dθ, hP.one, map_div₀,
    map_one, map_ofNat, map_inv₀, map_mul, Complex.conj_ofReal]

end Conj

/-- def:Mmodel's products, 1 and ∂_θ = diag(iμ) commute with the conjugation a ↦ (conj a₋ₖ)ₖ. -/
theorem harm_real (M : ℕ) : RealProducts (harm M) (cj (Od M)) (cj (Ev M)) where
  meo c p := prodL_cj _ _ _ (mem_Ev_neg M) (mem_Od_neg M) (mem_Od_neg M) c p
  mee c b := prodL_cj _ _ _ (mem_Ev_neg M) (mem_Ev_neg M) (mem_Ev_neg M) c b
  moo p q := prodL_cj _ _ _ (mem_Od_neg M) (mem_Od_neg M) (mem_Ev_neg M) p q
  one := cj_one M
  dθ := Dθ_cj M

/-- The coefficients (p, m, b, c) of the M-harmonic model. -/
abbrev Ys (M : ℕ) := Vo M × Vo M × We M × We M

/-- **The real system's unknowns**: the (p, m, b, c) whose four fields are real (`mem_realY`, `mem_realY_field`). -/
abbrev realY (M : ℕ) : Submodule ℝ (Ys M) := fixSub (conjY (cj (Od M)) (cj (Ev M)))

theorem conjY_conjY (M : ℕ) (Y : Ys M) :
    conjY (cj (Od M)) (cj (Ev M)) (conjY (cj (Od M)) (cj (Ev M)) Y) = Y := by
  simp only [conjY_apply, cj_cj _ (mem_Od_neg M), cj_cj _ (mem_Ev_neg M)]

theorem mem_realY (M : ℕ) (Y : Ys M) : Y ∈ realY M ↔
    IsReal (Od M) Y.1 ∧ IsReal (Od M) Y.2.1 ∧ IsReal (Ev M) Y.2.2.1 ∧ IsReal (Ev M) Y.2.2.2 := by
  rw [mem_fixSub, conjY_apply, isReal_iff_cj _ (mem_Od_neg M), isReal_iff_cj _ (mem_Od_neg M),
    isReal_iff_cj _ (mem_Ev_neg M), isReal_iff_cj _ (mem_Ev_neg M)]
  obtain ⟨p, m, b, c⟩ := Y
  simp only [Prod.mk.injEq]

theorem F1_mem (M : ℕ) (x : ℝ) (Y : Ys M) (hY : Y ∈ realY M) : F1 (harm M) x Y ∈ realY M := by
  rw [mem_fixSub] at hY ⊢
  have hc : cj (Ev M) Y.2.2.2 = Y.2.2.2 := congrArg (fun Z : Ys M => Z.2.2.2) hY
  rw [← (harm_real M).F1 x Y hc, hY]

theorem rhs_mem (M : ℕ) (n x ω : ℝ) (Y : Ys M) (hY : Y ∈ realY M) : rhs (harm M) n x ω Y ∈ realY M := by
  rw [mem_fixSub] at hY ⊢
  have hc : cj (Ev M) Y.2.2.2 = Y.2.2.2 := congrArg (fun Z : Ys M => Z.2.2.2) hY
  rw [← (harm_real M).rhs n x ω Y hc, hY]

theorem jac_mem (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) (Y : Ys M)
    (hY : Y ∈ realY M) : jac (harm M) x p c Y ∈ realY M := by
  rw [mem_fixSub] at hY ⊢
  rw [← (harm_real M).jac x p c ((isReal_iff_cj _ (mem_Od_neg M) p).1 hp)
    ((isReal_iff_cj _ (mem_Ev_neg M) c).1 hc), hY]

theorem isReal_neg (S : Finset ℤ) (a : EuclideanSpace ℂ S) (ha : IsReal S a) : IsReal S (-a) := fun k => by
  have h : ∀ j, ext0 S (-a) j = -ext0 S a j := fun j => by
    unfold ext0
    split_ifs <;> simp
  rw [h, h, ha, star_neg]

/-- 𝓕₁ on the real system, for real x. -/
def F1R (M : ℕ) (x : ℝ) (Y : realY M) : realY M := ⟨F1 (harm M) x Y, F1_mem M x Y Y.2⟩

/-- `jac` on the real system at a real point (p, c), for real x. -/
def jacR (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) :
    realY M →L[ℝ] realY M :=
  ContinuousLinearMap.codRestrict (((jac (harm M) x p c).restrictScalars ℝ).comp (realY M).subtypeL) (realY M)
    fun Y => jac_mem M x p c hp hc Y Y.2

theorem jacR_apply (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (Y : realY M) : (jacR M x p c hp hc Y : Ys M) = jac (harm M) x p c Y := rfl

/-- The point (p, −p, 1, c) of Lemma B2(M), in the real system. -/
def Y0R (M : ℕ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c) : realY M :=
  ⟨(p, -p, (harm M).one, c), (mem_realY M _).2 ⟨hp, isReal_neg _ p hp, one_isReal M, hc⟩⟩

open Polynomial in
/-- **Lemma B2(M) for the real system.** Let p, c be real, x ≠ 0 real and x² ≠ γᵢ² for the eigenvalues γᵢ of
(c_{μ−ν}). The real system's 𝓕₁ has at (p, −p, 1, c) the derivative `jacR`, the restriction of `jac` to the real
fields, whose characteristic polynomial over ℝ is ∏ᵢ (X − λ_u(γᵢ)) · (X + 1/x)^{#even} · X^{#odd + #even}, on a real
space of dimension 2(#odd + #even). -/
theorem lemmaB2M_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) :
    HasFDerivAt (F1R M x) (jacR M x p c hp hc) (Y0R M p c hp hc) ∧
      (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M).charpoly =
        (∏ i, (X - C (lam x ((cmat_herm M c hc).eigenvalues i)))) * (X - C (-x⁻¹)) ^ (Ev M).card *
          X ^ ((Od M).card + (Ev M).card) ∧
      Module.finrank ℝ (realY M) = 2 * ((Od M).card + (Ev M).card) := by
  have hB := lemmaB2M M x p c hc (by exact_mod_cast hx) fun i => by exact_mod_cast hγ i
  obtain ⟨h1, h2⟩ := charpoly_fix (conjY (cj (Od M)) (cj (Ev M))) (conjY_conjY M)
    (jac (harm M) x p c : Ys M →ₗ[ℂ] Ys M) (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M) fun r => rfl
  refine ⟨?_, Polynomial.map_injective (algebraMap ℝ ℂ) (algebraMap ℝ ℂ).injective ?_, ?_⟩
  · have hd := (hB.1.restrictScalars ℝ).comp (Y0R M p c hp hc) (realY M).subtypeL.hasFDerivAt
    rw [hasFDerivAt_iff_isLittleO_nhds_zero, ← Asymptotics.isLittleO_norm_left] at hd ⊢
    exact hd.congr_left fun h => rfl
  · rw [h1, hB.2]
    simp [Polynomial.map_prod, lam]
  · rw [h2]
    simp [finrank_euclideanSpace]
    ring

open Polynomial in
/-- **Lemma B2(M), odd M = 2N − 1**: the real system has 8N + 2 unknowns, and its Jacobian at (p, −p, 1, c) has the
2N eigenvalues λ_u(γᵢ), −1/x with multiplicity 2N + 1 and 0 with multiplicity 4N + 1. -/
theorem lemmaB2M_real_odd (M N : ℕ) (hM : M + 1 = 2 * N) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p)
    (hc : IsReal (Ev M) c) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) :
    Module.finrank ℝ (realY M) = 8 * N + 2 ∧ Fintype.card (Od M) = 2 * N ∧
      (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M).charpoly =
        (∏ i, (X - C (lam x ((cmat_herm M c hc).eigenvalues i)))) * (X - C (-x⁻¹)) ^ (2 * N + 1) *
          X ^ (4 * N + 1) := by
  have hO : Odd M := ⟨N - 1, by omega⟩
  obtain ⟨-, h2, h3⟩ := lemmaB2M_real M x p c hp hc hx hγ
  rw [card_Od M hO, card_Ev M hO] at h2 h3
  refine ⟨by rw [h3]; omega, by rw [Fintype.card_coe, card_Od M hO, hM], ?_⟩
  rw [h2, show M + 2 = 2 * N + 1 by omega, show M + 1 + (2 * N + 1) = 4 * N + 1 by omega]

/-- The coefficients of a field: (1/2π) ∫₀^{2π} a(θ) e^{−ijθ} dθ = a_j, and 0 off S. -/
theorem coef_field (S : Finset ℤ) (a : EuclideanSpace ℂ S) (j : ℤ) :
    (2 * π : ℂ)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π), field S a θ * ee (-j) θ = ext0 S a j := by
  have h : ∀ θ, field S a θ * ee (-j) θ = ∑ k : S, a k * ee ((k : ℤ) + -j) θ := fun θ => by
    rw [field, Finset.sum_mul]
    exact Finset.sum_congr rfl fun k _ => by rw [mul_assoc, ee_mul]
  simp only [h, integral_sum_ee, ext0_eq_sum, add_neg_eq_zero]
  have hπ : (2 * π : ℂ) ≠ 0 := by exact_mod_cast (by positivity : (2 * π : ℝ) ≠ 0)
  rw [← mul_assoc, inv_mul_cancel₀ hπ, one_mul]

/-- **Real coefficients are real fields**: on a symmetric set of harmonics, a₋ₖ = conj aₖ for every k if and only if
the field Σ aₖ e^{ikθ} is real for every θ. -/
theorem isReal_iff_field (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) :
    IsReal S a ↔ ∀ θ, star (field S a θ) = field S a θ := by
  refine ⟨star_field_of_isReal S hS a, fun h => (isReal_iff_cj S hS a).2 ?_⟩
  have hf : field S (cj S a) = field S a := funext fun θ => by
    rw [← h θ, star_field S hS]
    rfl
  ext k
  rw [← ext0_self, ← ext0_self, ← coef_field, ← coef_field, hf]

/-- The real system's unknowns are the (p, m, b, c) whose four fields are real-valued. -/
theorem mem_realY_field (M : ℕ) (Y : Ys M) : Y ∈ realY M ↔
    ∀ θ, star (field (Od M) Y.1 θ) = field (Od M) Y.1 θ ∧ star (field (Od M) Y.2.1 θ) = field (Od M) Y.2.1 θ ∧
      star (field (Ev M) Y.2.2.1 θ) = field (Ev M) Y.2.2.1 θ ∧
      star (field (Ev M) Y.2.2.2 θ) = field (Ev M) Y.2.2.2 θ := by
  rw [mem_realY, isReal_iff_field _ (mem_Od_neg M), isReal_iff_field _ (mem_Od_neg M),
    isReal_iff_field _ (mem_Ev_neg M), isReal_iff_field _ (mem_Ev_neg M)]
  exact ⟨fun ⟨h1, h2, h3, h4⟩ θ => ⟨h1 θ, h2 θ, h3 θ, h4 θ⟩,
    fun h => ⟨fun θ => (h θ).1, fun θ => (h θ).2.1, fun θ => (h θ).2.2.1, fun θ => (h θ).2.2.2⟩⟩

/-- Control: (b)'s bound needs every θ. For c = 2 cos 2θ at M = 1, c(0) = c(π) = 2, but the eigenvalues ±1 of
(c_{μ−ν}) are not both ≥ 2. -/
theorem control_sampled :
    ¬ ∀ (c : We 1) (hc : IsReal (Ev 1) c) (m m' : ℝ), m ≤ (field (Ev 1) c 0).re → (field (Ev 1) c 0).re ≤ m' →
      m ≤ (field (Ev 1) c π).re → (field (Ev 1) c π).re ≤ m' →
      ∀ i, m ≤ (cmat_herm 1 c hc).eigenvalues i ∧ (cmat_herm 1 c hc).eigenvalues i ≤ m' := by
  intro H
  let c : We 1 := EuclideanSpace.single (⟨2, by decide⟩ : Ev 1) (1 : ℂ) +
    EuclideanSpace.single (⟨-2, by decide⟩ : Ev 1) (1 : ℂ)
  have hc : IsReal (Ev 1) c := by
    intro k
    simp only [ext0, c, mem_Ev_neg]
    split_ifs with hk
    · simp only [PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      split_ifs <;> simp <;> omega
    · simp
  have hsum : ∑ k : Ev 1, c k = 2 := by
    simp only [c, PiLp.add_apply, PiLp.single_apply, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ,
      ite_true]
    norm_num
  have hf : ∀ θ : ℝ, (θ = 0 ∨ θ = π) → field (Ev 1) c θ = 2 := fun θ hθ => by
    rw [field, ← hsum]
    refine Finset.sum_congr rfl fun k _ => ?_
    obtain ⟨j, hj⟩ : Even (k : ℤ) := (Finset.mem_filter.1 k.2).2
    have he : ee k θ = 1 := by
      rcases hθ with rfl | rfl
      · simp [ee]
      · rw [ee, hj, ← Complex.exp_int_mul_two_pi_mul_I j]
        congr 1
        push_cast
        ring
    rw [he, mul_one]
  have h0 := hf 0 (Or.inl rfl)
  have hπ := hf π (Or.inr rfl)
  have hb := H c hc 2 2 (by simp [h0]) (by simp [h0]) (by simp [hπ]) (by simp [hπ])
  have htr := (cmat_herm 1 c hc).trace_eq_sum_eigenvalues
  have ht0 : (cmatL (Ev 1) (Od 1) (Od 1) c).trace = 0 := by
    simp only [Matrix.trace, Matrix.diag, cmatL, LinearMap.coe_mk, AddHom.coe_mk, Matrix.of_apply, sub_self]
    have : ext0 (Ev 1) c 0 = 0 := by
      simp only [ext0, c, dite_eq_left (zero_mem_Ev 1), PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      norm_num
    simp [this]
  rw [ht0] at htr
  have hre : ∑ i, (cmat_herm 1 c hc).eigenvalues i = 0 := RCLike.ofReal_eq_zero.1 (by exact_mod_cast htr.symm)
  have h4 := Finset.card_nsmul_le_sum Finset.univ (fun i => (cmat_herm 1 c hc).eigenvalues i) 2
    fun i _ => (hb i).1
  have hcard : (Finset.univ : Finset (Od 1)).card = 2 := by rw [Finset.card_univ, Fintype.card_coe]; decide
  rw [hcard, hre, nsmul_eq_mul] at h4
  norm_num at h4

/-- Control: ∂_θ needs its i. The map a ↦ (μ a_μ) sends the real field 2 cos θ to 2i sin θ, which is not real. -/
theorem control_no_i :
    ¬ ∀ v : Vo 1, IsReal (Od 1) v →
      IsReal (Od 1) (Matrix.toEuclideanLin (Matrix.diagonal fun μ : Od 1 => ((μ : ℤ) : ℂ)) v) := by
  intro H
  let v : Vo 1 := EuclideanSpace.single (⟨1, by decide⟩ : Od 1) (1 : ℂ) +
    EuclideanSpace.single (⟨-1, by decide⟩ : Od 1) (1 : ℂ)
  have hv : IsReal (Od 1) v := by
    intro k
    simp only [ext0, v, mem_Od_neg]
    split_ifs with hk
    · simp only [PiLp.add_apply, PiLp.single_apply, Subtype.mk.injEq]
      split_ifs <;> simp <;> omega
    · simp
  have h := H v hv 1
  simp [ext0, v, Matrix.toEuclideanLin, Matrix.mulVec_diagonal] at h
  simp only [show (-1 : ℤ) ∈ Od 1 by decide, show (1 : ℤ) ∈ Od 1 by decide, ite_true] at h
  norm_num at h

/-- Control: the real form needs a symmetric set of harmonics. On S = {1} the fixed points of a ↦ (conj a₋ₖ) are 0
only, of real dimension 0, not dim_ℂ = 1. -/
theorem control_nonsym :
    Module.finrank ℝ (fixSub (cj ({1} : Finset ℤ))) ≠ Module.finrank ℂ (EuclideanSpace ℂ ({1} : Finset ℤ)) := by
  have hb : fixSub (cj ({1} : Finset ℤ)) = ⊥ := by
    refine (Submodule.eq_bot_iff _).2 fun v hv => ?_
    rw [mem_fixSub] at hv
    rw [← hv]
    ext k
    have hk : (k : ℤ) = 1 := Finset.mem_singleton.1 k.2
    rw [cj_apply, ext0, dite_eq_right (by rw [hk, Finset.mem_singleton]; decide)]
    simp
  rw [hb, finrank_bot, finrank_euclideanSpace, Fintype.card_coe, Finset.card_singleton]
  decide

end

end DSS.FastEigenvaluesM
