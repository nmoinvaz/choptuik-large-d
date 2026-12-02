import DSS.FastEigenvaluesM

/-!
# Lemma B2(M): the counts and min c ≤ γᵢ ≤ max c (paper/math Lemma B2(M); FORMAL.md row 11; #1135)

`FastEigenvaluesM.lean` proves Lemma B2(M) over the complex coefficients, with γᵢ the eigenvalues of the Hermitian
matrix (c_{μ−ν}) of [c ·] on the odd harmonics. This file adds what that file leaves out. What is proved:

1. `card_Od`, `card_Ev`: for odd M, #odd = M + 1 and #even = M + 2; `card_Od_even`, `card_Ev_even`: for even M, M and
   M + 1.
2. `integral_e`, `integral_sum_ee`: ∫₀^{2π} e^{ikθ} dθ = 2π [k = 0] for k ∈ ℤ, and for finite sums.
3. `quad_eq`: with c(θ) = Σ_k c_k e^{ikθ} and a(θ) = Σ_μ a_μ e^{iμθ} (`field`), ⟨a, Ca⟩ = (1/2π)∫₀^{2π} c|a|² dθ for
   every c and a; `star_field_of_isReal`: c(θ) is real when c₋ₖ = c̄ₖ.
4. `eig_bounds`, `eig_iInf_iSup`: for real c, m ≤ c(θ) ≤ m' for every θ gives m ≤ γᵢ ≤ m', so
   ⨅_θ c(θ) ≤ γᵢ ≤ ⨆_θ c(θ).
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

end

end DSS.FastEigenvaluesM
