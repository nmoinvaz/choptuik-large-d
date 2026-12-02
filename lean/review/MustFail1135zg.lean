import DSS

/-!
#1135: 33 mutated statements under the proof scripts of the true ones in `DSS/FastEigenvaluesMReal.lean` (Lemma B2(M)
for the real system, the counts and min c ≤ γᵢ ≤ max c, FORMAL.md row 11; the controls are not copied). This file must
NOT compile. From `lean/`:

    lake env lean review/MustFail1135zg.lean      -- exit 1, with 44 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zg.py`, which copies each true theorem and changes only its
statement; a theorem of a section is copied into a section with the same variables.
-/

namespace DSS.FastEigenvaluesM

open Real Matrix

noncomputable section

/-- 2k − M + 1 in place of 2k − M: false at M = 1, {0, 2} against Od 1 = {−1, 1}. -/
theorem wrong_Od_odd (M : ℕ) (hM : Odd M) :
    Od M = (Finset.range (M + 1)).image (fun k : ℕ => 2 * (k : ℤ) - M + 1) := by
  obtain ⟨r, rfl⟩ := hM
  ext z
  simp only [Od, Finset.mem_filter, Finset.mem_Icc, Finset.mem_image, Finset.mem_range]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨s, rfl⟩⟩
    exact ⟨(s + r + 1).toNat, by push_cast at h1 h2 ⊢; omega, by push_cast at h1 h2 ⊢; omega⟩
  · rintro ⟨k, hk, rfl⟩
    exact ⟨⟨by push_cast; omega, by push_cast; omega⟩, ⟨k - r - 1, by push_cast; ring⟩⟩

/-- #odd = M + 2 in place of M + 1: false at M = 1, where Od 1 = {−1, 1} (check_b2real.py, part 5). -/
theorem wrong_card_Od (M : ℕ) (hM : Odd M) : (Od M).card = M + 2 := by
  rw [Od_odd M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M = 2 * (b : ℤ) - M := h
    omega), Finset.card_range]

/-- 2k − M in place of 2k − M − 1: false at M = 1, {−1, 1, 3} against Ev 1 = {−2, 0, 2}. -/
theorem wrong_Ev_odd (M : ℕ) (hM : Odd M) :
    Ev M = (Finset.range (M + 2)).image (fun k : ℕ => 2 * (k : ℤ) - M) := by
  obtain ⟨r, rfl⟩ := hM
  ext z
  simp only [Ev, Finset.mem_filter, Finset.mem_Icc, Finset.mem_image, Finset.mem_range]
  constructor
  · rintro ⟨⟨h1, h2⟩, ⟨s, rfl⟩⟩
    exact ⟨(s + r + 1).toNat, by push_cast at h1 h2 ⊢; omega, by push_cast at h1 h2 ⊢; omega⟩
  · rintro ⟨k, hk, rfl⟩
    exact ⟨⟨by push_cast; omega, by push_cast; omega⟩, ⟨k - r - 1, by push_cast; ring⟩⟩

/-- #even = M + 1 in place of M + 2: false at M = 1, where Ev 1 = {−2, 0, 2} (check_b2real.py, part 5). -/
theorem wrong_card_Ev (M : ℕ) (hM : Odd M) : (Ev M).card = M + 1 := by
  rw [Ev_odd M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M - 1 = 2 * (b : ℤ) - M - 1 := h
    omega), Finset.card_range]

/-- M + 1 in place of M for even M: false at M = 0, where Od 0 is empty. -/
theorem wrong_card_Od_even (M : ℕ) (hM : Even M) : (Od M).card = M + 1 := by
  rw [Od_even M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M + 1 = 2 * (b : ℤ) - M + 1 := h
    omega), Finset.card_range]

/-- M in place of M + 1 for even M: false at M = 0, where Ev 0 = {0}. -/
theorem wrong_card_Ev_even (M : ℕ) (hM : Even M) : (Ev M).card = M := by
  rw [Ev_even M hM, Finset.card_image_of_injective _ (fun a b h => by
    have h' : 2 * (a : ℤ) - M = 2 * (b : ℤ) - M := h
    omega), Finset.card_range]

/-- π in place of 2π: false at k = 0, where the integral is 2π (check_b2real.py, part 5). -/
theorem wrong_integral_e (k : ℤ) :
    ∫ θ in (0 : ℝ)..(2 * π), Complex.exp ((k : ℂ) * Complex.I * θ) = if k = 0 then (π : ℂ) else 0 := by
  split_ifs with hk
  · subst hk; simp
  · have hc : (k : ℂ) * Complex.I ≠ 0 := mul_ne_zero (by exact_mod_cast hk) Complex.I_ne_zero
    rw [integral_exp_mul_complex hc]
    have h1 : Complex.exp ((k : ℂ) * Complex.I * (2 * (π : ℂ))) = 1 := by
      rw [← Complex.exp_int_mul_two_pi_mul_I k]; ring_nf
    simp [h1]

/-- e^{i(j−k)θ} in place of e^{i(j+k)θ}: false at j = 0, k = 1, θ = π/2, i against −i (check_b2real.py, part 5). -/
theorem wrong_ee_mul (j k : ℤ) (θ : ℝ) : ee j θ * ee k θ = ee (j - k) θ := e_mul j k θ

/-- e^{ikθ} in place of e^{−ikθ}: false at k = 1, θ = π/2, −i against i (check_b2real.py, part 5). -/
theorem wrong_star_ee (k : ℤ) (θ : ℝ) : star (ee k θ) = ee k θ := by
  unfold ee
  change (starRingEnd ℂ) _ = _
  rw [← Complex.exp_conj]
  congr 1
  simp [Complex.conj_ofReal]

/-- without the factor 1/2π: false at S = T = {0}, c = v = 1, 1 against 2π (check_b2real.py, part 5). -/
theorem wrong_quad_eq (S T : Finset ℤ) (c : EuclideanSpace ℂ S) (v : T → ℂ) :
    star v ⬝ᵥ (cmatL S T T c *ᵥ v) =
      ∫ θ in (0 : ℝ)..(2 * π), field S c θ * (field T v θ * star (field T v θ)) := by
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

/-- < in place of ≤: false at a = 0, 0 < 0. -/
theorem wrong_norm_field_le (S : Finset ℤ) (a : S → ℂ) (θ : ℝ) : ‖field S a θ‖ < ∑ k, ‖a k‖ :=
  (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => by rw [norm_mul, norm_ee, mul_one])

/-- k ∈ Ev M in place of k ∈ Od M: false at M = 1, k = 1, where −1 is odd and 1 is not even. -/
theorem wrong_mem_Od_neg (M : ℕ) (k : ℤ) : -k ∈ Od M ↔ k ∈ Ev M := by
  simp only [Od, Finset.mem_filter, Finset.mem_Icc, odd_neg]
  constructor <;> rintro ⟨⟨h1, h2⟩, h3⟩ <;> exact ⟨⟨by omega, by omega⟩, h3⟩

/-- conj a_k in place of conj a_{−k}: false at S = {−1, 1}, a = e_1, θ = π/2, −i against i (check_b2real.py, part 5). -/
theorem wrong_star_field (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) (θ : ℝ) :
    star (field S a θ) = ∑ k : S, star (ext0 S a k) * ee k θ := by
  rw [field, star_sum, ← Equiv.sum_comp (negE S hS)]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp only [star_mul', star_ee, negE, Equiv.coe_fn_mk, ext0, dite_eq_left ((hS k).2 k.2), neg_neg]

/-- the strict bound m < γᵢ: false at M = 1, c = 1 (constant), m = m' = 1, where γᵢ = 1 (check_b2real.py, part 5). -/
theorem wrong_eig_bounds (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) (m m' : ℝ)
    (hm : ∀ θ, m ≤ (field (Ev M) c θ).re) (hm' : ∀ θ, (field (Ev M) c θ).re ≤ m') (i : Od M) :
    m < (cmat_herm M c hc).eigenvalues i ∧ (cmat_herm M c hc).eigenvalues i ≤ m' := by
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

/-- γᵢ ≤ inf c in place of γᵢ ≤ sup c: false at M = 1, c = 2 cos 2θ (c₂ = c₋₂ = 1), where γ = ±1 and inf c = −2
(check_b2real.py, part 5). -/
theorem wrong_eig_iInf_iSup (M : ℕ) (c : EuclideanSpace ℂ (Ev M)) (hc : IsReal (Ev M) c) (i : Od M) :
    ⨅ θ, (field (Ev M) c θ).re ≤ (cmat_herm M c hc).eigenvalues i ∧
      (cmat_herm M c hc).eigenvalues i ≤ ⨅ θ, (field (Ev M) c θ).re := by
  have hb : ∀ θ, |(field (Ev M) c θ).re| ≤ ∑ k, ‖c k‖ := fun θ =>
    (Complex.abs_re_le_norm _).trans (norm_field_le _ _ θ)
  exact eig_bounds M c hc _ _
    (fun θ => ciInf_le ⟨-∑ k, ‖c k‖, by rintro _ ⟨θ', rfl⟩; exact neg_le_of_abs_le (hb θ')⟩ θ)
    (fun θ => le_ciSup ⟨∑ k, ‖c k‖, by rintro _ ⟨θ', rfl⟩; exact le_of_abs_le (hb θ')⟩ θ) i

/-- conj a_k in place of conj a_{−k}: false at S = {−1, 1}, a = e_1, k = −1, 1 against 0. -/
theorem wrong_cj_apply (S : Finset ℤ) (a : EuclideanSpace ℂ S) (k : S) : cj S a k = star (ext0 S a k) := rfl

/-- conj a_j in place of conj a_{−j}: false at S = {−1, 1}, a = e_1, j = −1, 1 against 0. -/
theorem wrong_ext0_cj (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) (j : ℤ) :
    ext0 S (cj S a) j = star (ext0 S a j) := by
  by_cases h : j ∈ S
  · rw [ext0, dite_eq_left h, cj_apply]
  · rw [ext0, dite_eq_right h, ext0, dite_eq_right fun h' => h ((hS j).1 h'), star_zero]

/-- cj a = −a in place of cj a = a: false at S = {0}, a = e_0, which is real with cj a = a ≠ −a. -/
theorem wrong_isReal_iff_cj (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) :
    IsReal S a ↔ cj S a = -a := by
  constructor
  · intro ha
    ext k
    rw [cj_apply, ha, star_star, ext0_self]
  · intro ha k
    have h := ext0_cj S hS a (-k)
    rwa [ha, neg_neg] at h

section RealForm

variable {V : Type*} [AddCommGroup V] [Module ℂ V] [Module ℝ V] [IsScalarTower ℝ ℂ V]

/-- the ℝ-span in place of the ℂ-span: false at V = ℂ, J = conj, b = (1), where the ℝ-span of 1 is ℝ. -/
theorem wrong_span_fix (J : V →ₗ⋆[ℂ] V) (hJ : ∀ v, J (J v) = v) {ι : Type*} [Fintype ι]
    (b : Module.Basis ι ℝ (fixSub J)) : ⊤ ≤ Submodule.span ℝ (Set.range fun i => (b i : V)) := by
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

/-- dim_ℝ Fix J = 2 dim_ℂ V in place of dim_ℂ V: false at V = ℂ, J = conj, T = 0, where Fix J = ℝ, 1 against 2. -/
theorem wrong_charpoly_fix [FiniteDimensional ℂ V] [FiniteDimensional ℝ V] (J : V →ₗ⋆[ℂ] V) (hJ : ∀ v, J (J v) = v)
    (T : V →ₗ[ℂ] V) (TR : fixSub J →ₗ[ℝ] fixSub J) (hT : ∀ r, (TR r : V) = T r) :
    TR.charpoly.map (algebraMap ℝ ℂ) = T.charpoly ∧ Module.finrank ℝ (fixSub J) = 2 * Module.finrank ℂ V := by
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

/-- without the conjugation on the right: false at S = T = U = {0}, a = i e_0, b = e_0, −i against i (check_b2real.py,
part 5). -/
theorem wrong_prodL_cj (S T U : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (hT : ∀ k, -k ∈ T ↔ k ∈ T)
    (hU : ∀ k, -k ∈ U ↔ k ∈ U) (a : EuclideanSpace ℂ S) (b : EuclideanSpace ℂ T) :
    prodL S T U (cj S a) (cj T b) = prodL S T U a b := by
  ext μ
  rw [prodL_apply, cj_apply, ext0_neg U hU, prodL_apply, star_sum, ← Equiv.sum_comp (negE T hT)]
  refine Finset.sum_congr rfl fun ν _ => ?_
  rw [ext0_cj S hS, cj_apply, star_mul', ext0_neg T hT]
  simp only [negE, Equiv.coe_fn_mk, neg_neg, Subtype.coe_eta]
  rw [show -((μ : ℤ) - -(ν : ℤ)) = -(μ : ℤ) - ν by ring]

/-- ∂_θ without its i: false at M = 1, v = e_1, μ = 1, i against 1 (check_b2real.py, part 5). -/
theorem wrong_Dθ_apply (M : ℕ) (v : EuclideanSpace ℂ (Od M)) (μ : Od M) :
    (harm M).Dθ v μ = ((μ : ℤ) : ℂ) * v μ := by
  simp [harm, Matrix.toEuclideanLin, Matrix.mulVec_diagonal]

/-- ∂_θ v in place of ∂_θ (cj v): false at M = 1, v = e_1, i e_1 against −i e_{−1} (check_b2real.py, part 5). -/
theorem wrong_Dθ_cj (M : ℕ) (v : EuclideanSpace ℂ (Od M)) :
    (harm M).Dθ v = cj (Od M) ((harm M).Dθ v) := by
  ext μ
  rw [Dθ_apply, cj_apply, cj_apply, ext0_neg _ (mem_Od_neg M), ext0_neg _ (mem_Od_neg M), Dθ_apply]
  simp only [star_mul', Complex.star_def, Complex.conj_I, Int.cast_neg, map_neg, map_intCast]
  ring

/-- −1 in place of 1: false at every M, since 1 = e_0 ≠ 0. -/
theorem wrong_cj_one (M : ℕ) : cj (Ev M) (harm M).one = -(harm M).one := by
  ext k
  rw [cj_apply, ext0_one, ← ext0_self, ext0_one]
  simp only [neg_eq_zero]
  split_ifs <;> simp

/-- without J on the right: false at V = ℂ, J = conj, T = 1, v = i, −i against i. -/
theorem wrong_inverse_conj {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] (J : V →ₗ⋆[ℂ] V) (T : V →L[ℂ] V)
    (hT : ∀ v, T (J v) = J (T v)) (v : V) : Ring.inverse T (J v) = Ring.inverse T v := by
  by_cases hU : IsUnit T
  · calc Ring.inverse T (J v) = Ring.inverse T (J (T (Ring.inverse T v))) := by rw [apply_inverse_cancel hU]
      _ = Ring.inverse T (T (J (Ring.inverse T v))) := by rw [hT]
      _ = J (Ring.inverse T v) := inverse_apply_cancel hU _
  · simp [Ring.inverse_non_unit _ hU]

section Conj

variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W] [NormedSpace ℂ W]

variable {P : Products ℂ V W} {Jv : V →ₗ⋆[ℂ] V} {Jw : W →ₗ⋆[ℂ] W}

/-- without the conjugation of v: false at P = harm 1, Jv = cj, Jw = cj, x = 2, c = 1, v = i e_1, where A = x² − x = 2,
−(i/2) e_{−1} against (i/2) e_1 (check_b2real.py, part 5). -/
theorem wrong_RealProducts_invA (hP : RealProducts P Jv Jw) (x : ℝ) (c : W) (hc : Jw c = c) (v : V) :
    Jv (Ring.inverse (Aop P x c) v) = Ring.inverse (Aop P x c) v := by
  refine (inverse_conj Jv _ (fun w => ?_) v).symm
  simp only [Aop, _root_.sub_apply, _root_.smul_apply, one_apply_eq_self, map_sub, LinearMap.map_smulₛₗ, ← hP.meo,
    hc, map_pow, Complex.conj_ofReal]

/-- cj p = −p in place of cj p = p: false at P = harm 1, x = 2, c = 1, p = i(e_1 + e_{−1}), h = (0, 0, 1, 0), where the
p components are p/2 against −p/2 (check_b2real.py, part 5). -/
theorem wrong_RealProducts_jac (hP : RealProducts P Jv Jw) (x : ℝ) (p : V) (c : W) (hp : Jv p = -p) (hc : Jw c = c)
    (h : V × V × W × W) : jac P x p c (conjY Jv Jw h) = conjY Jv Jw (jac P x p c h) := by
  obtain ⟨a, m, b, d⟩ := h
  simp only [jac_apply, conjY_apply, hP.invA x c hc, hP.invB x c hc, map_add, map_sub, map_neg,
    LinearMap.map_smulₛₗ, ← hP.meo, ← hP.mee, hc, hp, map_div₀, map_one, map_ofNat, map_inv₀, Complex.conj_ofReal]

end Conj

/-- without the reality of c: false at M = 1, Y = (0, 0, 0, i). -/
theorem wrong_mem_realY (M : ℕ) (Y : Ys M) : Y ∈ realY M ↔
    IsReal (Od M) Y.1 ∧ IsReal (Od M) Y.2.1 ∧ IsReal (Ev M) Y.2.2.1 := by
  rw [mem_fixSub, conjY_apply, isReal_iff_cj _ (mem_Od_neg M), isReal_iff_cj _ (mem_Od_neg M),
    isReal_iff_cj _ (mem_Ev_neg M), isReal_iff_cj _ (mem_Ev_neg M)]
  obtain ⟨p, m, b, c⟩ := Y
  simp only [Prod.mk.injEq]

open Polynomial in
/-- the roots −λ_u(γᵢ) in place of λ_u(γᵢ): false at M = 1, x = 2, p = 0, c = 1, where γ = 1, 1 and λ_u(1) = 1/6
(check_b2real.py, part 5). -/
theorem wrong_lemmaB2M_real (M : ℕ) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p) (hc : IsReal (Ev M) c)
    (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) :
    HasFDerivAt (F1R M x) (jacR M x p c hp hc) (Y0R M p c hp hc) ∧
      (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M).charpoly =
        (∏ i, (X - C (-lam x ((cmat_herm M c hc).eigenvalues i)))) * (X - C (-x⁻¹)) ^ (Ev M).card *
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
/-- 8N + 1 unknowns in place of 8N + 2: false at M = 1, N = 1, where the real dimension is 2(2 + 3) = 10
(check_b2real.py, part 5). -/
theorem wrong_lemmaB2M_real_odd (M N : ℕ) (hM : M + 1 = 2 * N) (x : ℝ) (p : Vo M) (c : We M) (hp : IsReal (Od M) p)
    (hc : IsReal (Ev M) c) (hx : x ≠ 0) (hγ : ∀ i, x ^ 2 ≠ (cmat_herm M c hc).eigenvalues i ^ 2) :
    Module.finrank ℝ (realY M) = 8 * N + 1 ∧ Fintype.card (Od M) = 2 * N ∧
      (jacR M x p c hp hc : realY M →ₗ[ℝ] realY M).charpoly =
        (∏ i, (X - C (lam x ((cmat_herm M c hc).eigenvalues i)))) * (X - C (-x⁻¹)) ^ (2 * N + 1) *
          X ^ (4 * N + 1) := by
  have hO : Odd M := ⟨N - 1, by omega⟩
  obtain ⟨-, h2, h3⟩ := lemmaB2M_real M x p c hp hc hx hγ
  rw [card_Od M hO, card_Ev M hO] at h2 h3
  refine ⟨by rw [h3]; omega, by rw [Fintype.card_coe, card_Od M hO, hM], ?_⟩
  rw [h2, show M + 2 = 2 * N + 1 by omega, show M + 1 + (2 * N + 1) = 4 * N + 1 by omega]

/-- e^{ijθ} in place of e^{−ijθ}: false at S = {1}, a = e_1, j = 1, 0 against 1 (check_b2real.py, part 5). -/
theorem wrong_coef_field (S : Finset ℤ) (a : EuclideanSpace ℂ S) (j : ℤ) :
    (2 * π : ℂ)⁻¹ * ∫ θ in (0 : ℝ)..(2 * π), field S a θ * ee j θ = ext0 S a j := by
  have h : ∀ θ, field S a θ * ee (-j) θ = ∑ k : S, a k * ee ((k : ℤ) + -j) θ := fun θ => by
    rw [field, Finset.sum_mul]
    exact Finset.sum_congr rfl fun k _ => by rw [mul_assoc, ee_mul]
  simp only [h, integral_sum_ee, ext0_eq_sum, add_neg_eq_zero]
  have hπ : (2 * π : ℂ) ≠ 0 := by exact_mod_cast (by positivity : (2 * π : ℝ) ≠ 0)
  rw [← mul_assoc, inv_mul_cancel₀ hπ, one_mul]

/-- conj a(θ) = −a(θ) in place of a(θ) real: false at S = {0}, a = e_0, the field 1. -/
theorem wrong_isReal_iff_field (S : Finset ℤ) (hS : ∀ k, -k ∈ S ↔ k ∈ S) (a : EuclideanSpace ℂ S) :
    IsReal S a ↔ ∀ θ, star (field S a θ) = -field S a θ := by
  refine ⟨star_field_of_isReal S hS a, fun h => (isReal_iff_cj S hS a).2 ?_⟩
  have hf : field S (cj S a) = field S a := funext fun θ => by
    rw [← h θ, star_field S hS]
    rfl
  ext k
  rw [← ext0_self, ← ext0_self, ← coef_field, ← coef_field, hf]

/-- conj c(θ) = −c(θ) in place of c(θ) real: false at M = 1, Y = (0, 0, 0, 1). -/
theorem wrong_mem_realY_field (M : ℕ) (Y : Ys M) : Y ∈ realY M ↔
    ∀ θ, star (field (Od M) Y.1 θ) = field (Od M) Y.1 θ ∧ star (field (Od M) Y.2.1 θ) = field (Od M) Y.2.1 θ ∧
      star (field (Ev M) Y.2.2.1 θ) = field (Ev M) Y.2.2.1 θ ∧
      star (field (Ev M) Y.2.2.2 θ) = -field (Ev M) Y.2.2.2 θ := by
  rw [mem_realY, isReal_iff_field _ (mem_Od_neg M), isReal_iff_field _ (mem_Od_neg M),
    isReal_iff_field _ (mem_Ev_neg M), isReal_iff_field _ (mem_Ev_neg M)]
  exact ⟨fun ⟨h1, h2, h3, h4⟩ θ => ⟨h1 θ, h2 θ, h3 θ, h4 θ⟩,
    fun h => ⟨fun θ => (h θ).1, fun θ => (h θ).2.1, fun θ => (h θ).2.2.1, fun θ => (h θ).2.2.2⟩⟩

end

end DSS.FastEigenvaluesM
