import DSS.NKHypCheck
import DSS.NKHypDE
import DSS.NKHypParity
import DSS.NKHypCurv
import DSS.NKHypNodes2

/-!
#1329 (leancurv, proof/FORMAL.md rows 100 to 103): for every theorem of `DSS/NKHypCheck.lean`, `DSS/NKHypDE.lean`, `DSS/NKHypParity.lean`, `DSS/NKHypCurv.lean`, `DSS/NKHypNodes2.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leancurv_3.lean     -- exit 1, with 13 errors

Made by `review/make_mustfail_leancurv.py` from the sources.
-/

-- NKHypCheck
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindNums
open Metric Set DSS.NKAlgebra DSS.NKFieldWF DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKBoxArith DSS.NKNodes DSS.NKNumbers DSS.NKCenterData DSS.NKWideContr DSS.NKWideB DSS.NKWideOm DSS.NKWideTau5 DSS.NKBindCol DSS.NKBindRes DSS.NKContrNumbers DSS.NKReal DSS.NKWideColumn
end DSS.NKBindNums

-- NKHypDE
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypDE
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKHypGrow DSS.NKBindContr Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
section Node
section Ell
end Ell
end Node
section Data2
end Data2
section Ball
end Ball
end DSS.NKHypDE

-- NKHypParity
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypParity
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
section Podd
end Podd
section Copies

-- BEGIN GENERATED (review/make_nkhypparity.py)
end Copies
end DSS.NKHypParity

-- NKHypCurv
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypCurv
open Metric Set
variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W] [NormedSpace ℂ W]
theorem wrong_unit_smul {u : V} {a : ℝ} (ha : 0 < a) (hu : ‖u‖ = a) : ¬ (‖((a : ℂ)⁻¹) • u‖ = 1) := by
  rw [norm_smul, norm_inv, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ha, hu]
  exact inv_mul_cancel₀ ha.ne'
theorem wrong_second_diff_cauchy {f : V → W} {x₀ x : V} {r r₂ M : ℝ} (hr : r < r₂) (hdiff : ∀ y, ‖y - x₀‖ ≤ r₂ → DifferentiableAt ℂ f y)
    (hM : ∀ y, ‖y - x₀‖ ≤ r₂ → ‖f y‖ ≤ M) (hx : ‖x - x₀‖ ≤ r) (k : V) : ¬ (‖fderiv ℂ f x k - fderiv ℂ f x₀ k‖ ≤ M / ((r₂ - r) / 2) ^ 2 * ‖x - x₀‖ * ‖k‖) := by
  set ρ₁ := (r₂ - r) / 2 with hρ₁
  have hρ : 0 < ρ₁ := by rw [hρ₁]; linarith
  have hr0 : 0 ≤ r := (norm_nonneg _).trans hx
  rcases eq_or_ne k 0 with hk0 | hk0
  · simp [hk0]
  rcases eq_or_ne x x₀ with hxx | hxx
  · simp [hxx]
  have ha : 0 < ‖x - x₀‖ := norm_pos_iff.2 (sub_ne_zero.2 hxx)
  have hkn : 0 < ‖k‖ := norm_pos_iff.2 hk0
  set a := ‖x - x₀‖ with hadef
  set uh : V := ((a : ℂ)⁻¹) • (x - x₀) with huh
  set kh : V := ((‖k‖ : ℂ)⁻¹) • k with hkh
  have huh1 : ‖uh‖ = 1 := unit_smul ha rfl
  have hkh1 : ‖kh‖ = 1 := unit_smul hkn rfl
  have hxuh : x = x₀ + (a : ℂ) • uh := by
    rw [huh, smul_smul, mul_inv_cancel₀ (by exact_mod_cast ha.ne'), one_smul]; abel
  have hkk : k = (‖k‖ : ℂ) • kh := by
    rw [hkh, smul_smul, mul_inv_cancel₀ (by exact_mod_cast hkn.ne'), one_smul]
  have hnorm : ∀ s t : ℂ, ‖x₀ + s • uh + t • kh - x₀‖ ≤ ‖s‖ + ‖t‖ := fun s t => by
    have : x₀ + s • uh + t • kh - x₀ = s • uh + t • kh := by abel
    rw [this]
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · rw [norm_smul, huh1, mul_one]
    · rw [norm_smul, hkh1, mul_one]
  have hP : ∀ (t : ℂ) (z : ℂ), DifferentiableAt ℂ (fun s : ℂ => x₀ + s • uh + t • kh) z := fun t z => by fun_prop
  -- Cauchy in s, for ‖t‖ = ρ₁
  have hs_diff : ∀ t : ℂ, ‖t‖ ≤ ρ₁ → ∀ s : ℂ, ‖s‖ ≤ r + ρ₁ → DifferentiableAt ℂ (fun s : ℂ => f (x₀ + s • uh + t • kh)) s := by
    intro t ht s hs
    refine DifferentiableAt.comp s (hdiff _ ?_) (hP t s)
    refine (hnorm s t).trans ?_
    rw [hρ₁] at ht hs; linarith
  have hs_deriv : ∀ t : ℂ, ‖t‖ = ρ₁ → ∀ s₀ : ℂ, ‖s₀‖ ≤ r → ‖deriv (fun s : ℂ => f (x₀ + s • uh + t • kh)) s₀‖ ≤ M / ρ₁ := by
    intro t ht s₀ hs₀
    refine Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hρ ?_ ?_
    · refine DifferentiableOn.diffContOnCl ?_
      rw [closure_ball _ hρ.ne']
      intro z hz
      refine (hs_diff t ht.le z ?_).differentiableWithinAt
      have : ‖z‖ ≤ ‖s₀‖ + ρ₁ := by
        have := mem_closedBall_iff_norm.1 hz  -- ‖z - s₀‖ ≤ ρ₁
        calc ‖z‖ = ‖(z - s₀) + s₀‖ := by ring_nf
          _ ≤ ‖z - s₀‖ + ‖s₀‖ := norm_add_le _ _
          _ ≤ ρ₁ + ‖s₀‖ := by linarith
          _ = ‖s₀‖ + ρ₁ := by ring
      linarith
    · intro z hz
      refine hM _ ((hnorm z t).trans ?_)
      have : ‖z‖ ≤ ‖s₀‖ + ρ₁ := by
        have := mem_sphere_iff_norm.1 hz
        calc ‖z‖ = ‖(z - s₀) + s₀‖ := by ring_nf
          _ ≤ ‖z - s₀‖ + ‖s₀‖ := norm_add_le _ _
          _ ≤ ρ₁ + ‖s₀‖ := by linarith
          _ = ‖s₀‖ + ρ₁ := by ring
      rw [ht]; rw [hρ₁] at this ⊢; linarith
  -- the mean value step
  have hs_mv : ∀ t : ℂ, ‖t‖ = ρ₁ → ‖f (x + t • kh) - f (x₀ + t • kh)‖ ≤ M / ρ₁ * a := by
    intro t ht
    have h := (convex_closedBall (0 : ℂ) r).norm_image_sub_le_of_norm_deriv_le (f := fun s : ℂ => f (x₀ + s • uh + t • kh)) (C := M / ρ₁)
      (fun s hs => hs_diff t ht.le s (by have := mem_closedBall_zero_iff.1 hs; linarith))
      (fun s hs => hs_deriv t ht s (mem_closedBall_zero_iff.1 hs)) (x := 0) (y := (a : ℂ)) (by simp [hr0])
      (by simp [Complex.norm_real, abs_of_pos ha]; exact hx)
    simp only [zero_smul, add_zero, sub_zero, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ha] at h
    rw [← hxuh] at h
    exact h
  -- Cauchy in t
  set g : ℂ → W := fun t => f (x + t • kh) - f (x₀ + t • kh) with hg
  have hxd : ∀ y : V, ‖y - x₀‖ ≤ r₂ → DifferentiableAt ℂ f y := hdiff
  have hdt : ∀ (y : V), ‖y - x₀‖ + ρ₁ ≤ r₂ → ∀ t : ℂ, ‖t‖ ≤ ρ₁ → DifferentiableAt ℂ (fun t : ℂ => f (y + t • kh)) t := by
    intro y hy t ht
    refine DifferentiableAt.comp t (hdiff _ ?_) (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => y + t • kh) t)
    have : y + t • kh - x₀ = (y - x₀) + t • kh := by abel
    rw [this]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, hkh1, mul_one]; linarith
  have hg_diff : ∀ t : ℂ, ‖t‖ ≤ ρ₁ → DifferentiableAt ℂ g t := fun t ht => by
    refine (hdt x ?_ t ht).sub (hdt x₀ ?_ t ht)
    · rw [hρ₁]; rw [hρ₁] at *; linarith
    · simp; rw [hρ₁]; linarith
  have hg_deriv : ‖deriv g 0‖ ≤ (M / ρ₁ * a) / ρ₁ := by
    refine Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hρ ?_ ?_
    · refine DifferentiableOn.diffContOnCl ?_
      rw [closure_ball _ hρ.ne']
      intro t ht
      exact (hg_diff t (by simpa using mem_closedBall_zero_iff.1 ht)).differentiableWithinAt
    · intro t ht
      exact hs_mv t (by simpa using mem_sphere_zero_iff_norm.1 ht)
  have hD1 : HasDerivAt (fun t : ℂ => f (x + t • kh)) (fderiv ℂ f x kh) 0 := by
    have h1 : HasFDerivAt f (fderiv ℂ f x) (x + (0 : ℂ) • kh) := by
      simp only [zero_smul, add_zero]; exact (hdiff x (by rw [hρ₁] at *; linarith)).hasFDerivAt
    have h2 : HasDerivAt (fun t : ℂ => x + t • kh) kh 0 := by
      simpa using ((hasDerivAt_id (0 : ℂ)).smul_const kh).const_add x
    have := h1.comp_hasDerivAt (0 : ℂ) h2
    exact this
  have hD0 : HasDerivAt (fun t : ℂ => f (x₀ + t • kh)) (fderiv ℂ f x₀ kh) 0 := by
    have h1 : HasFDerivAt f (fderiv ℂ f x₀) (x₀ + (0 : ℂ) • kh) := by
      simp only [zero_smul, add_zero]; exact (hdiff x₀ (by simp; rw [hρ₁] at *; linarith)).hasFDerivAt
    have h2 : HasDerivAt (fun t : ℂ => x₀ + t • kh) kh 0 := by
      simpa using ((hasDerivAt_id (0 : ℂ)).smul_const kh).const_add x₀
    have := h1.comp_hasDerivAt (0 : ℂ) h2
    exact this
  have hdg : deriv g 0 = fderiv ℂ f x kh - fderiv ℂ f x₀ kh := (hD1.sub hD0).deriv
  rw [hdg] at hg_deriv
  have hfin : ‖fderiv ℂ f x k - fderiv ℂ f x₀ k‖ = ‖k‖ * ‖fderiv ℂ f x kh - fderiv ℂ f x₀ kh‖ := by
    have e1 : fderiv ℂ f x k = (‖k‖ : ℂ) • fderiv ℂ f x kh := by rw [← map_smul, ← hkk]
    have e2 : fderiv ℂ f x₀ k = (‖k‖ : ℂ) • fderiv ℂ f x₀ kh := by rw [← map_smul, ← hkk]
    rw [e1, e2, ← smul_sub, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hkn]
  rw [hfin]
  calc ‖k‖ * ‖fderiv ℂ f x kh - fderiv ℂ f x₀ kh‖ ≤ ‖k‖ * ((M / ρ₁ * a) / ρ₁) := mul_le_mul_of_nonneg_left hg_deriv hkn.le
    _ = M / ρ₁ ^ 2 * a * ‖k‖ := by field_simp
section Odd
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_norm_a_near_c {e : ℝ} {ω : ℝ} {ω' : ℂ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) (hω : ‖ω' - (ω : ℂ)‖ ≤ s * |ω|) (j : ℕ) (μ : ℤ) : ¬ (‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * μ * ω')‖ ≤
      1 / (1 - s) * ‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * μ * (ω : ℂ))‖) := by
  have hs1 : 0 < 1 - s := by linarith
  have hj : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
  set D := (2 * j + 1 : ℂ) + Complex.I * μ * ω' with hD
  set D₀ := (2 * j + 1 : ℂ) + Complex.I * μ * (ω : ℂ) with hD₀
  have hD0n : 2 * (j : ℝ) + 1 ≤ ‖D₀‖ := by
    have := Complex.abs_re_le_norm D₀
    have hre : D₀.re = 2 * (j : ℝ) + 1 := by simp [hD₀]
    rw [hre, abs_of_pos hj] at this; exact this
  have h1 : ‖D - D₀‖ ≤ s * ‖D₀‖ := by
    have : D - D₀ = Complex.I * (μ : ℂ) * (ω' - (ω : ℂ)) := by rw [hD, hD₀]; ring
    rw [this, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast]
    calc |(μ : ℝ)| * ‖ω' - (ω : ℂ)‖ ≤ |(μ : ℝ)| * (s * |ω|) := mul_le_mul_of_nonneg_left hω (abs_nonneg _)
      _ = s * (|(μ : ℝ)| * |ω|) := by ring
      _ ≤ s * ‖D₀‖ := by
        have h5 := DSS.NKAlgebra.norm_den_ge (2 * (j : ℝ) + 1) μ ω
        have h6 : (((2 * (j : ℝ) + 1 : ℝ)) : ℂ) = 2 * (j : ℂ) + 1 := by push_cast; ring
        rw [h6] at h5
        exact mul_le_mul_of_nonneg_left h5 hs0
  have h3 : (1 - s) * ‖D₀‖ ≤ ‖D‖ := by
    have := norm_sub_norm_le D₀ D
    rw [norm_sub_rev] at this
    linarith
  have hD0pos : 0 < ‖D₀‖ := lt_of_lt_of_le hj hD0n
  rw [norm_div, norm_div]
  by_cases hDz : ‖D‖ = 0
  · rw [hDz, div_zero]; positivity
  have hDpos : 0 < ‖D‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hDz)
  rw [div_le_iff₀ hDpos]
  have hk : 1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * j + 1))‖ / ‖D₀‖) * ‖D‖ ≥
      1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * j + 1))‖ / ‖D₀‖) * ((1 - s) * ‖D₀‖) :=
    mul_le_mul_of_nonneg_left h3 (by positivity)
  have hk2 : 1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * j + 1))‖ / ‖D₀‖) * ((1 - s) * ‖D₀‖) = ‖(1 + (e : ℂ) * (2 * j + 1))‖ := by field_simp
  linarith
theorem wrong_hXA_odd_c {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {ω' : ℂ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) (hω' : ‖ω' - (ω : ℂ)‖ ≤ s * |ω|) {wlow XA : ℝ} (hw : 0 < wlow)
    (hwω : wlow ≤ |ω|) (hAf : 1 / Real.sqrt (1 + wlow ^ 2) + e ≤ XA)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) : ¬ (‖XhP K T M w ((thetaX ρ).symm (Aop ρ 0 e ω' f, 0))‖ ≤ 1 / (1 - s) * XA * ‖f‖) := by
  have hXA0 : 0 ≤ XA := le_trans (by positivity) hAf
  have hs1 : 0 < 1 - s := by linarith
  have hk0 : 0 ≤ 1 / (1 - s) := by positivity
  have hre : ω'.re ≠ 0 := by
    have := abs_re_ge_near hω'
    have h2 : 0 < (1 - s) * |ω| := mul_pos hs1 (abs_pos.2 hω)
    intro h0; rw [h0, abs_zero] at this; linarith
  unfold XhP
  simp only [ContinuousLinearMap.comp_apply, Ppi_symm]
  have hD := XhPoly_diag_le hK hT M w ((Podd ρ).comp (Aop ρ 0 e ω'))
    (fun p => ((1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * ω')) * ((1 - (-1 : ℂ) ^ p.2) / 2))
    (fun f p => ?_) (XD := 1 / (1 - s) * XA) (fun p _ => ?_) (fun p hp => ?_) (mul_nonneg hk0 hXA0) f
  · exact hD
  · rw [ContinuousLinearMap.comp_apply, coef_Podd]
    have := coef_Aop (ρ := ρ) 0 e ω' hre f p.1 p.2
    rw [this]; ring
  · rcases Int.even_or_odd p.2 with h | h
    · rw [q_even h]; simpa using mul_nonneg hk0 hXA0
    · rw [q_odd (Int.not_even_iff_odd.2 h), mul_one]
      calc _ ≤ 1 / (1 - s) * ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ := norm_a_near_c hs0 hs hω' p.1 p.2
        _ ≤ 1 / (1 - s) * XA := mul_le_mul_of_nonneg_left ((norm_a_le_odd he hw hwω p.1 (Int.not_even_iff_odd.2 h)).trans hAf) hk0
  · have hodd : ¬ Even p.2 := hT _ hp
    rw [q_odd hodd, mul_one]
    calc _ ≤ 1 / (1 - s) * ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ :=
          mul_le_mul_of_nonneg_right (norm_a_near_c hs0 hs hω' p.1 p.2) (Finset.sum_nonneg fun _ _ => norm_nonneg _)
      _ = 1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) := by ring
      _ ≤ 1 / (1 - s) * XA := mul_le_mul_of_nonneg_left (hin p hp) hk0
end Odd
section Reach
open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes DSS.NKHigh Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_cell_norms1 {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 s dE d : ℝ} {r : NodeRow} {ρq : ℚ} (hρq : ρ = ρq)
    {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) (hek0 : 0 ≤ ek) (hde0 : 0 ≤ de) (hs0 : 0 ≤ s) (hs : s < 1)
    (hw1 : w1 ≤ s * |ω₀|) (hK : 1 / (1 - s) ≤ (r.K : ℝ)) (hε : 0 < r.eps1) (hq0 : 0 ≤ r.q) (hq1 : r.q < 1) (hK0 : 0 ≤ r.K) (hW0 : 0 ≤ r.Wb)
    (hZ0 : 0 ≤ r.Zb) (hP0 : 0 ≤ r.Pb) (hE0 : 0 ≤ r.Eb) (hρε : ρq * r.eps1 < 1) (hqb : qbRat ρq r.bk r.K r.Wb r.Zb r.Pb r.Eb r.eps1 ≤ r.q)
    (hbk0 : 0 ≤ r.bk) (hbk1 : r.bk < 1) (hbk : ek + de ≤ r.bk) (hPnn : ∀ e' ∈ P, 0 ≤ e')
    {n : GN} {E : S ρ} (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)
    (hdE : ∀ e' ∈ P, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE)
    (hWb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).W ≤ r.Wb) (hZb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).Z ≤ r.Zb)
    (hPb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).P ≤ r.Pb) (hEb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).E ≤ r.Eb)
    (hres : stepG ρ ek de y1 (1 / (1 - s)) dE 1 n 0 < (1 - (r.q : ℝ)) * r.eps1)
    (hd0 : 0 ≤ d) (hstep : stepG ρ ek de y1 (1 / (1 - s)) dE 1 n d ≤ d)
    {e' : ℝ} (he' : e' ∈ P) (hd : |e' - ek| ≤ de) {Y' : S ρ} {ω' : ℂ} (hy1 : ‖Y' - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1)
    (hy2 : ‖ω' - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1)
    {E' : S ρ} (hE' : E' = Phi ρ e' ω' Y' E') : ¬ (FieldNorms ρ 0 (e' : ℂ) (e1 e' : ℂ) ω' Y' E' (growOut ρ ek de y1 (1 / (1 - s)) n d)) := by
  have hρ : 0 < ρ := Fact.out
  have hs1 : 0 < 1 - s := by linarith
  have hk1 : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ hs1]; linarith
  have hb : ek + de < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hnode := nodeBd_of_numbers (P := P) hek0 hde0 hb hω₀ hθ hn hfix hs0 hs hw1 hdE r hWb hZb hPb hEb hres
  obtain ⟨hmap, hlip, Es, hEs, hfixs⟩ := nodeBd_fixed hρq hω₀ hθ hs hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb hbk0 hbk1 hbk hPnn
    hnode e' he' hd (Y', ω') hy1 hy2
  have hEE : E' = Es := Phi_unique e' ω' Y' hE' hfixs
  have hE'B : E' ∈ closedBall E (r.eps1 : ℝ) := hEE ▸ hEs
  have hEB : E ∈ closedBall E (r.eps1 : ℝ) := mem_closedBall_self (by exact_mod_cast hε.le)
  have hq1' : (((r.q : ℝ).toNNReal : NNReal) : ℝ) < 1 := by
    rw [Real.coe_toNNReal _ (by exact_mod_cast hq0)]; exact_mod_cast hq1
  have hmult : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤
      (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := fun g p => by
    have h3 : ‖ω' - (ω₀ : ℂ)‖ ≤ s * |ω₀| := by rw [← hθ]; exact hy2.trans hw1
    exact bop_mult_near hω₀ hs h3 g p
  have hfixg : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E := hfix
  exact (grow_real hρ le_rfl hek0 hde0 hb hd hk1 hω₀ hn (bd_iff_norm.2 hy1) hmult hfixg (bd_iff_norm.2 (hdE e' he' hd)) hq1' hmap hlip
    hEB hE'B hE' hd0 hstep).2
theorem wrong_reach_at (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) {r₂ : ℝ} (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow) : ¬ (∀ x : ℝ, |x| ≤ 1 → ∃ ω : ℝ, ω ≠ 0 ∧ (n.fld.wlow : ℝ) ≤ |ω| ∧
      (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧
      ∀ (Y' : S ρ) (ω' : ℂ), ‖Y' - (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1‖ +
          ‖ω' - (ω : ℂ)‖ ≤ r₂ →
        ∃ (E' : S ρ) (ε : ℝ) (q : NNReal), FieldContr (n.c + n.h * x) (Y', ω') E' ε q ∧ ‖Gof ρ ω' Y' E'‖ ≤ n.fld.Gn) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρn : (n.rho : ℝ) = ρ := hn.hρ
  have hρ : 0 < ρ := Fact.out
  have hx' : (1 : ℝ) < n.fld.x' := by exact_mod_cast hn.hx'
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  have hmemx : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hsx : ∀ x : ℝ, sOf (n.a : ℝ) n.b (n.c + n.h * x) = x := fun x => sOf_node hab' x
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  intro x hx
  have he := hmemx x hx
  obtain ⟨i, hi, hlt⟩ := cover_lt hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hη hx
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hlt' : |sOf (n.a : ℝ) n.b (n.c + n.h * x) - sOf (n.a : ℝ) n.b (ekB n i)| ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := by
    rw [hsx x, hsk]; exact hlt.le
  have hdiff : (n.c + n.h * x) - ekB n i = ((n.b : ℝ) - n.a) / 2 * (x - rnode n.N i) := by
    unfold ekB BoxNumbers.c BoxNumbers.h; ring
  have hde : |(n.c + n.h * x) - ekB n i| ≤ deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_le_mul_of_nonneg_left hlt.le hh.le
  have hde' : |(n.c + n.h * x) - ekB n i| < deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_lt_mul_of_pos_left hlt hh
  have hde0 : 0 ≤ deB n i := by
    unfold deB; exact mul_nonneg hh.le (mul_nonneg hgap.le (by linarith))
  have hok' := hok i hi
  dsimp only [NodeOK] at hok'
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, hdE, hdEx, hWb, hZb, hPb, hEb, hres, hd1, hstep, hdx, hstepx, hcov⟩ := hok'
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  have hωsum : ω₀ = ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) := by
    have h1 := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (ekB n i)
    rw [hsk, omegaR_apply, hθ] at h1
    have h2 : ((∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) : ℂ) =
        ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i) : ℝ) • omegaR (cx k) := by
      push_cast
      refine Finset.sum_congr rfl fun k hk => ?_
      rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
      simp
    exact_mod_cast h1.trans h2.symm
  obtain ⟨hω0', hs1, hw1, hK, hε, hq0, hq1, hK0, hW0, hZ0, hP0, hE0, hρε, hqb, hbk0, hbk1, hbk⟩ := har
  rw [← hωsum] at hw1
  obtain ⟨ω, hωc⟩ := center_omega_real n.om cx homegas n.a n.b (n.c + n.h * x)
  rw [hn.hlen] at hωc
  have hωfloor := floor_le n.om cx homegas hab' he
  rw [hn.hlen, omegaR_apply, hωc] at hωfloor
  have hfl : (0 : ℝ) < ((floor n.om : ℚ) : ℝ) := by
    have : (1 : ℝ) ≤ ((floor n.om : ℚ) : ℝ) := by exact_mod_cast hn.hfloor
    linarith
  have hωne : ω ≠ 0 := by
    intro h0
    simp only [Complex.ofReal_re, h0, abs_zero] at hωfloor
    linarith
  have hyb : ∀ (r' σ : ℝ), 0 < r' → ∀ (yw : ℕ → ℝ), (∀ k < n.K, Bd (uW r' σ) (yw k) (yR (cx k))) →
      Bd (uW r' σ) (∑ k ∈ Finset.range n.K, yw k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))))
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
          (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1) := fun r' σ hr' yw hc =>
    center_move_Y hr' hab' he hekmem cx hc hlt'
  have hy1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ + n.R' ≤ (n.y1.getD i 0 : ℚ) := by
    have := (bd_iff_norm.1 (hyb ρ 0 hρ (fun k => (n.yk.getD k 0 : ℚ)) (fun k hk => bd_iff_norm.2 (hynorm k hk))))
    linarith [hy i hi]
  have hw1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ + n.R' ≤ (n.w1.getD i 0 : ℚ) := by
    have := center_move_ω hab' he hekmem (K := n.K) cx hlt'
    have h2 : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
        (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) *
          min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) :=
      this.trans (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (le_min (by norm_num) (by positivity)))
    linarith [hw i hi]
  have hy1b : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ ≤ (n.y1.getD i 0 : ℚ) := by linarith
  have hw1b : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ (n.w1.getD i 0 : ℚ) := by linarith
  have hw1nn : (0 : ℝ) ≤ (n.w1.getD i 0 : ℚ) := (norm_nonneg _).trans hw1b
  have hωpos : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg hωpos) (not_lt.2 (hw1nn.trans hw1))
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hnode := nodeBd_of_numbers (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0
    hbkl hω₀ hθ hn1 hfix hs0 hs1 hw1 hdE (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hWb hZb hPb hEb hres
  have hfx := nodeBd_fixed (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) hρn.symm hω₀ hθ hs1 hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb
    hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hnode
  have hq0' : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q := by exact_mod_cast hq0
  have hq1' : ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) < 1 := by exact_mod_cast hq1
  have hε' : (0 : ℝ) < (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 := by exact_mod_cast hε
  have hsub : Icc (n.a : ℝ) n.b ⊆ Ico 0 1 := fun e' he' =>
    ⟨le_trans (by exact_mod_cast hn.ha) he'.1, lt_of_le_of_lt he'.2 (by exact_mod_cast hn.hb)⟩
  have hfloor : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ) := by exact_mod_cast hn.hwlow
  have hwl0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  have hωw : (n.fld.wlow : ℝ) ≤ |ω| := by
    have : (floor n.om : ℝ) ≤ |ω| := by simpa using hωfloor
    exact hfloor.trans this
  refine ⟨ω, hωne, hωw, hωc, fun Y' ω' hnear => ?_⟩
  have hY'e : ‖Y' - (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1‖ ≤ r₂ := by
    have := norm_nonneg (ω' - (ω : ℂ)); linarith
  have hω'e : ‖ω' - (ω : ℂ)‖ ≤ r₂ := by
    have := norm_nonneg (Y' - (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1); linarith
  have hY'k : ‖Y' - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ + (n.R' - r₂) ≤ (n.y1.getD i 0 : ℚ) := by
    have := norm_sub_le_norm_sub_add_norm_sub Y' (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1
    linarith
  have hω'k : ‖ω' - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ + (n.R' - r₂) ≤ (n.w1.getD i 0 : ℚ) := by
    have := norm_sub_le_norm_sub_add_norm_sub ω' (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2
    have hw1'' := hw1'
    rw [hωc] at hw1''
    linarith
  have hre : ω'.re ≠ 0 := by
    intro h0
    have h1 := Complex.abs_re_le_norm (ω' - (ω : ℂ))
    simp only [Complex.sub_re, Complex.ofReal_re, h0, zero_sub, abs_neg] at h1
    linarith
  have hR'' : 0 < n.R' - r₂ := by linarith
  obtain ⟨E₀, ε, hE₀B, hF⟩ := fieldContrE_node (P := Icc (n.a : ℝ) n.b) hsub (ek := ekB n i) (de := deB n i) (y1 := (n.y1.getD i 0 : ℚ))
    (w1 := (n.w1.getD i 0 : ℚ)) (R' := n.R' - r₂) (q := ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ))
    (ε₁ := ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) (Yk := (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1)
    (ωk := (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2) (E₁ := E) hq0' hq1' hε'
    (fun e' he' hd y hy1 hy2 E₂ hE₂ E₃ hE₃ => by
      obtain ⟨-, hL, -⟩ := hfx e' he' hd y hy1 hy2
      have := hL.dist_le_mul E₂ hE₂ E₃ hE₃
      rw [Real.coe_toNNReal _ hq0', dist_eq_norm, dist_eq_norm] at this
      exact this)
    (fun e' he' hd y hy1 hy2 => hnode.2 e' he' hd y hy1 hy2) he hde' (Y := Y') (ω := ω') hY'k hω'k hR'' hre
  have hfixE : E₀ = Phi ρ (n.c + n.h * x) ω' Y' E₀ := hF.toFieldContr.fix
  have hFN := cell_norms1 (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (ek := ekB n i) (de := deB n i)
    (r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hρn.symm hω₀ hθ (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0 hs0 hs1 hw1 hK hε hq0 hq1 hK0
    hW0 hZ0 hP0 hE0 hρε hqb hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hn1 hfix hdE hWb hZb hPb hEb hres
    hd1 hstep he hde (by linarith) (by linarith) hfixE
  refine ⟨E₀, ε, _, hF.toFieldContr, ?_⟩
  have hG := bd_iff_norm.1 hFN.hG
  exact hG.trans hcov.Gn
theorem wrong_hmemBox (n : BoxNumbers) (hab' : (n.a : ℝ) < n.b) {x : ℝ} (hx : |x| ≤ 1) : ¬ (n.c + n.h * x ∈ Icc (n.a : ℝ) n.b) := by
  have := abs_le.1 hx
  unfold BoxNumbers.c BoxNumbers.h
  constructor <;> nlinarith [this.1, this.2]
theorem wrong_Fmap_eq (e : ℝ) (z : S ρ × ℂ) : ¬ (Fmap ρ e z = linF ρ z - (Kt ρ e z, 0)) := by
  unfold Fmap Fgen linF Kt
  ext <;> simp
theorem wrong_hcurv_of_nodes (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i)
    (hXAcol : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i (some p)‖ ≤ n.ell.XA)
    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ n.ell.XA)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (harith : 1 / (1 - r₂ / n.fld.wlow) * n.ell.XA * n.fld.Gn / ((r₂ - n.r) / 2) ^ 2 ≤ n.C) : ¬ (∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) := by
  have hρ : 0 < ρ := Fact.out
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hwl0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  intro e he
  obtain ⟨s, hs, hse⟩ : ∃ s : ℝ, |s| ≤ 1 ∧ e = n.c + n.h * s := ⟨sOf (n.a : ℝ) n.b e, abs_sOf_le hab' he, (e_of_s hab' e).symm⟩
  subst hse
  obtain ⟨ω, hω0, hωw, hωc, hreach⟩ := reach_at n hn hr0 cx nd homegas hynorm hwnorm hy hw hok hr₂R hr₂w s hs
  intro x hx
  set e := n.c + n.h * s with he_def
  have hemem : e ∈ Icc (n.a : ℝ) n.b := hmemBox n hab' hs
  have ha0 : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
  have he0 : 0 ≤ e := ha0.trans hemem.1
  have heef : e ≤ n.ef := hemem.2.trans (by exact_mod_cast hn.hef)
  set x0 : EOdd ρ := chebPoly n.K cx n.a n.b e with hx0
  set Xs : XP ρ →L[ℂ] XP ρ := XhP n.K' (blockCo n.J n.M) Mat (s : ℂ) with hXs
  have hXe : ∀ w : EOdd ρ, Xs (w : XP ρ) = ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e w : EOdd ρ) : XP ρ) := fun w => XhP_real hab' _ _ _ s w
  set linC : XP ρ →L[ℂ] XP ρ := ((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp ((linF ρ).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)) with hlinC
  let g : XP ρ → XP ρ := fun y => Xs ((thetaX ρ).symm (Kt ρ e (thetaX ρ y), 0))
  -- the field at the points of the ball
  have hnorm_y : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ = ‖(thetaX ρ y).1 - (thetaX ρ (x0 : XP ρ)).1‖ + ‖(thetaX ρ y).2 - (ω : ℂ)‖ := by
    intro y
    rw [norm_XP]
    simp [hωc]
  have hA : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ ≤ r₂ → ∃ (E' : S ρ) (ε : ℝ) (q : NNReal), FieldContr e (thetaX ρ y) E' ε q ∧
      ‖Gof ρ (thetaX ρ y).2 (thetaX ρ y).1 E'‖ ≤ n.fld.Gn := by
    intro y hy
    exact hreach (thetaX ρ y).1 (thetaX ρ y).2 (by rw [← hnorm_y y]; exact hy)
  -- differentiability
  have hderiv : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ ≤ r₂ → ∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fmap ρ e) L (thetaX ρ y) := fun y hy => by
    obtain ⟨E', ε, q, hF, -⟩ := hA y hy
    obtain ⟨L, dE, hL, -⟩ := hasFDerivAt_Fmap hF
    exact ⟨L, hL⟩
  have hgeq : ∀ y : XP ρ, g y = Xs (linC y) - Xs (Fx ρ e y) := by
    intro y
    have h1 : (thetaX ρ).symm (Fmap ρ e (thetaX ρ y)) = (thetaX ρ).symm (linF ρ (thetaX ρ y)) - (thetaX ρ).symm (Kt ρ e (thetaX ρ y), 0) := by
      rw [Fmap_eq, map_sub]
    simp only [g, Fx, hlinC, ContinuousLinearMap.comp_apply, ContinuousLinearEquiv.coe_coe, h1]
    rw [← map_sub]; congr 1; abel
  have hg_hasD : ∀ (y : XP ρ) (L : S ρ × ℂ →L[ℂ] S ρ × ℂ), HasFDerivAt (Fmap ρ e) L (thetaX ρ y) →
      HasFDerivAt g (Xs.comp linC - Xs.comp (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)))) y := by
    intro y L hL
    have h1 : HasFDerivAt (fun y => Xs (linC y)) (Xs.comp linC) y := (Xs.comp linC).hasFDerivAt
    have h2 : HasFDerivAt (fun y => Xs (Fx ρ e y)) (Xs.comp (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)))) y :=
      Xs.hasFDerivAt.comp y (hasFDerivAt_Fx ρ hL)
    have h3 : g = fun y => Xs (linC y) - Xs (Fx ρ e y) := funext hgeq
    rw [h3]; exact h1.sub h2
  -- the bound
  have hs'0 : 0 ≤ r₂ / n.fld.wlow := div_nonneg (by linarith [hr0]) hwl0.le
  have hs'1 : r₂ / n.fld.wlow < 1 := by rw [div_lt_one hwl0]; exact hr₂w
  have hAf' : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + e ≤ n.ell.XA := by
    have : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + e ≤ 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef := by linarith
    exact this.trans hAf
  have hef0 : (0 : ℝ) ≤ n.ef := he0.trans heef
  have hXA0 : 0 ≤ (n.ell.XA : ℝ) := le_trans (add_nonneg (by positivity) hef0) hAf
  have hθx0 : thetaX ρ (x0 : XP ρ) = ((thetaX ρ (x0 : XP ρ)).1, (ω : ℂ)) := Prod.ext rfl hωc
  have hM : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ ≤ r₂ → ‖g y‖ ≤ 1 / (1 - r₂ / n.fld.wlow) * n.ell.XA * n.fld.Gn := by
    intro y hy
    obtain ⟨E', ε, q, hF, hG⟩ := hA y hy
    have hE : Efix ρ e (thetaX ρ y).2 (thetaX ρ y).1 = E' := Efix_at hF
    have hω' : ‖(thetaX ρ y).2 - (ω : ℂ)‖ ≤ r₂ / n.fld.wlow * |ω| := by
      have h1 : ‖(thetaX ρ y).2 - (ω : ℂ)‖ ≤ r₂ := by
        have := hnorm_y y; have := norm_nonneg ((thetaX ρ y).1 - (thetaX ρ (x0 : XP ρ)).1); linarith
      calc ‖(thetaX ρ y).2 - (ω : ℂ)‖ ≤ r₂ := h1
        _ = r₂ / n.fld.wlow * n.fld.wlow := by field_simp
        _ ≤ r₂ / n.fld.wlow * |ω| := mul_le_mul_of_nonneg_left hωw hs'0
    have hb := hXA_odd_c hn.hK' (blockCo_odd n.J n.M) Mat (s : ℂ) he0 hω0 hs'0 hs'1 hω' hwl0 hωw hAf'
      (fun p hp => hXAcol s hs _ ω hθx0 p hp) (Gof ρ (thetaX ρ y).2 (thetaX ρ y).1 E')
    have : g y = XhP n.K' (blockCo n.J n.M) Mat (s : ℂ) ((thetaX ρ).symm (Aop ρ 0 e (thetaX ρ y).2 (Gof ρ (thetaX ρ y).2 (thetaX ρ y).1 E'), 0)) := by
      simp only [g, Kt, hE, hXs]
    rw [this]
    refine hb.trans ?_
    have hk0 : 0 ≤ 1 / (1 - r₂ / n.fld.wlow) := by
      have : 0 < 1 - r₂ / n.fld.wlow := by linarith
      positivity
    exact mul_le_mul_of_nonneg_left hG (mul_nonneg hk0 hXA0)
  have hdiffAt : ∀ y : XP ρ, ‖y - (x0 : XP ρ)‖ ≤ r₂ → DifferentiableAt ℂ g y := fun y hy => by
    obtain ⟨L, hL⟩ := hderiv y hy
    exact (hg_hasD y L hL).differentiableAt
  -- the operator bound
  have hxn : ‖(x : XP ρ) - (x0 : XP ρ)‖ ≤ n.r := by
    have := mem_closedBall_iff_norm.1 hx
    exact this
  have hxr : ‖(x : XP ρ) - (x0 : XP ρ)‖ ≤ r₂ := hxn.trans hr₂.le
  have hx0r : ‖(x0 : XP ρ) - (x0 : XP ρ)‖ ≤ r₂ := by rw [sub_self, norm_zero]; linarith [hr0]
  obtain ⟨Lx, hLx⟩ := hderiv (x : XP ρ) hxr
  obtain ⟨L0, hL0⟩ := hderiv (x0 : XP ρ) hx0r
  have hMC : 1 / (1 - r₂ / n.fld.wlow) * n.ell.XA * n.fld.Gn / ((r₂ - n.r) / 2) ^ 2 * ‖x - x0‖ ≤ (n.C : ℝ) * ‖x - x0‖ :=
    mul_le_mul_of_nonneg_right harith (norm_nonneg _)
  have hC0 : (0 : ℝ) ≤ n.C := ((Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hn.hclose).2.1
  have hC0 : (0 : ℝ) ≤ n.C := ((Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hn.hclose).2.1
  refine ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg hC0 (norm_nonneg _)) fun v => ?_
  have hcau := second_diff_cauchy hr₂ hdiffAt hM hxn (v : XP ρ)
  have e1 := coe_dFodd (fun e => parityPres e) hLx v
  have e2 := coe_dFodd (fun e => parityPres e) hL0 v
  have hfx : fderiv ℂ g (x : XP ρ) (v : XP ρ) = Xs (linC (v : XP ρ)) - Xs ((thetaX ρ).symm (Lx (thetaX ρ (v : XP ρ)))) := by
    rw [(hg_hasD _ Lx hLx).fderiv]; rfl
  have hf0 : fderiv ℂ g (x0 : XP ρ) (v : XP ρ) = Xs (linC (v : XP ρ)) - Xs ((thetaX ρ).symm (L0 (thetaX ρ (v : XP ρ)))) := by
    rw [(hg_hasD _ L0 hL0).fderiv]; rfl
  have hval : ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e x0)) v : EOdd ρ) =
      ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e (dFodd (fun e => parityPres e) e x v - dFodd (fun e => parityPres e) e x0 v) : EOdd ρ)) := rfl
  have hnormE : ‖(XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e x0)) v‖ =
      ‖fderiv ℂ g (x : XP ρ) (v : XP ρ) - fderiv ℂ g (x0 : XP ρ) (v : XP ρ)‖ := by
    rw [hfx, hf0]
    have h1 : ‖(XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x - dFodd (fun e => parityPres e) e x0)) v‖ =
        ‖((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e (dFodd (fun e => parityPres e) e x v - dFodd (fun e => parityPres e) e x0 v) : EOdd ρ) : XP ρ)‖ := rfl
    rw [h1, ← hXe, Submodule.coe_sub, e1, e2, map_sub, ← norm_neg]
    congr 1; abel
  rw [hnormE]
  refine hcau.trans ?_
  have hvn : ‖(v : XP ρ)‖ = ‖v‖ := rfl
  have hxx : ‖(x : XP ρ) - (x0 : XP ρ)‖ = ‖x - x0‖ := rfl
  rw [hvn, hxx]
  nlinarith [hMC, norm_nonneg v, norm_nonneg (x - x0)]
end Reach
end DSS.NKHypCurv

-- NKHypNodes2
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKHypNodes2
open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypDE DSS.NKHypParity DSS.NKHypCurv DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_box_certificate_nodes2 (n : BoxNumbers) (hn : n.CheckP ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (E₁ : S ρ)
    (nd : ℕ → NodeD2)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hreal : ∀ k, reflOdd (cx k) = cx k)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hMrefl : ∀ k, ∀ i ∈ blockCo n.J n.M, ∀ q ∈ blockCo n.J n.M, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0) (hell : EllData2 ρ n cx E₁)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → ℝ)
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i)
    (hnumXA : ∀ i < n.N, xa0 i * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ n.ell.XA)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK2 n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i)
    (hq : qB n.fld.Wn n.fld.z1 n.fld.r1 < 1) (hqx : qB n.fld.Wx n.fld.z1x n.fld.r1x < 1)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ n.J + 1 → 0 < p.2 → p.2.natAbs ≤ n.M₂ → ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) (colY p hp)‖ ≤ n.near.m * ρ ^ p.1)
    (hnodeW : ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) colW‖ ≤ n.omc.m)
    (hnodeR : ∀ j < n.N, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * rnode n.N j)
      (Fodd ρ (n.c + n.h * rnode n.N j) (parityPres (n.c + n.h * rnode n.N j)) (chebPoly n.K cx n.a n.b (n.c + n.h * rnode n.N j)))‖ ≤ n.resc.m)
    (xaW : ℕ → Idx → ℝ) (aw : ℕ → ℝ)
    (hnodeXAW : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xaW i p)
    (hnumAW : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xaW i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ aw p.2.natAbs)
    (L : ℕ) (σ : ℕ → ℝ) (hσ0 : ∀ l < L, 0 ≤ σ l) (ykσ : ℕ → ℕ → ℝ)
    (hykσ : ∀ l < L, ∀ k < n.K, Bd (uW ρ (σ l)) (ykσ l k) (yR (cx k))) (nodeσ : ℕ → ℕ → NodeS2)
    (hy1σ : ∀ i < n.N, ∀ l < L, ∑ k ∈ Finset.range n.K, ykσ l k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nodeσ i l).y1σ)
    (hokσ : ∀ i < n.N, ∀ l < L, NodeSigOK2 n cx (σ l) (nodeσ i l) i) (mv : ℕ → ℝ)
    (hmv : ∀ i < n.N, ∀ m : ℕ, ∃ l < L,
      qB (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 < 1 ∧
      opB ρ (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).c
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).G
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Y1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 *
        Real.exp (-(σ l * m)) ≤ mv m)
    (kk : ℕ) (hkk : kk + n.M ≤ n.M₂ + 1) (haw0 : ∀ m, 0 ≤ aw m)
    (hwide : wideNum ρ n.J n.M n.M₂ kk (n.fld.wlow : ℝ) n.ef n.fld.x' n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1 n.fld.cx n.fld.Wx n.fld.Gx
      n.fld.y1x n.fld.z1x n.fld.r1x mv aw ≤ n.Zwide)
    (hAf : 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + (n.ef : ℝ) ≤ n.ell.XA)
    {r₂ : ℝ} (hr₂ : (n.r : ℝ) < r₂) (hr₂R : r₂ < n.R') (hr₂w : r₂ < n.fld.wlow)
    (harith : 1 / (1 - r₂ / n.fld.wlow) * n.ell.XA * n.fld.Gn / ((r₂ - n.r) / 2) ^ 2 ≤ n.C)
    (hw1nn : ∀ i < n.N, (0 : ℝ) ≤ n.w1.getD i 0) : ¬ (BoxConcl ρ n cx) := by
  have hw' : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ n.w1.getD i 0 := by
    intro i hi
    have hRpos : (0 : ℝ) ≤ n.R' := (lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR : (n.r : ℝ) < n.R')).le
    linarith [hw i hi]
  have hnd : ∀ i < n.N, NodeOK n cx ((nd i).toD n i) i := fun i hi => nodeOK_of_ok2 n hn cx (nd i) hi (hok i hi)
  have hell0 : EllData ρ n cx E₁ := ellData_of_data2 n hn cx E₁ hell
  have hEball := hEball_of_data2 n hn hr0 cx E₁ hynorm hwnorm hell
  have hflds := flds_of_nodesP n hn hr0 cx E₁ (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn hEball hq hqx
  have hXAcol := hXAcol_of_nodesP n hn cx Mat homegas hwnorm hw' hnM (fun i _ => xa0 i) (fun _ => n.ell.XA) hnodeXA (fun i hi _ _ => hnumXA i hi)
  have hcurv := hcurv_of_nodes n hn hr0 cx Mat (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw hnd hXAcol hAf hr₂ hr₂R hr₂w harith
  have hokσ' : ∀ i < n.N, ∀ l < L, NodeSigOK n cx (σ l) ((nodeσ i l).toS n i) i := fun i hi l hl =>
    nodeSigOK_of_ok2 n hn cx (hσ0 l hl) (nodeσ i l) hi (hokσ i hi l hl)
  exact box_certificate2 n hn cx Mat E₁ homegas hreal hynorm hwnorm hMrefl (nodeBd_of_okP n hn cx (fun i => (nd i).toD n i) homegas hnd hw1nn) hy hw
    (hC_hnum_of_dataP n hn hr0 cx E₁ hynorm hwnorm hgaugek hell0).1 (hC_hnum_of_dataP n hn hr0 cx E₁ hynorm hwnorm hgaugek hell0).2 hnM hXAcol
    hflds.1 hflds.2 hnode hnodeW hnodeR (hF_of_nodesP n hn hr0 cx (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn)
    (hW_of_nodesP n hn hr0 cx Mat (fun i => (nd i).toD n i) homegas hynorm hwnorm hy hw ykx hykx hy1x hnd hqn hnM xaW aw hnodeXAW hnumAW L σ hσ0 ykσ hykσ
      (fun i l => (nodeσ i l).toS n i) hy1σ hokσ' mv hmv kk hkk haw0 hq hqx hwide) hcurv hAf
end DSS.NKHypNodes2

