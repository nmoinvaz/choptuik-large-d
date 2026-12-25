import DSS.KoebeFourier
import Mathlib.Analysis.SpecialFunctions.PolarCoord
import Mathlib.MeasureTheory.Integral.Prod

/-!
# The annulus integral of `Re Qc` in polar coordinates (#1329, leankoebe)

`annulus_integral_Q`: for `1 < r < R`,
`∫_{r ≤ |z| ≤ R} Re Qc s κ z dA = π (R² − r²) + π |s|² (r⁻² − R⁻²)`.
(`Complex.integral_comp_polarCoord_symm`, Fubini on the box `[r, R] × (−π, π)`, `Qc_integral` for the angle and the
fundamental theorem of calculus for the radius.)
-/

namespace DSS.Koebe

open Complex Set Metric MeasureTheory
open scoped Real

theorem polar_symm_eq (ρ θ : ℝ) :
    Complex.polarCoord.symm (ρ, θ) = (ρ : ℂ) * Complex.exp (θ * I) := by
  rw [Complex.polarCoord_symm_apply, Complex.exp_mul_I]
  simp [Complex.ofReal_cos, Complex.ofReal_sin]

theorem Qc_continuousOn {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) :
    ContinuousOn (Qc s κ) {z : ℂ | 1 < ‖z‖} := by
  have hinv : ContinuousOn (fun z : ℂ => z⁻¹) {z : ℂ | 1 < ‖z‖} := by
    refine continuousOn_inv₀.mono ?_
    intro z hz
    have : z ≠ 0 := by rintro rfl; simp at hz; linarith
    exact this
  have hmaps : MapsTo (fun z : ℂ => z⁻¹) {z : ℂ | 1 < ‖z‖} (ball 0 1) := by
    intro z hz
    have hz : 1 < ‖z‖ := hz
    simp only [mem_ball, dist_zero_right, norm_inv]
    exact inv_lt_one_of_one_lt₀ hz
  have hk : ContinuousOn (fun z : ℂ => κ z⁻¹) {z : ℂ | 1 < ‖z‖} :=
    hκ.continuousOn.comp hinv hmaps
  unfold Qc Acf Bcf
  have hA : ContinuousOn (fun z : ℂ => 1 - s * (z⁻¹) ^ 2) {z : ℂ | 1 < ‖z‖} :=
    continuousOn_const.sub (continuousOn_const.mul (hinv.pow 2))
  have hB : ContinuousOn (fun z : ℂ => (z⁻¹) ^ 3 * κ z⁻¹) {z : ℂ | 1 < ‖z‖} :=
    (hinv.pow 3).mul hk
  exact (Complex.continuous_conj.comp_continuousOn hA).mul (hA.sub (continuousOn_const.mul hB))

theorem polar_reduce {f : ℂ → ℝ} {r R : ℝ} (hr : 0 < r) :
    ∫ z in {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R}, f z =
      ∫ p in Icc r R ×ˢ Ioo (-π) π, p.1 • f (Complex.polarCoord.symm p) := by
  have hĀm : MeasurableSet {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R} :=
    (measurableSet_le measurable_const measurable_norm).inter
      (measurableSet_le measurable_norm measurable_const)
  rw [← integral_indicator hĀm, ← Complex.integral_comp_polarCoord_symm]
  have hbox : MeasurableSet (Icc r R ×ˢ (univ : Set ℝ)) := measurableSet_Icc.prod MeasurableSet.univ
  have h1 : ∫ p in polarCoord.target,
      p.1 • ({z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R}.indicator f) (Complex.polarCoord.symm p) =
      ∫ p in polarCoord.target,
        (Icc r R ×ˢ (univ : Set ℝ)).indicator (fun p => p.1 • f (Complex.polarCoord.symm p)) p := by
    refine setIntegral_congr_fun polarCoord.open_target.measurableSet (fun p hp => ?_)
    have hp1 : 0 < p.1 := hp.1
    have hn : ‖Complex.polarCoord.symm p‖ = p.1 := by rw [norm_polarCoord_symm, abs_of_pos hp1]
    by_cases h : p.1 ∈ Icc r R
    · rw [indicator_of_mem (show p ∈ Icc r R ×ˢ (univ : Set ℝ) from ⟨h, mem_univ _⟩),
        indicator_of_mem (show Complex.polarCoord.symm p ∈ {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R} from
          by rw [mem_ofPred_eq, hn]; exact h)]
    · rw [indicator_of_notMem (show p ∉ Icc r R ×ˢ (univ : Set ℝ) from fun hh => h hh.1),
        indicator_of_notMem (show Complex.polarCoord.symm p ∉ {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R} from
          by rw [mem_ofPred_eq, hn]; exact h), smul_zero]
  have hset : polarCoord.target ∩ (Icc r R ×ˢ (univ : Set ℝ)) = Icc r R ×ˢ Ioo (-π) π := by
    have ht : polarCoord.target = Ioi (0 : ℝ) ×ˢ Ioo (-π) π := rfl
    ext p
    simp only [ht, mem_inter_iff, mem_prod, mem_Ioi, mem_Icc, mem_univ, and_true, mem_Ioo]
    constructor
    · rintro ⟨⟨_, hp2⟩, hp1⟩; exact ⟨hp1, hp2⟩
    · rintro ⟨hp1, hp2⟩; exact ⟨⟨by linarith [hp1.1], hp2⟩, hp1⟩
  rw [h1, setIntegral_indicator hbox, hset]

theorem polar_inner {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) {ρ : ℝ} (hρ : 1 < ρ) :
    ∫ θ : ℝ in Ioo (-π) π, ρ • (Qc s κ (Complex.polarCoord.symm (ρ, θ))).re =
      ρ * (2 * π * (1 + ‖s‖ ^ 2 * (ρ⁻¹) ^ 4)) := by
  have hρ0 : 0 < ρ := by linarith
  have hr0 : 0 < ρ⁻¹ := inv_pos.2 hρ0
  have hr1 : ρ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hρ
  have hcont : Continuous (fun θ : ℝ => Qc s κ (ρ * Complex.exp (θ * I))) := by
    have hS : Continuous (fun θ : ℝ => (ρ : ℂ) * Complex.exp (θ * I)) := by fun_prop
    refine (Qc_continuousOn hκ s).comp_continuous hS (fun θ => ?_)
    show 1 < ‖(ρ : ℂ) * Complex.exp (θ * I)‖
    rw [norm_mul, Complex.norm_exp_ofReal_mul_I, Complex.norm_real, Real.norm_eq_abs,
      abs_of_pos hρ0, mul_one]
    exact hρ
  have h1 : ∫ θ : ℝ in (-π)..π, Qc s κ ((((ρ⁻¹ : ℝ))⁻¹ : ℝ) * Complex.exp (θ * I)) =
      2 * π * (1 + (starRingEnd ℂ) s * s * ((ρ⁻¹ : ℝ) : ℂ) ^ 4) :=
    Qc_integral hκ s hr0 hr1
  rw [inv_inv] at h1
  have h2 : ∫ θ : ℝ in (-π)..π, (Qc s κ (ρ * Complex.exp (θ * I))).re =
      (∫ θ : ℝ in (-π)..π, Qc s κ (ρ * Complex.exp (θ * I))).re := by
    simpa using intervalIntegral.intervalIntegral_re (𝕜 := ℂ) (μ := volume)
      (hcont.intervalIntegrable (-π) π)
  have h3 : (2 * π * (1 + (starRingEnd ℂ) s * s * ((ρ⁻¹ : ℝ) : ℂ) ^ 4) : ℂ).re =
      2 * π * (1 + ‖s‖ ^ 2 * (ρ⁻¹) ^ 4) := by
    rw [Complex.conj_mul']
    norm_cast
  have h4 : ∫ θ : ℝ in Ioo (-π) π, (Qc s κ (ρ * Complex.exp (θ * I))).re =
      2 * π * (1 + ‖s‖ ^ 2 * (ρ⁻¹) ^ 4) := by
    rw [← integral_Ioc_eq_integral_Ioo, ← intervalIntegral.integral_of_le (by linarith [Real.pi_pos]),
      h2, h1, h3]
  simp only [smul_eq_mul, polar_symm_eq]
  rw [integral_const_mul, h4]

theorem radial_integral (c : ℝ) {r R : ℝ} (hr : 0 < r) (hrR : r < R) :
    ∫ ρ : ℝ in Icc r R, ρ * (2 * π * (1 + c * (ρ⁻¹) ^ 4)) =
      π * (R ^ 2 - r ^ 2) + π * c * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) := by
  rw [integral_Icc_eq_integral_Ioc, ← intervalIntegral.integral_of_le hrR.le]
  have hd : ∀ x ∈ uIcc r R, HasDerivAt (fun ρ : ℝ => π * ρ ^ 2 - π * c * (ρ ^ 2)⁻¹)
      (x * (2 * π * (1 + c * (x⁻¹) ^ 4))) x := by
    intro x hx
    have hx0 : x ≠ 0 := by
      rw [uIcc_of_le hrR.le] at hx; exact (lt_of_lt_of_le hr hx.1).ne'
    have h1 : HasDerivAt (fun ρ : ℝ => ρ ^ 2) (2 * x) x := by
      simpa using hasDerivAt_pow 2 x
    have h2 := (h1.inv (pow_ne_zero 2 hx0))
    have h3 := ((h1.const_mul π).sub (h2.const_mul (π * c)))
    convert h3 using 1
    field_simp
    ring
  have hint : IntervalIntegrable (fun x : ℝ => x * (2 * π * (1 + c * (x⁻¹) ^ 4))) volume r R := by
    refine ContinuousOn.intervalIntegrable ?_
    intro x hx
    rw [uIcc_of_le hrR.le] at hx
    have hx0 : x ≠ 0 := (lt_of_lt_of_le hr hx.1).ne'
    exact (continuousAt_id.mul (continuousAt_const.mul (continuousAt_const.add
      (continuousAt_const.mul ((continuousAt_id.inv₀ hx0).pow 4))))).continuousWithinAt
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd hint]
  ring

theorem annulus_integral_Q {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) (s : ℂ) {r R : ℝ}
    (hr : 1 < r) (hrR : r < R) :
    ∫ z in {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R}, (Qc s κ z).re =
      π * (R ^ 2 - r ^ 2) + π * ‖s‖ ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) := by
  have hr0 : 0 < r := by linarith
  rw [polar_reduce hr0]
  set H : ℝ × ℝ → ℝ := fun p => p.1 • (Qc s κ (Complex.polarCoord.symm p)).re with hH
  have hS : ∀ p : ℝ × ℝ, Complex.polarCoord.symm p = (p.1 : ℂ) * Complex.exp (p.2 * I) :=
    fun p => polar_symm_eq p.1 p.2
  have hc : ContinuousOn H (Icc r R ×ˢ Icc (-π) π) := by
    have hSc : Continuous (fun p : ℝ × ℝ => (p.1 : ℂ) * Complex.exp (p.2 * I)) := by fun_prop
    have hmaps : MapsTo (fun p : ℝ × ℝ => (p.1 : ℂ) * Complex.exp (p.2 * I))
        (Icc r R ×ˢ Icc (-π) π) {z : ℂ | 1 < ‖z‖} := by
      intro p hp
      show 1 < ‖(p.1 : ℂ) * Complex.exp (p.2 * I)‖
      rw [norm_mul, Complex.norm_exp_ofReal_mul_I, Complex.norm_real, Real.norm_eq_abs,
        abs_of_pos (by linarith [hp.1.1]), mul_one]
      linarith [hp.1.1]
    have h1 := ((Qc_continuousOn hκ s).comp hSc.continuousOn hmaps)
    have h2 : ContinuousOn (fun p : ℝ × ℝ => (Qc s κ ((p.1 : ℂ) * Complex.exp (p.2 * I))).re)
        (Icc r R ×ˢ Icc (-π) π) := Complex.continuous_re.comp_continuousOn h1
    have h3 := continuousOn_fst.smul h2
    refine h3.congr (fun p _ => ?_)
    simp only [hH, hS]
    rfl
  have hHint : IntegrableOn H (Icc r R ×ˢ Ioo (-π) π) (volume.prod volume) :=
    ((hc.integrableOn_compact (isCompact_Icc.prod isCompact_Icc)).mono_set
      (prod_mono subset_rfl Ioo_subset_Icc_self))
  rw [Measure.volume_eq_prod]
  rw [setIntegral_prod H hHint]
  have hin : ∀ ρ ∈ Icc r R, ∫ θ : ℝ in Ioo (-π) π, H (ρ, θ) =
      ρ * (2 * π * (1 + ‖s‖ ^ 2 * (ρ⁻¹) ^ 4)) := fun ρ hρ =>
    polar_inner hκ s (lt_of_lt_of_le hr hρ.1)
  rw [setIntegral_congr_fun measurableSet_Icc hin]
  exact radial_integral (‖s‖ ^ 2) hr0 hrR

end DSS.Koebe
