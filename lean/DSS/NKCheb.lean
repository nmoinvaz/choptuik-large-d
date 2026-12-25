import Mathlib.Analysis.Fourier.AddCircle
import Mathlib.Analysis.Complex.CauchyIntegral
import Mathlib.Analysis.Normed.Module.HahnBanach
import DSS.NKNodes

/-!
# The Chebyshev coefficients of a function analytic in an ellipse (proof/A_all.md §7; proof/FORMAL.md row 66; #1329)

`ChebCoeffs` of `NKNodes.lean` (the Chebyshev series of `f` converges to `f` on `[−1, 1]` and `‖a_k‖ ≤ 2 B ϱ^{-k}`) is
proved here for a function `F` of `z` with values in a complex Banach space that is analytic on the annulus
`ϱ⁻¹ < |z| < ϱ`, bounded by `B` there and symmetric under `z ↦ 1/z`, with `f(cos θ) = F(e^{iθ})` (the note's function of `e`
in the ellipse with foci `±1` and sum of half axes `ϱ`, through `e = (z + 1/z)/2`). The coefficient is the Fourier
coefficient `c_k = (2π)⁻¹ ∫ e^{-ikθ} F(e^{iθ}) dθ = (2πi)⁻¹ ∮_{|z|=1} z^{-k-1} F(z) dz`; Cauchy's theorem on the annulus moves the
circle to `|z| = R < ϱ` and gives `‖c_k‖ ≤ B R^{-k}`; Mathlib's theorem on absolutely summable Fourier series (applied to
`ψ ∘ F` for each functional `ψ`, then Hahn–Banach) gives the expansion.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKCheb

open Complex Metric Set MeasureTheory intervalIntegral
open scoped Real

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V]

/-- The open annulus `ϱ⁻¹ < |z| < ϱ`. -/
def Ann (ϱ : ℝ) : Set ℂ := {z | ϱ⁻¹ < ‖z‖ ∧ ‖z‖ < ϱ}

/-- `c_k = (2πi)⁻¹ ∮_{|z|=1} z^{-k-1} F(z) dz`. -/
noncomputable def ccoef (F : ℂ → V) (k : ℤ) : V := (2 * π * I)⁻¹ • ∮ z in C(0, 1), z ^ (-(k + 1)) • F z

theorem ann_open (ϱ : ℝ) : IsOpen (Ann ϱ) :=
  (isOpen_lt continuous_const continuous_norm).inter (isOpen_lt continuous_norm continuous_const)

/-- **Cauchy's estimate on the annulus**: `‖c_k‖ ≤ B R^{-k}` for every `1 ≤ R < ϱ`. -/
theorem ccoef_bound {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    {R : ℝ} (hR1 : 1 ≤ R) (hRϱ : R < ϱ) (k : ℕ) : ‖ccoef F k‖ ≤ B * (R⁻¹) ^ k := by
  have hϱ0 : 0 < ϱ⁻¹ := inv_pos.2 (by linarith)
  have hϱ1 : ϱ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hϱ
  have hmem : ∀ z : ℂ, 1 ≤ ‖z‖ → ‖z‖ ≤ R → z ∈ Ann ϱ := fun z h1 h2 => ⟨by linarith, by linarith⟩
  have hdiff : ∀ z ∈ Ann ϱ, DifferentiableAt ℂ (fun z : ℂ => z ^ (-((k : ℤ) + 1)) • F z) z := fun z hz => by
    have hz0 : z ≠ 0 := by
      intro h
      have h1 := hz.1
      rw [h, norm_zero] at h1
      linarith
    exact ((differentiableAt_zpow.2 (Or.inl hz0))).smul ((hF.differentiableAt ((ann_open ϱ).mem_nhds hz)))
  have hinv : (∮ z in C(0, R), z ^ (-((k : ℤ) + 1)) • F z) = ∮ z in C(0, 1), z ^ (-((k : ℤ) + 1)) • F z :=
    circleIntegral_eq_of_differentiable_on_annulus_off_countable one_pos hR1 Set.countable_empty
      (fun z hz => by
        have hz' : 1 ≤ ‖z‖ ∧ ‖z‖ ≤ R := by
          simp only [mem_sdiff, mem_closedBall, mem_ball, dist_zero_right, not_lt] at hz
          exact ⟨hz.2, hz.1⟩
        exact (hdiff z (hmem z hz'.1 hz'.2)).continuousAt.continuousWithinAt)
      (fun z hz => by
        simp only [mem_sdiff, mem_ball, mem_closedBall, dist_zero_right, not_le, mem_empty_iff_false, not_false_eq_true,
          and_true] at hz
        exact hdiff z (hmem z hz.2.le hz.1.le))
  unfold ccoef
  rw [← hinv, norm_smul]
  have hR0 : 0 < R := by linarith
  have hb := circleIntegral.norm_integral_le_of_norm_le_const (f := fun z : ℂ => z ^ (-((k : ℤ) + 1)) • F z) (c := 0)
    (R := R) (C := R ^ (-((k : ℤ) + 1)) * B) hR0.le
    (fun z hz => by
      have hzR : ‖z‖ = R := by simpa using hz
      show ‖z ^ (-((k : ℤ) + 1)) • F z‖ ≤ R ^ (-((k : ℤ) + 1)) * B
      rw [norm_smul, norm_zpow, hzR]
      exact mul_le_mul_of_nonneg_left (hB z (hmem z (hzR ▸ hR1) hzR.le)) (by positivity))
  have hn : ‖(2 * (π : ℂ) * I)⁻¹‖ = (2 * π)⁻¹ := by
    rw [norm_inv, norm_mul, norm_mul, Complex.norm_I, Complex.norm_real, Real.norm_of_nonneg Real.pi_pos.le]
    simp
  rw [hn]
  have hz : R ^ (-((k : ℤ) + 1)) = (R⁻¹) ^ k * R⁻¹ := by
    rw [show (-((k : ℤ) + 1)) = -((k + 1 : ℕ) : ℤ) by push_cast; ring, zpow_neg, zpow_natCast, pow_succ, mul_inv,
      inv_pow]
  have h2π : 0 < 2 * π := by positivity
  calc (2 * π)⁻¹ * ‖∮ z in C(0, R), z ^ (-((k : ℤ) + 1)) • F z‖ ≤ (2 * π)⁻¹ * (2 * π * R * (R ^ (-((k : ℤ) + 1)) * B)) :=
        mul_le_mul_of_nonneg_left hb (by positivity)
    _ = B * (R⁻¹) ^ k := by
        rw [hz]
        field_simp

/-- **The same for the negative indices**: the circle moves inward, `‖c_{-m}‖ ≤ B R^{-m}`. -/
theorem ccoef_bound_neg {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    {R : ℝ} (hR1 : 1 ≤ R) (hRϱ : R < ϱ) (m : ℕ) : ‖ccoef F (-(m : ℤ))‖ ≤ B * (R⁻¹) ^ m := by
  have hϱ0 : 0 < ϱ⁻¹ := inv_pos.2 (by linarith)
  have hR0 : 0 < R := by linarith
  have hr0 : 0 < R⁻¹ := inv_pos.2 hR0
  have hr1 : R⁻¹ ≤ 1 := inv_le_one_of_one_le₀ hR1
  have hrϱ : ϱ⁻¹ < R⁻¹ := inv_strictAnti₀ hR0 hRϱ
  have hmem : ∀ z : ℂ, R⁻¹ ≤ ‖z‖ → ‖z‖ ≤ 1 → z ∈ Ann ϱ := fun z h1 h2 => ⟨by linarith, by linarith⟩
  have hdiff : ∀ z ∈ Ann ϱ, DifferentiableAt ℂ (fun z : ℂ => z ^ (-(-(m : ℤ) + 1)) • F z) z := fun z hz => by
    have hz0 : z ≠ 0 := by
      intro h
      have h1 := hz.1
      rw [h, norm_zero] at h1
      linarith
    exact ((differentiableAt_zpow.2 (Or.inl hz0))).smul ((hF.differentiableAt ((ann_open ϱ).mem_nhds hz)))
  have hinv : (∮ z in C(0, 1), z ^ (-(-(m : ℤ) + 1)) • F z) = ∮ z in C(0, R⁻¹), z ^ (-(-(m : ℤ) + 1)) • F z :=
    circleIntegral_eq_of_differentiable_on_annulus_off_countable hr0 hr1 Set.countable_empty
      (fun z hz => by
        have hz' : R⁻¹ ≤ ‖z‖ ∧ ‖z‖ ≤ 1 := by
          simp only [mem_sdiff, mem_closedBall, mem_ball, dist_zero_right, not_lt] at hz
          exact ⟨hz.2, hz.1⟩
        exact (hdiff z (hmem z hz'.1 hz'.2)).continuousAt.continuousWithinAt)
      (fun z hz => by
        simp only [mem_sdiff, mem_ball, mem_closedBall, dist_zero_right, not_le, mem_empty_iff_false, not_false_eq_true,
          and_true] at hz
        exact hdiff z (hmem z hz.2.le hz.1.le))
  unfold ccoef
  rw [hinv, norm_smul]
  have hb := circleIntegral.norm_integral_le_of_norm_le_const (f := fun z : ℂ => z ^ (-(-(m : ℤ) + 1)) • F z) (c := 0)
    (R := R⁻¹) (C := (R⁻¹) ^ (-(-(m : ℤ) + 1)) * B) hr0.le
    (fun z hz => by
      have hzR : ‖z‖ = R⁻¹ := by simpa using hz
      show ‖z ^ (-(-(m : ℤ) + 1)) • F z‖ ≤ (R⁻¹) ^ (-(-(m : ℤ) + 1)) * B
      rw [norm_smul, norm_zpow, hzR]
      exact mul_le_mul_of_nonneg_left (hB z (hmem z hzR.ge (hzR ▸ hr1))) (by positivity))
  have hn : ‖(2 * (π : ℂ) * I)⁻¹‖ = (2 * π)⁻¹ := by
    rw [norm_inv, norm_mul, norm_mul, Complex.norm_I, Complex.norm_real, Real.norm_of_nonneg Real.pi_pos.le]
    simp
  rw [hn]
  have hz : (R⁻¹) ^ (-(-(m : ℤ) + 1)) = (R⁻¹) ^ m * R := by
    rw [show (-(-(m : ℤ) + 1)) = (m : ℤ) - 1 by ring]
    rcases Nat.eq_zero_or_pos m with h0 | hpos
    · subst h0; simp [zpow_neg]
    · obtain ⟨m', rfl⟩ := Nat.exists_eq_succ_of_ne_zero hpos.ne'
      rw [show ((m' + 1 : ℕ) : ℤ) - 1 = (m' : ℤ) by push_cast; ring, zpow_natCast, pow_succ]
      field_simp
  have h2π : 0 < 2 * π := by positivity
  calc (2 * π)⁻¹ * ‖∮ z in C(0, R⁻¹), z ^ (-(-(m : ℤ) + 1)) • F z‖ ≤
        (2 * π)⁻¹ * (2 * π * R⁻¹ * ((R⁻¹) ^ (-(-(m : ℤ) + 1)) * B)) := mul_le_mul_of_nonneg_left hb (by positivity)
    _ = B * (R⁻¹) ^ m := by
        rw [hz]
        field_simp

/-- `θ ↦ ψ(F(e^{iθ}))` for a functional `ψ`. -/
noncomputable def gfun (ψ : V →L[ℂ] ℂ) (F : ℂ → V) (θ : ℝ) : ℂ := ψ (F (Complex.exp (θ * I)))

theorem circleMap_zero_one (θ : ℝ) : circleMap 0 1 θ = Complex.exp (θ * I) := by
  rw [circleMap_zero, Complex.ofReal_one, one_mul]

/-- **`c_k` is a Fourier coefficient**: `ψ(c_k) = (2π)⁻¹ ∫_0^{2π} e^{-ikθ} ψ(F(e^{iθ})) dθ`. -/
theorem psi_ccoef (ψ : V →L[ℂ] ℂ) {F : ℂ → V} (hcont : Continuous fun θ : ℝ => F (Complex.exp (θ * I))) (k : ℤ) :
    ψ (ccoef F k) = (2 * π)⁻¹ * ∫ θ in (0 : ℝ)..2 * π, Complex.exp (-(k * θ * I)) * gfun ψ F θ := by
  have hint : IntervalIntegrable (fun θ : ℝ => deriv (circleMap 0 1) θ • ((circleMap 0 1 θ) ^ (-((k : ℤ) + 1)) • F (circleMap 0 1 θ)))
      volume 0 (2 * π) := by
    refine Continuous.intervalIntegrable ?_ _ _
    simp_rw [deriv_circleMap, circleMap_zero_one]
    refine Continuous.smul (by fun_prop) (Continuous.smul ?_ hcont)
    refine Continuous.zpow₀ (by fun_prop) _ fun θ => Or.inl (Complex.exp_ne_zero _)
  unfold ccoef circleIntegral
  rw [map_smul, ← ContinuousLinearMap.intervalIntegral_comp_comm ψ hint, smul_eq_mul, ← intervalIntegral.integral_const_mul]
  rw [← intervalIntegral.integral_const_mul]
  refine intervalIntegral.integral_congr fun θ _ => ?_
  rw [deriv_circleMap, circleMap_zero_one, map_smul, map_smul, smul_eq_mul, smul_eq_mul]
  unfold gfun
  have h1 : (Complex.exp (θ * I)) ^ (-((k : ℤ) + 1)) = Complex.exp (-(k * θ * I)) * Complex.exp (-(θ * I)) := by
    rw [← Complex.exp_int_mul, ← Complex.exp_add]
    congr 1
    push_cast
    ring
  rw [h1]
  have h2 : Complex.exp (θ * I) * Complex.exp (-(θ * I)) = 1 := by rw [← Complex.exp_add]; simp
  have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  generalize Complex.exp (-(k * θ * I)) = e' at *
  generalize Complex.exp (-(θ * I)) = v at *
  generalize ψ (F (Complex.exp (θ * I))) = w
  generalize Complex.exp (θ * I) = u at *
  have key : u * I * (e' * v * w) = I * (e' * w) := by linear_combination (I * e' * w) * h2
  rw [key]
  push_cast
  field_simp

/-- **Mathlib's Fourier series theorem, for `ℝ → ℂ`**: a continuous `g` with `g 0 = g (2π)` whose Fourier coefficients are
summable is the sum of its Fourier series at every `θ ∈ (0, 2π]`. -/
theorem hasSum_fourier_scalar {g : ℝ → ℂ} (hg : Continuous g) (hper : g 0 = g (2 * π))
    (hs : Summable fun n : ℤ => (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * g t) {θ : ℝ}
    (hθ : θ ∈ Ioc 0 (2 * π)) :
    HasSum (fun n : ℤ => ((2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * g t) * Complex.exp (n * θ * I)) (g θ) := by
  have : Fact (0 < 2 * π) := ⟨by positivity⟩
  let gl : C(AddCircle (2 * π), ℂ) :=
    ⟨AddCircle.liftIoc (2 * π) 0 g, AddCircle.liftIoc_continuous (by simpa using hper) hg.continuousOn⟩
  have hco : ∀ n : ℤ, fourierCoeff gl n = (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * g t := by
    intro n
    have h1 := fourierCoeff_eq_intervalIntegral (T := 2 * π) gl n 0
    rw [h1, zero_add, Complex.real_smul]
    congr 1
    · push_cast; ring
    · refine intervalIntegral.integral_congr_ae (Filter.Eventually.of_forall fun x hx => ?_)
      rw [uIoc_of_le (by positivity)] at hx
      show @fourier (2 * π) (-n) (x : AddCircle (2 * π)) • AddCircle.liftIoc (2 * π) 0 g (x : AddCircle (2 * π)) = _
      rw [AddCircle.liftIoc_zero_coe_apply hx, fourier_coe_apply, smul_eq_mul]
      congr 2
      have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
      push_cast
      field_simp
  have hsum : Summable (fourierCoeff gl) := by simpa [funext hco] using hs
  have h := hasSum_fourier_series_of_summable hsum
  have h2 := ContinuousMap.hasSum_apply h (θ : AddCircle (2 * π))
  have h3 : gl (θ : AddCircle (2 * π)) = g θ := AddCircle.liftIoc_zero_coe_apply hθ
  simp only [ContinuousMap.smul_apply, h3] at h2
  convert h2 using 2 with n
  rw [hco, fourier_coe_apply, smul_eq_mul]
  congr 2
  have hπ : (π : ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  push_cast
  field_simp

theorem summable_geom_int {r : ℝ} (hr0 : 0 ≤ r) (hr1 : r < 1) : Summable fun n : ℤ => r ^ n.natAbs := by
  refine Summable.of_nat_of_neg_add_one ?_ ?_
  · simpa using summable_geometric_of_lt_one hr0 hr1
  · have : ∀ n : ℕ, (-((n : ℤ) + 1)).natAbs = n + 1 := fun n => by omega
    exact ((summable_geometric_of_lt_one hr0 hr1).mul_right r).congr fun n => by rw [this n, pow_succ]

theorem unit_mem_ann {ϱ : ℝ} (hϱ : 1 < ϱ) : (1 : ℂ) ∈ Ann ϱ := ⟨by simpa using inv_lt_one_of_one_lt₀ hϱ, by simpa using hϱ⟩

/-- The Chebyshev coefficients: `a_0 = c_0`, `a_k = 2 c_k`. -/
noncomputable def acheb (F : ℂ → V) (n : ℕ) : V := (if n = 0 then (1 : ℂ) else 2) • ccoef F n

theorem exp_two_pi_I_mul (n : ℤ) : Complex.exp (n * (2 * π * I)) = 1 := by
  rw [Complex.exp_int_mul_two_pi_mul_I]

/-- The symmetry `c_{-n} = c_n`, under `F(1/z) = F(z)`. -/
theorem psi_ccoef_neg (ψ : V →L[ℂ] ℂ) {F : ℂ → V} (hcont : Continuous fun θ : ℝ => F (Complex.exp (θ * I)))
    (hsym : ∀ z : ℂ, z ≠ 0 → F z⁻¹ = F z) (n : ℤ) : ψ (ccoef F (-n)) = ψ (ccoef F n) := by
  rw [psi_ccoef ψ hcont, psi_ccoef ψ hcont]
  congr 1
  have hg : ∀ t : ℝ, gfun ψ F (2 * π - t) = gfun ψ F t := fun t => by
    unfold gfun
    have : Complex.exp (((2 * π - t : ℝ) : ℂ) * I) = (Complex.exp (t * I))⁻¹ := by
      rw [← Complex.exp_neg]
      have h1 : (((2 * π - t : ℝ) : ℂ) * I) = (1 : ℤ) * (2 * π * I) + (-(t * I)) := by push_cast; ring
      rw [h1, Complex.exp_add, exp_two_pi_I_mul, one_mul]
    rw [this, hsym _ (Complex.exp_ne_zero _)]
  have h := intervalIntegral.integral_comp_sub_left (a := 0) (b := 2 * π)
    (fun t : ℝ => Complex.exp (-(n * t * I)) * gfun ψ F t) (2 * π)
  rw [sub_self, sub_zero] at h
  rw [← h]
  refine intervalIntegral.integral_congr fun t _ => ?_
  show Complex.exp (-(((-n : ℤ) : ℂ) * t * I)) * gfun ψ F t = Complex.exp (-(n * ((2 * π - t : ℝ) : ℂ) * I)) * gfun ψ F (2 * π - t)
  rw [hg]
  congr 1
  have : -(n * ((2 * π - t : ℝ) : ℂ) * I) = ((-n : ℤ) : ℂ) * (2 * π * I) + (-(((-n : ℤ) : ℂ) * t * I)) := by
    push_cast; ring
  rw [this, Complex.exp_add, exp_two_pi_I_mul, one_mul]

theorem ccoef_bound_int {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    {R : ℝ} (hR1 : 1 ≤ R) (hRϱ : R < ϱ) (n : ℤ) : ‖ccoef F n‖ ≤ B * (R⁻¹) ^ n.natAbs := by
  rcases Int.eq_nat_or_neg n with ⟨m, rfl | rfl⟩
  · simpa using ccoef_bound hϱ hF hB hR1 hRϱ m
  · simpa using ccoef_bound_neg hϱ hF hB hR1 hRϱ m

theorem continuous_F_circle {F : ℂ → V} {ϱ : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) :
    Continuous fun θ : ℝ => F (Complex.exp (θ * I)) := by
  refine hF.continuousOn.comp_continuous (by fun_prop) fun θ => ?_
  have : ‖Complex.exp (θ * I)‖ = 1 := Complex.norm_exp_ofReal_mul_I θ
  exact ⟨by rw [this]; exact inv_lt_one_of_one_lt₀ hϱ, by rw [this]; exact hϱ⟩

/-- **The scalar cosine series**: `ψ(F(e^{iθ})) = Σ_n ψ(a_n) cos(nθ)`, `θ ∈ (0, 2π]`. -/
theorem cheb_scalar (ψ : V →L[ℂ] ℂ) {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ))
    (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B) (hsym : ∀ z : ℂ, z ≠ 0 → F z⁻¹ = F z) {θ : ℝ} (hθ : θ ∈ Ioc 0 (2 * π)) :
    HasSum (fun n : ℕ => ψ (acheb F n) * (Real.cos (n * θ) : ℂ)) (ψ (F (Complex.exp (θ * I)))) := by
  have hcont := continuous_F_circle hϱ hF
  have hg : Continuous (gfun ψ F) := ψ.continuous.comp hcont
  have hper : gfun ψ F 0 = gfun ψ F (2 * π) := by
    unfold gfun
    simp only [Complex.ofReal_zero, zero_mul, Complex.exp_zero]
    have : Complex.exp (((2 * π : ℝ) : ℂ) * I) = 1 := by push_cast; exact Complex.exp_two_pi_mul_I
    rw [this]
  have hC : ∀ n : ℤ, (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * gfun ψ F t = ψ (ccoef F n) :=
    fun n => (psi_ccoef ψ hcont n).symm
  set R : ℝ := (1 + ϱ) / 2 with hR
  have hR1 : 1 ≤ R := by rw [hR]; linarith
  have hRϱ : R < ϱ := by rw [hR]; linarith
  have hR0 : 0 < R := by linarith
  have hr0 : 0 ≤ R⁻¹ := (inv_pos.2 hR0).le
  have hr1 : R⁻¹ < 1 := by
    rw [hR]
    exact inv_lt_one_of_one_lt₀ (by linarith)
  have hs : Summable fun n : ℤ => (2 * π)⁻¹ * ∫ t in (0 : ℝ)..2 * π, Complex.exp (-(n * t * I)) * gfun ψ F t := by
    simp only [hC]
    refine Summable.of_norm_bounded (g := fun n : ℤ => ‖ψ‖ * (B * (R⁻¹) ^ n.natAbs))
      ((summable_geom_int hr0 hr1).mul_left B |>.mul_left ‖ψ‖) fun n => ?_
    exact (ψ.le_opNorm _).trans (mul_le_mul_of_nonneg_left (ccoef_bound_int hϱ hF hB hR1 hRϱ n) (norm_nonneg _))
  have h := hasSum_fourier_scalar hg hper hs hθ
  have h' : HasSum (fun n : ℤ => ψ (ccoef F n) * Complex.exp (n * θ * I)) (gfun ψ F θ) := by simpa only [hC] using h
  have h1 := h'.nat_add_neg
  have h2 := h1.sub (hasSum_ite_eq (0 : ℕ) (ψ (ccoef F 0) * Complex.exp (((0 : ℕ) : ℤ) * θ * I)))
  convert h2 using 1
  · funext n
    rcases Nat.eq_zero_or_pos n with rfl | hn
    · simp [acheb]
    · have hn0 : n ≠ 0 := hn.ne'
      simp only [acheb, hn0, ite_false, map_smul, smul_eq_mul, Int.cast_natCast, Int.cast_neg]
      rw [psi_ccoef_neg ψ hcont hsym (n : ℤ), Complex.ofReal_cos]
      have := Complex.two_cos ((n : ℂ) * θ)
      rw [show ((n : ℂ) * (θ : ℂ)) = (n : ℂ) * θ from rfl] at this
      push_cast
      rw [sub_zero, show (-(n : ℂ) * (θ : ℂ) * I) = -((n : ℂ) * (θ : ℂ)) * I by ring]
      linear_combination (ψ (ccoef F n)) * this
  · simp [gfun]

/-- `f(x) = F(e^{i arccos x})`: the note's function of the point `x = cos θ` of `[−1, 1]`. -/
noncomputable def fcirc (F : ℂ → V) (x : ℝ) : V := F (Complex.exp (Real.arccos x * I))

theorem acheb_bound {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ)) (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B)
    (k : ℕ) (hk : 1 ≤ k) : ‖acheb F k‖ ≤ 2 * B * (ϱ⁻¹) ^ k := by
  have hk0 : k ≠ 0 := by omega
  have h2 : ‖acheb F k‖ = 2 * ‖ccoef F k‖ := by
    simp [acheb, hk0, norm_smul]
  rw [h2]
  have hlim : Filter.Tendsto (fun R : ℝ => 2 * (B * (R⁻¹) ^ k)) (nhdsWithin ϱ (Iio ϱ)) (nhds (2 * (B * (ϱ⁻¹) ^ k))) := by
    refine Filter.Tendsto.mono_left ?_ nhdsWithin_le_nhds
    have : ContinuousAt (fun R : ℝ => 2 * (B * (R⁻¹) ^ k)) ϱ := by
      have hϱ0 : ϱ ≠ 0 := by positivity
      fun_prop (disch := exact hϱ0)
    exact this
  have hge := ge_of_tendsto hlim (b := 2 * ‖ccoef F k‖) (by
    filter_upwards [Ioo_mem_nhdsLT hϱ] with R hR
    have := ccoef_bound hϱ hF hB hR.1.le hR.2 k
    linarith)
  rw [mul_assoc]
  exact hge

theorem summable_acheb {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ))
    (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B) : Summable fun k : ℕ => ‖acheb F k‖ := by
  have hr0 : 0 ≤ ϱ⁻¹ := (inv_pos.2 (by linarith)).le
  have hr1 : ϱ⁻¹ < 1 := inv_lt_one_of_one_lt₀ hϱ
  have hs : Summable fun k : ℕ => 2 * B * (ϱ⁻¹) ^ k := (summable_geometric_of_lt_one hr0 hr1).mul_left _
  rw [← summable_nat_add_iff 1]
  exact Summable.of_nonneg_of_le (fun k => norm_nonneg _) (fun k => acheb_bound hϱ hF hB (k + 1) (by omega))
    ((summable_nat_add_iff 1).2 hs)

/-- **`ChebCoeffs` for a function analytic in an ellipse** (`F` analytic and bounded by `B` on the annulus, symmetric
under `z ↦ 1/z`; `f(x) = F(e^{i arccos x})`): the Chebyshev series of `f` converges to `f` on `[−1, 1]` and
`‖a_k‖ ≤ 2 B ϱ^{-k}`. This is Trefethen's Theorem 8.1 for values in a Banach space. -/
theorem chebCoeffs_of_analytic {F : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hF : DifferentiableOn ℂ F (Ann ϱ))
    (hB : ∀ z ∈ Ann ϱ, ‖F z‖ ≤ B) (hsym : ∀ z : ℂ, z ≠ 0 → F z⁻¹ = F z) :
    DSS.NKNodes.ChebCoeffs (fcirc F) (acheb F) B ϱ := by
  refine ⟨fun x hx => ?_, fun k hk => acheb_bound hϱ hF hB k hk⟩
  have hx' : x ∈ Icc (-1 : ℝ) 1 := abs_le.1 hx
  set θ := Real.arccos x with hθ
  have hcos : Real.cos θ = x := Real.cos_arccos hx'.1 hx'.2
  have hθ0 : 0 ≤ θ := Real.arccos_nonneg x
  have hθπ : θ ≤ π := Real.arccos_le_pi x
  have hsum := summable_acheb hϱ hF hB
  have hv : Summable fun k : ℕ => (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k := by
    refine Summable.of_norm_bounded hsum fun k => ?_
    rw [norm_smul, Real.norm_eq_abs]
    exact mul_le_of_le_one_left (norm_nonneg _) (Polynomial.Chebyshev.abs_eval_T_real_le_one _ hx)
  obtain ⟨v, hv'⟩ : ∃ v, HasSum (fun k : ℕ => (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k) v := ⟨_, hv.hasSum⟩
  suffices hveq : v = fcirc F x by rwa [hveq] at hv'
  by_contra hne
  have hw : v - fcirc F x ≠ 0 := sub_ne_zero.2 hne
  obtain ⟨ψ, hψ1, hψw⟩ := exists_dual_vector'' ℂ (v - fcirc F x)
  have hψ0 : ψ (v - fcirc F x) = 0 := by
    rw [map_sub, sub_eq_zero]
    have h1 : HasSum (fun k : ℕ => ψ ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k)) (ψ v) := ψ.hasSum hv'
    have h2 : HasSum (fun k : ℕ => ψ ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x • acheb F k)) (ψ (fcirc F x)) := by
      obtain ⟨θ', hθ', hexp, hcn⟩ : ∃ θ' : ℝ, θ' ∈ Ioc 0 (2 * π) ∧ Complex.exp (θ' * I) = Complex.exp (θ * I) ∧
          ∀ n : ℕ, Real.cos (n * θ') = Real.cos (n * θ) := by
        rcases hθ0.eq_or_lt with h0 | hpos
        · refine ⟨2 * π, ⟨by positivity, le_rfl⟩, ?_, fun n => ?_⟩
          · rw [← h0]
            push_cast
            simp [Complex.exp_two_pi_mul_I]
          · rw [← h0, mul_zero, Real.cos_zero]
            exact Real.cos_nat_mul_two_pi n
        · exact ⟨θ, ⟨hpos, by linarith [Real.pi_pos]⟩, rfl, fun _ => rfl⟩
      have := cheb_scalar ψ hϱ hF hB hsym hθ'
      rw [hexp] at this
      have hfx : fcirc F x = F (Complex.exp (θ * I)) := rfl
      rw [hfx]
      convert this using 2 with k
      rw [RCLike.real_smul_eq_coe_smul (K := ℂ), map_smul, smul_eq_mul, hcn, ← hcos,
        show (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (Real.cos θ) = Real.cos (k * θ) by
          simp [Polynomial.Chebyshev.T_real_cos θ (k : ℤ)]]
      exact mul_comm _ _
    exact h1.unique h2
  rw [hψ0] at hψw
  exact hw (norm_eq_zero.1 (by simpa using hψw.symm))

/-- **The open ellipse** with foci `±1` and sum of the half axes `ϱ`: the image of the annulus under `z ↦ (z + 1/z)/2`. -/
def Ell (ϱ : ℝ) : Set ℂ := {w | ∃ z ∈ Ann ϱ, w = (z + z⁻¹) / 2}

/-- **The tail's input, for a function analytic in the ellipse** (the note's `f(e)` on the ellipse of parameter `ϱ`, with
`‖f‖ ≤ B` there): the Chebyshev series of `f` on `[−1, 1]` converges and `‖a_k‖ ≤ 2 B ϱ^{-k}`; with `nodes_to_box_series`
this leaves only Ehlich–Zeller. -/
theorem chebCoeffs_of_ellipse {f : ℂ → V} {ϱ B : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) :
    DSS.NKNodes.ChebCoeffs (fun x : ℝ => f (x : ℂ)) (acheb fun z => f ((z + z⁻¹) / 2)) B ϱ := by
  have hz0 : ∀ z ∈ Ann ϱ, z ≠ 0 := fun z hz h => by
    have h1 := hz.1
    rw [h, norm_zero] at h1
    have : 0 < ϱ⁻¹ := inv_pos.2 (by linarith)
    linarith
  have hJ : DifferentiableOn ℂ (fun z : ℂ => (z + z⁻¹) / 2) (Ann ϱ) := fun z hz =>
    (((differentiableAt_id.add (differentiableAt_inv (hz0 z hz))).div_const 2)).differentiableWithinAt
  have hF : DifferentiableOn ℂ (fun z : ℂ => f ((z + z⁻¹) / 2)) (Ann ϱ) :=
    hf.comp hJ fun z hz => ⟨z, hz, rfl⟩
  have hB' : ∀ z ∈ Ann ϱ, ‖f ((z + z⁻¹) / 2)‖ ≤ B := fun z hz => hB _ ⟨z, hz, rfl⟩
  have hsym : ∀ z : ℂ, z ≠ 0 → f ((z⁻¹ + z⁻¹⁻¹) / 2) = f ((z + z⁻¹) / 2) := fun z _ => by
    rw [inv_inv, add_comm]
  have h := chebCoeffs_of_analytic hϱ hF hB' hsym
  have hcirc : ∀ x : ℝ, |x| ≤ 1 → fcirc (fun z : ℂ => f ((z + z⁻¹) / 2)) x = f (x : ℂ) := fun x hx => by
    have hx' := abs_le.1 hx
    unfold fcirc
    have : (Complex.exp (Real.arccos x * I) + (Complex.exp (Real.arccos x * I))⁻¹) / 2 = (x : ℂ) := by
      rw [← Complex.exp_neg, show -((Real.arccos x : ℂ) * I) = -(Real.arccos x : ℂ) * I by ring,
        ← Complex.two_cos, ← Complex.ofReal_cos, Real.cos_arccos hx'.1 hx'.2]
      ring
    show f ((Complex.exp (Real.arccos x * I) + (Complex.exp (Real.arccos x * I))⁻¹) / 2) = f (x : ℂ)
    rw [this]
  refine ⟨fun x hx => ?_, h.2⟩
  have := h.1 x hx
  rwa [hcirc x hx] at this

/-- **From the nodes to the whole box, for a function analytic in the ellipse**: with `‖f‖ ≤ B` on the ellipse of parameter
`ϱ`, `‖f(x_j)‖ ≤ m` at the zeros of `T_N`, and Ehlich–Zeller for degree `d < N` (the only hypothesis left),
`‖f(x)‖ ≤ (m + ε)/cos(πd/(2N)) + ε` on `[−1, 1]`, `ε = 2 B ϱ^{-d}/(ϱ − 1)`. -/
theorem nodes_to_box_ellipse {N d : ℕ} (hEZ : DSS.NKNodes.EhlichZeller N d) (hpos : 0 < DSS.NKNodes.ezFactor N d) {f : ℂ → V}
    {ϱ B m : ℝ} (hϱ : 1 < ϱ) (hf : DifferentiableOn ℂ f (Ell ϱ)) (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B)
    (hnode : ∀ j < N, ‖f (DSS.NKNodes.node N j : ℂ)‖ ≤ m) {x : ℝ} (hx : |x| ≤ 1) :
    ‖f (x : ℂ)‖ ≤ (m + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1)) / DSS.NKNodes.ezFactor N d + 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) :=
  DSS.NKNodes.nodes_to_box_series (f := fun x : ℝ => f (x : ℂ)) hEZ hpos (chebCoeffs_of_ellipse hϱ hf hB) hϱ hnode hx

end DSS.NKCheb
