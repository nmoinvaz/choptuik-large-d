import DSS

/-!
#1135: 8 mutated statements under the proof scripts of the true ones in `DSS/LemmaB6PPower.lean` (Lemma B6′, part (b):
t^{𝓣₀} for a diagonalizable 𝓣₀; FORMAL.md row 15). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135bc.lean      -- exit 1, with 8 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135b6.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Real Set

noncomputable section

namespace DSS.LemmaB6PPower

open DSS.LemmaB6PTransport

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- αᵢ + βᵢ in place of αᵢβᵢ: false at ι = Unit, V = ℂ, P = 1, α = β = 1, where 1 ≠ 2. -/
theorem wrong_sum_smul_mul_sum_smul {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (α β : ι → ℂ) : (∑ i, α i • P i) * (∑ j, β j • P j) = ∑ i, (α i + β i) • P i := by
  rw [Finset.sum_mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp_rw [smul_mul_smul_comm, hP, smul_ite, smul_zero]
  simp

/-- Im μ in place of Re μ: false at μ = 1, t = 2, where 2 ≠ 2⁰. -/
theorem wrong_norm_epow {μ : ℂ} {t : ℝ} (ht : 0 < t) : ‖epow μ t‖ = t ^ μ.im := by
  rw [epow, Complex.norm_exp, Real.rpow_def_of_pos ht]
  simp [Complex.mul_re, mul_comm]

/-- t in place of t⁻¹: false at μ = 1, t = 2, where epow 1 t = t has derivative 1, not 4. -/
theorem wrong_hasDerivAt_epow (μ : ℂ) {t : ℝ} (ht : 0 < t) : HasDerivAt (epow μ) (epow μ t * (μ * ((t : ℝ) : ℂ))) t :=
  (((Real.hasDerivAt_log ht.ne').ofReal_comp).const_mul μ).cexp

/-- t in place of t⁻¹: false at ι = Unit, V = ℂ, P = 1, μ = 1, t = 2, where pw = t has derivative 1, not 4. -/
theorem wrong_hasDerivAt_pw {μ : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    {t : ℝ} (ht : 0 < t) : HasDerivAt (pw μ P) (t • (gen μ P).comp (pw μ P t)) t := by
  have hA : HasDerivAt (fun s => ∑ i, epow (μ i) s • P i)
      (∑ i, (epow (μ i) t * (μ i * ((t⁻¹ : ℝ) : ℂ))) • P i) t :=
    HasDerivAt.fun_sum fun i _ => (hasDerivAt_epow (μ i) ht).smul_const (P i)
  have h := (ContinuousLinearMap.restrictScalarsL ℂ V V ℝ ℝ).hasFDerivAt.comp_hasDerivAt t hA
  convert h using 1
  · rfl
  have key := sum_smul_mul_sum_smul hP μ (fun i => epow (μ i) t)
  have hsum : ∑ i, (epow (μ i) t * (μ i * ((t⁻¹ : ℝ) : ℂ))) • P i =
      ((t⁻¹ : ℝ) : ℂ) • ((∑ i, μ i • P i) * ∑ i, epow (μ i) t • P i) := by
    rw [key, Finset.smul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [smul_smul]
    ring_nf
  rw [hsum]
  ext v
  change (t⁻¹ : ℝ) • (∑ i, μ i • P i) ((∑ i, epow (μ i) t • P i) v) =
    ((t⁻¹ : ℝ) : ℂ) • (∑ i, μ i • P i) ((∑ i, epow (μ i) t • P i) v)
  rw [Complex.coe_smul]

/-- the sum in place of the product: false at ι = Unit, V = ℂ, P = 1, μ = ν = 0, t = 1, where 1 ≠ 2. -/
theorem wrong_pw_comp_pw {μ ν : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0) (t : ℝ) :
    (pw μ P t).comp (pw ν P t) = (∑ i, (epow (μ i) t + epow (ν i) t) • P i).restrictScalars ℝ := by
  rw [← sum_smul_mul_sum_smul hP]
  rfl

/-- t^Λ in place of t^(−Λ): false at ι = Unit, V = ℂ, P = 1, μ = 1, t = 2, where t² ≠ 1. -/
theorem wrong_pw_neg_comp {μ : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (hI : ∑ i, P i = 1) (t : ℝ) : (pw μ P t).comp (pw μ P t) = 1 := by
  rw [pw_comp_pw hP]
  have h : ∀ i, epow ((-μ) i) t * epow (μ i) t = 1 := fun i => by
    rw [epow, epow, ← Complex.exp_add, Pi.neg_apply, neg_mul, neg_add_cancel, Complex.exp_zero]
  simp only [h, one_smul, hI]
  rfl

/-- t^Λ in place of t^(−Λ): false at ι = Unit, V = ℂ, P = 1, μ = 1, t = 2, where t² ≠ 1. -/
theorem wrong_comp_pw_neg {μ : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (hI : ∑ i, P i = 1) (t : ℝ) : (pw μ P t).comp (pw μ P t) = 1 := by
  have := pw_neg_comp (μ := -μ) hP hI t
  rwa [neg_neg] at this

/-- the bound on Re μ reversed: false at ι = Unit, V = ℂ, P = 1, μ = 0, a = 1, t = ½, where ‖pw‖ = 1 > ½. -/
theorem wrong_norm_pw_le {μ : ι → ℂ} {P : ι → V →L[ℂ] V} {a : ℝ} (hμ : ∀ i, (μ i).re ≤ a) {t : ℝ}
    (ht : t ∈ Ioc (0 : ℝ) 1) : ‖pw μ P t‖ ≤ (∑ i, ‖P i‖) * t ^ a := by
  rw [pw, ContinuousLinearMap.norm_restrictScalars, Finset.sum_mul]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  rw [norm_smul, norm_epow ht.1, mul_comm]
  exact mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_exponent_ge ht.1 ht.2 (hμ i)) (norm_nonneg _)

end DSS.LemmaB6PPower

end
