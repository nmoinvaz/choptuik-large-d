import DSS.LemmaB6PTransport

/-!
# Lemma B6′, part (b): t^{𝓣₀} for a diagonalizable 𝓣₀ (#1135, FORMAL.md row 15)

For 𝓣₀ = Σ λᵢPᵢ on a complex space, with PᵢPⱼ = δᵢⱼPᵢ and ΣPᵢ = I, the family t^{𝓣₀} = Σ e^{λᵢ log t}Pᵢ satisfies
`PowerFamily` with κ = Σ‖Pᵢ‖ whenever a ≤ Re λᵢ ≤ a + ρ (`powerFamily`): t(t^{𝓣₀})′ = 𝓣₀t^{𝓣₀}, t^{−𝓣₀}t^{𝓣₀} = I and
‖t^{𝓣₀}‖ ≤ κt^a, ‖t^{−𝓣₀}‖ ≤ κt^(−(a+ρ)) on (0, 1]. The operators are ℂ-linear; `PowerFamily` sees them as ℝ-linear.
-/

open Real Set

noncomputable section

namespace DSS.LemmaB6PPower

open DSS.LemmaB6PTransport

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]
variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- Σ αᵢPᵢ · Σ βⱼPⱼ = Σ αᵢβᵢPᵢ for orthogonal idempotents. -/
theorem sum_smul_mul_sum_smul {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (α β : ι → ℂ) : (∑ i, α i • P i) * (∑ j, β j • P j) = ∑ i, (α i * β i) • P i := by
  rw [Finset.sum_mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp_rw [smul_mul_smul_comm, hP, smul_ite, smul_zero]
  simp

/-- e^{λ log t}: the eigenvalue λ's power t^λ. -/
def epow (μ : ℂ) (t : ℝ) : ℂ := Complex.exp (μ * (Real.log t : ℂ))

theorem norm_epow {μ : ℂ} {t : ℝ} (ht : 0 < t) : ‖epow μ t‖ = t ^ μ.re := by
  rw [epow, Complex.norm_exp, Real.rpow_def_of_pos ht]
  simp [Complex.mul_re, mul_comm]

theorem hasDerivAt_epow (μ : ℂ) {t : ℝ} (ht : 0 < t) : HasDerivAt (epow μ) (epow μ t * (μ * ((t⁻¹ : ℝ) : ℂ))) t :=
  (((Real.hasDerivAt_log ht.ne').ofReal_comp).const_mul μ).cexp

/-- t^Λ = Σ e^{λᵢ log t}Pᵢ, as an ℝ-linear map. -/
def pw (μ : ι → ℂ) (P : ι → V →L[ℂ] V) (t : ℝ) : V →L[ℝ] V := (∑ i, epow (μ i) t • P i).restrictScalars ℝ

/-- Λ = Σ λᵢPᵢ, as an ℝ-linear map. -/
def gen (μ : ι → ℂ) (P : ι → V →L[ℂ] V) : V →L[ℝ] V := (∑ i, μ i • P i).restrictScalars ℝ

theorem hasDerivAt_pw {μ : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    {t : ℝ} (ht : 0 < t) : HasDerivAt (pw μ P) (t⁻¹ • (gen μ P).comp (pw μ P t)) t := by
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

theorem pw_comp_pw {μ ν : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0) (t : ℝ) :
    (pw μ P t).comp (pw ν P t) = (∑ i, (epow (μ i) t * epow (ν i) t) • P i).restrictScalars ℝ := by
  rw [← sum_smul_mul_sum_smul hP]
  rfl

theorem pw_neg_comp {μ : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (hI : ∑ i, P i = 1) (t : ℝ) : (pw (-μ) P t).comp (pw μ P t) = 1 := by
  rw [pw_comp_pw hP]
  have h : ∀ i, epow ((-μ) i) t * epow (μ i) t = 1 := fun i => by
    rw [epow, epow, ← Complex.exp_add, Pi.neg_apply, neg_mul, neg_add_cancel, Complex.exp_zero]
  simp only [h, one_smul, hI]
  rfl

theorem comp_pw_neg {μ : ι → ℂ} {P : ι → V →L[ℂ] V} (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (hI : ∑ i, P i = 1) (t : ℝ) : (pw μ P t).comp (pw (-μ) P t) = 1 := by
  have := pw_neg_comp (μ := -μ) hP hI t
  rwa [neg_neg] at this

omit [DecidableEq ι] in
theorem norm_pw_le {μ : ι → ℂ} {P : ι → V →L[ℂ] V} {a : ℝ} (hμ : ∀ i, a ≤ (μ i).re) {t : ℝ}
    (ht : t ∈ Ioc (0 : ℝ) 1) : ‖pw μ P t‖ ≤ (∑ i, ‖P i‖) * t ^ a := by
  rw [pw, ContinuousLinearMap.norm_restrictScalars, Finset.sum_mul]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
  rw [norm_smul, norm_epow ht.1, mul_comm]
  exact mul_le_mul_of_nonneg_left (Real.rpow_le_rpow_of_exponent_ge ht.1 ht.2 (hμ i)) (norm_nonneg _)

/-- Part (b): Σ e^{λᵢ log t}Pᵢ is a `PowerFamily` for Σ λᵢPᵢ with κ = Σ‖Pᵢ‖. -/
def powerFamily (μ : ι → ℂ) (P : ι → V →L[ℂ] V) (hP : ∀ i j, P i * P j = if i = j then P i else 0)
    (hI : ∑ i, P i = 1) {a ρ : ℝ} (hμ : ∀ i, a ≤ (μ i).re ∧ (μ i).re ≤ a + ρ) :
    PowerFamily (gen μ P) a ρ (∑ i, ‖P i‖) where
  pw := pw μ P
  pwi := pw (-μ) P
  deriv _ ht := hasDerivAt_pw hP ht
  cont_inv _ ht := (hasDerivAt_pw hP ht).continuousAt.continuousWithinAt
  inv_left t _ := pw_neg_comp hP hI t
  inv_right t _ := comp_pw_neg hP hI t
  norm_pw _ ht := norm_pw_le (fun i => (hμ i).1) ht
  norm_pwi _ ht := norm_pw_le (fun i => by simp only [Pi.neg_apply, Complex.neg_re]; linarith [(hμ i).2]) ht

end DSS.LemmaB6PPower
