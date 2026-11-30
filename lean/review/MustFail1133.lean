import DSS

/-!
#1133: 9 mutated statements under the proof scripts of the true ones in `DSS/FactoredBand1.lean`.
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1133.lean      -- exit 1, with 9 errors

It shows that those proof scripts do not close a false goal. Each mutation is also proved false at a rational
point there (the `_control` theorems). Made by the scratch script `mkmustfail.py`, which copies each true
theorem and changes only its statement.
-/

namespace DSS.Review1133

open Finset PowerSeries DSS.FactoredBand1

variable {R K : Type*} [Fintype K]

/-- The log-derivative of E_N with N/t in place of N/(t (1 − t)). -/
theorem wrong_EN (a : ℝ) {t : ℝ} (ht0 : t ≠ 0) (ht1 : t ≠ 1) (N : ℕ) :
    HasDerivAt (EN a N) (EN a N t * (N / t)) t := by
  have h1t : 1 - t ≠ 0 := sub_ne_zero.mpr (Ne.symm ht1)
  have h := (hasDerivAt_ratio a ht1).fun_pow N
  convert h using 1
  · rfl
  unfold EN
  cases N with
  | zero => simp
  | succ k =>
    simp only [Nat.add_sub_cancel, pow_succ]
    push_cast
    field_simp

/-- The same for real N. -/
theorem wrong_ENr {a t : ℝ} (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (N : ℝ) :
    HasDerivAt (ENr a N) (ENr a N t * (N / t)) t := by
  have h1t : 0 < 1 - t := by linarith
  have ha1 : (1 + a) ≠ 0 := (by linarith : (0 : ℝ) < 1 + a).ne'
  have hu : 0 < (1 + a) * t / (1 - t) := div_pos (mul_pos (by linarith) ht0) h1t
  have h := (hasDerivAt_ratio a ht1.ne).rpow_const (p := N) (Or.inl hu.ne')
  convert h using 1
  · rfl
  unfold ENr
  rw [Real.rpow_sub_one hu.ne']
  field_simp

/-- The conjugation with ∂_t + N/t in place of ∂_t + N/(t (1 − t)). -/
theorem wrong_conj (a : ℝ) {t : ℝ} (ht0 : t ≠ 0) (ht1 : t ≠ 1) (N : ℕ) (α β γ : R → K → ℝ → ℝ → ℝ)
    (f : K → ℝ → ℝ → ℝ) (θ : ℝ) (hf : ∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) (i : R) :
    opL α β γ (fun k s φ => EN a N s * f k s φ) i t θ = EN a N t * opLs (fun s => N / s) α β γ f i t θ := by
  simp only [opL, opLE, opLs, lamN]
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [(hasDerivAt_EN_mul a ht0 ht1 N (hf k).hasDerivAt).deriv, deriv_const_mul_field]
  ring

/-- The conjugation for real N with ∂_t + N/t. -/
theorem wrong_conjr {a t : ℝ} (ha : -1 < a) (ht0 : 0 < t) (ht1 : t < 1) (N : ℝ) (α β γ : R → K → ℝ → ℝ → ℝ)
    (f : K → ℝ → ℝ → ℝ) (θ : ℝ) (hf : ∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) (i : R) :
    opL α β γ (fun k s φ => ENr a N s * f k s φ) i t θ
      = ENr a N t * opLs (fun s => N / s) α β γ f i t θ := by
  simp only [opL, opLs]
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [(hasDerivAt_ENr_mul ha ht0 ht1 N (hf k).hasDerivAt).deriv, deriv_const_mul_field]
  ring

/-- The ε¹ part of a nonlinear row with ∂_t + N/t in L_E. -/
theorem wrong_eps [DecidableEq K] (a : ℝ) {t : ℝ} (ht0 : t ≠ 0) (ht1 : t ≠ 1) (N : ℕ) (θ : ℝ)
    (Φ : R → (K → ℝ) × (K → ℝ) × (K → ℝ) → ℝ) (Φ' : R → ((K → ℝ) × (K → ℝ) × (K → ℝ)) →L[ℝ] ℝ)
    (Y0 f : K → ℝ → ℝ → ℝ) (i : R) (hΦ : HasFDerivAt (Φ i) (Φ' i) (jet Y0 t θ))
    (hYt : ∀ k, DifferentiableAt ℝ (fun s => Y0 k s θ) t) (hYθ : ∀ k, DifferentiableAt ℝ (fun φ => Y0 k t φ) θ)
    (hft : ∀ k, DifferentiableAt ℝ (fun s => f k s θ) t) (hfθ : ∀ k, DifferentiableAt ℝ (fun φ => f k t φ) θ) :
    HasDerivAt (fun ε => Φ i (jet (fun k s φ => Y0 k s φ + ε * (EN a N s * f k s φ)) t θ))
      (EN a N t * opLs (fun s => N / s) (fun i k _ _ => Φ' i (0, Pi.single k 1, 0)) (fun i k _ _ => Φ' i (0, 0, Pi.single k 1))
        (fun i k _ _ => Φ' i (Pi.single k 1, 0, 0)) f i t θ) 0 := by
  have hgt : ∀ k, DifferentiableAt ℝ (fun s => EN a N s * f k s θ) t := fun k =>
    (hasDerivAt_EN_mul a ht0 ht1 N (hft k).hasDerivAt).differentiableAt
  have hgθ : ∀ k, DifferentiableAt ℝ (fun φ => EN a N t * f k t φ) θ := fun k => (hfθ k).const_mul _
  have hpath : HasDerivAt (fun ε : ℝ => jet Y0 t θ + ε • jet (fun k s φ => EN a N s * f k s φ) t θ)
      (jet (fun k s φ => EN a N s * f k s φ) t θ) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (jet (fun k s φ => EN a N s * f k s φ) t θ)).const_add
      (jet Y0 t θ)
  have h := hΦ.comp_hasDerivAt_of_eq (x := 0) hpath (by simp)
  convert h using 1
  · funext ε
    exact congrArg (Φ i) (jet_add_smul Y0 (fun k s φ => EN a N s * f k s φ) t θ ε hYt hYθ hgt hgθ)
  rw [← conj_EN a ht0 ht1 N _ _ _ f θ hft i]
  have hv : jet (fun k s φ => EN a N s * f k s φ) t θ = ∑ k, ((EN a N t * f k t θ) •
      ((Pi.single k 1, 0, 0) : (K → ℝ) × (K → ℝ) × (K → ℝ))
      + deriv (fun s => EN a N s * f k s θ) t • ((0, Pi.single k 1, 0) : (K → ℝ) × (K → ℝ) × (K → ℝ))
      + deriv (fun φ => EN a N t * f k t φ) θ • ((0, 0, Pi.single k 1) : (K → ℝ) × (K → ℝ) × (K → ℝ))) := by
    ext j <;> simp [jet, Pi.single_apply, Prod.fst_sum, Prod.snd_sum, Finset.sum_apply]
  rw [hv, map_sum]
  simp only [opL, map_add, map_smul, smul_eq_mul]
  exact sum_congr rfl fun k _ => by ring

/-- The split's map with (1 + a)^(N − 1) in place of (1 + a)^N. -/
theorem wrong_map_pow (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ) :
    coeff (N + j) (ENps a N * PowerSeries.mk b) =
      (1 + a) ^ (N - 1) * ∑ i ∈ range (j + 1), b i * ((N + j - i - 1).choose (j - i) : ℝ) := by
  rw [coeff_ENps_mul]
  simp only [Nat.le_add_right, ↓reduceIte, Nat.add_sub_cancel_left]
  rfl

/-- The split's map with the binomial index shifted, C(N + j − i, j − i). -/
theorem wrong_map_binom (a : ℝ) (N : ℕ) (b : ℕ → ℝ) (j : ℕ) :
    coeff (N + j) (ENps a N * PowerSeries.mk b) =
      (1 + a) ^ N * ∑ i ∈ range (j + 1), b i * ((N + j - i).choose (j - i) : ℝ) := by
  rw [coeff_ENps_mul]
  simp only [Nat.le_add_right, ↓reduceIte, Nat.add_sub_cancel_left]
  rfl

/-- The split's inverse with the sign (−1)^l dropped. -/
theorem wrong_inv_sign {a : ℝ} (ha : 1 + a ≠ 0) (N : ℕ) (b : ℕ → ℝ) (j : ℕ) :
    b j = ((1 + a) ^ N)⁻¹ * ∑ l ∈ range (j + 1),
      (N.choose l : ℝ) * coeff (N + j - l) (ENps a N * PowerSeries.mk b) := by
  conv_lhs => rw [← splitB_splitY ha N b]
  unfold splitB
  congr 1
  refine sum_congr rfl fun l hl => ?_
  rw [show N + j - l = N + (j - l) by have := mem_range.mp hl; omega, split_map]
  rfl

/-- The corollary with (1 + a)^(N − 1) in place of (1 + a)^N. -/
theorem wrong_b0 {a : ℝ} (ha : 1 + a ≠ 0) (N : ℕ) (b : ℕ → ℝ) :
    b 0 = coeff N (ENps a N * PowerSeries.mk b) / (1 + a) ^ (N - 1) := by
  rw [split_inv ha N b 0]
  simp [div_eq_inv_mul]

end DSS.Review1133
