import DSS

/-!
#1135: 10 mutated statements under the proof scripts of the true ones in `DSS/LemmaB6PVolterra.lean` (Lemma B6′, part
(a): the weight bw and the linear Volterra equation; FORMAL.md row 15). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135ba.lean      -- exit 1, with 10 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135b6.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Real Set MeasureTheory

noncomputable section

namespace DSS.LemmaB6PVolterra

/-- 1 < in place of 0 <: false at c₀ = 0, where bw = e⁰ = 1. -/
theorem wrong_bw_pos (c₀ ρ t : ℝ) : 1 < bw c₀ ρ t := Real.exp_pos _

/-- 2 in place of 1: false at every c₀ and ρ < 1, where 0^(1−ρ) = 0 and bw = e⁰ = 1. -/
theorem wrong_bw_zero {c₀ ρ : ℝ} (hρ : ρ < 1) : bw c₀ ρ 0 = 2 := by
  rw [bw, Real.zero_rpow (by linarith), mul_zero, zero_div, mul_zero, Real.exp_zero]

/-- c₀ = −1 allowed: false at c₀ = −1, ρ = 0, t = 1, where bw = e⁻² < 1. -/
theorem wrong_one_le_bw {c₀ ρ t : ℝ} (hc₀ : -1 ≤ c₀) (hρ : ρ < 1) (ht : 0 ≤ t) : 1 ≤ bw c₀ ρ t := by
  have h1 : 0 ≤ t ^ (1 - ρ) := Real.rpow_nonneg ht _
  have h2 : 0 < 1 - ρ := by linarith
  exact Real.one_le_exp (by positivity)

/-- ρ < 2 in place of ρ < 1: false at c₀ = 1, ρ = 3/2, where bw(t) = exp(−4t^(−1/2)) → 0 as t → 0⁺ while bw(0) = e⁰ = 1,
since 0^(−1/2) = 0 in Lean. -/
theorem wrong_continuous_bw {c₀ ρ : ℝ} (hρ : ρ < 2) : Continuous (bw c₀ ρ) :=
  Real.continuous_exp.comp (continuous_const.mul
    ((continuous_const.mul (Real.continuous_rpow_const (by linarith))).div_const _))

/-- c₀ = −1 allowed: false at c₀ = −1, ρ = 0, where bw(t) = e^(−2t) decreases. -/
theorem wrong_monotoneOn_bw {c₀ ρ : ℝ} (hc₀ : -1 ≤ c₀) (hρ : ρ < 1) : MonotoneOn (bw c₀ ρ) (Ici 0) := by
  intro x hx y _ hxy
  have h2 : 0 < 1 - ρ := by linarith
  have h := Real.rpow_le_rpow hx hxy h2.le
  refine Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ h2.le) (by norm_num))
  exact mul_le_mul_of_nonneg_left h hc₀

/-- without the factor 2: false at c₀ = 1, ρ = 0, t = 1, where (e^(2t))′ = 2e² ≠ e². -/
theorem wrong_hasDerivAt_bw {c₀ ρ t : ℝ} (hρ : ρ < 1) (ht : 0 < t) :
    HasDerivAt (bw c₀ ρ) (c₀ * t ^ (-ρ) * bw c₀ ρ t) t := by
  have h2 : 1 - ρ ≠ 0 := by linarith
  have hp := (((Real.hasDerivAt_rpow_const (p := 1 - ρ) (Or.inl ht.ne')).const_mul c₀).div_const (1 - ρ)).const_mul
    (2 : ℝ)
  show HasDerivAt (fun x => Real.exp (2 * (c₀ * x ^ (1 - ρ) / (1 - ρ)))) _ t
  convert hp.exp using 1
  rw [show (1 - ρ - 1) = -ρ by ring, bw]
  field_simp

/-- without the factor ½: false at c₀ = 1, ρ = 0, t = 1, where ∫₀¹ e^(2τ) dτ = (e² − 1)/2. -/
theorem wrong_integral_bw {c₀ ρ t : ℝ} (hρ : ρ < 1) (ht : 0 ≤ t) :
    ∫ τ in (0)..t, c₀ * τ ^ (-ρ) * bw c₀ ρ τ = bw c₀ ρ t - 1 := by
  have hint : IntervalIntegrable (fun τ => 2 * c₀ * τ ^ (-ρ) * bw c₀ ρ τ) volume 0 t := by
    have := ((intervalIntegral.intervalIntegrable_rpow' (a := 0) (b := t) (by linarith : -1 < -ρ)).const_mul (2 * c₀))
    exact this.mul_continuousOn (continuous_bw (c₀ := c₀) hρ).continuousOn
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le ht (continuous_bw (c₀ := c₀) hρ).continuousOn
    (fun x hx => hasDerivAt_bw hρ hx.1) hint
  rw [bw_zero hρ] at hftc
  have h2 : ∫ τ in (0)..t, 2 * c₀ * τ ^ (-ρ) * bw c₀ ρ τ = 2 * ∫ τ in (0)..t, c₀ * τ ^ (-ρ) * bw c₀ ρ τ := by
    rw [← intervalIntegral.integral_const_mul]
    congr 1
    funext τ
    ring
  linarith

section volterra

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

/-- the bound without its weight: false by `control_unweighted` (Φx(t) = 1 + ∫₀ᵗx on [0, 3], c₀ = M = 1, ρ = 0, whose
fixed point eᵗ reaches e³ > 2). -/
theorem wrong_volterra {Φ : (ℝ → E) → ℝ → E} {T c₀ ρ M : ℝ} (hT : 0 ≤ T) (hc₀ : 0 ≤ c₀) (hρ : ρ < 1)
    (hcont : ∀ x, ContinuousOn x (Icc 0 T) → ContinuousOn (Φ x) (Icc 0 T))
    (hlip : ∀ x y : ℝ → E, ∀ B : ℝ → ℝ, ContinuousOn x (Icc 0 T) → ContinuousOn y (Icc 0 T) →
      ContinuousOn B (Icc 0 T) → MonotoneOn B (Icc 0 T) → (∀ s ∈ Icc 0 T, ‖x s - y s‖ ≤ B s) →
      ∀ t ∈ Icc 0 T, ‖Φ x t - Φ y t‖ ≤ ∫ τ in (0)..t, c₀ * τ ^ (-ρ) * B τ)
    (hM : ∀ t ∈ Icc 0 T, ‖Φ 0 t‖ ≤ M) :
    ∃ x : ℝ → E, ContinuousOn x (Icc 0 T) ∧ (∀ t ∈ Icc 0 T, Φ x t = x t) ∧
      ∀ t ∈ Icc 0 T, ‖x t‖ ≤ 2 * M := by
  have hwc : Continuous (bw c₀ ρ) := continuous_bw hρ
  let lift : C(Icc (0 : ℝ) T, E) → ℝ → E := fun y s => bw c₀ ρ s • y (projIcc 0 T hT s)
  have hlift : ∀ y, ContinuousOn (lift y) (Icc 0 T) := fun y =>
    (hwc.smul (y.continuous.comp continuous_projIcc)).continuousOn
  have hlift_at : ∀ y, ∀ t (ht : t ∈ Icc 0 T), lift y t = bw c₀ ρ t • y ⟨t, ht⟩ := by
    intro y t ht
    simp only [lift, projIcc_of_mem hT ht]
  let Ψ : C(Icc (0 : ℝ) T, E) → C(Icc (0 : ℝ) T, E) := fun y =>
    ⟨fun t => (bw c₀ ρ t)⁻¹ • Φ (lift y) t, by
      have h := ((hwc.continuousOn.inv₀ (fun s _ => (bw_pos c₀ ρ s).ne')).smul (hcont _ (hlift y)))
      exact continuousOn_iff_continuous_domRestrict.mp h⟩
  have hΨ_at : ∀ y (t : Icc (0 : ℝ) T), Ψ y t = (bw c₀ ρ t)⁻¹ • Φ (lift y) t := fun _ _ => rfl
  have hΨ : ContractingWith 2⁻¹ Ψ := by
    refine ⟨by norm_num, LipschitzWith.of_dist_le_mul fun y z => ?_⟩
    have hd := dist_nonneg (x := y) (y := z)
    rw [NNReal.coe_inv, NNReal.coe_ofNat, ContinuousMap.dist_le (by positivity)]
    intro t
    have hB : ∀ s ∈ Icc 0 T, ‖lift y s - lift z s‖ ≤ dist y z * bw c₀ ρ s := by
      intro s hs
      rw [hlift_at y s hs, hlift_at z s hs, ← smul_sub, norm_smul, Real.norm_of_nonneg (bw_pos c₀ ρ s).le,
        mul_comm]
      have h := ContinuousMap.dist_apply_le_dist (f := y) (g := z) ⟨s, hs⟩
      rw [dist_eq_norm] at h
      exact mul_le_mul_of_nonneg_right h (bw_pos c₀ ρ s).le
    have h := hlip _ _ (fun s => dist y z * bw c₀ ρ s) (hlift y) (hlift z) (continuousOn_const.mul hwc.continuousOn)
      (fun a ha b hb hab => mul_le_mul_of_nonneg_left (monotoneOn_bw hc₀ hρ ha.1 hb.1 hab) hd) hB t t.2
    have hI : ∫ τ in (0)..(t : ℝ), c₀ * τ ^ (-ρ) * (dist y z * bw c₀ ρ τ)
        = dist y z * ((bw c₀ ρ t - 1) / 2) := by
      rw [← integral_bw hρ t.2.1, ← intervalIntegral.integral_const_mul]
      congr 1
      funext τ
      ring
    rw [hI] at h
    have hw1 := one_le_bw hc₀ hρ t.2.1
    have hwp := bw_pos c₀ ρ t
    rw [dist_eq_norm, hΨ_at, hΨ_at, ← smul_sub, norm_smul, Real.norm_of_nonneg (inv_nonneg.mpr hwp.le)]
    calc (bw c₀ ρ t)⁻¹ * ‖Φ (lift y) t - Φ (lift z) t‖ ≤ (bw c₀ ρ t)⁻¹ * (dist y z * ((bw c₀ ρ t - 1) / 2)) :=
          mul_le_mul_of_nonneg_left h (inv_nonneg.mpr hwp.le)
      _ ≤ 2⁻¹ * dist y z := by
          rw [inv_mul_le_iff₀ hwp]
          nlinarith
  set y := ContractingWith.fixedPoint Ψ hΨ
  have hy : Ψ y = y := ContractingWith.fixedPoint_isFixedPt (f := Ψ) hΨ
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM 0 ⟨le_rfl, hT⟩)
  have hlift0 : lift 0 = 0 := by
    funext s
    simp [lift]
  have hΨ0 : ‖Ψ 0‖ ≤ M := by
    rw [ContinuousMap.norm_le _ hM0]
    intro t
    rw [hΨ_at, hlift0, norm_smul, Real.norm_of_nonneg (inv_nonneg.mpr (bw_pos c₀ ρ t).le)]
    calc (bw c₀ ρ t)⁻¹ * ‖Φ 0 t‖ ≤ 1 * ‖Φ 0 t‖ :=
          mul_le_mul_of_nonneg_right (inv_le_one_of_one_le₀ (one_le_bw hc₀ hρ t.2.1)) (norm_nonneg _)
      _ ≤ M := by rw [one_mul]; exact hM t t.2
  have hyb : ‖y‖ ≤ 2 * M := by
    have h := ContractingWith.dist_fixedPoint_le (f := Ψ) hΨ 0
    rw [dist_comm, dist_zero_right, dist_zero_left] at h
    calc ‖y‖ ≤ ‖Ψ 0‖ / (1 - 2⁻¹) := by simpa using h
      _ ≤ 2 * M := by rw [show (1 : ℝ) - 2⁻¹ = 2⁻¹ by norm_num, div_inv_eq_mul]; linarith
  refine ⟨lift y, hlift y, fun t ht => ?_, fun t ht => ?_⟩
  · have h := congrArg (fun f : C(Icc (0 : ℝ) T, E) => f ⟨t, ht⟩) hy
    simp only [hΨ_at] at h
    rw [hlift_at y t ht, ← h, smul_smul, mul_inv_cancel₀ (bw_pos c₀ ρ t).ne', one_smul]
  · rw [hlift_at y t ht, norm_smul, Real.norm_of_nonneg (bw_pos c₀ ρ t).le, mul_comm]
    exact mul_le_mul_of_nonneg_right ((y.norm_coe_le_norm ⟨t, ht⟩).trans hyb) (bw_pos c₀ ρ t).le

end volterra

section kernel

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]

/-- ρ = 1 allowed: false at E = ℝ, ρ = c₀ = C = t = T = 1, L(s) = s⁻¹ and y = 1, where s⁻¹ is not integrable on (0, 1)
(`control_rho_one`). -/
theorem wrong_kernel_integrable {L : ℝ → E →L[ℝ] E} {y : ℝ → E} {T c₀ ρ C t : ℝ} (hρ : ρ ≤ 1)
    (hL : ContinuousOn L (Ioc 0 T)) (hLb : ∀ s ∈ Ioc 0 T, ‖L s‖ ≤ c₀ * s ^ (-ρ))
    (hy : ContinuousOn y (Ioc 0 T)) (hyb : ∀ s ∈ Ioc 0 T, ‖y s‖ ≤ C) (ht0 : 0 ≤ t) (htT : t ≤ T) :
    IntervalIntegrable (fun s => L s (y s)) volume 0 t := by
  rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ht0]
  have hg : IntegrableOn (fun s => C * (c₀ * s ^ (-ρ))) (Ioc 0 t) := by
    have h := (intervalIntegral.intervalIntegrable_rpow' (a := 0) (b := t) (by linarith : -1 < -ρ)).const_mul
      (C * c₀)
    rw [intervalIntegrable_iff_integrableOn_Ioc_of_le ht0] at h
    exact h.congr_fun (fun s _ => by ring) measurableSet_Ioc
  refine hg.mono' (((hL.clm_apply hy).mono (Ioc_subset_Ioc_right htT)).aestronglyMeasurable measurableSet_Ioc) ?_
  refine ae_restrict_of_forall_mem measurableSet_Ioc fun s hs => ?_
  have hs' : s ∈ Ioc 0 T := ⟨hs.1, hs.2.trans htT⟩
  calc ‖L s (y s)‖ ≤ ‖L s‖ * ‖y s‖ := (L s).le_opNorm _
    _ ≤ c₀ * s ^ (-ρ) * C :=
        mul_le_mul (hLb s hs') (hyb s hs') (norm_nonneg _) ((norm_nonneg _).trans (hLb s hs'))
    _ = C * (c₀ * s ^ (-ρ)) := by ring

/-- the bound without its weight: false at E = ℝ, L = 1, c₀ = x₀ = 1, ρ = 0, T = 3, where the one continuous solution of
x = 1 + ∫₀ᵗx is eᵗ and e³ > 2. -/
theorem wrong_volterra_kernel {L : ℝ → E →L[ℝ] E} {x₀ : E} {T c₀ ρ : ℝ} (hT : 0 ≤ T) (hc₀ : 0 ≤ c₀) (hρ : ρ < 1)
    (hL : ContinuousOn L (Ioc 0 T)) (hLb : ∀ s ∈ Ioc 0 T, ‖L s‖ ≤ c₀ * s ^ (-ρ)) :
    ∃ x : ℝ → E, ContinuousOn x (Icc 0 T) ∧ (∀ t ∈ Icc 0 T, x t = x₀ + ∫ s in (0)..t, L s (x s)) ∧
      (∀ t ∈ Icc 0 T, ‖x t‖ ≤ 2 * ‖x₀‖) ∧
      (∀ t ∈ Icc 0 T, ‖x t - x₀‖ ≤ 2 * ‖x₀‖ * bw c₀ ρ T * (c₀ * t ^ (1 - ρ) / (1 - ρ))) ∧
      ∀ t ∈ Ioo 0 T, HasDerivAt x (L t (x t)) t := by
  have hbdd : ∀ y : ℝ → E, ContinuousOn y (Icc 0 T) → ∃ C, ∀ s ∈ Ioc 0 T, ‖y s‖ ≤ C := fun y hy => by
    obtain ⟨C, hC⟩ := isCompact_Icc.exists_bound_of_continuousOn hy
    exact ⟨C, fun s hs => hC s (Ioc_subset_Icc_self hs)⟩
  have hint : ∀ y : ℝ → E, ContinuousOn y (Icc 0 T) → ∀ t ∈ Icc 0 T,
      IntervalIntegrable (fun s => L s (y s)) volume 0 t := fun y hy t ht => by
    obtain ⟨C, hC⟩ := hbdd y hy
    exact kernel_integrable hρ hL hLb (hy.mono Ioc_subset_Icc_self) hC ht.1 ht.2
  let Φ : (ℝ → E) → ℝ → E := fun y t => x₀ + ∫ s in (0)..t, L s (y s)
  have hcont : ∀ y, ContinuousOn y (Icc 0 T) → ContinuousOn (Φ y) (Icc 0 T) := fun y hy => by
    have h := intervalIntegral.continuousOn_primitive_interval' (hint y hy T ⟨hT, le_rfl⟩) left_mem_uIcc
    rw [uIcc_of_le hT] at h
    exact continuousOn_const.add h
  have hlip : ∀ x y : ℝ → E, ∀ B : ℝ → ℝ, ContinuousOn x (Icc 0 T) → ContinuousOn y (Icc 0 T) →
      ContinuousOn B (Icc 0 T) → MonotoneOn B (Icc 0 T) → (∀ s ∈ Icc 0 T, ‖x s - y s‖ ≤ B s) →
      ∀ t ∈ Icc 0 T, ‖Φ x t - Φ y t‖ ≤ ∫ τ in (0)..t, c₀ * τ ^ (-ρ) * B τ := by
    intro x y B hx hy hB _ hxy t ht
    have hBi : IntervalIntegrable (fun τ => c₀ * τ ^ (-ρ) * B τ) volume 0 t :=
      ((intervalIntegral.intervalIntegrable_rpow' (by linarith : -1 < -ρ)).const_mul c₀).mul_continuousOn
        (hB.mono (by rw [uIcc_of_le ht.1]; exact Icc_subset_Icc_right ht.2))
    have heq : Φ x t - Φ y t = ∫ s in (0)..t, L s (x s - y s) := by
      simp only [Φ, add_sub_add_left_eq_sub, map_sub]
      rw [intervalIntegral.integral_sub (hint x hx t ht) (hint y hy t ht)]
    rw [heq]
    refine intervalIntegral.norm_integral_le_of_norm_le ht.1 (Filter.Eventually.of_forall fun s hs => ?_) hBi
    have hs' : s ∈ Ioc 0 T := ⟨hs.1, hs.2.trans ht.2⟩
    calc ‖L s (x s - y s)‖ ≤ ‖L s‖ * ‖x s - y s‖ := (L s).le_opNorm _
      _ ≤ c₀ * s ^ (-ρ) * B s := mul_le_mul (hLb s hs') (hxy s (Ioc_subset_Icc_self hs')) (norm_nonneg _)
          ((norm_nonneg _).trans (hLb s hs'))
  obtain ⟨x, hxc, hfix, hxb⟩ := volterra (M := ‖x₀‖) hT hc₀ hρ hcont hlip (fun t _ => by simp [Φ])
  have hx_eq : ∀ t ∈ Icc 0 T, x t = x₀ + ∫ s in (0)..t, L s (x s) := fun t ht => (hfix t ht).symm
  refine ⟨x, hxc, hx_eq, hxb, fun t ht => ?_, fun t ht => ?_⟩
  · have hK : 0 ≤ 2 * ‖x₀‖ * bw c₀ ρ T := by have := bw_pos c₀ ρ T; positivity
    rw [hx_eq t ht, add_sub_cancel_left]
    have hgi : IntervalIntegrable (fun s => 2 * ‖x₀‖ * bw c₀ ρ T * (c₀ * s ^ (-ρ))) volume 0 t :=
      ((intervalIntegral.intervalIntegrable_rpow' (by linarith : -1 < -ρ)).const_mul c₀).const_mul _
    refine (intervalIntegral.norm_integral_le_of_norm_le ht.1 (Filter.Eventually.of_forall fun s hs => ?_)
      hgi).trans (le_of_eq ?_)
    · have hs' : s ∈ Ioc 0 T := ⟨hs.1, hs.2.trans ht.2⟩
      have hxs : ‖x s‖ ≤ 2 * ‖x₀‖ * bw c₀ ρ T :=
        (hxb s (Ioc_subset_Icc_self hs')).trans (mul_le_mul_of_nonneg_left
          (monotoneOn_bw hc₀ hρ hs'.1.le (hT : (0 : ℝ) ≤ T) hs'.2) (by positivity))
      calc ‖L s (x s)‖ ≤ ‖L s‖ * ‖x s‖ := (L s).le_opNorm _
        _ ≤ c₀ * s ^ (-ρ) * (2 * ‖x₀‖ * bw c₀ ρ T) :=
            mul_le_mul (hLb s hs') hxs (norm_nonneg _) ((norm_nonneg _).trans (hLb s hs'))
        _ = 2 * ‖x₀‖ * bw c₀ ρ T * (c₀ * s ^ (-ρ)) := by ring
    · rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul,
        integral_rpow (Or.inl (by linarith : -1 < -ρ)), show -ρ + 1 = 1 - ρ by ring,
        Real.zero_rpow (by linarith : 1 - ρ ≠ 0), sub_zero]
      ring
  · have hIoo : ContinuousOn (fun s => L s (x s)) (Ioo 0 T) :=
      (hL.mono Ioo_subset_Ioc_self).clm_apply (hxc.mono Ioo_subset_Icc_self)
    have hd := (intervalIntegral.integral_hasDerivAt_right (hint x hxc t (Ioo_subset_Icc_self ht))
      (hIoo.stronglyMeasurableAtFilter isOpen_Ioo t ht) (hIoo.continuousAt (Ioo_mem_nhds ht.1 ht.2))).const_add x₀
    exact hd.congr_of_eventuallyEq (Filter.mem_of_superset (Icc_mem_nhds ht.1 ht.2) fun s hs => hx_eq s hs)

end kernel

end DSS.LemmaB6PVolterra

end
