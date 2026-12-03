import Mathlib

/-!
# Lemma B6′, part (a): linear Volterra equations with a weakly singular kernel (#1135, FORMAL.md row 15)

A map Φ on functions [0, T] → E whose differences obey ‖Φx(t) − Φy(t)‖ ≤ ∫₀ᵗ c₀τ^(−ρ)B(τ)dτ, for every continuous
increasing bound B of ‖x − y‖, has a continuous fixed point x, with ‖x(t)‖ ≤ 2M e^{2g(t)} when ‖Φ0‖ ≤ M and
g(t) = c₀t^(1−ρ)/(1 − ρ). The proof weights by e^{−2g} (Bielecki), which makes Φ a contraction with constant ½ on all
of [0, T] for every c₀ ≥ 0 and ρ < 1.

- `bw c₀ ρ t = e^{2g(t)}`; `hasDerivAt_bw`: (e^{2g})′ = 2c₀t^(−ρ)e^{2g};
  `integral_bw`: ∫₀ᵗ c₀τ^(−ρ)e^{2g} = (e^{2g(t)} − 1)/2.
- `volterra`: the fixed point and its bound.
- `kernel_integrable`: L(s)y(s) is integrable on [0, t] when ‖L(s)‖ ≤ c₀s^(−ρ) and y is bounded.
- `volterra_kernel`: x = x₀ + ∫₀ᵗ L(s)x(s)ds, with ‖x‖ ≤ 2‖x₀‖e^{2g}, ‖x − x₀‖ = O(t^(1−ρ)) and x′ = Lx.

Controls, false statements proved false: `control_unweighted`, `volterra` with the weight dropped from its bound
(Φx(t) = 1 + ∫₀ᵗx on [0, 3] has the fixed point eᵗ, and e³ > 2M = 2); `control_rho_one`: for ρ = 1 the kernel τ^(−1)
is not integrable at 0.
-/

open Real Set MeasureTheory

noncomputable section

namespace DSS.LemmaB6PVolterra

/-- The Bielecki weight e^{2g(t)}, g(t) = c₀t^(1−ρ)/(1 − ρ). -/
def bw (c₀ ρ t : ℝ) : ℝ := Real.exp (2 * (c₀ * t ^ (1 - ρ) / (1 - ρ)))

theorem bw_pos (c₀ ρ t : ℝ) : 0 < bw c₀ ρ t := Real.exp_pos _

theorem bw_zero {c₀ ρ : ℝ} (hρ : ρ < 1) : bw c₀ ρ 0 = 1 := by
  rw [bw, Real.zero_rpow (by linarith), mul_zero, zero_div, mul_zero, Real.exp_zero]

theorem one_le_bw {c₀ ρ t : ℝ} (hc₀ : 0 ≤ c₀) (hρ : ρ < 1) (ht : 0 ≤ t) : 1 ≤ bw c₀ ρ t := by
  have h1 : 0 ≤ t ^ (1 - ρ) := Real.rpow_nonneg ht _
  have h2 : 0 < 1 - ρ := by linarith
  exact Real.one_le_exp (by positivity)

theorem continuous_bw {c₀ ρ : ℝ} (hρ : ρ < 1) : Continuous (bw c₀ ρ) :=
  Real.continuous_exp.comp (continuous_const.mul
    ((continuous_const.mul (Real.continuous_rpow_const (by linarith))).div_const _))

theorem monotoneOn_bw {c₀ ρ : ℝ} (hc₀ : 0 ≤ c₀) (hρ : ρ < 1) : MonotoneOn (bw c₀ ρ) (Ici 0) := by
  intro x hx y _ hxy
  have h2 : 0 < 1 - ρ := by linarith
  have h := Real.rpow_le_rpow hx hxy h2.le
  refine Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ h2.le) (by norm_num))
  exact mul_le_mul_of_nonneg_left h hc₀

theorem hasDerivAt_bw {c₀ ρ t : ℝ} (hρ : ρ < 1) (ht : 0 < t) :
    HasDerivAt (bw c₀ ρ) (2 * c₀ * t ^ (-ρ) * bw c₀ ρ t) t := by
  have h2 : 1 - ρ ≠ 0 := by linarith
  have hp := (((Real.hasDerivAt_rpow_const (p := 1 - ρ) (Or.inl ht.ne')).const_mul c₀).div_const (1 - ρ)).const_mul
    (2 : ℝ)
  show HasDerivAt (fun x => Real.exp (2 * (c₀ * x ^ (1 - ρ) / (1 - ρ)))) _ t
  convert hp.exp using 1
  rw [show (1 - ρ - 1) = -ρ by ring, bw]
  field_simp

/-- ∫₀ᵗ c₀τ^(−ρ)e^{2g(τ)}dτ = (e^{2g(t)} − 1)/2. -/
theorem integral_bw {c₀ ρ t : ℝ} (hρ : ρ < 1) (ht : 0 ≤ t) :
    ∫ τ in (0)..t, c₀ * τ ^ (-ρ) * bw c₀ ρ τ = (bw c₀ ρ t - 1) / 2 := by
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

/-- Part (a): a fixed point of Φ on [0, T], with ‖x(t)‖ ≤ 2M e^{2g(t)}. -/
theorem volterra {Φ : (ℝ → E) → ℝ → E} {T c₀ ρ M : ℝ} (hT : 0 ≤ T) (hc₀ : 0 ≤ c₀) (hρ : ρ < 1)
    (hcont : ∀ x, ContinuousOn x (Icc 0 T) → ContinuousOn (Φ x) (Icc 0 T))
    (hlip : ∀ x y : ℝ → E, ∀ B : ℝ → ℝ, ContinuousOn x (Icc 0 T) → ContinuousOn y (Icc 0 T) →
      ContinuousOn B (Icc 0 T) → MonotoneOn B (Icc 0 T) → (∀ s ∈ Icc 0 T, ‖x s - y s‖ ≤ B s) →
      ∀ t ∈ Icc 0 T, ‖Φ x t - Φ y t‖ ≤ ∫ τ in (0)..t, c₀ * τ ^ (-ρ) * B τ)
    (hM : ∀ t ∈ Icc 0 T, ‖Φ 0 t‖ ≤ M) :
    ∃ x : ℝ → E, ContinuousOn x (Icc 0 T) ∧ (∀ t ∈ Icc 0 T, Φ x t = x t) ∧
      ∀ t ∈ Icc 0 T, ‖x t‖ ≤ 2 * M * bw c₀ ρ t := by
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

omit [CompleteSpace E] in
/-- An integrand L(s)y(s) with ‖L(s)‖ ≤ c₀s^(−ρ) and y bounded is integrable on [0, t]. -/
theorem kernel_integrable {L : ℝ → E →L[ℝ] E} {y : ℝ → E} {T c₀ ρ C t : ℝ} (hρ : ρ < 1)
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

/-- The kernel form: x = x₀ + ∫₀ᵗ L(s)x(s)ds with ‖L(s)‖ ≤ c₀s^(−ρ) has a continuous solution on [0, T], with
‖x‖ ≤ 2‖x₀‖e^{2g}, ‖x − x₀‖ ≤ 2‖x₀‖e^{2g(T)}c₀t^(1−ρ)/(1 − ρ), and x′ = Lx inside. -/
theorem volterra_kernel {L : ℝ → E →L[ℝ] E} {x₀ : E} {T c₀ ρ : ℝ} (hT : 0 ≤ T) (hc₀ : 0 ≤ c₀) (hρ : ρ < 1)
    (hL : ContinuousOn L (Ioc 0 T)) (hLb : ∀ s ∈ Ioc 0 T, ‖L s‖ ≤ c₀ * s ^ (-ρ)) :
    ∃ x : ℝ → E, ContinuousOn x (Icc 0 T) ∧ (∀ t ∈ Icc 0 T, x t = x₀ + ∫ s in (0)..t, L s (x s)) ∧
      (∀ t ∈ Icc 0 T, ‖x t‖ ≤ 2 * ‖x₀‖ * bw c₀ ρ t) ∧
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

/-! ## Controls -/

/-- `volterra` without its weight fails: Φx(t) = 1 + ∫₀ᵗ x on [0, 3] meets the hypotheses with c₀ = 1, ρ = 0 and
M = 1, and its fixed point eᵗ exceeds 2M = 2 at t = 3. -/
theorem control_unweighted : ¬ ∀ Φ : (ℝ → ℝ) → ℝ → ℝ, ∀ T c₀ ρ M : ℝ, 0 ≤ T → 0 ≤ c₀ → ρ < 1 →
    (∀ x, ContinuousOn x (Icc 0 T) → ContinuousOn (Φ x) (Icc 0 T)) →
    (∀ x y : ℝ → ℝ, ∀ B : ℝ → ℝ, ContinuousOn x (Icc 0 T) → ContinuousOn y (Icc 0 T) →
      ContinuousOn B (Icc 0 T) → MonotoneOn B (Icc 0 T) → (∀ s ∈ Icc 0 T, ‖x s - y s‖ ≤ B s) →
      ∀ t ∈ Icc 0 T, ‖Φ x t - Φ y t‖ ≤ ∫ τ in (0)..t, c₀ * τ ^ (-ρ) * B τ) →
    (∀ t ∈ Icc 0 T, ‖Φ 0 t‖ ≤ M) →
    ∃ x : ℝ → ℝ, ContinuousOn x (Icc 0 T) ∧ (∀ t ∈ Icc 0 T, Φ x t = x t) ∧ ∀ t ∈ Icc 0 T, ‖x t‖ ≤ 2 * M := by
  intro h
  set Φ : (ℝ → ℝ) → ℝ → ℝ := fun x t => 1 + ∫ s in (0)..t, x s with hΦ
  have hint : ∀ x : ℝ → ℝ, ContinuousOn x (Icc 0 3) → ∀ t ∈ Icc (0 : ℝ) 3, IntervalIntegrable x volume 0 t :=
    fun x hx t ht => (hx.mono (Icc_subset_Icc_right ht.2)).intervalIntegrable_of_Icc ht.1
  obtain ⟨x, hxc, hxfix, hxb⟩ := h Φ 3 1 0 1 (by norm_num) (by norm_num) (by norm_num)
    (fun x hx => by
      have h := intervalIntegral.continuousOn_primitive_interval' (hint x hx 3 ⟨by norm_num, le_rfl⟩) left_mem_uIcc
      rw [uIcc_of_le (by norm_num : (0 : ℝ) ≤ 3)] at h
      exact continuousOn_const.add h)
    (fun x y B hx hy hB _ hxy t ht => by
      simp only [hΦ, add_sub_add_left_eq_sub, neg_zero, Real.rpow_zero, mul_one, one_mul]
      rw [← intervalIntegral.integral_sub (hint x hx t ht) (hint y hy t ht)]
      exact intervalIntegral.norm_integral_le_of_norm_le ht.1
        (Filter.Eventually.of_forall fun s hs => hxy s ⟨hs.1.le, hs.2.trans ht.2⟩)
        ((hB.mono (Icc_subset_Icc_right ht.2)).intervalIntegrable_of_Icc ht.1))
    (fun t ht => by simp [hΦ])
  -- x′ = x on (0, 3) and x(0) = 1, so xe^{−t} is constant and x(3) = e³ > 2.
  have hd : ∀ t ∈ Ioo (0 : ℝ) 3, HasDerivAt x (x t) t := by
    intro t ht
    have hIoo := hxc.mono Ioo_subset_Icc_self
    have h := intervalIntegral.integral_hasDerivAt_right (hint x hxc t ⟨ht.1.le, ht.2.le⟩)
      (hIoo.stronglyMeasurableAtFilter isOpen_Ioo t ht) (hIoo.continuousAt (Ioo_mem_nhds ht.1 ht.2))
    refine (h.const_add 1).congr_of_eventuallyEq ?_
    filter_upwards [Ioo_mem_nhds ht.1 ht.2] with s hs
    exact (hxfix s ⟨hs.1.le, hs.2.le⟩).symm
  have hx0 : x 0 = 1 := by
    rw [← hxfix 0 ⟨le_rfl, by norm_num⟩]
    simp [hΦ]
  set g : ℝ → ℝ := fun t => x t * Real.exp (-t) with hg
  have hgd : ∀ t ∈ Ioo (0 : ℝ) 3, HasDerivAt g 0 t := by
    intro t ht
    convert (hd t ht).mul (hasDerivAt_neg t).exp using 1
    ring
  have hgc : ContinuousOn g (Icc 0 3) := hxc.mul (Real.continuous_exp.comp continuous_neg).continuousOn
  obtain ⟨c, -, hslope⟩ := exists_hasDerivAt_eq_slope g (fun _ => (0 : ℝ)) (by norm_num : (0 : ℝ) < 3) hgc hgd
  have hs : (g 3 - g 0) / (3 - 0) = 0 := hslope.symm
  rw [div_eq_zero_iff] at hs
  have h30 : g 3 = g 0 := by
    rcases hs with hs | hs
    · linarith
    · norm_num at hs
  simp only [hg, neg_zero, Real.exp_zero, mul_one, hx0] at h30
  have h3 : x 3 = Real.exp 3 := by
    calc x 3 = x 3 * Real.exp (-3) * Real.exp 3 := by rw [mul_assoc, ← Real.exp_add]; simp
      _ = Real.exp 3 := by rw [h30, one_mul]
  have hb := hxb 3 ⟨by norm_num, le_rfl⟩
  rw [h3, Real.norm_eq_abs, abs_of_pos (Real.exp_pos 3)] at hb
  have := Real.add_one_lt_exp (by norm_num : (3 : ℝ) ≠ 0)
  linarith

/-- At ρ = 1 the kernel bound τ^(−ρ) is not integrable at 0, so `volterra` needs ρ < 1. -/
theorem control_rho_one : ¬ IntegrableOn (fun τ : ℝ => τ ^ (-(1 : ℝ))) (Ioo 0 1) := by
  rw [intervalIntegral.integrableOn_Ioo_rpow_iff one_pos]
  norm_num

end DSS.LemmaB6PVolterra
