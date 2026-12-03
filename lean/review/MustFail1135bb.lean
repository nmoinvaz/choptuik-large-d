import DSS

/-!
#1135: 6 mutated statements under the proof scripts of the true ones in `DSS/LemmaB6PTransport.lean` (Lemma B6′, part
(b): the transport U = t^{𝓣₀}W; FORMAL.md row 15). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135bb.lean      -- exit 1, with 7 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135b6.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Real Set MeasureTheory

noncomputable section

namespace DSS.LemmaB6PTransport

open DSS.LemmaB6PVolterra

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- κ in place of κ²: false at V = ℝ², 𝓣₀ = 0, a = ρ = 0, κ = 2, pw = diag(2, ½), pwi = diag(½, 2), T1 = E₂₁, B = s = 1,
where kern = 4E₂₁. -/
theorem wrong_norm_kern {T0 : V →L[ℝ] V} {a ρ κ B s : ℝ} (P : PowerFamily T0 a ρ κ) {T1 : ℝ → V →L[ℝ] V}
    (hs : s ∈ Ioc (0 : ℝ) 1) (hB : ‖T1 s‖ ≤ B) : ‖kern P T1 s‖ ≤ κ * B * s ^ (-ρ) := by
  have h1 := P.norm_pwi s hs
  have h2 := P.norm_pw s hs
  have hp1 : 0 ≤ κ * s ^ (-(a + ρ)) := (norm_nonneg _).trans h1
  have hpow : s ^ (-(a + ρ)) * s ^ a = s ^ (-ρ) := by
    rw [← Real.rpow_add hs.1]
    ring_nf
  calc ‖kern P T1 s‖ ≤ ‖P.pwi s‖ * (‖T1 s‖ * ‖P.pw s‖) :=
        ((P.pwi s).opNorm_comp_le _).trans (mul_le_mul_of_nonneg_left ((T1 s).opNorm_comp_le _) (norm_nonneg _))
    _ ≤ κ * s ^ (-(a + ρ)) * (B * (κ * s ^ a)) :=
        mul_le_mul h1 (mul_le_mul hB h2 (norm_nonneg _) ((norm_nonneg _).trans hB)) (by positivity) hp1
    _ = κ ^ 2 * B * (s ^ (-(a + ρ)) * s ^ a) := by ring
    _ = κ ^ 2 * B * s ^ (-ρ) := by rw [hpow]

/-- [0, ∞) in place of (0, ∞): false at V = ℝ, 𝓣₀ = 0, a = ρ = 0, κ = 1 and pw = pwi the indicator of (0, ∞), which the
family's fields allow, since they speak of t > 0 only. -/
theorem wrong_continuousOn_pw {T0 : V →L[ℝ] V} {a ρ κ : ℝ} (P : PowerFamily T0 a ρ κ) : ContinuousOn P.pw (Ici 0) :=
  fun t ht => (P.deriv t ht).continuousAt.continuousWithinAt

/-- without finite dimension: false on ℓ²(ℕ) with f the left shift and g the right shift, where fg = 1 and gf ≠ 1. -/
theorem wrong_comp_eq_one_comm {f g : V →L[ℝ] V} (h : f.comp g = 1) : g.comp f = 1 := by
  have h1 : (f : V →ₗ[ℝ] V) ∘ₗ (g : V →ₗ[ℝ] V) = LinearMap.id := by
    ext v
    exact DFunLike.congr_fun h v
  have h2 := (LinearMap.comp_eq_id_comm ℝ V).mp h1
  ext v
  exact LinearMap.congr_fun h2 v

/-- ‖f‖ ≤ 2 allowed: false at X = Y = ℝ, f = 2, x = 1. -/
theorem wrong_norm_apply_le_of_norm_le_one {X Y : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] [NormedAddCommGroup Y]
    [NormedSpace ℝ Y] {f : X →L[ℝ] Y} (hf : ‖f‖ ≤ 2) (x : X) : ‖f x‖ ≤ ‖x‖ :=
  (f.le_opNorm x).trans (by nlinarith [norm_nonneg x])

/-- < in place of ≤: false at V = ℝ, where ‖1‖ = 1. -/
theorem wrong_norm_one_le : ‖(1 : V →L[ℝ] V)‖ < 1 := ContinuousLinearMap.norm_id_le

variable [FiniteDimensional ℝ V]

/-- the order t in place of t^(1−ρ): false at V = ℝ², 𝓣₀ = diag(0, ½) with pw = diag(1, t^½), a = 0, κ = 1, T1 = E₂₁, B
= 1, T = ½ (the system of `control_frobenius_order`), where the first column of every solution is (c, 2ct + c′t^½) and
t^(−𝓣₀)U → I forces c = 1, c′ = 0, leaving the entry 2t^½. -/
theorem wrong_transport {T0 : V →L[ℝ] V} {a ρ κ B T : ℝ} (P : PowerFamily T0 a ρ κ) {T1 : ℝ → V →L[ℝ] V}
    (hρ : ρ < 1) (hB : 0 ≤ B) (hT0 : 0 < T) (hT1 : T ≤ 1)
    (hT1c : ContinuousOn T1 (Icc 0 T)) (hT1b : ∀ s ∈ Icc 0 T, ‖T1 s‖ ≤ B) :
    ∃ U Uinv : ℝ → V →L[ℝ] V, ContinuousOn U (Ioc 0 T) ∧ ContinuousOn Uinv (Ioc 0 T) ∧
      (∀ t ∈ Ioc 0 T, (U t).comp (Uinv t) = 1 ∧ (Uinv t).comp (U t) = 1) ∧
      (∀ t ∈ Ioo 0 T, HasDerivAt U (t⁻¹ • (T0 + t • T1 t).comp (U t)) t) ∧
      (∀ t ∈ Ioc 0 T, ‖U t‖ ≤ 2 * bw (κ ^ 2 * B) ρ T * κ * t ^ a) ∧
      (∀ t ∈ Ioc 0 T, ‖Uinv t‖ ≤ 2 * bw (κ ^ 2 * B) ρ T * κ * t ^ (-(a + ρ))) ∧
      ∀ t ∈ Ioc 0 T, ‖(P.pwi t).comp (U t) - 1‖ ≤ 2 * bw (κ ^ 2 * B) ρ T * (κ ^ 2 * B * t / (1 - ρ)) := by
  set c₀ := κ ^ 2 * B
  have hc₀ : 0 ≤ c₀ := by positivity
  have hsub : Ioc 0 T ⊆ Ioi 0 := fun s hs => hs.1
  have hsub1 : ∀ s ∈ Ioc 0 T, s ∈ Ioc (0 : ℝ) 1 := fun s hs => ⟨hs.1, hs.2.trans hT1⟩
  have hK : ContinuousOn (kern P T1) (Ioc 0 T) :=
    (P.cont_inv.mono hsub).clm_comp ((hT1c.mono Ioc_subset_Icc_self).clm_comp ((continuousOn_pw P).mono hsub))
  have hKb : ∀ s ∈ Ioc 0 T, ‖kern P T1 s‖ ≤ c₀ * s ^ (-ρ) := fun s hs =>
    norm_kern P (hsub1 s hs) (hT1b s (Ioc_subset_Icc_self hs))
  let C := ContinuousLinearMap.compL ℝ V V V
  have hC : ‖C‖ ≤ 1 := ContinuousLinearMap.norm_compL_le ℝ V V V
  have hCf : ‖C.flip‖ ≤ 1 := by rw [ContinuousLinearMap.opNorm_flip]; exact hC
  -- W = I + ∫₀ᵗ K W
  obtain ⟨W, hWc, hWeq, hWb, hW1, hWd⟩ := volterra_kernel (x₀ := (1 : V →L[ℝ] V)) (L := fun s => C (kern P T1 s))
    hT0.le hc₀ hρ (C.continuous.comp_continuousOn hK)
    (fun s hs => (norm_apply_le_of_norm_le_one hC _).trans (hKb s hs))
  -- Z = I − ∫₀ᵗ Z K
  obtain ⟨Z, hZc, hZeq, hZb, -, hZd⟩ := volterra_kernel (x₀ := (1 : V →L[ℝ] V))
    (L := fun s => -(C.flip (kern P T1 s))) hT0.le hc₀ hρ (C.flip.continuous.comp_continuousOn hK).neg
    (fun s hs => by rw [norm_neg]; exact (norm_apply_le_of_norm_le_one hCf _).trans (hKb s hs))
  have hW0 : W 0 = 1 := by rw [hWeq 0 ⟨le_rfl, hT0.le⟩, intervalIntegral.integral_same, add_zero]
  have hZ0 : Z 0 = 1 := by rw [hZeq 0 ⟨le_rfl, hT0.le⟩, intervalIntegral.integral_same, add_zero]
  -- (ZW)′ = −ZKW + ZKW = 0, so ZW = I
  have hZW : ∀ t ∈ Icc 0 T, (Z t).comp (W t) = 1 := by
    intro t ht
    rcases ht.1.eq_or_lt with h0 | h0
    · rw [← h0, hW0, hZ0]
      rfl
    have hd : ∀ s ∈ Ioo 0 t, HasDerivAt (fun u => (Z u).comp (W u)) 0 s := by
      intro s hs
      have hs' : s ∈ Ioo 0 T := ⟨hs.1, hs.2.trans_le ht.2⟩
      have h := (hZd s hs').clm_comp (hWd s hs')
      convert h using 1
      simp [C, ContinuousLinearMap.comp_assoc]
    have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le ht.1
      ((hZc.mono (Icc_subset_Icc_right ht.2)).clm_comp (hWc.mono (Icc_subset_Icc_right ht.2))) hd
      intervalIntegrable_const
    rw [intervalIntegral.integral_zero, hW0, hZ0] at hftc
    have h1 : (1 : V →L[ℝ] V).comp 1 = 1 := rfl
    rw [h1] at hftc
    exact (sub_eq_zero.mp hftc.symm)
  have hWZ : ∀ t ∈ Icc 0 T, (W t).comp (Z t) = 1 := fun t ht => comp_eq_one_comm (hZW t ht)
  have hbw : ∀ t ∈ Icc 0 T, 2 * ‖(1 : V →L[ℝ] V)‖ * bw c₀ ρ t ≤ 2 * bw c₀ ρ T := by
    intro t ht
    have hm := monotoneOn_bw hc₀ hρ ht.1 (hT0.le : (0 : ℝ) ≤ T) ht.2
    have := bw_pos c₀ ρ t
    nlinarith [norm_one_le (V := V), norm_nonneg (1 : V →L[ℝ] V)]
  refine ⟨fun t => (P.pw t).comp (W t), fun t => (Z t).comp (P.pwi t),
    ((continuousOn_pw P).mono hsub).clm_comp (hWc.mono Ioc_subset_Icc_self),
    (hZc.mono Ioc_subset_Icc_self).clm_comp (P.cont_inv.mono hsub), fun t ht => ⟨?_, ?_⟩, fun t ht => ?_,
    fun t ht => ?_, fun t ht => ?_, fun t ht => ?_⟩
  · rw [ContinuousLinearMap.comp_assoc, ← ContinuousLinearMap.comp_assoc (W t), hWZ t (Ioc_subset_Icc_self ht)]
    exact P.inv_right t ht.1
  · rw [ContinuousLinearMap.comp_assoc, ← ContinuousLinearMap.comp_assoc (P.pwi t), P.inv_left t ht.1]
    exact hZW t (Ioc_subset_Icc_self ht)
  · have h := (P.deriv t ht.1).clm_comp (hWd t ht)
    convert h using 1
    have hpp : ∀ v, P.pw t (P.pwi t v) = v := fun v => DFunLike.congr_fun (P.inv_right t ht.1) v
    ext v
    simp only [C, kern, smul_apply, ContinuousLinearMap.coe_comp, Function.comp_apply, add_apply,
      ContinuousLinearMap.compL_apply, hpp, smul_add, smul_smul, inv_mul_cancel₀ ht.1.ne', one_smul]
  · have hpw := P.norm_pw t (hsub1 t ht)
    calc ‖(P.pw t).comp (W t)‖ ≤ ‖P.pw t‖ * ‖W t‖ := (P.pw t).opNorm_comp_le _
      _ ≤ κ * t ^ a * (2 * bw c₀ ρ T) := mul_le_mul hpw ((hWb t (Ioc_subset_Icc_self ht)).trans
          (hbw t (Ioc_subset_Icc_self ht))) (norm_nonneg _) ((norm_nonneg _).trans hpw)
      _ = 2 * bw c₀ ρ T * κ * t ^ a := by ring
  · have hpwi := P.norm_pwi t (hsub1 t ht)
    calc ‖(Z t).comp (P.pwi t)‖ ≤ ‖Z t‖ * ‖P.pwi t‖ := (Z t).opNorm_comp_le _
      _ ≤ 2 * bw c₀ ρ T * (κ * t ^ (-(a + ρ))) := mul_le_mul ((hZb t (Ioc_subset_Icc_self ht)).trans
          (hbw t (Ioc_subset_Icc_self ht))) hpwi (norm_nonneg _) (by have := bw_pos c₀ ρ T; positivity)
      _ = 2 * bw c₀ ρ T * κ * t ^ (-(a + ρ)) := by ring
  · have h1W : (1 : V →L[ℝ] V).comp (W t) = W t := ContinuousLinearMap.id_comp _
    rw [← ContinuousLinearMap.comp_assoc, P.inv_left t ht.1, h1W]
    · have h := hW1 t (Ioc_subset_Icc_self ht)
      have hn := norm_one_le (V := V)
      have hg : 0 ≤ 2 * bw c₀ ρ T * (c₀ * t ^ (1 - ρ) / (1 - ρ)) := by
        have := bw_pos c₀ ρ T
        have : 0 ≤ t ^ (1 - ρ) := Real.rpow_nonneg ht.1.le _
        have : 0 < 1 - ρ := by linarith
        positivity
      calc ‖W t - 1‖ ≤ 2 * ‖(1 : V →L[ℝ] V)‖ * bw c₀ ρ T * (c₀ * t ^ (1 - ρ) / (1 - ρ)) := h
        _ ≤ 2 * bw c₀ ρ T * (c₀ * t ^ (1 - ρ) / (1 - ρ)) := by
          have := bw_pos c₀ ρ T
          have h0 : 0 ≤ c₀ * t ^ (1 - ρ) / (1 - ρ) := by
            have : 0 ≤ t ^ (1 - ρ) := Real.rpow_nonneg ht.1.le _
            have : 0 < 1 - ρ := by linarith
            positivity
          nlinarith [norm_nonneg (1 : V →L[ℝ] V)]

end DSS.LemmaB6PTransport

end
