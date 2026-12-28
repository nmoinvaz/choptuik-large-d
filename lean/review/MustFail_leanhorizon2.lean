import DSS.HorizonResonant
import DSS.HorizonRate
import DSS.HorizonField

/-!
#1329 (leanhorizon2, proof/FORMAL.md rows 112 to 114): for every theorem of `DSS/HorizonResonant.lean`, `DSS/HorizonRate.lean`, `DSS/HorizonField.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanhorizon2.lean     -- exit 1, with 82 errors

Made by `review/make_mustfail_leanhorizon2.py` from the sources.
-/

-- HorizonResonant
namespace DSS.HorizonResonant
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent
noncomputable section
theorem wrong_forced_full {a f E m : ℝ → ℝ} (hf : Continuous f) (hE : ∀ s, HasDerivAt E (a s * E s) s)
    (hpos : ∀ s, 0 < E s) (hm : ∀ s, HasDerivAt m (a s * m s + f s) s) (s : ℝ) : ¬ (m s = E s * (m 0 / E 0 + ∫ t in (0 : ℝ)..s, f t / E t)) := by
  have hEc : Continuous E := continuous_iff_continuousAt.2 fun s => (hE s).continuousAt
  have hc : Continuous fun t => f t / E t := hf.div hEc (fun t => (hpos t).ne')
  have hJ : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, f t / E t) (f s / E s) s := fun s =>
    (hc.integral_hasStrictDerivAt 0 s).hasDerivAt
  have hu : ∀ s, HasDerivAt (fun s => m s / E s - ∫ t in (0 : ℝ)..s, f t / E t) 0 s := by
    intro s
    have h1 := (hm s).div (hE s) (hpos s).ne'
    have h2 := h1.sub (hJ s)
    convert h2 using 1
    have := (hpos s).ne'
    field_simp
    ring
  have hk := is_const_of_deriv_eq_zero (fun s => (hu s).differentiableAt) (fun s => (hu s).deriv) s 0
  simp only [intervalIntegral.integral_same, sub_zero] at hk
  have := (hpos s).ne'
  have h3 : m s / E s = m 0 / E 0 + ∫ t in (0 : ℝ)..s, f t / E t := by linarith
  rw [← h3]
  field_simp
theorem wrong_res_E_periodic {T n : ℝ} {g E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hgp : Function.Periodic g T)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) : ¬ (Function.Periodic E T) := by
  have hf := fun s => hom_form (T := T) hg (1 - n / 2) (y := E) (fun s => by convert hE s using 2; ring) s
  have h0 : (1 - n / 2 - mean T g) = 0 := by linarith
  intro s
  rw [hf s, hf (s + T), h0]
  simp only [zero_mul, Real.exp_zero, mul_one, (Pf_periodic hT hg hgp) s]
theorem wrong_res_E_bounds {T n : ℝ} {g E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hgp : Function.Periodic g T)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) : ¬ (∃ e₀ e₁ : ℝ, 0 < e₀ ∧ ∀ s, e₀ ≤ E s ∧ E s ≤ e₁) := by
  obtain ⟨B, hB⟩ := Pf_bounded hT hg hgp
  have hf := fun s => hom_form (T := T) hg (1 - n / 2) (y := E) (fun s => by convert hE s using 2; ring) s
  have h0 : (1 - n / 2 - mean T g) = 0 := by linarith
  have hE0 := hEpos 0
  refine ⟨E 0 * Real.exp (-B), E 0 * Real.exp B, by positivity, fun s => ?_⟩
  have hs := abs_le.1 (hB s)
  rw [hf s, h0]
  simp only [zero_mul, Real.exp_zero, mul_one]
  exact ⟨mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hE0.le,
    mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hE0.le⟩
theorem wrong_res_h_periodic {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g) (hgp : Function.Periodic g T)
    (hpp : Function.Periodic p T) (hres : n / 2 - 1 + mean T g = 0)
    (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) : ¬ (Function.Periodic (fun t => -(n / 2) * p t / E t) T) := by
  have hEp := res_E_periodic hT hg hgp hres hE
  intro t
  simp only [hpp t, hEp t]
theorem wrong_res_h_continuous {n : ℝ} {g p E : ℝ → ℝ} (hpc : Continuous p)
    (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) (hEpos : ∀ s, 0 < E s) : ¬ (Continuous (fun t => -(n / 2) * p t / E t)) := by
  have hEc : Continuous E := continuous_iff_continuousAt.2 fun s => (hE s).continuousAt
  exact (continuous_const.mul hpc).div hEc (fun t => (hEpos t).ne')
theorem wrong_res_int_h {n : ℝ} {p E : ℝ → ℝ} (T : ℝ) : ¬ (∫ t in (0 : ℝ)..T, -(n / 2) * p t / E t = -(n / 2) * ∫ t in (0 : ℝ)..T, p t / E t) := by
  rw [← intervalIntegral.integral_const_mul]
  exact intervalIntegral.integral_congr (fun t _ => by simp only [mul_div_assoc])
theorem wrong_res_form {n : ℝ} {g p E m : ℝ → ℝ} (hpc : Continuous p)
    (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s) (hEpos : ∀ s, 0 < E s)
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) (s : ℝ) : ¬ (m s = E s * (m 0 / E 0 + ∫ t in (0 : ℝ)..s, -(n / 2) * p t / E t)) :=
  forced_full (a := fun s => 1 - g s - n / 2) (f := fun t => -(n / 2) * p t) (continuous_const.mul hpc) hE hEpos
    (fun s => by have := hm s; convert this using 1; ring) s
theorem wrong_resonant_periodic_iff {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) : ¬ ((∃ m : ℝ → ℝ, Function.Periodic m T ∧ ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) ↔
      ∫ t in (0 : ℝ)..T, p t / E t = 0) := by
  have hEp := res_E_periodic hT hg hgp hres hE
  have hEc : Continuous E := continuous_iff_continuousAt.2 fun s => (hE s).continuousAt
  have hhc := res_h_continuous (n := n) (g := g) hpc hE hEpos
  have hhp := res_h_periodic hT hg hgp hpp hres hE
  constructor
  · rintro ⟨m, hper, hm⟩
    have h1 := res_form hpc hE hEpos hm T
    have h2 : m T = m 0 := by have := hper 0; simpa using this
    have h3 : E T = E 0 := by have := hEp 0; simpa using this
    rw [h2, h3, res_int_h] at h1
    have hE0 := (hEpos 0).ne'
    have h4 : E 0 * (-(n / 2) * ∫ t in (0 : ℝ)..T, p t / E t) = 0 := by
      field_simp at h1 ⊢
      linarith
    rcases mul_eq_zero.1 h4 with h | h
    · exact absurd h hE0
    · rcases mul_eq_zero.1 h with h | h
      · exact absurd (by linarith : n = 0) hn
      · exact h
  · intro hI
    set J : ℝ → ℝ := fun s => ∫ t in (0 : ℝ)..s, -(n / 2) * p t / E t with hJ
    have hJd : ∀ s, HasDerivAt J (-(n / 2) * p s / E s) s := fun s =>
      (hhc.integral_hasStrictDerivAt 0 s).hasDerivAt
    refine ⟨fun s => E s * (1 + J s), ?_, ?_⟩
    · intro s
      have h1 : J (s + T) = J s + ∫ t in (0 : ℝ)..T, -(n / 2) * p t / E t := by
        have h2 : ∫ t in s..s + T, -(n / 2) * p t / E t = ∫ t in (0 : ℝ)..T, -(n / 2) * p t / E t := by
          have := hhp.intervalIntegral_add_eq s 0
          simpa using this
        have h3 := intervalIntegral.integral_add_adjacent_intervals
          (hhc.intervalIntegrable (μ := volume) 0 s) (hhc.intervalIntegrable (μ := volume) s (s + T))
        simp only [hJ]
        rw [← h3, h2]
      rw [res_int_h, hI, mul_zero, add_zero] at h1
      simp only [h1, hEp s]
    · intro s
      have := (hE s).mul ((hasDerivAt_const s (1 : ℝ)).add (hJd s))
      convert this using 1
      have := (hEpos s).ne'
      simp only [Pi.add_apply]
      field_simp
      ring
theorem wrong_resonant_linear {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) (hI : ∫ t in (0 : ℝ)..T, p t / E t ≠ 0) : ¬ (∃ c : ℝ, c ≠ 0 ∧ ∀ m : ℝ → ℝ, (∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) →
      ∃ C : ℝ, ∀ s, |m s - c * s * E s| ≤ C) := by
  have hhc := res_h_continuous (n := n) (g := g) hpc hE hEpos
  have hhp := res_h_periodic hT hg hgp hpp hres hE
  obtain ⟨Bh, hBh⟩ := Pf_bounded hT hhc hhp
  obtain ⟨e₀, e₁, he₀, he⟩ := res_E_bounds hT hg hgp hres hE hEpos
  have hc0 : mean T (fun t => -(n / 2) * p t / E t) ≠ 0 := by
    unfold mean
    rw [res_int_h]
    have : -(n / 2) * (∫ t in (0 : ℝ)..T, p t / E t) ≠ 0 :=
      mul_ne_zero (by intro h; apply hn; linarith) hI
    exact div_ne_zero this hT.ne'
  refine ⟨mean T (fun t => -(n / 2) * p t / E t), hc0, fun m hm => ?_⟩
  refine ⟨e₁ * (|m 0 / E 0| + Bh), fun s => ?_⟩
  have h1 := res_form hpc hE hEpos hm s
  have h2 : m s - mean T (fun t => -(n / 2) * p t / E t) * s * E s =
      E s * (m 0 / E 0 + Pf T (fun t => -(n / 2) * p t / E t) s) := by
    rw [h1]
    unfold Pf Phi
    ring
  rw [h2, abs_mul, abs_of_pos (hEpos s)]
  have h3 : |m 0 / E 0 + Pf T (fun t => -(n / 2) * p t / E t) s| ≤ |m 0 / E 0| + Bh :=
    (abs_add_le _ _).trans (by linarith [hBh s])
  have h4 : 0 ≤ |m 0 / E 0| + Bh := le_trans (abs_nonneg _) h3
  calc E s * |m 0 / E 0 + Pf T (fun t => -(n / 2) * p t / E t) s|
      ≤ E s * (|m 0 / E 0| + Bh) := mul_le_mul_of_nonneg_left h3 (hEpos s).le
    _ ≤ e₁ * (|m 0 / E 0| + Bh) := mul_le_mul_of_nonneg_right (he s).2 h4
theorem wrong_resonant_unbounded {T n : ℝ} {g p E : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) (hI : ∫ t in (0 : ℝ)..T, p t / E t ≠ 0) {m : ℝ → ℝ}
    (hm : ∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) : ¬ (Tendsto (fun s => |m s|) atTop atTop) := by
  obtain ⟨c, hc, hlin⟩ := resonant_linear hT hg hgp hpc hpp hn hres hE hEpos hI
  obtain ⟨C, hC⟩ := hlin m hm
  obtain ⟨e₀, e₁, he₀, he⟩ := res_E_bounds hT hg hgp hres hE hEpos
  have hlim : Tendsto (fun s : ℝ => |c| * e₀ * s - C) atTop atTop :=
    tendsto_atTop_add_const_right _ _ (tendsto_id.const_mul_atTop (by positivity))
  refine tendsto_atTop_mono' atTop ?_ hlim
  filter_upwards [eventually_ge_atTop 0] with s hs
  have h1 := hC s
  have h2 : |c * s * E s| ≤ |m s| + C := by
    have := abs_sub_abs_le_abs_sub (c * s * E s) (m s)
    rw [abs_sub_comm] at this
    linarith
  have h3 : |c * s * E s| = |c| * s * E s := by
    rw [abs_mul, abs_mul, abs_of_nonneg hs, abs_of_pos (hEpos s)]
  have h4 : |c| * e₀ * s ≤ |c| * s * E s := by
    have := (he s).1
    nlinarith [mul_nonneg (abs_nonneg c) hs]
  linarith
theorem wrong_resonant_log {T n κ c₁ c₂ : ℝ} {g p E K : ℝ → ℝ} (hT : 0 < T) (hg : Continuous g)
    (hgp : Function.Periodic g T) (hpc : Continuous p) (hpp : Function.Periodic p T) (hn : n ≠ 0)
    (hres : n / 2 - 1 + mean T g = 0) (hE : ∀ s, HasDerivAt E ((1 - g s - n / 2) * E s) s)
    (hEpos : ∀ s, 0 < E s) (hI : ∫ t in (0 : ℝ)..T, p t / E t ≠ 0) (hκ : 0 < κ) (hc₁ : 0 < c₁)
    (hK : ∀ s, 0 ≤ s → c₁ * Real.exp (κ * s) ≤ K s ∧ K s ≤ c₂ * Real.exp (κ * s)) : ¬ (∃ α β : ℝ, 0 < α ∧ 0 < β ∧ ∀ m : ℝ → ℝ,
      (∀ s, HasDerivAt m ((1 - g s - n / 2) * m s - n / 2 * p s) s) →
      ∃ C : ℝ, ∀ s, 0 ≤ s → α * Real.log (K s) - C ≤ |m s| ∧ |m s| ≤ β * Real.log (K s) + C) := by
  obtain ⟨c, hc, hlin⟩ := resonant_linear hT hg hgp hpc hpp hn hres hE hEpos hI
  obtain ⟨e₀, e₁, he₀, he⟩ := res_E_bounds hT hg hgp hres hE hEpos
  have hcpos : 0 < |c| := abs_pos.2 hc
  refine ⟨|c| * e₀ / κ, |c| * e₁ / κ, by positivity,
    by have := (he 0).1.trans (he 0).2; have : 0 < e₁ := lt_of_lt_of_le he₀ this; positivity, fun m hm => ?_⟩
  obtain ⟨C, hC⟩ := hlin m hm
  have he1 : 0 < e₁ := lt_of_lt_of_le he₀ ((he 0).1.trans (he 0).2)
  refine ⟨C + |c| * e₁ / κ * |Real.log c₁| + |c| * e₀ / κ * |Real.log c₂|, fun s hs => ?_⟩
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hK s hs).1
  have hlo : Real.log c₁ + κ * s ≤ Real.log (K s) := by
    have := Real.log_le_log (by positivity) (hK s hs).1
    rwa [Real.log_mul hc₁.ne' (Real.exp_pos _).ne', Real.log_exp] at this
  have hhi : Real.log (K s) ≤ Real.log c₂ + κ * s := by
    have hc₂ : 0 < c₂ := by
      have := (hK s hs); nlinarith [Real.exp_pos (κ * s), mul_pos hc₁ (Real.exp_pos (κ * s))]
    have := Real.log_le_log hKpos (hK s hs).2
    rwa [Real.log_mul hc₂.ne' (Real.exp_pos _).ne', Real.log_exp] at this
  have h1 := hC s
  have h3 : |c * s * E s| = |c| * s * E s := by
    rw [abs_mul, abs_mul, abs_of_nonneg hs, abs_of_pos (hEpos s)]
  have hEs := he s
  have ha1 : |c| * e₀ * s ≤ |m s| + C := by
    have := abs_sub_abs_le_abs_sub (c * s * E s) (m s)
    rw [abs_sub_comm] at this
    nlinarith [mul_nonneg (abs_nonneg c) hs]
  have hb1 : |m s| ≤ |c| * e₁ * s + C := by
    have := abs_sub_abs_le_abs_sub (m s) (c * s * E s)
    nlinarith [mul_nonneg (abs_nonneg c) hs]
  have hs1 : s ≤ (Real.log (K s) - Real.log c₁) / κ := by
    rw [le_div_iff₀ hκ]; linarith
  have hs2 : (Real.log (K s) - Real.log c₂) / κ ≤ s := by
    rw [div_le_iff₀ hκ]; linarith
  have e1 : |c| * e₁ * s ≤ |c| * e₁ * ((Real.log (K s) - Real.log c₁) / κ) :=
    mul_le_mul_of_nonneg_left hs1 (by positivity)
  have e0 : |c| * e₀ * ((Real.log (K s) - Real.log c₂) / κ) ≤ |c| * e₀ * s :=
    mul_le_mul_of_nonneg_left hs2 (by positivity)
  have q1 : |c| * e₁ * ((Real.log (K s) - Real.log c₁) / κ) =
      |c| * e₁ / κ * Real.log (K s) - |c| * e₁ / κ * Real.log c₁ := by ring
  have q0 : |c| * e₀ * ((Real.log (K s) - Real.log c₂) / κ) =
      |c| * e₀ / κ * Real.log (K s) - |c| * e₀ / κ * Real.log c₂ := by ring
  have r1 : |c| * e₁ / κ * Real.log c₁ ≥ -(|c| * e₁ / κ * |Real.log c₁|) := by
    have := neg_abs_le (Real.log c₁)
    nlinarith [mul_le_mul_of_nonneg_left this (by positivity : 0 ≤ |c| * e₁ / κ)]
  have r0 : |c| * e₀ / κ * Real.log c₂ ≤ |c| * e₀ / κ * |Real.log c₂| :=
    mul_le_mul_of_nonneg_left (le_abs_self _) (by positivity)
  have n1 : 0 ≤ |c| * e₁ / κ * |Real.log c₁| := by positivity
  have n0 : 0 ≤ |c| * e₀ / κ * |Real.log c₂| := by positivity
  constructor
  · linarith
  · linarith
end
end DSS.HorizonResonant

-- HorizonRate
namespace DSS.HorizonRate
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed
noncomputable section
theorem wrong_Eint_pos (a : ℝ → ℝ) (s : ℝ) : ¬ (0 < Eint a s) := Real.exp_pos _
theorem wrong_Eint_zero (a : ℝ → ℝ) : ¬ (Eint a 0 = 1) := by simp [Eint]
theorem wrong_Eint_hasDerivAt {a : ℝ → ℝ} (ha : Continuous a) (s : ℝ) : ¬ (HasDerivAt (Eint a) (a s * Eint a s) s) := by
  have := ((ha.integral_hasStrictDerivAt 0 s).hasDerivAt).exp
  show HasDerivAt (fun x => Real.exp (∫ t in (0 : ℝ)..x, a t)) _ s
  convert this using 1
  simp [Eint, mul_comm]
theorem wrong_Eint_continuous {a : ℝ → ℝ} (ha : Continuous a) : ¬ (Continuous (Eint a)) :=
  continuous_iff_continuousAt.2 fun s => (Eint_hasDerivAt ha s).continuousAt
theorem wrong_var_const {a f w : ℝ → ℝ} (ha : Continuous a) (hf : Continuous f)
    (hw : ∀ s, 0 ≤ s → HasDerivWithinAt w (a s * w s + f s) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) : ¬ (w s = Eint a s * (w 0 + ∫ t in (0 : ℝ)..s, f t / Eint a t)) := by
  have hEc := Eint_continuous ha
  have hc : Continuous fun t => f t / Eint a t := hf.div hEc (fun t => (Eint_pos a t).ne')
  have hJ : ∀ s, HasDerivAt (fun s => ∫ t in (0 : ℝ)..s, f t / Eint a t) (f s / Eint a s) s := fun s =>
    (hc.integral_hasStrictDerivAt 0 s).hasDerivAt
  set h : ℝ → ℝ := fun s => w s / Eint a s - ∫ t in (0 : ℝ)..s, f t / Eint a t with hh
  have hd : ∀ x ∈ Ico 0 s, HasDerivWithinAt h 0 (Ici x) x := by
    intro x hx
    have h1 := ((hw x hx.1).mono (Ici_subset_Ici.2 hx.1)).div
      ((Eint_hasDerivAt ha x).hasDerivWithinAt (s := Ici x)) (Eint_pos a x).ne'
    have h2 := h1.sub ((hJ x).hasDerivWithinAt (s := Ici x))
    convert h2 using 1
    have := (Eint_pos a x).ne'
    field_simp
    ring
  have hcont : ContinuousOn h (Icc 0 s) := by
    intro x hx
    have h1 := (hw x hx.1).continuousWithinAt.mono (fun z (hz : z ∈ Icc (0 : ℝ) s) => (hz.1 : (0 : ℝ) ≤ z))
    have h2 := h1.div hEc.continuousWithinAt (Eint_pos a x).ne'
    exact h2.sub (hJ x).continuousAt.continuousWithinAt
  have := constant_of_has_deriv_right_zero hcont hd s ⟨hs, le_rfl⟩
  simp only [hh, intervalIntegral.integral_same, Eint_zero, div_one, sub_zero] at this
  have h3 := (Eint_pos a s).ne'
  field_simp at this ⊢
  linarith
theorem wrong_exp_int_le {R η : ℝ} (hR : 0 ≤ R) (hη : 0 < η) (s b : ℝ) : ¬ (∫ t in s..b, R * Real.exp (-η * t) ≤ R / η * Real.exp (-η * s)) := by
  have hd : ∀ t ∈ uIcc s b, HasDerivAt (fun t => -(R / η) * Real.exp (-η * t)) (R * Real.exp (-η * t)) t := by
    intro t _
    have h1 : HasDerivAt (fun t : ℝ => -η * t) (-η) t := by simpa using (hasDerivAt_id t).const_mul (-η)
    have h2 := h1.exp.const_mul (-(R / η))
    convert h2 using 1
    field_simp
  rw [integral_eq_sub_of_hasDerivAt hd
    ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)]
  have : 0 ≤ R / η * Real.exp (-η * b) := by positivity
  nlinarith
theorem wrong_grow_of_g_le {g K : ℝ → ℝ} {a : ℝ} (hg : Continuous g)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hga : ∀ s, 0 ≤ s → g s ≤ 1 - a) : ¬ (∀ s, 0 ≤ s → K 0 * Real.exp (a * s) ≤ K s) := by
  intro s hs
  have h := ode_half (a := fun s => 1 - g s) (by fun_prop) (fun s hs => by rw [mul_comm]; exact hK s hs) hs
  rw [h]
  refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) hK0.le
  have : ∫ t in (0 : ℝ)..s, a ≤ ∫ t in (0 : ℝ)..s, (1 - g t) :=
    intervalIntegral.integral_mono_on hs intervalIntegrable_const
      ((by fun_prop : Continuous fun t => 1 - g t).intervalIntegrable _ _) (fun t ht => by linarith [hga t ht.1])
  simpa [mul_comm] using this
theorem wrong_delta_bound {γ g K : ℝ → ℝ} {C c a : ℝ} (hc : 0 < c)
    (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) : ¬ (∀ s, 0 ≤ s → |g s - γ s| ≤ C / c * Real.exp (-a * s)) := by
  intro s hs
  have hK : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC : 0 ≤ C := by
    by_contra hneg
    push Not at hneg
    have h1 := (abs_nonneg _).trans (hrate 0 le_rfl)
    have h2 : C / K 0 < 0 := div_neg_of_neg_of_pos hneg (hK 0 le_rfl)
    linarith
  have h1 := hrate s hs
  have h2 : C / K s ≤ C / (c * Real.exp (a * s)) :=
    div_le_div_of_nonneg_left hC (by positivity) (hgrow s hs)
  have h3 : C / (c * Real.exp (a * s)) = C / c * Real.exp (-a * s) := by
    rw [neg_mul, Real.exp_neg]; field_simp
  linarith
theorem wrong_delta_integrable {γ g K : ℝ → ℝ} {C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ) (hc : 0 < c)
    (ha : 0 < a) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) : ¬ (IntegrableOn (fun s => g s - γ s) (Ici 0)) := by
  have hb := delta_bound hc hgrow hrate
  have hint : IntegrableOn (fun s => C / c * Real.exp ((-a) * s)) (Ioi 0) :=
    (integrableOn_exp_mul_Ioi (by linarith) 0).const_mul _
  rw [← integrableOn_Ici_iff_integrableOn_Ioi] at hint
  refine Integrable.mono' hint (hg.sub hγ).aestronglyMeasurable ?_
  refine (ae_restrict_iff' measurableSet_Ici).2 (Filter.Eventually.of_forall fun s hs => ?_)
  rw [Real.norm_eq_abs]
  exact hb s hs
theorem wrong_delta_int_le {γ g K : ℝ → ℝ} {C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ) (hc : 0 < c)
    (ha : 0 < a) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) {s : ℝ} (hs : 0 ≤ s) : ¬ (|∫ t in (0 : ℝ)..s, (g t - γ t)| ≤ C / (c * a)) := by
  have hb := delta_bound hc hgrow hrate
  have hC : 0 ≤ C := by
    by_contra hneg
    push Not at hneg
    have hK0 : 0 < K 0 := lt_of_lt_of_le (by positivity) (hgrow 0 le_rfl)
    have h1 := (abs_nonneg _).trans (hrate 0 le_rfl)
    have h2 : C / K 0 < 0 := div_neg_of_neg_of_pos hneg hK0
    linarith
  have h1 : |∫ t in (0 : ℝ)..s, (g t - γ t)| ≤ ∫ t in (0 : ℝ)..s, |g t - γ t| :=
    intervalIntegral.abs_integral_le_integral_abs hs
  have h2 : ∫ t in (0 : ℝ)..s, |g t - γ t| ≤ ∫ t in (0 : ℝ)..s, C / c * Real.exp (-a * t) :=
    intervalIntegral.integral_mono_on hs ((hg.sub hγ).abs.intervalIntegrable _ _)
      ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
      (fun t ht => hb t ht.1)
  have h4 : C / c / a * Real.exp (-a * 0) = C / (c * a) := by
    rw [mul_zero, Real.exp_zero, mul_one, div_div]
  have h5 := exp_int_le (R := C / c) (η := a) (by positivity) ha 0 s
  rw [h4] at h5
  exact h1.trans (h2.trans h5)
theorem wrong_int_c_sub_rate {T : ℝ} {γ g : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ) (c s : ℝ) : ¬ (∫ t in (0 : ℝ)..s, (c - g t) =
      (c - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) := by
  have h1 : ∫ t in (0 : ℝ)..s, (c - g t) =
      (∫ t in (0 : ℝ)..s, (c - γ t)) - ∫ t in (0 : ℝ)..s, (g t - γ t) := by
    rw [← intervalIntegral.integral_sub ((by fun_prop : Continuous fun t => c - γ t).intervalIntegrable _ _)
      ((by fun_prop : Continuous fun t => g t - γ t).intervalIntegrable _ _)]
    exact intervalIntegral.integral_congr (fun t _ => by ring)
  rw [h1, integral_c_sub hγ]
  unfold Pf; ring
theorem wrong_K_form_rate {T : ℝ} {γ g K : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) : ¬ (K s = K 0 * Real.exp ((1 - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t))) := by
  have h := ode_half (a := fun s => 1 - g s) (by fun_prop) (fun s hs => by rw [mul_comm]; exact hK s hs) hs
  rw [h, int_c_sub_rate (T := T) hg hγ]
theorem wrong_rate_K_bounds {T : ℝ} {γ g K : ℝ → ℝ} {B C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ)
    (hc : 0 < c) (ha : 0 < a) (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s)
    (hK0 : 0 < K 0) (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) {s : ℝ} (hs : 0 ≤ s) : ¬ (K 0 * Real.exp (-(B + C / (c * a))) * Real.exp ((1 - mean T γ) * s) ≤ K s ∧
      K s ≤ K 0 * Real.exp (B + C / (c * a)) * Real.exp ((1 - mean T γ) * s)) := by
  have h1 := abs_le.1 (hB s)
  have h2 := abs_le.1 (delta_int_le hg hγ hc ha hgrow hrate hs)
  have hf := K_form_rate (T := T) hg hγ hK hs
  have hexp : Real.exp ((1 - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) =
      Real.exp ((1 - mean T γ) * s) * Real.exp (-Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) := by
    rw [← Real.exp_add]; congr 1; ring
  have e0 := Real.exp_pos ((1 - mean T γ) * s)
  rw [hf, hexp]
  constructor
  · have : Real.exp (-(B + C / (c * a))) ≤ Real.exp (-Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) :=
      Real.exp_le_exp.2 (by linarith)
    nlinarith [mul_le_mul_of_nonneg_left this (mul_pos hK0 e0).le]
  · have : Real.exp (-Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t)) ≤ Real.exp (B + C / (c * a)) :=
      Real.exp_le_exp.2 (by linarith)
    nlinarith [mul_le_mul_of_nonneg_left this (mul_pos hK0 e0).le]
theorem wrong_Eint_form {T n : ℝ} {γ g : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ) (s : ℝ) : ¬ (Eint (fun t => 1 - g t - n / 2) s =
      Real.exp ((1 - n / 2 - mean T γ) * s - Pf T γ s - ∫ t in (0 : ℝ)..s, (g t - γ t))) := by
  unfold Eint
  have := int_c_sub_rate (T := T) hg hγ (1 - n / 2) s
  have e : ∫ t in (0 : ℝ)..s, (1 - g t - n / 2) = ∫ t in (0 : ℝ)..s, ((1 - n / 2) - g t) :=
    intervalIntegral.integral_congr (fun t _ => by ring)
  rw [e, this]
theorem wrong_E_K_eps {T n : ℝ} {γ g K : ℝ → ℝ} (hg : Continuous g) (hγ : Continuous γ) (hx : mean T γ < 1)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0) {s : ℝ} (hs : 0 ≤ s) : ¬ (Eint (fun t => 1 - g t - n / 2) s * K s ^ eps n (mean T γ) =
      K 0 ^ eps n (mean T γ) *
        Real.exp (-(1 + eps n (mean T γ)) * (Pf T γ s + ∫ t in (0 : ℝ)..s, (g t - γ t)))) := by
  rw [Eint_form (T := T) hg hγ, K_form_rate (T := T) hg hγ hK hs,
    Real.mul_rpow hK0.le (Real.exp_pos _).le, ← Real.exp_mul]
  have h := lam_eq (n := n) (δ := eps n (mean T γ)) hx
  have hz : eps n (mean T γ) - eps n (mean T γ) = 0 := sub_self _
  rw [hz, mul_zero] at h
  set P := Pf T γ s
  set I := ∫ t in (0 : ℝ)..s, (g t - γ t)
  have : Real.exp ((1 - n / 2 - mean T γ) * s - P - I) * (K 0 ^ eps n (mean T γ) *
      Real.exp (((1 - mean T γ) * s - P - I) * eps n (mean T γ))) =
      K 0 ^ eps n (mean T γ) * (Real.exp ((1 - n / 2 - mean T γ) * s - P - I) *
      Real.exp (((1 - mean T γ) * s - P - I) * eps n (mean T γ))) := by ring
  rw [this, ← Real.exp_add]
  congr 2
  linear_combination s * h
theorem wrong_Elo_pos {K0 : ℝ} (ε M : ℝ) (hK0 : 0 < K0) : ¬ (0 < Elo K0 ε M) := by
  unfold Elo; positivity
theorem wrong_Elo_le_Ehi {K0 : ℝ} (ε : ℝ) {M : ℝ} (hK0 : 0 < K0) (hM : 0 ≤ M) : ¬ (Elo K0 ε M ≤ Ehi K0 ε M) := by
  unfold Elo Ehi
  have : 0 < K0 ^ ε := Real.rpow_pos_of_pos hK0 _
  exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by nlinarith [abs_nonneg (1 + ε)])) this.le
theorem wrong_E_K_bounds {T n : ℝ} {γ g K : ℝ → ℝ} {B C c a : ℝ} (hg : Continuous g) (hγ : Continuous γ)
    (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) {s : ℝ} (hs : 0 ≤ s) : ¬ (Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) ≤ Eg n g s * K s ^ eps n (mean T γ) ∧
      Eg n g s * K s ^ eps n (mean T γ) ≤ Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a))) := by
  have h1 := (abs_add_le (Pf T γ s) (∫ t in (0 : ℝ)..s, (g t - γ t))).trans
    (add_le_add (hB s) (delta_int_le hg hγ hc ha hgrow hrate hs))
  have h2 : |-(1 + eps n (mean T γ)) * (Pf T γ s + ∫ t in (0 : ℝ)..s, (g t - γ t))| ≤
      |1 + eps n (mean T γ)| * (B + C / (c * a)) := by
    rw [abs_mul, abs_neg]
    exact mul_le_mul_of_nonneg_left h1 (abs_nonneg _)
  have h3 := abs_le.1 h2
  unfold Eg Elo Ehi
  rw [E_K_eps hg hγ hx hK hK0 hs]
  have hp : 0 < K 0 ^ eps n (mean T γ) := Real.rpow_pos_of_pos hK0 _
  exact ⟨mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hp.le,
    mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (by linarith)) hp.le⟩
theorem wrong_forced_tail {a f w : ℝ → ℝ} {R η : ℝ} (ha : Continuous a) (hf : Continuous f) (hR : 0 ≤ R)
    (hη : 0 < η) (hw : ∀ s, 0 ≤ s → HasDerivWithinAt w (a s * w s + f s) (Ici 0) s)
    (hF : ∀ s, 0 ≤ s → |f s / Eint a s| ≤ R * Real.exp (-η * s)) : ¬ (∃ A : ℝ, Tendsto (fun s => w s / Eint a s) atTop (𝓝 A) ∧
      (∀ s, 0 ≤ s → |w s / Eint a s - A| ≤ R / η * Real.exp (-η * s)) ∧ |A| ≤ |w 0| + R / η) := by
  have hEc := Eint_continuous ha
  have hc : Continuous fun t => f t / Eint a t := hf.div hEc (fun t => (Eint_pos a t).ne')
  have hint : IntegrableOn (fun t => f t / Eint a t) (Ioi 0) := by
    have h1 : IntegrableOn (fun t => R * Real.exp ((-η) * t)) (Ioi 0) :=
      (integrableOn_exp_mul_Ioi (by linarith) 0).const_mul _
    refine Integrable.mono' h1 hc.aestronglyMeasurable ?_
    refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun s hs => ?_)
    rw [Real.norm_eq_abs]
    exact hF s (le_of_lt hs)
  have hu : ∀ s, 0 ≤ s → w s / Eint a s = w 0 + ∫ t in (0 : ℝ)..s, f t / Eint a t := by
    intro s hs
    have := var_const ha hf hw hs
    have h3 := (Eint_pos a s).ne'
    rw [this]; field_simp
  have hlim : Tendsto (fun s => w s / Eint a s) atTop (𝓝 (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t)) := by
    have := (intervalIntegral_tendsto_integral_Ioi (μ := volume) 0 hint tendsto_id).const_add (w 0)
    refine this.congr' ?_
    filter_upwards [eventually_ge_atTop 0] with s hs
    rw [hu s hs]; rfl
  refine ⟨w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t, hlim, fun s hs => ?_, ?_⟩
  · have hev : ∀ᶠ b in atTop, |w b / Eint a b - w s / Eint a s| ≤ R / η * Real.exp (-η * s) := by
      filter_upwards [eventually_ge_atTop s] with b hb
      have hb0 : 0 ≤ b := hs.trans hb
      rw [hu b hb0, hu s hs]
      have h1 : (w 0 + ∫ t in (0 : ℝ)..b, f t / Eint a t) - (w 0 + ∫ t in (0 : ℝ)..s, f t / Eint a t) =
          ∫ t in s..b, f t / Eint a t := by
        rw [← intervalIntegral.integral_add_adjacent_intervals (hc.intervalIntegrable (μ := volume) 0 s)
          (hc.intervalIntegrable (μ := volume) s b)]
        ring
      rw [h1]
      refine (intervalIntegral.abs_integral_le_integral_abs hb).trans
        ((intervalIntegral.integral_mono_on hb (hc.abs.intervalIntegrable _ _)
          ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
          (fun t ht => hF t (hs.trans ht.1))).trans (exp_int_le hR hη s b))
    have hc2 : Tendsto (fun b => |w b / Eint a b - w s / Eint a s|) atTop
        (𝓝 |(w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) - w s / Eint a s|) :=
      (hlim.sub_const _).abs
    have := le_of_tendsto hc2 hev
    rwa [abs_sub_comm] at this
  · have h0 : |w 0 / Eint a 0 - (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t)| ≤ R / η * Real.exp (-η * 0) := by
      have hev : ∀ᶠ b in atTop, |w b / Eint a b - w 0 / Eint a 0| ≤ R / η * Real.exp (-η * 0) := by
        filter_upwards [eventually_ge_atTop 0] with b hb
        rw [hu b hb, hu 0 le_rfl]
        have h1 : (w 0 + ∫ t in (0 : ℝ)..b, f t / Eint a t) - (w 0 + ∫ t in (0 : ℝ)..0, f t / Eint a t) =
            ∫ t in (0 : ℝ)..b, f t / Eint a t := by simp
        rw [h1]
        exact (intervalIntegral.abs_integral_le_integral_abs hb).trans
          ((intervalIntegral.integral_mono_on hb (hc.abs.intervalIntegrable _ _)
            ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
            (fun t ht => hF t ht.1)).trans (exp_int_le hR hη 0 b))
      have hc2 : Tendsto (fun b => |w b / Eint a b - w 0 / Eint a 0|) atTop
          (𝓝 |(w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) - w 0 / Eint a 0|) := (hlim.sub_const _).abs
      have := le_of_tendsto hc2 hev
      rwa [abs_sub_comm] at this
    rw [Eint_zero, div_one, mul_zero, Real.exp_zero, mul_one] at h0
    have h4 := abs_sub_abs_le_abs_sub (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) (w 0)
    rw [abs_sub_comm] at h0
    have h5 : |w 0 - (w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t)| = |(w 0 + ∫ t in Ioi (0 : ℝ), f t / Eint a t) - w 0| :=
      abs_sub_comm _ _
    linarith
theorem wrong_tail_F_bound {E K f : ℝ → ℝ} {Cf c a ε El : ℝ} (hc : 0 < c) (hε : ε < 1)
    (hEl : 0 < El) (hCf : 0 ≤ Cf) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hE : ∀ s, 0 ≤ s → 0 < E s ∧ El ≤ E s * K s ^ ε) (hf : ∀ s, 0 ≤ s → |f s| ≤ Cf / K s) : ¬ (∀ s, 0 ≤ s → |f s / E s| ≤ Cf / (El * c ^ (1 - ε)) * Real.exp (-((1 - ε) * a) * s)) := by
  intro s hs
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hEpos := (hE s hs).1
  have hq : 0 < 1 - ε := by linarith
  have h1 : K s ^ ε * K s ^ (1 - ε) = K s := by
    rw [← Real.rpow_add hKpos]; simp
  have h2 : (c * Real.exp (a * s)) ^ (1 - ε) ≤ K s ^ (1 - ε) :=
    Real.rpow_le_rpow (by positivity) (hgrow s hs) hq.le
  have h3 : El * (c * Real.exp (a * s)) ^ (1 - ε) ≤ K s * E s := by
    have := mul_le_mul (hE s hs).2 h2 (by positivity) (by have := (hE s hs).2; positivity)
    calc El * (c * Real.exp (a * s)) ^ (1 - ε) ≤ E s * K s ^ ε * K s ^ (1 - ε) := this
      _ = K s * E s := by rw [mul_assoc, h1]; ring
  have h4 : (c * Real.exp (a * s)) ^ (1 - ε) = c ^ (1 - ε) * Real.exp ((1 - ε) * a * s) := by
    rw [Real.mul_rpow hc.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have hcq : 0 < c ^ (1 - ε) := Real.rpow_pos_of_pos hc _
  have hden : 0 < El * (c ^ (1 - ε) * Real.exp ((1 - ε) * a * s)) := by positivity
  rw [abs_div, abs_of_pos hEpos, div_le_iff₀ hEpos]
  have h5 : |f s| ≤ Cf / K s := hf s hs
  rw [h4] at h3
  have e : Cf / (El * c ^ (1 - ε)) * Real.exp (-((1 - ε) * a) * s) * E s =
      Cf * E s / (El * (c ^ (1 - ε) * Real.exp ((1 - ε) * a * s))) := by
    rw [neg_mul, Real.exp_neg]; field_simp
  rw [e]
  refine h5.trans ?_
  rw [div_le_div_iff₀ hKpos hden]
  nlinarith [mul_le_mul_of_nonneg_left h3 hCf]
theorem wrong_rate_C_nonneg {γ g K : ℝ → ℝ} {C c a : ℝ} (hc : 0 < c)
    (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) : ¬ (0 ≤ C) := by
  by_contra hneg
  push Not at hneg
  have hK0 : 0 < K 0 := lt_of_lt_of_le (by positivity) (hgrow 0 le_rfl)
  have h1 := (abs_nonneg _).trans (hrate 0 le_rfl)
  have h2 : C / K 0 < 0 := div_neg_of_neg_of_pos hneg hK0
  linarith
theorem wrong_w_deriv {n : ℝ} {γ pP g p m mP : ℝ → ℝ}
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) : ¬ (∀ s, 0 ≤ s → HasDerivWithinAt (fun s => m s - mP s)
      ((1 - g s - n / 2) * (m s - mP s) + (-(g s - γ s) * mP s - n / 2 * (p s - pP s))) (Ici 0) s) := by
  intro s hs
  have := (hm s hs).sub (hmP s).hasDerivWithinAt
  convert this using 1
  ring
theorem wrong_w_f_bound {n C Bm : ℝ} {γ pP g p K mP : ℝ → ℝ}
    (hBm : ∀ s, |mP s| ≤ Bm) (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s)
    (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s) : ¬ (∀ s, 0 ≤ s → |-(g s - γ s) * mP s - n / 2 * (p s - pP s)| ≤ (Bm + |n| / 2) * C / K s) := by
  intro s hs
  have h1 : |(g s - γ s) * mP s| ≤ C / K s * Bm := by
    rw [abs_mul]
    exact mul_le_mul (hrate s hs) (hBm s) (abs_nonneg _) ((abs_nonneg _).trans (hrate s hs))
  have h2 : |n / 2 * (p s - pP s)| ≤ |n| / 2 * (C / K s) := by
    rw [abs_mul, abs_div, abs_two]
    exact mul_le_mul_of_nonneg_left (hratep s hs) (by positivity)
  have h3 : |-(g s - γ s) * mP s - n / 2 * (p s - pP s)| ≤ |(g s - γ s) * mP s| + |n / 2 * (p s - pP s)| := by
    rw [neg_mul]
    have := abs_sub (-((g s - γ s) * mP s)) (n / 2 * (p s - pP s))
    rwa [abs_neg] at this
  have h4 : (Bm + |n| / 2) * C / K s = C / K s * Bm + |n| / 2 * (C / K s) := by ring
  linarith
theorem wrong_two_sided_of_close {E K y : ℝ → ℝ} {A El Eh ε : ℝ} {s : ℝ} (hEpos : 0 < E s) (hEl : 0 ≤ El)
    (hE : El ≤ E s * K s ^ ε ∧ E s * K s ^ ε ≤ Eh) (hclose : |y s / E s - A| ≤ |A| / 2) : ¬ (|A| / 2 * El ≤ |y s| * K s ^ ε ∧ |y s| * K s ^ ε ≤ 3 / 2 * |A| * Eh) := by
  have h1 : |y s| = |y s / E s| * E s := by
    rw [abs_div, abs_of_pos hEpos]; field_simp
  have h2 : |A| / 2 ≤ |y s / E s| := by
    have := abs_sub_abs_le_abs_sub A (y s / E s)
    rw [abs_sub_comm] at this
    linarith
  have h3 : |y s / E s| ≤ 3 / 2 * |A| := by
    have := abs_sub_abs_le_abs_sub (y s / E s) A
    linarith
  have h4 : |y s| * K s ^ ε = |y s / E s| * (E s * K s ^ ε) := by rw [h1]; ring
  rw [h4]
  have hEK : 0 ≤ E s * K s ^ ε := hEl.trans hE.1
  have hy : 0 ≤ |y s / E s| := abs_nonneg _
  constructor
  · exact mul_le_mul h2 hE.1 hEl hy
  · exact mul_le_mul h3 hE.2 hEK (by linarith [abs_nonneg A])
theorem wrong_exp_tendsto_zero {η : ℝ} (hη : 0 < η) : ¬ (Tendsto (fun s : ℝ => Real.exp (-η * s)) atTop (𝓝 0)) := by
  have := Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop hη)
  simpa [Function.comp_def, neg_mul] using this
theorem wrong_exp_small {R η r : ℝ} (hη : 0 < η) (hr : 0 < r) : ¬ (∃ S : ℝ, ∀ s, S ≤ s → R * Real.exp (-η * s) ≤ r) := by
  have h := (exp_tendsto_zero hη).const_mul R
  rw [mul_zero] at h
  obtain ⟨S, hS⟩ := eventually_atTop.1 (h.eventually (gt_mem_nhds hr))
  exact ⟨S, fun s hs => (hS s hs).le⟩
theorem wrong_w_limit {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 1) : ¬ (∃ A : ℝ, Tendsto (fun s => (m s - mP s) / Eg n g s) atTop (𝓝 A) ∧
      (∀ s, 0 ≤ s → |(m s - mP s) / Eg n g s - A| ≤
        tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) *
          Real.exp (-((1 - eps n (mean T γ)) * a) * s)) ∧
      |A| ≤ |m 0 - mP 0| + tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) ∧
      (∀ s, 0 ≤ s → tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) *
          Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ |A| / 2 →
        |A| / 2 * Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) ≤ |m s - mP s| * K s ^ eps n (mean T γ) ∧
          |m s - mP s| * K s ^ eps n (mean T γ) ≤ 3 / 2 * |A| * Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)))) := by
  have hKpos : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hmPc : Continuous mP := continuous_iff_continuousAt.2 fun s => (hmP s).continuousAt
  have hEl := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0
  have hq : 0 < 1 - eps n (mean T γ) := by linarith
  have hfc : Continuous fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s) := by fun_prop
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hF := tail_F_bound (E := Eint fun t => 1 - g t - n / 2) (K := K)
    (f := fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s))
    (Cf := (Bm + |n| / 2) * C) hc hε hEl (by positivity) hgrow
    (fun s hs => ⟨Eint_pos _ s, (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1⟩)
    (w_f_bound hBm hrate hratep)
  obtain ⟨A, h1, h2, h3⟩ := forced_tail (a := fun t => 1 - g t - n / 2) (w := fun s => m s - mP s) hac hfc
    (R := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c) (η := (1 - eps n (mean T γ)) * a)
    (by unfold tailR; positivity) (by positivity) (w_deriv hm hmP) hF
  refine ⟨A, h1, h2, h3, fun s hs hsm => ?_⟩
  have hM : 0 ≤ B + C / (c * a) := by
    have := (abs_nonneg _).trans (hB 0)
    have : 0 ≤ C / (c * a) := by positivity
    linarith
  exact two_sided_of_close (y := fun s => m s - mP s) (E := Eg n g) (K := K) (Eint_pos _ s)
    (Elo_pos _ _ hK0).le (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs) ((h2 s hs).trans hsm)
theorem wrong_E_grow_neg {E K : ℝ → ℝ} {c a ε El : ℝ} (hc : 0 < c) (hε : ε < 0)
    (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s) (hE : ∀ s, 0 ≤ s → El ≤ E s * K s ^ ε) (hEl : 0 ≤ El) : ¬ (∀ s, 0 ≤ s → El * c ^ (-ε) * Real.exp (-ε * a * s) ≤ E s) := by
  intro s hs
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs)
  have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKpos]; simp
  have h2 : (c * Real.exp (a * s)) ^ (-ε) ≤ K s ^ (-ε) :=
    Real.rpow_le_rpow (by positivity) (hgrow s hs) (by linarith)
  have h3 : (c * Real.exp (a * s)) ^ (-ε) = c ^ (-ε) * Real.exp (-ε * a * s) := by
    rw [Real.mul_rpow hc.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have h4 : El * K s ^ (-ε) ≤ E s := by
    have := mul_le_mul_of_nonneg_right (hE s hs) (Real.rpow_nonneg hKpos.le (-ε))
    calc El * K s ^ (-ε) ≤ E s * K s ^ ε * K s ^ (-ε) := this
      _ = E s := by rw [mul_assoc, h1, mul_one]
  calc El * c ^ (-ε) * Real.exp (-ε * a * s) = El * (c * Real.exp (a * s)) ^ (-ε) := by rw [h3]; ring
    _ ≤ El * K s ^ (-ε) := mul_le_mul_of_nonneg_left h2 hEl
    _ ≤ E s := h4
theorem wrong_m_limit_neg {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 0) : ¬ (∃ A : ℝ, Tendsto (fun s => (m s - mP s) / Eg n g s) atTop (𝓝 A) ∧
      Tendsto (fun s => m s / Eg n g s) atTop (𝓝 A) ∧
      (∀ s, 0 ≤ s → |m s / Eg n g s - A| ≤
        (tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) +
          Bm / (Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ)))) *
          Real.exp (-(-eps n (mean T γ) * a) * s)) ∧
      (∀ s, 0 ≤ s →
        (tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) +
          Bm / (Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ)))) *
          Real.exp (-(-eps n (mean T γ) * a) * s) ≤ |A| / 2 →
        |A| / 2 * Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) ≤ |m s| * K s ^ eps n (mean T γ) ∧
          |m s| * K s ^ eps n (mean T γ) ≤ 3 / 2 * |A| * Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)))) := by
  obtain ⟨A, h1, h2, -, -⟩ := w_limit hg hγ hp hpP hx hc ha hK hK0 hB hgrow hrate hratep hmP hBm hm (by linarith)
  have hEl := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0
  have hη2 : 0 < -eps n (mean T γ) * a := by nlinarith
  have hη1 : 0 < (1 - eps n (mean T γ)) * a := by nlinarith
  have hgrowE := E_grow_neg (E := Eg n g) hc hε hgrow
    (fun s hs => (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1) hEl.le
  set X : ℝ := Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ)) with hX
  set R1 : ℝ := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) with hR1def
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hXpos : 0 < X := by
    have : 0 < c ^ (-eps n (mean T γ)) := Real.rpow_pos_of_pos hc _
    positivity
  have hR1 : 0 ≤ R1 := by
    have hC := rate_C_nonneg hc hgrow hrate
    rw [hR1def]; unfold tailR; positivity
  have hbound : ∀ s, 0 ≤ s → |m s / Eg n g s - A| ≤
      (R1 + Bm / X) * Real.exp (-(-eps n (mean T γ) * a) * s) := by
    intro s hs
    have hEpos : 0 < Eg n g s := Eint_pos _ s
    have e1 : m s / Eg n g s - A = ((m s - mP s) / Eg n g s - A) + mP s / Eg n g s := by ring
    have e2 : |mP s / Eg n g s| ≤ Bm / X * Real.exp (-(-eps n (mean T γ) * a) * s) := by
      rw [abs_div, abs_of_pos hEpos, div_le_iff₀ hEpos]
      have h5 := hgrowE s hs
      set e1 := Real.exp (-(-eps n (mean T γ) * a) * s) with he1
      set e2 := Real.exp (-eps n (mean T γ) * a * s) with he2
      have h12 : e1 * e2 = 1 := by rw [he1, he2, ← Real.exp_add]; ring_nf; simp
      have e3 : Bm / X * e1 * (X * e2) ≤ Bm / X * e1 * Eg n g s :=
        mul_le_mul_of_nonneg_left h5 (by positivity)
      have e4 : Bm / X * e1 * (X * e2) = Bm := by
        field_simp
        linear_combination Bm * h12
      linarith [hBm s]
    have e5 : Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ Real.exp (-(-eps n (mean T γ) * a) * s) := by
      apply Real.exp_le_exp.2
      nlinarith
    have e6 := h2 s hs
    rw [e1]
    calc _ ≤ |(m s - mP s) / Eg n g s - A| + |mP s / Eg n g s| := abs_add_le _ _
      _ ≤ R1 * Real.exp (-((1 - eps n (mean T γ)) * a) * s) +
          Bm / X * Real.exp (-(-eps n (mean T γ) * a) * s) := add_le_add e6 e2
      _ ≤ _ := by
        have := mul_le_mul_of_nonneg_left e5 hR1
        nlinarith
  refine ⟨A, h1, ?_, hbound, fun s hs hsm => ?_⟩
  · rw [tendsto_iff_dist_tendsto_zero]
    have hlim := (exp_tendsto_zero hη2).const_mul (R1 + Bm / X)
    rw [mul_zero] at hlim
    refine squeeze_zero' (Eventually.of_forall fun s => dist_nonneg) ?_ hlim
    filter_upwards [eventually_ge_atTop 0] with s hs
    rw [Real.dist_eq]
    simpa using hbound s hs
  · exact two_sided_of_close (y := m) (E := Eg n g) (K := K) (Eint_pos _ s) hEl.le
      (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs) ((hbound s hs).trans hsm)
theorem wrong_w_abs_le {a f w : ℝ → ℝ} (ha : Continuous a) (hf : Continuous f)
    (hw : ∀ s, 0 ≤ s → HasDerivWithinAt w (a s * w s + f s) (Ici 0) s) {s : ℝ} (hs : 0 ≤ s) : ¬ (|w s| ≤ Eint a s * (|w 0| + ∫ t in (0 : ℝ)..s, |f t / Eint a t|)) := by
  rw [var_const ha hf hw hs, abs_mul, abs_of_pos (Eint_pos a s)]
  refine mul_le_mul_of_nonneg_left ?_ (Eint_pos a s).le
  have hc : Continuous fun t => f t / Eint a t := hf.div (Eint_continuous ha) (fun t => (Eint_pos a t).ne')
  refine (abs_add_le _ _).trans ?_
  have : |∫ t in (0 : ℝ)..s, f t / Eint a t| ≤ ∫ t in (0 : ℝ)..s, |f t / Eint a t| :=
    intervalIntegral.abs_integral_le_integral_abs hs
  have h0 : |w 0| = |w 0 / Eint a 0| := by rw [Eint_zero, div_one]
  rw [var_const ha hf hw le_rfl] at h0
  simp only [intervalIntegral.integral_same, add_zero, Eint_zero, one_mul] at h0
  linarith
theorem wrong_exp_int_pos {R β : ℝ} (hR : 0 ≤ R) (hβ : 0 < β) (s : ℝ) : ¬ (∫ t in (0 : ℝ)..s, R * Real.exp (β * t) ≤ R / β * Real.exp (β * s)) := by
  have hd : ∀ t ∈ uIcc (0 : ℝ) s, HasDerivAt (fun t => (R / β) * Real.exp (β * t)) (R * Real.exp (β * t)) t := by
    intro t _
    have h1 : HasDerivAt (fun t : ℝ => β * t) β t := by simpa using (hasDerivAt_id t).const_mul β
    have h2 := h1.exp.const_mul (R / β)
    convert h2 using 1
    field_simp
  rw [integral_eq_sub_of_hasDerivAt hd
    ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)]
  have : 0 ≤ R / β := by positivity
  have h3 : 0 ≤ R / β * Real.exp (β * 0) := by positivity
  linarith
theorem wrong_tail_F_bound_up {E K f : ℝ → ℝ} {Cf c₂ κ ε El : ℝ} (hc₂ : 0 < c₂) (hε : 1 ≤ ε)
    (hEl : 0 < El) (hCf : 0 ≤ Cf) (hKpos : ∀ s, 0 ≤ s → 0 < K s)
    (hup : ∀ s, 0 ≤ s → K s ≤ c₂ * Real.exp (κ * s))
    (hE : ∀ s, 0 ≤ s → 0 < E s ∧ El ≤ E s * K s ^ ε) (hf : ∀ s, 0 ≤ s → |f s| ≤ Cf / K s) : ¬ (∀ s, 0 ≤ s → |f s / E s| ≤ Cf / (El * c₂ ^ (1 - ε)) * Real.exp ((ε - 1) * κ * s)) := by
  intro s hs
  have hK := hKpos s hs
  have hEpos := (hE s hs).1
  have h1 : K s ^ ε * K s ^ (1 - ε) = K s := by
    rw [← Real.rpow_add hK]; simp
  have h2 : (c₂ * Real.exp (κ * s)) ^ (1 - ε) ≤ K s ^ (1 - ε) :=
    Real.rpow_le_rpow_of_nonpos hK (hup s hs) (by linarith)
  have h4 : (c₂ * Real.exp (κ * s)) ^ (1 - ε) = c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s) := by
    rw [Real.mul_rpow hc₂.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have h3 : El * (c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s)) ≤ K s * E s := by
    rw [← h4]
    have := mul_le_mul (hE s hs).2 h2 (by positivity) (by have := (hE s hs).2; positivity)
    calc El * (c₂ * Real.exp (κ * s)) ^ (1 - ε) ≤ E s * K s ^ ε * K s ^ (1 - ε) := this
      _ = K s * E s := by rw [mul_assoc, h1]; ring
  have hcq : 0 < c₂ ^ (1 - ε) := Real.rpow_pos_of_pos hc₂ _
  have hden : 0 < El * (c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s)) := by positivity
  rw [abs_div, abs_of_pos hEpos, div_le_iff₀ hEpos]
  have e : Cf / (El * c₂ ^ (1 - ε)) * Real.exp ((ε - 1) * κ * s) * E s =
      Cf * E s / (El * (c₂ ^ (1 - ε) * Real.exp ((1 - ε) * κ * s))) := by
    have : Real.exp ((ε - 1) * κ * s) = (Real.exp ((1 - ε) * κ * s))⁻¹ := by
      rw [← Real.exp_neg]; congr 1; ring
    rw [this]; field_simp
  rw [e]
  refine (hf s hs).trans ?_
  rw [div_le_div_iff₀ hK hden]
  nlinarith [mul_le_mul_of_nonneg_left h3 hCf]
theorem wrong_w_bound_gt_one {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : 1 < eps n (mean T γ)) : ¬ (∃ C₁ : ℝ, ∀ s, 0 ≤ s →
      |m s - mP s| ≤ C₁ * max (K s ^ (-1 : ℝ)) (K s ^ (-eps n (mean T γ)))) := by
  set ε := eps n (mean T γ) with hεdef
  set κ : ℝ := 1 - mean T γ with hκdef
  set M : ℝ := B + C / (c * a) with hMdef
  have hκ : 0 < κ := by rw [hκdef]; linarith
  have hKpos : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hM : 0 ≤ M := by
    have := (abs_nonneg _).trans (hB 0)
    have : 0 ≤ C / (c * a) := by positivity
    rw [hMdef]; linarith
  have hmPc : Continuous mP := continuous_iff_continuousAt.2 fun s => (hmP s).continuousAt
  have hEl := Elo_pos ε M hK0
  have hc₁ : 0 < K 0 * Real.exp (-M) := by positivity
  have hc₂ : 0 < K 0 * Real.exp M := by positivity
  have hKb := fun s (hs : 0 ≤ s) => rate_K_bounds (T := T) hg hγ hc ha hK hK0 hB hgrow hrate hs
  have hfc : Continuous fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s) := by fun_prop
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hF := tail_F_bound_up (E := Eint fun t => 1 - g t - n / 2) (K := K)
    (f := fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s)) (Cf := (Bm + |n| / 2) * C) (c₂ := K 0 * Real.exp M)
    (κ := κ) hc₂ hε.le hEl (by positivity) hKpos (fun s hs => (hKb s hs).2)
    (fun s hs => ⟨Eint_pos _ s, (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1⟩)
    (w_f_bound hBm hrate hratep)
  set Rp : ℝ := (Bm + |n| / 2) * C / (Elo (K 0) ε M * (K 0 * Real.exp M) ^ (1 - ε)) with hRp
  have hRp0 : 0 ≤ Rp := by
    have : 0 < (K 0 * Real.exp M) ^ (1 - ε) := Real.rpow_pos_of_pos hc₂ _
    rw [hRp]; positivity
  have hβ : 0 < (ε - 1) * κ := by nlinarith
  have hint : ∀ s, 0 ≤ s → ∫ t in (0 : ℝ)..s, |(-(g t - γ t) * mP t - n / 2 * (p t - pP t)) / Eint (fun t => 1 - g t - n / 2) t|
      ≤ Rp / ((ε - 1) * κ) * Real.exp ((ε - 1) * κ * s) := by
    intro s hs
    refine (intervalIntegral.integral_mono_on hs
      (((hfc.div (Eint_continuous hac) (fun t => (Eint_pos _ t).ne')).abs).intervalIntegrable _ _)
      ((continuous_const.mul (Real.continuous_exp.comp (continuous_const.mul continuous_id))).intervalIntegrable _ _)
      (fun t ht => hF t ht.1)).trans ?_
    exact exp_int_pos hRp0 hβ s
  have hbound : ∀ s, 0 ≤ s → |m s - mP s| ≤ Eg n g s * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) * Real.exp ((ε - 1) * κ * s)) := by
    intro s hs
    have := w_abs_le (w := fun s => m s - mP s) hac hfc (w_deriv hm hmP) hs
    refine this.trans (mul_le_mul_of_nonneg_left ?_ (Eint_pos _ s).le)
    have := hint s hs
    linarith
  refine ⟨Ehi (K 0) ε M * |m 0 - mP 0| + Ehi (K 0) ε M * (Rp / ((ε - 1) * κ) / (K 0 * Real.exp (-M)) ^ (ε - 1)), fun s hs => ?_⟩
  have hKs := hKpos s hs
  have hEh := (E_K_bounds (n := n) hg hγ hx hc ha hK hK0 hB hgrow hrate hs).2
  have hEhpos : 0 ≤ Ehi (K 0) ε M := by unfold Ehi; positivity
  have hEK : Eg n g s ≤ Ehi (K 0) ε M * K s ^ (-ε) := by
    have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKs]; simp
    have := mul_le_mul_of_nonneg_right hEh (Real.rpow_nonneg hKs.le (-ε))
    calc Eg n g s = Eg n g s * K s ^ ε * K s ^ (-ε) := by rw [mul_assoc, h1, mul_one]
      _ ≤ _ := this
  have hexp : Real.exp ((ε - 1) * κ * s) ≤ K s ^ (ε - 1) / (K 0 * Real.exp (-M)) ^ (ε - 1) := by
    have h1 : Real.exp (κ * s) ≤ K s / (K 0 * Real.exp (-M)) := by
      rw [le_div_iff₀ hc₁]; have := (hKb s hs).1; linarith
    have h2 : Real.exp ((ε - 1) * κ * s) = Real.exp (κ * s) ^ (ε - 1) := by
      rw [← Real.exp_mul]; congr 1; ring
    rw [h2, ← Real.div_rpow hKs.le hc₁.le]
    exact Real.rpow_le_rpow (Real.exp_pos _).le h1 (by linarith)
  have hKK : K s ^ (-ε) * K s ^ (ε - 1) = K s ^ (-1 : ℝ) := by
    rw [← Real.rpow_add hKs]; congr 1; ring
  have hq1 : 0 ≤ K s ^ (-1 : ℝ) := Real.rpow_nonneg hKs.le _
  have hq2 : 0 ≤ K s ^ (-ε) := Real.rpow_nonneg hKs.le _
  have hcc : 0 < (K 0 * Real.exp (-M)) ^ (ε - 1) := Real.rpow_pos_of_pos hc₁ _
  have hmx1 := le_max_left (K s ^ (-1 : ℝ)) (K s ^ (-ε))
  have hmx2 := le_max_right (K s ^ (-1 : ℝ)) (K s ^ (-ε))
  refine (hbound s hs).trans ?_
  have hRq : 0 ≤ Rp / ((ε - 1) * κ) := by positivity
  have h3 : Eg n g s * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) * Real.exp ((ε - 1) * κ * s)) ≤
      Ehi (K 0) ε M * K s ^ (-ε) * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) *
        (K s ^ (ε - 1) / (K 0 * Real.exp (-M)) ^ (ε - 1))) :=
    mul_le_mul hEK (by have := mul_le_mul_of_nonneg_left hexp hRq; linarith) (by positivity)
      (by positivity)
  refine h3.trans ?_
  have e : Ehi (K 0) ε M * K s ^ (-ε) * (|m 0 - mP 0| + Rp / ((ε - 1) * κ) *
        (K s ^ (ε - 1) / (K 0 * Real.exp (-M)) ^ (ε - 1))) =
      Ehi (K 0) ε M * |m 0 - mP 0| * K s ^ (-ε) +
        Ehi (K 0) ε M * (Rp / ((ε - 1) * κ) / (K 0 * Real.exp (-M)) ^ (ε - 1)) * K s ^ (-1 : ℝ) := by
    rw [← hKK]; field_simp
  rw [e]
  have hA : 0 ≤ Ehi (K 0) ε M * |m 0 - mP 0| := by positivity
  have hB' : 0 ≤ Ehi (K 0) ε M * (Rp / ((ε - 1) * κ) / (K 0 * Real.exp (-M)) ^ (ε - 1)) := by positivity
  nlinarith [mul_le_mul_of_nonneg_left hmx2 hA, mul_le_mul_of_nonneg_left hmx1 hB']
theorem wrong_w_bound_eq_one {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) = 1) : ¬ (∃ C₁ : ℝ, ∀ s, 0 ≤ s → |m s - mP s| ≤ C₁ * (1 + s) * K s ^ (-1 : ℝ)) := by
  set ε := eps n (mean T γ) with hεdef
  set κ : ℝ := 1 - mean T γ with hκdef
  set M : ℝ := B + C / (c * a) with hMdef
  have hκ : 0 < κ := by rw [hκdef]; linarith
  have hKpos : ∀ s, 0 ≤ s → 0 < K s := fun s hs => lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hmPc : Continuous mP := continuous_iff_continuousAt.2 fun s => (hmP s).continuousAt
  have hEl := Elo_pos ε M hK0
  have hc₂ : 0 < K 0 * Real.exp M := by positivity
  have hKb := fun s (hs : 0 ≤ s) => rate_K_bounds (T := T) hg hγ hc ha hK hK0 hB hgrow hrate hs
  have hfc : Continuous fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s) := by fun_prop
  have hac : Continuous fun t => 1 - g t - n / 2 := by fun_prop
  have hF := tail_F_bound_up (E := Eint fun t => 1 - g t - n / 2) (K := K)
    (f := fun s => -(g s - γ s) * mP s - n / 2 * (p s - pP s)) (Cf := (Bm + |n| / 2) * C) (c₂ := K 0 * Real.exp M)
    (κ := κ) hc₂ hε.ge hEl (by positivity) hKpos (fun s hs => (hKb s hs).2)
    (fun s hs => ⟨Eint_pos _ s, (E_K_bounds hg hγ hx hc ha hK hK0 hB hgrow hrate hs).1⟩)
    (w_f_bound hBm hrate hratep)
  set Rp : ℝ := (Bm + |n| / 2) * C / (Elo (K 0) ε M * (K 0 * Real.exp M) ^ (1 - ε)) with hRp
  have hRp0 : 0 ≤ Rp := by
    have : 0 < (K 0 * Real.exp M) ^ (1 - ε) := Real.rpow_pos_of_pos hc₂ _
    rw [hRp]; positivity
  have hint : ∀ s, 0 ≤ s → ∫ t in (0 : ℝ)..s, |(-(g t - γ t) * mP t - n / 2 * (p t - pP t)) / Eint (fun t => 1 - g t - n / 2) t|
      ≤ Rp * s := by
    intro s hs
    have h0 : ∀ t, 0 ≤ t → |(-(g t - γ t) * mP t - n / 2 * (p t - pP t)) / Eint (fun t => 1 - g t - n / 2) t| ≤ Rp := by
      intro t ht
      have := hF t ht
      rw [hε, sub_self, zero_mul, zero_mul, Real.exp_zero, mul_one] at this
      exact this
    refine (intervalIntegral.integral_mono_on hs
      (((hfc.div (Eint_continuous hac) (fun t => (Eint_pos _ t).ne')).abs).intervalIntegrable _ _)
      (continuous_const.intervalIntegrable _ _) (fun t ht => h0 t ht.1)).trans ?_
    rw [intervalIntegral.integral_const, smul_eq_mul]
    exact le_of_eq (by ring)
  have hbound : ∀ s, 0 ≤ s → |m s - mP s| ≤ Eg n g s * (|m 0 - mP 0| + Rp * s) := by
    intro s hs
    have := w_abs_le (w := fun s => m s - mP s) hac hfc (w_deriv hm hmP) hs
    refine this.trans (mul_le_mul_of_nonneg_left ?_ (Eint_pos _ s).le)
    have := hint s hs
    linarith
  refine ⟨Ehi (K 0) ε M * (|m 0 - mP 0| + Rp), fun s hs => ?_⟩
  have hKs := hKpos s hs
  have hEh := (E_K_bounds (n := n) hg hγ hx hc ha hK hK0 hB hgrow hrate hs).2
  have hEhpos : 0 ≤ Ehi (K 0) ε M := by unfold Ehi; positivity
  have hEK : Eg n g s ≤ Ehi (K 0) ε M * K s ^ (-1 : ℝ) := by
    have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKs]; simp
    have := mul_le_mul_of_nonneg_right hEh (Real.rpow_nonneg hKs.le (-ε))
    have h2 : Eg n g s ≤ Ehi (K 0) ε M * K s ^ (-ε) := by
      calc Eg n g s = Eg n g s * K s ^ ε * K s ^ (-ε) := by rw [mul_assoc, h1, mul_one]
        _ ≤ _ := this
    have h3 : -ε = -1 := by rw [hε]
    rwa [h3] at h2
  have hq : 0 ≤ K s ^ (-1 : ℝ) := Real.rpow_nonneg hKs.le _
  refine (hbound s hs).trans ?_
  calc Eg n g s * (|m 0 - mP 0| + Rp * s) ≤ Ehi (K 0) ε M * K s ^ (-1 : ℝ) * (|m 0 - mP 0| + Rp * s) :=
        mul_le_mul_of_nonneg_right hEK (by positivity)
    _ ≤ Ehi (K 0) ε M * K s ^ (-1 : ℝ) * ((|m 0 - mP 0| + Rp) * (1 + s)) := by
        refine mul_le_mul_of_nonneg_left ?_ (by positivity)
        nlinarith [mul_nonneg (abs_nonneg (m 0 - mP 0)) hs]
    _ = Ehi (K 0) ε M * (|m 0 - mP 0| + Rp) * (1 + s) * K s ^ (-1 : ℝ) := by ring
theorem wrong_abs_tendsto_of_lower {m K : ℝ → ℝ} {cμ c a ε S : ℝ} (hc : 0 < c) (ha : 0 < a) (hε : ε < 0)
    (hcμ : 0 < cμ) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hlow : ∀ s, S ≤ s → cμ ≤ |m s| * K s ^ ε) : ¬ (Tendsto (fun s => |m s|) atTop atTop) := by
  have hlim : Tendsto (fun s : ℝ => cμ * c ^ (-ε) * Real.exp (-ε * a * s)) atTop atTop := by
    have h1 : Tendsto (fun s : ℝ => -ε * a * s) atTop atTop :=
      tendsto_id.const_mul_atTop (by nlinarith)
    exact (Real.tendsto_exp_atTop.comp h1).const_mul_atTop (by have := Real.rpow_pos_of_pos hc (-ε); positivity)
  refine tendsto_atTop_mono' atTop ?_ hlim
  filter_upwards [eventually_ge_atTop (max S 0)] with s hs
  have hs0 : 0 ≤ s := (le_max_right _ _).trans hs
  have hsS : S ≤ s := (le_max_left _ _).trans hs
  have hKpos : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs0)
  have h1 : K s ^ ε * K s ^ (-ε) = 1 := by rw [← Real.rpow_add hKpos]; simp
  have h2 : (c * Real.exp (a * s)) ^ (-ε) ≤ K s ^ (-ε) :=
    Real.rpow_le_rpow (by positivity) (hgrow s hs0) (by linarith)
  have h3 : (c * Real.exp (a * s)) ^ (-ε) = c ^ (-ε) * Real.exp (-ε * a * s) := by
    rw [Real.mul_rpow hc.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have h4 : cμ * K s ^ (-ε) ≤ |m s| := by
    have := mul_le_mul_of_nonneg_right (hlow s hsS) (Real.rpow_nonneg hKpos.le (-ε))
    calc cμ * K s ^ (-ε) ≤ |m s| * K s ^ ε * K s ^ (-ε) := this
      _ = |m s| := by rw [mul_assoc, h1, mul_one]
  calc cμ * c ^ (-ε) * Real.exp (-ε * a * s) = cμ * (c * Real.exp (a * s)) ^ (-ε) := by rw [h3]; ring
    _ ≤ cμ * K s ^ (-ε) := mul_le_mul_of_nonneg_left h2 hcμ.le
    _ ≤ |m s| := h4
theorem wrong_m_neg_diverges {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 0) : ¬ (∃ A : ℝ, Tendsto (fun s => m s / Eg n g s) atTop (𝓝 A) ∧ (A ≠ 0 → Tendsto (fun s => |m s|) atTop atTop)) := by
  obtain ⟨A, -, h2, h3, h4⟩ := m_limit_neg hg hγ hp hpP hx hc ha hK hK0 hB hgrow hrate hratep hmP hBm hm hε
  refine ⟨A, h2, fun hA => ?_⟩
  have hη2 : 0 < -eps n (mean T γ) * a := by nlinarith
  obtain ⟨S, hS⟩ := exp_small (η := -eps n (mean T γ) * a) hη2 (r := |A| / 2) (by have := abs_pos.2 hA; positivity)
    (R := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) +
      Bm / (Elo (K 0) (eps n (mean T γ)) (B + C / (c * a)) * c ^ (-eps n (mean T γ))))
  refine abs_tendsto_of_lower (S := max S 0) (cμ := |A| / 2 * Elo (K 0) (eps n (mean T γ)) (B + C / (c * a))) hc ha hε
    (by have := abs_pos.2 hA; have := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0; positivity) hgrow ?_
  intro s hs
  have hs0 : 0 ≤ s := (le_max_right _ _).trans hs
  exact (h4 s hs0 (hS s ((le_max_left _ _).trans hs))).1
theorem wrong_w_bound_lt_one {T n : ℝ} {γ pP g p K m mP : ℝ → ℝ} {B C c a Bm : ℝ} (hg : Continuous g)
    (hγ : Continuous γ) (hp : Continuous p) (hpP : Continuous pP) (hx : mean T γ < 1) (hc : 0 < c) (ha : 0 < a)
    (hK : ∀ s, 0 ≤ s → HasDerivWithinAt K (K s * (1 - g s)) (Ici 0) s) (hK0 : 0 < K 0)
    (hB : ∀ s, |Pf T γ s| ≤ B) (hgrow : ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K s)
    (hrate : ∀ s, 0 ≤ s → |g s - γ s| ≤ C / K s) (hratep : ∀ s, 0 ≤ s → |p s - pP s| ≤ C / K s)
    (hmP : ∀ s, HasDerivAt mP ((1 - γ s - n / 2) * mP s - n / 2 * pP s) s) (hBm : ∀ s, |mP s| ≤ Bm)
    (hm : ∀ s, 0 ≤ s → HasDerivWithinAt m ((1 - g s - n / 2) * m s - n / 2 * p s) (Ici 0) s)
    (hε : eps n (mean T γ) < 1) {s : ℝ} (hs : 0 ≤ s) : ¬ (|m s - mP s| ≤ Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)) *
      (|m 0 - mP 0| + 2 * (tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c /
        ((1 - eps n (mean T γ)) * a))) * K s ^ (-eps n (mean T γ))) := by
  obtain ⟨A, -, h2, h3, -⟩ := w_limit hg hγ hp hpP hx hc ha hK hK0 hB hgrow hrate hratep hmP hBm hm hε
  set R1 : ℝ := tailR n C Bm (K 0) (eps n (mean T γ)) (B + C / (c * a)) c / ((1 - eps n (mean T γ)) * a) with hR1def
  have hC := rate_C_nonneg hc hgrow hrate
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm 0)
  have hR1 : 0 ≤ R1 := by
    have := Elo_pos (eps n (mean T γ)) (B + C / (c * a)) hK0
    have hq : 0 < 1 - eps n (mean T γ) := by linarith
    rw [hR1def]; unfold tailR; positivity
  have hKs : 0 < K s := lt_of_lt_of_le (by positivity) (hgrow s hs)
  have hEpos : 0 < Eg n g s := Eint_pos _ s
  have hq : 0 < 1 - eps n (mean T γ) := by linarith
  have hex : Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ 1 := by
    rw [Real.exp_le_one_iff]
    have : 0 ≤ (1 - eps n (mean T γ)) * a := by positivity
    nlinarith
  have h4 : |(m s - mP s) / Eg n g s| ≤ |m 0 - mP 0| + 2 * R1 := by
    have e1 := h2 s hs
    have e2 := abs_sub_abs_le_abs_sub ((m s - mP s) / Eg n g s) A
    have e3 : R1 * Real.exp (-((1 - eps n (mean T γ)) * a) * s) ≤ R1 := by
      calc _ ≤ R1 * 1 := mul_le_mul_of_nonneg_left hex hR1
        _ = R1 := mul_one _
    linarith
  have h5 : |m s - mP s| = |(m s - mP s) / Eg n g s| * Eg n g s := by
    rw [abs_div, abs_of_pos hEpos]; field_simp
  have hEh := (E_K_bounds (n := n) hg hγ hx hc ha hK hK0 hB hgrow hrate hs).2
  have hEK : Eg n g s ≤ Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)) * K s ^ (-eps n (mean T γ)) := by
    have h1 : K s ^ (eps n (mean T γ)) * K s ^ (-eps n (mean T γ)) = 1 := by rw [← Real.rpow_add hKs]; simp
    have := mul_le_mul_of_nonneg_right hEh (Real.rpow_nonneg hKs.le (-eps n (mean T γ)))
    calc Eg n g s = Eg n g s * K s ^ (eps n (mean T γ)) * K s ^ (-eps n (mean T γ)) := by rw [mul_assoc, h1, mul_one]
      _ ≤ _ := this
  rw [h5]
  calc |(m s - mP s) / Eg n g s| * Eg n g s ≤ (|m 0 - mP 0| + 2 * R1) * Eg n g s :=
        mul_le_mul_of_nonneg_right h4 hEpos.le
    _ ≤ (|m 0 - mP 0| + 2 * R1) * (Ehi (K 0) (eps n (mean T γ)) (B + C / (c * a)) * K s ^ (-eps n (mean T γ))) :=
        mul_le_mul_of_nonneg_left hEK (by positivity)
    _ = _ := by ring
end
end DSS.HorizonRate

-- HorizonField
namespace DSS.HorizonField
open Set Filter Topology MeasureTheory Real intervalIntegral DSS.HorizonExponent DSS.HorizonPerturbed DSS.HorizonRate
noncomputable section
theorem wrong_exp_tail {β : ℝ} (hβ : 0 < β) (τ : ℝ) : ¬ (∫ t in Ioi τ, Real.exp (-β * t) = Real.exp (-β * τ) / β) := by
  rw [integral_exp_mul_Ioi (by linarith) τ]
  field_simp
theorem wrong_integrable_of_exp_dom {h : ℝ → ℝ} {R β τ : ℝ} (hβ : 0 < β) (hm : ContinuousOn h (Ioi τ))
    (hb : ∀ t, τ < t → |h t| ≤ R * Real.exp (-β * t)) : ¬ (IntegrableOn h (Ioi τ)) := by
  have h1 : IntegrableOn (fun t => R * Real.exp ((-β) * t)) (Ioi τ) :=
    (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
  refine Integrable.mono' h1 (hm.aestronglyMeasurable measurableSet_Ioi) ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun t ht => ?_)
  rw [Real.norm_eq_abs]
  exact hb t ht
theorem wrong_ftc_tail {ph h : ℝ → ℝ} {τ₀ : ℝ} (hph : ∀ t, τ₀ ≤ t → HasDerivAt ph (-h t) t)
    (hint : IntegrableOn h (Ioi τ₀)) : ¬ (∃ phI : ℝ, Tendsto ph atTop (𝓝 phI) ∧ ∀ τ, τ₀ ≤ τ → ph τ - phI = ∫ t in Ioi τ, h t) := by
  have hd : ∀ x ∈ Ioi τ₀, HasDerivAt ph (-h x) x := fun x hx => hph x (le_of_lt hx)
  have hint' : IntegrableOn (fun t => -h t) (Ioi τ₀) := hint.neg
  have hlim := tendsto_limUnder_of_hasDerivAt_of_integrableOn_Ioi hd hint'
  refine ⟨atTop.limUnder ph, hlim, fun τ hτ => ?_⟩
  have hi : IntegrableOn (fun t => -h t) (Ioi τ) := hint'.mono_set (Ioi_subset_Ioi hτ)
  have := integral_Ioi_of_hasDerivAt_of_tendsto (f := ph) (f' := fun t => -h t) (a := τ)
    (hph τ hτ).continuousAt.continuousWithinAt
    (fun x hx => hph x (hτ.trans (le_of_lt hx))) hi hlim
  rw [MeasureTheory.integral_neg] at this
  linarith
section Dist
variable {K : ℝ → ℝ} {c₁ c₂ a τ₀ : ℝ}
theorem wrong_K_pos_of_lo (hc₁ : 0 < c₁) (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) {τ : ℝ} (hτ : τ₀ ≤ τ) : ¬ (0 < K τ) := lt_of_lt_of_le (by positivity) (hlo τ hτ)
theorem wrong_dist_bounds (hc₁ : 0 < c₁) (ha : 0 < a) (hKc : ContinuousOn K (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    {τ : ℝ} (hτ : τ₀ ≤ τ) : ¬ (IntegrableOn (fun t => 1 / K t) (Ioi τ) ∧
      1 / (a * c₂) * Real.exp (-a * τ) ≤ ∫ t in Ioi τ, 1 / K t ∧
      ∫ t in Ioi τ, 1 / K t ≤ 1 / (a * c₁) * Real.exp (-a * τ)) := by
  have hKp : ∀ t, τ₀ ≤ t → 0 < K t := fun t ht => K_pos_of_lo hc₁ hlo ht
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have hcont : ContinuousOn (fun t => 1 / K t) (Ioi τ) :=
    (continuousOn_const.div (hKc.mono (Ioi_subset_Ici hτ)) (fun t ht => (hKp t (hτ.trans (le_of_lt ht))).ne'))
  have hup : ∀ t, τ < t → |1 / K t| ≤ 1 / c₁ * Real.exp (-a * t) := by
    intro t ht
    have hk := hKp t (hτ.trans (le_of_lt ht))
    rw [abs_of_pos (by positivity)]
    have h1 := hlo t (hτ.trans (le_of_lt ht))
    have : 1 / K t ≤ 1 / (c₁ * Real.exp (a * t)) := one_div_le_one_div_of_le (by positivity) h1
    refine this.trans (le_of_eq ?_)
    rw [neg_mul, Real.exp_neg]; field_simp
  have hint := integrable_of_exp_dom ha hcont hup
  refine ⟨hint, ?_, ?_⟩
  · have h2 : IntegrableOn (fun t => 1 / c₂ * Real.exp ((-a) * t)) (Ioi τ) :=
      (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
    have := setIntegral_mono_on h2 hint measurableSet_Ioi (fun t ht => by
      have hk := hKp t (hτ.trans (le_of_lt ht))
      have h1 := hhi t (hτ.trans (le_of_lt ht))
      have : 1 / (c₂ * Real.exp (a * t)) ≤ 1 / K t := one_div_le_one_div_of_le hk h1
      refine le_trans (le_of_eq ?_) this
      rw [neg_mul, Real.exp_neg]; field_simp)
    rw [MeasureTheory.integral_const_mul, exp_tail ha] at this
    refine le_trans (le_of_eq ?_) this
    field_simp
  · have h2 : IntegrableOn (fun t => 1 / c₁ * Real.exp ((-a) * t)) (Ioi τ) :=
      (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
    have := setIntegral_mono_on hint h2 measurableSet_Ioi (fun t ht => by
      have := hup t ht
      rwa [abs_of_pos (by have := hKp t (hτ.trans (le_of_lt ht)); positivity)] at this)
    rw [MeasureTheory.integral_const_mul, exp_tail ha] at this
    refine this.trans (le_of_eq ?_)
    field_simp
theorem wrong_dist_K_bounds (hc₁ : 0 < c₁) (ha : 0 < a) (hKc : ContinuousOn K (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    {τ : ℝ} (hτ : τ₀ ≤ τ) : ¬ (c₁ / (a * c₂) * (1 / K τ) ≤ ∫ t in Ioi τ, 1 / K t ∧
      ∫ t in Ioi τ, 1 / K t ≤ c₂ / (a * c₁) * (1 / K τ)) := by
  obtain ⟨-, h1, h2⟩ := dist_bounds hc₁ ha hKc hlo hhi hτ
  have hk := K_pos_of_lo hc₁ hlo hτ
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have e1 : c₁ * Real.exp (a * τ) ≤ K τ := hlo τ hτ
  have e2 : K τ ≤ c₂ * Real.exp (a * τ) := hhi τ hτ
  have eneg : Real.exp (-a * τ) = (Real.exp (a * τ))⁻¹ := by rw [neg_mul, Real.exp_neg]
  have ep := Real.exp_pos (a * τ)
  constructor
  · refine le_trans ?_ h1
    have : c₁ / K τ ≤ Real.exp (-a * τ) := by
      rw [eneg, ← one_div, div_le_div_iff₀ hk ep]; linarith
    calc c₁ / (a * c₂) * (1 / K τ) = 1 / (a * c₂) * (c₁ / K τ) := by field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left this (by positivity)
  · refine h2.trans ?_
    have : Real.exp (-a * τ) ≤ c₂ / K τ := by
      rw [eneg, ← one_div, div_le_div_iff₀ ep hk]; linarith
    calc 1 / (a * c₁) * Real.exp (-a * τ) ≤ 1 / (a * c₁) * (c₂ / K τ) :=
          mul_le_mul_of_nonneg_left this (by positivity)
      _ = c₂ / (a * c₁) * (1 / K τ) := by field_simp
end Dist
section Field
variable {K μ : ℝ → ℝ} {c₁ c₂ a τ₀ : ℝ}
theorem wrong_Kpow_bounds (hc₁ : 0 < c₁) (hc₂ : 0 < c₂) {q : ℝ} (hq : 0 ≤ q)
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    {t : ℝ} (ht : τ₀ ≤ t) : ¬ (c₂ ^ (-q) * Real.exp (-(a * q) * t) ≤ K t ^ (-q) ∧ K t ^ (-q) ≤ c₁ ^ (-q) * Real.exp (-(a * q) * t)) := by
  have hk := K_pos_of_lo hc₁ hlo ht
  have e1 : (c₁ * Real.exp (a * t)) ^ (-q) = c₁ ^ (-q) * Real.exp (-(a * q) * t) := by
    rw [Real.mul_rpow hc₁.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have e2 : (c₂ * Real.exp (a * t)) ^ (-q) = c₂ ^ (-q) * Real.exp (-(a * q) * t) := by
    rw [Real.mul_rpow hc₂.le (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  constructor
  · rw [← e2]
    exact Real.rpow_le_rpow_of_nonpos hk (hhi t ht) (by linarith)
  · rw [← e1]
    exact Real.rpow_le_rpow_of_nonpos (by positivity) (hlo t ht) (by linarith)
theorem wrong_K_div_pow {K0 ε : ℝ} (hK : 0 < K0) : ¬ (K0 ^ (-ε) / K0 = K0 ^ (-(1 + ε))) := by
  have : K0 ^ (-(1 + ε)) = K0 ^ (-ε) * K0 ^ (-1 : ℝ) := by
    rw [← Real.rpow_add hK]; congr 1; ring
  rw [this, Real.rpow_neg_one, div_eq_mul_inv]
theorem wrong_field_upper {Cμ ε : ℝ} (hc₁ : 0 < c₁) (ha : 0 < a) (hε : -1 < ε) (hCμ : 0 ≤ Cμ)
    (hKc : ContinuousOn K (Ici τ₀)) (hμc : ContinuousOn μ (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    (hμ : ∀ τ, τ₀ ≤ τ → |μ τ| ≤ Cμ * K τ ^ (-ε)) {τ : ℝ} (hτ : τ₀ ≤ τ) : ¬ (IntegrableOn (fun t => μ t / K t) (Ioi τ) ∧
      ∫ t in Ioi τ, |μ t / K t| ≤
        Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) ∧
      |∫ t in Ioi τ, μ t / K t| ≤
        Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε)) := by
  have hq : 0 < 1 + ε := by linarith
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have hKp : ∀ t, τ₀ ≤ t → 0 < K t := fun t ht => K_pos_of_lo hc₁ hlo ht
  have hpt : ∀ t, τ < t → |μ t / K t| ≤ Cμ * c₁ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t) := by
    intro t ht
    have ht0 := hτ.trans (le_of_lt ht)
    have hk := hKp t ht0
    rw [abs_div, abs_of_pos hk]
    have h1 : |μ t| / K t ≤ Cμ * K t ^ (-ε) / K t := div_le_div_of_nonneg_right (hμ t ht0) hk.le
    have h2 : Cμ * K t ^ (-ε) / K t = Cμ * K t ^ (-(1 + ε)) := by rw [mul_div_assoc, K_div_pow hk]
    have h3 := (Kpow_bounds hc₁ hc₂ hq.le hlo hhi ht0).2
    calc |μ t| / K t ≤ Cμ * K t ^ (-(1 + ε)) := h1.trans (le_of_eq h2)
      _ ≤ Cμ * (c₁ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t)) := mul_le_mul_of_nonneg_left h3 hCμ
      _ = _ := by ring
  have hcont : ContinuousOn (fun t => μ t / K t) (Ioi τ) :=
    (hμc.mono (Ioi_subset_Ici hτ)).div (hKc.mono (Ioi_subset_Ici hτ))
      (fun t ht => (hKp t (hτ.trans (le_of_lt ht))).ne')
  have hbeta : 0 < a * (1 + ε) := by positivity
  have hint : IntegrableOn (fun t => μ t / K t) (Ioi τ) := by
    refine integrable_of_exp_dom hbeta hcont hpt
  have hint' : IntegrableOn (fun t => |μ t / K t|) (Ioi τ) := hint.abs
  have hbound : ∫ t in Ioi τ, |μ t / K t| ≤
      Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) * Real.exp (-(a * (1 + ε)) * τ) := by
    have h2 : IntegrableOn (fun t => Cμ * c₁ ^ (-(1 + ε)) * Real.exp ((-(a * (1 + ε))) * t)) (Ioi τ) :=
      (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
    have := setIntegral_mono_on hint' h2 measurableSet_Ioi (fun t ht => hpt t ht)
    rw [MeasureTheory.integral_const_mul, exp_tail hbeta] at this
    refine this.trans (le_of_eq ?_)
    field_simp
  obtain ⟨-, hy1, -⟩ := dist_bounds hc₁ ha hKc hlo hhi hτ
  have hy0 : 0 ≤ 1 / (a * c₂) * Real.exp (-a * τ) := by positivity
  have hyq : (1 / (a * c₂)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ) ≤ (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) := by
    have := Real.rpow_le_rpow hy0 hy1 hq.le
    refine le_trans (le_of_eq ?_) this
    rw [Real.mul_rpow (by positivity) (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have hD : 0 < (1 / (a * c₂)) ^ (1 + ε) := Real.rpow_pos_of_pos (by positivity) _
  have hfin : ∫ t in Ioi τ, |μ t / K t| ≤
      Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) := by
    refine hbound.trans ?_
    have hnn : 0 ≤ Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) := by
      have : 0 < c₁ ^ (-(1 + ε)) := Real.rpow_pos_of_pos hc₁ _
      positivity
    calc Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) * Real.exp (-(a * (1 + ε)) * τ)
        = Cμ * c₁ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₂)) ^ (1 + ε) *
          ((1 / (a * c₂)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ)) := by field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left hyq (by positivity)
  refine ⟨hint, hfin, ?_⟩
  have := MeasureTheory.norm_integral_le_integral_norm (μ := volume.restrict (Ioi τ)) (fun t => μ t / K t)
  simp only [Real.norm_eq_abs] at this
  exact this.trans hfin
theorem wrong_abs_int_eq_int_abs (hK : ∀ t, τ₀ ≤ t → 0 < K t)
    (hs : (∀ t, τ₀ ≤ t → 0 ≤ μ t) ∨ (∀ t, τ₀ ≤ t → μ t ≤ 0)) {τ : ℝ} (hτ : τ₀ ≤ τ) : ¬ (|∫ t in Ioi τ, μ t / K t| = ∫ t in Ioi τ, |μ t / K t|) := by
  rcases hs with h | h
  · have e : ∫ t in Ioi τ, |μ t / K t| = ∫ t in Ioi τ, μ t / K t :=
      setIntegral_congr_fun measurableSet_Ioi (fun t ht => by
        have ht0 := hτ.trans (le_of_lt ht)
        exact abs_of_nonneg (div_nonneg (h t ht0) (hK t ht0).le))
    rw [e]
    exact abs_of_nonneg (setIntegral_nonneg measurableSet_Ioi (fun t ht => by
      have ht0 := hτ.trans (le_of_lt ht)
      exact div_nonneg (h t ht0) (hK t ht0).le))
  · have e : ∫ t in Ioi τ, |μ t / K t| = -∫ t in Ioi τ, μ t / K t := by
      rw [← MeasureTheory.integral_neg]
      exact setIntegral_congr_fun measurableSet_Ioi (fun t ht => by
        have ht0 := hτ.trans (le_of_lt ht)
        rw [abs_of_nonpos (div_nonpos_of_nonpos_of_nonneg (h t ht0) (hK t ht0).le)])
    rw [e]
    refine abs_of_nonpos (setIntegral_nonpos measurableSet_Ioi (fun t ht => ?_))
    have ht0 := hτ.trans (le_of_lt ht)
    exact div_nonpos_of_nonpos_of_nonneg (h t ht0) (hK t ht0).le
theorem wrong_field_lower {Cμ cμ ε : ℝ} (hc₁ : 0 < c₁) (ha : 0 < a) (hε : -1 < ε) (hCμ : 0 ≤ Cμ) (hcμ : 0 ≤ cμ)
    (hKc : ContinuousOn K (Ici τ₀)) (hμc : ContinuousOn μ (Ici τ₀))
    (hlo : ∀ τ, τ₀ ≤ τ → c₁ * Real.exp (a * τ) ≤ K τ) (hhi : ∀ τ, τ₀ ≤ τ → K τ ≤ c₂ * Real.exp (a * τ))
    (hμ : ∀ τ, τ₀ ≤ τ → |μ τ| ≤ Cμ * K τ ^ (-ε)) (hμl : ∀ τ, τ₀ ≤ τ → cμ * K τ ^ (-ε) ≤ |μ τ|)
    (hs : (∀ t, τ₀ ≤ t → 0 ≤ μ t) ∨ (∀ t, τ₀ ≤ t → μ t ≤ 0)) {τ : ℝ} (hτ : τ₀ ≤ τ) : ¬ (cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₁)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) ≤
      |∫ t in Ioi τ, μ t / K t|) := by
  have hq : 0 < 1 + ε := by linarith
  have hc₂ : 0 < c₂ := by
    have := (hlo τ₀ le_rfl).trans (hhi τ₀ le_rfl)
    nlinarith [Real.exp_pos (a * τ₀), mul_pos hc₁ (Real.exp_pos (a * τ₀))]
  have hKp : ∀ t, τ₀ ≤ t → 0 < K t := fun t ht => K_pos_of_lo hc₁ hlo ht
  obtain ⟨hint, -, -⟩ := field_upper hc₁ ha hε hCμ hKc hμc hlo hhi hμ hτ
  have hint' : IntegrableOn (fun t => |μ t / K t|) (Ioi τ) := hint.abs
  rw [abs_int_eq_int_abs hKp hs hτ]
  have hbeta : 0 < a * (1 + ε) := by positivity
  have h2 : IntegrableOn (fun t => cμ * c₂ ^ (-(1 + ε)) * Real.exp ((-(a * (1 + ε))) * t)) (Ioi τ) :=
    (integrableOn_exp_mul_Ioi (by linarith) τ).const_mul _
  have hlow := setIntegral_mono_on h2 hint' measurableSet_Ioi (fun t ht => by
    have ht0 := hτ.trans (le_of_lt ht)
    have hk := hKp t ht0
    rw [abs_div, abs_of_pos hk]
    have h1 : cμ * K t ^ (-ε) / K t ≤ |μ t| / K t := div_le_div_of_nonneg_right (hμl t ht0) hk.le
    have h3 : cμ * K t ^ (-ε) / K t = cμ * K t ^ (-(1 + ε)) := by rw [mul_div_assoc, K_div_pow hk]
    have h4 := (Kpow_bounds hc₁ hc₂ hq.le hlo hhi ht0).1
    calc cμ * c₂ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t)
        = cμ * (c₂ ^ (-(1 + ε)) * Real.exp (-(a * (1 + ε)) * t)) := by ring
      _ ≤ cμ * K t ^ (-(1 + ε)) := mul_le_mul_of_nonneg_left h4 hcμ
      _ ≤ _ := by rw [← h3]; exact h1)
  rw [MeasureTheory.integral_const_mul, exp_tail hbeta] at hlow
  obtain ⟨-, -, hy2⟩ := dist_bounds hc₁ ha hKc hlo hhi hτ
  have hy0 : 0 ≤ ∫ t in Ioi τ, 1 / K t :=
    setIntegral_nonneg measurableSet_Ioi (fun t ht => by
      have := hKp t (hτ.trans (le_of_lt ht)); positivity)
  have hyq : (∫ t in Ioi τ, 1 / K t) ^ (1 + ε) ≤ (1 / (a * c₁)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ) := by
    have := Real.rpow_le_rpow hy0 hy2 hq.le
    refine this.trans (le_of_eq ?_)
    rw [Real.mul_rpow (by positivity) (Real.exp_pos _).le, ← Real.exp_mul]; congr 2; ring
  have hD : 0 < (1 / (a * c₁)) ^ (1 + ε) := Real.rpow_pos_of_pos (by positivity) _
  have hnn : 0 ≤ cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) := by
    have : 0 < c₂ ^ (-(1 + ε)) := Real.rpow_pos_of_pos hc₂ _
    positivity
  calc cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₁)) ^ (1 + ε) * (∫ t in Ioi τ, 1 / K t) ^ (1 + ε)
      ≤ cμ * c₂ ^ (-(1 + ε)) / (a * (1 + ε)) / (1 / (a * c₁)) ^ (1 + ε) *
          ((1 / (a * c₁)) ^ (1 + ε) * Real.exp (-(a * (1 + ε)) * τ)) :=
        mul_le_mul_of_nonneg_left hyq (by positivity)
    _ = cμ * c₂ ^ (-(1 + ε)) * (Real.exp (-(a * (1 + ε)) * τ) / (a * (1 + ε))) := by field_simp
    _ ≤ _ := hlow
theorem wrong_const_sign {μ : ℝ → ℝ} {τ₁ : ℝ} (hc : ContinuousOn μ (Ici τ₁)) (hne : ∀ t, τ₁ ≤ t → μ t ≠ 0) : ¬ ((∀ t, τ₁ ≤ t → 0 ≤ μ t) ∨ (∀ t, τ₁ ≤ t → μ t ≤ 0)) := by
  rcases lt_or_gt_of_ne (hne τ₁ le_rfl) with h | h
  · right
    intro t ht
    by_contra hpos
    push Not at hpos
    have hcI : ContinuousOn μ (Icc τ₁ t) := hc.mono (fun x hx => hx.1)
    obtain ⟨c, hc', hc0⟩ := intermediate_value_Icc ht hcI ⟨h.le, hpos.le⟩
    exact hne c hc'.1 hc0
  · left
    intro t ht
    by_contra hneg
    push Not at hneg
    have hcI : ContinuousOn μ (Icc τ₁ t) := hc.mono (fun x hx => hx.1)
    obtain ⟨c, hc', hc0⟩ := intermediate_value_Icc' ht hcI ⟨hneg.le, h.le⟩
    exact hne c hc'.1 hc0
theorem wrong_horizon_field {D T x τ₀ B C c a Bm W₀ A₀ : ℝ} {γ pP b g p K m mP : ℝ → ℝ → ℝ} {A Kr μr ℓ ph : ℝ → ℝ}
    (hT : 0 < T) (hD : 2 < D) (hx : x < 1)
    (hγc : ∀ τ, τ₀ ≤ τ → Continuous (γ τ)) (hγp : ∀ τ, τ₀ ≤ τ → Function.Periodic (γ τ) T)
    (hpPc : ∀ τ, τ₀ ≤ τ → Continuous (pP τ)) (hpPp : ∀ τ, τ₀ ≤ τ → Function.Periodic (pP τ) T)
    (hbpos : ∀ τ, τ₀ ≤ τ → ∀ s, 0 < b τ s) (hbper : ∀ τ, τ₀ ≤ τ → Function.Periodic (b τ) T)
    (hbd : ∀ τ, τ₀ ≤ τ → ∀ s, HasDerivAt (b τ) (b τ s * (2 * pP τ s ^ 2 - γ τ s)) s)
    (hxdef : ∀ τ, τ₀ ≤ τ → x = mean T (fun s => 2 * pP τ s ^ 2))
    (hgc : ∀ τ, τ₀ ≤ τ → Continuous (g τ)) (hpc : ∀ τ, τ₀ ≤ τ → Continuous (p τ))
    (hK : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → HasDerivWithinAt (K τ) (K τ s * (1 - g τ s)) (Ici 0) s)
    (hKcone : ∀ τ, τ₀ ≤ τ → K τ 0 = 1) (hc : 0 < c) (ha : 0 < a)
    (hB : ∀ τ, τ₀ ≤ τ → ∀ s, |Pf T (γ τ) s| ≤ B)
    (hgrow : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → c * Real.exp (a * s) ≤ K τ s)
    (hrate : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → |g τ s - γ τ s| ≤ C / K τ s)
    (hratep : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s → |p τ s - pP τ s| ≤ C / K τ s)
    (hmP : ∀ τ, τ₀ ≤ τ → ∀ s, HasDerivAt (mP τ) ((1 - γ τ s - (D - 2) / 2) * mP τ s - (D - 2) / 2 * pP τ s) s)
    (hBm : ∀ τ, τ₀ ≤ τ → ∀ s, |mP τ s| ≤ Bm)
    (hm : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s →
      HasDerivWithinAt (m τ) ((1 - g τ s - (D - 2) / 2) * m τ s - (D - 2) / 2 * p τ s) (Ici 0) s)
    (hW₀ : ∀ τ, τ₀ ≤ τ → |m τ 0 - mP τ 0| ≤ W₀)
    (hε1 : eps (D - 2) x < 1) (hA₀ : 0 < A₀)
    (hAlim : ∀ τ, τ₀ ≤ τ →
      Tendsto (fun s => (m τ s - mP τ s) / Eg (D - 2) (g τ) s) atTop (𝓝 (A τ)))
    (hA : ∀ τ, τ₀ ≤ τ → A₀ ≤ |A τ|)
    (hKr : ∀ τ, τ₀ ≤ τ → Kr τ = K τ (τ + ℓ τ)) (hμr : ∀ τ, τ₀ ≤ τ → μr τ = m τ (τ + ℓ τ) - mP τ (τ + ℓ τ))
    (hℓ : ∀ τ, τ₀ ≤ τ → HasDerivAt ℓ (-(1 / Kr τ)) τ) (hray : ∀ τ, τ₀ ≤ τ → 0 ≤ τ + ℓ τ)
    (hℓlo : ∃ ℓlo : ℝ, ∀ τ, τ₀ ≤ τ → ℓlo ≤ ℓ τ)
    (hKrc : ContinuousOn Kr (Ici τ₀)) (hμc : ContinuousOn μr (Ici τ₀))
    (hph : ∀ τ, τ₀ ≤ τ → HasDerivAt ph (-(μr τ / Kr τ)) τ) : ¬ ((∃ ℓinf : ℝ, Tendsto ℓ atTop (𝓝 ℓinf) ∧ ∀ τ, τ₀ ≤ τ → ℓ τ - ℓinf = ∫ t in Ioi τ, 1 / Kr t) ∧
    ∃ c' C' τ₁ phI : ℝ, 0 < c' ∧ τ₀ ≤ τ₁ ∧ Tendsto ph atTop (𝓝 phI) ∧ ∀ τ, τ₁ ≤ τ →
      c' * (∫ t in Ioi τ, 1 / Kr t) ^ ((D - 2) / (2 * (1 - x))) ≤ |ph τ - phI| ∧
      |ph τ - phI| ≤ C' * (∫ t in Ioi τ, 1 / Kr t) ^ ((D - 2) / (2 * (1 - x)))) := by
  set n : ℝ := D - 2 with hn
  set ε : ℝ := eps n x with hεdef
  set κ : ℝ := 1 - x with hκdef
  set M : ℝ := B + C / (c * a) with hMdef
  have hκ : 0 < κ := by rw [hκdef]; linarith
  have hn0 : 0 < n := by rw [hn]; linarith
  have hqe : 1 + ε = n / (2 * (1 - x)) := one_add_eps hx
  have hq : 0 < 1 + ε := by rw [hqe]; positivity
  have hε1' : -1 < ε := by linarith
  -- the limit system on a line: the mean of γ is x
  have hmean : ∀ τ, τ₀ ≤ τ → mean T (γ τ) = x := by
    intro τ hτ
    have hac : Continuous fun t => 1 - γ τ t := by have := hγc τ hτ; fun_prop
    have := horizon_exponent (D := D) (x := x) (K := Eint fun t => 1 - γ τ t) hT (hγc τ hτ) (hγp τ hτ)
      (hpPc τ hτ) (hpPp τ hτ) (hbpos τ hτ) (hbper τ hτ) (hbd τ hτ)
      (fun s => by simpa [mul_comm] using Eint_hasDerivAt hac s) (fun s => Eint_pos _ s) (hxdef τ hτ) hx
    exact this.1
  have hK0 : ∀ τ, τ₀ ≤ τ → 0 < K τ 0 := fun τ hτ => by rw [hKcone τ hτ]; exact one_pos
  have hKb : ∀ τ, τ₀ ≤ τ → ∀ s, 0 ≤ s →
      Real.exp (-M) * Real.exp (κ * s) ≤ K τ s ∧ K τ s ≤ Real.exp M * Real.exp (κ * s) := by
    intro τ hτ s hs
    have := rate_K_bounds (T := T) (hgc τ hτ) (hγc τ hτ) hc ha (hK τ hτ) (hK0 τ hτ) (hB τ hτ)
      (hgrow τ hτ) (hrate τ hτ) hs
    rw [hmean τ hτ, hKcone τ hτ] at this
    simpa only [one_mul] using this
  obtain ⟨ℓlo, hℓlo'⟩ := hℓlo
  have hKrpos : ∀ τ, τ₀ ≤ τ → 0 < Kr τ := by
    intro τ hτ
    rw [hKr τ hτ]
    exact lt_of_lt_of_le (by positivity) (hKb τ hτ _ (hray τ hτ)).1
  have hℓanti : AntitoneOn ℓ (Ici τ₀) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ici τ₀) ?_ ?_ ?_
    · exact fun t ht => (hℓ t ht).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      exact (hℓ t (le_of_lt ht)).differentiableAt.differentiableWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      rw [(hℓ t (le_of_lt ht)).deriv]
      have := hKrpos t (le_of_lt ht)
      have : 0 ≤ 1 / Kr t := by positivity
      linarith
  have hℓup : ∀ τ, τ₀ ≤ τ → ℓ τ ≤ ℓ τ₀ := fun τ hτ => hℓanti (mem_Ici.2 le_rfl) (mem_Ici.2 hτ) hτ
  -- Kr between two multiples of exp (κ τ)
  set c₁' : ℝ := Real.exp (-M) * Real.exp (κ * ℓlo) with hc₁'
  set c₂' : ℝ := Real.exp M * Real.exp (κ * ℓ τ₀) with hc₂'
  have hc₁'pos : 0 < c₁' := by positivity
  have hc₂'pos : 0 < c₂' := by positivity
  have hKrlo : ∀ τ, τ₀ ≤ τ → c₁' * Real.exp (κ * τ) ≤ Kr τ := by
    intro τ hτ
    rw [hKr τ hτ]
    refine le_trans ?_ (hKb τ hτ _ (hray τ hτ)).1
    have h1 : Real.exp (κ * ℓlo) ≤ Real.exp (κ * ℓ τ) := Real.exp_le_exp.2 (by nlinarith [hℓlo' τ hτ])
    have h2 : Real.exp (κ * (τ + ℓ τ)) = Real.exp (κ * τ) * Real.exp (κ * ℓ τ) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [h2, hc₁']
    nlinarith [Real.exp_pos (-M), Real.exp_pos (κ * τ), mul_le_mul_of_nonneg_left h1
      (mul_pos (Real.exp_pos (-M)) (Real.exp_pos (κ * τ))).le]
  have hKrhi : ∀ τ, τ₀ ≤ τ → Kr τ ≤ c₂' * Real.exp (κ * τ) := by
    intro τ hτ
    rw [hKr τ hτ]
    refine le_trans (hKb τ hτ _ (hray τ hτ)).2 ?_
    have h1 : Real.exp (κ * ℓ τ) ≤ Real.exp (κ * ℓ τ₀) := Real.exp_le_exp.2 (by nlinarith [hℓup τ hτ])
    have h2 : Real.exp (κ * (τ + ℓ τ)) = Real.exp (κ * τ) * Real.exp (κ * ℓ τ) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [h2, hc₂']
    nlinarith [Real.exp_pos M, Real.exp_pos (κ * τ), mul_le_mul_of_nonneg_left h1
      (mul_pos (Real.exp_pos M) (Real.exp_pos (κ * τ))).le]
  -- the distance in ln r
  obtain ⟨-, -, -⟩ := dist_bounds hc₁'pos hκ hKrc hKrlo hKrhi (le_refl τ₀)
  have hint0 : IntegrableOn (fun t => 1 / Kr t) (Ioi τ₀) := (dist_bounds hc₁'pos hκ hKrc hKrlo hKrhi (le_refl τ₀)).1
  obtain ⟨ℓinf, hℓlim, hℓeq⟩ := ftc_tail (ph := ℓ) (h := fun t => 1 / Kr t) hℓ hint0
  -- the free part on a line, with the constants of the line statements, the same on every line
  set R0 : ℝ := tailR n C Bm 1 ε M c / ((1 - ε) * a) with hR0
  set η : ℝ := (1 - ε) * a with hη
  have hη0 : 0 < η := by rw [hη]; apply mul_pos (by linarith) ha
  set El1 : ℝ := Elo 1 ε M with hEl1
  set Eh1 : ℝ := Ehi 1 ε M with hEh1
  have hEl1pos : 0 < El1 := Elo_pos ε M one_pos
  have hC0 : 0 ≤ C := rate_C_nonneg hc (hgrow τ₀ le_rfl) (hrate τ₀ le_rfl)
  have hBm0 : 0 ≤ Bm := (abs_nonneg _).trans (hBm τ₀ le_rfl 0)
  have hR0nn : 0 ≤ R0 := by rw [hR0]; unfold tailR; have := Elo_pos ε M (one_pos : (0 : ℝ) < 1); positivity
  have hline : ∀ τ, τ₀ ≤ τ →
      (∀ s, 0 ≤ s → R0 * Real.exp (-η * s) ≤ |A τ| / 2 →
        |A τ| / 2 * El1 ≤ |m τ s - mP τ s| * K τ s ^ ε ∧
          |m τ s - mP τ s| * K τ s ^ ε ≤ 3 / 2 * |A τ| * Eh1) ∧
      |A τ| ≤ |m τ 0 - mP τ 0| + R0 := by
    intro τ hτ
    have hx' : mean T (γ τ) < 1 := by rw [hmean τ hτ]; exact hx
    obtain ⟨A', hlim', -, h3, h4⟩ := w_limit (T := T) (n := n) (hgc τ hτ) (hγc τ hτ) (hpc τ hτ) (hpPc τ hτ) hx'
      hc ha (hK τ hτ) (hK0 τ hτ) (hB τ hτ) (hgrow τ hτ) (hrate τ hτ) (hratep τ hτ) (hmP τ hτ) (hBm τ hτ)
      (hm τ hτ) (by rw [hmean τ hτ]; exact hε1)
    have hAA : A' = A τ := tendsto_nhds_unique hlim' (hAlim τ hτ)
    rw [hAA, hmean τ hτ, hKcone τ hτ] at h3 h4
    exact ⟨h4, h3⟩
  obtain ⟨S₀, hS₀⟩ := exp_small (R := R0) (η := η) hη0 (r := A₀ / 2) (by positivity)
  set τ₁ : ℝ := max τ₀ (S₀ - ℓlo) with hτ₁
  have hτ₁0 : τ₀ ≤ τ₁ := le_max_left _ _
  have hray_big : ∀ τ, τ₁ ≤ τ → S₀ ≤ τ + ℓ τ := by
    intro τ hτ
    have h1 : S₀ - ℓlo ≤ τ := (le_max_right _ _).trans hτ
    have := hℓlo' τ (hτ₁0.trans hτ)
    linarith
  set cμ : ℝ := A₀ / 2 * El1 with hcμ
  set Cμ : ℝ := 3 / 2 * (W₀ + R0) * Eh1 with hCμ
  have hW0nn : 0 ≤ W₀ := (abs_nonneg _).trans (hW₀ τ₀ le_rfl)
  have hEh1nn : 0 ≤ Eh1 := by rw [hEh1]; unfold Ehi; positivity
  have hcμpos : 0 < cμ := by positivity
  have hCμnn : 0 ≤ Cμ := by positivity
  have hray2 : ∀ τ, τ₁ ≤ τ → cμ ≤ |μr τ| * Kr τ ^ ε ∧ |μr τ| * Kr τ ^ ε ≤ Cμ := by
    intro τ hτ
    have hτ0 := hτ₁0.trans hτ
    obtain ⟨h1, h2⟩ := hline τ hτ0
    have hs := hray_big τ hτ
    have hs0 := hray τ hτ0
    have hAτ := hA τ hτ0
    have hsm : R0 * Real.exp (-η * (τ + ℓ τ)) ≤ |A τ| / 2 := (hS₀ _ hs).trans (by linarith)
    obtain ⟨l, u⟩ := h1 _ hs0 hsm
    rw [hKr τ hτ0, hμr τ hτ0]
    constructor
    · refine le_trans ?_ l
      exact mul_le_mul_of_nonneg_right (by linarith) hEl1pos.le
    · refine u.trans ?_
      have := hW₀ τ hτ0
      exact mul_le_mul_of_nonneg_right (by linarith) hEh1nn
  have hμlo : ∀ τ, τ₁ ≤ τ → cμ * Kr τ ^ (-ε) ≤ |μr τ| := by
    intro τ hτ
    have hk := hKrpos τ (hτ₁0.trans hτ)
    have h1 : Kr τ ^ ε * Kr τ ^ (-ε) = 1 := by rw [← Real.rpow_add hk]; simp
    have := mul_le_mul_of_nonneg_right (hray2 τ hτ).1 (Real.rpow_nonneg hk.le (-ε))
    calc cμ * Kr τ ^ (-ε) ≤ |μr τ| * Kr τ ^ ε * Kr τ ^ (-ε) := this
      _ = |μr τ| := by rw [mul_assoc, h1, mul_one]
  have hμhi : ∀ τ, τ₁ ≤ τ → |μr τ| ≤ Cμ * Kr τ ^ (-ε) := by
    intro τ hτ
    have hk := hKrpos τ (hτ₁0.trans hτ)
    have h1 : Kr τ ^ ε * Kr τ ^ (-ε) = 1 := by rw [← Real.rpow_add hk]; simp
    have := mul_le_mul_of_nonneg_right (hray2 τ hτ).2 (Real.rpow_nonneg hk.le (-ε))
    calc |μr τ| = |μr τ| * Kr τ ^ ε * Kr τ ^ (-ε) := by rw [mul_assoc, h1, mul_one]
      _ ≤ Cμ * Kr τ ^ (-ε) := this
  have hne : ∀ t, τ₁ ≤ t → μr t ≠ 0 := by
    intro t ht h0
    have := (hray2 t ht).1
    rw [h0, abs_zero, zero_mul] at this
    linarith
  have hKc1 : ContinuousOn Kr (Ici τ₁) := hKrc.mono (Ici_subset_Ici.2 hτ₁0)
  have hμc1 : ContinuousOn μr (Ici τ₁) := hμc.mono (Ici_subset_Ici.2 hτ₁0)
  have hsign := const_sign hμc1 hne
  have hlo1 : ∀ τ, τ₁ ≤ τ → c₁' * Real.exp (κ * τ) ≤ Kr τ := fun τ hτ => hKrlo τ (hτ₁0.trans hτ)
  have hhi1 : ∀ τ, τ₁ ≤ τ → Kr τ ≤ c₂' * Real.exp (κ * τ) := fun τ hτ => hKrhi τ (hτ₁0.trans hτ)
  obtain ⟨hint1, -, -⟩ := field_upper (c₁ := c₁') (c₂ := c₂') (a := κ) hc₁'pos hκ hε1' hCμnn hKc1 hμc1 hlo1 hhi1
    hμhi (le_refl τ₁)
  obtain ⟨phI, hphlim, hpheq⟩ := ftc_tail (ph := ph) (h := fun t => μr t / Kr t) (τ₀ := τ₁)
    (fun t ht => hph t (hτ₁0.trans ht)) hint1
  refine ⟨⟨ℓinf, hℓlim, hℓeq⟩, ?_⟩
  refine ⟨cμ * c₂' ^ (-(1 + ε)) / (κ * (1 + ε)) / (1 / (κ * c₁')) ^ (1 + ε),
    Cμ * c₁' ^ (-(1 + ε)) / (κ * (1 + ε)) / (1 / (κ * c₂')) ^ (1 + ε), τ₁, phI, ?_, hτ₁0, hphlim, fun τ hτ => ?_⟩
  · have h1 : 0 < c₂' ^ (-(1 + ε)) := Real.rpow_pos_of_pos hc₂'pos _
    have h2 : 0 < (1 / (κ * c₁')) ^ (1 + ε) := Real.rpow_pos_of_pos (by positivity) _
    positivity
  have hup := field_upper (c₁ := c₁') (c₂ := c₂') (a := κ) hc₁'pos hκ hε1' hCμnn hKc1 hμc1 hlo1 hhi1 hμhi hτ
  have hlow := field_lower (c₁ := c₁') (c₂ := c₂') (a := κ) hc₁'pos hκ hε1' hCμnn hcμpos.le hKc1 hμc1 hlo1 hhi1
    hμhi hμlo hsign hτ
  have hpe : (D - 2) / (2 * (1 - x)) = 1 + ε := hqe.symm
  rw [hpheq τ hτ, hpe]
  exact ⟨hlow, hup.2.2⟩
end Field
end
end DSS.HorizonField

