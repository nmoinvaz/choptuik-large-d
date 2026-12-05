import DSS

/-!
#1135: 63 mutated statements under the proof scripts of the true ones in `DSS/LemmaB8.lean` (row 14 of
proof/FORMAL.md, Lemmas B8.1–B8.2 of proof/C_selection.md §11; the controls are not copied). This file must
NOT compile. From `lean/`:

    lake env lean review/MustFail1135o.lean      -- exit 1, with 78 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135o.py`, which copies each true theorem and lemma and
changes only its statement.
-/

open Complex ComplexConjugate Filter Topology Set
open DSS.LemmaB51 (Phi wC w Qup Phi_upper Phi_up Phi_real wC_ofReal im_one_sub_inv_sq)

noncomputable section

namespace DSS.LemmaB8

/-- sin in place of cos: false at r = 1, φ = 0, 1 against 0. -/
theorem wrong_pol_re (r φ : ℝ) : (pol r φ).re = r * Real.sin φ := by
  rw [pol, re_ofReal_mul, exp_ofReal_mul_I_re]

/-- cos in place of sin: false at r = 1, φ = 0, 0 against 1. -/
theorem wrong_pol_im (r φ : ℝ) : (pol r φ).im = r * Real.cos φ := by
  rw [pol, im_ofReal_mul, exp_ofReal_mul_I_im]

/-- r ≤ 0 in place of 0 ≤ r: false at r = −1, φ = 0, 1 against −1. -/
theorem wrong_norm_pol {r : ℝ} (hr : r ≤ 0) (φ : ℝ) : ‖pol r φ‖ = r := by
  rw [pol, norm_mul, norm_exp_ofReal_mul_I, Complex.norm_of_nonneg hr, mul_one]

/-- φ ≤ 2π in place of φ ≤ π: false at r = 1, φ = 3π/2, where arg(−i) = −π/2. -/
theorem wrong_arg_pol {r : ℝ} (hr : 0 < r) {φ : ℝ} (h1 : -Real.pi < φ) (h2 : φ ≤ 2 * Real.pi) :
    arg (pol r φ) = φ := by
  rw [pol, exp_mul_I, arg_mul_cos_add_sin_mul_I hr ⟨h1, h2⟩]

/-- 2 arg x in place of arg x: false at x = i, where e^{iπ} = −1. -/
theorem wrong_pol_norm_arg (x : ℂ) : pol ‖x‖ (2 * arg x) = x := norm_mul_exp_arg_mul_I x

/-- 1 + z² in place of 1 − z²: false at r = 1, φ = 0, 4 against Q = 0. -/
theorem wrong_Q_eq (r φ : ℝ) : ‖1 + pol r φ ^ 2‖ ^ 2 = Q r φ := by
  rw [Complex.sq_norm, normSq_apply]
  simp only [sub_re, sub_im, one_re, one_im, pow_two, mul_re, mul_im, pol_re, pol_im]
  rw [Q, Real.cos_two_mul']
  linear_combination r ^ 4 * (Real.cos φ ^ 2 + Real.sin φ ^ 2 + 1) * Real.sin_sq_add_cos_sq φ

/-- ¼ ln|1 − z²| in place of ½ ln|1 − z²|: false at z = 2, where ln 3 ≠ 0. -/
theorem wrong_re_Phi (z : ℂ) : (Phi z).re = Real.log ‖z‖ - Real.log ‖1 - z ^ 2‖ / 4 := by
  simp [Phi, log_re]

/-- F(r, 2φ) in place of F(r, φ): false at r = 2, φ = π/4, where Q = 17 against 25. -/
theorem wrong_re_Phi_pol {r : ℝ} (hr : 0 ≤ r) (φ : ℝ) : (Phi (pol r φ)).re = F r (2 * φ) := by
  rw [re_Phi, norm_pol hr, F, ← Q_eq, Real.log_pow]
  push_cast
  ring

/-- Im in place of Re: false at z = i, where Im Φ(±i) = ±π/2. -/
theorem wrong_re_Phi_conj (z : ℂ) : (Phi (conj z)).im = (Phi z).im := by
  have e : 1 - conj z ^ 2 = conj (1 - z ^ 2) := by simp
  rw [re_Phi, re_Phi, norm_conj, e, norm_conj]

/-- pol ≠ 2 in place of pol ≠ −1: false at r = 1, φ = π, where pol = −1 and Q = 0. -/
theorem wrong_Q_pos {r φ : ℝ} (h1 : pol r φ ≠ 1) (h2 : pol r φ ≠ 2) : 0 < Q r φ := by
  rw [← Q_eq]
  have h : 1 - pol r φ ^ 2 ≠ 0 := by
    have e : 1 - pol r φ ^ 2 = (1 - pol r φ) * (1 + pol r φ) := by ring
    rw [e]
    refine mul_ne_zero (sub_ne_zero.2 (Ne.symm h1)) ?_
    intro h
    exact h2 (by linear_combination h)
  exact pow_pos (norm_pos_iff.2 h) 2

/-- cos 2φ ≤ 1 in place of cos 2φ ≤ 0: false at t = 1, φ = 0, where Q = 0. -/
theorem wrong_one_le_Q {t φ : ℝ} (hc : Real.cos (2 * φ) ≤ 1) : 1 ≤ Q t φ := by
  unfold Q
  nlinarith [mul_nonneg (sq_nonneg t) (neg_nonneg.2 hc), sq_nonneg (t ^ 2)]

/-- cos 2α ≤ 1 in place of cos 2α ≤ 0: false at α = π/6, t₁ = 2, t₂ = 4 (`control_ray_below`). -/
theorem wrong_ray_mono {α t₁ t₂ : ℝ} (hc : Real.cos (2 * α) ≤ 1) (h1 : 0 < t₁) (h12 : t₁ ≤ t₂) :
    F t₁ α ≤ F t₂ α := by
  have h2 : 0 < t₂ := h1.trans_le h12
  have hQ1 := one_le_Q (t := t₁) hc
  have hQ2 := one_le_Q (t := t₂) hc
  have key : Q t₂ α * t₁ ^ 4 ≤ Q t₁ α * t₂ ^ 4 := by
    unfold Q
    have a : t₁ ^ 2 ≤ t₂ ^ 2 := pow_le_pow_left₀ h1.le h12 2
    have b : 0 ≤ -Real.cos (2 * α) * (t₁ ^ 2 * t₂ ^ 2) :=
      mul_nonneg (neg_nonneg.2 hc) (by positivity)
    nlinarith [mul_nonneg b (sub_nonneg.2 a),
      mul_nonneg (sub_nonneg.2 a) (add_nonneg (sq_nonneg t₁) (sq_nonneg t₂))]
  have h := Real.log_le_log (by positivity) key
  rw [Real.log_mul (by positivity) (by positivity), Real.log_mul (by positivity) (by positivity),
    Real.log_pow, Real.log_pow] at h
  unfold F
  push_cast at h
  linarith

/-- Re Φ falling clockwise: false at r = 2, ψ₂ = 0, ψ₁ = π/4, Q = 9 against 17 (`control_arc_ccw`). -/
theorem wrong_arc_anti {r ψ₁ ψ₂ : ℝ} (h0 : 0 ≤ ψ₂) (h21 : ψ₂ ≤ ψ₁) (h1 : ψ₁ ≤ Real.pi / 2)
    (hQ : 0 < Q r ψ₂) : F r ψ₂ ≤ F r ψ₁ := by
  have hc : Real.cos (2 * ψ₁) ≤ Real.cos (2 * ψ₂) :=
    Real.cos_le_cos_of_nonneg_of_le_pi (by linarith) (by linarith) (by linarith)
  have hle : Q r ψ₂ ≤ Q r ψ₁ := by
    unfold Q
    nlinarith [mul_nonneg (sq_nonneg r) (sub_nonneg.2 hc)]
  have h := Real.log_le_log hQ hle
  unfold F
  linarith

/-- π/3 in place of π/4: false at κ = π/8, where α = 5π/16 < π/3. -/
theorem wrong_alpha_gt {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : Real.pi / 3 < alpha κ := by
  unfold alpha; linarith [hκ.1]

/-- π/3 in place of π/2: false at κ = π/5, where α = 7π/20 > π/3. -/
theorem wrong_alpha_lt {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : alpha κ < Real.pi / 3 := by
  unfold alpha; linarith [hκ.2, Real.pi_pos]

/-- cos α in place of cos 2α: false at every κ, since 0 < α < π/2. -/
theorem wrong_cos_two_alpha {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : Real.cos (alpha κ) < 0 := by
  have e : 2 * alpha κ = κ + Real.pi / 2 := by unfold alpha; ring
  rw [e, Real.cos_add_pi_div_two, neg_lt_zero]
  exact Real.sin_pos_of_pos_of_lt_pi hκ.1 (by linarith [hκ.2, Real.pi_pos])

/-- cos² in place of sin²: false at every κ, since α > π/4. -/
theorem wrong_sin_sq_alpha {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : 1 / 2 < Real.cos (alpha κ) ^ 2 := by
  have h := cos_two_alpha hκ
  rw [Real.cos_two_mul'] at h
  nlinarith [Real.sin_sq_add_cos_sq (alpha κ)]

/-- +2r cos φ in place of −2r cos φ: false at r = 1, φ = 0, 0 against 4. -/
theorem wrong_norm_pol_sub_one_sq (r φ : ℝ) : ‖pol r φ - 1‖ ^ 2 = r ^ 2 + 2 * r * Real.cos φ + 1 := by
  rw [Complex.sq_norm, normSq_apply]
  simp only [sub_re, sub_im, one_re, one_im, pol_re, pol_im]
  linear_combination r ^ 2 * Real.sin_sq_add_cos_sq φ

/-- 0 ≤ δ in place of 0 < δ: false at δ = 0, κ = π/8, R = 1, x = 1 ∈ Σ⁺. -/
theorem wrong_Sig_ne_one {κ δ R : ℝ} (hδ : 0 ≤ δ) {x : ℂ} (hx : x ∈ Sig κ δ R) : x ≠ 1 := by
  rintro rfl
  have := hx.2.2.2.2
  simp at this
  linarith

/-- κ < 2π in place of κ < π/4: false at κ = 3π/2, δ = 1, R = 1, where α = π and x = −1 ∈ Σ⁺. -/
theorem wrong_Sig_ne_neg_one {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (2 * Real.pi)) {x : ℂ} (hx : x ∈ Sig κ δ R) :
    x ≠ -1 := by
  rintro rfl
  have h := hx.2.2.2.1
  rw [arg_neg_one] at h
  linarith [alpha_lt hκ, Real.pi_pos]

/-- x ≠ 1 in place of x ≠ 0: false at δ = 0, κ = π/8, R = 1, x = 1. -/
theorem wrong_Sig_ne_zero {κ δ R : ℝ} {x : ℂ} (hx : x ∈ Sig κ δ R) : x ≠ 1 :=
  norm_pos_iff.1 hx.1

/-- 0 ≤ δ in place of 0 < δ: false at δ = 0, κ = π/8, R = 1, r = 1, φ = 0, where Q = 0. -/
theorem wrong_Q_pos_of_mem {κ δ R r φ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 ≤ δ)
    (h : pol r φ ∈ Sig κ δ R) : 0 < Q r φ :=
  Q_pos (Sig_ne_one hδ h) (Sig_ne_neg_one hκ h)

/-- δ < 4 in place of δ < ¼: false at κ = π/8, δ = 3, R = 3, x = 3, t = 1, where |e^{iα} − 1| < 1.12 < 3/2. -/
theorem wrong_ray_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 4) {x : ℂ}
    (hx : x ∈ Sig κ δ R) {t : ℝ} (h0 : 0 < t) (h1 : t ≤ ‖x‖) : pol t (alpha κ) ∈ Sig κ δ R := by
  have hα1 := alpha_gt hκ
  have hα2 := alpha_lt hκ
  have harg : arg (pol t (alpha κ)) = alpha κ :=
    arg_pol h0 (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
  refine ⟨by rw [norm_pol h0.le]; exact h0, by rw [norm_pol h0.le]; exact h1.trans hx.2.1,
    by rw [harg]; linarith [Real.pi_pos], by rw [harg], ?_⟩
  have hs := sin_sq_alpha hκ
  have hq : 1 / 2 < ‖pol t (alpha κ) - 1‖ ^ 2 := by
    rw [norm_pol_sub_one_sq]
    nlinarith [sq_nonneg (t - Real.cos (alpha κ)), Real.sin_sq_add_cos_sq (alpha κ)]
  nlinarith [norm_nonneg (pol t (alpha κ) - 1), hδ.1, hδ.2]

/-- ψ ≤ π in place of ψ ≤ α: false at κ = π/8, δ = 1/10, R = 1, x = ½, ψ = π, where arg(−½) = π > α. -/
theorem wrong_arc_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) {x : ℂ} (hx : x ∈ Sig κ δ R) {ψ : ℝ}
    (h0 : arg x ≤ ψ) (h1 : ψ ≤ Real.pi) : pol ‖x‖ ψ ∈ Sig κ δ R := by
  have hα2 := alpha_lt hκ
  have hr := hx.1
  have hφ := hx.2.2.1
  have harg : arg (pol ‖x‖ ψ) = ψ :=
    arg_pol hr (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
  refine ⟨by rw [norm_pol hr.le]; exact hr, by rw [norm_pol hr.le]; exact hx.2.1,
    by rw [harg]; linarith, by rw [harg]; exact h1, ?_⟩
  have hc : Real.cos ψ ≤ Real.cos (arg x) :=
    Real.cos_le_cos_of_nonneg_of_le_pi hφ (by linarith [Real.pi_pos]) h0
  have hsq : ‖x - 1‖ ^ 2 ≤ ‖pol ‖x‖ ψ - 1‖ ^ 2 := by
    conv_lhs => rw [← pol_norm_arg x]
    rw [norm_pol_sub_one_sq, norm_pol_sub_one_sq]
    nlinarith
  have := (pow_le_pow_iff_left₀ (norm_nonneg _) (norm_nonneg _) two_ne_zero).1 hsq
  exact hx.2.2.2.2.trans this

/-- x in place of 0: false at x = 1. -/
theorem wrong_Ppath_zero (κ : ℝ) (x : ℂ) : Ppath κ x 0 = x := by
  simp [Ppath, pol]

/-- ‖x‖ in place of the length: false at κ = π/8, x = 1, where P_x(1) = e^{iα}. -/
theorem wrong_Ppath_end {κ : ℝ} {x : ℂ} (h : arg x ≤ alpha κ) : Ppath κ x ‖x‖ = x := by
  unfold Ppath plen
  split_ifs with h1
  · have e1 : ‖x‖ + (alpha κ - arg x) = ‖x‖ := by linarith
    have e2 : alpha κ = arg x := by linarith
    rw [e1, e2]
    exact pol_norm_arg x
  · have e : alpha κ - (‖x‖ + (alpha κ - arg x) - ‖x‖) = arg x := by ring
    rw [e]
    exact pol_norm_arg x

/-- arg P_x in place of P_x: false at κ = π/8, x = 1, where arg jumps from arg 0 = 0 to α at τ = 0. -/
theorem wrong_Ppath_continuous (κ : ℝ) (x : ℂ) : Continuous (fun τ => arg (Ppath κ x τ)) := by
  unfold Ppath
  refine Continuous.if_le (by unfold pol; fun_prop) (by unfold pol; fun_prop) continuous_id
    continuous_const fun τ hτ => ?_
  rw [show τ = ‖x‖ from hτ, sub_self, sub_zero]

/-- 0 ≤ τ in place of 0 < τ: false at τ = 0, κ = π/8, δ = 1/10, R = 1, x = ½, where P_x(0) = 0 ∉ Σ⁺. -/
theorem wrong_Ppath_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4)) {x : ℂ}
    (hx : x ∈ Sig κ δ R) {τ : ℝ} (h0 : 0 ≤ τ) (h1 : τ ≤ plen κ x) : Ppath κ x τ ∈ Sig κ δ R := by
  unfold Ppath
  split_ifs with h
  · exact ray_mem hκ hδ hx h0 h
  · unfold plen at h1
    exact arc_mem hκ hx (by linarith) (by linarith)

/-- Icc in place of Ioc: false at κ = π/8, δ = 1/10, R = 1, x = ½, where Re Φ(0) = 0 in Mathlib (log 0 = 0) and Re
Φ(P_x(τ)) < 0 for small τ > 0. The true script's `ha.1.le` and `hb.1.le` are written `show 0 ≤ a by linarith [ha.1]`,
which holds on either interval, so the script fails where it needs 0 < a, not on a field name. -/
theorem wrong_lemmaB81 {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4)) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : MonotoneOn (fun τ => (Phi (Ppath κ x τ)).re) (Icc 0 (plen κ x)) := by
  intro a ha b hb hab
  have hc := (cos_two_alpha hκ).le
  have hr := hx.1
  simp only
  unfold Ppath
  by_cases hbr : b ≤ ‖x‖
  · rw [ite_eq_left (hab.trans hbr), ite_eq_left hbr, re_Phi_pol (show (0 : ℝ) ≤ a by linarith [ha.1]),
      re_Phi_pol (show (0 : ℝ) ≤ b by linarith [hb.1])]
    exact ray_mono hc ha.1 hab
  · rw [ite_eq_right hbr, re_Phi_pol hr.le]
    have hb2 := hb.2
    unfold plen at hb2
    have hQb := Q_pos_of_mem hκ hδ.1 (arc_mem hκ hx (ψ := alpha κ - (b - ‖x‖)) (by linarith)
      (by linarith))
    have hψ0 : 0 ≤ alpha κ - (b - ‖x‖) := by linarith [hx.2.2.1]
    have hα2 := alpha_lt hκ
    by_cases har : a ≤ ‖x‖
    · rw [ite_eq_left har, re_Phi_pol (show (0 : ℝ) ≤ a by linarith [ha.1])]
      exact (ray_mono hc ha.1 har).trans (arc_anti hψ0 (by linarith) hα2.le hQb)
    · rw [ite_eq_right har, re_Phi_pol hr.le]
      exact arc_anti hψ0 (by linarith) (by linarith) hQb

/-- Icc in place of Ioc: false at κ = π/8, δ = 1/10, R = 1, x = ½, where log 0 = 0 and Re log(τe^{iα}) = ln τ < 0.
The true script's `ha.1.le` and `hb.1.le` are written as in `wrong_lemmaB81`. -/
theorem wrong_lemmaB81_log {κ δ R : ℝ} {x : ℂ} (hx : x ∈ Sig κ δ R) :
    MonotoneOn (fun τ => (log (Ppath κ x τ)).re) (Icc 0 (plen κ x)) := by
  intro a ha b hb hab
  have hr := hx.1
  simp only [log_re]
  unfold Ppath
  apply Real.log_le_log
  · split_ifs
    · rw [norm_pol (show (0 : ℝ) ≤ a by linarith [ha.1])]; exact ha.1
    · rw [norm_pol hr.le]; exact hr
  · split_ifs with h1 h2 h2
    · rw [norm_pol (show (0 : ℝ) ≤ a by linarith [ha.1]), norm_pol (show (0 : ℝ) ≤ b by linarith [hb.1])]; exact hab
    · rw [norm_pol (show (0 : ℝ) ≤ a by linarith [ha.1]), norm_pol hr.le]; exact h1
    · exact absurd (lt_of_not_ge h1) (not_lt.2 (hab.trans h2))
    · simp only [norm_pol hr.le, le_rfl]

/-- n ≤ 0 in place of 0 ≤ n: false at n = −1, κ = π/8, δ = 1/10, R = 1, x = ½, τ = 1/10, where Re Φ(P_x(τ)) < Re Φ(x)
gives a kernel above 1. -/
theorem wrong_kernel_le_one {κ δ R n : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4))
    {x : ℂ} (hx : x ∈ Sig κ δ R) (hn : n ≤ 0) {τ : ℝ} (hτ : τ ∈ Ioc 0 (plen κ x)) :
    ‖exp (-(n * (Phi x - Phi (Ppath κ x τ))))‖ ≤ 1 := by
  have hL : plen κ x ∈ Ioc 0 (plen κ x) := ⟨hτ.1.trans_le hτ.2, le_rfl⟩
  have h := lemmaB81 hκ hδ hx hτ hL hτ.2
  simp only [Ppath_end hx.2.2.2.1] at h
  rw [norm_exp, Real.exp_le_one_iff, neg_re, re_ofReal_mul, sub_re]
  nlinarith

/-- n ≤ 0 in place of 0 ≤ n: false at n = −1, κ = π/8, δ = 1/10, R = 1, x = ½, τ = 1/10, where the kernel is 5. -/
theorem wrong_bkernel_le_one {κ δ R n : ℝ} {x : ℂ} (hx : x ∈ Sig κ δ R) (hn : n ≤ 0) {τ : ℝ}
    (hτ : τ ∈ Ioc 0 (plen κ x)) : ‖exp (-(n * (log x - log (Ppath κ x τ))))‖ ≤ 1 := by
  have hL : plen κ x ∈ Ioc 0 (plen κ x) := ⟨hτ.1.trans_le hτ.2, le_rfl⟩
  have h := lemmaB81_log hx hτ hL hτ.2
  simp only [Ppath_end hx.2.2.2.1] at h
  rw [norm_exp, Real.exp_le_one_iff, neg_re, re_ofReal_mul, sub_re]
  nlinarith

/-- +2 Re u in place of −2 Re u: false at u = 1, 0 against 4. -/
theorem wrong_normSq_one_sub (u : ℂ) : normSq (1 - u) = normSq u + 1 + 2 * u.re := by
  simp only [normSq_apply, sub_re, sub_im, one_re, one_im]
  ring

/-- ½ in place of ¼: false at z = 2, ½ ln(4/3) against ln(4/3). -/
theorem wrong_re_Phi_log_ratio {z : ℂ} (hz : z ≠ 0) (h1 : 1 - z ^ 2 ≠ 0) :
    (Phi z).re = Real.log (normSq (z ^ 2) / normSq (1 - z ^ 2)) / 2 := by
  rw [re_Phi, Real.log_div (by simpa using pow_ne_zero 2 hz) (by simpa using h1),
    ← Complex.sq_norm, ← Complex.sq_norm (1 - z ^ 2), norm_pow, ← pow_mul, Real.log_pow,
    Real.log_pow]
  push_cast
  ring

/-- Re z² = 1 in place of ½: false at z = 1/√2, where Re Φ = 0. -/
theorem wrong_re_Phi_eq_zero_iff {z : ℂ} (hz : z ≠ 0) (h1 : 1 - z ^ 2 ≠ 0) :
    (Phi z).re = 0 ↔ (z ^ 2).re = 1 := by
  have ha : 0 < normSq (z ^ 2) := normSq_pos.2 (pow_ne_zero 2 hz)
  have hb : 0 < normSq (1 - z ^ 2) := normSq_pos.2 h1
  rw [re_Phi_log_ratio hz h1]
  constructor
  · intro h
    have hq : Real.log (normSq (z ^ 2) / normSq (1 - z ^ 2)) = 0 := by linarith
    rcases Real.log_eq_zero.1 hq with h0 | h0 | h0
    · exact absurd h0 (div_pos ha hb).ne'
    · rw [div_eq_one_iff_eq hb.ne', normSq_one_sub] at h0
      linarith
    · linarith [div_pos ha hb]
  · intro h
    have hq : normSq (z ^ 2) / normSq (1 - z ^ 2) = 1 := by
      rw [div_eq_one_iff_eq hb.ne', normSq_one_sub]
      linarith
    rw [hq, Real.log_one, zero_div]

/-- Re z² < 1 in place of ½: false at z = 9/10, where Re Φ = ln 0.9 − ½ ln 0.19 > 0. -/
theorem wrong_re_Phi_neg_iff {z : ℂ} (hz : z ≠ 0) (h1 : 1 - z ^ 2 ≠ 0) :
    (Phi z).re < 0 ↔ (z ^ 2).re < 1 := by
  have ha : 0 < normSq (z ^ 2) := normSq_pos.2 (pow_ne_zero 2 hz)
  have hb : 0 < normSq (1 - z ^ 2) := normSq_pos.2 h1
  rw [re_Phi_log_ratio hz h1, div_neg_iff, Real.log_neg_iff (div_pos ha hb), div_lt_one hb,
    normSq_one_sub]
  constructor
  · rintro (⟨-, h⟩ | ⟨h, -⟩)
    · norm_num at h
    · linarith
  · intro h
    exact Or.inr ⟨by linarith, by norm_num⟩

/-- cos φ in place of cos 2φ: false at r = 1, φ = π/2, −1 against 0. -/
theorem wrong_re_sq_pol (r φ : ℝ) : (pol r φ ^ 2).re = r ^ 2 * Real.cos φ := by
  rw [pow_two, mul_re, pol_re, pol_im, Real.cos_two_mul']
  ring

/-- 2c(r) in place of c(r): false at r = 1, φ = π/6, where Re(e^{iπ/3}) = ½ and 2c(1) = π/3. -/
theorem wrong_antiStokes_polar {r φ : ℝ} (hr : 0 < r) (h0 : 0 ≤ φ) (h1 : φ ≤ Real.pi / 2)
    (hne : pol r φ ≠ 1) : (Phi (pol r φ)).re = 0 ↔ 1 ≤ 2 * r ^ 2 ∧ φ = 2 * curve r := by
  have hz : pol r φ ≠ 0 := by
    intro h; have := norm_pol hr.le φ; rw [h, norm_zero] at this; linarith
  have hm : pol r φ ≠ -1 := by
    intro h
    have := arg_pol hr (φ := φ) (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
    rw [h, arg_neg_one] at this
    linarith [Real.pi_pos]
  have h1z : 1 - pol r φ ^ 2 ≠ 0 := by
    have e : 1 - pol r φ ^ 2 = (1 - pol r φ) * (1 + pol r φ) := by ring
    rw [e]
    refine mul_ne_zero (sub_ne_zero.2 (Ne.symm hne)) ?_
    intro h
    exact hm (by linear_combination h)
  rw [re_Phi_eq_zero_iff hz h1z, re_sq_pol]
  have hr2 : 0 < r ^ 2 := by positivity
  constructor
  · intro h
    have hc : Real.cos (2 * φ) = 1 / (2 * r ^ 2) := by field_simp; linarith
    have hle : 1 ≤ 2 * r ^ 2 := by nlinarith [Real.cos_le_one (2 * φ)]
    refine ⟨hle, ?_⟩
    unfold curve
    rw [← hc, Real.arccos_cos (by linarith) (by linarith)]
    ring
  · rintro ⟨hle, he⟩
    have hy0 : 0 < 1 / (2 * r ^ 2) := by positivity
    have hy1 : 1 / (2 * r ^ 2) ≤ 1 := by rw [div_le_one (by positivity)]; exact hle
    have e : 2 * φ = Real.arccos (1 / (2 * r ^ 2)) := by rw [he, curve]; ring
    rw [e, Real.cos_arccos (by linarith) hy1]
    field_simp

/-- 1 ≤ |x|² in place of 1 ≤ 2|x|²: false at κ = π/8, δ = 1/10, R = 1, x = 1/√2, where Re Φ = 0 and c = 0. -/
theorem wrong_antiStokes_Sig {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : (Phi x).re = 0 ↔ 1 ≤ ‖x‖ ^ 2 ∧ arg x = curve ‖x‖ := by
  have hne := Sig_ne_one hδ hx
  have h := antiStokes_polar hx.1 hx.2.2.1 (hx.2.2.2.1.trans (alpha_lt hκ).le)
    (by rw [pol_norm_arg]; exact hne)
  rwa [pol_norm_arg] at h

/-- c(1) in place of c(1/√2): false, c(1) = π/6. -/
theorem wrong_curve_start : curve 1 = 0 := by
  have h : 2 * (1 / √2) ^ 2 = 1 := by
    rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]; norm_num
  rw [curve, h, div_one, Real.arccos_one, zero_div]

/-- 0 < c(r): false at r = 1/√2, where c = 0. -/
theorem wrong_curve_nonneg (r : ℝ) : 0 < curve r := by
  unfold curve; linarith [Real.arccos_nonneg (1 / (2 * r ^ 2))]

/-- π/6 in place of π/4: false at r = 10, where c ≈ 0.783. -/
theorem wrong_curve_lt {r : ℝ} (hr : 0 < r) : curve r < Real.pi / 6 := by
  have : Real.arccos (1 / (2 * r ^ 2)) < Real.pi / 2 :=
    Real.arccos_lt_pi_div_two.2 (by positivity)
  unfold curve; linarith

/-- ½ ≤ r in place of 1/√2 ≤ r: false at r = ½. -/
theorem wrong_two_sq_ge {r : ℝ} (hr : 1 / 2 ≤ r) : 1 ≤ 2 * r ^ 2 := by
  have h0 : 0 ≤ 1 / √2 := by positivity
  have := pow_le_pow_left₀ h0 hr 2
  rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)] at this
  linarith

/-- [½, ∞) in place of [1/√2, ∞): false, c = 0 on [½, 1/√2]. -/
theorem wrong_curve_strictMonoOn : StrictMonoOn curve (Ici (1 / 2)) := by
  intro a ha b hb hab
  have ha' := two_sq_ge ha
  have hb' := two_sq_ge hb
  have ha0 : 0 < a := lt_of_lt_of_le (by positivity) ha
  have hlt : 1 / (2 * b ^ 2) < 1 / (2 * a ^ 2) :=
    one_div_lt_one_div_of_lt (by positivity) (by nlinarith)
  have hmem : ∀ c : ℝ, 1 ≤ 2 * c ^ 2 → 1 / (2 * c ^ 2) ∈ Icc (-1 : ℝ) 1 := fun c hc =>
    ⟨by linarith [(by positivity : (0 : ℝ) < 1 / (2 * c ^ 2))],
      by rw [div_le_one (by linarith)]; exact hc⟩
  have := Real.strictAntiOn_arccos (hmem b hb') (hmem a ha') hlt
  unfold curve; linarith

/-- [0, ∞) in place of (0, ∞): false at r = 0, where c(0) = π/4 in Mathlib (1/0 = 0) and c = 0 on (0, ½]. -/
theorem wrong_curve_continuousOn : ContinuousOn curve (Ici 0) := by
  unfold curve
  refine (Real.continuous_arccos.comp_continuousOn ?_).div_const 2
  exact continuousOn_const.div (by fun_prop) fun r hr => by
    have : (0 : ℝ) < r := hr; positivity

/-- π/2 in place of π/4: false, the limit is π/4. -/
theorem wrong_curve_tendsto : Tendsto curve atTop (𝓝 (Real.pi / 2)) := by
  have h : Tendsto (fun r : ℝ => 1 / (2 * r ^ 2)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop ((tendsto_pow_atTop two_ne_zero).const_mul_atTop two_pos)
  have := ((Real.continuous_arccos.tendsto 0).comp h).div_const 2
  rw [Real.arccos_zero, show Real.pi / 2 / 2 = Real.pi / 4 by ring] at this
  exact this

/-- 1/10 in place of 2/25: false at z = 1/√2, where |z − 1|² = 3/2 − √2 ≈ 0.086. -/
theorem wrong_norm_sub_one_sq_of_re {z : ℂ} (h : (z ^ 2).re = 1 / 2) (hX : 0 ≤ z.re) :
    1 / 10 ≤ ‖z - 1‖ ^ 2 := by
  rw [Complex.sq_norm, normSq_apply]
  rw [pow_two, mul_re] at h
  simp only [sub_re, sub_im, one_re, one_im]
  have h7 : 7 / 10 ≤ z.re := by nlinarith [sq_nonneg z.im]
  nlinarith [sq_nonneg z.im]

/-- ½ ≤ r in place of 1/√2 ≤ r: false at κ = π/8, δ = 1/10, R = 1, r = ½, where Re Φ(½) = ln ½ − ½ ln ¾ < 0. -/
theorem wrong_curve_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4)) {r : ℝ}
    (h1 : 1 / 2 ≤ r) (h2 : r ≤ R) :
    pol r (curve r) ∈ Sig κ δ R ∧ (Phi (pol r (curve r))).re = 0 := by
  have hr : 0 < r := lt_of_lt_of_le (by positivity) h1
  have hc0 := curve_nonneg r
  have hc1 := curve_lt hr
  have hα := alpha_gt hκ
  have harg : arg (pol r (curve r)) = curve r :=
    arg_pol hr (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos])
  have hre : (pol r (curve r) ^ 2).re = 1 / 2 := by
    rw [re_sq_pol]
    have hy1 : 1 / (2 * r ^ 2) ≤ 1 := by rw [div_le_one (by positivity)]; exact two_sq_ge h1
    rw [show 2 * curve r = Real.arccos (1 / (2 * r ^ 2)) by unfold curve; ring,
      Real.cos_arccos (by linarith [(by positivity : (0 : ℝ) < 1 / (2 * r ^ 2))]) hy1]
    field_simp
  have hX : 0 ≤ (pol r (curve r)).re := by
    rw [pol_re]
    exact mul_nonneg hr.le (Real.cos_nonneg_of_mem_Icc ⟨by linarith [Real.pi_pos], by linarith⟩)
  have hd := norm_sub_one_sq_of_re hre hX
  have hmem : pol r (curve r) ∈ Sig κ δ R := by
    refine ⟨by rw [norm_pol hr.le]; exact hr, by rw [norm_pol hr.le]; exact h2,
      by rw [harg]; exact hc0, by rw [harg]; linarith, ?_⟩
    nlinarith [norm_nonneg (pol r (curve r) - 1), hδ.1, hδ.2]
  refine ⟨hmem, ?_⟩
  rw [antiStokes_polar hr hc0 (by linarith [Real.pi_pos]) (Sig_ne_one hδ.1 hmem)]
  exact ⟨two_sq_ge h1, rfl⟩

/-- ½ in place of 1/√2: false at r = ½. -/
theorem wrong_one_le_two_sq_iff {r : ℝ} (hr : 0 < r) : 1 ≤ 2 * r ^ 2 ↔ 1 / 2 ≤ r := by
  refine ⟨fun h => ?_, two_sq_ge⟩
  by_contra hc
  have := pow_lt_pow_left₀ (lt_of_not_ge hc) hr.le two_ne_zero
  rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)] at this
  linarith

/-- 2c(r) in place of c(r): false at κ = π/8, δ = 1/10, R = 1, x = e^{iπ/6}, where Re Φ = 0. -/
theorem wrong_lemmaB82_antiStokes {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : (Phi x).re = 0 ↔ ∃ r, 1 / √2 ≤ r ∧ x = pol r (2 * curve r) := by
  rw [antiStokes_Sig hκ hδ hx]
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨‖x‖, (one_le_two_sq_iff hx.1).1 h1, ?_⟩
    rw [← h2]
    exact (pol_norm_arg x).symm
  · rintro ⟨r, hr, rfl⟩
    have hr0 : 0 < r := lt_of_lt_of_le (by positivity) hr
    rw [norm_pol hr0.le, arg_pol hr0 (by linarith [curve_nonneg r, Real.pi_pos])
      (by linarith [curve_lt hr0, Real.pi_pos])]
    exact ⟨two_sq_ge hr, rfl⟩

/-- κ < 2π in place of κ < π/4: false at κ = π, δ = 1/10, R = 1, x = e^{3iπ/4}. -/
theorem wrong_re_pos_of_Sig {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (2 * Real.pi)) {x : ℂ} (hx : x ∈ Sig κ δ R) :
    0 < x.re := by
  have h : |arg x| < Real.pi / 2 := by
    rw [abs_of_nonneg hx.2.2.1]; exact hx.2.2.2.1.trans_lt (alpha_lt hκ)
  rcases abs_arg_lt_pi_div_two_iff.1 h with h | h
  · exact h
  · exact absurd h (Sig_ne_zero hx)

/-- +arg in place of −arg: false at z = 1 + i, where 1 − z⁻² = 1 + i/2. -/
theorem wrong_im_wC (z : ℂ) : (wC z).im = arg (1 - (z ^ 2)⁻¹) / 2 := by
  simp [wC, log_im, neg_div]

/-- Φ + iπ/2 in place of Φ − iπ/2: false at z = 1 + i. -/
theorem wrong_chi_upper {z : ℂ} (hz : z ∈ Qup) : wC z = Phi z + Real.pi / 2 * I := by
  rw [Phi_upper hz]; ring

/-- X < 2 in place of X < 1: false at X = 3/2, where w is real and Φ − iπ/2 has Im −π. -/
theorem wrong_chi_seg {X : ℝ} (h0 : 0 < X) (h1 : X < 2) : wC X = Phi X - Real.pi / 2 * I := by
  have hX2 : 0 < 1 - X ^ 2 := by nlinarith
  have hneg : 1 - (X ^ 2)⁻¹ < 0 := by
    rw [sub_neg, one_lt_inv₀ (by positivity)]; nlinarith
  have e : 1 - ((X : ℂ) ^ 2)⁻¹ = ((1 - (X ^ 2)⁻¹ : ℝ) : ℂ) := by push_cast; ring
  have hl : Real.log |1 - (X ^ 2)⁻¹| = Real.log (1 - X ^ 2) - 2 * Real.log X := by
    rw [abs_of_neg hneg, show -(1 - (X ^ 2)⁻¹) = (1 - X ^ 2) / X ^ 2 by field_simp; ring,
      Real.log_div hX2.ne' (by positivity), Real.log_pow]
    push_cast; ring
  apply Complex.ext
  · rw [Phi_real h0 h1, wC, e]
    simp only [neg_re, div_ofNat_re, log_re, norm_real, Real.norm_eq_abs, sub_re, ofReal_re,
      mul_re, I_re, I_im, mul_zero, mul_one, sub_zero, div_ofNat_im, ofReal_im, zero_div]
    rw [hl]; ring
  · have hpi : ((Real.pi : ℂ) / 2 * I).im = Real.pi / 2 := by simp
    rw [Phi_real h0 h1, wC, e, div_ofNat_im, neg_im, log_im, arg_ofReal_of_neg hneg, sub_im,
      ofReal_im, hpi]
    ring

/-- w + iπ in place of w: false at every x > 1, the limit being w(x). -/
theorem wrong_chi_edge {x : ℝ} (hx : 1 < x) :
    Tendsto (fun z => Phi z - Real.pi / 2 * I) (𝓝[Qup] (x : ℂ)) (𝓝 (wC x + Real.pi * I)) := by
  have h := (Phi_up hx).sub_const ((Real.pi : ℂ) / 2 * I)
  rw [add_sub_cancel_right, ← wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hx)] at h
  exact h

/-- 0 ≤ δ in place of 0 < δ: false at δ = 0, κ = π/8, R = 1, where 1 ∈ Σ⁺, w(1) = 0 and |w| → ∞ at 1. -/
theorem wrong_chi_continuousOn {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 ≤ δ) :
    ContinuousOn wC (Sig κ δ R) := by
  intro z hz
  have hz0 := Sig_ne_zero hz
  have hre := re_pos_of_Sig hκ hz
  have hg : ContinuousAt (fun z : ℂ => 1 - (z ^ 2)⁻¹) z :=
    continuousAt_const.sub ((continuousAt_id.pow 2).inv₀ (pow_ne_zero 2 hz0))
  have hmaps : MapsTo (fun z : ℂ => 1 - (z ^ 2)⁻¹) (Sig κ δ R) {w : ℂ | 0 ≤ w.im} := by
    intro y hy
    simp only [mem_ofPred_eq]
    rw [im_one_sub_inv_sq]
    exact div_nonneg (mul_nonneg (mul_nonneg zero_le_two (re_pos_of_Sig hκ hy).le)
      (arg_nonneg_iff.1 hy.2.2.1)) (normSq_nonneg _)
  have hlog : ContinuousWithinAt log {w : ℂ | 0 ≤ w.im} (1 - (z ^ 2)⁻¹) := by
    by_cases hs : 1 - (z ^ 2)⁻¹ ∈ slitPlane
    · exact (continuousAt_clog hs).continuousWithinAt
    · rw [mem_slitPlane_iff, not_or, not_lt, not_not] at hs
      refine continuousWithinAt_log_of_re_neg_of_im_zero (lt_of_le_of_ne hs.1 ?_) hs.2
      intro h0
      have h1 : 1 - (z ^ 2)⁻¹ = 0 :=
        Complex.ext (by rw [zero_re]; exact h0) (by rw [zero_im]; exact hs.2)
      have h2 : z ^ 2 = 1 := inv_eq_one.1 (by linear_combination -h1)
      have h3 : (z - 1) * (z + 1) = 0 := by linear_combination h2
      rcases mul_eq_zero.1 h3 with h | h
      · exact Sig_ne_one hδ hz (by linear_combination h)
      · have : z = -1 := by linear_combination h
        rw [this] at hre
        norm_num at hre
  have hc : ContinuousWithinAt (fun y : ℂ => log (1 - (y ^ 2)⁻¹)) (Sig κ δ R) z :=
    ContinuousWithinAt.comp (f := fun y : ℂ => 1 - (y ^ 2)⁻¹) (x := z) hlog hg.continuousWithinAt
      hmaps
  exact hc.neg.div_const 2

/-- 0 < X in place of 1 < X: false at X = ½, where w = −½ ln 3. -/
theorem wrong_w_pos {X : ℝ} (hX : 0 < X) : 0 < w X := by
  have h1 : (X ^ 2)⁻¹ < 1 := inv_lt_one_of_one_lt₀ (by nlinarith)
  have h0 : 0 < (X ^ 2)⁻¹ := by positivity
  have := Real.log_neg (by linarith) (by linarith : 1 - (X ^ 2)⁻¹ < 1)
  unfold w; linarith

/-- Without 1 < Re x: false at κ = π/8, δ = 1/10, R = 1, x = ½, where Im w = −π/2. -/
theorem wrong_lemmaB82_stokes {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : (wC x).im = 0 ↔ x.im = 0 := by
  have hre := re_pos_of_Sig hκ hx
  have hx0 := Sig_ne_zero hx
  have hx1 := Sig_ne_one hδ hx
  have hn : 0 < normSq (x ^ 2) := normSq_pos.2 (pow_ne_zero 2 hx0)
  constructor
  · intro h
    rw [im_wC, neg_div, neg_eq_zero, div_eq_zero_iff, or_iff_left two_ne_zero, arg_eq_zero_iff,
      im_one_sub_inv_sq] at h
    obtain ⟨h1, h2⟩ := h
    have him : x.im = 0 := by
      have h3 : 2 * x.re * x.im = 0 := by
        rcases div_eq_zero_iff.1 h2 with h | h
        · exact h
        · exact absurd h hn.ne'
      rcases mul_eq_zero.1 h3 with h | h
      · exact absurd h (mul_ne_zero two_ne_zero hre.ne')
      · exact h
    refine ⟨him, ?_⟩
    have hxr : x = (x.re : ℂ) := Complex.ext rfl (by simp [him])
    have e : 1 - ((x.re : ℂ) ^ 2)⁻¹ = ((1 - (x.re ^ 2)⁻¹ : ℝ) : ℂ) := by push_cast; ring
    rw [hxr, e, ofReal_re, sub_nonneg, inv_le_one₀ (by positivity)] at h1
    have hne : x.re ≠ 1 := fun h => hx1 (by rw [hxr, h, ofReal_one])
    have : 1 ≤ x.re := by nlinarith
    exact lt_of_le_of_ne this (Ne.symm hne)
  · rintro ⟨him, h1⟩
    have hxr : x = (x.re : ℂ) := Complex.ext rfl (by simp [him])
    rw [hxr, wC_ofReal (by rw [abs_of_pos (by linarith)]; exact h1), ofReal_im]

/-- 0 < X in place of 1 < X: false at X = ½, where w = −½ ln 3 < 0. -/
theorem wrong_lemmaB82_stokes_pos {X : ℝ} (hX : 0 < X) : wC X = (w X : ℂ) ∧ 0 < w X :=
  ⟨wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hX), w_pos hX⟩

/-- +½ ln 2 in place of −½ ln 2: false, ln 2 ≠ 0. -/
theorem wrong_wC_I : wC I = ((Real.log 2 / 2 : ℝ) : ℂ) := by
  have e : 1 - (I ^ 2)⁻¹ = ((2 : ℝ) : ℂ) := by rw [I_sq]; norm_num
  rw [wC, e, ← ofReal_log (by norm_num)]
  push_cast
  ring

/-- 0 ≤ X in place of 0 < X: false at X = 0, κ = π/8, δ = 1/10, R = 1, since 0 ∉ Σ⁺. -/
theorem wrong_real_mem {κ δ R X : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (h0 : 0 ≤ X) (hR : X ≤ R)
    (hd : δ / 2 ≤ |X - 1|) : (X : ℂ) ∈ Sig κ δ R := by
  have harg : arg (X : ℂ) = 0 := arg_ofReal_of_nonneg h0.le
  refine ⟨by rw [norm_real, Real.norm_eq_abs, abs_of_pos h0]; exact h0,
    by rw [norm_real, Real.norm_eq_abs, abs_of_pos h0]; exact hR, by rw [harg],
    by rw [harg]; linarith [alpha_gt hκ, Real.pi_pos], ?_⟩
  rw [← ofReal_one, ← ofReal_sub, norm_real, Real.norm_eq_abs]
  exact hd

/-- ψ in place of 2ψ: false at r = 1, ψ = π/2, −1 against i. -/
theorem wrong_pol_sq (r ψ : ℝ) : pol r ψ ^ 2 = pol (r ^ 2) ψ := by
  unfold pol
  rw [mul_pow, ← Complex.exp_nat_mul]
  push_cast
  ring_nf

/-- ψ ≤ π/2 in place of ψ ≤ α: false at κ = π/8, δ = 1/10, R = 1, r = 1, ψ = π/2, n = 1, where arg i > α. -/
theorem wrong_udir_mem {κ δ R r ψ n : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4))
    (hr : 0 < r) (hR : r ≤ R) (hψ : ψ ∈ Ioc (Real.pi / 4) (Real.pi / 2)) (hn : 0 < n) :
    pol r ψ ∈ Sig κ δ R ∧ arg (pol r ψ ^ 2 / n) = 2 * ψ ∧
      2 * ψ ∈ Ioc (Real.pi / 2) (Real.pi / 2 + κ) := by
  have hα := alpha_lt hκ
  have hψ2 : 2 * ψ ∈ Ioc (Real.pi / 2) (Real.pi / 2 + κ) :=
    ⟨by linarith [hψ.1], by have := hψ.2; unfold alpha at this; linarith⟩
  have harg : arg (pol r ψ) = ψ :=
    arg_pol hr (by linarith [hψ.1, Real.pi_pos]) (by linarith [hψ.2, Real.pi_pos])
  have hc : Real.cos (2 * ψ) < 0 := by
    have := Real.cos_lt_cos_of_nonneg_of_le_pi (by linarith [Real.pi_pos])
      (by linarith [hκ.2, hψ2.2, Real.pi_pos]) hψ2.1
    rwa [Real.cos_pi_div_two] at this
  have hs : 1 / 2 < Real.sin ψ ^ 2 := by
    rw [Real.cos_two_mul'] at hc
    nlinarith [Real.sin_sq_add_cos_sq ψ]
  refine ⟨⟨by rw [norm_pol hr.le]; exact hr, by rw [norm_pol hr.le]; exact hR,
    by rw [harg]; linarith [hψ.1, Real.pi_pos], by rw [harg]; exact hψ.2, ?_⟩, ?_, hψ2⟩
  · have hq : 1 / 2 < ‖pol r ψ - 1‖ ^ 2 := by
      rw [norm_pol_sub_one_sq]
      nlinarith [sq_nonneg (r - Real.cos ψ), Real.sin_sq_add_cos_sq ψ]
    nlinarith [norm_nonneg (pol r ψ - 1), hδ.1, hδ.2]
  · have e : pol r ψ ^ 2 / n = pol (r ^ 2 / n) (2 * ψ) := by
      rw [pol_sq]; unfold pol; push_cast; ring
    rw [e, arg_pol (by positivity) (by linarith [hψ2.1, Real.pi_pos])
      (by linarith [hψ2.2, hκ.2, Real.pi_pos])]

end DSS.LemmaB8

end
