import DSS.KoebeSqrt

/-!
# Koebe's quarter theorem from the area theorem (#1329, leankoebe; notes/NO_ECHO_LARGE_D.md, Theorem A, Lemma 1)

`AreaThm` is the area theorem in the form needed: if `G z = z + s₁ + s₂/z + τ(1/z)/z²` with `τ` holomorphic on the unit
disc is one to one on `|z| > 1`, then `|s₂| ≤ 1`. It is proved in `DSS/KoebeArea.lean` (`areaThm`); here it is a
hypothesis of each theorem, so that this file does not depend on the proof of the area theorem.

* `omission`: `φ` holomorphic on the unit disc, `φ 0 = 1`, `g y = y φ(1/y)` one to one on `|y| > 1` and omitting `w`
  there: `|φ'(0) − w| ≤ 2`. (Square root of `φ(v) − w v`, and `AreaThm` for `z s(1/z²)`.)
* `koebe_quarter`: `f` holomorphic and one to one on the unit disc, `f 0 = 0`, `f'(0) = 1`, `w` not a value:
  `1/4 ≤ |w|`.
* `koebe_distortion`: `G` holomorphic and one to one on `B(c, d)` without zero there: `d |G'(c)| ≤ 4 |G(c)|`.
  With `G = ζ − 1, ζ, ζ + κ` this is the bound `|a_i| ≤ 4/d` of Lemma 1.
-/

namespace DSS.Koebe

open Complex Set Metric

/-- `z + s₁ + s₂/z + τ(1/z)/z²`. -/
noncomputable def Gfun (s₁ s₂ : ℂ) (τ : ℂ → ℂ) (z : ℂ) : ℂ := z + s₁ + s₂ * z⁻¹ + (z⁻¹) ^ 2 * τ z⁻¹

/-- The area theorem in the form used here (proved as `areaThm` in `DSS/KoebeArea.lean`). -/
def AreaThm : Prop :=
  ∀ (s₁ s₂ : ℂ) (τ : ℂ → ℂ), DifferentiableOn ℂ τ (ball 0 1) →
    InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖} → ‖s₂‖ ≤ 1

theorem outside_facts {z : ℂ} (hz : 1 < ‖z‖) :
    z ≠ 0 ∧ z⁻¹ ∈ ball (0 : ℂ) 1 ∧ (z⁻¹) ^ 2 ∈ ball (0 : ℂ) 1 ∧ z⁻¹ ≠ 0 := by
  have hz0 : z ≠ 0 := by rintro rfl; simp at hz; linarith
  have h1 : ‖z⁻¹‖ < 1 := by
    rw [norm_inv]; exact inv_lt_one_of_one_lt₀ hz
  refine ⟨hz0, by simpa using h1, ?_, inv_ne_zero hz0⟩
  simp only [mem_ball, dist_zero_right, norm_pow]
  exact pow_lt_one₀ (norm_nonneg _) h1 two_ne_zero

theorem omission (hA : AreaThm) {φ : ℂ → ℂ} (hφ : DifferentiableOn ℂ φ (ball 0 1)) (hφ0 : φ 0 = 1)
    (hinj : InjOn (fun y => y * φ y⁻¹) {y | 1 < ‖y‖}) {w : ℂ}
    (homit : ∀ y : ℂ, 1 < ‖y‖ → y * φ y⁻¹ ≠ w) : ‖deriv φ 0 - w‖ ≤ 2 := by
  set Ψ : ℂ → ℂ := fun v => φ v - w * v with hΨdef
  have hΨ : DifferentiableOn ℂ Ψ (ball 0 1) := hφ.sub (differentiableOn_id.const_mul w)
  have hΨ0 : Ψ 0 = 1 := by simp [hΨdef, hφ0]
  have hne : ∀ v ∈ ball (0 : ℂ) 1, Ψ v ≠ 0 := by
    intro v hv hΨv
    by_cases hv0 : v = 0
    · rw [hv0, hΨ0] at hΨv; exact one_ne_zero hΨv
    · have hvn : 1 < ‖v⁻¹‖ := by
        rw [norm_inv]; exact one_lt_inv₀ (norm_pos_iff.2 hv0) |>.2 (by simpa using hv)
      apply homit v⁻¹ hvn
      rw [inv_inv]
      have : φ v = w * v := by simpa [hΨdef, sub_eq_zero] using hΨv
      rw [this]; field_simp
  obtain ⟨s, hs, hs0, hs2, hs'⟩ := exists_sqrt hΨ hne hΨ0
  obtain ⟨κ, hκ, hκs⟩ := taylor2 hs
  set s₂ := deriv s 0 with hs₂
  set τ : ℂ → ℂ := fun u => u * κ (u ^ 2) with hτdef
  have hτ : DifferentiableOn ℂ τ (ball 0 1) := by
    refine differentiableOn_id.mul (hκ.comp (differentiableOn_id.pow 2) ?_)
    intro u hu
    simp only [mem_ball, dist_zero_right, norm_pow] at hu ⊢
    exact pow_lt_one₀ (norm_nonneg _) hu two_ne_zero
  set Gs : ℂ → ℂ := fun z => z * s ((z⁻¹) ^ 2) with hGs
  have hGG : ∀ z : ℂ, 1 < ‖z‖ → Gfun 0 s₂ τ z = Gs z := by
    intro z hz
    obtain ⟨hz0, -, hz2, -⟩ := outside_facts hz
    simp only [Gfun, hGs, hτdef]
    rw [hκs _ hz2, hs0]
    field_simp
    ring
  have hsq : ∀ z : ℂ, 1 < ‖z‖ → Gs z ^ 2 = (z ^ 2) * φ ((z ^ 2)⁻¹) - w := by
    intro z hz
    obtain ⟨hz0, -, hz2, -⟩ := outside_facts hz
    simp only [hGs]
    rw [mul_pow, hs2 _ hz2]
    simp only [hΨdef]
    rw [inv_pow]
    field_simp
  have hn2 : ∀ z : ℂ, 1 < ‖z‖ → 1 < ‖z ^ 2‖ := by
    intro z hz; rw [norm_pow]; exact one_lt_pow₀ hz two_ne_zero
  have hInj : InjOn Gs {z | 1 < ‖z‖} := by
    intro z hz z' hz' hzz
    have hz : 1 < ‖z‖ := hz
    have hz' : 1 < ‖z'‖ := hz'
    have hsq2 : (z ^ 2) * φ ((z ^ 2)⁻¹) = (z' ^ 2) * φ ((z' ^ 2)⁻¹) := by
      have e1 := hsq z hz
      have e2 := hsq z' hz'
      rw [hzz] at e1
      linear_combination e2 - e1
    have hy := hinj (hn2 z hz) (hn2 z' hz') hsq2
    rcases sq_eq_sq_iff_eq_or_eq_neg.1 hy with h | h
    · exact h
    · exfalso
      have h' : z' = -z := by linear_combination h
      have hneg : Gs z' = - Gs z := by
        simp only [hGs, h', inv_neg, neg_sq]
        ring
      have h0 : Gs z = 0 := by
        have := hzz.trans hneg
        linear_combination this / 2
      have := hsq z hz
      rw [h0] at this
      exact homit (z ^ 2) (hn2 z hz) (by linear_combination -this)
  have hArea := hA 0 s₂ τ hτ (by
    intro z hz z' hz' h
    exact hInj hz hz' (by rwa [hGG z hz, hGG z' hz'] at h))
  have hderΨ : deriv Ψ 0 = deriv φ 0 - w := by
    have h1 : HasDerivAt φ (deriv φ 0) 0 :=
      (hφ.differentiableAt (isOpen_ball.mem_nhds (mem_ball_self one_pos))).hasDerivAt
    have h2 : HasDerivAt Ψ (deriv φ 0 - w * 1) 0 := h1.sub ((hasDerivAt_id 0).const_mul w)
    simpa using h2.deriv
  have h2s : deriv φ 0 - w = 2 * s₂ := by rw [hs', hderΨ]; ring
  rw [h2s, norm_mul]
  norm_num
  linarith

theorem phi_setup {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1)) (hinj : InjOn f (ball 0 1))
    (h0 : f 0 = 0) (h1 : deriv f 0 = 1) :
    ∃ φ : ℂ → ℂ, DifferentiableOn ℂ φ (ball 0 1) ∧ φ 0 = 1 ∧
      deriv φ 0 = -deriv (dslope f 0) 0 ∧ (∀ y : ℂ, 1 < ‖y‖ → y * φ y⁻¹ = (f y⁻¹)⁻¹) ∧
      (∀ y : ℂ, 1 < ‖y‖ → f y⁻¹ ≠ 0) ∧ InjOn (fun y => y * φ y⁻¹) {y | 1 < ‖y‖} := by
  have hb0 : ball (0 : ℂ) 1 ∈ nhds (0 : ℂ) := isOpen_ball.mem_nhds (mem_ball_self one_pos)
  set q : ℂ → ℂ := dslope f 0 with hq
  have hqd : DifferentiableOn ℂ q (ball 0 1) := (differentiableOn_dslope hb0).2 hf
  have hq0 : q 0 = 1 := by rw [hq, dslope_same, h1]
  have hqv : ∀ v ∈ ball (0 : ℂ) 1, v ≠ 0 → q v = v⁻¹ * f v := by
    intro v _ hv
    rw [hq, dslope_of_ne _ hv, slope_def_field, h0]
    simp [div_eq_inv_mul]
  have hfne : ∀ v ∈ ball (0 : ℂ) 1, v ≠ 0 → f v ≠ 0 := by
    intro v hv hv0 hfv
    exact hv0 (hinj hv (mem_ball_self one_pos) (by rw [hfv, h0]))
  have hqne : ∀ v ∈ ball (0 : ℂ) 1, q v ≠ 0 := by
    intro v hv
    by_cases hv0 : v = 0
    · rw [hv0, hq0]; exact one_ne_zero
    · rw [hqv v hv hv0]; exact mul_ne_zero (inv_ne_zero hv0) (hfne v hv hv0)
  set φ : ℂ → ℂ := fun u => (q u)⁻¹ with hφ
  have hg : ∀ y : ℂ, 1 < ‖y‖ → y * φ y⁻¹ = (f y⁻¹)⁻¹ := by
    intro y hy
    obtain ⟨hy0, hyb, -, hyi⟩ := outside_facts hy
    simp only [hφ]
    rw [hqv _ hyb hyi]
    field_simp
  refine ⟨φ, hqd.inv hqne, by simp [hφ, hq0], ?_, hg, ?_, ?_⟩
  · have h := ((hqd.differentiableAt hb0).hasDerivAt).inv (by rw [hq0]; exact one_ne_zero)
    rw [show deriv φ 0 = _ from h.deriv, hq0]
    simp
  · intro y hy
    obtain ⟨-, hyb, -, hyi⟩ := outside_facts hy
    exact hfne _ hyb hyi
  · intro y hy y' hy' h
    have hy : 1 < ‖y‖ := hy
    have hy' : 1 < ‖y'‖ := hy'
    simp only [hg y hy, hg y' hy'] at h
    have h2 := inv_injective h
    have := hinj (outside_facts hy).2.1 (outside_facts hy').2.1 h2
    exact inv_injective this

/-- **Bieberbach's bound** `|a₂| ≤ 2` (from `AreaThm`): `a₂ = (dslope f 0)'(0)` is the second Taylor coefficient. -/
theorem bieberbach_a2 (hA : AreaThm) {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) :
    ‖deriv (dslope f 0) 0‖ ≤ 2 := by
  obtain ⟨φ, hφd, hφ0, hφ', hg, hgne, hginj⟩ := phi_setup hf hinj h0 h1
  have := omission hA hφd hφ0 hginj (w := 0) (by
    intro y hy; rw [hg y hy]; exact inv_ne_zero (hgne y hy))
  rw [hφ', sub_zero, norm_neg] at this
  exact this

/-- **Koebe's quarter theorem** (from `AreaThm`): a one to one `f` on the unit disc with `f 0 = 0`, `f'(0) = 1`
omits no `w` with `|w| < 1/4`. -/
theorem koebe_quarter (hA : AreaThm) {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) {w : ℂ}
    (hw : ∀ z ∈ ball (0 : ℂ) 1, f z ≠ w) : 1 / 4 ≤ ‖w‖ := by
  obtain ⟨φ, hφd, hφ0, hφ', hg, hgne, hginj⟩ := phi_setup hf hinj h0 h1
  have hw0 : w ≠ 0 := by
    intro h; exact hw 0 (mem_ball_self one_pos) (by rw [h0, h])
  have hA0 := omission hA hφd hφ0 hginj (w := 0) (by
    intro y hy; rw [hg y hy]; exact inv_ne_zero (hgne y hy))
  have hA1 := omission hA hφd hφ0 hginj (w := w⁻¹) (by
    intro y hy h
    rw [hg y hy] at h
    exact hw _ (outside_facts hy).2.1 (inv_injective h))
  have h4 : ‖w⁻¹‖ ≤ 4 := by
    have : w⁻¹ = deriv φ 0 - 0 - (deriv φ 0 - w⁻¹) := by ring
    calc ‖w⁻¹‖ = ‖(deriv φ 0 - 0) - (deriv φ 0 - w⁻¹)‖ := by rw [← this]
      _ ≤ ‖deriv φ 0 - 0‖ + ‖deriv φ 0 - w⁻¹‖ := norm_sub_le _ _
      _ ≤ 4 := by linarith
  rw [norm_inv] at h4
  have hwn : 0 < ‖w‖ := norm_pos_iff.2 hw0
  rw [inv_le_comm₀ hwn (by norm_num)] at h4
  linarith

/-- **Distortion** (Lemma 1): `G` one to one and without zero on `B(c, d)`: `d |G'(c)| ≤ 4 |G(c)|`. -/
theorem koebe_distortion (hA : AreaThm) {G : ℂ → ℂ} {c : ℂ} {d : ℝ} (hd : 0 < d)
    (hG : DifferentiableOn ℂ G (ball c d)) (hinj : InjOn G (ball c d))
    (hne : ∀ z ∈ ball c d, G z ≠ 0) : d * ‖deriv G c‖ ≤ 4 * ‖G c‖ := by
  by_cases h0 : deriv G c = 0
  · rw [h0]; simp
  set a := deriv G c with ha
  set f : ℂ → ℂ := fun u => (G (c + d * u) - G c) / (d * a) with hf
  have hda : (d : ℂ) * a ≠ 0 := mul_ne_zero (by exact_mod_cast hd.ne') h0
  have hmaps : ∀ u ∈ ball (0 : ℂ) 1, c + d * u ∈ ball c d := by
    intro u hu
    simp only [mem_ball, dist_eq_norm, add_sub_cancel_left, norm_mul, sub_zero,
      Complex.norm_real, Real.norm_eq_abs, abs_of_pos hd] at hu ⊢
    nlinarith
  have hfd : DifferentiableOn ℂ f (ball 0 1) := by
    refine DifferentiableOn.div_const (DifferentiableOn.sub_const ?_ _) _
    exact hG.comp (by fun_prop) hmaps
  have hfinj : InjOn f (ball 0 1) := by
    intro u hu u' hu' h
    simp only [hf] at h
    have h2 : G (c + d * u) = G (c + d * u') := by
      have := (div_left_inj' hda).1 h
      linear_combination this
    have := hinj (hmaps u hu) (hmaps u' hu') h2
    have hd0 : (d : ℂ) ≠ 0 := by exact_mod_cast hd.ne'
    exact mul_left_cancel₀ hd0 (add_left_cancel this)
  have hf0 : f 0 = 0 := by simp [hf]
  have hf1 : deriv f 0 = 1 := by
    have hGat : HasDerivAt G a ((fun u : ℂ => c + d * u) 0) := by
      simpa [ha] using (hG.differentiableAt (isOpen_ball.mem_nhds (mem_ball_self hd))).hasDerivAt
    have hin : HasDerivAt (fun u : ℂ => c + d * u) ((d : ℂ) * 1) 0 :=
      ((hasDerivAt_id (0 : ℂ)).const_mul (d : ℂ)).const_add c
    have hcomp := (hGat.comp (0 : ℂ) hin)
    have := ((hcomp.sub_const (G c)).div_const ((d : ℂ) * a)).deriv
    simp only [Function.comp_def] at this
    rw [show f = fun u => (G (c + d * u) - G c) / (d * a) from hf, this]
    have hd0 : (d : ℂ) ≠ 0 := by exact_mod_cast hd.ne'
    field_simp
  have hw : ∀ z ∈ ball (0 : ℂ) 1, f z ≠ -(G c) / (d * a) := by
    intro z hz h
    simp only [hf] at h
    have := (div_left_inj' hda).1 h
    exact hne _ (hmaps z hz) (by linear_combination this)
  have := koebe_quarter hA hfd hfinj hf0 hf1 hw
  rw [norm_div, norm_neg, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hd] at this
  have hpos : 0 < d * ‖a‖ := mul_pos hd (norm_pos_iff.2 h0)
  rw [le_div_iff₀ hpos] at this
  linarith

end DSS.Koebe
