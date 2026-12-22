import DSS

/-!
#1322: 12 mutated statements under the proof scripts of the true ones in `DSS/RobertsXiBranch.lean` (the coordinates and
the leading order of row 26(b)). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1322b.lean     -- exit 1, with 12 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying each true theorem and changing one thing in
its statement (a sign, a dropped term, a factor, an argument changed).
-/

set_option autoImplicit false

namespace DSS.RobertsXi

noncomputable section

theorem wrong_hasDerivAt_tauOf {t : ℝ} (ht : t < 0) : HasDerivAt tauOf (t⁻¹) t := by
  have h1 : HasDerivAt (fun t' : ℝ => -t') (-1) t := (hasDerivAt_neg t)
  have h2 := (Real.hasDerivAt_log (neg_ne_zero.mpr ht.ne)).comp t h1
  have h3 := h2.neg
  show HasDerivAt (fun t' => -Real.log (-t')) _ t
  exact h3.congr_deriv (by rw [inv_neg]; ring)

theorem wrong_hasDerivAt_xOf_t {t : ℝ} (ht : t < 0) (r : ℝ) : HasDerivAt (fun t' => xOf t' r) (-(r / t ^ 2)) t := by
  have h1 : HasDerivAt (fun t' : ℝ => -t') (-1) t := (hasDerivAt_neg t)
  have h2 := (h1.inv (neg_ne_zero.mpr ht.ne)).const_mul r
  unfold xOf
  simp only [div_eq_mul_inv]
  convert h2 using 1
  field_simp

theorem wrong_hasDerivAt_xOf_r {t : ℝ} (_ht : t < 0) (r : ℝ) : HasDerivAt (fun r' => xOf t r') (t⁻¹) r := by
  have h : HasDerivAt (fun r' : ℝ => r' / (-t)) (1 / (-t)) r := (hasDerivAt_id r).div_const (-t)
  have e : (-t⁻¹) = 1 / (-t) := by rw [one_div, inv_neg]
  rw [e]
  exact h

theorem wrong_xi_eq_neg_dtau {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r = Φτ := by
  have h1 : HasDerivAt (fun t' => (tauOf t', xOf t' r)) (-t⁻¹, r / t ^ 2) t :=
    (hasDerivAt_tauOf ht).prodMk (hasDerivAt_xOf_t ht r)
  have h2 : HasDerivAt (fun r' => (tauOf t, xOf t r')) (0, -t⁻¹) r :=
    (hasDerivAt_const r (tauOf t)).prodMk (hasDerivAt_xOf_r ht r)
  have e1 := (HasFDerivAt.comp_hasDerivAt (f := fun t' => (tauOf t', xOf t' r)) t hΦ h1).deriv
  have e2 := (HasFDerivAt.comp_hasDerivAt (f := fun r' => (tauOf t, xOf t r')) r hΦ h2).deriv
  have ht0 : t ≠ 0 := ht.ne
  simp only [inTR]
  rw [show (fun t' => Φ (tauOf t') (xOf t' r)) = (fun q : ℝ × ℝ => Φ q.1 q.2) ∘ (fun t' => (tauOf t', xOf t' r)) from rfl,
    show (fun r' => Φ (tauOf t) (xOf t r')) = (fun q : ℝ × ℝ => Φ q.1 q.2) ∘ (fun r' => (tauOf t, xOf t r')) from rfl,
    e1, e2]
  simp
  field_simp
  ring

theorem wrong_dt_eq {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) :
    (-t) * deriv (fun t' => inTR Φ t' r) t = Φτ - xOf t r * Φx := by
  have h1 : HasDerivAt (fun t' => (tauOf t', xOf t' r)) (-t⁻¹, r / t ^ 2) t :=
    (hasDerivAt_tauOf ht).prodMk (hasDerivAt_xOf_t ht r)
  have e1 := (HasFDerivAt.comp_hasDerivAt (f := fun t' => (tauOf t', xOf t' r)) t hΦ h1).deriv
  have ht0 : t ≠ 0 := ht.ne
  simp only [inTR]
  rw [show (fun t' => Φ (tauOf t') (xOf t' r)) = (fun q : ℝ × ℝ => Φ q.1 q.2) ∘ (fun t' => (tauOf t', xOf t' r)) from rfl,
    e1]
  simp [xOf]
  field_simp
  ring

theorem wrong_xi_eq_zero_of_ratio_near (φ : ℝ → ℝ → ℝ) (g : ℝ → ℝ) (t r : ℝ) (hr : r ≠ 0)
    (hg : DifferentiableAt ℝ g (t / r)) (hφ : ∀ᶠ q in nhds ((t, r) : ℝ × ℝ), φ q.1 q.2 = g (q.1 / q.2)) :
    t * deriv (fun t' => φ t' r) t + r * deriv (fun r' => φ t r') r = 1 := by
  have ht : Filter.Tendsto (fun t' : ℝ => (t', r)) (nhds t) (nhds ((t, r) : ℝ × ℝ)) :=
    (continuous_id.prodMk continuous_const).tendsto t
  have hr' : Filter.Tendsto (fun r' : ℝ => (t, r')) (nhds r) (nhds ((t, r) : ℝ × ℝ)) :=
    (continuous_const.prodMk continuous_id).tendsto r
  have e1 : (fun t' => φ t' r) =ᶠ[nhds t] fun t' => g (t' / r) := ht.eventually hφ
  have e2 : (fun r' => φ t r') =ᶠ[nhds r] fun r' => g (t / r') := hr'.eventually hφ
  rw [e1.deriv_eq, e2.deriv_eq]
  exact xi_ratio g t r hr hg

theorem wrong_not_ratio_near {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) {r : ℝ} (hr : r ≠ 0)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) (hne : Φx ≠ 0) :
    ¬ ∃ g : ℝ → ℝ, DifferentiableAt ℝ g (t / r) ∧
      ∀ᶠ q in nhds ((t, r) : ℝ × ℝ), inTR Φ q.1 q.2 = g (q.1 / q.2) := by
  rintro ⟨g, hg, hφ⟩
  have h0 := xi_eq_zero_of_ratio_near (inTR Φ) g t r hr hg hφ
  rw [xi_eq_neg_dtau ht r hΦ] at h0
  exact hne (neg_eq_zero.mp h0)

theorem wrong_c_mul_pi {f β x : ℝ} (hx : x ≠ 0) (hz : 1 < β ^ 2 * x ^ 2) : cLO f β x * piLO β x = f * β ^ 2 := by
  have hw : wLO β x ≠ 0 := (Real.sqrt_pos.mpr (by linarith)).ne'
  have h2 : Real.sqrt 2 ≠ 0 := by positivity
  unfold cLO piLO yLO
  field_simp

theorem wrong_xi_psi {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ) (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r))
    (n c Pi : ℝ) (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (c * Pi)) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r
      = -(Real.sqrt n * (c * Pi)) - xOf t r * Φx := by
  rw [xi_eq_neg_dtau ht r hΦ]
  linarith

theorem wrong_xi_psi_ne {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ) (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r))
    (n c Pi : ℝ) (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (c * Pi))
    (h2 : |xOf t r * Φx| ≤ Real.sqrt n * |c * Pi|) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r ≠ 0 := by
  rw [xi_psi ht r hΦ n c Pi h1]
  intro h
  have hn : 0 ≤ Real.sqrt n := Real.sqrt_nonneg n
  have : Real.sqrt n * (c * Pi) = xOf t r * Φx := by linarith
  have h3 : |Real.sqrt n * (c * Pi)| = Real.sqrt n * |c * Pi| := by rw [abs_mul, abs_of_nonneg hn]
  rw [this] at h3
  linarith

theorem wrong_xi_psi_lo {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ) (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r))
    {n f β : ℝ} (hn : 0 < n) (hf : 0 < f) (hβ : 0 < β) (hx : xOf t r ≠ 0) (hz : 1 < β ^ 2 * xOf t r ^ 2)
    (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (cLO f β (xOf t r) * piLO β (xOf t r))) (h2 : xOf t r * Φx = 0) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r = (Real.sqrt n * (f * β)) ∧
      -(Real.sqrt n * (f * β)) ≠ 0 := by
  refine ⟨?_, ?_⟩
  · rw [xi_psi ht r hΦ n _ _ h1, h2, c_mul_pi hx hz]
    ring
  · have := Real.sqrt_pos.mpr hn
    have := mul_pos hf hβ
    have := mul_pos ‹0 < Real.sqrt n› this
    exact neg_ne_zero.mpr this.ne'

theorem wrong_not_ratio_branch {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) {r : ℝ} (hr : r ≠ 0)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) {n f β : ℝ} (hn : 0 < n) (hf : 0 < f) (hβ : 0 < β)
    (hz : 1 < β ^ 2 * xOf t r ^ 2)
    (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (cLO f β (xOf t r) * piLO β (xOf t r))) (h2 : xOf t r * Φx = 1) :
    ¬ ∃ g : ℝ → ℝ, DifferentiableAt ℝ g (t / r) ∧
      ∀ᶠ q in nhds ((t, r) : ℝ × ℝ), inTR Φ q.1 q.2 = g (q.1 / q.2) := by
  have hx : xOf t r ≠ 0 := div_ne_zero hr (neg_ne_zero.mpr ht.ne)
  have hτ : Φτ = Real.sqrt n * (f * β) := by
    rw [c_mul_pi hx hz] at h1
    linarith
  refine not_ratio_near ht hr hΦ ?_
  rw [hτ]
  have := Real.sqrt_pos.mpr hn
  have := mul_pos hf hβ
  exact (mul_pos ‹0 < Real.sqrt n› this).ne'

end

end DSS.RobertsXi
