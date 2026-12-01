import DSS.LemmaB51

/-!
# Lemmas B8.1–B8.2 of proof/C_selection.md §11 (#1135, FORMAL.md row 14)

Φ = ln x − ½ ln(1 − x²) and w = −½ ln(1 − x⁻²) are `DSS.LemmaB51`'s `Phi` and `wC`, with Mathlib's principal
`Complex.log`. Fix κ ∈ (0, π/4) and δ ∈ (0, ¼), and put α = π/4 + κ/2 (`alpha`). `Sig κ δ R` is Σ⁺ with outer radius
R: 0 < |x| ≤ R, 0 ≤ arg x ≤ α and |x − 1| ≥ δ/2. The lemma's R_n = (κ₁n/ln n)^(1/2) enters only as R.

Re Φ in polar form, x = r e^{iφ} (`pol`).
- `re_Phi_pol`: Re Φ = ln r − ¼ ln Q, Q = 1 − 2r² cos 2φ + r⁴ = |1 − x²|² (`Q_eq`, `F`).
- `ray_mono`: on a ray with cos 2α ≤ 0, Re Φ is non-decreasing in r. `arc_anti`: on an arc, Re Φ is
  non-increasing in φ ∈ [0, π/2]. Both come from Q directly, without derivatives.

B8.1 (progressive paths).
- `Ppath κ x`: P_x by arc length, the ray arg = α from 0 to radius |x|, then the arc of radius |x| clockwise to
  arg x. `plen` is its length; `Ppath_zero`, `Ppath_end`, `Ppath_continuous`.
- `Ppath_mem`: P_x ⊂ Σ⁺ (`ray_mem`, `arc_mem`).
- `lemmaB81`: Re Φ is non-decreasing along P_x. `lemmaB81_log`: so is Re ln x, the b-mode phase.
- `kernel_le_one`, `bkernel_le_one`: |e^(−n(Φ(x) − Φ(s)))| ≤ 1 and |e^(−n(ln x − ln s))| ≤ 1 for s on P_x and
  real n ≥ 0.

B8.2 (Stokes geometry).
- `re_Phi_eq_zero_iff`, `re_Phi_neg_iff`: Re Φ = 0 exactly on Re x² = ½, and Re Φ < 0 exactly on Re x² < ½, the
  side of the centre.
- `lemmaB82_antiStokes`: in Σ⁺, Re Φ = 0 exactly at x = r e^{i curve(r)}, r ≥ 1/√2, with
  curve(r) = ½ arccos(1/(2r²)). `curve_start`, `curve_strictMonoOn`, `curve_lt`, `curve_tendsto`,
  `curve_continuousOn`: the curve leaves the real axis at 1/√2, and its argument rises to π/4 from below.
  `curve_mem`: it lies in Σ⁺ out to radius R.
- `chi_upper`, `chi_seg`, `chi_edge`, `chi_continuousOn`: χ⁺ := w is continuous on Σ⁺. It equals Φ − iπ/2 on the
  open upper quadrant and on (0, 1), and it is the limit of Φ − iπ/2 from above at x > 1.
- `lemmaB82_stokes`, `lemmaB82_stokes_pos`: on Σ⁺, Im χ⁺ = 0 exactly on x > 1, where χ⁺ = w(x) > 0.
- `real_mem`, `udir_mem`: Σ⁺ holds its real points with |x − 1| ≥ δ/2, and x = r e^{iψ} with ψ ∈ (π/4, α], for which
  u = x²/n has arg u = 2ψ ∈ (π/2, π/2 + κ].

Not proved here:
- Lemma B8 itself, and what B8.2 concludes for the centre-regular solution (no free fast mode, the monodromy around
  x = 1, the Stokes jump).
- The bound |x/s|^(2 Re⟨F²⟩) on the transport factor.
- Σ⁻ and χ⁻ = Φ + iπ/2, beyond `re_Phi_conj` (Re Φ is even under conjugation).
- That x = c(x) lies beyond R_n.

Controls, false statements proved false: `control_ray_below` (at α = π/6 < π/4, Re Φ falls along the ray),
`control_arc_ccw` (counterclockwise along an arc, Re Φ falls), `control_antiStokes_diag` (the diagonal arg = π/4 is
not the anti-Stokes curve), `control_stokes_imag` (off Σ⁺, Im w = 0 also on the imaginary axis, where `wC_I`
gives w = −½ ln 2 < 0).
-/

open Complex ComplexConjugate Filter Topology Set
open DSS.LemmaB51 (Phi wC w Qup Phi_upper Phi_up Phi_real wC_ofReal im_one_sub_inv_sq)

noncomputable section

namespace DSS.LemmaB8

/-! ## 1. Re Φ in polar form -/

/-- The point r e^{iφ}. -/
def pol (r φ : ℝ) : ℂ := r * exp (φ * I)

lemma pol_re (r φ : ℝ) : (pol r φ).re = r * Real.cos φ := by
  rw [pol, re_ofReal_mul, exp_ofReal_mul_I_re]

lemma pol_im (r φ : ℝ) : (pol r φ).im = r * Real.sin φ := by
  rw [pol, im_ofReal_mul, exp_ofReal_mul_I_im]

lemma norm_pol {r : ℝ} (hr : 0 ≤ r) (φ : ℝ) : ‖pol r φ‖ = r := by
  rw [pol, norm_mul, norm_exp_ofReal_mul_I, Complex.norm_of_nonneg hr, mul_one]

lemma arg_pol {r : ℝ} (hr : 0 < r) {φ : ℝ} (h1 : -Real.pi < φ) (h2 : φ ≤ Real.pi) :
    arg (pol r φ) = φ := by
  rw [pol, exp_mul_I, arg_mul_cos_add_sin_mul_I hr ⟨h1, h2⟩]

lemma pol_norm_arg (x : ℂ) : pol ‖x‖ (arg x) = x := norm_mul_exp_arg_mul_I x

/-- Q = |1 − x²|² at x = r e^{iφ}. -/
def Q (r φ : ℝ) : ℝ := 1 - 2 * r ^ 2 * Real.cos (2 * φ) + r ^ 4

lemma Q_eq (r φ : ℝ) : ‖1 - pol r φ ^ 2‖ ^ 2 = Q r φ := by
  rw [Complex.sq_norm, normSq_apply]
  simp only [sub_re, sub_im, one_re, one_im, pow_two, mul_re, mul_im, pol_re, pol_im]
  rw [Q, Real.cos_two_mul']
  linear_combination r ^ 4 * (Real.cos φ ^ 2 + Real.sin φ ^ 2 + 1) * Real.sin_sq_add_cos_sq φ

/-- Re Φ in polar coordinates: ln r − ¼ ln Q. -/
def F (r φ : ℝ) : ℝ := Real.log r - Real.log (Q r φ) / 4

theorem re_Phi (z : ℂ) : (Phi z).re = Real.log ‖z‖ - Real.log ‖1 - z ^ 2‖ / 2 := by
  simp [Phi, log_re]

theorem re_Phi_pol {r : ℝ} (hr : 0 ≤ r) (φ : ℝ) : (Phi (pol r φ)).re = F r φ := by
  rw [re_Phi, norm_pol hr, F, ← Q_eq, Real.log_pow]
  push_cast
  ring

theorem re_Phi_conj (z : ℂ) : (Phi (conj z)).re = (Phi z).re := by
  have e : 1 - conj z ^ 2 = conj (1 - z ^ 2) := by simp
  rw [re_Phi, re_Phi, norm_conj, e, norm_conj]

lemma Q_pos {r φ : ℝ} (h1 : pol r φ ≠ 1) (h2 : pol r φ ≠ -1) : 0 < Q r φ := by
  rw [← Q_eq]
  have h : 1 - pol r φ ^ 2 ≠ 0 := by
    have e : 1 - pol r φ ^ 2 = (1 - pol r φ) * (1 + pol r φ) := by ring
    rw [e]
    refine mul_ne_zero (sub_ne_zero.2 (Ne.symm h1)) ?_
    intro h
    exact h2 (by linear_combination h)
  exact pow_pos (norm_pos_iff.2 h) 2

lemma one_le_Q {t φ : ℝ} (hc : Real.cos (2 * φ) ≤ 0) : 1 ≤ Q t φ := by
  unfold Q
  nlinarith [mul_nonneg (sq_nonneg t) (neg_nonneg.2 hc), sq_nonneg (t ^ 2)]

/-! ## 2. Monotonicity on the ray and the arc -/

/-- On a ray with cos 2α ≤ 0, Re Φ is non-decreasing in r. -/
theorem ray_mono {α t₁ t₂ : ℝ} (hc : Real.cos (2 * α) ≤ 0) (h1 : 0 < t₁) (h12 : t₁ ≤ t₂) :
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

/-- On an arc, Re Φ is non-increasing in φ ∈ [0, π/2] where Q > 0. -/
theorem arc_anti {r ψ₁ ψ₂ : ℝ} (h0 : 0 ≤ ψ₂) (h21 : ψ₂ ≤ ψ₁) (h1 : ψ₁ ≤ Real.pi / 2)
    (hQ : 0 < Q r ψ₂) : F r ψ₁ ≤ F r ψ₂ := by
  have hc : Real.cos (2 * ψ₁) ≤ Real.cos (2 * ψ₂) :=
    Real.cos_le_cos_of_nonneg_of_le_pi (by linarith) (by linarith) (by linarith)
  have hle : Q r ψ₂ ≤ Q r ψ₁ := by
    unfold Q
    nlinarith [mul_nonneg (sq_nonneg r) (sub_nonneg.2 hc)]
  have h := Real.log_le_log hQ hle
  unfold F
  linarith

/-! ## 3. The domain Σ⁺ and the progressive path -/

/-- α = π/4 + κ/2. -/
def alpha (κ : ℝ) : ℝ := Real.pi / 4 + κ / 2

/-- Σ⁺ with outer radius R (the lemma takes R = R_n = (κ₁ n/ln n)^(1/2)). -/
def Sig (κ δ R : ℝ) : Set ℂ :=
  {x | 0 < ‖x‖ ∧ ‖x‖ ≤ R ∧ 0 ≤ arg x ∧ arg x ≤ alpha κ ∧ δ / 2 ≤ ‖x - 1‖}

lemma alpha_gt {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : Real.pi / 4 < alpha κ := by
  unfold alpha; linarith [hκ.1]

lemma alpha_lt {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : alpha κ < Real.pi / 2 := by
  unfold alpha; linarith [hκ.2, Real.pi_pos]

lemma cos_two_alpha {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : Real.cos (2 * alpha κ) < 0 := by
  have e : 2 * alpha κ = κ + Real.pi / 2 := by unfold alpha; ring
  rw [e, Real.cos_add_pi_div_two, neg_lt_zero]
  exact Real.sin_pos_of_pos_of_lt_pi hκ.1 (by linarith [hκ.2, Real.pi_pos])

lemma sin_sq_alpha {κ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) : 1 / 2 < Real.sin (alpha κ) ^ 2 := by
  have h := cos_two_alpha hκ
  rw [Real.cos_two_mul'] at h
  nlinarith [Real.sin_sq_add_cos_sq (alpha κ)]

lemma norm_pol_sub_one_sq (r φ : ℝ) : ‖pol r φ - 1‖ ^ 2 = r ^ 2 - 2 * r * Real.cos φ + 1 := by
  rw [Complex.sq_norm, normSq_apply]
  simp only [sub_re, sub_im, one_re, one_im, pol_re, pol_im]
  linear_combination r ^ 2 * Real.sin_sq_add_cos_sq φ

lemma Sig_ne_one {κ δ R : ℝ} (hδ : 0 < δ) {x : ℂ} (hx : x ∈ Sig κ δ R) : x ≠ 1 := by
  rintro rfl
  have := hx.2.2.2.2
  simp at this
  linarith

lemma Sig_ne_neg_one {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) {x : ℂ} (hx : x ∈ Sig κ δ R) :
    x ≠ -1 := by
  rintro rfl
  have h := hx.2.2.2.1
  rw [arg_neg_one] at h
  linarith [alpha_lt hκ, Real.pi_pos]

lemma Sig_ne_zero {κ δ R : ℝ} {x : ℂ} (hx : x ∈ Sig κ δ R) : x ≠ 0 :=
  norm_pos_iff.1 hx.1

lemma Q_pos_of_mem {κ δ R r φ : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ)
    (h : pol r φ ∈ Sig κ δ R) : 0 < Q r φ :=
  Q_pos (Sig_ne_one hδ h) (Sig_ne_neg_one hκ h)

/-- Points of the ray arg = α up to radius |x| lie in Σ⁺. -/
theorem ray_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4)) {x : ℂ}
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

/-- Points of the arc of radius |x| from arg x up to α lie in Σ⁺. -/
theorem arc_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) {x : ℂ} (hx : x ∈ Sig κ δ R) {ψ : ℝ}
    (h0 : arg x ≤ ψ) (h1 : ψ ≤ alpha κ) : pol ‖x‖ ψ ∈ Sig κ δ R := by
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

/-- The progressive path P_x, by arc length: the ray arg = α for 0 ≤ τ ≤ |x|, then the arc of radius
|x| clockwise, at angle α − (τ − |x|). -/
def Ppath (κ : ℝ) (x : ℂ) (τ : ℝ) : ℂ :=
  if τ ≤ ‖x‖ then pol τ (alpha κ) else pol ‖x‖ (alpha κ - (τ - ‖x‖))

/-- The length of P_x. -/
def plen (κ : ℝ) (x : ℂ) : ℝ := ‖x‖ + (alpha κ - arg x)

theorem Ppath_zero (κ : ℝ) (x : ℂ) : Ppath κ x 0 = 0 := by
  simp [Ppath, pol]

theorem Ppath_end {κ : ℝ} {x : ℂ} (h : arg x ≤ alpha κ) : Ppath κ x (plen κ x) = x := by
  unfold Ppath plen
  split_ifs with h1
  · have e1 : ‖x‖ + (alpha κ - arg x) = ‖x‖ := by linarith
    have e2 : alpha κ = arg x := by linarith
    rw [e1, e2]
    exact pol_norm_arg x
  · have e : alpha κ - (‖x‖ + (alpha κ - arg x) - ‖x‖) = arg x := by ring
    rw [e]
    exact pol_norm_arg x

theorem Ppath_continuous (κ : ℝ) (x : ℂ) : Continuous (Ppath κ x) := by
  unfold Ppath
  refine Continuous.if_le (by unfold pol; fun_prop) (by unfold pol; fun_prop) continuous_id
    continuous_const fun τ hτ => ?_
  rw [show τ = ‖x‖ from hτ, sub_self, sub_zero]

/-- P_x ⊂ Σ⁺. -/
theorem Ppath_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4)) {x : ℂ}
    (hx : x ∈ Sig κ δ R) {τ : ℝ} (h0 : 0 < τ) (h1 : τ ≤ plen κ x) : Ppath κ x τ ∈ Sig κ δ R := by
  unfold Ppath
  split_ifs with h
  · exact ray_mem hκ hδ hx h0 h
  · unfold plen at h1
    exact arc_mem hκ hx (by linarith) (by linarith)

/-- Lemma B8.1: Re Φ is non-decreasing along P_x. -/
theorem lemmaB81 {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4)) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : MonotoneOn (fun τ => (Phi (Ppath κ x τ)).re) (Ioc 0 (plen κ x)) := by
  intro a ha b hb hab
  have hc := (cos_two_alpha hκ).le
  have hr := hx.1
  simp only
  unfold Ppath
  by_cases hbr : b ≤ ‖x‖
  · rw [ite_eq_left (hab.trans hbr), ite_eq_left hbr, re_Phi_pol ha.1.le, re_Phi_pol hb.1.le]
    exact ray_mono hc ha.1 hab
  · rw [ite_eq_right hbr, re_Phi_pol hr.le]
    have hb2 := hb.2
    unfold plen at hb2
    have hQb := Q_pos_of_mem hκ hδ.1 (arc_mem hκ hx (ψ := alpha κ - (b - ‖x‖)) (by linarith)
      (by linarith))
    have hψ0 : 0 ≤ alpha κ - (b - ‖x‖) := by linarith [hx.2.2.1]
    have hα2 := alpha_lt hκ
    by_cases har : a ≤ ‖x‖
    · rw [ite_eq_left har, re_Phi_pol ha.1.le]
      exact (ray_mono hc ha.1 har).trans (arc_anti hψ0 (by linarith) hα2.le hQb)
    · rw [ite_eq_right har, re_Phi_pol hr.le]
      exact arc_anti hψ0 (by linarith) (by linarith) hQb

/-- The b-mode phase: Re ln x is non-decreasing along P_x. -/
theorem lemmaB81_log {κ δ R : ℝ} {x : ℂ} (hx : x ∈ Sig κ δ R) :
    MonotoneOn (fun τ => (log (Ppath κ x τ)).re) (Ioc 0 (plen κ x)) := by
  intro a ha b hb hab
  have hr := hx.1
  simp only [log_re]
  unfold Ppath
  apply Real.log_le_log
  · split_ifs
    · rw [norm_pol ha.1.le]; exact ha.1
    · rw [norm_pol hr.le]; exact hr
  · split_ifs with h1 h2 h2
    · rw [norm_pol ha.1.le, norm_pol hb.1.le]; exact hab
    · rw [norm_pol ha.1.le, norm_pol hr.le]; exact h1
    · exact absurd (lt_of_not_ge h1) (not_lt.2 (hab.trans h2))
    · simp only [norm_pol hr.le, le_rfl]

/-- The fast kernel e^(−n(Φ(x) − Φ(s))), s before x on P_x, has modulus ≤ 1 for real n ≥ 0. -/
theorem kernel_le_one {κ δ R n : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4))
    {x : ℂ} (hx : x ∈ Sig κ δ R) (hn : 0 ≤ n) {τ : ℝ} (hτ : τ ∈ Ioc 0 (plen κ x)) :
    ‖exp (-(n * (Phi x - Phi (Ppath κ x τ))))‖ ≤ 1 := by
  have hL : plen κ x ∈ Ioc 0 (plen κ x) := ⟨hτ.1.trans_le hτ.2, le_rfl⟩
  have h := lemmaB81 hκ hδ hx hτ hL hτ.2
  simp only [Ppath_end hx.2.2.2.1] at h
  rw [norm_exp, Real.exp_le_one_iff, neg_re, re_ofReal_mul, sub_re]
  nlinarith

/-- The b-mode kernel e^(−n(ln x − ln s)), s before x on P_x, has modulus ≤ 1 for real n ≥ 0. -/
theorem bkernel_le_one {κ δ R n : ℝ} {x : ℂ} (hx : x ∈ Sig κ δ R) (hn : 0 ≤ n) {τ : ℝ}
    (hτ : τ ∈ Ioc 0 (plen κ x)) : ‖exp (-(n * (log x - log (Ppath κ x τ))))‖ ≤ 1 := by
  have hL : plen κ x ∈ Ioc 0 (plen κ x) := ⟨hτ.1.trans_le hτ.2, le_rfl⟩
  have h := lemmaB81_log hx hτ hL hτ.2
  simp only [Ppath_end hx.2.2.2.1] at h
  rw [norm_exp, Real.exp_le_one_iff, neg_re, re_ofReal_mul, sub_re]
  nlinarith

/-! ## 4. The anti-Stokes curve -/

lemma normSq_one_sub (u : ℂ) : normSq (1 - u) = normSq u + 1 - 2 * u.re := by
  simp only [normSq_apply, sub_re, sub_im, one_re, one_im]
  ring

theorem re_Phi_log_ratio {z : ℂ} (hz : z ≠ 0) (h1 : 1 - z ^ 2 ≠ 0) :
    (Phi z).re = Real.log (normSq (z ^ 2) / normSq (1 - z ^ 2)) / 4 := by
  rw [re_Phi, Real.log_div (by simpa using pow_ne_zero 2 hz) (by simpa using h1),
    ← Complex.sq_norm, ← Complex.sq_norm (1 - z ^ 2), norm_pow, ← pow_mul, Real.log_pow,
    Real.log_pow]
  push_cast
  ring

/-- Re Φ = 0 exactly on Re x² = ½. -/
theorem re_Phi_eq_zero_iff {z : ℂ} (hz : z ≠ 0) (h1 : 1 - z ^ 2 ≠ 0) :
    (Phi z).re = 0 ↔ (z ^ 2).re = 1 / 2 := by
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

/-- Re Φ < 0 exactly on Re x² < ½, the side of the centre, where e^(−nΦ) is exponentially large. -/
theorem re_Phi_neg_iff {z : ℂ} (hz : z ≠ 0) (h1 : 1 - z ^ 2 ≠ 0) :
    (Phi z).re < 0 ↔ (z ^ 2).re < 1 / 2 := by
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

lemma re_sq_pol (r φ : ℝ) : (pol r φ ^ 2).re = r ^ 2 * Real.cos (2 * φ) := by
  rw [pow_two, mul_re, pol_re, pol_im, Real.cos_two_mul']
  ring

/-- The anti-Stokes curve in polar form: arg x = ½ arccos(1/(2|x|²)). -/
def curve (r : ℝ) : ℝ := Real.arccos (1 / (2 * r ^ 2)) / 2

/-- In the closed upper right quadrant, Re Φ = 0 exactly on the curve, for |x| ≥ 1/√2. -/
theorem antiStokes_polar {r φ : ℝ} (hr : 0 < r) (h0 : 0 ≤ φ) (h1 : φ ≤ Real.pi / 2)
    (hne : pol r φ ≠ 1) : (Phi (pol r φ)).re = 0 ↔ 1 ≤ 2 * r ^ 2 ∧ φ = curve r := by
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

/-- The same on Σ⁺. -/
theorem antiStokes_Sig {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : (Phi x).re = 0 ↔ 1 ≤ 2 * ‖x‖ ^ 2 ∧ arg x = curve ‖x‖ := by
  have hne := Sig_ne_one hδ hx
  have h := antiStokes_polar hx.1 hx.2.2.1 (hx.2.2.2.1.trans (alpha_lt hκ).le)
    (by rw [pol_norm_arg]; exact hne)
  rwa [pol_norm_arg] at h

theorem curve_start : curve (1 / √2) = 0 := by
  have h : 2 * (1 / √2) ^ 2 = 1 := by
    rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)]; norm_num
  rw [curve, h, div_one, Real.arccos_one, zero_div]

theorem curve_nonneg (r : ℝ) : 0 ≤ curve r := by
  unfold curve; linarith [Real.arccos_nonneg (1 / (2 * r ^ 2))]

theorem curve_lt {r : ℝ} (hr : 0 < r) : curve r < Real.pi / 4 := by
  have : Real.arccos (1 / (2 * r ^ 2)) < Real.pi / 2 :=
    Real.arccos_lt_pi_div_two.2 (by positivity)
  unfold curve; linarith

lemma two_sq_ge {r : ℝ} (hr : 1 / √2 ≤ r) : 1 ≤ 2 * r ^ 2 := by
  have h0 : 0 ≤ 1 / √2 := by positivity
  have := pow_le_pow_left₀ h0 hr 2
  rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)] at this
  linarith

theorem curve_strictMonoOn : StrictMonoOn curve (Ici (1 / √2)) := by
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

theorem curve_continuousOn : ContinuousOn curve (Ioi 0) := by
  unfold curve
  refine (Real.continuous_arccos.comp_continuousOn ?_).div_const 2
  exact continuousOn_const.div (by fun_prop) fun r hr => by
    have : (0 : ℝ) < r := hr; positivity

theorem curve_tendsto : Tendsto curve atTop (𝓝 (Real.pi / 4)) := by
  have h : Tendsto (fun r : ℝ => 1 / (2 * r ^ 2)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop ((tendsto_pow_atTop two_ne_zero).const_mul_atTop two_pos)
  have := ((Real.continuous_arccos.tendsto 0).comp h).div_const 2
  rw [Real.arccos_zero, show Real.pi / 2 / 2 = Real.pi / 4 by ring] at this
  exact this

/-- Off the disc: on Re x² = ½ with Re x ≥ 0, |x − 1|² ≥ 2/25. -/
lemma norm_sub_one_sq_of_re {z : ℂ} (h : (z ^ 2).re = 1 / 2) (hX : 0 ≤ z.re) :
    2 / 25 ≤ ‖z - 1‖ ^ 2 := by
  rw [Complex.sq_norm, normSq_apply]
  rw [pow_two, mul_re] at h
  simp only [sub_re, sub_im, one_re, one_im]
  have h7 : 7 / 10 ≤ z.re := by nlinarith [sq_nonneg z.im]
  nlinarith [sq_nonneg z.im]

/-- The anti-Stokes curve lies in Σ⁺ from 1/√2 out to radius R, and Re Φ = 0 on it. -/
theorem curve_mem {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4)) {r : ℝ}
    (h1 : 1 / √2 ≤ r) (h2 : r ≤ R) :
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

lemma one_le_two_sq_iff {r : ℝ} (hr : 0 < r) : 1 ≤ 2 * r ^ 2 ↔ 1 / √2 ≤ r := by
  refine ⟨fun h => ?_, two_sq_ge⟩
  by_contra hc
  have := pow_lt_pow_left₀ (lt_of_not_ge hc) hr.le two_ne_zero
  rw [div_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 2)] at this
  linarith

/-- Lemma B8.2, anti-Stokes part: in Σ⁺, Re Φ = 0 exactly on the curve r e^{i curve r}, r ≥ 1/√2. -/
theorem lemmaB82_antiStokes {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : (Phi x).re = 0 ↔ ∃ r, 1 / √2 ≤ r ∧ x = pol r (curve r) := by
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

/-! ## 5. The Stokes line -/

lemma re_pos_of_Sig {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) {x : ℂ} (hx : x ∈ Sig κ δ R) :
    0 < x.re := by
  have h : |arg x| < Real.pi / 2 := by
    rw [abs_of_nonneg hx.2.2.1]; exact hx.2.2.2.1.trans_lt (alpha_lt hκ)
  rcases abs_arg_lt_pi_div_two_iff.1 h with h | h
  · exact h
  · exact absurd h (Sig_ne_zero hx)

lemma im_wC (z : ℂ) : (wC z).im = -arg (1 - (z ^ 2)⁻¹) / 2 := by
  simp [wC, log_im, neg_div]

/-- On the upper quadrant χ⁺ := w is Φ − iπ/2. -/
theorem chi_upper {z : ℂ} (hz : z ∈ Qup) : wC z = Phi z - Real.pi / 2 * I := by
  rw [Phi_upper hz]; ring

/-- On (0, 1) also, w = Φ − iπ/2, with Im = −π/2. -/
theorem chi_seg {X : ℝ} (h0 : 0 < X) (h1 : X < 1) : wC X = Phi X - Real.pi / 2 * I := by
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

/-- At x > 1 the limit of Φ − iπ/2 from the upper quadrant is w(x). -/
theorem chi_edge {x : ℝ} (hx : 1 < x) :
    Tendsto (fun z => Phi z - Real.pi / 2 * I) (𝓝[Qup] (x : ℂ)) (𝓝 (wC x)) := by
  have h := (Phi_up hx).sub_const ((Real.pi : ℂ) / 2 * I)
  rw [add_sub_cancel_right, ← wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hx)] at h
  exact h

/-- χ⁺ := w is continuous on Σ⁺. With `chi_upper`, `chi_seg` and `chi_edge` it is the continuation of
Φ − iπ/2 from the upper quadrant to the real points of Σ⁺. -/
theorem chi_continuousOn {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ) :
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

/-- w > 0 on x > 1. -/
theorem w_pos {X : ℝ} (hX : 1 < X) : 0 < w X := by
  have h1 : (X ^ 2)⁻¹ < 1 := inv_lt_one_of_one_lt₀ (by nlinarith)
  have h0 : 0 < (X ^ 2)⁻¹ := by positivity
  have := Real.log_neg (by linarith) (by linarith : 1 - (X ^ 2)⁻¹ < 1)
  unfold w; linarith

/-- Lemma B8.2, Stokes part: on Σ⁺, Im χ⁺ = 0 exactly on x > 1, and there χ⁺ = w > 0. -/
theorem lemmaB82_stokes {κ δ R : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : 0 < δ) {x : ℂ}
    (hx : x ∈ Sig κ δ R) : (wC x).im = 0 ↔ x.im = 0 ∧ 1 < x.re := by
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

theorem lemmaB82_stokes_pos {X : ℝ} (hX : 1 < X) : wC X = (w X : ℂ) ∧ 0 < w X :=
  ⟨wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hX), w_pos hX⟩

/-- Off Σ⁺, on the imaginary axis: w(i) = −½ ln 2 is real and negative (main.tex, rem:stokesline). -/
theorem wC_I : wC I = ((-Real.log 2 / 2 : ℝ) : ℂ) := by
  have e : 1 - (I ^ 2)⁻¹ = ((2 : ℝ) : ℂ) := by rw [I_sq]; norm_num
  rw [wC, e, ← ofReal_log (by norm_num)]
  push_cast
  ring

/-! ## 6. What Σ⁺ contains -/

theorem real_mem {κ δ R X : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (h0 : 0 < X) (hR : X ≤ R)
    (hd : δ / 2 ≤ |X - 1|) : (X : ℂ) ∈ Sig κ δ R := by
  have harg : arg (X : ℂ) = 0 := arg_ofReal_of_nonneg h0.le
  refine ⟨by rw [norm_real, Real.norm_eq_abs, abs_of_pos h0]; exact h0,
    by rw [norm_real, Real.norm_eq_abs, abs_of_pos h0]; exact hR, by rw [harg],
    by rw [harg]; linarith [alpha_gt hκ, Real.pi_pos], ?_⟩
  rw [← ofReal_one, ← ofReal_sub, norm_real, Real.norm_eq_abs]
  exact hd

lemma pol_sq (r ψ : ℝ) : pol r ψ ^ 2 = pol (r ^ 2) (2 * ψ) := by
  unfold pol
  rw [mul_pow, ← Complex.exp_nat_mul]
  push_cast
  ring_nf

/-- The large-exponential directions: x = r e^{iψ} with ψ ∈ (π/4, α] lies in Σ⁺ for r ≤ R, and
u = x²/n has arg u = 2ψ ∈ (π/2, π/2 + κ] for n > 0. -/
theorem udir_mem {κ δ R r ψ n : ℝ} (hκ : κ ∈ Ioo 0 (Real.pi / 4)) (hδ : δ ∈ Ioo 0 (1 / 4))
    (hr : 0 < r) (hR : r ≤ R) (hψ : ψ ∈ Ioc (Real.pi / 4) (alpha κ)) (hn : 0 < n) :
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

/-! ## 7. Controls: false statements, proved false -/

/-- The ray step needs cos 2α ≤ 0: at α = π/6, Re Φ falls from r = 2 to r = 4. -/
theorem control_ray_below :
    ¬ ∀ t₁ t₂ : ℝ, 0 < t₁ → t₁ ≤ t₂ → F t₁ (Real.pi / 6) ≤ F t₂ (Real.pi / 6) := by
  intro h
  have h1 := h 2 4 (by norm_num) (by norm_num)
  have e : 2 * (Real.pi / 6) = Real.pi / 3 := by ring
  have q2 : Q 2 (Real.pi / 6) = 13 := by rw [Q, e, Real.cos_pi_div_three]; norm_num
  have q4 : Q 4 (Real.pi / 6) = 241 := by rw [Q, e, Real.cos_pi_div_three]; norm_num
  rw [F, F, q2, q4] at h1
  have l4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  have l16 : Real.log 16 = 4 * Real.log 2 := by
    rw [show (16 : ℝ) = 2 ^ 4 by norm_num, Real.log_pow]; norm_num
  have key : Real.log 16 + Real.log 13 < Real.log 241 := by
    rw [← Real.log_mul (by norm_num) (by norm_num)]
    exact Real.log_lt_log (by norm_num) (by norm_num)
  linarith

/-- The arc runs clockwise: counterclockwise from φ = 0 to π/4 at r = 2, Re Φ falls. -/
theorem control_arc_ccw : ¬ F 2 0 ≤ F 2 (Real.pi / 4) := by
  intro h
  have q0 : Q 2 0 = 9 := by rw [Q, mul_zero, Real.cos_zero]; norm_num
  have q1 : Q 2 (Real.pi / 4) = 17 := by
    rw [Q, show 2 * (Real.pi / 4) = Real.pi / 2 by ring, Real.cos_pi_div_two]; norm_num
  rw [F, F, q0, q1] at h
  have := Real.log_lt_log (by norm_num : (0 : ℝ) < 9) (by norm_num : (9 : ℝ) < 17)
  linarith

/-- The diagonal arg = π/4 is not the anti-Stokes curve: Re Φ(e^{iπ/4}) = −¼ ln 2. -/
theorem control_antiStokes_diag : (Phi (pol 1 (Real.pi / 4))).re ≠ 0 := by
  rw [re_Phi_pol zero_le_one, F, Q, show 2 * (Real.pi / 4) = Real.pi / 2 by ring,
    Real.cos_pi_div_two, Real.log_one]
  norm_num

/-- Off Σ⁺ the Stokes condition Im w = 0 also holds on the imaginary axis (`wC_I`). -/
theorem control_stokes_imag :
    ¬ ∀ z : ℂ, z ≠ 0 → z.im ≠ 0 → (wC z).im ≠ 0 := by
  intro h
  apply h I I_ne_zero (by simp)
  rw [wC_I, ofReal_im]

end DSS.LemmaB8

end
