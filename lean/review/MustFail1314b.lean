import DSS

/-!
#1314: 32 mutated statements under the proof scripts of the true ones in `DSS/B5Geometry.lean` (Lemma 4 of
proof/B5_inner.md §3, proof/FORMAL.md row 45). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1314b.lean     -- exit 1, with 39 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The controls of the library file are proved false there and
are not broken here. Made by copying the true theorems and changing one thing in each statement (a sign, the factor
cos κ dropped, c⁺ replaced by c, a strict inequality reversed, the exponent of the direction d flipped, ...). Some
mutations give more than one error (a failed step is followed by others that depend on it); the count is Lean's.
-/

set_option autoImplicit false

namespace DSS.B5Geometry

open Complex Set
open scoped Real

noncomputable section

theorem wrong_dd_eq_exp (κ : ℝ) : dd κ = Complex.exp ((alpha κ : ℂ) * I) := by
  have h : -(alpha κ : ℂ) * I = ((-alpha κ : ℝ) : ℂ) * I := by push_cast; ring
  rw [h]
  apply Complex.ext
  · rw [Complex.exp_ofReal_mul_I_re, Real.cos_neg, alpha, Real.cos_add, Real.cos_pi_div_two,
      Real.sin_pi_div_two]
    simp [dd]
  · rw [Complex.exp_ofReal_mul_I_im, Real.sin_neg, alpha, Real.sin_add, Real.cos_pi_div_two,
      Real.sin_pi_div_two]
    simp [dd]

theorem wrong_re_dd (κ : ℝ) : (dd κ).re = Real.sin κ := rfl

theorem wrong_im_dd (κ : ℝ) : (dd κ).im = Real.cos κ := rfl

theorem wrong_norm_dd (κ : ℝ) : ‖dd κ‖ = 2 := by
  rw [dd_eq_exp, Complex.norm_exp]
  simp

section lemma4

variable {κ : ℝ}

theorem wrong_alpha_lt_pi (hκ1 : κ ≤ π / 4) : alpha κ < π / 2 := by
  unfold alpha; linarith [Real.pi_pos]

theorem wrong_sin_pos_κ (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : Real.sin κ < 0 :=
  Real.sin_pos_of_pos_of_lt_pi hκ0 (by linarith [Real.pi_pos])

theorem wrong_cos_pos_κ (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : Real.cos κ < 0 :=
  Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩

theorem wrong_sin_le_κ (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : Real.sin (π / 4) < Real.sin κ :=
  Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos]) hκ1

theorem wrong_inSector_iff (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) (U : ℂ) :
    InSector κ U ↔ U.im ≤ 0 ∧ 0 ≤ U.re * Real.cos κ + U.im * Real.sin κ := by
  have hs := sin_pos_κ hκ0 hκ1
  have hc := cos_pos_κ hκ0 hκ1
  have hα := alpha_lt_pi hκ1
  by_cases hU : U = 0
  · subst hU
    simp [InSector, alpha]
    linarith [Real.pi_pos]
  have hρ : 0 < ‖U‖ := norm_pos_iff.2 hU
  have hre : U.re = ‖U‖ * Real.cos (arg U) := (Complex.norm_mul_cos_arg U).symm
  have him : U.im = ‖U‖ * Real.sin (arg U) := (Complex.norm_mul_sin_arg U).symm
  have hcomb : U.re * Real.cos κ - U.im * Real.sin κ = ‖U‖ * Real.cos (arg U + κ) := by
    rw [hre, him, Real.cos_add]; ring
  have hθ1 := Complex.neg_pi_lt_arg U
  have hθ2 := Complex.arg_le_pi U
  constructor
  · rintro ⟨h1, h2⟩
    constructor
    · rw [him]
      have : Real.sin (arg U) ≤ 0 := Real.sin_nonpos_of_nonpos_of_neg_pi_le h2 hθ1.le
      nlinarith
    · rw [hcomb]
      have : 0 ≤ Real.cos (arg U + κ) :=
        Real.cos_nonneg_of_mem_Icc ⟨by unfold alpha at h1; linarith, by linarith [Real.pi_pos]⟩
      positivity
  · rintro ⟨h1, h2⟩
    rw [hcomb] at h2
    have hcos : 0 ≤ Real.cos (arg U + κ) := nonneg_of_mul_nonneg_right h2 hρ
    have hsin : Real.sin (arg U) ≤ 0 := by
      rw [him] at h1
      by_contra hn
      push Not at hn
      nlinarith
    have hle : arg U ≤ 0 := by
      by_contra hn
      push Not at hn
      rcases hθ2.lt_or_eq with hlt | heq
      · have := Real.sin_pos_of_pos_of_lt_pi hn hlt
        linarith
      · rw [heq, add_comm, Real.cos_add_pi] at hcos
        linarith
    refine ⟨?_, hle⟩
    by_contra hn
    push Not at hn
    unfold alpha at hn
    have : Real.cos (arg U + κ) < 0 := by
      rw [← Real.cos_neg]
      exact Real.cos_neg_of_pi_div_two_lt_of_lt (by linarith) (by linarith [Real.pi_pos])
    linarith

theorem wrong_normSq_move (κ : ℝ) (U : ℂ) (s : ℝ) :
    ‖U + (s : ℂ) * dd κ‖ ^ 2 =
      ‖U‖ ^ 2 + 2 * s * (U.re * Real.sin κ + U.im * Real.cos κ) + s ^ 2 := by
  rw [Complex.sq_norm, Complex.normSq_apply, Complex.sq_norm, Complex.normSq_apply]
  simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
    Complex.ofReal_im, re_dd, im_dd]
  nlinarith [Real.sin_sq_add_cos_sq κ]

theorem wrong_cc_eq (κ : ℝ) (U : ℂ) : cc κ U = ((starRingEnd ℂ) U * dd κ).re / ‖U‖ := by
  simp only [cc, Complex.mul_re, Complex.conj_re, Complex.conj_im, re_dd, im_dd]
  congr 1
  ring

theorem wrong_lin_le (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) :
    U.re * Real.sin κ + U.im * Real.cos κ ≤ Real.sin κ * ‖U‖ / 2 := by
  have h := ((inSector_iff hκ0 hκ1 U).1 hU).1
  have hc := cos_pos_κ hκ0 hκ1
  have hs := sin_pos_κ hκ0 hκ1
  have := Complex.re_le_norm U
  nlinarith

theorem wrong_cc_le_sin (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) :
    cc κ U ≤ Real.sin κ / 2 := by
  have hs := sin_pos_κ hκ0 hκ1
  by_cases h0 : U = 0
  · simp [cc, h0, hs.le]
  · have hρ : 0 < ‖U‖ := norm_pos_iff.2 h0
    unfold cc
    rw [div_le_iff₀ hρ]
    exact lin_le hκ0 hκ1 hU

theorem wrong_cos_mul_le_norm_move (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) {s : ℝ}
    (hs : 0 ≤ s) : ‖U‖ ≤ ‖U + (s : ℂ) * dd κ‖ := by
  have hc := cos_pos_κ hκ0 hκ1
  have hsn := sin_pos_κ hκ0 hκ1
  have hP := lin_le hκ0 hκ1 hU
  have hsq := normSq_move κ U s
  set P := U.re * Real.sin κ + U.im * Real.cos κ with hPdef
  have hρ := norm_nonneg U
  have hρ2 : ‖U‖ ^ 2 = U.re ^ 2 + U.im ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; ring
  have hsc := Real.sin_sq_add_cos_sq κ
  by_contra hn
  push Not at hn
  have hN := norm_nonneg (U + (s : ℂ) * dd κ)
  have h1 : ‖U + (s : ℂ) * dd κ‖ ^ 2 < (Real.cos κ * ‖U‖) ^ 2 := by nlinarith
  rcases le_or_gt P 0 with hP0 | hP0
  · nlinarith [sq_nonneg ‖U‖, mul_nonneg hs (neg_nonneg.2 hP0), Real.cos_sq_le_one κ]
  · have hP2 : P ^ 2 ≤ (Real.sin κ * ‖U‖) ^ 2 := by
      apply pow_le_pow_left₀ hP0.le hP
    nlinarith [sq_nonneg (s - P)]

theorem wrong_sq_norm_move_eq (U : ℂ) (hU : U ≠ 0) (κ s : ℝ) :
    ‖U + (s : ℂ) * dd κ‖ ^ 2 = ‖U‖ ^ 2 * (1 + 2 * cc κ U * (s / ‖U‖) + (s / ‖U‖) ^ 2) := by
  have hρ : 0 < ‖U‖ := norm_pos_iff.2 hU
  rw [normSq_move]
  unfold cc
  field_simp

end lemma4

section moves

variable {κ r Z : ℝ}

theorem wrong_re_move (κ : ℝ) (U : ℂ) (s l : ℝ) :
    ((l : ℂ) * (U + (s : ℂ) * dd κ)).re = l * (U.re + s * Real.sin κ) := by
  simp only [Complex.mul_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_im,
    Complex.add_im, re_dd, im_dd]
  ring

theorem wrong_im_move (κ : ℝ) (U : ℂ) (s l : ℝ) :
    ((l : ℂ) * (U + (s : ℂ) * dd κ)).im = l * (U.im + s * Real.cos κ) := by
  simp only [Complex.mul_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_im,
    Complex.add_im, re_dd, im_dd]
  ring

theorem wrong_wcal_sector (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {V : ℂ} (hV : V ∈ Wcal κ r Z) : InSector κ (-V) := by
  obtain ⟨U, ⟨-, -, hU⟩, s, l, hs, hl, rfl, -⟩ := hV
  have hc := cos_pos_κ hκ0 hκ1
  rw [inSector_iff hκ0 hκ1] at hU ⊢
  obtain ⟨h1, h2⟩ := hU
  rw [re_move, im_move]
  constructor
  · have h3 : 0 ≤ l * (s * Real.cos κ - U.im) :=
      mul_nonneg (by linarith) (by nlinarith [mul_nonneg hs hc.le])
    nlinarith [h3]
  · have : l * (U.re - s * Real.sin κ) * Real.cos κ - l * (U.im - s * Real.cos κ) * Real.sin κ =
        l * (U.re * Real.cos κ - U.im * Real.sin κ) := by ring
    rw [this]
    exact mul_nonneg (by linarith) h2

theorem wrong_norm_move (κ : ℝ) (U : ℂ) {s l : ℝ} (hl : 0 ≤ l) :
    ‖(l : ℂ) * (U + (s : ℂ) * dd κ)‖ = ‖U + (s : ℂ) * dd κ‖ := by
  rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hl]

theorem wrong_wcal_norm_ge (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {V : ℂ} (hV : V ∈ Wcal κ r Z) :
    1 / Z ≤ ‖V‖ := by
  obtain ⟨U, ⟨h1, -, hU⟩, s, l, hs, hl, rfl, -⟩ := hV
  have hc := cos_pos_κ hκ0 hκ1
  rw [norm_move κ U (by linarith)]
  have h2 := cos_mul_le_norm_move hκ0 hκ1 hU hs
  have h3 : Real.cos κ / Z ≤ Real.cos κ * ‖U‖ := by
    rw [div_eq_mul_one_div]
    exact mul_le_mul_of_nonneg_left h1 hc.le
  have h4 := norm_nonneg (U + (s : ℂ) * dd κ)
  nlinarith

theorem wrong_wcal_z_form (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) (hr : 0 < r) (_hZ : 0 < Z) {V : ℂ}
    (hV : V ∈ Wcal κ r Z) :
    r ≤ ‖V⁻¹‖ ∧ ‖V⁻¹‖ ≤ Z ∧ 0 ≤ arg V⁻¹ ∧ arg V⁻¹ ≤ alpha κ := by
  have hc := cos_pos_κ hκ0 hκ1
  have hn := wcal_norm_ge hκ0 hκ1 hV
  have hsec := wcal_sector hκ0 hκ1 hV
  have hnorm : ‖V‖ ≤ 1 / r := by
    obtain ⟨U, -, s, l, -, -, -, h⟩ := hV; exact h
  have hVpos : 0 < ‖V‖ := lt_of_lt_of_le (by positivity) hn
  have hVne : V ≠ 0 := norm_pos_iff.1 hVpos
  rw [norm_inv]
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [le_inv_comm₀ hr hVpos]
    simpa using hnorm
  · rw [inv_le_comm₀ hVpos (by positivity)]
    simpa [inv_div] using hn
  · rw [Complex.arg_inv]
    simp only [ne_of_lt (by linarith [hsec.2, Real.pi_pos] : arg V < π), ↓reduceIte]
    linarith [hsec.2]
  · rw [Complex.arg_inv]
    simp only [ne_of_lt (by linarith [hsec.2, Real.pi_pos] : arg V < π), ↓reduceIte]
    linarith [hsec.1]

theorem wrong_mplus_subset (hκ1 : κ ≤ π / 4) (hr : 0 < r) {z : ℂ} (hz : z ∈ Mplus κ r Z) :
    z ∈ Wcal κ r Z := by
  obtain ⟨h1, h2, h3, h4⟩ := hz
  have hz0 : 0 < ‖z‖ := lt_of_lt_of_le hr h1
  have hne : z ≠ 0 := norm_pos_iff.1 hz0
  have hα := alpha_lt_pi hκ1
  have harg : arg z⁻¹ = -arg z := by
    rw [Complex.arg_inv]
    simp only [ne_of_lt (by linarith : arg z < π), ↓reduceIte]
  have hN : z⁻¹ ∈ Ncal κ r Z := by
    refine ⟨?_, ?_, ?_, ?_⟩
    · rw [norm_inv, one_div]; exact inv_anti₀ hz0 h2
    · rw [norm_inv, one_div]; exact inv_anti₀ hr h1
    · rw [harg]; linarith
    · rw [harg]; linarith
  refine ⟨z⁻¹, hN, 0, 1, le_rfl, le_rfl, by simp, hN.2.1⟩

theorem wrong_wcal_move_d {V : ℂ} (hV : V ∈ Wcal κ r Z) {s : ℝ} (hs : s ≤ 0)
    (hle : ‖V + (s : ℂ) * dd κ‖ ≤ 1 / r) : V + (s : ℂ) * dd κ ∈ Wcal κ r Z := by
  obtain ⟨U, hU, s', l, hs', hl, rfl, -⟩ := hV
  have hl0 : (l : ℂ) ≠ 0 := by exact_mod_cast (by linarith : l ≠ 0)
  refine ⟨U, hU, s' + s / l, l, by positivity, hl, ?_, hle⟩
  push_cast
  field_simp
  ring

theorem wrong_wcal_move_scale {V : ℂ} (hV : V ∈ Wcal κ r Z) {l' : ℝ} (hl' : 0 ≤ l')
    (hle : ‖(l' : ℂ) * V‖ ≤ 1 / r) : (l' : ℂ) * V ∈ Wcal κ r Z := by
  obtain ⟨U, hU, s', l, hs', hl, rfl, -⟩ := hV
  refine ⟨U, hU, s', l' * l, hs', by nlinarith, ?_, hle⟩
  push_cast
  ring

end moves

section kernel

variable {κ : ℝ}

theorem wrong_norm_exp_move (κ : ℝ) (U : ℂ) (s : ℝ) :
    ‖Complex.exp (((U + (s : ℂ) * dd κ) - U) / 2)‖ = Real.exp ((Real.sin κ / 2) * s) := by
  rw [Complex.norm_exp]
  congr 1
  simp [re_dd]
  ring

theorem wrong_exp_neg_le_quad {t : ℝ} (ht : 0 ≤ t) : Real.exp (-t) ≤ 1 - t + t ^ 2 / 3 := by
  let h : ℝ → ℝ := fun t => 1 - t + t ^ 2 / 2 - Real.exp (-t)
  have hd : ∀ x : ℝ, HasDerivAt h (-1 + x + Real.exp (-x)) x := by
    intro x
    have h1 : HasDerivAt (fun t : ℝ => 1 - t + t ^ 2 / 2 - Real.exp (-t))
        (-1 + (2 * x ^ 1 : ℝ) / 2 - (Real.exp (-x) * -1)) x :=
      (((hasDerivAt_id x).const_sub 1).add ((hasDerivAt_pow 2 x).div_const 2)).sub (hasDerivAt_neg x).exp
    convert h1 using 1
    simp
  have hmono : MonotoneOn h (Ici 0) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
    · exact fun x _ => (hd x).continuousAt.continuousWithinAt
    · exact fun x _ => (hd x).differentiableAt.differentiableWithinAt
    · intro x _
      rw [(hd x).deriv]
      have := Real.add_one_le_exp (-x)
      linarith
  have := hmono (Set.mem_Ici.2 le_rfl) ht ht
  simp only [h] at this
  simp at this
  linarith

theorem wrong_ratio_le (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) (hU0 : U ≠ 0) {s : ℝ}
    (hs : 0 ≤ s) :
    ‖U‖ ^ 2 / ‖U + (s : ℂ) * dd κ‖ ^ 2 ≤ Real.exp (2 * cc κ U * s / ‖U‖) := by
  have hρ : 0 < ‖U‖ := norm_pos_iff.2 hU0
  have hc := cos_pos_κ hκ0 hκ1
  have hR : 0 < ‖U + (s : ℂ) * dd κ‖ :=
    lt_of_lt_of_le (mul_pos hc hρ) (cos_mul_le_norm_move hκ0 hκ1 hU hs)
  have hsq := sq_norm_move_eq U hU0 κ s
  set c := cc κ U with hcdef
  set x := s / ‖U‖ with hx
  have hx0 : 0 ≤ x := by positivity
  have hD : 0 < 1 - 2 * c * x + x ^ 2 := by
    have : 0 < ‖U + (s : ℂ) * dd κ‖ ^ 2 := by positivity
    rw [hsq] at this
    exact pos_of_mul_pos_right this (by positivity)  
  have hexp : 2 * max c 0 * s / ‖U‖ = 2 * max c 0 * x := by rw [hx]; ring
  rw [hexp, hsq, div_mul_eq_div_div, div_self (by positivity : ‖U‖ ^ 2 ≠ 0)]
  rcases le_or_gt c 0 with hc0 | hc0
  · rw [max_eq_right hc0]
    simp only [mul_zero, zero_mul, Real.exp_zero]
    rw [div_le_one hD]
    nlinarith [mul_nonneg (neg_nonneg.2 hc0) hx0, sq_nonneg x]
  · rw [max_eq_left hc0.le]
    have hcs := cc_le_sin hκ0 hκ1 hU
    have hsin := sin_le_κ hκ0 hκ1
    have h2 : 2 * c ^ 2 ≤ 1 := by
      have hc2 : c ≤ Real.sqrt 2 / 2 := by
        rw [← Real.sin_pi_div_four]; linarith
      have : c ^ 2 ≤ (Real.sqrt 2 / 2) ^ 2 := pow_le_pow_left₀ hc0.le hc2 2
      have h22 : (Real.sqrt 2 / 2) ^ 2 = 1 / 2 := by
        rw [div_pow, Real.sq_sqrt (by norm_num)]; norm_num
      linarith
    have hq := exp_neg_le_quad (t := 2 * c * x) (by positivity)
    have hle : Real.exp (-(2 * c * x)) ≤ 1 - 2 * c * x + x ^ 2 := by
      nlinarith [sq_nonneg x, mul_nonneg (sq_nonneg x) (sub_nonneg.2 h2)]
    rw [div_le_iff₀ hD]
    have : Real.exp (2 * c * x) * Real.exp (-(2 * c * x)) = 1 := by
      rw [← Real.exp_add]; simp
    nlinarith [Real.exp_pos (2 * c * x), Real.exp_pos (-(2 * c * x))]

theorem wrong_ccplus_le_sin (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) :
    max (cc κ U) 0 ≤ Real.sin κ / 2 :=
  max_le (cc_le_sin hκ0 hκ1 hU) (sin_pos_κ hκ0 hκ1).le

theorem wrong_sin_le_inv_sqrt_two (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : Real.sin κ ≤ 1 / 2 := by
  have := sin_le_κ hκ0 hκ1
  rw [Real.sin_pi_div_four] at this
  have h2 : Real.sqrt 2 / 2 = 1 / Real.sqrt 2 := by
    have : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
    have hp : 0 < Real.sqrt 2 := Real.sqrt_pos.2 (by norm_num)
    field_simp
    linarith
  linarith

theorem wrong_ell_eq (κ : ℝ) (U : ℂ) : ell κ U = Real.cos (beta κ) * U.re + Real.sin (beta κ) * U.im := by
  simp [ell, Complex.mul_re, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]

theorem wrong_ell_move_d (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) (U : ℂ) {s : ℝ} (hs : 0 < s) :
    ell κ U < ell κ (U + (s : ℂ) * dd κ) := by
  rw [ell_eq, ell_eq]
  simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
    Complex.ofReal_im, re_dd, im_dd]
  have : Real.sin (beta κ - κ) < 0 := by
    have h1 : beta κ - κ = (5 * π / 4 - κ / 2 - π) + π := by unfold beta; ring
    rw [h1, Real.sin_add_pi]
    have := Real.sin_pos_of_pos_of_lt_pi (x := 5 * π / 4 - κ / 2 - π) (by linarith) (by linarith [Real.pi_pos])
    linarith
  rw [Real.sin_sub] at this
  nlinarith

theorem wrong_ell_move_scale (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) (hU0 : U ≠ 0) {l : ℝ}
    (hl : 1 < l) : ell κ U < ell κ ((l : ℂ) * U) := by
  have hρ : 0 < ‖U‖ := norm_pos_iff.2 hU0
  have hneg : ell κ U < 0 := by
    rw [ell_eq, ← Complex.norm_mul_cos_arg U, ← Complex.norm_mul_sin_arg U]
    have : Real.cos (beta κ) * (‖U‖ * Real.cos (arg U)) - Real.sin (beta κ) * (‖U‖ * Real.sin (arg U)) =
        ‖U‖ * Real.cos (beta κ + arg U) := by rw [Real.cos_add]; ring
    rw [this]
    obtain ⟨hU1, hU2⟩ := hU
    unfold alpha at hU1
    have h : Real.cos (beta κ + arg U) < 0 := by
      apply Real.cos_neg_of_pi_div_two_lt_of_lt
      · unfold beta; linarith
      · unfold beta; linarith [Real.pi_pos]
    exact mul_neg_of_pos_of_neg hρ h
  have : ell κ ((l : ℂ) * U) = l * ell κ U := by
    rw [ell_eq, ell_eq]; simp; ring
  rw [this]
  nlinarith

end kernel

end

end DSS.B5Geometry
