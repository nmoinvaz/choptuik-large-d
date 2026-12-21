import Mathlib

/-!
# B5(1), Lemma 4: the geometry of the working domain (proof/B5_inner.md §3; proof/FORMAL.md row 45; #1314)

Fix κ ∈ (0, π/4], α = π/2 + κ, d = e^{−iα} = (−sin κ, −cos κ), and the radii 0 < r, 0 < Z (the note's r_n and Z_n).
In the variable U = 1/z:

* the matching domain 𝒩 = {1/Z ≤ |U| ≤ 1/r, −α ≤ arg U ≤ 0} (`Ncal`);
* the working domain 𝒲 = {λ(U + s d) : U ∈ 𝒩, s ≥ 0, λ ≥ 1, |λ(U + s d)| ≤ 1/r} (`Wcal`).

**Lemma 4** (all four parts, `Lemma 4.1` to `4.4` below):

1. 𝒲 lies in the sector −α ≤ arg U ≤ 0 (`wcal_sector`) and in |U| ≥ cos κ/Z (`wcal_norm_ge`); in z = 1/U this is
   r ≤ |z| ≤ Z/cos κ and 0 ≤ arg z ≤ α (`wcal_z_form`); and it contains 𝓜⁺ = {r ≤ |z| ≤ Z, 0 ≤ arg z ≤ α},
   that is, 1/z ∈ 𝒲 for z ∈ 𝓜⁺ (`mplus_subset`).
2. 𝒲 is closed under the backward moves U ↦ U + s d (s ≥ 0) and U ↦ λU (λ ≥ 1) as long as |U| ≤ 1/r
   (`wcal_move_d`, `wcal_move_scale`).
3. Along U + s d, |e^{(U_s − U)/2}| = e^{−a s} with a = sin κ/2 (`norm_exp_move`). With
   c = −Re(Ū d)/|U| (`cc`) one has c ≤ sin κ (`cc_le_sin`), c⁺ = max(c, 0) ≤ sin κ ≤ 1/√2, and
   |U|²/|U + s d|² ≤ e^{2 c⁺ s/|U|} (`ratio_le`).
4. ℓ(U) = Re(e^{iβ}U), β = 5π/4 + κ/2, strictly decreases along both backward moves for U in the sector, U ≠ 0
   (`ell_move_d`, `ell_move_scale`).

The sector is stated with `Complex.arg` as in the note. `inSector_iff` is the equivalent pair of linear inequalities
Im U ≤ 0, Re U cos κ − Im U sin κ ≥ 0 (the cone spanned by 1 and d), which the proofs of the closure use.

Not in Lean: the values of r_n, Z_n, κ, γ, κ₁ (the note's parameters are arbitrary here, subject to the stated
hypotheses 0 < κ ≤ π/4, 0 < r, 0 < Z).

Each theorem that is not a control has a mutation in `review/MustFail1314b.lean`; the controls are statements proved
false: `sector_control` (the closure of the sector under U ↦ U + s d fails for a negative s) and `ratio_control`
(the ratio bound without the positive part, at c < 0).
-/

namespace DSS.B5Geometry

open Complex Set
open scoped Real

noncomputable section

/-- α_z = π/2 + κ. -/
def alpha (κ : ℝ) : ℝ := π / 2 + κ

/-- d = e^{−iα_z} = (−sin κ, −cos κ). -/
def dd (κ : ℝ) : ℂ := ⟨-Real.sin κ, -Real.cos κ⟩

theorem dd_eq_exp (κ : ℝ) : dd κ = Complex.exp (-(alpha κ : ℂ) * I) := by
  have h : -(alpha κ : ℂ) * I = ((-alpha κ : ℝ) : ℂ) * I := by push_cast; ring
  rw [h]
  apply Complex.ext
  · rw [Complex.exp_ofReal_mul_I_re, Real.cos_neg, alpha, Real.cos_add, Real.cos_pi_div_two,
      Real.sin_pi_div_two]
    simp [dd]
  · rw [Complex.exp_ofReal_mul_I_im, Real.sin_neg, alpha, Real.sin_add, Real.cos_pi_div_two,
      Real.sin_pi_div_two]
    simp [dd]

theorem re_dd (κ : ℝ) : (dd κ).re = -Real.sin κ := rfl

theorem im_dd (κ : ℝ) : (dd κ).im = -Real.cos κ := rfl

theorem norm_dd (κ : ℝ) : ‖dd κ‖ = 1 := by
  rw [dd_eq_exp, Complex.norm_exp]
  simp

/-- The sector −α ≤ arg U ≤ 0. -/
def InSector (κ : ℝ) (U : ℂ) : Prop := -alpha κ ≤ arg U ∧ arg U ≤ 0

/-- The matching domain 𝒩 in U. -/
def Ncal (κ r Z : ℝ) : Set ℂ := {U | 1 / Z ≤ ‖U‖ ∧ ‖U‖ ≤ 1 / r ∧ InSector κ U}

/-- The working domain 𝒲⁺ in U. -/
def Wcal (κ r Z : ℝ) : Set ℂ :=
  {V | ∃ U ∈ Ncal κ r Z, ∃ s l : ℝ, 0 ≤ s ∧ 1 ≤ l ∧ V = (l : ℂ) * (U + (s : ℂ) * dd κ) ∧ ‖V‖ ≤ 1 / r}

/-- The matching domain 𝓜⁺ in z. -/
def Mplus (κ r Z : ℝ) : Set ℂ := {z | r ≤ ‖z‖ ∧ ‖z‖ ≤ Z ∧ 0 ≤ arg z ∧ arg z ≤ alpha κ}

section lemma4

variable {κ : ℝ}

theorem alpha_lt_pi (hκ1 : κ ≤ π / 4) : alpha κ < π := by
  unfold alpha; linarith [Real.pi_pos]

theorem sin_pos_κ (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : 0 < Real.sin κ :=
  Real.sin_pos_of_pos_of_lt_pi hκ0 (by linarith [Real.pi_pos])

theorem cos_pos_κ (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : 0 < Real.cos κ :=
  Real.cos_pos_of_mem_Ioo ⟨by linarith [Real.pi_pos], by linarith [Real.pi_pos]⟩

theorem sin_le_κ (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : Real.sin κ ≤ Real.sin (π / 4) :=
  Real.sin_le_sin_of_le_of_le_pi_div_two (by linarith [Real.pi_pos]) (by linarith [Real.pi_pos]) hκ1

/-- The sector is the cone Im U ≤ 0, Re U cos κ − Im U sin κ ≥ 0. -/
theorem inSector_iff (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) (U : ℂ) :
    InSector κ U ↔ U.im ≤ 0 ∧ 0 ≤ U.re * Real.cos κ - U.im * Real.sin κ := by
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

/-- The quadratic form after a backward move U ↦ U + s d. -/
theorem normSq_move (κ : ℝ) (U : ℂ) (s : ℝ) :
    ‖U + (s : ℂ) * dd κ‖ ^ 2 =
      ‖U‖ ^ 2 - 2 * s * (U.re * Real.sin κ + U.im * Real.cos κ) + s ^ 2 := by
  rw [Complex.sq_norm, Complex.normSq_apply, Complex.sq_norm, Complex.normSq_apply]
  simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.ofReal_re,
    Complex.ofReal_im, re_dd, im_dd]
  nlinarith [Real.sin_sq_add_cos_sq κ]

/-- c = −Re(Ū d)/|U|. -/
def cc (κ : ℝ) (U : ℂ) : ℝ := (U.re * Real.sin κ + U.im * Real.cos κ) / ‖U‖

theorem cc_eq (κ : ℝ) (U : ℂ) : cc κ U = -((starRingEnd ℂ) U * dd κ).re / ‖U‖ := by
  simp only [cc, Complex.mul_re, Complex.conj_re, Complex.conj_im, re_dd, im_dd]
  congr 1
  ring

/-- In the sector, U.re sin κ + U.im cos κ ≤ sin κ |U|. -/
theorem lin_le (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) :
    U.re * Real.sin κ + U.im * Real.cos κ ≤ Real.sin κ * ‖U‖ := by
  have h := ((inSector_iff hκ0 hκ1 U).1 hU).1
  have hc := cos_pos_κ hκ0 hκ1
  have hs := sin_pos_κ hκ0 hκ1
  have := Complex.re_le_norm U
  nlinarith

theorem cc_le_sin (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) :
    cc κ U ≤ Real.sin κ := by
  have hs := sin_pos_κ hκ0 hκ1
  by_cases h0 : U = 0
  · simp [cc, h0, hs.le]
  · have hρ : 0 < ‖U‖ := norm_pos_iff.2 h0
    unfold cc
    rw [div_le_iff₀ hρ]
    exact lin_le hκ0 hκ1 hU

/-- A backward move shrinks the modulus by at most the factor cos κ (Lemma 4.1). -/
theorem cos_mul_le_norm_move (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) {s : ℝ}
    (hs : 0 ≤ s) : Real.cos κ * ‖U‖ ≤ ‖U + (s : ℂ) * dd κ‖ := by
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

theorem sq_norm_move_eq (U : ℂ) (hU : U ≠ 0) (κ s : ℝ) :
    ‖U + (s : ℂ) * dd κ‖ ^ 2 = ‖U‖ ^ 2 * (1 - 2 * cc κ U * (s / ‖U‖) + (s / ‖U‖) ^ 2) := by
  have hρ : 0 < ‖U‖ := norm_pos_iff.2 hU
  rw [normSq_move]
  unfold cc
  field_simp

end lemma4

section moves

variable {κ r Z : ℝ}

theorem re_move (κ : ℝ) (U : ℂ) (s l : ℝ) :
    ((l : ℂ) * (U + (s : ℂ) * dd κ)).re = l * (U.re - s * Real.sin κ) := by
  simp only [Complex.mul_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_im,
    Complex.add_im, re_dd, im_dd]
  ring

theorem im_move (κ : ℝ) (U : ℂ) (s l : ℝ) :
    ((l : ℂ) * (U + (s : ℂ) * dd κ)).im = l * (U.im - s * Real.cos κ) := by
  simp only [Complex.mul_re, Complex.add_re, Complex.ofReal_re, Complex.ofReal_im, Complex.mul_im,
    Complex.add_im, re_dd, im_dd]
  ring

/-- **Lemma 4.1 (sector).** 𝒲 lies in the sector −α ≤ arg U ≤ 0. -/
theorem wcal_sector (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {V : ℂ} (hV : V ∈ Wcal κ r Z) : InSector κ V := by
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

theorem norm_move (κ : ℝ) (U : ℂ) {s l : ℝ} (hl : 0 ≤ l) :
    ‖(l : ℂ) * (U + (s : ℂ) * dd κ)‖ = l * ‖U + (s : ℂ) * dd κ‖ := by
  rw [norm_mul, Complex.norm_real, Real.norm_of_nonneg hl]

/-- **Lemma 4.1 (modulus).** 𝒲 lies in |U| ≥ cos κ/Z. -/
theorem wcal_norm_ge (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {V : ℂ} (hV : V ∈ Wcal κ r Z) :
    Real.cos κ / Z ≤ ‖V‖ := by
  obtain ⟨U, ⟨h1, -, hU⟩, s, l, hs, hl, rfl, -⟩ := hV
  have hc := cos_pos_κ hκ0 hκ1
  rw [norm_move κ U (by linarith)]
  have h2 := cos_mul_le_norm_move hκ0 hκ1 hU hs
  have h3 : Real.cos κ / Z ≤ Real.cos κ * ‖U‖ := by
    rw [div_eq_mul_one_div]
    exact mul_le_mul_of_nonneg_left h1 hc.le
  have h4 := norm_nonneg (U + (s : ℂ) * dd κ)
  nlinarith

/-- **Lemma 4.1 (in z).** With z = 1/V: r ≤ |z| ≤ Z/cos κ and 0 ≤ arg z ≤ α. -/
theorem wcal_z_form (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) (hr : 0 < r) (_hZ : 0 < Z) {V : ℂ}
    (hV : V ∈ Wcal κ r Z) :
    r ≤ ‖V⁻¹‖ ∧ ‖V⁻¹‖ ≤ Z / Real.cos κ ∧ 0 ≤ arg V⁻¹ ∧ arg V⁻¹ ≤ alpha κ := by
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

/-- **Lemma 4.1 (𝒲 contains 𝓜⁺).** -/
theorem mplus_subset (hκ1 : κ ≤ π / 4) (hr : 0 < r) {z : ℂ} (hz : z ∈ Mplus κ r Z) :
    z⁻¹ ∈ Wcal κ r Z := by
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

/-- **Lemma 4.2 (closure under U ↦ U + s d).** -/
theorem wcal_move_d {V : ℂ} (hV : V ∈ Wcal κ r Z) {s : ℝ} (hs : 0 ≤ s)
    (hle : ‖V + (s : ℂ) * dd κ‖ ≤ 1 / r) : V + (s : ℂ) * dd κ ∈ Wcal κ r Z := by
  obtain ⟨U, hU, s', l, hs', hl, rfl, -⟩ := hV
  have hl0 : (l : ℂ) ≠ 0 := by exact_mod_cast (by linarith : l ≠ 0)
  refine ⟨U, hU, s' + s / l, l, by positivity, hl, ?_, hle⟩
  push_cast
  field_simp
  ring

/-- **Lemma 4.2 (closure under U ↦ λU).** -/
theorem wcal_move_scale {V : ℂ} (hV : V ∈ Wcal κ r Z) {l' : ℝ} (hl' : 1 ≤ l')
    (hle : ‖(l' : ℂ) * V‖ ≤ 1 / r) : (l' : ℂ) * V ∈ Wcal κ r Z := by
  obtain ⟨U, hU, s', l, hs', hl, rfl, -⟩ := hV
  refine ⟨U, hU, s', l' * l, hs', by nlinarith, ?_, hle⟩
  push_cast
  ring

end moves

section kernel

variable {κ : ℝ}

/-- **Lemma 4.3 (fast kernel).** |e^{(U_s − U)/2}| = e^{−a s}, a = sin κ / 2. -/
theorem norm_exp_move (κ : ℝ) (U : ℂ) (s : ℝ) :
    ‖Complex.exp (((U + (s : ℂ) * dd κ) - U) / 2)‖ = Real.exp (-(Real.sin κ / 2) * s) := by
  rw [Complex.norm_exp]
  congr 1
  simp [re_dd]
  ring

theorem exp_neg_le_quad {t : ℝ} (ht : 0 ≤ t) : Real.exp (-t) ≤ 1 - t + t ^ 2 / 2 := by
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

theorem ratio_le (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) (hU0 : U ≠ 0) {s : ℝ}
    (hs : 0 ≤ s) :
    ‖U‖ ^ 2 / ‖U + (s : ℂ) * dd κ‖ ^ 2 ≤ Real.exp (2 * max (cc κ U) 0 * s / ‖U‖) := by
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

/-- c⁺ ≤ sin κ. -/
theorem ccplus_le_sin (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) :
    max (cc κ U) 0 ≤ Real.sin κ :=
  max_le (cc_le_sin hκ0 hκ1 hU) (sin_pos_κ hκ0 hκ1).le

/-- sin κ ≤ 1/√2. -/
theorem sin_le_inv_sqrt_two (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) : Real.sin κ ≤ 1 / Real.sqrt 2 := by
  have := sin_le_κ hκ0 hκ1
  rw [Real.sin_pi_div_four] at this
  have h2 : Real.sqrt 2 / 2 = 1 / Real.sqrt 2 := by
    have : Real.sqrt 2 * Real.sqrt 2 = 2 := Real.mul_self_sqrt (by norm_num)
    have hp : 0 < Real.sqrt 2 := Real.sqrt_pos.2 (by norm_num)
    field_simp
    linarith
  linarith

/-- ℓ(U) = Re(e^{iβ} U), β = 5π/4 + κ/2. -/
def beta (κ : ℝ) : ℝ := 5 * π / 4 + κ / 2

def ell (κ : ℝ) (U : ℂ) : ℝ := (Complex.exp ((beta κ : ℝ) * I) * U).re

theorem ell_eq (κ : ℝ) (U : ℂ) : ell κ U = Real.cos (beta κ) * U.re - Real.sin (beta κ) * U.im := by
  simp [ell, Complex.mul_re, Complex.exp_ofReal_mul_I_re, Complex.exp_ofReal_mul_I_im]

/-- **Lemma 4.4 (along U + s d).** -/
theorem ell_move_d (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) (U : ℂ) {s : ℝ} (hs : 0 < s) :
    ell κ (U + (s : ℂ) * dd κ) < ell κ U := by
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

/-- **Lemma 4.4 (along λU).** For U ≠ 0 in the sector and λ > 1. -/
theorem ell_move_scale (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) {U : ℂ} (hU : InSector κ U) (hU0 : U ≠ 0) {l : ℝ}
    (hl : 1 < l) : ell κ ((l : ℂ) * U) < ell κ U := by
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

/-! ### Controls -/

/-- **Control.** The sector is not closed under the forward move U ↦ U − d: the backward moves of Lemma 4.2 need
s ≥ 0. -/
theorem sector_control (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) :
    ∃ U : ℂ, InSector κ U ∧ ¬ InSector κ (U + ((-1 : ℝ) : ℂ) * dd κ) := by
  have hs := sin_pos_κ hκ0 hκ1
  have hc := cos_pos_κ hκ0 hκ1
  refine ⟨1, ?_, ?_⟩
  · rw [inSector_iff hκ0 hκ1]
    simp [hc.le]
  · rw [inSector_iff hκ0 hκ1]
    simp [re_dd, im_dd]
    intro h
    linarith

/-- **Control.** The ratio bound of Lemma 4.3 needs c⁺: with c in place of c⁺ it fails at U = d (c = −1), s = 1,
where the ratio is 1/4 and e^{2cs/|U|} = e^{−2}. -/
theorem ratio_control (hκ0 : 0 < κ) (hκ1 : κ ≤ π / 4) :
    ¬ ∀ U : ℂ, InSector κ U → U ≠ 0 → ∀ s : ℝ, 0 ≤ s →
      ‖U‖ ^ 2 / ‖U + (s : ℂ) * dd κ‖ ^ 2 ≤ Real.exp (2 * cc κ U * s / ‖U‖) := by
  intro h
  have hd : InSector κ (dd κ) := by
    rw [inSector_iff hκ0 hκ1]
    have hc := cos_pos_κ hκ0 hκ1
    have hs := sin_pos_κ hκ0 hκ1
    simp only [re_dd, im_dd]
    constructor <;> nlinarith [Real.sin_sq_add_cos_sq κ]
  have hd0 : dd κ ≠ 0 := norm_ne_zero_iff.1 (by rw [norm_dd]; norm_num)
  have := h (dd κ) hd hd0 1 zero_le_one
  have hcc : cc κ (dd κ) = -1 := by
    unfold cc
    rw [norm_dd]
    simp only [re_dd, im_dd]
    nlinarith [Real.sin_sq_add_cos_sq κ]
  have hn : ‖dd κ + ((1 : ℝ) : ℂ) * dd κ‖ = 2 := by
    rw [show dd κ + ((1 : ℝ) : ℂ) * dd κ = (2 : ℂ) * dd κ by push_cast; ring, norm_mul, norm_dd]
    norm_num
  rw [hn, hcc, norm_dd] at this
  have h1 : Real.exp (-2) < 1 / 4 := by
    have e1 := Real.exp_one_gt_d9
    have : Real.exp 2 = Real.exp 1 * Real.exp 1 := by rw [← Real.exp_add]; norm_num
    rw [Real.exp_neg, this]
    rw [inv_lt_comm₀ (by positivity) (by norm_num)]
    nlinarith
  norm_num at this
  linarith

end kernel


end

end DSS.B5Geometry
