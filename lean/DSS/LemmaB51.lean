import Mathlib

/-!
# Lemma B5.1 (1)–(2) of proof/C_selection.md §10.1 (#1135, FORMAL.md row 13)

The phase of Proposition 3 is Φ = ln x − ½ ln(1 − x²) on 0 < x < 1, and for |x| > 1 the lemma puts
w(x) = −½ ln(1 − x⁻²) and u = x²/n. `Phi`, `wC` and `nw` use Mathlib's principal `Complex.log`.

(1) Half-monodromy.
- `Phi_real`: on (0, 1), `Phi` is the real phase.
- `Phi_upper`, `Phi_lower`: on the open quadrant Re z > 0, Im z > 0 (Im z < 0), Φ = w + iπ/2 (w − iπ/2) exactly.
- `Phi_up`, `Phi_dn`: at every x > 1, Φ tends to w(x) + iπ/2 from the upper quadrant and to w(x) − iπ/2 from the
  lower one. `exp_Phi_upper`, `exp_Phi_lower`: e^(−nΦ) = e^(∓inπ/2) e^(−nw) on the quadrants.
- `continuation_eq`, `lemmaB51_1`: "continuing" is made precise by the identity theorem. Let U be a connected open
  subset of V = ℂ ∖ ((−∞, 0] ∪ [1, ∞)) that meets the real axis, and g analytic on U and equal to the real phase at
  the real points of U. Then g = Φ on U. So g = w ± iπ/2 on the quadrant parts of U, and g has the edge limits above
  when U contains the quadrant. `V_admissible`: V itself is such a U, so the hypotheses can be met.

(2) The phase in inner variables.
- `nw_of_sq`: with x² = nu, n·w(x) = −(n/2) log(1 − 1/(nu)) =: `nw n u`.
- `nw_hasSum`, `nwTerm_head`: for |nu| > 1, nw = Σ_k 1/(2(k+1)n^k u^(k+1)) = 1/(2u) + 1/(4nu²) + 1/(6n²u³) + ….
- `nw_sub_le`: |nw − 1/(2u)| ≤ 1/(2|n||u|²) for |nu| ≥ 2. `exp_nw`: e^(−nw) = e^(−1/(2u))(1 + r) with
  |r| ≤ 1/(|n||u|²) when also 2|n||u|² ≥ 1. Here n and u are any complex numbers.
- `nwR_sub_ge`: on the real axis nw − 1/(2u) ≥ 1/(4nu²), so the rate 1/(n|u|²) cannot be improved to 1/(n|u|).

Items (3)–(4) of the lemma (the amplitude, label and gravity factors) and the matching factor κ are proved in
`DSS/LemmaB51Kappa.lean`.

Controls, false statements proved false: `control_up_sign` (the upper edge value is not w − iπ/2),
`control_no_limit` (Φ has no single limit at x > 1), `control_rel_nu` (|nw − 1/(2u)| is not O(1/(|n||u|)) on
|nu| ≥ 2).
-/

open Complex Filter Topology Set

noncomputable section

namespace DSS.LemmaB51

/-! ## 1. The phase and w -/

/-- Φ = log z − ½ log(1 − z²), principal branches. -/
def Phi (z : ℂ) : ℂ := log z - log (1 - z ^ 2) / 2

/-- w = −½ log(1 − z⁻²), principal branch. -/
def wC (z : ℂ) : ℂ := -log (1 - (z ^ 2)⁻¹) / 2

/-- w = −½ ln(1 − x⁻²) for real |x| > 1. -/
def w (x : ℝ) : ℝ := -Real.log (1 - (x ^ 2)⁻¹) / 2

def Qup : Set ℂ := {z | 0 < z.re ∧ 0 < z.im}
def Qdn : Set ℂ := {z | 0 < z.re ∧ z.im < 0}

/-- The domain of Φ: ℂ without (−∞, 0] and [1, ∞). -/
def V : Set ℂ := {z | z ∈ slitPlane ∧ 1 - z ^ 2 ∈ slitPlane}

lemma wC_ofReal {x : ℝ} (hx : 1 < |x|) : wC x = (w x : ℂ) := by
  have h1 : 1 < x ^ 2 := by nlinarith [sq_abs x, abs_nonneg x]
  have h2 : (0 : ℝ) ≤ 1 - (x ^ 2)⁻¹ := by
    have := inv_lt_one_of_one_lt₀ h1
    linarith
  have h3 : ((1 - (x ^ 2)⁻¹ : ℝ) : ℂ) = 1 - ((x : ℂ) ^ 2)⁻¹ := by push_cast; ring
  rw [wC, w, ← h3, ← ofReal_log h2]
  push_cast
  ring

/-- On (0, 1), Φ is the real phase ln x − ½ ln(1 − x²). -/
theorem Phi_real {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Phi x = ((Real.log x - Real.log (1 - x ^ 2) / 2 : ℝ) : ℂ) := by
  have h2 : (0 : ℝ) ≤ 1 - x ^ 2 := by nlinarith
  rw [Phi, ← ofReal_pow, ← ofReal_one, ← ofReal_sub, ← ofReal_log h0.le, ← ofReal_log h2]
  push_cast
  ring

lemma im_one_sub_inv_sq (z : ℂ) :
    (1 - (z ^ 2)⁻¹).im = 2 * z.re * z.im / normSq (z ^ 2) := by
  rw [sub_im, one_im, inv_im, pow_two, mul_im]
  ring

lemma one_sub_sq_eq {z : ℂ} (hz : z ≠ 0) (c : ℂ) (hc : c ^ 2 = -1) :
    1 - z ^ 2 = (c * z) ^ 2 * (1 - (z ^ 2)⁻¹) := by
  have hz2 : z ^ 2 * (z ^ 2)⁻¹ = 1 := mul_inv_cancel₀ (pow_ne_zero 2 hz)
  linear_combination (z ^ 2 * (z ^ 2)⁻¹ - z ^ 2) * hc - hz2

/-- On the upper quadrant, Φ = w + iπ/2. -/
theorem Phi_upper {z : ℂ} (hz : z ∈ Qup) : Phi z = wC z + Real.pi / 2 * I := by
  obtain ⟨hre, him⟩ := hz
  have hz0 : z ≠ 0 := fun h => by simp [h] at hre
  have hpi := Real.pi_pos
  have ha1 : 0 < arg z := lt_of_le_of_ne (arg_nonneg_iff.2 him.le)
    (fun h => by linarith [(arg_eq_zero_iff.1 h.symm).2])
  have ha2 : arg z < Real.pi / 2 := arg_lt_pi_div_two_iff.2 (Or.inl hre)
  have hI : (-I : ℂ) ≠ 0 := neg_ne_zero.2 I_ne_zero
  have hy0 : -I * z ≠ 0 := mul_ne_zero hI hz0
  have hmem1 : arg (-I) + arg z ∈ Ioc (-Real.pi) Real.pi := by
    rw [arg_neg_I]; constructor <;> linarith
  have hlog1 : log (-I * z) = -(Real.pi / 2) * I + log z := by
    rw [Complex.log_mul hI hz0 hmem1, log_neg_I]
  have harg1 : arg (-I * z) = -(Real.pi / 2) + arg z := by
    rw [arg_mul hI hz0 hmem1, arg_neg_I]
  have hmem2 : arg (-I * z) + arg (-I * z) ∈ Ioc (-Real.pi) Real.pi := by
    rw [harg1]; constructor <;> linarith
  have hlog2 : log ((-I * z) ^ 2) = 2 * log (-I * z) := by
    rw [pow_two, Complex.log_mul hy0 hy0 hmem2]; ring
  have harg2 : arg ((-I * z) ^ 2) = 2 * arg (-I * z) := by
    rw [pow_two, arg_mul hy0 hy0 hmem2]; ring
  have him3 : 0 < (1 - (z ^ 2)⁻¹).im := by
    rw [im_one_sub_inv_sq]
    exact div_pos (by positivity) (normSq_pos.2 (pow_ne_zero 2 hz0))
  have hw0 : 1 - (z ^ 2)⁻¹ ≠ 0 := fun h => by simp [h] at him3
  have ha3 : 0 ≤ arg (1 - (z ^ 2)⁻¹) := arg_nonneg_iff.2 him3.le
  have hmem3 : arg ((-I * z) ^ 2) + arg (1 - (z ^ 2)⁻¹) ∈ Ioc (-Real.pi) Real.pi := by
    rw [harg2, harg1]; constructor <;> linarith [arg_le_pi (1 - (z ^ 2)⁻¹)]
  have hlog3 : log (1 - z ^ 2) = log ((-I * z) ^ 2) + log (1 - (z ^ 2)⁻¹) := by
    rw [one_sub_sq_eq hz0 (-I) (by rw [neg_sq, I_sq]),
      Complex.log_mul (pow_ne_zero 2 hy0) hw0 hmem3]
  rw [Phi, wC, hlog3, hlog2, hlog1]
  ring

/-- On the lower quadrant, Φ = w − iπ/2. -/
theorem Phi_lower {z : ℂ} (hz : z ∈ Qdn) : Phi z = wC z - Real.pi / 2 * I := by
  obtain ⟨hre, him⟩ := hz
  have hz0 : z ≠ 0 := fun h => by simp [h] at hre
  have hpi := Real.pi_pos
  have ha1 : arg z < 0 := arg_neg_iff.2 him
  have ha2 : -(Real.pi / 2) < arg z := neg_pi_div_two_lt_arg_iff.2 (Or.inl hre)
  have hy0 : I * z ≠ 0 := mul_ne_zero I_ne_zero hz0
  have hmem1 : arg I + arg z ∈ Ioc (-Real.pi) Real.pi := by
    rw [arg_I]; constructor <;> linarith
  have hlog1 : log (I * z) = Real.pi / 2 * I + log z := by
    rw [Complex.log_mul I_ne_zero hz0 hmem1, log_I]
  have harg1 : arg (I * z) = Real.pi / 2 + arg z := by
    rw [arg_mul I_ne_zero hz0 hmem1, arg_I]
  have hmem2 : arg (I * z) + arg (I * z) ∈ Ioc (-Real.pi) Real.pi := by
    rw [harg1]; constructor <;> linarith
  have hlog2 : log ((I * z) ^ 2) = 2 * log (I * z) := by
    rw [pow_two, Complex.log_mul hy0 hy0 hmem2]; ring
  have harg2 : arg ((I * z) ^ 2) = 2 * arg (I * z) := by
    rw [pow_two, arg_mul hy0 hy0 hmem2]; ring
  have him3 : (1 - (z ^ 2)⁻¹).im < 0 := by
    rw [im_one_sub_inv_sq]
    exact div_neg_of_neg_of_pos (by nlinarith) (normSq_pos.2 (pow_ne_zero 2 hz0))
  have hw0 : 1 - (z ^ 2)⁻¹ ≠ 0 := fun h => by simp [h] at him3
  have ha3 : arg (1 - (z ^ 2)⁻¹) < 0 := arg_neg_iff.2 him3
  have hmem3 : arg ((I * z) ^ 2) + arg (1 - (z ^ 2)⁻¹) ∈ Ioc (-Real.pi) Real.pi := by
    rw [harg2, harg1]; constructor <;> linarith [neg_pi_lt_arg (1 - (z ^ 2)⁻¹)]
  have hlog3 : log (1 - z ^ 2) = log ((I * z) ^ 2) + log (1 - (z ^ 2)⁻¹) := by
    rw [one_sub_sq_eq hz0 I I_sq, Complex.log_mul (pow_ne_zero 2 hy0) hw0 hmem3]
  rw [Phi, wC, hlog3, hlog2, hlog1]
  ring

lemma continuousAt_wC {x : ℝ} (hx : 1 < x) : ContinuousAt wC x := by
  have hx0 : (x : ℂ) ≠ 0 := ofReal_ne_zero.2 (by linarith)
  have hs : 1 - ((x : ℂ) ^ 2)⁻¹ ∈ slitPlane := by
    rw [← ofReal_pow, ← ofReal_inv, ← ofReal_one, ← ofReal_sub]
    apply ofReal_mem_slitPlane.2
    have : (x ^ 2)⁻¹ < 1 := inv_lt_one_of_one_lt₀ (by nlinarith)
    linarith
  unfold wC
  have : ContinuousAt (fun z : ℂ => 1 - (z ^ 2)⁻¹) x :=
    continuousAt_const.sub ((continuousAt_id.pow 2).inv₀ (pow_ne_zero 2 hx0))
  exact ((this.clog hs).neg).div_const 2

/-- From the upper quadrant Φ tends to w + iπ/2 at every x > 1. -/
theorem Phi_up {x : ℝ} (hx : 1 < x) :
    Tendsto Phi (𝓝[Qup] (x : ℂ)) (𝓝 ((w x : ℂ) + Real.pi / 2 * I)) := by
  have h := ((continuousAt_wC hx).tendsto.mono_left (nhdsWithin_le_nhds (s := Qup))).add_const
    ((Real.pi : ℂ) / 2 * I)
  rw [wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hx)] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with z hz
  exact (Phi_upper hz).symm

/-- From the lower quadrant Φ tends to w − iπ/2 at every x > 1. -/
theorem Phi_dn {x : ℝ} (hx : 1 < x) :
    Tendsto Phi (𝓝[Qdn] (x : ℂ)) (𝓝 ((w x : ℂ) - Real.pi / 2 * I)) := by
  have h := ((continuousAt_wC hx).tendsto.mono_left (nhdsWithin_le_nhds (s := Qdn))).sub_const
    ((Real.pi : ℂ) / 2 * I)
  rw [wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hx)] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with z hz
  exact (Phi_lower hz).symm

/-- e^{−nΦ} = e^{∓inπ/2} e^{−nw} on the two quadrants. -/
theorem exp_Phi_upper (n : ℂ) {z : ℂ} (hz : z ∈ Qup) :
    exp (-n * Phi z) = exp (-(n * (Real.pi / 2)) * I) * exp (-n * wC z) := by
  rw [Phi_upper hz, ← exp_add]; ring_nf

theorem exp_Phi_lower (n : ℂ) {z : ℂ} (hz : z ∈ Qdn) :
    exp (-n * Phi z) = exp (n * (Real.pi / 2) * I) * exp (-n * wC z) := by
  rw [Phi_lower hz, ← exp_add]; ring_nf

/-! ## 2. The continuation is unique -/

lemma mem_V_of_im_ne {z : ℂ} (h : z.im ≠ 0) : z ∈ V := by
  refine ⟨mem_slitPlane_iff.2 (Or.inr h), mem_slitPlane_iff.2 ?_⟩
  by_cases hr : z.re = 0
  · left
    simp only [sub_re, one_re, pow_two, mul_re, hr]
    nlinarith [sq_pos_of_ne_zero h]
  · right
    simp only [sub_im, one_im, pow_two, mul_im]
    intro h'
    have : z.re * z.im = 0 := by linarith
    rcases mul_eq_zero.1 this with h1 | h1
    · exact hr h1
    · exact h h1

lemma mem_V_of_real {z : ℂ} (him : z.im = 0) (h0 : 0 < z.re) (h1 : z.re < 1) : z ∈ V := by
  refine ⟨mem_slitPlane_iff.2 (Or.inl h0), mem_slitPlane_iff.2 (Or.inl ?_)⟩
  simp only [sub_re, one_re, pow_two, mul_re, him]
  nlinarith

lemma V_real {z : ℂ} (hz : z ∈ V) (him : z.im = 0) : 0 < z.re ∧ z.re < 1 := by
  obtain ⟨h1, h2⟩ := hz
  have h0 : 0 < z.re := by
    rcases mem_slitPlane_iff.1 h1 with h | h
    · exact h
    · exact absurd him h
  refine ⟨h0, ?_⟩
  rcases mem_slitPlane_iff.1 h2 with h | h
  · simp only [sub_re, one_re, pow_two, mul_re, him] at h
    nlinarith
  · simp only [sub_im, one_im, pow_two, mul_im, him] at h
    simp at h

lemma Qup_subset_V : Qup ⊆ V := fun _ hz => mem_V_of_im_ne hz.2.ne'
lemma Qdn_subset_V : Qdn ⊆ V := fun _ hz => mem_V_of_im_ne hz.2.ne

lemma isOpen_V : IsOpen V :=
  isOpen_slitPlane.inter (isOpen_slitPlane.preimage (by fun_prop))

lemma starConvex_V : StarConvex ℝ ((1 : ℂ) / 2) V := by
  intro y hy a b ha hb hab
  by_cases hyi : y.im = 0
  · obtain ⟨h0, h1⟩ := V_real hy hyi
    refine mem_V_of_real ?_ ?_ ?_
    · simp [hyi]
    · simp only [add_re, smul_re, div_re, one_re]
      norm_num
      rcases eq_or_lt_of_le hb with hb0 | hb0
      · subst hb0; nlinarith
      · nlinarith
    · simp only [add_re, smul_re, div_re, one_re]
      norm_num
      nlinarith
  · by_cases hb0 : b = 0
    · subst hb0
      have : a = 1 := by linarith
      subst this
      refine mem_V_of_real (by simp) (by norm_num) (by norm_num)
    · apply mem_V_of_im_ne
      simp only [add_im, smul_im, div_im, one_im]
      norm_num
      exact ⟨hb0, hyi⟩

lemma isPreconnected_V : IsPreconnected V :=
  (starConvex_V.isPathConnected (mem_V_of_real (by simp) (by norm_num) (by norm_num))).isConnected.isPreconnected

theorem Phi_differentiableOn : DifferentiableOn ℂ Phi V := by
  intro z hz
  apply DifferentiableAt.differentiableWithinAt
  have h1 : DifferentiableAt ℂ (fun t : ℂ => log t) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => t) z).clog hz.1
  have h2 : DifferentiableAt ℂ (fun t : ℂ => log (1 - t ^ 2)) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => 1 - t ^ 2) z).clog hz.2
  exact h1.sub (h2.div_const 2)

/-- Any analytic continuation of the real phase on (0, 1) into a connected open subset of V is Φ. -/
theorem continuation_eq {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U) (hUV : U ⊆ V)
    {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = ((Real.log x - Real.log (1 - x ^ 2) / 2 : ℝ) : ℂ)) :
    EqOn g Phi U := by
  have hev : ∀ᶠ x : ℝ in 𝓝 x₀, (x : ℂ) ∈ U :=
    continuous_ofReal.continuousAt.preimage_mem_nhds (hU.mem_nhds hx₀)
  have h1 : ∃ᶠ x : ℝ in 𝓝[≠] x₀, g x = Phi x := by
    refine Eventually.frequently ?_
    filter_upwards [nhdsWithin_le_nhds hev] with x hx
    obtain ⟨h0, h1⟩ := V_real (hUV hx) (ofReal_im x)
    rw [ofReal_re] at h0 h1
    rw [hreal x hx, Phi_real h0 h1]
  have ht : Tendsto (fun x : ℝ => (x : ℂ)) (𝓝[≠] x₀) (𝓝[≠] (x₀ : ℂ)) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _
      (continuous_ofReal.continuousAt.tendsto.mono_left nhdsWithin_le_nhds) ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    exact fun h => hx (ofReal_injective h)
  exact (hg.analyticOnNhd hU).eqOn_of_preconnected_of_frequently_eq
    ((Phi_differentiableOn.mono hUV).analyticOnNhd hU) hc hx₀ (ht.frequently h1)

/-- Lemma B5.1 (1): the continuation g of the real phase through the upper (lower) quadrant is
w + iπ/2 (w − iπ/2) there, and tends to it at every x > 1. -/
theorem lemmaB51_1 {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U) (hUV : U ⊆ V)
    {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = ((Real.log x - Real.log (1 - x ^ 2) / 2 : ℝ) : ℂ)) :
    (∀ z ∈ U ∩ Qup, g z = wC z + Real.pi / 2 * I) ∧
    (∀ z ∈ U ∩ Qdn, g z = wC z - Real.pi / 2 * I) ∧
    (Qup ⊆ U → ∀ x : ℝ, 1 < x → Tendsto g (𝓝[Qup] (x : ℂ)) (𝓝 ((w x : ℂ) + Real.pi / 2 * I))) ∧
    (Qdn ⊆ U → ∀ x : ℝ, 1 < x → Tendsto g (𝓝[Qdn] (x : ℂ)) (𝓝 ((w x : ℂ) - Real.pi / 2 * I))) := by
  have heq := continuation_eq hU hc hUV hg hx₀ hreal
  refine ⟨fun z hz => (heq hz.1).trans (Phi_upper hz.2),
    fun z hz => (heq hz.1).trans (Phi_lower hz.2), fun hsub x hx => ?_, fun hsub x hx => ?_⟩
  · refine (Phi_up hx).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with z hz
    exact (heq (hsub hz)).symm
  · refine (Phi_dn hx).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with z hz
    exact (heq (hsub hz)).symm

/-- V itself is an admissible domain, and Φ the continuation on it. -/
theorem V_admissible : IsOpen V ∧ IsPreconnected V ∧ (((1 : ℝ) / 2 : ℝ) : ℂ) ∈ V ∧
    Qup ⊆ V ∧ Qdn ⊆ V := by
  refine ⟨isOpen_V, isPreconnected_V, mem_V_of_real (by simp) (by norm_num) (by norm_num),
    Qup_subset_V, Qdn_subset_V⟩

/-! ## 3. The phase in inner variables -/

/-- n·w as a function of u = x²/n. -/
def nw (n u : ℂ) : ℂ := -(n * log (1 - (n * u)⁻¹)) / 2

lemma nw_of_sq {n u z : ℂ} (h : z ^ 2 = n * u) : n * wC z = nw n u := by
  rw [wC, nw, h]; ring

/-- The k-th term 1/(2(k+1)n^k u^(k+1)) of n w. -/
def nwTerm (n u : ℂ) (k : ℕ) : ℂ := 1 / (2 * (k + 1) * n ^ k * u ^ (k + 1))

/-- n w = Σ_k `nwTerm` for |nu| > 1 (the series of −log(1 − t) at t = 1/(nu), times n/2). -/
theorem nw_hasSum {n u : ℂ} (h : 1 < ‖n * u‖) : HasSum (nwTerm n u) (nw n u) := by
  have hnu : n * u ≠ 0 := fun h0 => by simp [h0] at h; linarith
  have hn : n ≠ 0 := left_ne_zero_of_mul hnu
  have hu : u ≠ 0 := right_ne_zero_of_mul hnu
  have hz : ‖(n * u)⁻¹‖ < 1 := by
    rw [norm_inv]; exact inv_lt_one_of_one_lt₀ h
  convert (hasSum_taylorSeries_neg_log' hz).mul_left (n / 2) using 1
  · funext k
    rw [nwTerm, inv_pow, mul_pow]
    field_simp
    ring
  · rw [nw]; ring

/-- The first three terms: 1/(2u), 1/(4nu²), 1/(6n²u³). -/
lemma nwTerm_head (n u : ℂ) :
    nwTerm n u 0 = 1 / (2 * u) ∧ nwTerm n u 1 = 1 / (4 * n * u ^ 2) ∧
    nwTerm n u 2 = 1 / (6 * n ^ 2 * u ^ 3) := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [nwTerm]

/-- |n w − 1/(2u)| ≤ 1/(2|n||u|²) for |nu| ≥ 2. -/
theorem nw_sub_le {n u : ℂ} (h : 2 ≤ ‖n * u‖) :
    ‖nw n u - 1 / (2 * u)‖ ≤ 1 / (2 * ‖n‖ * ‖u‖ ^ 2) := by
  have hnu : n * u ≠ 0 := fun h0 => by simp [h0] at h; linarith
  have hn : n ≠ 0 := left_ne_zero_of_mul hnu
  have hu : u ≠ 0 := right_ne_zero_of_mul hnu
  set t := (n * u)⁻¹ with ht
  have htn : ‖t‖ = (‖n‖ * ‖u‖)⁻¹ := by rw [ht, norm_inv, norm_mul]
  have ht2 : ‖t‖ ≤ 1 / 2 := by
    rw [htn, norm_mul] at *
    rw [one_div]; exact inv_anti₀ (by norm_num) h
  have hkey : nw n u - 1 / (2 * u) = -(n / 2) * (log (1 + -t) - -t) := by
    rw [nw, ht]; field_simp; ring_nf
  rw [hkey, norm_mul, norm_neg, norm_div, RCLike.norm_ofNat]
  have hb := norm_log_one_add_sub_self_le (z := -t) (by rw [norm_neg]; linarith)
  rw [norm_neg] at hb
  have hinv : (1 - ‖t‖)⁻¹ ≤ 2 := by
    rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith
  have hnpos : 0 < ‖n‖ := norm_pos_iff.2 hn
  have hupos : 0 < ‖u‖ := norm_pos_iff.2 hu
  calc ‖n‖ / 2 * ‖log (1 + -t) - -t‖
      ≤ ‖n‖ / 2 * (‖t‖ ^ 2 * (1 - ‖t‖)⁻¹ / 2) := by gcongr
    _ ≤ ‖n‖ / 2 * (‖t‖ ^ 2 * 2 / 2) := by gcongr
    _ = 1 / (2 * ‖n‖ * ‖u‖ ^ 2) := by rw [htn]; field_simp

/-- e^{−nw} = e^{−1/(2u)} (1 + r) with |r| ≤ 1/(|n||u|²), for |nu| ≥ 2 and 2|n||u|² ≥ 1. -/
theorem exp_nw {n u : ℂ} (h : 2 ≤ ‖n * u‖) (h' : 1 ≤ 2 * ‖n‖ * ‖u‖ ^ 2) :
    ∃ r : ℂ, exp (-nw n u) = exp (-(1 / (2 * u))) * (1 + r) ∧ ‖r‖ ≤ 1 / (‖n‖ * ‖u‖ ^ 2) := by
  set δ := nw n u - 1 / (2 * u)
  have hδ := nw_sub_le h
  have hpos : 0 < 2 * ‖n‖ * ‖u‖ ^ 2 := by linarith
  have hδ1 : ‖-δ‖ ≤ 1 := by
    rw [norm_neg]; refine hδ.trans ?_
    rw [div_le_one hpos]; exact h'
  refine ⟨exp (-δ) - 1, ?_, ?_⟩
  · rw [add_sub_cancel, ← exp_add]; congr 1; simp only [δ]; ring
  · refine (norm_exp_sub_one_le hδ1).trans ?_
    rw [norm_neg]
    calc 2 * ‖δ‖ ≤ 2 * (1 / (2 * ‖n‖ * ‖u‖ ^ 2)) := by gcongr
      _ = 1 / (‖n‖ * ‖u‖ ^ 2) := by field_simp

/-! ## 4. Sharpness on the real axis -/

/-- The real n w. -/
def nwR (n u : ℝ) : ℝ := -(n * Real.log (1 - (n * u)⁻¹)) / 2

lemma nw_ofReal {n u : ℝ} (h : 1 < n * u) : nw n u = (nwR n u : ℂ) := by
  have h2 : (0 : ℝ) ≤ 1 - (n * u)⁻¹ := by
    have := inv_lt_one_of_one_lt₀ h; linarith
  have h3 : ((1 - (n * u)⁻¹ : ℝ) : ℂ) = 1 - ((n : ℂ) * u)⁻¹ := by push_cast; ring
  rw [nw, nwR, ← h3, ← ofReal_log h2]
  push_cast
  ring

/-- n w − 1/(2u) ≥ 1/(4nu²) for real n > 0, u > 0 with nu > 1: the rate 1/(n|u|²) is sharp. -/
theorem nwR_sub_ge {n u : ℝ} (hn : 0 < n) (hu : 0 < u) (h : 1 < n * u) :
    1 / (4 * n * u ^ 2) ≤ nwR n u - 1 / (2 * u) := by
  set t := (n * u)⁻¹ with ht
  have ht0 : 0 ≤ t := by positivity
  have ht1 : |t| < 1 := by rw [abs_of_nonneg ht0]; exact inv_lt_one_of_one_lt₀ h
  have hs := Real.hasSum_pow_div_log_of_abs_lt_one ht1
  have hle := sum_le_hasSum (Finset.range 2) (fun i _ => by positivity) hs
  simp [Finset.sum_range_succ] at hle
  have hkey : nwR n u - 1 / (2 * u) = n / 2 * (-Real.log (1 - t) - t) := by
    rw [nwR, ht]; field_simp
  rw [hkey]
  have : 1 / (4 * n * u ^ 2) = n / 2 * (t ^ 2 / 2) := by rw [ht]; field_simp; ring
  rw [this]
  gcongr
  linarith

/-! ## 5. Controls: false statements proved false -/

lemma Qup_neBot {x : ℝ} (hx : 0 < x) : (𝓝[Qup] (x : ℂ)).NeBot := by
  rw [← mem_closure_iff_nhdsWithin_neBot, Metric.mem_closure_iff]
  intro ε hε
  refine ⟨x + (ε / 2 : ℝ) * I, ⟨by simpa using hx, by simp; linarith⟩, ?_⟩
  rw [dist_eq, show (x : ℂ) - (x + (ε / 2 : ℝ) * I) = -((ε / 2 : ℝ) * I) by ring, norm_neg,
    norm_mul, norm_I, mul_one, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
  linarith

lemma Qdn_neBot {x : ℝ} (hx : 0 < x) : (𝓝[Qdn] (x : ℂ)).NeBot := by
  rw [← mem_closure_iff_nhdsWithin_neBot, Metric.mem_closure_iff]
  intro ε hε
  refine ⟨x - (ε / 2 : ℝ) * I, ⟨by simpa using hx, by simp; linarith⟩, ?_⟩
  rw [dist_eq, show (x : ℂ) - (x - (ε / 2 : ℝ) * I) = (ε / 2 : ℝ) * I by ring,
    norm_mul, norm_I, mul_one, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
  linarith

/-- The upper edge value is not w − iπ/2. -/
theorem control_up_sign {x : ℝ} (hx : 1 < x) :
    ¬ Tendsto Phi (𝓝[Qup] (x : ℂ)) (𝓝 ((w x : ℂ) - Real.pi / 2 * I)) := by
  intro h
  have := Qup_neBot (x := x) (by linarith)
  have h1 := tendsto_nhds_unique (Phi_up hx) h
  have h2 : (Real.pi : ℂ) * I = 0 := by linear_combination h1
  simp [Real.pi_ne_zero] at h2

/-- Φ has no single limit at x > 1: the two edge values differ by iπ. -/
theorem control_no_limit {x : ℝ} (hx : 1 < x) :
    ¬ ∃ L : ℂ, Tendsto Phi (𝓝[Qup] (x : ℂ)) (𝓝 L) ∧ Tendsto Phi (𝓝[Qdn] (x : ℂ)) (𝓝 L) := by
  rintro ⟨L, hu, hd⟩
  have := Qup_neBot (x := x) (by linarith)
  have := Qdn_neBot (x := x) (by linarith)
  have h1 := tendsto_nhds_unique (Phi_up hx) hu
  have h2 := tendsto_nhds_unique (Phi_dn hx) hd
  have h3 : (Real.pi : ℂ) * I = 0 := by linear_combination h1 - h2
  simp [Real.pi_ne_zero] at h3

/-- The relative correction is not O(1/(n|u|)). -/
theorem control_rel_nu :
    ¬ ∃ C : ℝ, ∀ n u : ℂ, 2 ≤ ‖n * u‖ → ‖nw n u - 1 / (2 * u)‖ ≤ C / (‖n‖ * ‖u‖) := by
  rintro ⟨C, hC⟩
  set n : ℝ := 8 * (|C| + 1) with hn
  have hn0 : 0 < n := by positivity
  set u : ℝ := 2 / n with hu
  have hu0 : 0 < u := by positivity
  have hnu : n * u = 2 := by rw [hu]; field_simp
  have h1 := hC n u (by rw [← ofReal_mul, norm_real, Real.norm_eq_abs, hnu]; norm_num)
  have h2 := nwR_sub_ge hn0 hu0 (by rw [hnu]; norm_num)
  rw [nw_ofReal (by rw [hnu]; norm_num), norm_real, norm_real, Real.norm_eq_abs,
    Real.norm_eq_abs, abs_of_pos hn0, abs_of_pos hu0] at h1
  have h3 : ((nwR n u : ℂ) - 1 / (2 * (u : ℂ))) = ((nwR n u - 1 / (2 * u) : ℝ) : ℂ) := by
    push_cast; ring
  rw [h3, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith [show 0 < 1 / (4 * n * u ^ 2) by positivity])] at h1
  have h4 : 1 / (4 * n * u ^ 2) = n / 16 := by rw [hu]; field_simp; ring
  rw [h4] at h2
  rw [hnu] at h1
  have h5 : C / 2 < n / 16 := by
    rw [hn]; have := le_abs_self C; linarith
  linarith

end DSS.LemmaB51

end
