import DSS

/-!
#1135: 32 mutated statements under the proof scripts of the true ones in `DSS/LemmaB51.lean` (row 13 of
proof/FORMAL.md, Lemma B5.1 (1)–(2) of proof/C_selection.md §10.1; the controls are not copied). This file must
NOT compile. From `lean/`:

    lake env lean review/MustFail1135n.lean      -- exit 1, with 37 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135n.py`, which copies each true theorem and lemma and
changes only its statement.
-/

open Complex Filter Topology Set

noncomputable section

namespace DSS.LemmaB51

/-- −w in place of w: false at x = 2, where w = −½ ln(3/4) ≠ 0. -/
theorem wrong_wC_ofReal {x : ℝ} (hx : 1 < |x|) : wC x = -(w x : ℂ) := by
  have h1 : 1 < x ^ 2 := by nlinarith [sq_abs x, abs_nonneg x]
  have h2 : (0 : ℝ) ≤ 1 - (x ^ 2)⁻¹ := by
    have := inv_lt_one_of_one_lt₀ h1
    linarith
  have h3 : ((1 - (x ^ 2)⁻¹ : ℝ) : ℂ) = 1 - ((x : ℂ) ^ 2)⁻¹ := by push_cast; ring
  rw [wC, w, ← h3, ← ofReal_log h2]
  push_cast
  ring

/-- +½ln(1 − x²) in place of −½ln(1 − x²): false at x = ½, where ln(3/4) ≠ 0. -/
theorem wrong_Phi_real {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    Phi x = ((Real.log x + Real.log (1 - x ^ 2) / 2 : ℝ) : ℂ) := by
  have h2 : (0 : ℝ) ≤ 1 - x ^ 2 := by nlinarith
  rw [Phi, ← ofReal_pow, ← ofReal_one, ← ofReal_sub, ← ofReal_log h0.le, ← ofReal_log h2]
  push_cast
  ring

/-- Without the factor 2: false at z = 1 + i, where 1 − z⁻² = 1 + i/2, ½ against ¼. -/
theorem wrong_im_one_sub_inv_sq (z : ℂ) :
    (1 - (z ^ 2)⁻¹).im = z.re * z.im / normSq (z ^ 2) := by
  rw [sub_im, one_im, inv_im, pow_two, mul_im]
  ring

/-- 1 + z⁻² in place of 1 − z⁻²: false at z = 1, c = i, 0 against −2. -/
theorem wrong_one_sub_sq_eq {z : ℂ} (hz : z ≠ 0) (c : ℂ) (hc : c ^ 2 = -1) :
    1 - z ^ 2 = (c * z) ^ 2 * (1 + (z ^ 2)⁻¹) := by
  have hz2 : z ^ 2 * (z ^ 2)⁻¹ = 1 := mul_inv_cancel₀ (pow_ne_zero 2 hz)
  linear_combination (z ^ 2 * (z ^ 2)⁻¹ - z ^ 2) * hc - hz2

/-- −iπ/2 in place of +iπ/2 on the upper quadrant: false at z = 1 + i, the two sides differ by iπ. -/
theorem wrong_Phi_upper {z : ℂ} (hz : z ∈ Qup) : Phi z = wC z - Real.pi / 2 * I := by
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

/-- +iπ/2 in place of −iπ/2 on the lower quadrant: false at z = 1 − i, the two sides differ by iπ. -/
theorem wrong_Phi_lower {z : ℂ} (hz : z ∈ Qdn) : Phi z = wC z + Real.pi / 2 * I := by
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

/-- 0 < x in place of 1 < x: false at x = ½, where 1 − z⁻² crosses the cut of log at −3. -/
theorem wrong_continuousAt_wC {x : ℝ} (hx : 0 < x) : ContinuousAt wC x := by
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

/-- Upper edge value w − iπ/2: false at every x > 1 (`control_up_sign`). -/
theorem wrong_Phi_up {x : ℝ} (hx : 1 < x) :
    Tendsto Phi (𝓝[Qup] (x : ℂ)) (𝓝 ((w x : ℂ) - Real.pi / 2 * I)) := by
  have h := ((continuousAt_wC hx).tendsto.mono_left (nhdsWithin_le_nhds (s := Qup))).add_const
    ((Real.pi : ℂ) / 2 * I)
  rw [wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hx)] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with z hz
  exact (Phi_upper hz).symm

/-- Lower edge value w + iπ/2: false at every x > 1, the limit being w − iπ/2. -/
theorem wrong_Phi_dn {x : ℝ} (hx : 1 < x) :
    Tendsto Phi (𝓝[Qdn] (x : ℂ)) (𝓝 ((w x : ℂ) + Real.pi / 2 * I)) := by
  have h := ((continuousAt_wC hx).tendsto.mono_left (nhdsWithin_le_nhds (s := Qdn))).sub_const
    ((Real.pi : ℂ) / 2 * I)
  rw [wC_ofReal (by rw [abs_of_pos (by linarith)]; exact hx)] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with z hz
  exact (Phi_lower hz).symm

/-- e^(+inπ/2) in place of e^(−inπ/2): false at n = 1, z = 1 + i, −i against i times e^(−w) ≠ 0. -/
theorem wrong_exp_Phi_upper (n : ℂ) {z : ℂ} (hz : z ∈ Qup) :
    exp (-n * Phi z) = exp ((n * (Real.pi / 2)) * I) * exp (-n * wC z) := by
  rw [Phi_upper hz, ← exp_add]; ring_nf

/-- e^(−inπ/2) in place of e^(+inπ/2): false at n = 1, z = 1 − i, i against −i times e^(−w) ≠ 0. -/
theorem wrong_exp_Phi_lower (n : ℂ) {z : ℂ} (hz : z ∈ Qdn) :
    exp (-n * Phi z) = exp (-n * (Real.pi / 2) * I) * exp (-n * wC z) := by
  rw [Phi_lower hz, ← exp_add]; ring_nf

/-- Re z ≠ 0 in place of Im z ≠ 0: false at z = −1, which lies on the cut of log. -/
theorem wrong_mem_V_of_im_ne {z : ℂ} (h : z.re ≠ 0) : z ∈ V := by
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

/-- Re z < 2 in place of Re z < 1: false at z = 3/2, where 1 − z² = −5/4 lies on the cut. -/
theorem wrong_mem_V_of_real {z : ℂ} (him : z.im = 0) (h0 : 0 < z.re) (h1 : z.re < 2) : z ∈ V := by
  refine ⟨mem_slitPlane_iff.2 (Or.inl h0), mem_slitPlane_iff.2 (Or.inl ?_)⟩
  simp only [sub_re, one_re, pow_two, mul_re, him]
  nlinarith

/-- Re z < ½ in place of Re z < 1: false at z = 3/4, which lies in V. -/
theorem wrong_V_real {z : ℂ} (hz : z ∈ V) (him : z.im = 0) : 0 < z.re ∧ z.re < 1 / 2 := by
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

/-- Qdn in place of V: false at z = 1 + i. -/
theorem wrong_Qup_subset_V : Qup ⊆ Qdn := fun _ hz => mem_V_of_im_ne hz.2.ne'

/-- Qup in place of V: false at z = 1 − i. -/
theorem wrong_Qdn_subset_V : Qdn ⊆ Qup := fun _ hz => mem_V_of_im_ne hz.2.ne

/-- Closed in place of open: false, V is open, non-empty and not ℂ, and ℂ is connected. -/
theorem wrong_isOpen_V : IsClosed V :=
  isOpen_slitPlane.inter (isOpen_slitPlane.preimage (by fun_prop))

/-- Star-convex about 2: false, 2 ∉ V (1 − 4 lies on the cut) and a star centre of a non-empty set lies in it. -/
theorem wrong_starConvex_V : StarConvex ℝ (2 : ℂ) V := by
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

/-- The two open quadrants in place of V: false, they are disjoint non-empty open sets. -/
theorem wrong_isPreconnected_V : IsPreconnected (Qup ∪ Qdn) :=
  (starConvex_V.isPathConnected (mem_V_of_real (by simp) (by norm_num) (by norm_num))).isConnected.isPreconnected

/-- On all of ℂ in place of V: false at z = −1, where log z jumps by 2πi. -/
theorem wrong_Phi_differentiableOn : DifferentiableOn ℂ Phi univ := by
  intro z hz
  apply DifferentiableAt.differentiableWithinAt
  have h1 : DifferentiableAt ℂ (fun t : ℂ => log t) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => t) z).clog hz.1
  have h2 : DifferentiableAt ℂ (fun t : ℂ => log (1 - t ^ 2)) z :=
    (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => 1 - t ^ 2) z).clog hz.2
  exact h1.sub (h2.div_const 2)

/-- w in place of Φ: false for U = V, g = Φ at z = ½, where Φ is real and w = −½(ln 3 + iπ). -/
theorem wrong_continuation_eq {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U) (hUV : U ⊆ V)
    {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = ((Real.log x - Real.log (1 - x ^ 2) / 2 : ℝ) : ℂ)) :
    EqOn g wC U := by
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

/-- −iπ/2 on the upper quadrant: false for U = V, g = Φ at z = 1 + i. -/
theorem wrong_lemmaB51_1 {U : Set ℂ} (hU : IsOpen U) (hc : IsPreconnected U) (hUV : U ⊆ V)
    {g : ℂ → ℂ} (hg : DifferentiableOn ℂ g U) {x₀ : ℝ} (hx₀ : (x₀ : ℂ) ∈ U)
    (hreal : ∀ x : ℝ, (x : ℂ) ∈ U → g x = ((Real.log x - Real.log (1 - x ^ 2) / 2 : ℝ) : ℂ)) :
    (∀ z ∈ U ∩ Qup, g z = wC z - Real.pi / 2 * I) ∧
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

/-- 3/2 in place of ½ as the real base point: false, 1 − 9/4 lies on the cut. -/
theorem wrong_V_admissible : IsOpen V ∧ IsPreconnected V ∧ (((3 : ℝ) / 2 : ℝ) : ℂ) ∈ V ∧
    Qup ⊆ V ∧ Qdn ⊆ V := by
  refine ⟨isOpen_V, isPreconnected_V, mem_V_of_real (by simp) (by norm_num) (by norm_num),
    Qup_subset_V, Qdn_subset_V⟩

/-- x = nu in place of x² = nu: false at n = 1, u = z = 2, −½ln(3/4) against −½ln(1/2). -/
theorem wrong_nw_of_sq {n u z : ℂ} (h : z = n * u) : n * wC z = nw n u := by
  rw [wC, nw, h]; ring

/-- |nu| > ½ in place of |nu| > 1: false at n = 1, u = 3/4, where the terms (4/3)^(k+1)/(2(k+1)) grow. -/
theorem wrong_nw_hasSum {n u : ℂ} (h : 1 / 2 < ‖n * u‖) : HasSum (nwTerm n u) (nw n u) := by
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

/-- 1/(2nu²) in place of 1/(4nu²): false at n = u = 1. -/
theorem wrong_nwTerm_head (n u : ℂ) :
    nwTerm n u 0 = 1 / (2 * u) ∧ nwTerm n u 1 = 1 / (2 * n * u ^ 2) ∧
    nwTerm n u 2 = 1 / (6 * n ^ 2 * u ^ 3) := by
  refine ⟨?_, ?_, ?_⟩ <;> norm_num [nwTerm]

/-- 1/(4|n||u|²) in place of 1/(2|n||u|²): false at n = 1, u = 2, where nw − 1/(2u) = 0.0966 > 1/16 (`nwR_sub_ge` and
the next terms). -/
theorem wrong_nw_sub_le {n u : ℂ} (h : 2 ≤ ‖n * u‖) :
    ‖nw n u - 1 / (2 * u)‖ ≤ 1 / (4 * ‖n‖ * ‖u‖ ^ 2) := by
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

/-- 1/(4|n||u|²) in place of 1/(|n||u|²): false at n = 1, u = 2, where r = e^(−0.0966) − 1 and |r| = 0.092 > 1/16. -/
theorem wrong_exp_nw {n u : ℂ} (h : 2 ≤ ‖n * u‖) (h' : 1 ≤ 2 * ‖n‖ * ‖u‖ ^ 2) :
    ∃ r : ℂ, exp (-nw n u) = exp (-(1 / (2 * u))) * (1 + r) ∧ ‖r‖ ≤ 1 / (4 * ‖n‖ * ‖u‖ ^ 2) := by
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

/-- 0 < nu in place of 1 < nu: false at n = 1, u = ½, where log(−1) = iπ but Real.log (−1) = 0. -/
theorem wrong_nw_ofReal {n u : ℝ} (h : 0 < n * u) : nw n u = (nwR n u : ℂ) := by
  have h2 : (0 : ℝ) ≤ 1 - (n * u)⁻¹ := by
    have := inv_lt_one_of_one_lt₀ h; linarith
  have h3 : ((1 - (n * u)⁻¹ : ℝ) : ℂ) = 1 - ((n : ℂ) * u)⁻¹ := by push_cast; ring
  rw [nw, nwR, ← h3, ← ofReal_log h2]
  push_cast
  ring

/-- 1/(2nu²) in place of 1/(4nu²): false at n = 1, u = 2, 1/8 against 0.0966. -/
theorem wrong_nwR_sub_ge {n u : ℝ} (hn : 0 < n) (hu : 0 < u) (h : 1 < n * u) :
    1 / (2 * n * u ^ 2) ≤ nwR n u - 1 / (2 * u) := by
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

/-- x < 0 in place of 0 < x: false at x = −1, whose small discs miss the quadrant Re z > 0. -/
theorem wrong_Qup_neBot {x : ℝ} (hx : x < 0) : (𝓝[Qup] (x : ℂ)).NeBot := by
  rw [← mem_closure_iff_nhdsWithin_neBot, Metric.mem_closure_iff]
  intro ε hε
  refine ⟨x + (ε / 2 : ℝ) * I, ⟨by simpa using hx, by simp; linarith⟩, ?_⟩
  rw [dist_eq, show (x : ℂ) - (x + (ε / 2 : ℝ) * I) = -((ε / 2 : ℝ) * I) by ring, norm_neg,
    norm_mul, norm_I, mul_one, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
  linarith

/-- x < 0 in place of 0 < x: false at x = −1, whose small discs miss the quadrant Re z > 0. -/
theorem wrong_Qdn_neBot {x : ℝ} (hx : x < 0) : (𝓝[Qdn] (x : ℂ)).NeBot := by
  rw [← mem_closure_iff_nhdsWithin_neBot, Metric.mem_closure_iff]
  intro ε hε
  refine ⟨x - (ε / 2 : ℝ) * I, ⟨by simpa using hx, by simp; linarith⟩, ?_⟩
  rw [dist_eq, show (x : ℂ) - (x - (ε / 2 : ℝ) * I) = (ε / 2 : ℝ) * I by ring,
    norm_mul, norm_I, mul_one, norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
  linarith

end DSS.LemmaB51

end
