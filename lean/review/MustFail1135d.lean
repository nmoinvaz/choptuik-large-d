import DSS

/-!
#1135: 26 mutated statements under the proof scripts of the true ones in `DSS/Proposition2Connection.lean` (row 5
of proof/FORMAL.md, the connection formula; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135d.lean      -- exit 1, with 34 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135d.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Proposition2

open Complex Set Filter Topology Finset

noncomputable section

/-- Restriction to a larger set: false at a = b = c = 0, J = ∅, I = (0, 1), y = t, y' = 1, y'' = 0, where Gauss's
operator is −t. -/
theorem wrong_Sol.mono {a b c : ℂ} {I J : Set ℝ} {y y1 y2 : ℝ → ℂ} (h : Sol a b c J y y1 y2) (hIJ : J ⊆ I) :
    Sol a b c I y y1 y2 := fun t ht => h t (hIJ ht)

/-- The Wronskian's equation with the sign changed: false at a = b = 0, c = 1, I = (0, 1), f = 1, g = log t, t = 1/2,
where W = 1/t and t(1 − t)W' = −(1 − t)/t (−1 vs 1). -/
theorem wrong_wr_deriv {a b c : ℂ} {I : Set ℝ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : Sol a b c I f f1 f2)
    (hg : Sol a b c I g g1 g2) {t : ℝ} (ht : t ∈ I) :
    HasDerivAt (wr f f1 g g1) (f t * g2 t - f2 t * g t) t ∧
      (t : ℂ) * (1 - t) * (f t * g2 t - f2 t * g t) = (c - (a + b + 1) * t) * wr f f1 g g1 t := by
  obtain ⟨d0, d1, e⟩ := hf t ht
  obtain ⟨k0, k1, e'⟩ := hg t ht
  refine ⟨?_, ?_⟩
  · convert (d0.mul k1).sub (d1.mul k0) using 1
    · funext x; simp [wr]
    · ring
  · simp only [gaussOp] at e e'
    simp only [wr]
    linear_combination f t * e' - g t * e

/-- 1 − t as 1 + t: false at t = 1. -/
theorem wrong_ofReal_one_sub (t : ℝ) : 1 - (t : ℂ) = ((1 + t : ℝ) : ℂ) := by push_cast; ring

/-- 1 − t ≠ 0 for t ≤ 1: false at t = 1. -/
theorem wrong_one_sub_ne {t : ℝ} (ht : t ≤ 1) : 1 - (t : ℂ) ≠ 0 := by
  rw [ofReal_one_sub]; exact ofReal_ne_zero.2 (by linarith)

/-- Cramer's rule where W = 0: false at a = 0, b = −1, c = 0, I = (0, 1), f = t, g = k = 1, as in `span_of_wr_control`.
-/
theorem wrong_span_of_wr {a b c : ℂ} {I : Set ℝ} (hI : IsOpen I) (hc : IsPreconnected I) (hI1 : I ⊆ Ioo 0 1)
    {f f1 f2 g g1 g2 k k1 k2 : ℝ → ℂ} (hf : Sol a b c I f f1 f2) (hg : Sol a b c I g g1 g2)
    (hk : Sol a b c I k k1 k2) (hW : ∀ t ∈ I, wr g g1 k k1 t = 0) :
    ∃ A B : ℂ, ∀ t ∈ I, f t = A * g t + B * k t := by
  have hq : ∀ {p p1 p2 q q1 q2 : ℝ → ℂ}, Sol a b c I p p1 p2 → Sol a b c I q q1 q2 →
      ∃ C, ∀ t ∈ I, wr p p1 q q1 t / wr g g1 k k1 t = C := by
    intro p p1 p2 q q1 q2 hp hq'
    refine hI.exists_is_const_of_deriv_eq_zero hc (fun t ht => ?_) (fun t ht => ?_)
    · exact ((wr_deriv hp hq' ht).1.div (wr_deriv hg hk ht).1 (hW t ht)).differentiableAt.differentiableWithinAt
    · obtain ⟨d1, e1⟩ := wr_deriv hp hq' ht
      obtain ⟨d2, e2⟩ := wr_deriv hg hk ht
      refine (d1.div d2 (hW t ht)).deriv.trans ?_
      rw [Pi.zero_apply, div_eq_zero_iff]
      left
      have h01 := hI1 ht
      have hR : (t : ℂ) * (1 - t) ≠ 0 := mul_ne_zero (ofReal_ne_zero.2 h01.1.ne') (one_sub_ne h01.2)
      apply mul_left_cancel₀ hR
      linear_combination wr g g1 k k1 t * e1 - wr p p1 q q1 t * e2
  obtain ⟨A, hA⟩ := hq hf hk
  obtain ⟨B, hB⟩ := hq hg hf
  refine ⟨A, B, fun t ht => ?_⟩
  rw [← hA t ht, ← hB t ht]
  have hWt := hW t ht
  field_simp
  simp only [wr] at hWt ⊢
  ring

/-- The derivative of dF as dF: false at a = b = c = 1, z = 0 (1 vs 2). -/
theorem wrong_hasDerivAt_dF {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) : HasDerivAt (dF a b c) (dF a b c z) z :=
  (hasDerivAt_F h.succ hz).const_mul (a * b / c)

/-- ‖t‖ < 1 on (0, 2): false at t = 3/2. -/
theorem wrong_norm_real_lt {t : ℝ} (ht : t ∈ Ioo (0 : ℝ) 2) : ‖(t : ℂ)‖ < 1 := by
  rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos ht.1]; exact ht.2

/-- ‖1 − t‖ < 1 on (−1, 1): false at t = −1/2. -/
theorem wrong_norm_one_sub_lt {t : ℝ} (ht : t ∈ Ioo (-1 : ℝ) 1) : ‖1 - (t : ℂ)‖ < 1 := by
  rw [ofReal_one_sub]; exact norm_real_lt ⟨by linarith [ht.2], by linarith [ht.1]⟩

/-- The derivative of 1 − t as 1: false, it is −1. -/
theorem wrong_hasDerivAt_one_sub (t : ℝ) : HasDerivAt (fun u : ℝ => 1 - (u : ℂ)) 1 t := by
  simpa using (hasDerivAt_ofReal t).const_sub 1

/-- ₂F₁ with y'' = y': false at a = b = c = 1, t = 1/2, where y' = (1 − t)⁻² and y'' = 2(1 − t)⁻³ (4 vs 16). -/
theorem wrong_sol_F {a b c : ℂ} (h : ND a b c) :
    Sol a b c (Ioo 0 1) (fun t => ₂F₁ a b c (t : ℂ)) (fun t => dF a b c t) (fun t => dF a b c t) := fun _ ht =>
  ⟨(hasDerivAt_F h (norm_real_lt ht)).comp_ofReal, (hasDerivAt_dF h (norm_real_lt ht)).comp_ofReal,
    gauss_F h (norm_real_lt ht)⟩

/-- loc₁ with its derivative doubled: false at a = b = c = 1, t = 1/2, where loc₁' = −(1/2) ₂F₁(2, 2; 3; 1/2) ≠ 0. -/
theorem wrong_sol_loc₁ {a b c : ℂ} (h : ND a b (a + b - c + 1)) :
    Sol a b c (Ioo 0 1) (loc₁ a b c) (fun t => 2 * loc₁' a b c t) (loc₁'' a b c) := by
  intro t ht
  have hn := norm_one_sub_lt ht
  refine ⟨?_, ?_, ?_⟩
  · refine ((hasDerivAt_F h hn).comp t (hasDerivAt_one_sub t)).congr_deriv ?_
    simp only [loc₁', dF]; ring
  · refine ((hasDerivAt_dF h hn).comp t (hasDerivAt_one_sub t)).neg.congr_deriv ?_
    simp only [loc₁'']; ring
  · have e := gauss_F h hn
    simp only [gaussOp, loc₁, loc₁', loc₁'', dF, ddF] at e ⊢
    linear_combination e

/-- The step of the power with 1 + t: false at x = 0, t = 1/2 (1/2 vs 3/2). -/
theorem wrong_one_sub_cpow_succ (x : ℂ) {t : ℝ} (ht : t < 1) :
    (1 - (t : ℂ)) ^ (x + 1) = (1 - (t : ℂ)) ^ x * (1 + t) := by
  rw [cpow_add _ _ (one_sub_ne ht), cpow_one]

/-- loc₂ with its derivative doubled: false at a = b = 1, c = 1/2, t = 1/2, where loc₂ = t^(1/2) (1 − t)^(−3/2) (₂F₁(a,
b; b; z) = (1 − z)^(−a)) has a non-zero derivative. -/
theorem wrong_sol_loc₂ {a b c : ℂ} (h : ND (c - a) (c - b) (c - a - b + 1)) :
    Sol a b c (Ioo 0 1) (loc₂ a b c) (fun t => 2 * loc₂' a b c t) (loc₂'' a b c) := by
  intro t ht
  have hn := norm_one_sub_lt ht
  have hslit : 1 - (t : ℂ) ∈ slitPlane := by
    rw [ofReal_one_sub]; exact ofReal_mem_slitPlane.2 (by linarith [ht.2])
  have dP : ∀ x : ℂ, HasDerivAt (fun u : ℝ => (1 - (u : ℂ)) ^ x) (x * (1 - (t : ℂ)) ^ (x - 1) * (-1)) t :=
    fun x => (((hasDerivAt_id (t : ℂ)).const_sub 1).cpow_const hslit).comp_ofReal
  have dH := (hasDerivAt_F h hn).comp t (hasDerivAt_one_sub t)
  have dH1 := (hasDerivAt_dF h hn).comp t (hasDerivAt_one_sub t)
  refine ⟨?_, ?_, ?_⟩
  · refine ((dP (-(a + b - c))).mul dH).congr_deriv ?_
    simp only [loc₂', dF, Function.comp_apply]; ring
  · refine ((((dP (-(a + b - c) - 1)).mul dH).const_mul (a + b - c)).sub
      ((dP (-(a + b - c))).mul dH1)).congr_deriv ?_
    simp only [loc₂'', dF, Function.comp_apply]; ring
  · have e := gauss_F h hn
    have p0 := one_sub_cpow_succ (-(a + b - c) - 1) ht.2
    have p1 := one_sub_cpow_succ (-(a + b - c) - 1 - 1) ht.2
    rw [sub_add_cancel] at p0 p1
    simp only [gaussOp, loc₂, loc₂', loc₂'', dF, ddF] at e ⊢
    rw [p0, p1]
    generalize (1 - (t : ℂ)) ^ (-(a + b - c) - 1 - 1) = P
    linear_combination P * (1 - (t : ℂ)) ^ 2 * e

/-- W(loc₁, loc₂) with the exponent −σ: false at a = b = 1, c = 3/2 and t near 1⁻, where W ≠ 0 (`wr_loc_ne_zero`), so
V(t) ≠ 0, and the true right side is the mutated one times (1 − t)⁻¹ ≠ 1. -/
theorem wrong_wr_loc_eq (a b c : ℂ) {t : ℝ} (ht : t < 1) :
    wr (loc₁ a b c) (loc₁' a b c) (loc₂ a b c) (loc₂' a b c) t = (1 - (t : ℂ)) ^ (-(a + b - c)) * wrV a b c t := by
  have p0 := one_sub_cpow_succ (-(a + b - c) - 1) ht
  rw [sub_add_cancel] at p0
  simp only [wr, loc₁, loc₁', loc₂, loc₂', wrV]
  rw [p0]
  ring

/-- Continuity at t = 0: false at p = q = r = 1, where ₂F₁(1, 1; 1; 1 − t) = 1/t for 0 < t < 2. -/
theorem wrong_continuousAt_F_one_sub {p q r : ℂ} (h : ND p q r) :
    ContinuousAt (fun t : ℝ => ₂F₁ p q r (1 - (t : ℂ))) 0 :=
  (hasDerivAt_F h (z := 0) (by simp)).continuousAt.comp_of_eq (by fun_prop) (by simp)

/-- Continuity at t = 0: false at p = q = r = 1, where dF(1, 1, 1, 1 − t) = ₂F₁(2, 2; 2; 1 − t) = 1/t² for 0 < t < 2. -/
theorem wrong_continuousAt_dF_one_sub {p q r : ℂ} (h : ND p q r) :
    ContinuousAt (fun t : ℝ => dF p q r (1 - (t : ℂ))) 0 :=
  (hasDerivAt_dF h (z := 0) (by simp)).continuousAt.comp_of_eq (by fun_prop) (by simp)

/-- V continuous at t = 0: false at a = b = 1, c = 3/2, where V(t) = σ t^(−c) on (0, 1) (Abel's formula: W = σ t^(−c) (1
− t)^(−σ−1) solves `wr_deriv`'s equation with V(1) = σ) is unbounded as t → 0⁺. The true term is typed at t = 1, as
in `wrV_continuousAt`, and `convert … using 1` leaves 0 = 1 unsolved; the bare term fails only on a timeout in
`isDefEq`. -/
theorem wrong_wrV_continuousAt {a b c : ℂ} (h1 : ND a b (a + b - c + 1)) (h2 : ND (c - a) (c - b) (c - a - b + 1)) :
    ContinuousAt (wrV a b c) 0 := by
  have h : ContinuousAt (wrV a b c) 1 :=
    ((continuousAt_const.mul (continuousAt_F_one_sub h1)).mul (continuousAt_F_one_sub h2)).add
      ((continuousAt_const.sub continuous_ofReal.continuousAt).mul
        (((continuousAt_dF_one_sub h1).mul (continuousAt_F_one_sub h2)).sub
          ((continuousAt_F_one_sub h1).mul (continuousAt_dF_one_sub h2))))
  convert h using 1

/-- V(1) = a + b + c: false at a = b = 0, c = 1 (−1 vs 1). -/
theorem wrong_wrV_one (a b c : ℂ) : wrV a b c 1 = a + b + c := by
  simp [wrV, ordinaryHypergeometric_zero]

/-- W ≠ 0 near 1 when σ = 0: false at a = b = 1, c = 2, where loc₁ = loc₂ (`wr_loc_control`). -/
theorem wrong_wr_loc_ne_zero {a b c : ℂ} (h1 : ND a b (a + b - c + 1)) (h2 : ND (c - a) (c - b) (c - a - b + 1))
    (h0 : a + b - c = 0) :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1 ∧ ∀ t ∈ Ioo (1 - δ) 1, wr (loc₁ a b c) (loc₁' a b c) (loc₂ a b c) (loc₂' a b c) t ≠ 0 := by
  obtain ⟨ε, hε, hεV⟩ :=
    Metric.eventually_nhds_iff.1 ((wrV_continuousAt h1 h2).eventually_ne (by rw [wrV_one]; exact h0))
  refine ⟨min ε 1, lt_min hε one_pos, min_le_right ε 1, fun t ht => ?_⟩
  have hVt : wrV a b c t ≠ 0 := hεV (by
    rw [Real.dist_eq, abs_lt]; constructor <;> linarith [ht.1, ht.2, min_le_left ε 1])
  have hP : (1 - (t : ℂ)) ^ (-(a + b - c) - 1) ≠ 0 := fun e => one_sub_ne ht.2 ((cpow_eq_zero_iff _ _).1 e).1
  rw [wr_loc_eq a b c ht.2]
  exact mul_ne_zero hP hVt

/-- Analytic at u = 0: false at p = q = r = 1, where ₂F₁(1, 1; 1; 1 − u) = 1/u for 0 < u < 2. -/
theorem wrong_analyticAt_F_one_sub {p q r : ℂ} (h : ND p q r) :
    AnalyticAt ℝ (fun u : ℝ => ₂F₁ p q r (1 - (u : ℂ))) 0 := by
  have ha := (analyticAt_F h (t := 0) ⟨by norm_num, by norm_num⟩).comp_of_eq
    (analyticAt_const.sub analyticAt_id : AnalyticAt ℝ (fun u : ℝ => 1 - u) 1) (by norm_num)
  exact ha.congr (Filter.Eventually.of_forall fun u => by simp)

/-- σ off the poles when σ ≠ 1: false at a = b = 1, c = 2, k = 0 (σ = 0). -/
theorem wrong_not_pole_sigma {a b c : ℂ} (h1 : ND a b (a + b - c + 1)) (h0 : a + b - c ≠ 1) :
    ∀ k : ℕ, a + b - c ≠ -k := by
  intro k e
  rcases k with _ | j
  · exact h0 (by simpa using e)
  · exact (h1 j).2.2 (by rw [e]; push_cast; ring)

/-- The connection formula with the coefficient doubled: false at a = b = 1, c = 3/2 (`connection_control`). -/
theorem wrong_connection {a b c : ℂ} (h : ND a b c) (h1 : ND a b (a + b - c + 1))
    (h2 : ND (c - a) (c - b) (c - a - b + 1)) (h0 : a + b - c ≠ 0) :
    ∃ A : ℂ, ∀ᶠ t : ℝ in 𝓝[<] 1, ₂F₁ a b c (t : ℂ) = A * ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ)) +
      Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) * 2 *
        ((1 - (t : ℂ)) ^ (-(a + b - c)) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ))) := by
  obtain ⟨δ, hδ, hδ1, hW⟩ := wr_loc_ne_zero h1 h2 h0
  have hI1 : Ioo (1 - δ) 1 ⊆ Ioo 0 1 := fun t ht => ⟨by linarith [ht.1], ht.2⟩
  obtain ⟨A, B, hAB⟩ := span_of_wr isOpen_Ioo isPreconnected_Ioo hI1 ((sol_F h).mono hI1)
    ((sol_loc₁ h1).mono hI1) ((sol_loc₂ h2).mono hI1) hW
  have hB := coeff_unique h (not_pole_sigma h1 h0) (h₁ := fun u => A * loc₁ a b c u)
    (h₂ := fun u => ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (u : ℂ)))
    (analyticAt_const.mul (analyticAt_F_one_sub h1)) (analyticAt_F_one_sub h2)
    (by simp [ordinaryHypergeometric_zero])
    (by filter_upwards [Ioo_mem_nhdsLT (show 1 - δ < 1 by linarith)] with t ht; exact hAB t ht)
  refine ⟨A, ?_⟩
  filter_upwards [Ioo_mem_nhdsLT (show 1 - δ < 1 by linarith)] with t ht
  simp only [hAB t ht, hB, loc₁, loc₂]

/-- ND from Re r ≠ 0: false at p = q = I, r = −1. -/
theorem wrong_nd_of_im {p q r : ℂ} (hp : p.im ≠ 0) (hq : q.im ≠ 0) (hr : r.re ≠ 0) : ND p q r := fun k =>
  ⟨fun e => hp (by simpa using (congrArg im e).symm), fun e => hq (by simpa using (congrArg im e).symm),
    fun e => hr (by simpa using (congrArg im e).symm)⟩

/-- ND from Re r ≥ 0: false at p = q = 1, r = 0. -/
theorem wrong_nd_of_re {p q r : ℂ} (hp : 0 < p.re) (hq : 0 < q.re) (hr : 0 ≤ r.re) : ND p q r := fun k =>
  ⟨fun e => not_pole_of_re hp k (by rw [e, neg_neg]), fun e => not_pole_of_re hq k (by rw [e, neg_neg]),
    fun e => not_pole_of_re hr k (by rw [e, neg_neg])⟩

/-- The coefficient 2 C(n, s): false at n = 0, s = I, where `lightcone_coeff_unique` gives 2 C(0, I) = C(0, I), while
C(0, I) ≠ 0 (`Cns_ne_zero` at ω = μ = 1). -/
theorem wrong_lightcone_connection (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ∃ A : ℂ, ∀ᶠ t : ℝ in 𝓝[<] 1, ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (t : ℂ) =
      A * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (s + 2 - n / 2) (1 - (t : ℂ)) +
      2 * Cns n s * ((1 - (t : ℂ)) ^ ((n : ℂ) / 2 - 1 - s) *
        ₂F₁ (((n : ℂ) - s) / 2) (((n : ℂ) - 1 - s) / 2) ((n : ℂ) / 2 - s) (1 - (t : ℂ))) := by
  have e1 : (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 + 1 = s + 2 - n / 2 := by ring
  have e2 : ((n : ℂ) + 1) / 2 - (1 + s) / 2 = ((n : ℂ) - s) / 2 := by ring
  have e3 : ((n : ℂ) + 1) / 2 - (2 + s) / 2 = ((n : ℂ) - 1 - s) / 2 := by ring
  have e4 : ((n : ℂ) + 1) / 2 - (1 + s) / 2 - (2 + s) / 2 + 1 = (n : ℂ) / 2 - s := by ring
  have e5 : -((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2) = (n : ℂ) / 2 - 1 - s := by ring
  have h1 : ND ((1 + s) / 2) ((2 + s) / 2) ((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 + 1) := by
    rw [e1]; exact nd_of_im (by simpa using hs) (by simpa using hs) (by simpa using hs)
  have h2 : ND (((n : ℂ) + 1) / 2 - (1 + s) / 2) (((n : ℂ) + 1) / 2 - (2 + s) / 2)
      (((n : ℂ) + 1) / 2 - (1 + s) / 2 - (2 + s) / 2 + 1) := by
    rw [e4, e2, e3]; exact nd_of_im (by simpa using hs) (by simpa using hs) (by simpa using hs)
  have h0 : (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 ≠ 0 := by
    rw [sigma_abk]; intro e; apply hs; simpa using congrArg im e
  obtain ⟨A, hA⟩ := connection (ND_abk n hs) h1 h2 h0
  refine ⟨A, hA.mono fun t ht => ?_⟩
  rw [ht, e1, e5, e4, e2, e3, sigma_abk]
  rfl

/-- The coefficient 2 C(n, s) for y: false at n = 0, s = I, since dividing by x and putting t = x² gives the mutated
`lightcone_connection`. -/
theorem wrong_lightcone_connection_y (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ∃ A : ℂ, ∀ᶠ x : ℝ in 𝓝[<] 1, (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) =
      (x : ℂ) * (A * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (s + 2 - n / 2) (1 - (x : ℂ) ^ 2)) +
      2 * Cns n s * ((1 - (x : ℂ) ^ 2) ^ ((n : ℂ) / 2 - 1 - s) *
        ((x : ℂ) * ₂F₁ (((n : ℂ) - s) / 2) (((n : ℂ) - 1 - s) / 2) ((n : ℂ) / 2 - s) (1 - (x : ℂ) ^ 2))) := by
  obtain ⟨A, hA⟩ := lightcone_connection n hs
  have hsq : Tendsto (fun x : ℝ => x ^ 2) (𝓝[<] 1) (𝓝[<] 1) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _
      (((continuous_pow 2).tendsto' 1 1 (one_pow 2)).mono_left nhdsWithin_le_nhds) ?_
    filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with x hx
    exact mem_Iio.2 (by nlinarith [hx.1, hx.2])
  refine ⟨A, (hsq.eventually hA).mono fun x hx => ?_⟩
  push_cast at hx
  rw [hx]
  ring

end

end DSS.Proposition2
