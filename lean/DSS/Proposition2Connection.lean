import DSS.Proposition2

/-!
# Proposition 2 of the math paper: the connection formula of row 5 (#1135)

Gauss's equation t(1 − t)w'' + (c − (a + b + 1)t)w' − ab w = 0 on 0 < t < 1 has, besides ₂F₁(a, b; c; t), the two
local solutions at t = 1, with σ = a + b − c,
loc₁(t) = ₂F₁(a, b; σ + 1; 1 − t) and loc₂(t) = (1 − t)^(−σ) ₂F₁(c − a, c − b; 1 − σ; 1 − t)
(`sol_F`, `sol_loc₁`, `sol_loc₂`, from row 4's `hasDerivAt_F` and `gauss_F`). This file proves:

1. Cramer's rule: for two solutions, t(1 − t)W' = −(c − (a + b + 1)t)W for their Wronskian W = f g' − f' g
   (`wr_deriv`; W as in DLMF 1.13.4, and Abel's identity, DLMF 1.13.5, integrates this equation), so on an open
   preconnected I ⊆ (0, 1) where W(g, k) ≠ 0, every solution is A g + B k with constant A, B (`span_of_wr`);
2. W(loc₁, loc₂) = (1 − t)^(−σ−1) V(t), with V continuous at 1 and V(1) = σ (`wr_loc_eq`, `wrV_one`; DLMF 15.10.5
   gives V(t) = σ t^(−c)); so for σ ≠ 0 the Wronskian has no zero on (1 − δ, 1) for some δ > 0 (`wr_loc_ne_zero`),
   without Abel's formula;
3. the connection formula (DLMF 15.10.21, with loc₁ and loc₂ the w₃ and w₄ of 15.10.13 and 15.10.14; the paper
   cites it as DLMF 15.8.4; A&S 15.3.6) with its singular coefficient: if σ ≠ 0 and no parameter of the three ₂F₁ is
   a non-positive integer, then near t = 1⁻, for some constant A,
   ₂F₁(a, b; c; t) = A ₂F₁(a, b; σ + 1; 1 − t) + Γ(c)Γ(σ)/(Γ(a)Γ(b)) (1 − t)^(−σ) ₂F₁(c − a, c − b; 1 − σ; 1 − t)
   (`connection`, from 1, 2 and `coeff_unique`, whose coefficient is the limit of DLMF 15.4.23, not Gauss's sum);
4. for α = (1 + s)/2, β = (2 + s)/2, κ = (n + 1)/2 and Im s ≠ 0, the same with the coefficient C(n, s) of
   (1 − t)^(n/2−1−s) (`lightcone_connection`), and for y = x ₂F₁(α, β; κ; x²) near x = 1⁻ (`lightcone_connection_y`).

So the hypothesis of `lightcone_coeff_unique` holds. The first coefficient A = Γ(c)Γ(−σ)/(Γ(c − a)Γ(c − b)), which
Proposition 2 does not use, is proved in `Proposition2Gauss` (`connection_full`).

The route is the classical one: Cramer's rule with the Wronskian of the local solutions, and the coefficient from the
limit rather than from Gauss's sum. Only its proof in Lean is done here.

Controls, false statements proved false: `wr_loc_control` (σ = 0, at a = b = 1, c = 2, where loc₁ = loc₂ and W ≡ 0),
`span_of_wr_control` (W ≠ 0 dropped: at a = 0, b = −1, c = 0 the constants and t solve the equation, and t is not
a constant) and `connection_control` (the coefficient doubled, at a = b = 1, c = 3/2).
-/

namespace DSS.Proposition2

open Complex Set Filter Topology Finset

noncomputable section

/-! ### Cramer's rule -/

/-- y solves Gauss's equation on I, with y' = y1 and y'' = y2 there. -/
def Sol (a b c : ℂ) (I : Set ℝ) (y y1 y2 : ℝ → ℂ) : Prop :=
  ∀ t ∈ I, HasDerivAt y (y1 t) t ∧ HasDerivAt y1 (y2 t) t ∧ gaussOp a b c (t : ℂ) (y t) (y1 t) (y2 t) = 0

theorem Sol.mono {a b c : ℂ} {I J : Set ℝ} {y y1 y2 : ℝ → ℂ} (h : Sol a b c J y y1 y2) (hIJ : I ⊆ J) :
    Sol a b c I y y1 y2 := fun t ht => h t (hIJ ht)

/-- The Wronskian W(f, g) = f g' − f' g. -/
def wr (f f1 g g1 : ℝ → ℂ) (t : ℝ) : ℂ := f t * g1 t - f1 t * g t

/-- W' = f g'' − f'' g, and t(1 − t)W' = −(c − (a + b + 1)t)W for two solutions. -/
theorem wr_deriv {a b c : ℂ} {I : Set ℝ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : Sol a b c I f f1 f2)
    (hg : Sol a b c I g g1 g2) {t : ℝ} (ht : t ∈ I) :
    HasDerivAt (wr f f1 g g1) (f t * g2 t - f2 t * g t) t ∧
      (t : ℂ) * (1 - t) * (f t * g2 t - f2 t * g t) = -(c - (a + b + 1) * t) * wr f f1 g g1 t := by
  obtain ⟨d0, d1, e⟩ := hf t ht
  obtain ⟨k0, k1, e'⟩ := hg t ht
  refine ⟨?_, ?_⟩
  · convert (d0.mul k1).sub (d1.mul k0) using 1
    · funext x; simp [wr]
    · ring
  · simp only [gaussOp] at e e'
    simp only [wr]
    linear_combination f t * e' - g t * e

theorem ofReal_one_sub (t : ℝ) : 1 - (t : ℂ) = ((1 - t : ℝ) : ℂ) := by push_cast; ring

theorem one_sub_ne {t : ℝ} (ht : t < 1) : 1 - (t : ℂ) ≠ 0 := by
  rw [ofReal_one_sub]; exact ofReal_ne_zero.2 (by linarith)

/-- **Cramer's rule.** On an open preconnected I ⊆ (0, 1) where the Wronskian of the solutions g and k has no zero,
every solution f is A g + B k with constants A and B. -/
theorem span_of_wr {a b c : ℂ} {I : Set ℝ} (hI : IsOpen I) (hc : IsPreconnected I) (hI1 : I ⊆ Ioo 0 1)
    {f f1 f2 g g1 g2 k k1 k2 : ℝ → ℂ} (hf : Sol a b c I f f1 f2) (hg : Sol a b c I g g1 g2)
    (hk : Sol a b c I k k1 k2) (hW : ∀ t ∈ I, wr g g1 k k1 t ≠ 0) :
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

/-! ### The three solutions -/

/-- (ab/c) ₂F₁(a + 1, b + 1; c + 1; z), the derivative of ₂F₁(a, b; c; z) (`hasDerivAt_F`). -/
def dF (a b c z : ℂ) : ℂ := a * b / c * ₂F₁ (a + 1) (b + 1) (c + 1) z

/-- The second derivative of ₂F₁(a, b; c; z). -/
def ddF (a b c z : ℂ) : ℂ :=
  a * b / c * ((a + 1) * (b + 1) / (c + 1) * ₂F₁ (a + 1 + 1) (b + 1 + 1) (c + 1 + 1) z)

theorem hasDerivAt_dF {a b c : ℂ} (h : ND a b c) {z : ℂ} (hz : ‖z‖ < 1) : HasDerivAt (dF a b c) (ddF a b c z) z :=
  (hasDerivAt_F h.succ hz).const_mul (a * b / c)

theorem norm_real_lt {t : ℝ} (ht : t ∈ Ioo (0 : ℝ) 1) : ‖(t : ℂ)‖ < 1 := by
  rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos ht.1]; exact ht.2

theorem norm_one_sub_lt {t : ℝ} (ht : t ∈ Ioo (0 : ℝ) 1) : ‖1 - (t : ℂ)‖ < 1 := by
  rw [ofReal_one_sub]; exact norm_real_lt ⟨by linarith [ht.2], by linarith [ht.1]⟩

theorem hasDerivAt_one_sub (t : ℝ) : HasDerivAt (fun u : ℝ => 1 - (u : ℂ)) (-1) t := by
  simpa using (hasDerivAt_ofReal t).const_sub 1

/-- ₂F₁(a, b; c; t) solves Gauss's equation on (0, 1). -/
theorem sol_F {a b c : ℂ} (h : ND a b c) :
    Sol a b c (Ioo 0 1) (fun t => ₂F₁ a b c (t : ℂ)) (fun t => dF a b c t) (fun t => ddF a b c t) := fun _ ht =>
  ⟨(hasDerivAt_F h (norm_real_lt ht)).comp_ofReal, (hasDerivAt_dF h (norm_real_lt ht)).comp_ofReal,
    gauss_F h (norm_real_lt ht)⟩

/-- loc₁(t) = ₂F₁(a, b; σ + 1; 1 − t), σ = a + b − c, the local solution at t = 1 that is analytic there. -/
def loc₁ (a b c : ℂ) (t : ℝ) : ℂ := ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ))

/-- loc₁'. -/
def loc₁' (a b c : ℂ) (t : ℝ) : ℂ := -dF a b (a + b - c + 1) (1 - (t : ℂ))

/-- loc₁''. -/
def loc₁'' (a b c : ℂ) (t : ℝ) : ℂ := ddF a b (a + b - c + 1) (1 - (t : ℂ))

/-- loc₂(t) = (1 − t)^(−σ) ₂F₁(c − a, c − b; 1 − σ; 1 − t), the local solution at t = 1 with exponent −σ. -/
def loc₂ (a b c : ℂ) (t : ℝ) : ℂ :=
  (1 - (t : ℂ)) ^ (-(a + b - c)) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ))

/-- loc₂'. -/
def loc₂' (a b c : ℂ) (t : ℝ) : ℂ :=
  (a + b - c) * ((1 - (t : ℂ)) ^ (-(a + b - c) - 1) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ))) -
    (1 - (t : ℂ)) ^ (-(a + b - c)) * dF (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ))

/-- loc₂''. -/
def loc₂'' (a b c : ℂ) (t : ℝ) : ℂ :=
  (a + b - c) * (a + b - c + 1) * (1 - (t : ℂ)) ^ (-(a + b - c) - 1 - 1) *
      ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ)) -
    2 * (a + b - c) * (1 - (t : ℂ)) ^ (-(a + b - c) - 1) * dF (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ)) +
    (1 - (t : ℂ)) ^ (-(a + b - c)) * ddF (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ))

/-- loc₁ solves Gauss's equation on (0, 1). -/
theorem sol_loc₁ {a b c : ℂ} (h : ND a b (a + b - c + 1)) :
    Sol a b c (Ioo 0 1) (loc₁ a b c) (loc₁' a b c) (loc₁'' a b c) := by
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

theorem one_sub_cpow_succ (x : ℂ) {t : ℝ} (ht : t < 1) :
    (1 - (t : ℂ)) ^ (x + 1) = (1 - (t : ℂ)) ^ x * (1 - t) := by
  rw [cpow_add _ _ (one_sub_ne ht), cpow_one]

/-- loc₂ solves Gauss's equation on (0, 1). -/
theorem sol_loc₂ {a b c : ℂ} (h : ND (c - a) (c - b) (c - a - b + 1)) :
    Sol a b c (Ioo 0 1) (loc₂ a b c) (loc₂' a b c) (loc₂'' a b c) := by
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

/-! ### The Wronskian of the local solutions -/

/-- V(t) = σ loc₁ ₂F₁(c − a, c − b; 1 − σ; 1 − t) + (1 − t)(dF₁ H − loc₁ dH), the regular factor of W(loc₁, loc₂). -/
def wrV (a b c : ℂ) (t : ℝ) : ℂ :=
  (a + b - c) * ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ)) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ)) +
    (1 - (t : ℂ)) * (dF a b (a + b - c + 1) (1 - (t : ℂ)) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ)) -
      ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ)) * dF (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ)))

/-- W(loc₁, loc₂) = (1 − t)^(−σ−1) V(t) for t < 1. -/
theorem wr_loc_eq (a b c : ℂ) {t : ℝ} (ht : t < 1) :
    wr (loc₁ a b c) (loc₁' a b c) (loc₂ a b c) (loc₂' a b c) t = (1 - (t : ℂ)) ^ (-(a + b - c) - 1) * wrV a b c t := by
  have p0 := one_sub_cpow_succ (-(a + b - c) - 1) ht
  rw [sub_add_cancel] at p0
  simp only [wr, loc₁, loc₁', loc₂, loc₂', wrV]
  rw [p0]
  ring

theorem continuousAt_F_one_sub {p q r : ℂ} (h : ND p q r) :
    ContinuousAt (fun t : ℝ => ₂F₁ p q r (1 - (t : ℂ))) 1 :=
  (hasDerivAt_F h (z := 0) (by simp)).continuousAt.comp_of_eq (by fun_prop) (by simp)

theorem continuousAt_dF_one_sub {p q r : ℂ} (h : ND p q r) :
    ContinuousAt (fun t : ℝ => dF p q r (1 - (t : ℂ))) 1 :=
  (hasDerivAt_dF h (z := 0) (by simp)).continuousAt.comp_of_eq (by fun_prop) (by simp)

theorem wrV_continuousAt {a b c : ℂ} (h1 : ND a b (a + b - c + 1)) (h2 : ND (c - a) (c - b) (c - a - b + 1)) :
    ContinuousAt (wrV a b c) 1 :=
  ((continuousAt_const.mul (continuousAt_F_one_sub h1)).mul (continuousAt_F_one_sub h2)).add
    ((continuousAt_const.sub continuous_ofReal.continuousAt).mul
      (((continuousAt_dF_one_sub h1).mul (continuousAt_F_one_sub h2)).sub
        ((continuousAt_F_one_sub h1).mul (continuousAt_dF_one_sub h2))))

theorem wrV_one (a b c : ℂ) : wrV a b c 1 = a + b - c := by
  simp [wrV, ordinaryHypergeometric_zero]

/-- **The Wronskian has no zero near t = 1⁻.** For σ = a + b − c ≠ 0, W(loc₁, loc₂) ≠ 0 on (1 − δ, 1) for some
δ ∈ (0, 1]. -/
theorem wr_loc_ne_zero {a b c : ℂ} (h1 : ND a b (a + b - c + 1)) (h2 : ND (c - a) (c - b) (c - a - b + 1))
    (h0 : a + b - c ≠ 0) :
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1 ∧ ∀ t ∈ Ioo (1 - δ) 1, wr (loc₁ a b c) (loc₁' a b c) (loc₂ a b c) (loc₂' a b c) t ≠ 0 := by
  obtain ⟨ε, hε, hεV⟩ :=
    Metric.eventually_nhds_iff.1 ((wrV_continuousAt h1 h2).eventually_ne (by rw [wrV_one]; exact h0))
  refine ⟨min ε 1, lt_min hε one_pos, min_le_right ε 1, fun t ht => ?_⟩
  have hVt : wrV a b c t ≠ 0 := hεV (by
    rw [Real.dist_eq, abs_lt]; constructor <;> linarith [ht.1, ht.2, min_le_left ε 1])
  have hP : (1 - (t : ℂ)) ^ (-(a + b - c) - 1) ≠ 0 := fun e => one_sub_ne ht.2 ((cpow_eq_zero_iff _ _).1 e).1
  rw [wr_loc_eq a b c ht.2]
  exact mul_ne_zero hP hVt

/-! ### The connection formula -/

theorem analyticAt_F_one_sub {p q r : ℂ} (h : ND p q r) :
    AnalyticAt ℝ (fun u : ℝ => ₂F₁ p q r (1 - (u : ℂ))) 1 := by
  have ha := (analyticAt_F h (t := 0) ⟨by norm_num, by norm_num⟩).comp_of_eq
    (analyticAt_const.sub analyticAt_id : AnalyticAt ℝ (fun u : ℝ => 1 - u) 1) (by norm_num)
  exact ha.congr (Filter.Eventually.of_forall fun u => by simp)

theorem not_pole_sigma {a b c : ℂ} (h1 : ND a b (a + b - c + 1)) (h0 : a + b - c ≠ 0) :
    ∀ k : ℕ, a + b - c ≠ -k := by
  intro k e
  rcases k with _ | j
  · exact h0 (by simpa using e)
  · exact (h1 j).2.2 (by rw [e]; push_cast; ring)

/-- **Row 5, the connection formula (DLMF 15.8.4, A&S 15.3.6), with its singular coefficient.** If σ = a + b − c ≠ 0
and no parameter of ₂F₁(a, b; c; ·), ₂F₁(a, b; σ + 1; ·) and ₂F₁(c − a, c − b; 1 − σ; ·) is a non-positive integer,
then near t = 1⁻, for some constant A,
₂F₁(a, b; c; t) = A ₂F₁(a, b; σ + 1; 1 − t) + Γ(c)Γ(σ)/(Γ(a)Γ(b)) (1 − t)^(−σ) ₂F₁(c − a, c − b; 1 − σ; 1 − t). -/
theorem connection {a b c : ℂ} (h : ND a b c) (h1 : ND a b (a + b - c + 1))
    (h2 : ND (c - a) (c - b) (c - a - b + 1)) (h0 : a + b - c ≠ 0) :
    ∃ A : ℂ, ∀ᶠ t : ℝ in 𝓝[<] 1, ₂F₁ a b c (t : ℂ) = A * ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ)) +
      Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b) *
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

theorem nd_of_im {p q r : ℂ} (hp : p.im ≠ 0) (hq : q.im ≠ 0) (hr : r.im ≠ 0) : ND p q r := fun k =>
  ⟨fun e => hp (by simpa using (congrArg im e).symm), fun e => hq (by simpa using (congrArg im e).symm),
    fun e => hr (by simpa using (congrArg im e).symm)⟩

theorem nd_of_re {p q r : ℂ} (hp : 0 < p.re) (hq : 0 < q.re) (hr : 0 < r.re) : ND p q r := fun k =>
  ⟨fun e => not_pole_of_re hp k (by rw [e, neg_neg]), fun e => not_pole_of_re hq k (by rw [e, neg_neg]),
    fun e => not_pole_of_re hr k (by rw [e, neg_neg])⟩

/-- **Row 5 for α, β, κ.** For Im s ≠ 0, near t = 1⁻, for some constant A,
₂F₁(α, β; κ; t) = A ₂F₁(α, β; s + 2 − n/2; 1 − t)
  + C(n, s) (1 − t)^(n/2−1−s) ₂F₁((n − s)/2, (n − 1 − s)/2; n/2 − s; 1 − t):
the coefficient of the branch (1 − t)^(n/2−1−s) is C(n, s). -/
theorem lightcone_connection (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ∃ A : ℂ, ∀ᶠ t : ℝ in 𝓝[<] 1, ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (t : ℂ) =
      A * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (s + 2 - n / 2) (1 - (t : ℂ)) +
      Cns n s * ((1 - (t : ℂ)) ^ ((n : ℂ) / 2 - 1 - s) *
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

/-- **Row 5 for y.** For Im s ≠ 0, near x = 1⁻, for some constant A, y = x ₂F₁(α, β; κ; x²) is
x A ₂F₁(α, β; s + 2 − n/2; 1 − x²) + C(n, s) (1 − x²)^(n/2−1−s) x ₂F₁((n − s)/2, (n − 1 − s)/2; n/2 − s; 1 − x²). -/
theorem lightcone_connection_y (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ∃ A : ℂ, ∀ᶠ x : ℝ in 𝓝[<] 1, (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) =
      (x : ℂ) * (A * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (s + 2 - n / 2) (1 - (x : ℂ) ^ 2)) +
      Cns n s * ((1 - (x : ℂ) ^ 2) ^ ((n : ℂ) / 2 - 1 - s) *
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

/-! ### Controls -/

/-- σ ≠ 0 is needed in `wr_loc_ne_zero`: at a = b = 1, c = 2, σ = 0 and loc₁ = loc₂, so W ≡ 0. -/
theorem wr_loc_control : ¬ ∀ a b c : ℂ, ND a b (a + b - c + 1) → ND (c - a) (c - b) (c - a - b + 1) →
    ∃ δ : ℝ, 0 < δ ∧ δ ≤ 1 ∧ ∀ t ∈ Ioo (1 - δ) 1, wr (loc₁ a b c) (loc₁' a b c) (loc₂ a b c) (loc₂' a b c) t ≠ 0 := by
  intro h
  obtain ⟨δ, hδ, -, hW⟩ := h 1 1 2 (by norm_num; exact ND_one) (by norm_num; exact ND_one)
  apply hW (1 - δ / 2) ⟨by linarith, by linarith⟩
  simp only [wr, loc₁, loc₁', loc₂, loc₂']
  norm_num
  ring

/-- W ≠ 0 is needed in `span_of_wr`: at a = 0, b = −1, c = 0 the equation is t(1 − t)w'' = 0, solved by 1 and t,
and t is not A·1 + B·1. -/
theorem span_of_wr_control : ¬ ∀ (a b c : ℂ) (f f1 f2 g g1 g2 k k1 k2 : ℝ → ℂ),
    Sol a b c (Ioo 0 1) f f1 f2 → Sol a b c (Ioo 0 1) g g1 g2 → Sol a b c (Ioo 0 1) k k1 k2 →
    ∃ A B : ℂ, ∀ t ∈ Ioo (0 : ℝ) 1, f t = A * g t + B * k t := by
  intro h
  have s1 : Sol 0 (-1) 0 (Ioo 0 1) (fun t => (t : ℂ)) (fun _ => 1) (fun _ => 0) := fun t _ =>
    ⟨hasDerivAt_ofReal t, hasDerivAt_const t 1, by simp [gaussOp]⟩
  have s2 : Sol 0 (-1) 0 (Ioo 0 1) (fun _ => 1) (fun _ => 0) (fun _ => 0) := fun t _ =>
    ⟨hasDerivAt_const t 1, hasDerivAt_const t 0, by simp [gaussOp]⟩
  obtain ⟨A, B, hAB⟩ := h 0 (-1) 0 _ _ _ _ _ _ _ _ _ s1 s2 s2
  have e1 := hAB (1 / 4) ⟨by norm_num, by norm_num⟩
  have e2 := hAB (1 / 2) ⟨by norm_num, by norm_num⟩
  have := e1.trans e2.symm
  norm_num at this

/-- The coefficient of `connection` is determined: doubled, it fails at a = b = 1, c = 3/2. -/
theorem connection_control : ¬ ∀ a b c : ℂ, ND a b c → ND a b (a + b - c + 1) →
    ND (c - a) (c - b) (c - a - b + 1) → a + b - c ≠ 0 →
    ∃ A : ℂ, ∀ᶠ t : ℝ in 𝓝[<] 1, ₂F₁ a b c (t : ℂ) = A * ₂F₁ a b (a + b - c + 1) (1 - (t : ℂ)) +
      2 * (Gamma c * Gamma (a + b - c) / (Gamma a * Gamma b)) *
        ((1 - (t : ℂ)) ^ (-(a + b - c)) * ₂F₁ (c - a) (c - b) (c - a - b + 1) (1 - (t : ℂ))) := by
  intro h
  have h0 : (1 : ℂ) + 1 - 3 / 2 ≠ 0 := by norm_num
  have hc : ND (1 : ℂ) 1 (3 / 2) := nd_of_re (by norm_num) (by norm_num) (by norm_num)
  have h1 : ND (1 : ℂ) 1 (1 + 1 - 3 / 2 + 1) := nd_of_re (by norm_num) (by norm_num) (by norm_num)
  have h2 : ND ((3 : ℂ) / 2 - 1) (3 / 2 - 1) (3 / 2 - 1 - 1 + 1) := nd_of_re (by norm_num) (by norm_num) (by norm_num)
  obtain ⟨A, hA⟩ := h 1 1 (3 / 2) hc h1 h2 h0
  set G : ℂ := Gamma (3 / 2) * Gamma (1 + 1 - 3 / 2) / (Gamma 1 * Gamma 1)
  have hF : (fun u : ℝ => ₂F₁ (1 : ℂ) 1 (3 / 2) (u : ℂ)) =ᶠ[𝓝[<] 1] fun u =>
      A * ₂F₁ (1 : ℂ) 1 (1 + 1 - 3 / 2 + 1) (1 - (u : ℂ)) + (2 * G) * ((1 - (u : ℂ)) ^ (-(1 + 1 - 3 / 2 : ℂ)) *
        ₂F₁ ((3 : ℂ) / 2 - 1) (3 / 2 - 1) (3 / 2 - 1 - 1 + 1) (1 - (u : ℂ))) := hA
  have hB := coeff_unique hc (not_pole_sigma h1 h0) (analyticAt_const.mul (analyticAt_F_one_sub h1))
    (analyticAt_F_one_sub h2) (by simp [ordinaryHypergeometric_zero]) hF
  have hG : G ≠ 0 :=
    div_ne_zero (mul_ne_zero (Gamma_ne_zero (not_pole_of_re (by norm_num)))
      (Gamma_ne_zero (not_pole_of_re (by norm_num)))) (by simp)
  exact hG (by linear_combination hB)

end

end DSS.Proposition2
