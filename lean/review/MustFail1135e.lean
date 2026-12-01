import DSS

/-!
#1135: 28 mutated statements under the proof scripts of the true ones in `DSS/Proposition2Selection.lean` (row 5
of proof/FORMAL.md, the selection at x = 0; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135e.lean      -- exit 1, with 37 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135e.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Proposition2

open Complex Set Filter Topology Finset

noncomputable section

/-- The Wronskian's equation with the sign changed: false at R = P = 1, Q = 0, I = ℝ, f = 1, g = e^(−t), t = 0, where W
= −e^(−t) and R(f g'' − f'' g) = e^(−t) (1 vs −1). -/
theorem wrong_lwr_deriv {R P Q : ℝ → ℂ} {I : Set ℝ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : LSol R P Q I f f1 f2)
    (hg : LSol R P Q I g g1 g2) {t : ℝ} (ht : t ∈ I) :
    HasDerivAt (wr f f1 g g1) (f t * g2 t - f2 t * g t) t ∧
      R t * (f t * g2 t - f2 t * g t) = P t * wr f f1 g g1 t := by
  obtain ⟨d0, d1, e⟩ := hf t ht
  obtain ⟨k0, k1, e'⟩ := hg t ht
  refine ⟨?_, ?_⟩
  · convert (d0.mul k1).sub (d1.mul k0) using 1
    · funext x; simp [wr]
    · ring
  · simp only [wr]
    linear_combination f t * e' - g t * e

/-- Cramer's rule where W = 0: false at R = 1, P = Q = 0, I = ℝ, f = t, g = k = 1. -/
theorem wrong_lspan_of_wr {R P Q : ℝ → ℂ} {I : Set ℝ} (hI : IsOpen I) (hc : IsPreconnected I)
    (hR : ∀ t ∈ I, R t ≠ 0) {f f1 f2 g g1 g2 k k1 k2 : ℝ → ℂ} (hf : LSol R P Q I f f1 f2)
    (hg : LSol R P Q I g g1 g2) (hk : LSol R P Q I k k1 k2) (hW : ∀ t ∈ I, wr g g1 k k1 t = 0) :
    ∃ A B : ℂ, ∀ t ∈ I, f t = A * g t + B * k t ∧ f1 t = A * g1 t + B * k1 t := by
  have hq : ∀ {p p1 p2 q q1 q2 : ℝ → ℂ}, LSol R P Q I p p1 p2 → LSol R P Q I q q1 q2 →
      ∃ C, ∀ t ∈ I, wr p p1 q q1 t / wr g g1 k k1 t = C := by
    intro p p1 p2 q q1 q2 hp hq'
    refine hI.exists_is_const_of_deriv_eq_zero hc (fun t ht => ?_) (fun t ht => ?_)
    · exact ((lwr_deriv hp hq' ht).1.div (lwr_deriv hg hk ht).1 (hW t ht)).differentiableAt.differentiableWithinAt
    · obtain ⟨d1, e1⟩ := lwr_deriv hp hq' ht
      obtain ⟨d2, e2⟩ := lwr_deriv hg hk ht
      refine (d1.div d2 (hW t ht)).deriv.trans ?_
      rw [Pi.zero_apply, div_eq_zero_iff]
      left
      apply mul_left_cancel₀ (hR t ht)
      linear_combination wr g g1 k k1 t * e1 - wr p p1 q q1 t * e2
  obtain ⟨A, hA⟩ := hq hf hk
  obtain ⟨B, hB⟩ := hq hg hf
  refine ⟨A, B, fun t ht => ?_⟩
  rw [← hA t ht, ← hB t ht]
  refine ⟨?_, ?_⟩ <;> rw [div_mul_eq_mul_div, div_mul_eq_mul_div, ← add_div, eq_div_iff (hW t ht)] <;>
    simp only [wr] <;> ring

/-- Abel's identity with the factor's sign changed: false at R = P = 1, Q = 0, I = ℝ, f = 1, g = μ = e^(−t), where μ W =
−e^(−2t) is not constant. -/
theorem wrong_abel_const {R P Q : ℝ → ℂ} {I : Set ℝ} (hI : IsOpen I) (hc : IsPreconnected I) (hR : ∀ t ∈ I, R t ≠ 0)
    {f f1 f2 g g1 g2 μ μ1 : ℝ → ℂ} (hf : LSol R P Q I f f1 f2) (hg : LSol R P Q I g g1 g2)
    (hμ : ∀ t ∈ I, HasDerivAt μ (μ1 t) t) (hμR : ∀ t ∈ I, μ1 t * R t = -μ t * P t) :
    ∃ K, ∀ t ∈ I, μ t * wr f f1 g g1 t = K := by
  refine hI.exists_is_const_of_deriv_eq_zero hc (fun t ht => ?_) (fun t ht => ?_)
  · exact ((hμ t ht).mul (lwr_deriv hf hg ht).1).differentiableAt.differentiableWithinAt
  · obtain ⟨d, e⟩ := lwr_deriv hf hg ht
    refine ((hμ t ht).mul d).deriv.trans ?_
    rw [Pi.zero_apply]
    apply mul_left_cancel₀ (hR t ht)
    linear_combination wr f f1 g g1 t * hμR t ht + μ t * e

/-- The equation at n + 1: false at n = 2, s = 0, y = artanh x, which solves the equation at n = 2 (x²(1 − x²) y'' = 2x³
y'), while at n = 3 the left side gains x y' − y, 2/3 − artanh(1/2) ≠ 0 at x = 1/2. -/
theorem wrong_ysol_of_lop {n : ℕ} {s : ℂ} {y y1 y2 : ℝ → ℂ} (hy : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt y (y1 x) x)
    (hy1 : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt y1 (y2 x) x) (hL : ∀ x ∈ Ioo (0 : ℝ) 1, Lop n s y x = 0) :
    YSol (n + 1) s y y1 y2 := by
  intro x hx
  refine ⟨hy x hx, hy1 x hx, ?_⟩
  have hev : deriv y =ᶠ[𝓝 x] y1 := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with t ht using (hy t ht).deriv
  have e := hL x hx
  rw [Lop, hev.deriv_eq, (hy x hx).deriv, (hy1 x hx).deriv] at e
  linear_combination e

/-- x²(1 − x²) ≠ 0 on (0, 2): false at x = 1. -/
theorem wrong_R_ne {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 2) : (x : ℂ) ^ 2 * (1 - (x : ℂ) ^ 2) ≠ 0 := by
  refine mul_ne_zero (pow_ne_zero 2 (ofReal_ne_zero.2 hx.1.ne')) ?_
  rw [show 1 - (x : ℂ) ^ 2 = ((1 - x ^ 2 : ℝ) : ℂ) by push_cast; ring]
  exact ofReal_ne_zero.2 (by nlinarith [hx.1, hx.2])

/-- Gauss's equation at κ + 1: false at n = 2, s = 0, w = ₂F₁(1/2, 1; 5/2; t). Row 3's operator on x w(x²) is 4x³ times
Gauss's operator at κ on w, so w would solve Gauss's equation at κ and κ + 1, whose difference is w' = 0, while w'(0) =
1/5. -/
theorem wrong_ysol_of_sol {n : ℕ} {s : ℂ} {w w1 w2 : ℝ → ℂ}
    (hw : Sol ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 3) / 2) (Ioo 0 1) w w1 w2) :
    YSol n s (Yv w) (Yd w w1) (Ydd w1 w2) := by
  intro x hx
  show HasDerivAt (fun x : ℝ => (x : ℂ) * w (x ^ 2)) (w (x ^ 2) + 2 * (x : ℂ) ^ 2 * w1 (x ^ 2)) x ∧
    HasDerivAt (fun x : ℝ => w (x ^ 2) + 2 * (x : ℂ) ^ 2 * w1 (x ^ 2))
      (6 * (x : ℂ) * w1 (x ^ 2) + 4 * (x : ℂ) ^ 3 * w2 (x ^ 2)) x ∧ _
  obtain ⟨d0, d1, e⟩ := hw (x ^ 2) (sq_mem hx)
  have h2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * x) x := by simpa using hasDerivAt_pow 2 x
  have hW : HasDerivAt (fun t : ℝ => w (t ^ 2)) (((2 * x : ℝ) : ℂ) * w1 (x ^ 2)) x := by
    have := HasDerivAt.scomp (h := fun u : ℝ => u ^ 2) x d0 h2
    rw [Complex.real_smul] at this
    exact this
  have hW1 : HasDerivAt (fun t : ℝ => w1 (t ^ 2)) (((2 * x : ℝ) : ℂ) * w2 (x ^ 2)) x := by
    have := HasDerivAt.scomp (h := fun u : ℝ => u ^ 2) x d1 h2
    rw [Complex.real_smul] at this
    exact this
  refine ⟨?_, ?_, ?_⟩
  · convert (hasDerivAt_ofReal x).mul hW using 1; push_cast; ring
  · convert hW.add ((((hasDerivAt_ofReal x).pow 2).const_mul 2).mul hW1) using 1
    simp only [Pi.pow_apply]; push_cast; ring
  · simp only [gaussOp, Ydd, Yd, Yv] at e ⊢
    push_cast at e ⊢
    linear_combination 4 * (x : ℂ) ^ 3 * e

/-- The factor x³: false at w = 1, w' = 0, v = t, v' = 1, x = 1, where W(x, x³) = 2x³ and W(1, t) = 1. -/
theorem wrong_wr_Y (w w1 v v1 : ℝ → ℂ) (x : ℝ) :
    wr (Yv w) (Yd w w1) (Yv v) (Yd v v1) x = (x : ℂ) ^ 3 * wr w w1 v v1 (x ^ 2) := by
  simp only [wr, Yv, Yd]; ring

/-- 1 − x² ≠ 0 for x² ≤ 1: false at x = 1. -/
theorem wrong_one_sub_sq_ne {x : ℝ} (hx : x ^ 2 ≤ 1) : 1 - (x : ℂ) ^ 2 ≠ 0 := by
  rw [show 1 - (x : ℂ) ^ 2 = ((1 - x ^ 2 : ℝ) : ℂ) by push_cast; ring]
  exact ofReal_ne_zero.2 (by linarith)

/-- The derivative of μ at x² ≤ 1: false at n = 2, s = −3/2, x = 1, where μ = (1 − x²)^(1/2) and |μ(x)| = |1 − x²|^(1/2)
is not differentiable. -/
theorem wrong_hasDerivAt_muY (n : ℕ) (s : ℂ) {x : ℝ} (hx : x ^ 2 ≤ 1) : HasDerivAt (muY n s) (muY' n s x) x := by
  have hslit : 1 - (x : ℂ) ^ 2 ∈ slitPlane := by
    rw [show 1 - (x : ℂ) ^ 2 = ((1 - x ^ 2 : ℝ) : ℂ) by push_cast; ring]
    exact ofReal_mem_slitPlane.2 (by linarith)
  have d1 : HasDerivAt (fun z : ℂ => z ^ (n - 2)) (((n - 2 : ℕ) : ℂ) * (x : ℂ) ^ (n - 2 - 1)) x :=
    hasDerivAt_pow _ _
  have d2 : HasDerivAt (fun z : ℂ => (1 - z ^ 2) ^ (2 + s - (n : ℂ) / 2))
      ((2 + s - (n : ℂ) / 2) * (1 - (x : ℂ) ^ 2) ^ (2 + s - (n : ℂ) / 2 - 1) * -(2 * (x : ℂ))) x := by
    convert ((hasDerivAt_pow 2 (x : ℂ)).const_sub 1).cpow_const hslit using 1
    simp
  exact (d1.mul d2).comp_ofReal

/-- μ'R = μP at n = 1: false at s = 0, x = 1/2, where n − 2 = 0 in ℕ makes μ = (1 − x²)^(3/2), and the identity reads
−3x³ = −x − 2x³. -/
theorem wrong_muY_identity {n : ℕ} (hn : 1 ≤ n) (s : ℂ) {x : ℝ} (hx : x ^ 2 < 1) :
    muY' n s x * ((x : ℂ) ^ 2 * (1 - (x : ℂ) ^ 2)) =
      muY n s x * ((x : ℂ) * (n - 2 - 2 * (s + 1) * (x : ℂ) ^ 2)) := by
  have p0 := cpow_add (2 + s - (n : ℂ) / 2 - 1) 1 (one_sub_sq_ne hx)
  rw [cpow_one, sub_add_cancel] at p0
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 2 := ⟨n - 2, by omega⟩
  simp only [muY, muY', p0, Nat.add_sub_cancel]
  generalize (1 - (x : ℂ) ^ 2) ^ (2 + s - ((m + 2 : ℕ) : ℂ) / 2 - 1) = Q
  rcases m with _ | j
  · push_cast; ring
  · simp only [Nat.add_sub_cancel]; push_cast; ring


/-- x² < 1 on (0, 2): false at x = 3/2. -/
theorem wrong_sq_lt_one_of_mem {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 2) : x ^ 2 < 1 := by nlinarith [hx.1, hx.2]

/-- μ ≠ 0 on [0, 1]: false at n = 3, x = 0. -/
theorem wrong_muY_ne (n : ℕ) (s : ℂ) {x : ℝ} (hx : x ∈ Icc (0 : ℝ) 1) : muY n s x ≠ 0 :=
  mul_ne_zero (pow_ne_zero _ (ofReal_ne_zero.2 hx.1.ne'))
    fun h => one_sub_sq_ne (sq_lt_one_of_mem hx) ((cpow_eq_zero_iff _ _).1 h).1

/-- Abel's identity at n = 1: false for any two independent solutions, since the equation's Abel factor there is x⁻¹ (1
− x²)^(3/2 + s), so μ W = K x with K ≠ 0. -/
theorem wrong_abel_Y {n : ℕ} (hn : 1 ≤ n) {s : ℂ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : YSol n s f f1 f2)
    (hg : YSol n s g g1 g2) : ∃ K, ∀ x ∈ Ioo (0 : ℝ) 1, muY n s x * wr f f1 g g1 x = K :=
  abel_const isOpen_Ioo isPreconnected_Ioo (fun _ hx => R_ne hx) hf hg
    (fun _ hx => hasDerivAt_muY n s (sq_lt_one_of_mem hx)) (fun _ hx => muY_identity hn s (sq_lt_one_of_mem hx))

/-- W ≠ 0 everywhere from W(x₀) = 0: false at x = x₀ for any f, g, e.g. f = g = y_r. -/
theorem wrong_wr_ne_of_ne {n : ℕ} (hn : 2 ≤ n) {s : ℂ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : YSol n s f f1 f2)
    (hg : YSol n s g g1 g2) {x₀ : ℝ} (hx₀ : x₀ ∈ Ioo (0 : ℝ) 1) (h₀ : wr f f1 g g1 x₀ = 0) :
    ∀ x ∈ Ioo (0 : ℝ) 1, wr f f1 g g1 x ≠ 0 := by
  obtain ⟨K, hK⟩ := abel_Y hn hf hg
  have hK0 : K ≠ 0 := by rw [← hK x₀ hx₀]; exact mul_ne_zero (muY_ne n s hx₀) h₀
  intro x hx e
  apply hK0
  rw [← hK x hx, e, mul_zero]

/-- σ = 0: false at n = 0, s = i, where σ = s + 1 − n/2 = 1 + i. -/
theorem wrong_nd_loc (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ND ((1 + s) / 2) ((2 + s) / 2) ((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 + 1) ∧
      ND (((n : ℂ) + 1) / 2 - (1 + s) / 2) (((n : ℂ) + 1) / 2 - (2 + s) / 2)
        (((n : ℂ) + 1) / 2 - (1 + s) / 2 - (2 + s) / 2 + 1) ∧
      (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 = 0 := by
  refine ⟨nd_of_im ?_ ?_ ?_, nd_of_im ?_ ?_ ?_, fun e => hs ?_⟩
  all_goals first
    | (intro e; apply hs; simp at e; linarith)
    | (have := congrArg im e; simp at this; linarith)

/-- The basis's Wronskian vanishing: false at n = 2, s = i, x = 1/2, where the true `basis` gives W ≠ 0. -/
theorem wrong_basis {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) :
    YSol n s (Yv (loc₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
        (Yd (loc₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))
          (loc₁' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
        (Ydd (loc₁' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))
          (loc₁'' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))) ∧
      YSol n s (Yv (loc₂ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
        (Yd (loc₂ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))
          (loc₂' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
        (Ydd (loc₂' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))
          (loc₂'' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))) ∧
      ∀ x ∈ Ioo (0 : ℝ) 1,
        wr (Yv (loc₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
          (Yd (loc₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))
            (loc₁' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
          (Yv (loc₂ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
          (Yd (loc₂ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2))
            (loc₂' ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2)))
          x = 0 := by
  obtain ⟨h1, h2, h0⟩ := nd_loc n hs
  have hg := ysol_of_sol (sol_loc₁ h1)
  have hk := ysol_of_sol (sol_loc₂ h2)
  refine ⟨hg, hk, ?_⟩
  obtain ⟨δ, hδ, hδ1, hW⟩ := wr_loc_ne_zero h1 h2 h0
  have hx₀ : 1 - δ / 4 ∈ Ioo (0 : ℝ) 1 := ⟨by linarith, by linarith⟩
  refine wr_ne_of_ne hn hg hk hx₀ ?_
  rw [wr_Y]
  refine mul_ne_zero (mul_ne_zero two_ne_zero (pow_ne_zero 3 (ofReal_ne_zero.2 hx₀.1.ne'))) (hW _ ⟨?_, ?_⟩)
  · nlinarith
  · nlinarith

/-- f vanishing somewhere in place of f ≢ 0: false at f = f' = f'' = 0 (W(f, y) = 0 for every y), y = y_r, where
y_r'(0⁺) = 1. -/
theorem wrong_multiple_of_wr {n : ℕ} {s : ℂ} {y y1 y2 f f1 f2 g g1 g2 k k1 k2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
    (hf : YSol n s f f1 f2) (hg : YSol n s g g1 g2) (hk : YSol n s k k1 k2)
    (hW : ∀ x ∈ Ioo (0 : ℝ) 1, wr g g1 k k1 x ≠ 0) (hf0 : ∃ x₀ ∈ Ioo (0 : ℝ) 1, f x₀ = 0 ∨ f1 x₀ = 0)
    (h : ∀ x ∈ Ioo (0 : ℝ) 1, wr f f1 y y1 x = 0) :
    ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * f x ∧ y1 x = C * f1 x := by
  obtain ⟨A, B, hAB⟩ := lspan_of_wr isOpen_Ioo isPreconnected_Ioo (fun _ hx => R_ne hx) hy hg hk hW
  obtain ⟨A₁, B₁, hAB₁⟩ := lspan_of_wr isOpen_Ioo isPreconnected_Ioo (fun _ hx => R_ne hx) hf hg hk hW
  have hx : (1 / 2 : ℝ) ∈ Ioo (0 : ℝ) 1 := ⟨by norm_num, by norm_num⟩
  have hdet : A₁ * B - B₁ * A = 0 := by
    have e : wr f f1 y y1 (1 / 2) = (A₁ * B - B₁ * A) * wr g g1 k k1 (1 / 2) := by
      obtain ⟨e1, e2⟩ := hAB _ hx
      obtain ⟨e3, e4⟩ := hAB₁ _ hx
      simp only [wr]; rw [e1, e2, e3, e4]; ring
    exact (mul_eq_zero.1 (e.symm.trans (h _ hx))).resolve_right (hW _ hx)
  obtain ⟨x₀, hx₀, hne⟩ := hf0
  by_cases hA₁ : A₁ = 0
  · have hB₁ : B₁ ≠ 0 := by
      rintro rfl
      obtain ⟨e3, e4⟩ := hAB₁ _ hx₀
      rw [hA₁] at e3 e4
      rcases hne with hne | hne
      · exact hne (by rw [e3]; ring)
      · exact hne (by rw [e4]; ring)
    have hA : A = 0 := by
      rw [hA₁] at hdet
      exact (mul_eq_zero.1 (neg_eq_zero.1 (by linear_combination hdet))).resolve_left hB₁
    refine ⟨B / B₁, fun x hx => ?_⟩
    obtain ⟨e1, e2⟩ := hAB x hx
    obtain ⟨e3, e4⟩ := hAB₁ x hx
    rw [e1, e2, e3, e4, hA, hA₁]
    constructor <;> field_simp <;> ring
  · have hB : B = A / A₁ * B₁ := by
      field_simp
      linear_combination hdet
    refine ⟨A / A₁, fun x hx => ?_⟩
    obtain ⟨e1, e2⟩ := hAB x hx
    obtain ⟨e3, e4⟩ := hAB₁ x hx
    rw [e1, e2, e3, e4, hB]
    constructor <;> field_simp

/-- y_r = 2x ₂F₁: false at n = 0, s = −1, x = 1/2, where α = 0 makes ₂F₁ = 1 (1/2 vs 1). -/
theorem wrong_yr_eq (n : ℕ) (s : ℂ) (x : ℝ) :
    yr n s x = 2 * (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) := by
  simp [yr, Yv]

/-- y_r solving the equation at n + 1: false at n = 2, s = i near x = 0⁺, where the left side gains x y_r' − y_r = 2x³
F'(x²), and F'(0) = αβ/κ ≠ 0. -/
theorem wrong_ysol_yr (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) : YSol (n + 1) s (yr n s) (yr' n s) (yr'' n s) :=
  ysol_of_sol (sol_F (ND_abk n hs))

/-- y_r'(0) = 0: false, y_r'(0) = ₂F₁(0) = 1. -/
theorem wrong_continuousAt_yr (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ContinuousAt (yr n s) 0 ∧ ContinuousAt (yr' n s) 0 ∧ yr n s 0 = 0 ∧ yr' n s 0 = 0 := by
  have h := ND_abk n hs
  have hsq : ContinuousAt (fun x : ℝ => ((x ^ 2 : ℝ) : ℂ)) 0 :=
    (continuous_ofReal.comp (continuous_pow 2)).continuousAt
  have hF := ContinuousAt.comp_of_eq (hasDerivAt_F (z := 0) h (by simp)).continuousAt hsq (by simp)
  have hdF := ContinuousAt.comp_of_eq (hasDerivAt_dF (z := 0) h (by simp)).continuousAt hsq (by simp)
  refine ⟨continuous_ofReal.continuousAt.mul hF, hF.add ((continuous_ofReal.continuousAt.pow 2).const_mul 2 |>.mul hdF),
    by simp [yr, Yv], by simp [yr', Yd, ordinaryHypergeometric_zero]⟩

/-- A point of (0, 0): false, the interval is empty. -/
theorem wrong_yr_ne (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) : ∃ x₀ ∈ Ioo (0 : ℝ) 0, yr n s x₀ ≠ 0 ∨ yr' n s x₀ ≠ 0 := by
  obtain ⟨-, h1, -, h1'⟩ := continuousAt_yr n hs
  obtain ⟨x, hx, hx'⟩ := (((h1.eventually_ne (by rw [h1']; exact one_ne_zero)).filter_mono nhdsWithin_le_nhds).and
    (Ioo_mem_nhdsGT one_pos)).exists (f := 𝓝[>] (0 : ℝ))
  exact ⟨x, hx', Or.inr hx⟩

/-- μ W → 1: false at y = k/K for a solution k with μ W(y_r, k) = K ≠ 0 (`basis` and Abel's identity), where y is not a
multiple of y_r, whose μ W(y_r, y_r) is 0. -/
theorem wrong_selection_of_tendsto {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ}
    (hy : YSol n s y y1 y2) (hlim : Tendsto (fun x => muY n s x * wr (yr n s) (yr' n s) y y1 x) (𝓝[>] 0) (𝓝 1)) :
    ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * yr n s x ∧ y1 x = C * yr' n s x := by
  have hr := ysol_yr n hs
  obtain ⟨K, hK⟩ := abel_Y hn hr hy
  have hK0 : K = 0 := by
    refine tendsto_nhds_unique (tendsto_const_nhds.congr' ?_) hlim
    filter_upwards [Ioo_mem_nhdsGT one_pos] with x hx using (hK x hx).symm
  obtain ⟨hg, hk, hW⟩ := basis hn hs
  refine multiple_of_wr hy hr hg hk hW (yr_ne n hs) fun x hx => ?_
  have e := hK x hx
  rw [hK0] at e
  exact (mul_eq_zero.1 e).resolve_left (muY_ne n s hx)

/-- μ(0) = 0 at n = 2: false at s = 0, where μ(0) = 0⁰ 1² = 1. -/
theorem wrong_muY_zero {n : ℕ} (hn : 2 ≤ n) (s : ℂ) : muY n s 0 = 0 := by
  simp [muY, zero_pow (show n - 2 ≠ 0 by omega)]

/-- μ → μ(1) at 0⁺: false at n = 2, s = 0, where μ = (1 − x²)² (1 vs 0). -/
theorem wrong_tendsto_muY (n : ℕ) (s : ℂ) : Tendsto (muY n s) (𝓝[>] 0) (𝓝 (muY n s 1)) :=
  (hasDerivAt_muY n s (by norm_num : (0 : ℝ) ^ 2 < 1)).continuousAt.tendsto.mono_left nhdsWithin_le_nhds

/-- Bounded y and y' select y_r at n = 2: false at y = (1 − x)^(−s), as in `selection_two_control`. -/
theorem wrong_selection {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
    (hb : IsBoundedUnder (· ≤ ·) (𝓝[>] 0) fun x => ‖y x‖) (hb1 : IsBoundedUnder (· ≤ ·) (𝓝[>] 0) fun x => ‖y1 x‖) :
    ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * yr n s x ∧ y1 x = C * yr' n s x := by
  refine selection_of_tendsto (by omega) hs hy ?_
  obtain ⟨h0, h1, -, -⟩ := continuousAt_yr n hs
  have hμ := tendsto_muY n s
  rw [muY_zero hn] at hμ
  have t1 := (hμ.zero_mul_isBoundedUnder_le (h0.tendsto.mono_left nhdsWithin_le_nhds).norm.isBoundedUnder_le)
  have t2 := (hμ.zero_mul_isBoundedUnder_le (h1.tendsto.mono_left nhdsWithin_le_nhds).norm.isBoundedUnder_le)
  have := (t1.zero_mul_isBoundedUnder_le hb1).sub (t2.zero_mul_isBoundedUnder_le hb)
  rw [sub_zero] at this
  refine this.congr fun x => ?_
  simp only [wr]; ring

/-- y → 1 at 0⁺: false at n = 2, y = (1 − x)^(−s) (`ysol_two`), since every C y_r tends to 0. -/
theorem wrong_selection_zero {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
    (h0 : Tendsto y (𝓝[>] 0) (𝓝 1)) (hb1 : IsBoundedUnder (· ≤ ·) (𝓝[>] 0) fun x => ‖y1 x‖) :
    ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * yr n s x ∧ y1 x = C * yr' n s x := by
  refine selection_of_tendsto hn hs hy ?_
  obtain ⟨c0, c1, v0, v1⟩ := continuousAt_yr n hs
  have hμ := tendsto_muY n s
  have t1 : Tendsto (fun x => muY n s x * yr n s x) (𝓝[>] 0) (𝓝 0) := by
    simpa [v0] using hμ.mul (c0.tendsto.mono_left nhdsWithin_le_nhds)
  have t2 := (hμ.mul (c1.tendsto.mono_left nhdsWithin_le_nhds)).mul h0
  rw [mul_zero] at t2
  have := (t1.zero_mul_isBoundedUnder_le hb1).sub t2
  rw [sub_zero] at this
  refine this.congr fun x => ?_
  simp only [wr]; ring

/-- Even y: false at n = 2, y = (1 − x)^(−s) + (1 + x)^(−s), which is even, continuous, solves the equation (x → −x maps
solutions to solutions at n = 2) and tends to 2 at 0⁺, while every C y_r tends to 0. -/
theorem wrong_selection_odd {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
    (hodd : ∀ x, y (-x) = y x) (hc : ContinuousAt y 0) (hb1 : IsBoundedUnder (· ≤ ·) (𝓝[>] 0) fun x => ‖y1 x‖) :
    ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * yr n s x ∧ y1 x = C * yr' n s x := by
  have hy0 : y 0 = 0 := by
    have := hodd 0
    rw [neg_zero] at this
    linear_combination this / 2
  refine selection_zero hn hs hy ?_ hb1
  rw [← hy0]
  exact hc.tendsto.mono_left nhdsWithin_le_nhds


/-- (1 − x)^(−s) with the derivative s(1 − x)^(−s): false at s = 1, x = 1/2 (4 vs 2). -/
theorem wrong_ysol_two (s : ℂ) :
    YSol 2 s (fun x => (1 - (x : ℂ)) ^ (-s)) (fun x => s * (1 - (x : ℂ)) ^ (-s))
      (fun x => s * (s + 1) * (1 - (x : ℂ)) ^ (-s - 1 - 1)) := by
  intro t ht
  have hslit : 1 - (t : ℂ) ∈ slitPlane := by
    rw [ofReal_one_sub]; exact ofReal_mem_slitPlane.2 (by linarith [ht.2])
  have dP : ∀ x : ℂ, HasDerivAt (fun u : ℝ => (1 - (u : ℂ)) ^ x) (x * (1 - (t : ℂ)) ^ (x - 1) * (-1)) t :=
    fun x => (((hasDerivAt_id (t : ℂ)).const_sub 1).cpow_const hslit).comp_ofReal
  refine ⟨(dP (-s)).congr_deriv (by ring), ((dP (-s - 1)).const_mul s).congr_deriv (by ring), ?_⟩
  have p0 := one_sub_cpow_succ (-s - 1) ht.2
  have p1 := one_sub_cpow_succ (-s - 1 - 1) ht.2
  rw [sub_add_cancel] at p0 p1
  simp only
  rw [p0, p1]
  generalize (1 - (t : ℂ)) ^ (-s - 1 - 1) = P
  push_cast
  ring

end

end DSS.Proposition2
