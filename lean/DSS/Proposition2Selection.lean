import DSS.Proposition2Connection

/-!
# Proposition 2 of the math paper: the selection at x = 0 of row 5 (#1135)

Row 3's equation x²(1 − x²)y'' + x(n − 2 − 2(s + 1)x²)y' − (n − 2 + s(s + 1)x²)y = 0 (`Lop`, `YSol`) has the
solution y_r(x) = x ₂F₁(α, β; κ; x²), α = (1 + s)/2, β = (2 + s)/2, κ = (n + 1)/2 (`ysol_yr`, from `Lop_gauss`'s
reduction to Gauss's equation, `ysol_of_sol`). The paper selects y_r at x = 0 by regularity for n > 2 and by parity
for n = 2. This file proves that selection with Wronskians, for n ≥ 2 and Im s ≠ 0:

1. Cramer's rule and Abel's identity (DLMF 1.13.5) for R y'' + P y' + Q y = 0 (`lspan_of_wr`, `abel_const`); for
   row 3's equation μ W(f, g) is constant on 0 < x < 1, with μ(x) = x^(n−2) (1 − x²)^(2 + s − n/2) (`muY_identity`,
   `abel_Y`);
2. a basis on all of 0 < x < 1: x loc₁(x²) and x loc₂(x²), whose Wronskian `wr_loc_ne_zero` makes non-zero near
   x = 1 and Abel's identity non-zero everywhere (`basis`);
3. a solution y with μ W(y_r, y) → 0 as x → 0⁺ is C y_r on 0 < x < 1, with y' = C y_r' (`selection_of_tendsto`);
4. so y = C y_r if n ≥ 3 and y, y' are bounded near 0⁺ (`selection`, μ(0) = 0), if y → 0 and y' is bounded near 0⁺
   (`selection_zero`), or if y is odd, continuous at 0 and y' is bounded near 0⁺ (`selection_odd`, the paper's parity
   for n = 2).

The exponents 0 and 1 − κ at z = 0 are not used. Controls, false statements proved false: `selection_control`
(no regularity: x loc₁(x²) and x loc₂(x²) are not both multiples of y_r) and `selection_two_control` (at n = 2,
(1 − x)^(−s) solves the equation with y, y' bounded near 0 and is no multiple of y_r, so `selection` needs n ≥ 3).
-/

namespace DSS.Proposition2

open Complex Set Filter Topology Finset

noncomputable section

/-! ### Cramer's rule and Abel's identity -/

/-- y solves R y'' + P y' + Q y = 0 on I, with y' = y1 and y'' = y2 there. -/
def LSol (R P Q : ℝ → ℂ) (I : Set ℝ) (y y1 y2 : ℝ → ℂ) : Prop :=
  ∀ t ∈ I, HasDerivAt y (y1 t) t ∧ HasDerivAt y1 (y2 t) t ∧ R t * y2 t + P t * y1 t + Q t * y t = 0

/-- W' = f g'' − f'' g, and R W' = −P W for two solutions. -/
theorem lwr_deriv {R P Q : ℝ → ℂ} {I : Set ℝ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : LSol R P Q I f f1 f2)
    (hg : LSol R P Q I g g1 g2) {t : ℝ} (ht : t ∈ I) :
    HasDerivAt (wr f f1 g g1) (f t * g2 t - f2 t * g t) t ∧
      R t * (f t * g2 t - f2 t * g t) = -P t * wr f f1 g g1 t := by
  obtain ⟨d0, d1, e⟩ := hf t ht
  obtain ⟨k0, k1, e'⟩ := hg t ht
  refine ⟨?_, ?_⟩
  · convert (d0.mul k1).sub (d1.mul k0) using 1
    · funext x; simp [wr]
    · ring
  · simp only [wr]
    linear_combination f t * e' - g t * e

/-- **Cramer's rule.** On an open preconnected I where R and the Wronskian of the solutions g and k have no zero,
every solution f is A g + B k, and f' = A g' + B k', with constants A and B. -/
theorem lspan_of_wr {R P Q : ℝ → ℂ} {I : Set ℝ} (hI : IsOpen I) (hc : IsPreconnected I)
    (hR : ∀ t ∈ I, R t ≠ 0) {f f1 f2 g g1 g2 k k1 k2 : ℝ → ℂ} (hf : LSol R P Q I f f1 f2)
    (hg : LSol R P Q I g g1 g2) (hk : LSol R P Q I k k1 k2) (hW : ∀ t ∈ I, wr g g1 k k1 t ≠ 0) :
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

/-- **Abel's identity** (DLMF 1.13.5). If μ' R = μ P on I, then μ W(f, g) is constant on I for any two solutions f
and g. -/
theorem abel_const {R P Q : ℝ → ℂ} {I : Set ℝ} (hI : IsOpen I) (hc : IsPreconnected I) (hR : ∀ t ∈ I, R t ≠ 0)
    {f f1 f2 g g1 g2 μ μ1 : ℝ → ℂ} (hf : LSol R P Q I f f1 f2) (hg : LSol R P Q I g g1 g2)
    (hμ : ∀ t ∈ I, HasDerivAt μ (μ1 t) t) (hμR : ∀ t ∈ I, μ1 t * R t = μ t * P t) :
    ∃ K, ∀ t ∈ I, μ t * wr f f1 g g1 t = K := by
  refine hI.exists_is_const_of_deriv_eq_zero hc (fun t ht => ?_) (fun t ht => ?_)
  · exact ((hμ t ht).mul (lwr_deriv hf hg ht).1).differentiableAt.differentiableWithinAt
  · obtain ⟨d, e⟩ := lwr_deriv hf hg ht
    refine ((hμ t ht).mul d).deriv.trans ?_
    rw [Pi.zero_apply]
    apply mul_left_cancel₀ (hR t ht)
    linear_combination wr f f1 g g1 t * hμR t ht + μ t * e

/-! ### Row 3's equation -/

/-- y solves row 3's equation x²(1 − x²)y'' + x(n − 2 − 2(s + 1)x²)y' − (n − 2 + s(s + 1)x²)y = 0 on 0 < x < 1,
with y' = y1 and y'' = y2 there. -/
def YSol (n : ℕ) (s : ℂ) (y y1 y2 : ℝ → ℂ) : Prop :=
  LSol (fun x => (x : ℂ) ^ 2 * (1 - (x : ℂ) ^ 2)) (fun x => (x : ℂ) * (n - 2 - 2 * (s + 1) * (x : ℂ) ^ 2))
    (fun x => -(n - 2 + s * (s + 1) * (x : ℂ) ^ 2)) (Ioo 0 1) y y1 y2

/-- A twice differentiable y with `Lop n s y = 0` on 0 < x < 1 (row 3's `reduction`) is a `YSol`. -/
theorem ysol_of_lop {n : ℕ} {s : ℂ} {y y1 y2 : ℝ → ℂ} (hy : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt y (y1 x) x)
    (hy1 : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt y1 (y2 x) x) (hL : ∀ x ∈ Ioo (0 : ℝ) 1, Lop n s y x = 0) :
    YSol n s y y1 y2 := by
  intro x hx
  refine ⟨hy x hx, hy1 x hx, ?_⟩
  have hev : deriv y =ᶠ[𝓝 x] y1 := by
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with t ht using (hy t ht).deriv
  have e := hL x hx
  rw [Lop, hev.deriv_eq, (hy x hx).deriv, (hy1 x hx).deriv] at e
  linear_combination e

theorem R_ne {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : (x : ℂ) ^ 2 * (1 - (x : ℂ) ^ 2) ≠ 0 := by
  refine mul_ne_zero (pow_ne_zero 2 (ofReal_ne_zero.2 hx.1.ne')) ?_
  rw [show 1 - (x : ℂ) ^ 2 = ((1 - x ^ 2 : ℝ) : ℂ) by push_cast; ring]
  exact ofReal_ne_zero.2 (by nlinarith [hx.1, hx.2])

/-- Y w = x w(x²). -/
def Yv (w : ℝ → ℂ) (x : ℝ) : ℂ := (x : ℂ) * w (x ^ 2)

/-- (Y w)' = w(x²) + 2x² w'(x²), with w' = w1. -/
def Yd (w w1 : ℝ → ℂ) (x : ℝ) : ℂ := w (x ^ 2) + 2 * (x : ℂ) ^ 2 * w1 (x ^ 2)

/-- (Y w)'' = 6x w'(x²) + 4x³ w''(x²), with w' = w1 and w'' = w2. -/
def Ydd (w1 w2 : ℝ → ℂ) (x : ℝ) : ℂ := 6 * (x : ℂ) * w1 (x ^ 2) + 4 * (x : ℂ) ^ 3 * w2 (x ^ 2)

/-- If w solves Gauss's equation with α, β, κ on (0, 1), then x w(x²) solves row 3's equation (`Lop_gauss`). -/
theorem ysol_of_sol {n : ℕ} {s : ℂ} {w w1 w2 : ℝ → ℂ}
    (hw : Sol ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (Ioo 0 1) w w1 w2) :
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

/-- W(x w(x²), x v(x²)) = 2x³ W(w, v)(x²). -/
theorem wr_Y (w w1 v v1 : ℝ → ℂ) (x : ℝ) :
    wr (Yv w) (Yd w w1) (Yv v) (Yd v v1) x = 2 * (x : ℂ) ^ 3 * wr w w1 v v1 (x ^ 2) := by
  simp only [wr, Yv, Yd]; ring

/-- μ(x) = x^(n−2) (1 − x²)^(2 + s − n/2), Abel's factor for row 3's equation. -/
def muY (n : ℕ) (s : ℂ) (x : ℝ) : ℂ := (x : ℂ) ^ (n - 2) * (1 - (x : ℂ) ^ 2) ^ (2 + s - (n : ℂ) / 2)

/-- μ'. -/
def muY' (n : ℕ) (s : ℂ) (x : ℝ) : ℂ :=
  ((n - 2 : ℕ) : ℂ) * (x : ℂ) ^ (n - 2 - 1) * (1 - (x : ℂ) ^ 2) ^ (2 + s - (n : ℂ) / 2) +
    (x : ℂ) ^ (n - 2) * ((2 + s - (n : ℂ) / 2) * (1 - (x : ℂ) ^ 2) ^ (2 + s - (n : ℂ) / 2 - 1) * -(2 * (x : ℂ)))

theorem one_sub_sq_ne {x : ℝ} (hx : x ^ 2 < 1) : 1 - (x : ℂ) ^ 2 ≠ 0 := by
  rw [show 1 - (x : ℂ) ^ 2 = ((1 - x ^ 2 : ℝ) : ℂ) by push_cast; ring]
  exact ofReal_ne_zero.2 (by linarith)

theorem hasDerivAt_muY (n : ℕ) (s : ℂ) {x : ℝ} (hx : x ^ 2 < 1) : HasDerivAt (muY n s) (muY' n s x) x := by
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

/-- μ' R = μ P for row 3's equation, n ≥ 2. -/
theorem muY_identity {n : ℕ} (hn : 2 ≤ n) (s : ℂ) {x : ℝ} (hx : x ^ 2 < 1) :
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


theorem sq_lt_one_of_mem {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : x ^ 2 < 1 := by nlinarith [hx.1, hx.2]

theorem muY_ne (n : ℕ) (s : ℂ) {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : muY n s x ≠ 0 :=
  mul_ne_zero (pow_ne_zero _ (ofReal_ne_zero.2 hx.1.ne'))
    fun h => one_sub_sq_ne (sq_lt_one_of_mem hx) ((cpow_eq_zero_iff _ _).1 h).1

/-- **Abel's identity for row 3's equation.** μ W(f, g) is constant on 0 < x < 1 for two solutions f and g. -/
theorem abel_Y {n : ℕ} (hn : 2 ≤ n) {s : ℂ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : YSol n s f f1 f2)
    (hg : YSol n s g g1 g2) : ∃ K, ∀ x ∈ Ioo (0 : ℝ) 1, muY n s x * wr f f1 g g1 x = K :=
  abel_const isOpen_Ioo isPreconnected_Ioo (fun _ hx => R_ne hx) hf hg
    (fun _ hx => hasDerivAt_muY n s (sq_lt_one_of_mem hx)) (fun _ hx => muY_identity hn s (sq_lt_one_of_mem hx))

/-- Two solutions whose Wronskian is non-zero at one point of 0 < x < 1 have a Wronskian with no zero there. -/
theorem wr_ne_of_ne {n : ℕ} (hn : 2 ≤ n) {s : ℂ} {f f1 f2 g g1 g2 : ℝ → ℂ} (hf : YSol n s f f1 f2)
    (hg : YSol n s g g1 g2) {x₀ : ℝ} (hx₀ : x₀ ∈ Ioo (0 : ℝ) 1) (h₀ : wr f f1 g g1 x₀ ≠ 0) :
    ∀ x ∈ Ioo (0 : ℝ) 1, wr f f1 g g1 x ≠ 0 := by
  obtain ⟨K, hK⟩ := abel_Y hn hf hg
  have hK0 : K ≠ 0 := by rw [← hK x₀ hx₀]; exact mul_ne_zero (muY_ne n s hx₀) h₀
  intro x hx e
  apply hK0
  rw [← hK x hx, e, mul_zero]

/-- The parameters of row 5 for Im s ≠ 0: no parameter of ₂F₁(α, β; σ + 1; ·) or ₂F₁(κ − α, κ − β; 1 − σ; ·) is a
non-positive integer, and σ = α + β − κ ≠ 0. -/
theorem nd_loc (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ND ((1 + s) / 2) ((2 + s) / 2) ((1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 + 1) ∧
      ND (((n : ℂ) + 1) / 2 - (1 + s) / 2) (((n : ℂ) + 1) / 2 - (2 + s) / 2)
        (((n : ℂ) + 1) / 2 - (1 + s) / 2 - (2 + s) / 2 + 1) ∧
      (1 + s) / 2 + (2 + s) / 2 - ((n : ℂ) + 1) / 2 ≠ 0 := by
  refine ⟨nd_of_im ?_ ?_ ?_, nd_of_im ?_ ?_ ?_, fun e => hs ?_⟩
  all_goals first
    | (intro e; apply hs; simp at e; linarith)
    | (have := congrArg im e; simp at this; linarith)

/-- **A basis on 0 < x < 1.** For n ≥ 2 and Im s ≠ 0, x loc₁(x²) and x loc₂(x²) solve row 3's equation, and their
Wronskian has no zero on 0 < x < 1: `wr_loc_ne_zero` gives one point near x = 1, and Abel's identity the rest. -/
theorem basis {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) :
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
          x ≠ 0 := by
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

/-- **Uniqueness up to a constant.** Given a basis g, k on 0 < x < 1 and a solution f that is not zero with its
derivative at some point, every solution y whose Wronskian with f vanishes on 0 < x < 1 is C f there. -/
theorem multiple_of_wr {n : ℕ} {s : ℂ} {y y1 y2 f f1 f2 g g1 g2 k k1 k2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
    (hf : YSol n s f f1 f2) (hg : YSol n s g g1 g2) (hk : YSol n s k k1 k2)
    (hW : ∀ x ∈ Ioo (0 : ℝ) 1, wr g g1 k k1 x ≠ 0) (hf0 : ∃ x₀ ∈ Ioo (0 : ℝ) 1, f x₀ ≠ 0 ∨ f1 x₀ ≠ 0)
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

/-- y_r(x) = x ₂F₁(α, β; κ; x²), the solution of row 3's equation that the paper selects at x = 0. -/
def yr (n : ℕ) (s : ℂ) : ℝ → ℂ := Yv fun t => ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (t : ℂ)

/-- y_r'. -/
def yr' (n : ℕ) (s : ℂ) : ℝ → ℂ :=
  Yd (fun t => ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (t : ℂ))
    fun t => dF ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (t : ℂ)

/-- y_r''. -/
def yr'' (n : ℕ) (s : ℂ) : ℝ → ℂ :=
  Ydd (fun t => dF ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (t : ℂ))
    fun t => ddF ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) (t : ℂ)

theorem yr_eq (n : ℕ) (s : ℂ) (x : ℝ) :
    yr n s x = (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (((n : ℂ) + 1) / 2) ((x : ℂ) ^ 2) := by
  simp [yr, Yv]

theorem ysol_yr (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) : YSol n s (yr n s) (yr' n s) (yr'' n s) :=
  ysol_of_sol (sol_F (ND_abk n hs))

/-- y_r and y_r' are continuous at x = 0, with y_r(0) = 0 and y_r'(0) = 1. -/
theorem continuousAt_yr (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) :
    ContinuousAt (yr n s) 0 ∧ ContinuousAt (yr' n s) 0 ∧ yr n s 0 = 0 ∧ yr' n s 0 = 1 := by
  have h := ND_abk n hs
  have hsq : ContinuousAt (fun x : ℝ => ((x ^ 2 : ℝ) : ℂ)) 0 :=
    (continuous_ofReal.comp (continuous_pow 2)).continuousAt
  have hF := ContinuousAt.comp_of_eq (hasDerivAt_F (z := 0) h (by simp)).continuousAt hsq (by simp)
  have hdF := ContinuousAt.comp_of_eq (hasDerivAt_dF (z := 0) h (by simp)).continuousAt hsq (by simp)
  refine ⟨continuous_ofReal.continuousAt.mul hF, hF.add ((continuous_ofReal.continuousAt.pow 2).const_mul 2 |>.mul hdF),
    by simp [yr, Yv], by simp [yr', Yd, ordinaryHypergeometric_zero]⟩

/-- y_r is not zero somewhere on 0 < x < 1. -/
theorem yr_ne (n : ℕ) {s : ℂ} (hs : s.im ≠ 0) : ∃ x₀ ∈ Ioo (0 : ℝ) 1, yr n s x₀ ≠ 0 ∨ yr' n s x₀ ≠ 0 := by
  obtain ⟨-, h1, -, h1'⟩ := continuousAt_yr n hs
  obtain ⟨x, hx, hx'⟩ := (((h1.eventually_ne (by rw [h1']; exact one_ne_zero)).filter_mono nhdsWithin_le_nhds).and
    (Ioo_mem_nhdsGT one_pos)).exists (f := 𝓝[>] (0 : ℝ))
  exact ⟨x, hx', Or.inr hx⟩

/-! ### The selection -/

/-- **The selection at x = 0, core.** For n ≥ 2 and Im s ≠ 0, a solution y of row 3's equation on 0 < x < 1 with
μ W(y_r, y) → 0 as x → 0⁺ is C y_r there, with y' = C y_r'. -/
theorem selection_of_tendsto {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ}
    (hy : YSol n s y y1 y2) (hlim : Tendsto (fun x => muY n s x * wr (yr n s) (yr' n s) y y1 x) (𝓝[>] 0) (𝓝 0)) :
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

theorem muY_zero {n : ℕ} (hn : 3 ≤ n) (s : ℂ) : muY n s 0 = 0 := by
  simp [muY, zero_pow (show n - 2 ≠ 0 by omega)]

theorem tendsto_muY (n : ℕ) (s : ℂ) : Tendsto (muY n s) (𝓝[>] 0) (𝓝 (muY n s 0)) :=
  (hasDerivAt_muY n s (by norm_num : (0 : ℝ) ^ 2 < 1)).continuousAt.tendsto.mono_left nhdsWithin_le_nhds

/-- **Row 5, the selection at x = 0 for n > 2 (regularity).** For n ≥ 3 and Im s ≠ 0, a solution y of row 3's
equation on 0 < x < 1 with y and y' bounded near x = 0⁺ is C x ₂F₁(α, β; κ; x²), with y' = C y_r'. -/
theorem selection {n : ℕ} (hn : 3 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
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

/-- **Row 5, the selection at x = 0 for y → 0.** For n ≥ 2 and Im s ≠ 0, a solution y of row 3's equation on
0 < x < 1 with y → 0 and y' bounded as x → 0⁺ is C x ₂F₁(α, β; κ; x²), with y' = C y_r'. -/
theorem selection_zero {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
    (h0 : Tendsto y (𝓝[>] 0) (𝓝 0)) (hb1 : IsBoundedUnder (· ≤ ·) (𝓝[>] 0) fun x => ‖y1 x‖) :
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

/-- **Row 5, the selection at x = 0 for n = 2 (parity).** For n ≥ 2 and Im s ≠ 0, an odd y, continuous at 0, that
solves row 3's equation on 0 < x < 1 with y' bounded near 0⁺ is C x ₂F₁(α, β; κ; x²) there. -/
theorem selection_odd {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) {y y1 y2 : ℝ → ℂ} (hy : YSol n s y y1 y2)
    (hodd : ∀ x, y (-x) = -y x) (hc : ContinuousAt y 0) (hb1 : IsBoundedUnder (· ≤ ·) (𝓝[>] 0) fun x => ‖y1 x‖) :
    ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * yr n s x ∧ y1 x = C * yr' n s x := by
  have hy0 : y 0 = 0 := by
    have := hodd 0
    rw [neg_zero] at this
    linear_combination this / 2
  refine selection_zero hn hs hy ?_ hb1
  rw [← hy0]
  exact hc.tendsto.mono_left nhdsWithin_le_nhds


/-! ### Controls -/

/-- The regularity hypothesis is needed in `selection`: without it, x loc₁(x²) or x loc₂(x²) is a solution that is no
multiple of y_r, since their Wronskian has no zero. -/
theorem selection_control {n : ℕ} (hn : 2 ≤ n) {s : ℂ} (hs : s.im ≠ 0) :
    ¬ ∀ y y1 y2 : ℝ → ℂ, YSol n s y y1 y2 →
      ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * yr n s x ∧ y1 x = C * yr' n s x := by
  intro h
  obtain ⟨hg, hk, hW⟩ := basis hn hs
  obtain ⟨C₁, h₁⟩ := h _ _ _ hg
  obtain ⟨C₂, h₂⟩ := h _ _ _ hk
  have hx : (1 / 2 : ℝ) ∈ Ioo (0 : ℝ) 1 := ⟨by norm_num, by norm_num⟩
  apply hW _ hx
  simp only [wr]
  rw [(h₁ _ hx).1, (h₁ _ hx).2, (h₂ _ hx).1, (h₂ _ hx).2]
  ring

/-- (1 − x)^(−s) solves row 3's equation at n = 2. -/
theorem ysol_two (s : ℂ) :
    YSol 2 s (fun x => (1 - (x : ℂ)) ^ (-s)) (fun x => s * (1 - (x : ℂ)) ^ (-s - 1))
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

/-- At n = 2 bounded y and y' do not select (so `selection` needs n ≥ 3): (1 − x)^(−s) solves row 3's equation,
is bounded with its derivative near x = 0, and tends to 1, while every multiple of y_r tends to 0. -/
theorem selection_two_control {s : ℂ} (hs : s.im ≠ 0) :
    ¬ ∀ y y1 y2 : ℝ → ℂ, YSol 2 s y y1 y2 → IsBoundedUnder (· ≤ ·) (𝓝[>] 0) (fun x => ‖y x‖) →
      IsBoundedUnder (· ≤ ·) (𝓝[>] 0) (fun x => ‖y1 x‖) →
      ∃ C : ℂ, ∀ x ∈ Ioo (0 : ℝ) 1, y x = C * yr 2 s x ∧ y1 x = C * yr' 2 s x := by
  intro h
  have hslit : 1 - ((0 : ℝ) : ℂ) ∈ slitPlane := by simp
  have dP : ∀ x : ℂ, HasDerivAt (fun u : ℝ => (1 - (u : ℂ)) ^ x) (x * (1 - ((0 : ℝ) : ℂ)) ^ (x - 1) * (-1)) 0 :=
    fun x => (((hasDerivAt_id ((0 : ℝ) : ℂ)).const_sub 1).cpow_const hslit).comp_ofReal
  have c0 := ((dP (-s)).continuousAt.tendsto).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
  have c1 := (((dP (-s - 1)).const_mul s).continuousAt.tendsto).mono_left (nhdsWithin_le_nhds (s := Ioi 0))
  obtain ⟨C, hC⟩ := h _ _ _ (ysol_two s) c0.norm.isBoundedUnder_le c1.norm.isBoundedUnder_le
  obtain ⟨r0, -, v0, -⟩ := continuousAt_yr 2 hs
  have t1 : Tendsto (fun x => C * yr 2 s x) (𝓝[>] 0) (𝓝 0) := by
    simpa [v0] using (r0.tendsto.mono_left nhdsWithin_le_nhds).const_mul C
  have t2 : Tendsto (fun x => C * yr 2 s x) (𝓝[>] 0) (𝓝 1) := by
    refine c0.congr' ?_ |>.trans (by simp)
    filter_upwards [Ioo_mem_nhdsGT one_pos] with x hx using (hC x hx).1
  exact one_ne_zero (tendsto_nhds_unique t2 t1)

end

end DSS.Proposition2
