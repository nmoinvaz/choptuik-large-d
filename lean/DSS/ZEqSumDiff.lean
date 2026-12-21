import DSS.EEGMap

/-!
# The paper's E1–E4 and the sum and difference form of `expand.py` (notes/SUPERCRITICAL.md §1; proof/FORMAL.md row 26(a); #1321, part 1)

The paper's equations (paper/math/main.tex, eq:E12, eq:E3, eq:E4), with G = (n − 1) c (b − 1) and ∂_τ in place of
ω ∂_θ (a field's `pt` is ω p_θ), are `PE1`, `PE2`, `PE3`, `PE4` for jets (x, n, c, c_x, b, b_x, p, p_x, p_τ, m, m_x, m_τ).
With y = p − m, σ = p + m, u = (n − 1)(b − 1), their derivatives y_x = p_x − m_x, ..., u_x = (n − 1) b_x, and the forms of
`expand.py`'s docstring (`DSS.EEGMap.E1r`, `E2r`, `Ar`, `Br`, each equal to 0):

* `pe1_iff`: x c_x = (n − 1) c (b − 1) is E1, x c_x = c u. No condition.
* `pe2_iff`: the b equation is E2, x u_x = (n − 1 + u)(P − u) with P = (y² + σ²)/2, for n ≠ 1 (E2 is (n − 1) times it).
* `pe34_iff`: E3 and E4 are (A) and (B), with (A) = E3 − E4 and (B) = E3 + E4 as residuals (`ar_eq`, `br_eq`).
* `sumdiff`: the four paper equations hold exactly when the four equations of `expand.py` hold, for n ≠ 1;
  `sumdiff_ysu` writes it in the fields y, σ, u, c with p = (σ + y)/2, m = (σ − y)/2, b = 1 + u/(n − 1).

No division by x or c is needed in this form: x > 0 and c ≠ 0 are not hypotheses. (The note divides by them only for EEG's
(3b), which is `DSS/EEGMap.lean`'s `map_3b`.) Each statement has a control proved false at a rational point.
-/

namespace DSS.ZEq

noncomputable section

open DSS.EEGMap

/-- G = (n − 1) c (b − 1). -/
def Gf (n c b : ℝ) : ℝ := (n - 1) * c * (b - 1)

/-- eq:E12, first: x c_x = (n − 1) c (b − 1). -/
def PE1 (x n c cx b : ℝ) : Prop := x * cx = (n - 1) * c * (b - 1)

/-- eq:E12, second: x b_x = b (p² + m²) − (n − 1) b (b − 1). -/
def PE2 (x n b bx p m : ℝ) : Prop := x * bx = b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1)

/-- eq:E3 with ω p_θ = p_τ: x (x − c) p_x = −x p_τ + G p − c p + (n/2) c (p + m). -/
def PE3 (x n c b p px pt m : ℝ) : Prop :=
  x * (x - c) * px = -(x * pt) + Gf n c b * p - c * p + n / 2 * c * (p + m)

/-- eq:E4 with ω m_θ = m_τ: x (x + c) m_x = −x m_τ − G m + c m − (n/2) c (p + m). -/
def PE4 (x n c b p m mx mt : ℝ) : Prop :=
  x * (x + c) * mx = -(x * mt) - Gf n c b * m + c * m - n / 2 * c * (p + m)

/-- E3's residual, left side minus right side. -/
def P3r (x n c b p px pt m : ℝ) : ℝ :=
  x * (x - c) * px - (-(x * pt) + Gf n c b * p - c * p + n / 2 * c * (p + m))

/-- E4's residual, left side minus right side. -/
def P4r (x n c b p m mx mt : ℝ) : ℝ :=
  x * (x + c) * mx - (-(x * mt) - Gf n c b * m + c * m - n / 2 * c * (p + m))

theorem pe3_iff (x n c b p px pt m : ℝ) : PE3 x n c b p px pt m ↔ P3r x n c b p px pt m = 0 := by
  unfold PE3 P3r; exact sub_eq_zero.symm

theorem pe4_iff (x n c b p m mx mt : ℝ) : PE4 x n c b p m mx mt ↔ P4r x n c b p m mx mt = 0 := by
  unfold PE4 P4r; exact sub_eq_zero.symm

/-- (A) is E3 − E4 under y = p − m, σ = p + m, u = (n − 1)(b − 1). -/
theorem ar_eq (x n c b p px pt m mx mt : ℝ) :
    Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px + mx)
      = P3r x n c b p px pt m - P4r x n c b p m mx mt := by
  simp only [Ar, P3r, P4r, Gf]
  ring

/-- (B) is E3 + E4 under the same substitution. -/
theorem br_eq (x n c b p px pt m mx mt : ℝ) :
    Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt + mt)
      = P3r x n c b p px pt m + P4r x n c b p m mx mt := by
  simp only [Br, P3r, P4r, Gf]
  ring

theorem pe1_iff (x n c cx b : ℝ) : PE1 x n c cx b ↔ E1r x c cx ((n - 1) * (b - 1)) = 0 := by
  unfold PE1 E1r
  constructor <;> intro h <;> linear_combination h

/-- E2 is (n − 1) times the b equation. -/
theorem e2r_eq (x n b bx p m : ℝ) :
    E2r x n ((n - 1) * (b - 1)) ((n - 1) * bx) (p - m) (p + m)
      = (n - 1) * (x * bx - (b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1))) := by
  simp only [E2r]
  ring

theorem pe2_iff (x n b bx p m : ℝ) (hn : n ≠ 1) :
    PE2 x n b bx p m ↔ E2r x n ((n - 1) * (b - 1)) ((n - 1) * bx) (p - m) (p + m) = 0 := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  rw [e2r_eq]
  unfold PE2
  constructor
  · intro e
    rw [e, sub_self, mul_zero]
  · intro e
    rcases mul_eq_zero.mp e with h0 | h0
    · exact absurd h0 h
    · exact sub_eq_zero.mp h0

theorem pe34_iff (x n c b p px pt m mx mt : ℝ) :
    PE3 x n c b p px pt m ∧ PE4 x n c b p m mx mt ↔
      Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px + mx) = 0 ∧
      Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt + mt) = 0 := by
  rw [ar_eq, br_eq, pe3_iff, pe4_iff]
  constructor
  · rintro ⟨h3, h4⟩
    rw [h3, h4]
    simp
  · rintro ⟨hA, hB⟩
    constructor <;> linarith

/-- The paper's four equations are the four equations of `expand.py`'s docstring, in the fields y = p − m, σ = p + m,
u = (n − 1)(b − 1), c. -/
theorem sumdiff (x n c cx b bx p px pt m mx mt : ℝ) (hn : n ≠ 1) :
    (PE1 x n c cx b ∧ PE2 x n b bx p m ∧ PE3 x n c b p px pt m ∧ PE4 x n c b p m mx mt) ↔
      (E1r x c cx ((n - 1) * (b - 1)) = 0 ∧
        E2r x n ((n - 1) * (b - 1)) ((n - 1) * bx) (p - m) (p + m) = 0 ∧
        Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px + mx) = 0 ∧
        Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt + mt) = 0) := by
  rw [pe1_iff, pe2_iff x n b bx p m hn]
  constructor
  · rintro ⟨h1, h2, h34⟩
    exact ⟨h1, h2, (pe34_iff x n c b p px pt m mx mt).mp h34⟩
  · rintro ⟨h1, h2, h34⟩
    exact ⟨h1, h2, (pe34_iff x n c b p px pt m mx mt).mpr h34⟩

/-- The same in the fields y, σ, u, c of `expand.py`: for p = (σ + y)/2, m = (σ − y)/2, b = 1 + u/(n − 1) and their
derivatives, the paper's four equations are E1, E2, (A), (B) for y, σ, u, c (n ≠ 1). -/
theorem sumdiff_ysu (x n c cx u ux y yx yt σ σx σt : ℝ) (hn : n ≠ 1) :
    (PE1 x n c cx (1 + u / (n - 1)) ∧ PE2 x n (1 + u / (n - 1)) (ux / (n - 1)) ((σ + y) / 2) ((σ - y) / 2) ∧
      PE3 x n c (1 + u / (n - 1)) ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) ∧
      PE4 x n c (1 + u / (n - 1)) ((σ + y) / 2) ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2)) ↔
      (E1r x c cx u = 0 ∧ E2r x n u ux y σ = 0 ∧ Ar x n c u y yx yt σ σx = 0 ∧ Br x c u y yx σ σx σt = 0) := by
  have h : n - 1 ≠ 0 := sub_ne_zero.mpr hn
  rw [sumdiff x n c cx (1 + u / (n - 1)) (ux / (n - 1)) ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2)
    ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2) hn]
  have e1 : (n - 1) * (1 + u / (n - 1) - 1) = u := by field_simp; ring
  have e2 : (n - 1) * (ux / (n - 1)) = ux := by field_simp
  have e3 : (σ + y) / 2 - (σ - y) / 2 = y := by ring
  have e4 : (σx + yx) / 2 - (σx - yx) / 2 = yx := by ring
  have e5 : (σt + yt) / 2 - (σt - yt) / 2 = yt := by ring
  have e6 : (σ + y) / 2 + (σ - y) / 2 = σ := by ring
  have e7 : (σx + yx) / 2 + (σx - yx) / 2 = σx := by ring
  have e8 : (σt + yt) / 2 + (σt - yt) / 2 = σt := by ring
  rw [e1, e2, e3, e4, e5, e6, e7, e8]

/-! ## Controls -/

/-- Control of `pe2_iff`: n ≠ 1 cannot be dropped (n = 1, x = b_x = 1, b = 1, p = m = 0: E2 holds, the b equation does
not). -/
theorem control_n1 :
    ¬ ∀ x n b bx p m : ℝ,
      PE2 x n b bx p m ↔ E2r x n ((n - 1) * (b - 1)) ((n - 1) * bx) (p - m) (p + m) = 0 := by
  intro h
  have := (h 1 1 1 1 0 0).mpr (by norm_num [E2r])
  norm_num [PE2] at this

/-- Control of `ar_eq`: with E3 + E4 for E3 − E4, at x = 1, n = 2, c = 1, b = 1, p_x = 1, the rest 0. -/
theorem control_ar :
    ¬ ∀ x n c b p px pt m mx mt : ℝ,
      Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px + mx)
        = P3r x n c b p px pt m + P4r x n c b p m mx mt := by
  intro h
  have := h 1 2 1 1 0 1 0 0 1 0
  norm_num [Ar, P3r, P4r, Gf] at this

/-- Control of `br_eq`: with E3 − E4 for E3 + E4, at the same point. -/
theorem control_br :
    ¬ ∀ x n c b p px pt m mx mt : ℝ,
      Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt + mt)
        = P3r x n c b p px pt m - P4r x n c b p m mx mt := by
  intro h
  have := h 1 2 1 1 0 1 0 0 1 0
  norm_num [Br, P3r, P4r, Gf] at this

/-- Control of `pe1_iff`: with G = (n − 1) c b for (n − 1) c (b − 1) the equations differ, at x = 1, n = 2, c = 1, b = 1,
c_x = 0 (the paper's holds, the mutated one does not). -/
theorem control_E1 :
    ¬ ∀ x n c cx b : ℝ, x * cx = (n - 1) * c * b ↔ E1r x c cx ((n - 1) * (b - 1)) = 0 := by
  intro h
  have := (h 1 2 1 0 1).mpr (by norm_num [E1r])
  norm_num at this

/-- Control of `pe34_iff`: E4 with the sign of G wrong. At x = 1, n = 2, c = 1, b = 2, p = 0, p_x = 0, p_τ = 1, m = 1,
m_x = 0, m_τ = −1, (A) and (B) hold and the paper's E3 holds, and the mutated E4 does not. -/
theorem control_E4 :
    ¬ ∀ x n c b p px pt m mx mt : ℝ,
      (PE3 x n c b p px pt m ∧ x * (x + c) * mx = -(x * mt) + Gf n c b * m + c * m - n / 2 * c * (p + m)) ↔
        Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px + mx) = 0 ∧
        Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt + mt) = 0 := by
  intro h
  have h2 := (h 1 2 1 2 0 0 1 1 0 (-1)).mpr ⟨by norm_num [Ar], by norm_num [Br]⟩
  norm_num [PE3, Gf] at h2

end

end DSS.ZEq
