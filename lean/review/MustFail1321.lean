import DSS

/-!
#1321: 10 mutated statements under the proof scripts of the true ones in `DSS/ZEqSumDiff.lean` (the paper's E1–E4 as the
sum and difference form of expand.py, part 1 of #1321). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1321.lean     -- exit 1, with 12 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying each true theorem and changing one thing in
its statement (a sign, a dropped term, a factor, an argument changed).
-/

set_option autoImplicit false

namespace DSS.ZEq

noncomputable section

open DSS.EEGMap

theorem wrong_pe3_iff (x n c b p px pt m : ℝ) : PE3 x n c b p px pt m ↔ P3r x n c b p pt px m = 0 := by
  unfold PE3 P3r; exact sub_eq_zero.symm

theorem wrong_pe4_iff (x n c b p m mx mt : ℝ) : PE4 x n c b p m mx mt ↔ P4r x n c b p m mt mx = 0 := by
  unfold PE4 P4r; exact sub_eq_zero.symm

theorem wrong_ar_eq (x n c b p px pt m mx mt : ℝ) :
    Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px + mx)
      = P3r x n c b p px pt m + P4r x n c b p m mx mt := by
  simp only [Ar, P3r, P4r, Gf]
  ring

theorem wrong_br_eq (x n c b p px pt m mx mt : ℝ) :
    Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt + mt)
      = P3r x n c b p px pt m - P4r x n c b p m mx mt := by
  simp only [Br, P3r, P4r, Gf]
  ring

theorem wrong_pe1_iff (x n c cx b : ℝ) : PE1 x n c cx b ↔ E1r x c cx ((n - 1) * b) = 0 := by
  unfold PE1 E1r
  constructor <;> intro h <;> linear_combination h

theorem wrong_e2r_eq (x n b bx p m : ℝ) :
    E2r x n ((n - 1) * (b - 1)) ((n - 1) * bx) (p - m) (p + m)
      = (x * bx - (b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1))) := by
  simp only [E2r]
  ring

theorem wrong_pe2_iff (x n b bx p m : ℝ) (hn : n ≠ 1) :
    PE2 x n b bx p m ↔ E2r x n ((n - 1) * (b - 1)) (n * bx) (p - m) (p + m) = 0 := by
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

theorem wrong_pe34_iff (x n c b p px pt m mx mt : ℝ) :
    PE3 x n c b p px pt m ∧ PE4 x n c b p m mx mt ↔
      Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px + mx) = 0 ∧
      Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt - mt) = 0 := by
  rw [ar_eq, br_eq, pe3_iff, pe4_iff]
  constructor
  · rintro ⟨h3, h4⟩
    rw [h3, h4]
    simp
  · rintro ⟨hA, hB⟩
    constructor <;> linarith

theorem wrong_sumdiff (x n c cx b bx p px pt m mx mt : ℝ) (hn : n ≠ 1) :
    (PE1 x n c cx b ∧ PE2 x n b bx p m ∧ PE3 x n c b p px pt m ∧ PE4 x n c b p m mx mt) ↔
      (E1r x c cx ((n - 1) * (b - 1)) = 0 ∧
        E2r x n ((n - 1) * (b - 1)) ((n - 1) * bx) (p - m) (p + m) = 0 ∧
        Ar x n c ((n - 1) * (b - 1)) (p - m) (px - mx) (pt - mt) (p + m) (px - mx) = 0 ∧
        Br x c ((n - 1) * (b - 1)) (p - m) (px - mx) (p + m) (px + mx) (pt + mt) = 0) := by
  rw [pe1_iff, pe2_iff x n b bx p m hn]
  constructor
  · rintro ⟨h1, h2, h34⟩
    exact ⟨h1, h2, (pe34_iff x n c b p px pt m mx mt).mp h34⟩
  · rintro ⟨h1, h2, h34⟩
    exact ⟨h1, h2, (pe34_iff x n c b p px pt m mx mt).mpr h34⟩

theorem wrong_sumdiff_ysu (x n c cx u ux y yx yt σ σx σt : ℝ) (hn : n ≠ 1) :
    (PE1 x n c cx (1 + u / (n - 1)) ∧ PE2 x n (1 + u / (n - 1)) (ux / (n - 1)) ((σ + y) / 2) ((σ - y) / 2) ∧
      PE3 x n c (1 + u / (n - 1)) ((σ + y) / 2) ((σx + yx) / 2) ((σt + yt) / 2) ((σ - y) / 2) ∧
      PE4 x n c (1 + u / (n - 1)) ((σ + y) / 2) ((σ - y) / 2) ((σx - yx) / 2) ((σt - yt) / 2)) ↔
      (E1r x c cx u = 0 ∧ E2r x n u ux y σ = 0 ∧ Ar x n c u y yx yt σ σt = 0 ∧ Br x c u y yx σ σx σt = 0) := by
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

end

end DSS.ZEq
