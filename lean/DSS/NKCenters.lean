import DSS.NKCenterData
import DSS.NKReal
import Mathlib.Topology.Algebra.Polynomial
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Chebyshev.RootsExtrema

/-!
# The centers and inverses are polynomials in `e` (proof/A_all.md §7; proof/FORMAL.md row 66; #1329)

`chebPoly K c a b` is `e ↦ Σ_{k<K} c_k T_k(s)` with `s = (e − (a+b)/2)/((b−a)/2)` (§7, "The center and the inverse are
polynomials"). It is continuous (`continuous_chebPoly`), so the hypotheses `ContinuousOn x₀`, `ContinuousOn X` of
`certificate_final` need not be assumed once the center and the inverse are given by coefficients; at the ends `s = ±1`
its value is `Σ c_k` and `Σ (−1)^k c_k` (`chebPoly_right`, `chebPoly_left`).

`certificate_poly` is `NKReal.certificate_real` for polynomial centers and inverses. What it takes instead of the
continuity and the three center distances:

* the ω part of each center polynomial is the stored list `omegaI` of `NKCenterData` (`solver/inner_conv/data/nk_boxI.json`,
  field `w`): then `|Re ω̄(e)| ≥ 1 > r` on the whole box (`floorI`, by `|T_k| ≤ 1`), which discharges the gap hypothesis of
  `certificate_real`, and the ω part of the distance of two centers at a shared end is at most `gapIJ` (`omega_gapIJ`,
  decided by the kernel);
* **the Y part of the distance is not stored**: `yGap12/23/34` below are hypotheses that the Y parts of the center
  polynomials (the field `Y` of the `poly.json` of each run, not in the repository) differ at the shared end by at most
  `yBudgetIJ = deltaIJ − gapIJ` in the norm `Σ |Y_{jμ}| ρ^j`; the coefficients of the center and of the inverse are
  hypotheses too (`BoxHyp` for the polynomials);
* the coefficients are fixed by the reflection (real centers).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKCenters

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate Polynomial.Chebyshev

section Poly

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- `s = (e − (a+b)/2)/((b−a)/2)`: the box `[a, b]` onto `[−1, 1]`. -/
noncomputable def sOf (a b e : ℝ) : ℝ := (e - (a + b) / 2) / ((b - a) / 2)

/-- `Σ_{k<K} c_k T_k(s(e))`. -/
noncomputable def chebPoly (K : ℕ) (c : ℕ → V) (a b e : ℝ) : V :=
  ∑ k ∈ Finset.range K, ((T ℝ (k : ℤ)).eval (sOf a b e)) • c k

theorem sOf_right {a b : ℝ} (hab : a < b) : sOf a b b = 1 := by
  unfold sOf
  rw [div_eq_one_iff_eq (by linarith)]; ring

theorem sOf_left {a b : ℝ} (hab : a < b) : sOf a b a = -1 := by
  unfold sOf
  rw [div_eq_iff (by linarith)]; ring

theorem continuous_chebPoly (K : ℕ) (c : ℕ → V) (a b : ℝ) : Continuous (chebPoly K c a b) := by
  unfold chebPoly
  refine continuous_finsetSum _ fun k _ => Continuous.smul ?_ continuous_const
  exact (Polynomial.continuous (T ℝ (k : ℤ))).comp (by unfold sOf; fun_prop)

theorem chebPoly_right (K : ℕ) (c : ℕ → V) {a b : ℝ} (hab : a < b) :
    chebPoly K c a b b = ∑ k ∈ Finset.range K, c k := by
  unfold chebPoly
  simp [sOf_right hab, T_eval_one]

theorem chebPoly_left (K : ℕ) (c : ℕ → V) {a b : ℝ} (hab : a < b) :
    chebPoly K c a b a = ∑ k ∈ Finset.range K, ((-1 : ℝ) ^ k) • c k := by
  unfold chebPoly
  simp [sOf_left hab]

end Poly

section Parts

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The `ω` coordinate of a point of `𝒜₁ × ℂ`, as a real-linear map. -/
noncomputable def omegaR : EOdd ρ →ₗ[ℝ] ℂ :=
  (((LinearMap.snd ℂ (S ρ) ℂ).comp ((thetaX ρ).toLinearEquiv.toLinearMap.comp (Xodd ρ).subtype)).restrictScalars ℝ)

theorem omegaR_apply (x : EOdd ρ) : omegaR x = (thetaX ρ (x : XP ρ)).2 := rfl

theorem omegaR_chebPoly (K : ℕ) (c : ℕ → EOdd ρ) (a b e : ℝ) :
    omegaR (chebPoly K c a b e) = ∑ k ∈ Finset.range K, ((T ℝ (k : ℤ)).eval (sOf a b e) : ℝ) • omegaR (c k) := by
  unfold chebPoly
  rw [map_sum]
  simp only [map_smul]

/-- The distance of two points is the sum of the distances of the `Y` and `ω` coordinates (the norm of §2). -/
theorem dist_eq_parts (x y : EOdd ρ) :
    dist x y = ‖(thetaX ρ (x : XP ρ)).1 - (thetaX ρ (y : XP ρ)).1‖ + ‖omegaR x - omegaR y‖ := by
  rw [dist_eq_norm]
  have h3 := norm_XP ρ ((x - y : EOdd ρ) : XP ρ)
  have h4 : thetaX ρ ((x - y : EOdd ρ) : XP ρ) = thetaX ρ (x : XP ρ) - thetaX ρ (y : XP ρ) := by
    rw [Submodule.coe_sub, map_sub]
  rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
  have : ‖(x - y : EOdd ρ)‖ = ‖((x - y : EOdd ρ) : XP ρ)‖ := rfl
  rw [this, h3]
  rfl

theorem omegaR_right (l : List ℚ) (c : ℕ → EOdd ρ) (hω : ∀ k < l.length, omegaR (c k) = ((l.getD k 0 : ℚ) : ℂ))
    {a b : ℝ} (hab : a < b) : omegaR (chebPoly l.length c a b b) = ((atRight l : ℚ) : ℂ) := by
  rw [omegaR_chebPoly, sOf_right hab]
  unfold atRight
  push_cast
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [hω k (Finset.mem_range.1 hk), T_eval_one]
  simp

theorem omegaR_left (l : List ℚ) (c : ℕ → EOdd ρ) (hω : ∀ k < l.length, omegaR (c k) = ((l.getD k 0 : ℚ) : ℂ))
    {a b : ℝ} (hab : a < b) : omegaR (chebPoly l.length c a b a) = ((atLeft l : ℚ) : ℂ) := by
  rw [omegaR_chebPoly, sOf_left hab]
  unfold atLeft
  push_cast
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [hω k (Finset.mem_range.1 hk), T_eval_neg_one]
  simp [Complex.real_smul]

/-- **The ω part of the join distance**: for two stored ω lists, the `ω` coordinates of the centers at the shared end differ by
`atRight l₁ − atLeft l₂`. -/
theorem omega_join (l₁ l₂ : List ℚ) (c₁ c₂ : ℕ → EOdd ρ) (h₁ : ∀ k < l₁.length, omegaR (c₁ k) = ((l₁.getD k 0 : ℚ) : ℂ))
    (h₂ : ∀ k < l₂.length, omegaR (c₂ k) = ((l₂.getD k 0 : ℚ) : ℂ)) {a₁ b₁ a₂ b₂ : ℝ} (h₁' : a₁ < b₁) (h₂' : a₂ < b₂)
    {g : ℚ} (hg : -g ≤ atRight l₁ - atLeft l₂ ∧ atRight l₁ - atLeft l₂ ≤ g) :
    ‖omegaR (chebPoly l₁.length c₁ a₁ b₁ b₁) - omegaR (chebPoly l₂.length c₂ a₂ b₂ a₂)‖ ≤ g := by
  rw [omegaR_right l₁ c₁ h₁ h₁', omegaR_left l₂ c₂ h₂ h₂', ← Complex.ofReal_ratCast, ← Complex.ofReal_ratCast,
    ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs, ← Rat.cast_sub, abs_le]
  exact ⟨by exact_mod_cast hg.1, by exact_mod_cast hg.2⟩

/-- **The floor of ω on a whole box**: with the stored list, `|Re ω(e)| ≥ floor l` for `e ∈ [a, b]`, since `|T_k| ≤ 1`. -/
theorem floor_le (l : List ℚ) (c : ℕ → EOdd ρ) (hω : ∀ k < l.length, omegaR (c k) = ((l.getD k 0 : ℚ) : ℂ))
    {a b e : ℝ} (hab : a < b) (he : e ∈ Icc a b) :
    ((floor l : ℚ) : ℝ) ≤ |(omegaR (chebPoly l.length c a b e)).re| := by
  have hs : |sOf a b e| ≤ 1 := by
    unfold sOf
    rw [abs_div, abs_of_pos (show 0 < (b - a) / 2 by linarith), div_le_one (by linarith)]
    rw [abs_le]; constructor <;> linarith [he.1, he.2]
  have hT : ∀ k : ℕ, |(T ℝ (k : ℤ)).eval (sOf a b e)| ≤ 1 := fun k => abs_eval_T_real_le_one _ hs
  rw [omegaR_chebPoly]
  have hval : (∑ k ∈ Finset.range l.length, ((T ℝ (k : ℤ)).eval (sOf a b e) : ℝ) • omegaR (c k)).re =
      ∑ k ∈ Finset.range l.length, (T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ) := by
    rw [Complex.re_sum]
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [hω k (Finset.mem_range.1 hk), ← Complex.ofReal_ratCast, Complex.smul_re, Complex.ofReal_re, smul_eq_mul]
  rw [hval]
  rcases Nat.eq_zero_or_pos l.length with h0 | hpos
  · simp [floor, h0]
  · have hsplit : ∑ k ∈ Finset.range l.length, (T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ) =
        ((l.getD 0 0 : ℚ) : ℝ) + ∑ k ∈ Finset.Ico 1 l.length, (T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ) := by
      rw [Finset.range_eq_Ico, Finset.sum_eq_sum_Ico_succ_bot hpos]
      simp
    rw [hsplit]
    have hrest : |∑ k ∈ Finset.Ico 1 l.length, (T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ)| ≤
        ∑ k ∈ Finset.Ico 1 l.length, |((l.getD k 0 : ℚ) : ℝ)| := by
      refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k _ => ?_)
      rw [abs_mul]
      calc _ ≤ 1 * |((l.getD k 0 : ℚ) : ℝ)| := mul_le_mul_of_nonneg_right (hT k) (abs_nonneg _)
        _ = _ := one_mul _
    unfold floor
    push_cast
    have h1 := abs_sub_abs_le_abs_sub (((l.getD 0 0 : ℚ) : ℝ)) (-(∑ k ∈ Finset.Ico 1 l.length, (T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ)))
    simp only [abs_neg, sub_neg_eq_add] at h1
    have h2 : ((l.getD 0 0 : ℚ) : ℝ) ≤ |((l.getD 0 0 : ℚ) : ℝ)| := le_abs_self _
    have h3 : |((l.getD 0 0 : ℚ) : ℝ)| - |∑ k ∈ Finset.Ico 1 l.length, (T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ)| ≤
        |((l.getD 0 0 : ℚ) : ℝ) + ∑ k ∈ Finset.Ico 1 l.length, (T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ)| := h1
    have h4 : ∑ k ∈ Finset.Ico 1 l.length, |((l.getD k 0 : ℚ) : ℝ)| = ∑ k ∈ Finset.Ico 1 l.length, ((|l.getD k 0| : ℚ) : ℝ) := by
      push_cast; rfl
    linarith

end Parts

end DSS.NKCenters

namespace DSS.NKCenters

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal Polynomial.Chebyshev

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem reflOdd_real_smul (r : ℝ) (x : EOdd ρ) : reflOdd (r • x) = r • reflOdd x := by
  rw [RCLike.real_smul_eq_coe_smul (K := ℂ), RCLike.real_smul_eq_coe_smul (K := ℂ), map_smulₛₗ]
  simp

theorem reflOdd_chebPoly (K : ℕ) (c : ℕ → EOdd ρ) (hc : ∀ k, reflOdd (c k) = c k) (a b e : ℝ) :
    reflOdd (chebPoly K c a b e) = chebPoly K c a b e := by
  unfold chebPoly
  rw [map_sum]
  exact Finset.sum_congr rfl fun k _ => by rw [reflOdd_real_smul, hc]

theorem join_le (x y : EOdd ρ) {yb g : ℝ} (hY : ‖(thetaX ρ (x : XP ρ)).1 - (thetaX ρ (y : XP ρ)).1‖ ≤ yb)
    (hω : ‖omegaR x - omegaR y‖ ≤ g) : dist x y ≤ yb + g := by
  rw [dist_eq_parts]; exact add_le_add hY hω

/-- **A zero of the D = ∞ record is the branch's zero at `e = 0`**: if the record's center is within `box1.r − inf.r` of the
box's center at `e = 0` (the number that is not stored: it needs the `Y` part of both centers), the record's unique zero is
the zero of box 1. -/
theorem inf_zero_eq_branch {E : Type*} [NormedAddCommGroup E] {F : E → E} {xi x₁ z zi : E}
    (hz : UniqueZero F x₁ (box1.r : ℝ) z) (hzi : UniqueZero F xi (inf.r : ℝ) zi)
    (hd : dist xi x₁ ≤ (box1.r : ℝ) - inf.r) : zi = z := by
  refine (hz.2.2 zi ?_ hzi.2.1)
  rw [mem_closedBall]
  calc dist zi x₁ ≤ dist zi xi + dist xi x₁ := dist_triangle _ _ _
    _ ≤ inf.r + ((box1.r : ℝ) - inf.r) := add_le_add (mem_closedBall.1 hzi.1) hd
    _ = box1.r := by ring

end DSS.NKCenters

namespace DSS.NKCenters

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKStored DSS.NKCenterData DSS.NKNumbers
  DSS.NKCertificate DSS.NKReal Polynomial.Chebyshev

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem box_r_lt_one : box1.r < 1 ∧ box2.r < 1 ∧ box3.r < 1 ∧ box4.r < 1 := by decide +kernel

/-- `|Re ω(e)| > r` on the whole box, from the stored list alone. -/
theorem gap_of_floor (l : List ℚ) (c : ℕ → EOdd ρ) (hω : ∀ k < l.length, omegaR (c k) = ((l.getD k 0 : ℚ) : ℂ))
    {a b : ℝ} (hab : a < b) {r : ℚ} (hr : r < 1) (hf : 1 ≤ floor l) :
    ∀ e ∈ Icc a b, (r : ℝ) < |(thetaX ρ ((chebPoly l.length c a b e : EOdd ρ) : XP ρ)).2.re| := fun e he => by
  have h1 := floor_le l c hω hab he
  have h2 : (1 : ℝ) ≤ ((floor l : ℚ) : ℝ) := by exact_mod_cast hf
  have h3 : (r : ℝ) < 1 := by exact_mod_cast hr
  exact lt_of_lt_of_le h3 (h2.trans h1)

/-- **The certificate for every real `D ≥ 200` and `D = ∞` with polynomial centers and inverses and real zeros.** The centers
`Σ_k cx_k T_k(s)` have the stored ω lists (`omega1..4`), real coefficients (`reflOdd (cx k) = cx k`); the inverses are
polynomials with any coefficients; `BoxHyp` is the hypothesis of the note for these polynomials, and the three `Y` parts of the
center distances are the hypotheses `yGap12/23/34` (not stored). The continuity of the centers and inverses, the gap
`r < |Re ω̄|` and the ω part of the distances are proved. -/
theorem certificate_poly
    (cx₁ cx₂ cx₃ cx₄ : ℕ → EOdd ρ) (K₁ K₂ K₃ K₄ : ℕ) (cX₁ cX₂ cX₃ cX₄ : ℕ → EOdd ρ →L[ℂ] EOdd ρ)
    (hω₁ : ∀ k < omega1.length, omegaR (cx₁ k) = ((omega1.getD k 0 : ℚ) : ℂ))
    (hω₂ : ∀ k < omega2.length, omegaR (cx₂ k) = ((omega2.getD k 0 : ℚ) : ℂ))
    (hω₃ : ∀ k < omega3.length, omegaR (cx₃ k) = ((omega3.getD k 0 : ℚ) : ℂ))
    (hω₄ : ∀ k < omega4.length, omegaR (cx₄ k) = ((omega4.getD k 0 : ℚ) : ℂ))
    (hr₁ : ∀ k, reflOdd (cx₁ k) = cx₁ k) (hr₂ : ∀ k, reflOdd (cx₂ k) = cx₂ k)
    (hr₃ : ∀ k, reflOdd (cx₃ k) = cx₃ k) (hr₄ : ∀ k, reflOdd (cx₄ k) = cx₄ k)
    (h₁ : BoxHyp (fun e => parityPres e) (Icc 0 (1 / 2000)) (chebPoly omega1.length cx₁ 0 (1 / 2000))
      (chebPoly K₁ cX₁ 0 (1 / 2000)) (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp (fun e => parityPres e) (Icc (1 / 2000) (13 / 10000)) (chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000))
      (chebPoly K₂ cX₂ (1 / 2000) (13 / 10000)) (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp (fun e => parityPres e) (Icc (13 / 10000) (21 / 6250)) (chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250))
      (chebPoly K₃ cX₃ (13 / 10000) (21 / 6250)) (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp (fun e => parityPres e) (Icc (21 / 6250) (1 / 198)) (chebPoly omega4.length cx₄ (21 / 6250) (1 / 198))
      (chebPoly K₄ cX₄ (21 / 6250) (1 / 198)) (box4.R : ℝ) box4.Z box4.C box4.r)
    (yGap12 : ‖(thetaX ρ ((chebPoly omega1.length cx₁ 0 (1 / 2000) (1 / 2000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (1 / 2000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget12)
    (yGap23 : ‖(thetaX ρ ((chebPoly omega2.length cx₂ (1 / 2000) (13 / 10000) (13 / 10000) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (13 / 10000) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget23)
    (yGap34 : ‖(thetaX ρ ((chebPoly omega3.length cx₃ (13 / 10000) (21 / 6250) (21 / 6250) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly omega4.length cx₄ (21 / 6250) (1 / 198) (21 / 6250) : EOdd ρ) : XP ρ)).1‖ ≤ yBudget34) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (chebPoly omega1.length cx₁ 0 (1 / 2000) 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) := by
  obtain ⟨hb1, hb2, hb3, hb4⟩ := box_r_lt_one
  refine certificate_real _ _ _ _ _ _ _ _ h₁ h₂ h₃ h₄
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ⟨(continuous_chebPoly _ _ _ _).continuousOn, (continuous_chebPoly _ _ _ _).continuousOn⟩
    ?_ ?_ ?_ (fun e _ => reflOdd_chebPoly _ _ hr₁ _ _ _) (fun e _ => reflOdd_chebPoly _ _ hr₂ _ _ _)
    (fun e _ => reflOdd_chebPoly _ _ hr₃ _ _ _) (fun e _ => reflOdd_chebPoly _ _ hr₄ _ _ _)
    (gap_of_floor omega1 cx₁ hω₁ (by norm_num) hb1 floor1) (gap_of_floor omega2 cx₂ hω₂ (by norm_num) hb2 floor2)
    (gap_of_floor omega3 cx₃ hω₃ (by norm_num) hb3 floor3) (gap_of_floor omega4 cx₄ hω₄ (by norm_num) hb4 floor4)
  · have := join_le _ _ yGap12 (omega_join omega1 omega2 cx₁ cx₂ hω₁ hω₂ (by norm_num : (0 : ℝ) < 1 / 2000)
      (by norm_num : (1 / 2000 : ℝ) < 13 / 10000) (omega_gap12))
    simpa [yBudget12] using this
  · have := join_le _ _ yGap23 (omega_join omega2 omega3 cx₂ cx₃ hω₂ hω₃ (by norm_num : (1 / 2000 : ℝ) < 13 / 10000)
      (by norm_num : (13 / 10000 : ℝ) < 21 / 6250) (omega_gap23))
    simpa [yBudget23] using this
  · have := join_le _ _ yGap34 (omega_join omega3 omega4 cx₃ cx₄ hω₃ hω₄ (by norm_num : (13 / 10000 : ℝ) < 21 / 6250)
      (by norm_num : (21 / 6250 : ℝ) < 1 / 198) (omega_gap34))
    simpa [yBudget34] using this

end DSS.NKCenters
