import DSS.NKBox
import DSS.NKStored

/-!
# The certificate for every real D ≥ 200 and for D = ∞ (proof/A_all.md §7; proof/FORMAL.md row 54; #1329)

With `n = D − 2` and `e = 1/n`, the real D ≥ 200 are `e ∈ (0, 1/198]` and D = ∞ is `e = 0`. The note covers
`[0, 1/198]` by four boxes (`nk_box1.json` to `nk_box4.json`), each with one set of numbers `R, Z, C, r` for all its
`e`: `[0, 1/2000]`, `[1/2000, 13/10000]`, `[13/10000, 21/6250]` and `[21/6250, 1/198]`. `NKStored.lean` has the numbers
(rounded outward by `lean/tools/gen_nk_numbers.py`), and the kernel decides the two inequalities of Lemma 2 for each.

**`certificate`.** Given the enclosure of each box (`BoxData.Encl`, a hypothesis) and the stored distance of the centers
of neighboring boxes at their shared end (`dist (x₀ᵢ e*) (x₀ᵢ₊₁ e*) ≤ δ`, a hypothesis), there is one function `z` on
`[0, 1/198]`, continuous, with `F e (z e) = 0`, whose image is connected, and which is the unique zero of `F e` in the
ball of radius `rᵢ` about `x₀ᵢ e` for every `e` of box `i`. So every real D ≥ 200 and the limit D = ∞ have a zero. The
join `δ + r_small ≤ r_big` is decided by the kernel for the three shared ends (`delta12_joined`, `delta23_joined`,
`delta34_joined`).

**`certificate_inf`.** The D = ∞ certificate of `nk_cert.py` alone (its own center and inverse, `inf`): exactly one zero of
`F 0` within `inf.r` of its center.

What stands for work outside Lean, as hypotheses with these names:
* `BoxData.Encl`: the bounds of `nk_box.py` (`‖X F‖ ≤ R`, `‖1 − X F′‖ ≤ Z`, `‖X (F′(x) − F′(x₀))‖ ≤ C‖x − x₀‖` and
  `X = 1 + finite rank`, for every `e` of the box and the ball). That the bounds hold, that `F` is the map of §2 and 3,
  and the Chebyshev interpolation estimates that carry the nodes to the whole box are not in Lean.
* `BoxData.Cont`: the center and the inverse are polynomials in `e` (continuous), `F e x` is continuous in `e`.
* The three distances: `nk_box_join.py` (boxes 1, 2 at D = 2002, and 2, 3 at D = 771.2) and `review_box4.py join34`
  (boxes 3, 4 at D = 299.6), as the notes print them (A_all.md §7, A_all_box4_review.md). Their further claim of no
  other zero within `(1 − Z)/C` is not used: `C` is certified on the ball of radius `r` only (`Point.curvature(r, …)`),
  and the gluing needs only that the smaller ball lies in the larger. The D = ∞ record (`inf`) is not joined to box 1:
  no stored distance of their centers at e = 0 exists.
-/

namespace DSS.NKCertificate

open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]

/-- The center `x₀ e`, the inverse `X e` and the derivative `F' e` of a box, as functions of `e`. -/
structure BoxData (𝕜 : Type*) [RCLike 𝕜] (E : Type*) [NormedAddCommGroup E] [NormedSpace 𝕜 E] where
  x₀ : ℝ → E
  X : ℝ → E →L[𝕜] E
  F' : ℝ → E → E →L[𝕜] E

/-- **The enclosure of a stored box** (hypothesis): Lemma 2's enclosures for every `e` of `P`, with the numbers `n`. -/
def BoxData.Encl (d : BoxData 𝕜 E) (F : ℝ → E → E) (P : Set ℝ) (n : Nums) : Prop :=
  BoxEncl F P d.x₀ d.X d.F' (n.R : ℝ) n.Z n.C n.r

/-- The center and the inverse are continuous in `e` (hypothesis; they are Chebyshev polynomials in the note). -/
def BoxData.Cont (d : BoxData 𝕜 E) (P : Set ℝ) : Prop :=
  ContinuousOn d.x₀ P ∧ ContinuousOn d.X P

omit [CompleteSpace E] in
theorem joined_nested {x₁ x₂ : E} {r₁ r₂ δ : ℚ} (h : Joined r₁ r₂ δ) (hd : dist x₁ x₂ ≤ δ) :
    closedBall x₁ r₁ ⊆ closedBall x₂ r₂ ∨ closedBall x₂ r₂ ⊆ closedBall x₁ r₁ := by
  rcases h.2 with h | h
  · left
    refine subset_of_dist ?_
    have : ((δ + r₁ : ℚ) : ℝ) ≤ r₂ := by exact_mod_cast h
    push_cast at this
    linarith
  · right
    refine subset_of_dist ?_
    have : ((δ + r₂ : ℚ) : ℝ) ≤ r₁ := by exact_mod_cast h
    push_cast at this
    rw [dist_comm] at hd
    linarith

/-- **The certificate for every D ≥ 200 and D = ∞.** -/
theorem certificate (F : ℝ → E → E) (d₁ d₂ d₃ d₄ : BoxData 𝕜 E)
    (h₁ : d₁.Encl F (Icc 0 (1 / 2000)) box1) (h₂ : d₂.Encl F (Icc (1 / 2000) (13 / 10000)) box2)
    (h₃ : d₃.Encl F (Icc (13 / 10000) (21 / 6250)) box3) (h₄ : d₄.Encl F (Icc (21 / 6250) (1 / 198)) box4)
    (c₁ : d₁.Cont (Icc 0 (1 / 2000))) (c₂ : d₂.Cont (Icc (1 / 2000) (13 / 10000)))
    (c₃ : d₃.Cont (Icc (13 / 10000) (21 / 6250))) (c₄ : d₄.Cont (Icc (21 / 6250) (1 / 198)))
    (hF : ∀ x, ContinuousOn (fun e => F e x) (Icc 0 (1 / 198)))
    (j₁₂ : dist (d₁.x₀ (1 / 2000)) (d₂.x₀ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (d₂.x₀ (13 / 10000)) (d₃.x₀ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (d₃.x₀ (21 / 6250)) (d₄.x₀ (21 / 6250)) ≤ delta34) :
    ∃ z : ℝ → E, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      IsBranch F (Icc 0 (1 / 2000)) d₁.x₀ box1.r z ∧ IsBranch F (Icc (1 / 2000) (13 / 10000)) d₂.x₀ box2.r z ∧
      IsBranch F (Icc (13 / 10000) (21 / 6250)) d₃.x₀ box3.r z ∧
      IsBranch F (Icc (21 / 6250) (1 / 198)) d₄.x₀ box4.r z ∧
      F 0 (z 0) = 0 ∧ ∀ D : ℝ, 200 ≤ D → F (1 / (D - 2)) (z (1 / (D - 2))) = 0 := by
  have hc₁ := (Nums.check_iff _).1 box1_check
  have hc₂ := (Nums.check_iff _).1 box2_check
  have hc₃ := (Nums.check_iff _).1 box3_check
  have hc₄ := (Nums.check_iff _).1 box4_check
  obtain ⟨z₁, hz₁, hz₁c⟩ := box_branch h₁ hc₁ c₁.1 c₁.2
    fun x => (hF x).mono (Icc_subset_Icc le_rfl (by norm_num))
  obtain ⟨z₂, hz₂, hz₂c⟩ := box_branch h₂ hc₂ c₂.1 c₂.2
    fun x => (hF x).mono (Icc_subset_Icc (by norm_num) (by norm_num))
  obtain ⟨z₃, hz₃, hz₃c⟩ := box_branch h₃ hc₃ c₃.1 c₃.2
    fun x => (hF x).mono (Icc_subset_Icc (by norm_num) (by norm_num))
  obtain ⟨z₄, hz₄, hz₄c⟩ := box_branch h₄ hc₄ c₄.1 c₄.2
    fun x => (hF x).mono (Icc_subset_Icc (by norm_num) le_rfl)
  have e₁₂ : z₁ (1 / 2000) = z₂ (1 / 2000) :=
    (hz₁ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₂ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta12_joined j₁₂)
  have e₂₃ : z₂ (13 / 10000) = z₃ (13 / 10000) :=
    (hz₂ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₃ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta23_joined j₂₃)
  have e₃₄ : z₃ (21 / 6250) = z₄ (21 / 6250) :=
    (hz₃ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₄ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta34_joined j₃₄)
  obtain ⟨y₂, hy₂c, hy₂a, hy₂b⟩ := paste_Icc (a := 0) (b := 1 / 2000) (c := 13 / 10000)
    (by norm_num) (by norm_num) hz₁c hz₂c e₁₂
  obtain ⟨y₃, hy₃c, hy₃a, hy₃b⟩ := paste_Icc (a := 0) (b := 13 / 10000) (c := 21 / 6250)
    (by norm_num) (by norm_num) hy₂c hz₃c (by rw [hy₂b _ ⟨by norm_num, le_rfl⟩]; exact e₂₃)
  obtain ⟨z, hzc, hza, hzb⟩ := paste_Icc (a := 0) (b := 21 / 6250) (c := 1 / 198)
    (by norm_num) (by norm_num) hy₃c hz₄c (by rw [hy₃b _ ⟨by norm_num, le_rfl⟩]; exact e₃₄)
  have q₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), z e = z₁ e := fun e he => by
    rw [hza e ⟨he.1, he.2.trans (by norm_num)⟩, hy₃a e ⟨he.1, he.2.trans (by norm_num)⟩, hy₂a e he]
  have q₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), z e = z₂ e := fun e he => by
    rw [hza e ⟨he.1.trans' (by norm_num), he.2.trans (by norm_num)⟩,
      hy₃a e ⟨he.1.trans' (by norm_num), he.2⟩, hy₂b e he]
  have q₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), z e = z₃ e := fun e he => by
    rw [hza e ⟨he.1.trans' (by norm_num), he.2⟩, hy₃b e he]
  have hzero : ∀ e ∈ Icc (0 : ℝ) (1 / 198), F e (z e) = 0 := fun e he => by
    rcases le_or_gt e (1 / 2000) with h | h
    · rw [q₁ e ⟨he.1, h⟩]; exact (hz₁ e ⟨he.1, h⟩).2.1
    rcases le_or_gt e (13 / 10000) with h' | h'
    · rw [q₂ e ⟨h.le, h'⟩]; exact (hz₂ e ⟨h.le, h'⟩).2.1
    rcases le_or_gt e (21 / 6250) with h'' | h''
    · rw [q₃ e ⟨h'.le, h''⟩]; exact (hz₃ e ⟨h'.le, h''⟩).2.1
    · rw [hzb e ⟨h''.le, he.2⟩]; exact (hz₄ e ⟨h''.le, he.2⟩).2.1
  refine ⟨z, hzc, isPreconnected_Icc.image z hzc, fun e he => ?_, fun e he => ?_, fun e he => ?_, fun e he => ?_,
    hzero 0 ⟨le_rfl, by norm_num⟩, fun D hD => hzero _ ⟨?_, ?_⟩⟩
  · rw [q₁ e he]; exact hz₁ e he
  · rw [q₂ e he]; exact hz₂ e he
  · rw [q₃ e he]; exact hz₃ e he
  · rw [hzb e he]; exact hz₄ e he
  · exact one_div_nonneg.2 (by linarith)
  · exact one_div_le_one_div_of_le (by norm_num) (by linarith)

/-- **The D = ∞ certificate of `nk_cert.py`**: one zero of `F 0` within `inf.r` of its center. -/
theorem certificate_inf {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E}
    (h : Encl F F' X x₀ (inf.R : ℝ) inf.Z inf.C inf.r) :
    ∃! x, x ∈ closedBall x₀ (inf.r : ℝ) ∧ F x = 0 := by
  have hc := (Nums.check_iff _).1 inf_check
  exact lemma2 h.idfin hc.1 hc.2.1 h.diff h.res h.contr h.curv hc.2.2.1 hc.2.2.2

end DSS.NKCertificate
