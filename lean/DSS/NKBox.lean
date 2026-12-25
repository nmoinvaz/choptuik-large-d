import DSS.NKCert

/-!
# A box of parameters, and two boxes glued (proof/A_all.md §7, "The end."; proof/FORMAL.md row 53; #1329)

`F e : E → E` depends on a parameter `e` in a set `P`. `BoxEncl` is the hypothesis that Lemma 2's enclosures hold at
every `e ∈ P` with the *same* `R, Z, C, r`: in the note these are the values of `nk_box.py` (the table of a box: the
bounds at the Chebyshev nodes carried to the whole box by the Ehlich–Zeller and Trefethen estimates, then `grow`). Lean
does not check them; it takes the uniform bounds as given.

1. `box_existsUnique`: for each `e ∈ P` exactly one zero in `closedBall (x₀ e) r`.
2. `box_branch`: if `x₀` and `X` are continuous on `P` (`X` in the operator norm) and `e ↦ F e x` is continuous on `P`
   for each `x` (`box_branch_of_jointly_continuous`: `F` jointly continuous), the zero `z e` is continuous on `P`.
   Not a compactness argument (`E` is infinite-dimensional). Every zero in the ball lies within `R / (1 − Z − C r / 2)`
   of the center, strictly inside `r` by the first inequality of Lemma 2, so for `e'` near `e` the zero of `e` is in the
   ball of `e'`, where `G_{e'}` contracts by `Z + C r`, and `(1 − Z − C r) ‖z e' − z e‖ ≤ ‖X e' F e' (z e)‖ → 0`.
   If `P` is preconnected the zeros form a preconnected set (`box_branch_connected`): one box, one connected branch.
   `IsBranch.fixed_of_sym`: a conjugate-linear isometry that commutes with every `F e` and fixes every center fixes the
   zeros (the reality of the note's §3 for a whole branch).
3. `box_glue`: two boxes with closed parameter sets that overlap. If at each common `e` the zero of the first box lies in
   the ball of the second, the branches agree there and paste to one continuous branch on `P₁ ∪ P₂`; for intervals that
   meet in one point `paste_Icc` needs the agreement at that point only. The hypothesis of the join is the inclusion of
   balls, which follows from `dist (x₀₁ e) (x₀₂ e) + r₁ ≤ r₂` (`subset_of_dist`). The stored check that gives the
   distance is `nk_box_join.py` (boxes 1 to 2 and 2 to 3) and `review_box4.py join34` (boxes 3 to 4): the printed
   distance of the two centers at the shared end, in the norm of §2. Their further step (no other zero within
   `(1 − Z)/C`) is not used: `C` is certified on the ball of radius `r` only (`Point.curvature(r, …)`), and the join
   needs only that the smaller ball lies in the larger one.
-/

namespace DSS.NKBox

open Metric Set Filter Topology DSS.NKCert

section Single

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]
variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}

/-- `z` is the unique zero of `F` in the ball. -/
def UniqueZero (F : E → E) (x₀ : E) (r : ℝ) (z : E) : Prop :=
  z ∈ closedBall x₀ r ∧ F z = 0 ∧ ∀ y ∈ closedBall x₀ r, F y = 0 → y = z

/-- The margin `1 − Z − C r / 2` of the first inequality of Lemma 2: `R < margin * r`. -/
theorem margin_pos (hc : Closes R Z C r) : 0 < 1 - Z - C * r / 2 := by
  obtain ⟨hr, hC, h₁, h₂⟩ := hc
  nlinarith [mul_nonneg hC hr.le]

theorem R_lt (hc : Closes R Z C r) : R < (1 - Z - C * r / 2) * r := by
  obtain ⟨hr, hC, h₁, h₂⟩ := hc
  nlinarith

/-- A zero in the ball is within `R / (1 − Z − C r / 2)` of the center. -/
theorem _root_.DSS.NKCert.Encl.zero_norm_le (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {z : E}
    (hz : z ∈ closedBall x₀ r) (hz0 : F z = 0) : ‖z - x₀‖ * (1 - Z - C * r / 2) ≤ R := by
  have hr := hc.1
  have hC := hc.2.1
  have hfix : newton X F z = z := by simp [newton, hz0]
  have hρ : ‖z - x₀‖ ≤ r := by simpa [dist_eq_norm] using hz
  have h0 : 0 ≤ ‖z - x₀‖ := norm_nonneg _
  have := h.newton_self hr hz
  rw [hfix] at this
  nlinarith [mul_nonneg hC h0, mul_nonneg h0 (sub_nonneg.2 hρ), mul_nonneg hC (mul_nonneg h0 (sub_nonneg.2 hρ))]

/-- Two zeros in the ball: `(1 − Z − C r) ‖z' − z‖ ≤ ‖X F z‖`. -/
theorem _root_.DSS.NKCert.Encl.dist_le [CompleteSpace E] (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {z z' : E}
    (hz : z ∈ closedBall x₀ r) (hz' : z' ∈ closedBall x₀ r) (hz'0 : F z' = 0) :
    (1 - (Z + C * r)) * ‖z' - z‖ ≤ ‖X (F z)‖ := by
  have hfix : newton X F z' = z' := by simp [newton, hz'0]
  have hL := h.lipschitz hc.2.1 hz hz'
  rw [hfix] at hL
  have h1 : ‖z' - z‖ ≤ ‖z' - newton X F z‖ + ‖newton X F z - z‖ := by
    calc ‖z' - z‖ = ‖(z' - newton X F z) + (newton X F z - z)‖ := by congr 1; abel
      _ ≤ _ := norm_add_le _ _
  have h2 : ‖z' - newton X F z‖ ≤ (Z + C * r) * ‖z' - z‖ := by
    exact hL
  have h3 : ‖newton X F z - z‖ = ‖X (F z)‖ := by simp [newton]
  linarith

theorem _root_.DSS.NKCert.Encl.existsUnique [CompleteSpace E] (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) :
    ∃ z, UniqueZero F x₀ r z := by
  obtain ⟨z, ⟨hz, hz0⟩, hu⟩ := lemma2 h.idfin hc.1 hc.2.1 h.diff h.res h.contr h.curv hc.2.2.1 hc.2.2.2
  exact ⟨z, hz, hz0, fun y hy hy0 => hu y ⟨hy, hy0⟩⟩

theorem UniqueZero.eq {z z' : E} (hz : UniqueZero F x₀ r z) (hz' : z' ∈ closedBall x₀ r) (h0 : F z' = 0) :
    z' = z := hz.2.2 z' hz' h0

/-- **Reality of a unique zero.** A conjugate-linear isometry `σ` with `F ∘ σ = σ ∘ F` and `σ x₀ = x₀` fixes `z`. -/
theorem UniqueZero.fixed_of_sym {z : E} (hz : UniqueZero F x₀ r z) (σ : E →ₛₗ[starRingEnd 𝕜] E)
    (hσ : ∀ x, ‖σ x‖ = ‖x‖) (hσF : ∀ x, F (σ x) = σ (F x)) (hσx : σ x₀ = x₀) : σ z = z := by
  refine hz.eq ?_ ?_
  · rw [mem_closedBall, dist_eq_norm, ← hσx, ← map_sub, hσ, ← dist_eq_norm, ← mem_closedBall]
    exact hz.1
  · rw [hσF, hz.2.1, map_zero]

end Single

section Box

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
variable {α : Type*} [TopologicalSpace α]

/-- **The uniform enclosure of a box** (a hypothesis, the stored bounds of `nk_box.py`): Lemma 2's enclosures hold at
every parameter of `P` with the same `R, Z, C, r`. -/
def BoxEncl (F : α → E → E) (P : Set α) (x₀ : α → E) (X : α → E →L[𝕜] E) (F' : α → E → E →L[𝕜] E)
    (R Z C r : ℝ) : Prop :=
  ∀ e ∈ P, Encl (F e) (F' e) (X e) (x₀ e) R Z C r

variable {F : α → E → E} {P : Set α} {x₀ : α → E} {X : α → E →L[𝕜] E} {F' : α → E → E →L[𝕜] E} {R Z C r : ℝ}

omit [TopologicalSpace α] in
/-- One zero at each parameter. -/
theorem box_existsUnique (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r) :
    ∀ e ∈ P, ∃! x, x ∈ closedBall (x₀ e) r ∧ F e x = 0 := fun e he => by
  obtain ⟨z, hz, hz0, hu⟩ := (hB e he).existsUnique hc
  exact ⟨z, ⟨hz, hz0⟩, fun y hy => hu y hy.1 hy.2⟩

/-- A branch of zeros: at each `e ∈ P`, `z e` is the unique zero in the ball. -/
def IsBranch (F : α → E → E) (P : Set α) (x₀ : α → E) (r : ℝ) (z : α → E) : Prop :=
  ∀ e ∈ P, UniqueZero (F e) (x₀ e) r (z e)

/-- **One box, one continuous branch.** -/
theorem box_branch (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P) (hF : ∀ x, ContinuousOn (fun e => F e x) P) :
    ∃ z : α → E, IsBranch F P x₀ r z ∧ ContinuousOn z P := by
  have hex : ∀ e, ∃ x, e ∈ P → UniqueZero (F e) (x₀ e) r x := fun e => by
    by_cases he : e ∈ P
    · obtain ⟨z, hz⟩ := (hB e he).existsUnique hc
      exact ⟨z, fun _ => hz⟩
    · exact ⟨0, fun h => absurd h he⟩
  choose z hz using hex
  refine ⟨z, fun e he => hz e he, fun e he => ?_⟩
  set D := 1 - Z - C * r / 2 with hD
  have hDpos : 0 < D := margin_pos hc
  have hRD : R < D * r := R_lt hc
  have hK : 0 < 1 - (Z + C * r) := by linarith [hc.2.2.2]
  have hzn : ‖z e - x₀ e‖ * D ≤ R := (hB e he).zero_norm_le hc (hz e he).1 (hz e he).2.1
  set δ := r - R / D with hδ
  have hδpos : 0 < δ := by
    rw [hδ, sub_pos, div_lt_iff₀ hDpos]; linarith
  have hzr : ‖z e - x₀ e‖ ≤ r - δ := by
    have : ‖z e - x₀ e‖ ≤ R / D := by rw [le_div_iff₀ hDpos]; exact hzn
    linarith
  have hnear : ∀ᶠ e' in 𝓝[P] e, e' ∈ P ∧ dist (x₀ e') (x₀ e) < δ :=
    eventually_mem_nhdsWithin.and ((hx₀ e he).tendsto.eventually (Metric.ball_mem_nhds _ hδpos))
  have hg : Tendsto (fun e' => ‖X e' (F e' (z e))‖) (𝓝[P] e) (𝓝 0) := by
    have h1 : ContinuousWithinAt (fun e' => X e' (F e' (z e))) P e :=
      (hX e he).clm_apply (hF (z e) e he)
    have h2 := h1.norm.tendsto
    have h3 : ‖X e (F e (z e))‖ = 0 := by rw [(hz e he).2.1]; simp
    rwa [h3] at h2
  rw [ContinuousWithinAt, tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ (by simpa using hg.div_const (1 - (Z + C * r)))
  filter_upwards [hnear] with e' ⟨he', hd⟩
  have hmem : z e ∈ closedBall (x₀ e') r := by
    rw [mem_closedBall, dist_eq_norm]
    calc ‖z e - x₀ e'‖ = ‖(z e - x₀ e) + (x₀ e - x₀ e')‖ := by congr 1; abel
      _ ≤ ‖z e - x₀ e‖ + ‖x₀ e - x₀ e'‖ := norm_add_le _ _
      _ ≤ r := by
        have hd' : ‖x₀ e - x₀ e'‖ < δ := by rw [norm_sub_rev, ← dist_eq_norm]; exact hd
        linarith
  have := (hB e' he').dist_le hc hmem (hz e' he').1 (hz e' he').2.1
  rw [le_div_iff₀ hK, mul_comm]
  simpa [norm_sub_rev] using this

/-- `F` jointly continuous on `P × E` gives the continuity in `e` of `box_branch`. -/
theorem box_branch_of_jointly_continuous (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P)
    (hJ : ContinuousOn (fun p : α × E => F p.1 p.2) (P ×ˢ univ)) :
    ∃ z : α → E, IsBranch F P x₀ r z ∧ ContinuousOn z P :=
  box_branch hB hc hx₀ hX fun _x =>
    hJ.comp (continuousOn_id.prodMk continuousOn_const) fun _e he => ⟨he, mem_univ _⟩

/-- One box gives one connected branch: the zeros over a preconnected `P` form a preconnected set. -/
theorem box_branch_connected (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P) (hF : ∀ x, ContinuousOn (fun e => F e x) P)
    (hP : IsPreconnected P) :
    ∃ z : α → E, IsBranch F P x₀ r z ∧ ContinuousOn z P ∧ IsPreconnected (z '' P) := by
  obtain ⟨z, hz, hzc⟩ := box_branch hB hc hx₀ hX hF
  exact ⟨z, hz, hzc, hP.image z hzc⟩

omit [CompleteSpace E] [TopologicalSpace α] in
/-- **Reality along a branch.** If `σ` commutes with every `F e` and fixes every center, it fixes every zero of the
branch (the reflection `(Y_{j,μ}, ω) ↦ (conj Y_{j,−μ}, conj ω)` of §3 for the note). -/
theorem IsBranch.fixed_of_sym {z : α → E} (hz : IsBranch F P x₀ r z) (σ : E →ₛₗ[starRingEnd 𝕜] E)
    (hσ : ∀ x, ‖σ x‖ = ‖x‖) (hσF : ∀ e x, F e (σ x) = σ (F e x)) (hσx : ∀ e ∈ P, σ (x₀ e) = x₀ e) :
    ∀ e ∈ P, σ (z e) = z e := fun e he => (hz e he).fixed_of_sym σ hσ (hσF e) (hσx e he)

end Box

section Glue

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]
variable {α : Type*} [TopologicalSpace α]

/-- Two continuous pieces on closed sets that agree on the overlap paste to one continuous function. -/
theorem paste {P₁ P₂ : Set α} {z₁ z₂ : α → E} (hP₁ : IsClosed P₁) (hP₂ : IsClosed P₂)
    (h₁ : ContinuousOn z₁ P₁) (h₂ : ContinuousOn z₂ P₂) (hagree : ∀ e ∈ P₁ ∩ P₂, z₁ e = z₂ e) :
    ∃ z : α → E, ContinuousOn z (P₁ ∪ P₂) ∧ (∀ e ∈ P₁, z e = z₁ e) ∧ ∀ e ∈ P₂, z e = z₂ e := by
  classical
  refine ⟨fun e => if e ∈ P₁ then z₁ e else z₂ e, ?_, fun e he => by simp [he], fun e he => ?_⟩
  · refine ContinuousOn.union_of_isClosed ?_ ?_ hP₁ hP₂
    · exact h₁.congr fun e he => by simp [he]
    · exact h₂.congr fun e he => by
        by_cases h1 : e ∈ P₁
        · simp [h1, hagree e ⟨h1, he⟩]
        · simp [h1]
  · by_cases h1 : e ∈ P₁
    · simp [h1, hagree e ⟨h1, he⟩]
    · simp [h1]

/-- Intervals `[a, b]` and `[b, c]` that share only `b`: agreement at `b` is enough. -/
theorem paste_Icc {a b c : ℝ} (hab : a ≤ b) (hbc : b ≤ c) {z₁ z₂ : ℝ → E}
    (h₁ : ContinuousOn z₁ (Icc a b)) (h₂ : ContinuousOn z₂ (Icc b c)) (hb : z₁ b = z₂ b) :
    ∃ z : ℝ → E, ContinuousOn z (Icc a c) ∧ (∀ e ∈ Icc a b, z e = z₁ e) ∧ ∀ e ∈ Icc b c, z e = z₂ e := by
  obtain ⟨z, hz, hz1, hz2⟩ := paste (isClosed_Icc : IsClosed (Icc a b)) (isClosed_Icc : IsClosed (Icc b c)) h₁ h₂
    (fun e he => by rw [Icc_inter_Icc_eq_singleton hab hbc] at he; rw [he]; exact hb)
  exact ⟨z, by rwa [Icc_union_Icc_eq_Icc hab hbc] at hz, hz1, hz2⟩

theorem subset_of_dist {x₁ x₂ : E} {r₁ r₂ : ℝ} (h : dist x₁ x₂ + r₁ ≤ r₂) :
    closedBall x₁ r₁ ⊆ closedBall x₂ r₂ :=
  closedBall_subset_closedBall' (by linarith)

/-- The zeros of two nested balls are one: if `ball₁ ⊆ ball₂`, the unique zero of the first is the unique zero of the
second. -/
theorem UniqueZero.eq_of_subset {F : E → E} {x₁ x₂ : E} {r₁ r₂ : ℝ} {z₁ z₂ : E}
    (h₁ : UniqueZero F x₁ r₁ z₁) (h₂ : UniqueZero F x₂ r₂ z₂) (hsub : closedBall x₁ r₁ ⊆ closedBall x₂ r₂) :
    z₁ = z₂ := h₂.2.2 z₁ (hsub h₁.1) h₁.2.1

theorem UniqueZero.eq_of_subset_or {F : E → E} {x₁ x₂ : E} {r₁ r₂ : ℝ} {z₁ z₂ : E}
    (h₁ : UniqueZero F x₁ r₁ z₁) (h₂ : UniqueZero F x₂ r₂ z₂)
    (hsub : closedBall x₁ r₁ ⊆ closedBall x₂ r₂ ∨ closedBall x₂ r₂ ⊆ closedBall x₁ r₁) : z₁ = z₂ :=
  hsub.elim (h₁.eq_of_subset h₂) fun h => (h₂.eq_of_subset h₁ h).symm

variable {F : α → E → E} {P₁ P₂ : Set α} {x₁ x₂ : α → E} {X₁ X₂ : α → E →L[𝕜] E}
  {F₁ F₂ : α → E → E →L[𝕜] E} {R₁ Z₁ C₁ r₁ R₂ Z₂ C₂ r₂ : ℝ}

/-- **Gluing two boxes.** Closed parameter sets, the uniform enclosures of both boxes, and the join: at each common `e`
the balls of the two boxes are nested (so the zero of the smaller lies in the bigger ball, and the zeros are one).
The branches then paste to one continuous branch on `P₁ ∪ P₂` that is the unique zero in the ball of each box. -/
theorem box_glue [CompleteSpace E] (hP₁ : IsClosed P₁) (hP₂ : IsClosed P₂)
    (hB₁ : BoxEncl F P₁ x₁ X₁ F₁ R₁ Z₁ C₁ r₁) (hc₁ : Closes R₁ Z₁ C₁ r₁)
    (hB₂ : BoxEncl F P₂ x₂ X₂ F₂ R₂ Z₂ C₂ r₂) (hc₂ : Closes R₂ Z₂ C₂ r₂)
    (hx₁ : ContinuousOn x₁ P₁) (hX₁ : ContinuousOn X₁ P₁) (hF₁ : ∀ x, ContinuousOn (fun e => F e x) P₁)
    (hx₂ : ContinuousOn x₂ P₂) (hX₂ : ContinuousOn X₂ P₂) (hF₂ : ∀ x, ContinuousOn (fun e => F e x) P₂)
    (hjoin : ∀ e ∈ P₁ ∩ P₂, closedBall (x₁ e) r₁ ⊆ closedBall (x₂ e) r₂ ∨
      closedBall (x₂ e) r₂ ⊆ closedBall (x₁ e) r₁) :
    ∃ z : α → E, ContinuousOn z (P₁ ∪ P₂) ∧ IsBranch F P₁ x₁ r₁ z ∧ IsBranch F P₂ x₂ r₂ z := by
  obtain ⟨z₁, hz₁, hc₁'⟩ := box_branch hB₁ hc₁ hx₁ hX₁ hF₁
  obtain ⟨z₂, hz₂, hc₂'⟩ := box_branch hB₂ hc₂ hx₂ hX₂ hF₂
  obtain ⟨z, hz, hzP₁, hzP₂⟩ := paste hP₁ hP₂ hc₁' hc₂'
    (fun e he => (hz₁ e he.1).eq_of_subset_or (hz₂ e he.2) (hjoin e he))
  refine ⟨z, hz, fun e he => ?_, fun e he => ?_⟩
  · rw [hzP₁ e he]; exact hz₁ e he
  · rw [hzP₂ e he]; exact hz₂ e he

end Glue

end DSS.NKBox
