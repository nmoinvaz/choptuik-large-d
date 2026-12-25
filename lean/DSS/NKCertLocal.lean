import DSS.NKCertificate

/-!
# The certificate with `F` continuous in `e` only where the proof uses it (proof/FORMAL.md row 62; #1329)

`NKBox.box_branch` and `NKCertificate.certificate` ask `e ↦ F e x` to be continuous for **every** `x`. The proof of
`box_branch` uses it at one point per `e`, the zero `z e`. `box_branch'` and `certificate'` here have that weaker
hypothesis (`F e' x` is continuous within `P` at `e` for every `x` that is the unique zero in the ball of `e`), which is
what the concrete map `F` of `NKMap.lean` gives under the contraction hypothesis. The proofs are those of `NKBox` and
`NKCertificate`, with that one use changed.
-/

namespace DSS.NKCertificate

open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored

section Box'

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
variable {α : Type*} [TopologicalSpace α]
variable {F : α → E → E} {P : Set α} {x₀ : α → E} {X : α → E →L[𝕜] E} {F' : α → E → E →L[𝕜] E} {R Z C r : ℝ}

/-- **One box, one continuous branch**, with the continuity in `e` of `F e' x` needed only at the zeros. -/
theorem box_branch' (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P) (hF : ∀ e ∈ P, ∀ x, UniqueZero (F e) (x₀ e) r x → ContinuousWithinAt (fun e' => F e' x) P e) :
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
      (hX e he).clm_apply (hF e he (z e) (hz e he))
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


end Box'

section Cert'

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]

/-- **The certificate for every D ≥ 200 and D = ∞.** -/
theorem certificate' (F : ℝ → E → E) (d₁ d₂ d₃ d₄ : BoxData 𝕜 E)
    (h₁ : d₁.Encl F (Icc 0 (1 / 2000)) box1) (h₂ : d₂.Encl F (Icc (1 / 2000) (13 / 10000)) box2)
    (h₃ : d₃.Encl F (Icc (13 / 10000) (21 / 6250)) box3) (h₄ : d₄.Encl F (Icc (21 / 6250) (1 / 198)) box4)
    (c₁ : d₁.Cont (Icc 0 (1 / 2000))) (c₂ : d₂.Cont (Icc (1 / 2000) (13 / 10000)))
    (c₃ : d₃.Cont (Icc (13 / 10000) (21 / 6250))) (c₄ : d₄.Cont (Icc (21 / 6250) (1 / 198)))
    (hF₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), ∀ x, UniqueZero (F e) (d₁.x₀ e) box1.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc 0 (1 / 2000)) e)
    (hF₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), ∀ x, UniqueZero (F e) (d₂.x₀ e) box2.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (1 / 2000) (13 / 10000)) e)
    (hF₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), ∀ x, UniqueZero (F e) (d₃.x₀ e) box3.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (13 / 10000) (21 / 6250)) e)
    (hF₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), ∀ x, UniqueZero (F e) (d₄.x₀ e) box4.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (21 / 6250) (1 / 198)) e)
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
  obtain ⟨z₁, hz₁, hz₁c⟩ := box_branch' h₁ hc₁ c₁.1 c₁.2 hF₁
  obtain ⟨z₂, hz₂, hz₂c⟩ := box_branch' h₂ hc₂ c₂.1 c₂.2 hF₂
  obtain ⟨z₃, hz₃, hz₃c⟩ := box_branch' h₃ hc₃ c₃.1 c₃.2 hF₃
  obtain ⟨z₄, hz₄, hz₄c⟩ := box_branch' h₄ hc₄ c₄.1 c₄.2 hF₄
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


end Cert'

end DSS.NKCertificate
