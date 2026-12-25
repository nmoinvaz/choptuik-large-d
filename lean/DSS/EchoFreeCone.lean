import Mathlib

/-!
# Theorem 1 of notes/NEW_MATH.md, step 1: the solution reaches the cone (proof/FORMAL.md row 56; #1329)

The plane system (S1, S3) of the note, in the variables y = 1 + w and χ = 1 − ψ (so dχ/dy = −dψ/dw):

  dψ/dw = 2N ((1 + w) ψ − w) / (w (w + 2) + κ (w + ψ)²),   dχ/dy = −2N (1 − y χ) / (y² − 1 + κ (y − χ)²) =: `fld`.

The solution of the center starts (y → ∞) with 0 < χ < 1/y, and y decreases to 1 at the cone (w = 0).

* `fld_eq`: `fld` is −(the plane system's right side) in the variables w, ψ. `br_pos`: the bracket is positive for
  y > 1 (w > 0) when κ ≥ 0.
* `pos_of_transversal`: a function on [a, b] with f(b) > 0 and f′ < 0 wherever f = 0 stays positive on [a, b]
  (the one-sided barrier argument, by the supremum of the set where f ≤ 0).
* `cone_invariant_gen`, `cone_invariant`, `cone_invariant_Ioc`: for κ ≥ 0, N > 0 and a solution χ of dχ/dy = `fld` with
  0 < χ(b) and b χ(b) < 1: 0 < χ(y) and y χ(y) < 1 for every y in [a, b], 1 < a, and on (1, b] (the curve χ = 1/y has
  dχ/dy = 0 > −1/y² there, and χ = 0 has dχ/dy < 0).
* `cone_exists`, `cone_unique`, `cone_exists_Ioc`: for κ ≥ 0, N > 0 and a start 0 < χ(b), b χ(b) < 1 there is a solution
  on [a, b] for every 1 < a ≤ b (Picard–Lindelöf for the field clamped to the strip 0 ≤ χ ≤ 1/y, which the barrier
  argument shows is not used); two solutions in the cone with one value at b agree; so one solution exists on all of
  (1, b], that is, for every w > 0: the solution exists down to w = 0.
* `psi_tendsto`: with (S4), ψ² < 2 w (1 − ψ), the solution ends in the point (w, ψ) = (0, 0).
* `q_pos`: from (S2), x q′ = (n − 1 + q)(P − q) with P = p² + m² > 0, q > 0 on [a, b] when q(a) > 0.

Not in Lean here: the existence of the center's solution (a series in x) with 0 < χ < 1/y at the start (`h0`, `h1` of
the statements above, a start at some y = b far from 1), and q(a) > 0 for small a (`hq` of `q_pos`); S4's identity is in
`DSS/EchoFreeAlgebra.lean` and its use here is the hypothesis `hS4` of `psi_tendsto`. Controls: the sign of the
transversality condition (`transversal_control`), q(a) ≥ 0 in place of q(a) > 0 (`q_pos_control`), and ψ → 0 without
(S4) (`psi_tendsto_control`).
-/

namespace DSS.EchoFreeCone

open Set Filter Topology

noncomputable section

/-- The bracket w (w + 2) + κ (w + ψ)² in y = 1 + w, χ = 1 − ψ. -/
def br (κ y χ : ℝ) : ℝ := y ^ 2 - 1 + κ * (y - χ) ^ 2

/-- dχ/dy of the plane system. -/
def fld (κ N y χ : ℝ) : ℝ := -2 * N * (1 - y * χ) / br κ y χ

/-- dψ/dw of the plane system. -/
def planeField (κ N w ψ : ℝ) : ℝ := 2 * N * ((1 + w) * ψ - w) / (w * (w + 2) + κ * (w + ψ) ^ 2)

theorem fld_eq (κ N w ψ : ℝ) : fld κ N (1 + w) (1 - ψ) = -planeField κ N w ψ := by
  unfold fld planeField br
  have h1 : (1 + w) ^ 2 - 1 + κ * (1 + w - (1 - ψ)) ^ 2 = w * (w + 2) + κ * (w + ψ) ^ 2 := by ring
  have h2 : -2 * N * (1 - (1 + w) * (1 - ψ)) = -(2 * N * ((1 + w) * ψ - w)) := by ring
  rw [h1, h2, neg_div]

theorem br_pos {κ : ℝ} (hκ : 0 ≤ κ) {y : ℝ} (hy : 1 < y) (χ : ℝ) : 0 < br κ y χ := by
  unfold br
  have : 0 < y ^ 2 - 1 := by nlinarith
  have : 0 ≤ κ * (y - χ) ^ 2 := by positivity
  linarith

/-- The one-sided barrier argument. -/
theorem pos_of_transversal {f f' : ℝ → ℝ} {a b : ℝ}
    (hf : ∀ x ∈ Icc a b, HasDerivWithinAt f (f' x) (Icc a b) x) (hb : 0 < f b)
    (hz : ∀ x ∈ Icc a b, f x = 0 → f' x < 0) : ∀ x ∈ Icc a b, 0 < f x := by
  by_contra hcon
  push Not at hcon
  obtain ⟨x0, hx0, hx0f⟩ := hcon
  have hab : a ≤ b := hx0.1.trans hx0.2
  have hcont : ContinuousOn f (Icc a b) := fun x hx => (hf x hx).continuousWithinAt
  set S : Set ℝ := Icc a b ∩ {x | f x ≤ 0} with hS
  have hSc : IsClosed S := hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic
  have hSk : IsCompact S := isCompact_Icc.of_isClosed_subset hSc inter_subset_left
  have hSne : S.Nonempty := ⟨x0, hx0, hx0f⟩
  have hsS : sSup S ∈ S := hSk.sSup_mem hSne
  set s := sSup S with hs
  have hsI : s ∈ Icc a b := hsS.1
  have hsf : f s ≤ 0 := hsS.2
  have hsb : s < b := by
    rcases lt_or_eq_of_le hsI.2 with h | h
    · exact h
    · exfalso; rw [h] at hsf; linarith
  have hpos : ∀ x ∈ Ioc s b, 0 < f x := by
    intro x hx
    by_contra hneg
    push Not at hneg
    have : x ∈ S := ⟨⟨by linarith [hx.1, hsI.1], hx.2⟩, hneg⟩
    have := le_csSup hSk.bddAbove this
    linarith [hx.1]
  have hnn : 0 ≤ f s := by
    have hcl : IsClosed (Icc a b ∩ {x | 0 ≤ f x}) :=
      hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici
    have hsub : Ioc s b ⊆ Icc a b ∩ {x | 0 ≤ f x} :=
      fun x hx => ⟨⟨by linarith [hx.1, hsI.1], hx.2⟩, (hpos x hx).le⟩
    have : s ∈ closure (Ioc s b) := by rw [closure_Ioc hsb.ne]; exact ⟨le_rfl, hsb.le⟩
    exact (hcl.closure_subset_iff.2 hsub this).2
  have hs0 : f s = 0 := le_antisymm hsf hnn
  have hneg := hz s hsI hs0
  have hsub : Icc s b ⊆ Icc a b := Icc_subset_Icc hsI.1 le_rfl
  have hmin : IsLocalMinOn f (Icc s b) s := by
    refine Filter.eventually_of_mem self_mem_nhdsWithin fun x hx => ?_
    rcases eq_or_lt_of_le hx.1 with h | h
    · rw [← h]
    · rw [hs0]; exact (hpos x ⟨h, hx.2⟩).le
  have hder := ((hf s hsI).mono hsub).hasFDerivWithinAt
  have hseg : (b - s) ∈ posTangentConeAt (Icc s b) s := by
    apply mem_posTangentConeAt_of_segment_subset
    rw [show s + (b - s) = b by ring, segment_eq_Icc hsb.le]
  have := hmin.hasFDerivWithinAt_nonneg hder hseg
  simp at this
  nlinarith

/-- **The cone is invariant** for any field G that vanishes on the barrier χ = 1/y and is negative on χ = 0. -/
theorem cone_invariant_gen {G : ℝ → ℝ → ℝ} {a b : ℝ} {χ : ℝ → ℝ} (ha : 1 < a)
    (hG1 : ∀ y ∈ Icc a b, G y (1 / y) = 0) (hG0 : ∀ y ∈ Icc a b, G y 0 < 0)
    (hf : ∀ y ∈ Icc a b, HasDerivWithinAt χ (G y (χ y)) (Icc a b) y)
    (h0 : 0 < χ b) (h1 : b * χ b < 1) : ∀ y ∈ Icc a b, 0 < χ y ∧ y * χ y < 1 := by
  have hy : ∀ y ∈ Icc a b, 1 < y := fun y hy => lt_of_lt_of_le ha hy.1
  have hb : 0 < 1 - b * χ b := by linarith
  have hA := pos_of_transversal (f := fun y => 1 - y * χ y)
    (f' := fun y => -(χ y) - y * G y (χ y)) (a := a) (b := b)
    (fun y hyI => by
      have h := (hasDerivWithinAt_id y (Icc a b)).mul (hf y hyI)
      have h2 := (hasDerivWithinAt_const y (Icc a b) (1 : ℝ)).sub h
      exact h2.congr_deriv (by simp only [id]; ring))
    hb (fun y hyI hz => by
      have hyp : 0 < y := by linarith [hy y hyI]
      have h1 : y * χ y = 1 := by linarith
      have hχ : 0 < χ y := by
        by_contra hneg
        push Not at hneg
        nlinarith
      have hχy : χ y = 1 / y := by field_simp; linarith
      have : G y (χ y) = 0 := by rw [hχy]; exact hG1 y hyI
      rw [this]; linarith)
  have hB := pos_of_transversal (f := χ) (f' := fun y => G y (χ y)) (a := a) (b := b) hf h0
    (fun y hyI hz => by rw [hz]; exact hG0 y hyI)
  exact fun y hyI => ⟨hB y hyI, by linarith [hA y hyI]⟩

/-- **The cone is invariant** under dχ/dy = `fld`. -/
theorem cone_invariant {κ N a b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a)
    (hf : ∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y)
    (h0 : 0 < χ b) (h1 : b * χ b < 1) : ∀ y ∈ Icc a b, 0 < χ y ∧ y * χ y < 1 := by
  refine cone_invariant_gen (G := fld κ N) ha (fun y hy => ?_) (fun y hy => ?_) hf h0 h1
  · have : y ≠ 0 := by linarith [hy.1]
    unfold fld; rw [mul_one_div_cancel this]; simp
  · unfold fld
    have := br_pos hκ (lt_of_lt_of_le ha hy.1) 0
    have : 0 < 2 * N / br κ y 0 := div_pos (by linarith) this
    have e : -2 * N * (1 - y * 0) / br κ y 0 = -(2 * N / br κ y 0) := by ring
    rw [e]; linarith

/-- The same on (1, b]: the solution stays in the cone for every y > 1, i.e. down to w = 0. -/
theorem cone_invariant_Ioc {κ N b : ℝ} {χ : ℝ → ℝ} (hκ : 0 ≤ κ) (hN : 0 < N)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Ioc 1 b) y)
    (h0 : 0 < χ b) (h1 : b * χ b < 1) : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 := by
  intro y hy
  have hb : b ∈ Ioc 1 b := ⟨by linarith [hy.1, hy.2], le_rfl⟩
  exact cone_invariant hκ hN hy.1 (fun z hz => (hf z ⟨lt_of_lt_of_le hy.1 hz.1, hz.2⟩).mono
    (fun t ht => ⟨lt_of_lt_of_le hy.1 ht.1, ht.2⟩)) h0 h1 y ⟨le_rfl, hy.2⟩

/-- **The end point.** With (S4), ψ² < 2 w (1 − ψ), i.e. (1 − χ)² < 2 (y − 1) χ, and the cone, ψ = 1 − χ → 0 as
w = y − 1 → 0. -/
theorem psi_tendsto {χ : ℝ → ℝ} {b : ℝ} (hb : 1 < b)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1)
    (hS4 : ∀ y ∈ Ioc 1 b, (1 - χ y) ^ 2 < 2 * (y - 1) * χ y) :
    Tendsto (fun y => 1 - χ y) (𝓝[>] 1) (𝓝 0) := by
  have hloc : ∀ᶠ y in 𝓝[>] (1 : ℝ), y ∈ Ioc 1 b := by
    filter_upwards [Ioo_mem_nhdsGT hb] with y hy
    exact ⟨hy.1, hy.2.le⟩
  have hsq : Tendsto (fun y : ℝ => Real.sqrt (2 * (y - 1))) (𝓝[>] 1) (𝓝 0) := by
    have hcont : Continuous (fun y : ℝ => Real.sqrt (2 * (y - 1))) := by fun_prop
    have h1 : Tendsto (fun y : ℝ => Real.sqrt (2 * (y - 1))) (𝓝 1) (𝓝 (Real.sqrt (2 * (1 - 1)))) :=
      hcont.tendsto 1
    have h2 : Real.sqrt (2 * (1 - 1)) = 0 := by norm_num
    rw [h2] at h1
    exact h1.mono_left nhdsWithin_le_nhds
  refine squeeze_zero_norm' ?_ hsq
  filter_upwards [hloc] with y hy
  obtain ⟨h0, h1⟩ := hcone y hy
  have h2 := hS4 y hy
  have hy1 : 1 < y := hy.1
  have hχ1 : χ y < 1 := by nlinarith
  rw [Real.norm_eq_abs]
  apply Real.abs_le_sqrt
  nlinarith

/-! ### Existence on [a, b], a > 1 -/

/-- The clamp of χ to the strip 0 ≤ χ ≤ 1/y. -/
def cl (y χ : ℝ) : ℝ := max 0 (min χ (1 / y))

/-- The field with the clamp, bounded and globally Lipschitz in χ. -/
def clField (κ N y χ : ℝ) : ℝ := fld κ N y (cl y χ)

theorem cl_mem {y : ℝ} (hy : 0 < y) (χ : ℝ) : 0 ≤ cl y χ ∧ cl y χ ≤ 1 / y := by
  unfold cl
  have : 0 ≤ 1 / y := by positivity
  exact ⟨le_max_left _ _, max_le this (min_le_right _ _)⟩

theorem cl_of_mem {y χ : ℝ} (h0 : 0 ≤ χ) (h1 : χ ≤ 1 / y) : cl y χ = χ := by
  unfold cl; rw [min_eq_left h1, max_eq_right h0]

theorem cl_lipschitz (y : ℝ) : LipschitzWith 1 (cl y) := by
  have h1 : LipschitzWith 1 (fun χ : ℝ => min χ (1 / y)) := by
    simpa using (LipschitzWith.id.min (LipschitzWith.const (1 / y)))
  have h2 : LipschitzWith 1 (fun χ : ℝ => max 0 χ) := by
    simpa using ((LipschitzWith.const (0 : ℝ)).max LipschitzWith.id)
  have h3 : LipschitzWith 1 (fun χ : ℝ => max 0 (min χ (1 / y))) := by
    simpa [Function.comp_def, one_div] using h2.comp h1
  exact h3

theorem fld_bound {κ N a b y c : ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a) (hy : y ∈ Icc a b)
    (hc0 : 0 ≤ c) (hc1 : c ≤ 1 / y) : |fld κ N y c| ≤ 2 * N / (a ^ 2 - 1) := by
  have hy1 : a ≤ y := hy.1
  have hyp : 0 < y := by linarith
  have hyc : y * c ≤ 1 := by
    have := mul_le_mul_of_nonneg_left hc1 hyp.le
    rwa [mul_one_div_cancel hyp.ne'] at this
  have hyc0 : 0 ≤ y * c := mul_nonneg hyp.le hc0
  have hb : a ^ 2 - 1 ≤ br κ y c := by
    unfold br
    have : a ^ 2 ≤ y ^ 2 := by nlinarith
    have : 0 ≤ κ * (y - c) ^ 2 := by positivity
    linarith
  have ha2 : 0 < a ^ 2 - 1 := by nlinarith
  unfold fld
  rw [abs_div, abs_of_pos (lt_of_lt_of_le ha2 hb)]
  rw [div_le_div_iff₀ (lt_of_lt_of_le ha2 hb) ha2]
  have : |-2 * N * (1 - y * c)| ≤ 2 * N := by
    rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ 1 - y * c)]
    rw [show (-2 * N) = -(2 * N) by ring, abs_neg, abs_of_pos (by linarith : 0 < 2 * N)]
    nlinarith
  calc |-2 * N * (1 - y * c)| * (a ^ 2 - 1) ≤ 2 * N * br κ y c := by
        apply mul_le_mul this hb ha2.le (by linarith)
    _ = _ := by ring

theorem fld_contDiffOn {κ N a b : ℝ} (hκ : 0 ≤ κ) (ha : 1 < a) :
    ContDiffOn ℝ 1 (fun p : ℝ × ℝ => fld κ N p.1 p.2) (Icc a b ×ˢ Icc 0 (1 / a)) := by
  unfold fld br
  refine ContDiffOn.div ?_ ?_ ?_
  · fun_prop
  · fun_prop
  · intro p hp
    have := br_pos hκ (lt_of_lt_of_le ha hp.1.1) p.2
    unfold br at this
    exact this.ne'

theorem clField_lipschitz {κ N a b : ℝ} (hκ : 0 ≤ κ) (ha : 1 < a) :
    ∃ K : NNReal, ∀ y ∈ Icc a b, LipschitzWith K (clField κ N y) := by
  have hcpt : IsCompact (Icc a b ×ˢ Icc 0 (1 / a)) := isCompact_Icc.prod isCompact_Icc
  have hcvx : Convex ℝ (Icc a b ×ˢ Icc 0 (1 / a)) := (convex_Icc _ _).prod (convex_Icc _ _)
  obtain ⟨K, hK⟩ := (fld_contDiffOn (N := N) hκ ha (b := b)).exists_lipschitzOnWith (by norm_num) hcvx hcpt
  refine ⟨K, fun y hy => LipschitzWith.of_dist_le_mul fun c₁ c₂ => ?_⟩
  have hyp : 0 < y := by linarith [hy.1]
  have hmem : ∀ c, (y, cl y c) ∈ Icc a b ×ˢ Icc 0 (1 / a) := by
    intro c
    obtain ⟨h0, h1⟩ := cl_mem hyp c
    refine ⟨hy, h0, h1.trans ?_⟩
    exact one_div_le_one_div_of_le (by linarith) hy.1
  have := hK.dist_le_mul _ (hmem c₁) _ (hmem c₂)
  simp only [clField]
  calc dist (fld κ N y (cl y c₁)) (fld κ N y (cl y c₂)) ≤ K * dist (y, cl y c₁) (y, cl y c₂) := this
    _ = K * dist (cl y c₁) (cl y c₂) := by simp [Prod.dist_eq]
    _ ≤ K * (1 * dist c₁ c₂) := by
        gcongr
        exact (cl_lipschitz y).dist_le_mul c₁ c₂
    _ = _ := by ring

theorem clField_continuousOn {κ N a b : ℝ} (hκ : 0 ≤ κ) (ha : 1 < a) (x : ℝ) :
    ContinuousOn (fun y => clField κ N y x) (Icc a b) := by
  have hy0 : ∀ y ∈ Icc a b, y ≠ 0 := fun y hy => by linarith [hy.1]
  have hcl : ContinuousOn (fun y : ℝ => cl y x) (Icc a b) := by
    unfold cl
    have hφ : Continuous (fun t : ℝ => max 0 (min x t)) :=
      Continuous.max continuous_const (Continuous.min continuous_const continuous_id)
    exact hφ.comp_continuousOn (ContinuousOn.div continuousOn_const continuousOn_id hy0)
  unfold clField fld
  refine ContinuousOn.div ?_ ?_ ?_
  · exact continuousOn_const.mul (continuousOn_const.sub (continuousOn_id.mul hcl))
  · unfold br
    exact (continuousOn_id.pow 2).sub continuousOn_const |>.add
      (continuousOn_const.mul ((continuousOn_id.sub hcl).pow 2))
  · intro y hy
    exact (br_pos hκ (lt_of_lt_of_le ha hy.1) _).ne'

/-- **Existence down to any a > 1.** For κ ≥ 0, N > 0, a start 0 < χ_b, b χ_b < 1 and any 1 < a ≤ b there is a
solution of dχ/dy = `fld` on [a, b], and it stays in the cone. With `cone_invariant_Ioc` and a ↓ 1 it reaches the
light cone, w = y − 1 → 0. -/
theorem cone_exists {κ N a b χb : ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (ha : 1 < a) (hab : a ≤ b)
    (h0 : 0 < χb) (h1 : b * χb < 1) :
    ∃ χ : ℝ → ℝ, χ b = χb ∧ (∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y) ∧
      ∀ y ∈ Icc a b, 0 < χ y ∧ y * χ y < 1 := by
  obtain ⟨K, hK⟩ := clField_lipschitz (N := N) (b := b) hκ ha
  have ha2 : 0 < a ^ 2 - 1 := by nlinarith
  let L : NNReal := ⟨2 * N / (a ^ 2 - 1), by positivity⟩
  have hL : ∀ y ∈ Icc a b, ∀ c, |clField κ N y c| ≤ L := by
    intro y hy c
    have hyp : 0 < y := by linarith [hy.1]
    obtain ⟨c0, c1⟩ := cl_mem hyp c
    exact fld_bound hκ hN ha hy c0 c1
  let T : ℝ := b - a
  have hT : 0 ≤ T := by simp only [T]; linarith
  let t₀ : Icc (0 : ℝ) T := ⟨0, le_rfl, hT⟩
  let f : ℝ → ℝ → ℝ := fun s x => -clField κ N (b - s) x
  have hmem : ∀ s ∈ Icc (0 : ℝ) T, b - s ∈ Icc a b := by
    intro s hs
    exact ⟨by simp only [T] at hs; linarith [hs.2], by linarith [hs.1]⟩
  let A : NNReal := L * Real.toNNReal T
  have hPL : IsPicardLindelof f t₀ χb A 0 L K := by
    refine ⟨fun s hs => ?_, fun x _ => ?_, fun s hs x _ => ?_, ?_⟩
    · have hl : LipschitzWith K (f s) := by
        refine LipschitzWith.of_dist_le_mul fun x y => ?_
        have := (hK (b - s) (hmem s hs)).dist_le_mul x y
        simp only [f, dist_neg_neg]
        exact this
      exact hl.lipschitzOnWith
    · have hc := clField_continuousOn (κ := κ) (N := N) (b := b) hκ ha x
      have hmaps : MapsTo (fun s : ℝ => b - s) (Icc 0 T) (Icc a b) := fun s hs => hmem s hs
      exact (hc.comp (continuousOn_const.sub continuousOn_id) hmaps).neg
    · simpa [f, Real.norm_eq_abs, abs_neg] using hL (b - s) (hmem s hs) x
    · simp [t₀, A, NNReal.coe_mul, Real.coe_toNNReal']
  obtain ⟨α, hα0, hα⟩ := hPL.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  have hα0' : α 0 = χb := hα0
  let χ : ℝ → ℝ := fun y => α (b - y)
  have hderiv : ∀ y ∈ Icc a b, HasDerivWithinAt χ (clField κ N y (χ y)) (Icc a b) y := by
    intro y hy
    have hs : b - y ∈ Icc (0 : ℝ) T := ⟨by linarith [hy.2], by simp only [T]; linarith [hy.1]⟩
    have h1 := hα (b - y) hs
    have h2 : HasDerivWithinAt (fun y : ℝ => b - y) (-1) (Icc a b) y :=
      ((hasDerivWithinAt_id y _).const_sub b).congr_deriv (by simp)
    have h3 := h1.scomp y h2 (fun z hz => ⟨by linarith [hz.2], by simp only [T]; linarith [hz.1]⟩)
    refine h3.congr_deriv ?_
    simp [f, χ]
  have hχb : χ b = χb := by simp only [χ, sub_self]; exact hα0'
  have hG1 : ∀ y ∈ Icc a b, clField κ N y (1 / y) = 0 := by
    intro y hy
    have hyp : 0 < y := by linarith [hy.1]
    unfold clField
    rw [cl_of_mem (by positivity) le_rfl]
    unfold fld; rw [mul_one_div_cancel hyp.ne']; simp
  have hG0 : ∀ y ∈ Icc a b, clField κ N y 0 < 0 := by
    intro y hy
    have hyp : 0 < y := by linarith [hy.1]
    unfold clField
    rw [cl_of_mem le_rfl (by positivity)]
    unfold fld
    have := br_pos hκ (lt_of_lt_of_le ha hy.1) 0
    have : 0 < 2 * N / br κ y 0 := div_pos (by linarith) this
    have e : -2 * N * (1 - y * 0) / br κ y 0 = -(2 * N / br κ y 0) := by ring
    rw [e]; linarith
  have hcone := cone_invariant_gen (G := clField κ N) (χ := χ) ha hG1 hG0 hderiv
    (by rw [hχb]; exact h0) (by rw [hχb]; exact h1)
  refine ⟨χ, hχb, fun y hy => ?_, hcone⟩
  have hyp : 0 < y := by linarith [hy.1]
  obtain ⟨c0, c1⟩ := hcone y hy
  have hc1 : χ y ≤ 1 / y := by
    rw [le_div_iff₀ hyp]; linarith
  have : clField κ N y (χ y) = fld κ N y (χ y) := by
    unfold clField; rw [cl_of_mem c0.le hc1]
  rw [← this]
  exact hderiv y hy

/-! ### Uniqueness, and the solution on all of (1, b] -/

/-- Two solutions of dχ/dy = `fld` in the cone on [a, b] with the same value at b agree on [a, b]. -/
theorem cone_unique {κ N a b : ℝ} {χ₁ χ₂ : ℝ → ℝ} (hκ : 0 ≤ κ) (ha : 1 < a)
    (hf₁ : ∀ y ∈ Icc a b, HasDerivWithinAt χ₁ (fld κ N y (χ₁ y)) (Icc a b) y)
    (hc₁ : ∀ y ∈ Icc a b, 0 < χ₁ y ∧ y * χ₁ y < 1)
    (hf₂ : ∀ y ∈ Icc a b, HasDerivWithinAt χ₂ (fld κ N y (χ₂ y)) (Icc a b) y)
    (hc₂ : ∀ y ∈ Icc a b, 0 < χ₂ y ∧ y * χ₂ y < 1) (hb : χ₁ b = χ₂ b) : EqOn χ₁ χ₂ (Icc a b) := by
  obtain ⟨K, hK⟩ := clField_lipschitz (κ := κ) (N := N) (b := b) hκ ha
  have hmem : ∀ {y χ : ℝ}, y ∈ Icc a b → 0 < χ → y * χ < 1 → χ ∈ Icc 0 (1 / y) := by
    intro y χ hy h0 h1
    have hyp : 0 < y := by linarith [hy.1]
    exact ⟨h0.le, by rw [le_div_iff₀ hyp]; linarith⟩
  have hnhds : ∀ t ∈ Ioc a b, Icc a b ∈ 𝓝[≤] t := fun t ht =>
    mem_nhdsLE_iff_exists_Icc_subset.2 ⟨a, ht.1, Icc_subset_Icc le_rfl ht.2⟩
  refine ODE_solution_unique_of_mem_Icc_left (v := fun y χ => fld κ N y χ) (s := fun y => Icc 0 (1 / y)) (K := K)
    (fun t ht => ?_) (fun y hy => (hf₁ y hy).continuousWithinAt) (fun t ht => ?_)
    (fun t ht => ?_) (fun y hy => (hf₂ y hy).continuousWithinAt) (fun t ht => ?_) (fun t ht => ?_) hb
  · refine LipschitzOnWith.of_dist_le_mul fun x hx y hy => ?_
    have h := (hK t ⟨ht.1.le, ht.2⟩).dist_le_mul x y
    have ex : clField κ N t x = fld κ N t x := by unfold clField; rw [cl_of_mem hx.1 hx.2]
    have ey : clField κ N t y = fld κ N t y := by unfold clField; rw [cl_of_mem hy.1 hy.2]
    rw [ex, ey] at h
    exact h
  · exact (hf₁ t ⟨ht.1.le, ht.2⟩).mono_of_mem_nhdsWithin (hnhds t ht)
  · exact hmem ⟨ht.1.le, ht.2⟩ (hc₁ t ⟨ht.1.le, ht.2⟩).1 (hc₁ t ⟨ht.1.le, ht.2⟩).2
  · exact (hf₂ t ⟨ht.1.le, ht.2⟩).mono_of_mem_nhdsWithin (hnhds t ht)
  · exact hmem ⟨ht.1.le, ht.2⟩ (hc₂ t ⟨ht.1.le, ht.2⟩).1 (hc₂ t ⟨ht.1.le, ht.2⟩).2


/-- **The solution exists on all of (1, b], down to w = 0.** For κ ≥ 0, N > 0 and a start 0 < χ_b, b χ_b < 1 there is one
χ on (1, b] with dχ/dy = `fld` and 0 < χ, y χ < 1: the solutions of `cone_exists` for a ↓ 1 agree where they meet
(`cone_unique`). -/
theorem cone_exists_Ioc {κ N b χb : ℝ} (hκ : 0 ≤ κ) (hN : 0 < N) (hb : 1 < b) (h0 : 0 < χb) (h1 : b * χb < 1) :
    ∃ χ : ℝ → ℝ, χ b = χb ∧ (∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Ioc 1 b) y) ∧
      ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 := by
  have hex : ∀ a : ℝ, 1 < a → a ≤ b → ∃ χ : ℝ → ℝ, χ b = χb ∧
      (∀ y ∈ Icc a b, HasDerivWithinAt χ (fld κ N y (χ y)) (Icc a b) y) ∧
      ∀ y ∈ Icc a b, 0 < χ y ∧ y * χ y < 1 := fun a ha hab => cone_exists hκ hN ha hab h0 h1
  choose! sol hsol using hex
  let χ : ℝ → ℝ := fun y => sol ((1 + y) / 2) y
  have hagree : ∀ a, 1 < a → a ≤ b → ∀ y ∈ Icc a b, χ y = sol a y := by
    intro a ha hab y hy
    have hy1 : 1 < y := lt_of_lt_of_le ha hy.1
    have ha' : 1 < (1 + y) / 2 := by linarith
    have ha'y : (1 + y) / 2 ≤ y := by linarith
    have ha'b : (1 + y) / 2 ≤ b := ha'y.trans hy.2
    have hm : 1 < max a ((1 + y) / 2) := lt_max_of_lt_left ha
    have hsub : Icc (max a ((1 + y) / 2)) b ⊆ Icc a b := Icc_subset_Icc (le_max_left _ _) le_rfl
    have hsub' : Icc (max a ((1 + y) / 2)) b ⊆ Icc ((1 + y) / 2) b := Icc_subset_Icc (le_max_right _ _) le_rfl
    have hu := cone_unique (κ := κ) (N := N) (a := max a ((1 + y) / 2)) (b := b) hκ hm
      (χ₁ := sol ((1 + y) / 2)) (χ₂ := sol a)
      (fun z hz => ((hsol _ ha' ha'b).2.1 z (hsub' hz)).mono hsub')
      (fun z hz => (hsol _ ha' ha'b).2.2 z (hsub' hz))
      (fun z hz => ((hsol a ha hab).2.1 z (hsub hz)).mono hsub)
      (fun z hz => (hsol a ha hab).2.2 z (hsub hz))
      (by rw [(hsol _ ha' ha'b).1, (hsol a ha hab).1])
    exact hu ⟨max_le hy.1 ha'y, hy.2⟩
  have hχb : χ b = χb := (hsol _ (by linarith) (by linarith)).1
  refine ⟨χ, hχb, fun y hy => ?_, fun y hy => ?_⟩
  · have ha : 1 < (1 + y) / 2 := by linarith [hy.1]
    have hay : (1 + y) / 2 < y := by linarith [hy.1]
    have hab : (1 + y) / 2 ≤ b := hay.le.trans hy.2
    have h := (hsol _ ha hab).2.1 y ⟨hay.le, hy.2⟩
    have hnb : Icc ((1 + y) / 2) b ∈ 𝓝[Ioc 1 b] y := by
      refine mem_nhdsWithin.2 ⟨Ioi ((1 + y) / 2), isOpen_Ioi, hay, ?_⟩
      intro z hz
      exact ⟨hz.1.le, hz.2.2⟩
    have h2 := h.mono_of_mem_nhdsWithin hnb
    have hev : χ =ᶠ[𝓝[Ioc 1 b] y] sol ((1 + y) / 2) := by
      filter_upwards [hnb] with z hz
      exact hagree _ ha hab z hz
    have hyv : χ y = sol ((1 + y) / 2) y := rfl
    rw [hyv]
    exact h2.congr_of_eventuallyEq hev hyv
  · have ha : 1 < (1 + y) / 2 := by linarith [hy.1]
    have hay : (1 + y) / 2 < y := by linarith [hy.1]
    have hab : (1 + y) / 2 ≤ b := hay.le.trans hy.2
    exact (hsol _ ha hab).2.2 y ⟨hay.le, hy.2⟩


/-! ### q > 0 from (S2) -/

/-- **q > 0.** (S2) is x q′ = (n − 1 + q)(P − q) with P = p² + m². If P > 0 on [a, b], n > 1 and q(a) > 0, then q > 0
on [a, b]: at a zero of q, q′ = (n − 1) P/x > 0, so q cannot come down to 0 (the barrier argument of
`pos_of_transversal` run in the other direction). q(a) > 0 for small a is the center's series (a hypothesis here). -/
theorem q_pos {n a b : ℝ} {q P : ℝ → ℝ} (hn : 1 < n) (ha : 0 < a)
    (hf : ∀ x ∈ Icc a b, HasDerivWithinAt q ((n - 1 + q x) * (P x - q x) / x) (Icc a b) x)
    (hP : ∀ x ∈ Icc a b, 0 < P x) (hq : 0 < q a) : ∀ x ∈ Icc a b, 0 < q x := by
  have hmaps : MapsTo (fun s : ℝ => a + b - s) (Icc a b) (Icc a b) := fun s hs =>
    ⟨by linarith [hs.2], by linarith [hs.1]⟩
  have h := pos_of_transversal (f := fun s => q (a + b - s))
    (f' := fun s => -((n - 1 + q (a + b - s)) * (P (a + b - s) - q (a + b - s)) / (a + b - s))) (a := a) (b := b)
    (fun s hs => by
      have h1 : HasDerivWithinAt (fun s : ℝ => a + b - s) (-1) (Icc a b) s :=
        ((hasDerivWithinAt_id s _).const_sub (a + b)).congr_deriv (by simp)
      have h2 := (hf (a + b - s) (hmaps hs)).scomp s h1 hmaps
      exact h2.congr_deriv (by simp))
    (by simpa using hq)
    (fun s hs hz => by
      have hx : a + b - s ∈ Icc a b := hmaps hs
      have hxp : 0 < a + b - s := by linarith [hx.1]
      have hz' : q (a + b - s) = 0 := hz
      simp only [hz']
      have := hP _ hx
      have h3 : 0 < (n - 1 + 0) * (P (a + b - s) - 0) / (a + b - s) :=
        div_pos (mul_pos (by linarith) (by linarith)) hxp
      linarith)
  intro x hx
  have := h (a + b - x) (hmaps hx)
  simpa using this


/-! ### Controls -/

/-- Control: the sign of the transversality condition cannot be flipped: f(x) = x − 1/2 on [0, 1] has f(1) > 0 and
f′ = 1 > 0 at its zero, and takes negative values. -/
theorem transversal_control : ¬ ∀ {f f' : ℝ → ℝ} {a b : ℝ},
    (∀ x ∈ Icc a b, HasDerivWithinAt f (f' x) (Icc a b) x) → 0 < f b →
    (∀ x ∈ Icc a b, f x = 0 → 0 < f' x) → ∀ x ∈ Icc a b, 0 < f x := by
  intro h
  have := h (f := fun x => x - 1 / 2) (f' := fun _ => 1) (a := 0) (b := 1)
    (fun x _ => ((hasDerivWithinAt_id x _).sub_const (1 / 2)).congr_deriv (by simp)) (by norm_num)
    (fun _ _ _ => one_pos) 0 ⟨le_rfl, zero_le_one⟩
  norm_num at this

/-- Control: q(a) > 0 cannot be weakened to q(a) ≥ 0 in `q_pos`: q = x − 1 solves x q′ = (n − 1 + q)(P − q) with
n = 2 and P = x > 0 on [1, 2], and q(1) = 0. -/
theorem q_pos_control : ¬ ∀ {n a b : ℝ} {q P : ℝ → ℝ}, 1 < n → 0 < a →
    (∀ x ∈ Icc a b, HasDerivWithinAt q ((n - 1 + q x) * (P x - q x) / x) (Icc a b) x) →
    (∀ x ∈ Icc a b, 0 < P x) → 0 ≤ q a → ∀ x ∈ Icc a b, 0 < q x := by
  intro h
  have := h (n := 2) (a := 1) (b := 2) (q := fun x => x - 1) (P := fun x => x) (by norm_num) one_pos
    (fun x hx => by
      have hx0 : x ≠ 0 := by linarith [hx.1]
      refine ((hasDerivWithinAt_id x _).sub_const 1).congr_deriv ?_
      field_simp
      ring)
    (fun x hx => by linarith [hx.1]) (by norm_num) 1 ⟨le_rfl, by norm_num⟩
  norm_num at this

/-- Control: without (S4), ψ need not tend to 0: χ = 1/2 is in the cone on (1, 3/2] and ψ = 1/2. -/
theorem psi_tendsto_control : ¬ ∀ {χ : ℝ → ℝ} {b : ℝ}, 1 < b → (∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1) →
    Tendsto (fun y => 1 - χ y) (𝓝[>] 1) (𝓝 0) := by
  intro h
  have := h (χ := fun _ => 1 / 2) (b := 3 / 2) (by norm_num)
    (fun y hy => ⟨by norm_num, by linarith [hy.2]⟩)
  have h2 : Tendsto (fun _ : ℝ => (1 : ℝ) - 1 / 2) (𝓝[>] (1 : ℝ)) (𝓝 ((1 : ℝ) - 1 / 2)) := tendsto_const_nhds
  have := tendsto_nhds_unique this h2
  norm_num at this

end

end DSS.EchoFreeCone
