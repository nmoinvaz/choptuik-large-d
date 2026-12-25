import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.LinearAlgebra.FiniteDimensional.Basic
import Mathlib.Analysis.RCLike.Basic
import Mathlib.Analysis.Normed.Operator.NormedSpace
import Mathlib.Analysis.Normed.Module.Convex
import Mathlib.Analysis.Calculus.Deriv.AffineMap
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Lemma 2 of proof/A_all.md §3 in a Banach space (proof/FORMAL.md row 52; #1329)

`E` is a complete normed space over `𝕜 = ℝ` or `ℂ`. `F` is differentiable on the closed ball of radius `r` at `x₀`
and `X` is a bounded operator of the form identity plus finite rank (`IdPlusFinRank`: `X − 1` has finite-dimensional
range). With

* `‖X F(x₀)‖ ≤ R`,
* `‖1 − X F′(x₀)‖ ≤ Z`,
* `‖X (F′(x) − F′(x₀))‖ ≤ C ‖x − x₀‖` on the ball,

`R + (Z − 1) r + C r²/2 < 0` and `Z + C r < 1` give exactly one zero of `F` in the ball (`lemma2`).

The proof is the note's. `G(x) = x − X F(x)` has `G′ = 1 − X F′`, so `‖G′(x)‖ ≤ Z + C‖x − x₀‖`. The mean value
inequality along the segment from `x₀` (the boundary form `image_norm_le_of_norm_deriv_right_le_deriv_boundary`) gives
`‖G x − x₀‖ ≤ R + Z ρ + C ρ²/2` for `ρ = ‖x − x₀‖ ≤ r`, which is `< r` by the first inequality, so `G` maps the ball
into itself. It contracts the ball by `Z + C r < 1` (`Convex.norm_image_sub_le_of_norm_hasFDerivWithin_le`), and Banach's
theorem gives its fixed point. Fixed points of `G` are the zeros of `F` once `X` is injective, and that is where the
finite rank is used (`injective_of_close`): `‖1 − X F′(x₀)‖ < 1`, so `X F′(x₀)` is a unit (Neumann series,
`Units.oneSub`) and `X` is onto; an onto `1 + K` with `K` of finite rank is one-to-one, because `ker X ⊆ range K =: W`,
`X` maps `W` into itself, and an onto map of `W` is onto `W` (`v = X v − K v ∈ W` for `X v ∈ W`) and so one-to-one by
finite dimension.

The note states the third bound for the second derivative, `‖X F″(x)(h, k)‖ ≤ C ‖h‖ ‖k‖`; `lemma2` takes the first-order
form `‖X (F′(x) − F′(x₀))‖ ≤ C ‖x − x₀‖` that the proof uses, and `curv_of_second` (the mean value inequality for
`x ↦ X ∘ F′(x)`) gives it from the second-derivative form, so `lemma2_second` is the lemma as the note states it.

`lemma2_real` is the reality statement: a conjugate-linear isometry `σ` that commutes with `F` and fixes `x₀` fixes the
zero. It needs neither `σ² = 1` nor that `σ` commutes with `X`: `σ z` is a zero in the ball, so it is `z`.

No numbers are in this file. What stands for the stored enclosures (the bounds `R`, `Z`, `C` on the ball) is a hypothesis
of each theorem, named as in the note; `NKBox.lean` makes it uniform in a parameter, and `NKNumbers.lean` checks the two
inequalities on the stored values.
-/

namespace DSS.NKCert

open Metric Set Filter Topology

section Operators

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

/-- `X` is the identity plus a finite-rank operator: `X − 1` has finite-dimensional range. -/
def IdPlusFinRank (X : E →L[𝕜] E) : Prop :=
  FiniteDimensional 𝕜 (LinearMap.range ((X - ContinuousLinearMap.id 𝕜 E : E →L[𝕜] E) : E →ₗ[𝕜] E))

/-- An onto operator that is the identity plus finite rank is one-to-one. -/
theorem injective_of_surjective {X : E →L[𝕜] E} (hX : IdPlusFinRank X) (hs : Function.Surjective X) :
    Function.Injective X := by
  classical
  set K : E →L[𝕜] E := X - ContinuousLinearMap.id 𝕜 E with hK
  set W : Submodule 𝕜 E := LinearMap.range (K : E →ₗ[𝕜] E) with hW
  have : FiniteDimensional 𝕜 W := hX
  have hXx : ∀ v, X v = v + K v := fun v => by simp [K]
  have hKW : ∀ v, K v ∈ W := fun v => ⟨v, rfl⟩
  have hmaps : ∀ w ∈ W, (X : E →ₗ[𝕜] E) w ∈ W := fun w hw => by
    rw [ContinuousLinearMap.coe_coe, hXx]; exact W.add_mem hw (hKW w)
  let Xw : W →ₗ[𝕜] W := (X : E →ₗ[𝕜] E).restrict hmaps
  have hsurj : Function.Surjective Xw := by
    rintro ⟨w, hw⟩
    obtain ⟨v, hv⟩ := hs w
    have hvW : v ∈ W := by
      have : v = w - K v := by rw [← hv, hXx]; abel
      rw [this]; exact W.sub_mem hw (hKW v)
    exact ⟨⟨v, hvW⟩, Subtype.ext hv⟩
  have hinj : Function.Injective Xw := LinearMap.injective_iff_surjective.2 hsurj
  rw [← ContinuousLinearMap.coe_coe, ← LinearMap.ker_eq_bot (f := (X : E →ₗ[𝕜] E))]
  refine (Submodule.eq_bot_iff _).2 fun v hv => ?_
  have hv0 : X v = 0 := hv
  have hvW : v ∈ W := by
    have : v = -K v := by have := hXx v; rw [hv0] at this; exact eq_neg_of_add_eq_zero_left this.symm
    rw [this]; exact W.neg_mem (hKW v)
  have : Xw ⟨v, hvW⟩ = Xw 0 := Subtype.ext (by simp [Xw, hv0])
  simpa using congrArg Subtype.val (hinj this)

/-- `‖1 − X A‖ < 1` makes `X` onto (the Neumann series of `X A`). -/
theorem surjective_of_norm_lt [CompleteSpace E] {X A : E →L[𝕜] E}
    (h : ‖ContinuousLinearMap.id 𝕜 E - X ∘L A‖ < 1) : Function.Surjective X := by
  let u := Units.oneSub (ContinuousLinearMap.id 𝕜 E - X ∘L A) h
  have hu : (u : E →L[𝕜] E) = X ∘L A := by
    simp only [u, Units.val_oneSub]
    exact sub_sub_cancel _ _
  intro y
  refine ⟨A (((u⁻¹ : (E →L[𝕜] E)ˣ) : E →L[𝕜] E) y), ?_⟩
  have h1 : (u : E →L[𝕜] E) * ((u⁻¹ : (E →L[𝕜] E)ˣ) : E →L[𝕜] E) = 1 := u.mul_inv
  have h2 := congrArg (fun T : E →L[𝕜] E => T y) h1
  simpa [hu] using h2

/-- Where the finite rank is used: `X` is injective when `X A` is within 1 of the identity. -/
theorem injective_of_close [CompleteSpace E] {X A : E →L[𝕜] E} (hX : IdPlusFinRank X)
    (h : ‖ContinuousLinearMap.id 𝕜 E - X ∘L A‖ < 1) : Function.Injective X :=
  injective_of_surjective hX (surjective_of_norm_lt h)

end Operators

section Lemma2

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

/-- The stored enclosures of Lemma 2, as a hypothesis: `X` is the identity plus finite rank, `F` is differentiable on
the ball with derivative `F'`, `‖X F(x₀)‖ ≤ R`, `‖1 − X F′(x₀)‖ ≤ Z`, and `‖X (F′(x) − F′(x₀))‖ ≤ C ‖x − x₀‖` on the
ball. In the note these are the bounds of `nk_cert.py` and `nk_box.py` (R, Z, C of the tables). -/
structure Encl (F : E → E) (F' : E → E →L[𝕜] E) (X : E →L[𝕜] E) (x₀ : E) (R Z C r : ℝ) : Prop where
  idfin : IdPlusFinRank X
  diff : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F (F' x) (closedBall x₀ r) x
  res : ‖X (F x₀)‖ ≤ R
  contr : ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀‖ ≤ Z
  curv : ∀ x ∈ closedBall x₀ r, ‖X ∘L (F' x - F' x₀)‖ ≤ C * ‖x - x₀‖

/-- The two inequalities of Lemma 2 (with `0 < r`, `0 ≤ C`). -/
def Closes (R Z C r : ℝ) : Prop :=
  0 < r ∧ 0 ≤ C ∧ R + (Z - 1) * r + C * r ^ 2 / 2 < 0 ∧ Z + C * r < 1

/-- Newton's map `G x = x − X F(x)`. -/
def newton (X : E →L[𝕜] E) (F : E → E) (x : E) : E := x - X (F x)

variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}

theorem Encl.Z_nonneg (h : Encl F F' X x₀ R Z C r) : 0 ≤ Z := (norm_nonneg _).trans h.contr

theorem Encl.R_nonneg (h : Encl F F' X x₀ R Z C r) : 0 ≤ R := (norm_nonneg _).trans h.res

theorem Encl.hasFDerivWithinAt_newton (h : Encl F F' X x₀ R Z C r) {x : E} (hx : x ∈ closedBall x₀ r) :
    HasFDerivWithinAt (newton X F) (ContinuousLinearMap.id 𝕜 E - X ∘L F' x) (closedBall x₀ r) x := by
  have h1 : HasFDerivWithinAt (fun x => X (F x)) (X ∘L F' x) (closedBall x₀ r) x :=
    X.hasFDerivAt.comp_hasFDerivWithinAt x (h.diff x hx)
  exact (hasFDerivWithinAt_id x _).sub h1

theorem Encl.norm_newton' (h : Encl F F' X x₀ R Z C r) {x : E} (hx : x ∈ closedBall x₀ r) :
    ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x‖ ≤ Z + C * ‖x - x₀‖ := by
  have : ContinuousLinearMap.id 𝕜 E - X ∘L F' x =
      (ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀) - X ∘L (F' x - F' x₀) := by
    rw [ContinuousLinearMap.comp_sub]; abel
  rw [this]
  exact (norm_sub_le _ _).trans (add_le_add h.contr (h.curv x hx))

/-- `G` contracts the ball by `Z + C r`. -/
theorem Encl.lipschitz (h : Encl F F' X x₀ R Z C r) (hC : 0 ≤ C) {x y : E} (hx : x ∈ closedBall x₀ r)
    (hy : y ∈ closedBall x₀ r) : ‖newton X F y - newton X F x‖ ≤ (Z + C * r) * ‖y - x‖ := by
  let : NormedSpace ℝ E := NormedSpace.restrictScalars ℝ 𝕜 E
  refine (convex_closedBall x₀ r).norm_image_sub_le_of_norm_hasFDerivWithin_le (𝕜 := 𝕜)
    (fun z hz => h.hasFDerivWithinAt_newton hz) (fun z hz => ?_) hx hy
  refine (h.norm_newton' hz).trans ?_
  have : ‖z - x₀‖ ≤ r := by simpa [dist_eq_norm] using hz
  nlinarith

/-- The step from `x₀`: `‖G x − x₀‖ ≤ R + Z ρ + C ρ²/2` for `ρ = ‖x − x₀‖ ≤ r`. -/
theorem Encl.newton_self (h : Encl F F' X x₀ R Z C r) (hr : 0 < r) {x : E} (hx : x ∈ closedBall x₀ r) :
    ‖newton X F x - x₀‖ ≤ R + Z * ‖x - x₀‖ + C * ‖x - x₀‖ ^ 2 / 2 := by
  let : NormedSpace ℝ E := NormedSpace.restrictScalars ℝ 𝕜 E
  set ρ := ‖x - x₀‖ with hρ
  have hx₀ : x₀ ∈ closedBall x₀ r := mem_closedBall_self hr.le
  have segm : MapsTo (AffineMap.lineMap x₀ x : ℝ → E) (Icc 0 1) (closedBall x₀ r) :=
    (convex_closedBall x₀ r).mapsTo_lineMap hx₀ hx
  have hD : ∀ t ∈ Icc (0 : ℝ) 1, HasDerivWithinAt (fun t : ℝ => newton X F (AffineMap.lineMap x₀ x t) - newton X F x₀)
      ((ContinuousLinearMap.id 𝕜 E - X ∘L F' (AffineMap.lineMap x₀ x t)) (x - x₀)) (Icc 0 1) t := fun t ht => by
    have := ((h.hasFDerivWithinAt_newton (segm ht)).restrictScalars ℝ).comp_hasDerivWithinAt t
      (AffineMap.hasDerivWithinAt_lineMap (a := x₀) (b := x)) segm
    simpa using this.sub_const (newton X F x₀)
  have hnorm : ∀ t ∈ Icc (0 : ℝ) 1, ‖AffineMap.lineMap x₀ x t - x₀‖ = t * ρ := fun t ht => by
    rw [AffineMap.lineMap_apply, vsub_eq_sub, vadd_eq_add, add_sub_cancel_right, norm_smul,
      Real.norm_of_nonneg ht.1]
  have hB : ∀ t : ℝ, HasDerivAt (fun t : ℝ => Z * ρ * t + C * ρ ^ 2 / 2 * t ^ 2) (Z * ρ + C * ρ ^ 2 * t) t := by
    intro t
    have h1 := (hasDerivAt_id t).const_mul (Z * ρ)
    have h2 := (hasDerivAt_pow 2 t).const_mul (C * ρ ^ 2 / 2)
    exact (h1.add h2).congr_deriv (by simp; ring)
  have key := image_norm_le_of_norm_deriv_right_le_deriv_boundary
    (f := fun t : ℝ => newton X F (AffineMap.lineMap x₀ x t) - newton X F x₀)
    (f' := fun t => (ContinuousLinearMap.id 𝕜 E - X ∘L F' (AffineMap.lineMap x₀ x t)) (x - x₀))
    (a := 0) (b := 1)
    (fun t ht => (hD t ht).continuousWithinAt)
    (fun t ht => (hD t ⟨ht.1, ht.2.le⟩).mono_of_mem_nhdsWithin (Icc_mem_nhdsGE_of_mem ht))
    (by simp [AffineMap.lineMap_apply_zero]) hB
    (fun t ht => by
      have hts : AffineMap.lineMap x₀ x t ∈ closedBall x₀ r := segm ⟨ht.1, ht.2.le⟩
      calc _ ≤ ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' (AffineMap.lineMap x₀ x t)‖ * ‖x - x₀‖ :=
            ContinuousLinearMap.le_opNorm _ _
        _ ≤ (Z + C * (t * ρ)) * ρ := by
            gcongr
            rw [← hnorm t ⟨ht.1, ht.2.le⟩]; exact h.norm_newton' hts
        _ = Z * ρ + C * ρ ^ 2 * t := by ring)
    (x := 1) ⟨zero_le_one, le_rfl⟩
  have h1 : AffineMap.lineMap x₀ x (1 : ℝ) = x := AffineMap.lineMap_apply_one _ _
  simp only [h1] at key
  have h0 : ‖newton X F x₀ - x₀‖ ≤ R := by
    simpa [newton] using h.res
  calc ‖newton X F x - x₀‖ = ‖(newton X F x - newton X F x₀) + (newton X F x₀ - x₀)‖ := by congr 1; abel
    _ ≤ ‖newton X F x - newton X F x₀‖ + ‖newton X F x₀ - x₀‖ := norm_add_le _ _
    _ ≤ (Z * ρ * 1 + C * ρ ^ 2 / 2 * 1 ^ 2) + R := add_le_add key h0
    _ = R + Z * ρ + C * ρ ^ 2 / 2 := by ring

theorem Encl.maps (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {x : E} (hx : x ∈ closedBall x₀ r) :
    newton X F x ∈ closedBall x₀ r := by
  obtain ⟨hr, hC, h₁, h₂⟩ := hc
  have hρ : ‖x - x₀‖ ≤ r := by simpa [dist_eq_norm] using hx
  have h0 : 0 ≤ ‖x - x₀‖ := norm_nonneg _
  have hZ := h.Z_nonneg
  have := h.newton_self hr hx
  rw [mem_closedBall, dist_eq_norm]
  nlinarith [mul_nonneg hC h0, mul_nonneg hC (sub_nonneg.2 hρ), mul_nonneg h0 (sub_nonneg.2 hρ)]

theorem Encl.fixed_unique (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {x y : E}
    (hx : x ∈ closedBall x₀ r) (hy : y ∈ closedBall x₀ r) (hxf : newton X F x = x) (hyf : newton X F y = y) :
    x = y := by
  have hC := hc.2.1
  have := h.lipschitz hC hx hy
  rw [hxf, hyf] at this
  have hlt := hc.2.2.2
  have hn : 0 ≤ ‖y - x‖ := norm_nonneg _
  have : ‖y - x‖ = 0 := by nlinarith
  exact (sub_eq_zero.1 (norm_eq_zero.1 this)).symm

variable [CompleteSpace E]

theorem Encl.exists_fixed (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) :
    ∃ x ∈ closedBall x₀ r, newton X F x = x := by
  have hr := hc.1
  have hC := hc.2.1
  have hZ := h.Z_nonneg
  have : Nonempty (closedBall x₀ r) := ⟨⟨x₀, mem_closedBall_self hr.le⟩⟩
  have : CompleteSpace (closedBall x₀ r) := isClosed_closedBall.completeSpace_coe
  have hK0 : 0 ≤ Z + C * r := by positivity
  let g : closedBall x₀ r → closedBall x₀ r := fun x => ⟨newton X F x, h.maps hc x.2⟩
  have hg : ContractingWith (Z + C * r).toNNReal g := by
    refine ⟨?_, LipschitzWith.of_dist_le_mul fun x y => ?_⟩
    · rw [← NNReal.coe_lt_coe, Real.coe_toNNReal _ hK0]; simpa using hc.2.2.2
    · rw [Real.coe_toNNReal _ hK0, Subtype.dist_eq, Subtype.dist_eq, dist_eq_norm, dist_eq_norm]
      exact h.lipschitz hC y.2 x.2
  let p : closedBall x₀ r := ContractingWith.fixedPoint g hg
  refine ⟨p, p.2, ?_⟩
  have := ContractingWith.fixedPoint_isFixedPt (f := g) hg
  exact congrArg Subtype.val this

theorem Encl.injective (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) : Function.Injective X := by
  have hr := hc.1
  have hC := hc.2.1
  refine injective_of_close h.idfin (A := F' x₀) (lt_of_le_of_lt h.contr ?_)
  nlinarith [h.Z_nonneg, mul_nonneg hC hr.le, hc.2.2.2]

theorem Encl.fixed_iff_zero (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {x : E} :
    newton X F x = x ↔ F x = 0 := by
  constructor
  · intro hx
    have : X (F x) = 0 := by simpa [newton] using hx
    exact h.injective hc (by simpa using this)
  · intro hx; simp [newton, hx]

/-- **Lemma 2** (proof/A_all.md §3). -/
theorem lemma2 (hX : IdPlusFinRank X) (hr : 0 < r) (hC : 0 ≤ C)
    (hF : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F (F' x) (closedBall x₀ r) x)
    (hR : ‖X (F x₀)‖ ≤ R) (hZ : ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀‖ ≤ Z)
    (hCb : ∀ x ∈ closedBall x₀ r, ‖X ∘L (F' x - F' x₀)‖ ≤ C * ‖x - x₀‖)
    (h₁ : R + (Z - 1) * r + C * r ^ 2 / 2 < 0) (h₂ : Z + C * r < 1) :
    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 := by
  have h : Encl F F' X x₀ R Z C r := ⟨hX, hF, hR, hZ, hCb⟩
  have hc : Closes R Z C r := ⟨hr, hC, h₁, h₂⟩
  obtain ⟨x, hx, hxf⟩ := h.exists_fixed hc
  refine ⟨x, ⟨hx, (h.fixed_iff_zero hc).1 hxf⟩, fun y ⟨hy, hyz⟩ => ?_⟩
  exact h.fixed_unique hc hy hx ((h.fixed_iff_zero hc).2 hyz) hxf

/-- **Reality.** A conjugate-linear isometry `σ` with `F ∘ σ = σ ∘ F` and `σ x₀ = x₀` fixes the zero of `lemma2`. -/
theorem lemma2_real (hX : IdPlusFinRank X) (hr : 0 < r) (hC : 0 ≤ C)
    (hF : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F (F' x) (closedBall x₀ r) x)
    (hR : ‖X (F x₀)‖ ≤ R) (hZ : ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀‖ ≤ Z)
    (hCb : ∀ x ∈ closedBall x₀ r, ‖X ∘L (F' x - F' x₀)‖ ≤ C * ‖x - x₀‖)
    (h₁ : R + (Z - 1) * r + C * r ^ 2 / 2 < 0) (h₂ : Z + C * r < 1)
    (σ : E →ₛₗ[starRingEnd 𝕜] E) (hσ : ∀ x, ‖σ x‖ = ‖x‖) (hσF : ∀ x, F (σ x) = σ (F x)) (hσx : σ x₀ = x₀) :
    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 ∧ σ x = x := by
  obtain ⟨z, ⟨hz, hzF⟩, huniq⟩ := lemma2 hX hr hC hF hR hZ hCb h₁ h₂
  have hσz : σ z = z := by
    refine huniq (σ z) ⟨?_, ?_⟩
    · rw [mem_closedBall, dist_eq_norm, ← hσx, ← map_sub, hσ]
      simpa [dist_eq_norm] using hz
    · rw [hσF, hzF, map_zero]
  refine ⟨z, ⟨hz, hzF, hσz⟩, fun y ⟨hy, hyF, _⟩ => huniq y ⟨hy, hyF⟩⟩

omit [CompleteSpace E] in
/-- The note's hypothesis on the second derivative gives the first-order one: if `F′` has derivative `F″` on the ball
and `‖X F″(x)(h, k)‖ ≤ C ‖h‖ ‖k‖` there, then `‖X (F′(x) − F′(x₀))‖ ≤ C ‖x − x₀‖` (mean value inequality for
`x ↦ X ∘ F′(x)`). -/
theorem curv_of_second {F'' : E → E →L[𝕜] E →L[𝕜] E} (hC0 : 0 ≤ C)
    (hF'' : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F' (F'' x) (closedBall x₀ r) x)
    (hC : ∀ x ∈ closedBall x₀ r, ∀ h k, ‖X (F'' x h k)‖ ≤ C * ‖h‖ * ‖k‖) :
    ∀ x ∈ closedBall x₀ r, ‖X ∘L (F' x - F' x₀)‖ ≤ C * ‖x - x₀‖ := by
  intro x hx
  let : NormedSpace ℝ E := NormedSpace.restrictScalars ℝ 𝕜 E
  have hΦ : ∀ y ∈ closedBall x₀ r, HasFDerivWithinAt (fun y => X ∘L F' y)
      ((ContinuousLinearMap.compL 𝕜 E E E X) ∘L F'' y) (closedBall x₀ r) y := fun y hy =>
    (ContinuousLinearMap.compL 𝕜 E E E X).hasFDerivAt.comp_hasFDerivWithinAt y (hF'' y hy)
  have hb : ∀ y ∈ closedBall x₀ r, ‖(ContinuousLinearMap.compL 𝕜 E E E X) ∘L F'' y‖ ≤ C := fun y hy => by
    refine ContinuousLinearMap.opNorm_le_bound _ hC0 fun h => ?_
    have : ‖(ContinuousLinearMap.compL 𝕜 E E E X) (F'' y h)‖ ≤ C * ‖h‖ :=
      ContinuousLinearMap.opNorm_le_bound _ (by positivity) fun k => by simpa [mul_assoc] using hC y hy h k
    simpa using this
  have := (convex_closedBall x₀ r).norm_image_sub_le_of_norm_hasFDerivWithin_le (𝕜 := 𝕜) hΦ hb
    (mem_closedBall_self (dist_nonneg.trans (mem_closedBall.1 hx))) hx
  simpa [ContinuousLinearMap.comp_sub] using this


/-- **Lemma 2 with the note's second-derivative hypothesis**: `‖X F″(x)(h, k)‖ ≤ C ‖h‖ ‖k‖` on the ball
(proof/A_all.md §3), where `F″` is the derivative of `F′` within the ball. -/
theorem lemma2_second {F'' : E → E →L[𝕜] E →L[𝕜] E} (hX : IdPlusFinRank X) (hr : 0 < r) (hC : 0 ≤ C)
    (hF : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F (F' x) (closedBall x₀ r) x)
    (hF'' : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F' (F'' x) (closedBall x₀ r) x)
    (hR : ‖X (F x₀)‖ ≤ R) (hZ : ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀‖ ≤ Z)
    (hCb : ∀ x ∈ closedBall x₀ r, ∀ h k, ‖X (F'' x h k)‖ ≤ C * ‖h‖ * ‖k‖)
    (h₁ : R + (Z - 1) * r + C * r ^ 2 / 2 < 0) (h₂ : Z + C * r < 1) :
    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 :=
  lemma2 hX hr hC hF hR hZ (curv_of_second hC hF'' hCb) h₁ h₂

end Lemma2

end DSS.NKCert
