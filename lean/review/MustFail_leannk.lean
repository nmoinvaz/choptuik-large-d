import DSS.NKCert
import DSS.NKBox
import DSS.NKNumbers
import DSS.NKStored
import DSS.NKCertificate
import DSS.NKWeighted

/-!
#1329: 68 mutated statements under the proof scripts of the true ones in `DSS/NKCert.lean`, `NKBox.lean`,
`NKNumbers.lean`, `NKStored.lean`, `NKCertificate.lean` and `NKWeighted.lean` (proof/FORMAL.md rows 52 to 54). This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leannk.lean     -- exit 1, with 82 errors

It shows that those proof scripts do not close a false goal. Each `wrong_x` is `x` with one change to its statement (a
hypothesis dropped or weakened, a constant or an inequality changed, a conclusion strengthened), made by
`review/make_mustfail_leannk.py` from the sources; the stored numbers and joins are broken by a larger Z, R, C or r or a
larger distance, and each control of `NKStored.lean` is asserted true instead of false.
-/

namespace DSS.NKCert

open Metric Set Filter Topology

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

theorem wrong_injective_of_surjective {X : E →L[𝕜] E} (hX : True) (hs : Function.Surjective X) :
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

theorem wrong_surjective_of_norm_lt [CompleteSpace E] {X A : E →L[𝕜] E}
    (h : ‖ContinuousLinearMap.id 𝕜 E - X ∘L A‖ < 2) : Function.Surjective X := by
  let u := Units.oneSub (ContinuousLinearMap.id 𝕜 E - X ∘L A) h
  have hu : (u : E →L[𝕜] E) = X ∘L A := by
    simp only [u, Units.val_oneSub]
    exact sub_sub_cancel _ _
  intro y
  refine ⟨A (((u⁻¹ : (E →L[𝕜] E)ˣ) : E →L[𝕜] E) y), ?_⟩
  have h1 : (u : E →L[𝕜] E) * ((u⁻¹ : (E →L[𝕜] E)ˣ) : E →L[𝕜] E) = 1 := u.mul_inv
  have h2 := congrArg (fun T : E →L[𝕜] E => T y) h1
  simpa [hu] using h2

theorem wrong_injective_of_close [CompleteSpace E] {X A : E →L[𝕜] E} (hX : IdPlusFinRank X)
    (h : ‖ContinuousLinearMap.id 𝕜 E - X ∘L A‖ < 2) : Function.Injective X :=
  injective_of_surjective hX (surjective_of_norm_lt h)

end

end DSS.NKCert

namespace DSS.NKCert

open Metric Set Filter Topology

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}

theorem Encl.wrong_Z_nonneg (h : Encl F F' X x₀ R Z C r) : 0 < Z := (norm_nonneg _).trans h.contr

theorem Encl.wrong_R_nonneg (h : Encl F F' X x₀ R Z C r) : 0 < R := (norm_nonneg _).trans h.res

theorem Encl.wrong_hasFDerivWithinAt_newton (h : Encl F F' X x₀ R Z C r) {x : E} (hx : x ∈ closedBall x₀ r) :
    HasFDerivWithinAt (newton X F) (ContinuousLinearMap.id 𝕜 E + X ∘L F' x) (closedBall x₀ r) x := by
  have h1 : HasFDerivWithinAt (fun x => X (F x)) (X ∘L F' x) (closedBall x₀ r) x :=
    X.hasFDerivAt.comp_hasFDerivWithinAt x (h.diff x hx)
  exact (hasFDerivWithinAt_id x _).sub h1

theorem Encl.wrong_norm_newton' (h : Encl F F' X x₀ R Z C r) {x : E} (hx : x ∈ closedBall x₀ r) :
    ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x‖ ≤ Z + C * ‖x - x₀‖ / 2 := by
  have : ContinuousLinearMap.id 𝕜 E - X ∘L F' x =
      (ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀) - X ∘L (F' x - F' x₀) := by
    rw [ContinuousLinearMap.comp_sub]; abel
  rw [this]
  exact (norm_sub_le _ _).trans (add_le_add h.contr (h.curv x hx))

theorem Encl.wrong_lipschitz (h : Encl F F' X x₀ R Z C r) (hC : 0 ≤ C) {x y : E} (hx : x ∈ closedBall x₀ r)
    (hy : y ∈ closedBall x₀ r) : ‖newton X F y - newton X F x‖ ≤ Z * ‖y - x‖ := by
  let : NormedSpace ℝ E := NormedSpace.restrictScalars ℝ 𝕜 E
  refine (convex_closedBall x₀ r).norm_image_sub_le_of_norm_hasFDerivWithin_le (𝕜 := 𝕜)
    (fun z hz => h.hasFDerivWithinAt_newton hz) (fun z hz => ?_) hx hy
  refine (h.norm_newton' hz).trans ?_
  have : ‖z - x₀‖ ≤ r := by simpa [dist_eq_norm] using hz
  nlinarith

theorem Encl.wrong_newton_self (h : Encl F F' X x₀ R Z C r) (hr : 0 < r) {x : E} (hx : x ∈ closedBall x₀ r) :
    ‖newton X F x - x₀‖ ≤ R + Z * ‖x - x₀‖ + C * ‖x - x₀‖ ^ 2 / 4 := by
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

theorem Encl.wrong_maps (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {x : E} (hx : x ∈ closedBall x₀ r) :
    newton X F x ∈ closedBall x₀ (r / 2) := by
  obtain ⟨hr, hC, h₁, h₂⟩ := hc
  have hρ : ‖x - x₀‖ ≤ r := by simpa [dist_eq_norm] using hx
  have h0 : 0 ≤ ‖x - x₀‖ := norm_nonneg _
  have hZ := h.Z_nonneg
  have := h.newton_self hr hx
  rw [mem_closedBall, dist_eq_norm]
  nlinarith [mul_nonneg hC h0, mul_nonneg hC (sub_nonneg.2 hρ), mul_nonneg h0 (sub_nonneg.2 hρ)]

theorem Encl.wrong_fixed_unique (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {x y : E}
    (hx : x ∈ closedBall x₀ r) (hy : y ∈ closedBall x₀ r) (hxf : newton X F x = x) (hyf : newton X F y = y) :
    x = x₀ := by
  have hC := hc.2.1
  have := h.lipschitz hC hx hy
  rw [hxf, hyf] at this
  have hlt := hc.2.2.2
  have hn : 0 ≤ ‖y - x‖ := norm_nonneg _
  have : ‖y - x‖ = 0 := by nlinarith
  exact (sub_eq_zero.1 (norm_eq_zero.1 this)).symm

theorem wrong_curv_of_second {F'' : E → E →L[𝕜] E →L[𝕜] E} (hC0 : True)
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

end

end DSS.NKCert

namespace DSS.NKCert

open Metric Set Filter Topology

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}

variable [CompleteSpace E]

theorem Encl.wrong_exists_fixed (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) :
    ∃ x ∈ closedBall x₀ r, newton X F x = x₀ := by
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

theorem Encl.wrong_injective (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) : Function.Injective (X - ContinuousLinearMap.id 𝕜 E) := by
  have hr := hc.1
  have hC := hc.2.1
  refine injective_of_close h.idfin (A := F' x₀) (lt_of_le_of_lt h.contr ?_)
  nlinarith [h.Z_nonneg, mul_nonneg hC hr.le, hc.2.2.2]

theorem Encl.wrong_fixed_iff_zero (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {x : E} :
    newton X F x = x ↔ F x = x := by
  constructor
  · intro hx
    have : X (F x) = 0 := by simpa [newton] using hx
    exact h.injective hc (by simpa using this)
  · intro hx; simp [newton, hx]

theorem wrong_lemma2 (hX : IdPlusFinRank X) (hr : 0 < r) (hC : 0 ≤ C)
    (hF : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F (F' x) (closedBall x₀ r) x)
    (hR : ‖X (F x₀)‖ ≤ R) (hZ : ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀‖ ≤ Z)
    (hCb : ∀ x ∈ closedBall x₀ r, ‖X ∘L (F' x - F' x₀)‖ ≤ C * ‖x - x₀‖)
    (h₁ : R + (Z - 1) * r + C * r ^ 2 / 2 < 0) (h₂ : Z + C * r < 2) :
    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 := by
  have h : Encl F F' X x₀ R Z C r := ⟨hX, hF, hR, hZ, hCb⟩
  have hc : Closes R Z C r := ⟨hr, hC, h₁, h₂⟩
  obtain ⟨x, hx, hxf⟩ := h.exists_fixed hc
  refine ⟨x, ⟨hx, (h.fixed_iff_zero hc).1 hxf⟩, fun y ⟨hy, hyz⟩ => ?_⟩
  exact h.fixed_unique hc hy hx ((h.fixed_iff_zero hc).2 hyz) hxf

theorem wrong_lemma2_real (hX : IdPlusFinRank X) (hr : 0 < r) (hC : 0 ≤ C)
    (hF : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F (F' x) (closedBall x₀ r) x)
    (hR : ‖X (F x₀)‖ ≤ R) (hZ : ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀‖ ≤ Z)
    (hCb : ∀ x ∈ closedBall x₀ r, ‖X ∘L (F' x - F' x₀)‖ ≤ C * ‖x - x₀‖)
    (h₁ : R + (Z - 1) * r + C * r ^ 2 / 2 < 0) (h₂ : Z + C * r < 1)
    (σ : E →ₛₗ[starRingEnd 𝕜] E) (hσ : ∀ x, ‖σ x‖ = 2 * ‖x‖) (hσF : ∀ x, F (σ x) = σ (F x)) (hσx : σ x₀ = x₀) :
    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 ∧ σ x = x := by
  obtain ⟨z, ⟨hz, hzF⟩, huniq⟩ := lemma2 hX hr hC hF hR hZ hCb h₁ h₂
  have hσz : σ z = z := by
    refine huniq (σ z) ⟨?_, ?_⟩
    · rw [mem_closedBall, dist_eq_norm, ← hσx, ← map_sub, hσ]
      simpa [dist_eq_norm] using hz
    · rw [hσF, hzF, map_zero]
  refine ⟨z, ⟨hz, hzF, hσz⟩, fun y ⟨hy, hyF, _⟩ => huniq y ⟨hy, hyF⟩⟩

theorem wrong_lemma2_second {F'' : E → E →L[𝕜] E →L[𝕜] E} (hX : IdPlusFinRank X) (hr : 0 < r) (hC : 0 ≤ C)
    (hF : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F (F' x) (closedBall x₀ r) x)
    (hF'' : ∀ x ∈ closedBall x₀ r, HasFDerivWithinAt F' (F'' x) (closedBall x₀ r) x)
    (hR : ‖X (F x₀)‖ ≤ R) (hZ : ‖ContinuousLinearMap.id 𝕜 E - X ∘L F' x₀‖ ≤ Z)
    (hCb : ∀ x ∈ closedBall x₀ r, ∀ h k, ‖X (F'' x h k)‖ ≤ C * ‖h‖ * ‖k‖)
    (h₁ : R + (Z - 1) * r + C * r ^ 2 / 2 < 0) (h₂ : Z + C * r < 2) :
    ∃! x, x ∈ closedBall x₀ r ∧ F x = 0 :=
  lemma2 hX hr hC hF hR hZ (curv_of_second hC hF'' hCb) h₁ h₂

end

end DSS.NKCert

namespace DSS.NKBox

open Metric Set Filter Topology
open DSS.NKCert

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}

theorem wrong_margin_pos (hc : Closes R Z C r) : 0 < 1 - Z - 2 * C * r := by
  obtain ⟨hr, hC, h₁, h₂⟩ := hc
  nlinarith [mul_nonneg hC hr.le]

theorem wrong_R_lt (hc : Closes R Z C r) : R < (1 - Z - C * r) * r := by
  obtain ⟨hr, hC, h₁, h₂⟩ := hc
  nlinarith

theorem UniqueZero.wrong_eq {z z' : E} (hz : UniqueZero F x₀ r z) (hz' : z' ∈ closedBall x₀ r) (h0 : F z' = 0) :
    z' = x₀ := hz.2.2 z' hz' h0

theorem UniqueZero.wrong_fixed_of_sym {z : E} (hz : UniqueZero F x₀ r z) (σ : E →ₛₗ[starRingEnd 𝕜] E)
    (hσ : ∀ x, ‖σ x‖ = ‖x‖) (hσF : ∀ x, F (σ x) = σ (F x)) (hσx : σ x₀ = 0) : σ z = z := by
  refine hz.eq ?_ ?_
  · rw [mem_closedBall, dist_eq_norm, ← hσx, ← map_sub, hσ, ← dist_eq_norm, ← mem_closedBall]
    exact hz.1
  · rw [hσF, hz.2.1, map_zero]

end

end DSS.NKBox

namespace DSS.NKCert

open Metric Set Filter Topology
open DSS.NKBox

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}

theorem Encl.wrong_zero_norm_le (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {z : E}
    (hz : z ∈ closedBall x₀ r) (hz0 : F z = 0) : ‖z - x₀‖ * (1 - Z - C * r / 2) ≤ R / 2 := by
  have hr := hc.1
  have hC := hc.2.1
  have hfix : newton X F z = z := by simp [newton, hz0]
  have hρ : ‖z - x₀‖ ≤ r := by simpa [dist_eq_norm] using hz
  have h0 : 0 ≤ ‖z - x₀‖ := norm_nonneg _
  have := h.newton_self hr hz
  rw [hfix] at this
  nlinarith [mul_nonneg hC h0, mul_nonneg h0 (sub_nonneg.2 hρ), mul_nonneg hC (mul_nonneg h0 (sub_nonneg.2 hρ))]

end

end DSS.NKCert

namespace DSS.NKCert

open Metric Set Filter Topology
open DSS.NKBox

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E} {R Z C r : ℝ}

variable [CompleteSpace E]

theorem Encl.wrong_dist_le [CompleteSpace E] (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) {z z' : E}
    (hz : z ∈ closedBall x₀ r) (hz' : z' ∈ closedBall x₀ r) (hz'0 : F z' = 0) :
    (1 - (Z + C * r) / 2) * ‖z' - z‖ ≤ ‖X (F z)‖ := by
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

theorem Encl.wrong_existsUnique [CompleteSpace E] (h : Encl F F' X x₀ R Z C r) (hc : Closes R Z C r) :
    ∃ z, UniqueZero F x₀ (r / 2) z := by
  obtain ⟨z, ⟨hz, hz0⟩, hu⟩ := lemma2 h.idfin hc.1 hc.2.1 h.diff h.res h.contr h.curv hc.2.2.1 hc.2.2.2
  exact ⟨z, hz, hz0, fun y hy hy0 => hu y ⟨hy, hy0⟩⟩

end

end DSS.NKCert

namespace DSS.NKBox

open Metric Set Filter Topology
open DSS.NKCert

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable [CompleteSpace E]

variable {α : Type*} [TopologicalSpace α]

variable {F : α → E → E} {P : Set α} {x₀ : α → E} {X : α → E →L[𝕜] E} {F' : α → E → E →L[𝕜] E} {R Z C r : ℝ}

theorem wrong_box_existsUnique (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r) :
    ∀ e, ∃! x, x ∈ closedBall (x₀ e) r ∧ F e x = 0 := fun e he => by
  obtain ⟨z, hz, hz0, hu⟩ := (hB e he).existsUnique hc
  exact ⟨z, ⟨hz, hz0⟩, fun y hy => hu y hy.1 hy.2⟩

theorem wrong_box_branch (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : True) (hX : ContinuousOn X P) (hF : ∀ x, ContinuousOn (fun e => F e x) P) :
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

theorem wrong_box_branch_of_jointly_continuous (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P)
    (hJ : True) :
    ∃ z : α → E, IsBranch F P x₀ r z ∧ ContinuousOn z P :=
  box_branch hB hc hx₀ hX fun _x =>
    hJ.comp (continuousOn_id.prodMk continuousOn_const) fun _e he => ⟨he, mem_univ _⟩

theorem wrong_box_branch_connected (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P) (hF : ∀ x, ContinuousOn (fun e => F e x) P)
    (hP : True) :
    ∃ z : α → E, IsBranch F P x₀ r z ∧ ContinuousOn z P ∧ IsPreconnected (z '' P) := by
  obtain ⟨z, hz, hzc⟩ := box_branch hB hc hx₀ hX hF
  exact ⟨z, hz, hzc, hP.image z hzc⟩

theorem IsBranch.wrong_fixed_of_sym {z : α → E} (hz : IsBranch F P x₀ r z) (σ : E →ₛₗ[starRingEnd 𝕜] E)
    (hσ : ∀ x, ‖σ x‖ = 2 * ‖x‖) (hσF : ∀ e x, F e (σ x) = σ (F e x)) (hσx : ∀ e ∈ P, σ (x₀ e) = x₀ e) :
    ∀ e ∈ P, σ (z e) = z e := fun e he => (hz e he).fixed_of_sym σ hσ (hσF e) (hσx e he)

end

end DSS.NKBox

namespace DSS.NKBox

open Metric Set Filter Topology
open DSS.NKCert

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable {α : Type*} [TopologicalSpace α]

theorem wrong_paste {P₁ P₂ : Set α} {z₁ z₂ : α → E} (hP₁ : True) (hP₂ : IsClosed P₂)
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

theorem wrong_paste_Icc {a b c : ℝ} (hab : a ≤ b) (hbc : b ≤ c) {z₁ z₂ : ℝ → E}
    (h₁ : ContinuousOn z₁ (Icc a b)) (h₂ : ContinuousOn z₂ (Icc b c)) (hb : True) :
    ∃ z : ℝ → E, ContinuousOn z (Icc a c) ∧ (∀ e ∈ Icc a b, z e = z₁ e) ∧ ∀ e ∈ Icc b c, z e = z₂ e := by
  obtain ⟨z, hz, hz1, hz2⟩ := paste (isClosed_Icc : IsClosed (Icc a b)) (isClosed_Icc : IsClosed (Icc b c)) h₁ h₂
    (fun e he => by rw [Icc_inter_Icc_eq_singleton hab hbc] at he; rw [he]; exact hb)
  exact ⟨z, by rwa [Icc_union_Icc_eq_Icc hab hbc] at hz, hz1, hz2⟩

theorem wrong_subset_of_dist {x₁ x₂ : E} {r₁ r₂ : ℝ} (h : dist x₁ x₂ ≤ r₂) :
    closedBall x₁ r₁ ⊆ closedBall x₂ r₂ :=
  closedBall_subset_closedBall' (by linarith)

theorem UniqueZero.wrong_eq_of_subset {F : E → E} {x₁ x₂ : E} {r₁ r₂ : ℝ} {z₁ z₂ : E}
    (h₁ : UniqueZero F x₁ r₁ z₁) (h₂ : UniqueZero F x₂ r₂ z₂) (hsub : closedBall x₂ r₂ ⊆ closedBall x₁ r₁) :
    z₁ = z₂ := h₂.2.2 z₁ (hsub h₁.1) h₁.2.1

theorem UniqueZero.wrong_eq_of_subset_or {F : E → E} {x₁ x₂ : E} {r₁ r₂ : ℝ} {z₁ z₂ : E}
    (h₁ : UniqueZero F x₁ r₁ z₁) (h₂ : UniqueZero F x₂ r₂ z₂)
    (hsub : closedBall x₁ r₁ ⊆ closedBall x₂ r₂ ∨ closedBall x₂ r₂ ⊆ closedBall x₁ r₁) : z₁ = x₁ :=
  hsub.elim (h₁.eq_of_subset h₂) fun h => (h₂.eq_of_subset h₁ h).symm

end

end DSS.NKBox

namespace DSS.NKBox

open Metric Set Filter Topology
open DSS.NKCert

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable {α : Type*} [TopologicalSpace α]

variable {F : α → E → E} {P₁ P₂ : Set α} {x₁ x₂ : α → E} {X₁ X₂ : α → E →L[𝕜] E}
  {F₁ F₂ : α → E → E →L[𝕜] E} {R₁ Z₁ C₁ r₁ R₂ Z₂ C₂ r₂ : ℝ}

theorem wrong_box_glue [CompleteSpace E] (hP₁ : IsClosed P₁) (hP₂ : IsClosed P₂)
    (hB₁ : BoxEncl F P₁ x₁ X₁ F₁ R₁ Z₁ C₁ r₁) (hc₁ : Closes R₁ Z₁ C₁ r₁)
    (hB₂ : BoxEncl F P₂ x₂ X₂ F₂ R₂ Z₂ C₂ r₂) (hc₂ : Closes R₂ Z₂ C₂ r₂)
    (hx₁ : ContinuousOn x₁ P₁) (hX₁ : ContinuousOn X₁ P₁) (hF₁ : ∀ x, ContinuousOn (fun e => F e x) P₁)
    (hx₂ : ContinuousOn x₂ P₂) (hX₂ : ContinuousOn X₂ P₂) (hF₂ : ∀ x, ContinuousOn (fun e => F e x) P₂)
    (hjoin : True) :
    ∃ z : α → E, ContinuousOn z (P₁ ∪ P₂) ∧ IsBranch F P₁ x₁ r₁ z ∧ IsBranch F P₂ x₂ r₂ z := by
  obtain ⟨z₁, hz₁, hc₁'⟩ := box_branch hB₁ hc₁ hx₁ hX₁ hF₁
  obtain ⟨z₂, hz₂, hc₂'⟩ := box_branch hB₂ hc₂ hx₂ hX₂ hF₂
  obtain ⟨z, hz, hzP₁, hzP₂⟩ := paste hP₁ hP₂ hc₁' hc₂'
    (fun e he => (hz₁ e he.1).eq_of_subset_or (hz₂ e he.2) (hjoin e he))
  refine ⟨z, hz, fun e he => ?_, fun e he => ?_⟩
  · rw [hzP₁ e he]; exact hz₁ e he
  · rw [hzP₂ e he]; exact hz₂ e he

end

end DSS.NKBox

namespace DSS.NKNumbers

open DSS.NKCert

noncomputable section

theorem Nums.wrong_check_iff (n : Nums) : n.check ↔ Closes (n.R : ℝ) n.Z n.C (n.r + 1) := by
  unfold Nums.check Closes
  constructor
  · rintro ⟨h1, h2, h3, h4⟩
    exact ⟨by exact_mod_cast h1, by exact_mod_cast h2, by exact_mod_cast h3, by exact_mod_cast h4⟩
  · rintro ⟨h1, h2, h3, h4⟩
    exact ⟨by exact_mod_cast h1, by exact_mod_cast h2, by exact_mod_cast h3, by exact_mod_cast h4⟩

end

end DSS.NKNumbers

namespace DSS.NKCertificate

open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored

noncomputable section

variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E]

variable [CompleteSpace E]

theorem wrong_joined_nested {x₁ x₂ : E} {r₁ r₂ δ : ℚ} (h : Joined r₁ r₂ δ) (hd : dist x₁ x₂ ≤ δ + 1) :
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

theorem wrong_certificate (F : ℝ → E → E) (d₁ d₂ d₃ d₄ : BoxData 𝕜 E)
    (h₁ : d₁.Encl F (Icc 0 (1 / 2000)) box1) (h₂ : d₂.Encl F (Icc (1 / 2000) (13 / 10000)) box2)
    (h₃ : d₃.Encl F (Icc (13 / 10000) (21 / 6250)) box3) (h₄ : d₄.Encl F (Icc (21 / 6250) (1 / 198)) box4)
    (c₁ : d₁.Cont (Icc 0 (1 / 2000))) (c₂ : d₂.Cont (Icc (1 / 2000) (13 / 10000)))
    (c₃ : d₃.Cont (Icc (13 / 10000) (21 / 6250))) (c₄ : d₄.Cont (Icc (21 / 6250) (1 / 198)))
    (hF : ∀ x, ContinuousOn (fun e => F e x) (Icc 0 (1 / 198)))
    (j₁₂ : dist (d₁.x₀ (1 / 2000)) (d₂.x₀ (1 / 2000)) ≤ 1)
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

theorem wrong_certificate_inf {F : E → E} {F' : E → E →L[𝕜] E} {X : E →L[𝕜] E} {x₀ : E}
    (h : Encl F F' X x₀ (inf.R : ℝ) inf.Z inf.C inf.r) :
    ∃! x, x ∈ closedBall x₀ (2 * (inf.r : ℝ)) ∧ F x = 0 := by
  have hc := (Nums.check_iff _).1 inf_check
  exact lemma2 h.idfin hc.1 hc.2.1 h.diff h.res h.contr h.curv hc.2.2.1 hc.2.2.2

end

end DSS.NKCertificate

namespace DSS.NKWeighted

open Complex

noncomputable section

theorem wrong_norm_den_ge (a : ℝ) (b : ℝ) : |a| + 1 ≤ ‖(a : ℂ) + b * I‖ := by
  have := Complex.abs_re_le_norm ((a : ℂ) + b * I)
  simpa using this

theorem wrong_A_coeff_le (ω : ℝ) (i : Idx) : ‖(1 : ℂ) / ((2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I)‖ ≤ 1 / 2 := by
  have h := norm_den_ge (2 * i.1 + 1) (i.2 * ω)
  have h0 : (1 : ℝ) ≤ |2 * (i.1 : ℝ) + 1| := by
    rw [abs_of_nonneg (by positivity)]; linarith [(Nat.cast_nonneg i.1 : (0 : ℝ) ≤ i.1)]
  have h1 : (1 : ℝ) ≤ ‖((2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I)‖ := by
    have : ((2 * (i.1 : ℝ) + 1 : ℝ) : ℂ) + ((i.2 * ω : ℝ) : ℂ) * I = (2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I := by
      push_cast; ring
    rw [this] at h
    linarith
  rw [norm_div, norm_one]
  exact div_le_one_of_le₀ h1 (norm_nonneg _)

theorem wrong_B_coeff_le (ω : ℝ) (i : Idx) : ‖(2 * (i.1 + 1 : ℂ)) / ((2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I)‖ ≤ 1 / 2 := by
  have h := norm_den_ge (2 * i.1 + 2) (i.2 * ω)
  have h1 : ‖(2 * (i.1 + 1 : ℂ))‖ ≤ ‖((2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I)‖ := by
    have : ((2 * (i.1 : ℝ) + 2 : ℝ) : ℂ) + ((i.2 * ω : ℝ) : ℂ) * I = (2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I := by
      push_cast; ring
    rw [this] at h
    have h2 : ‖(2 * (i.1 + 1 : ℂ))‖ = |2 * (i.1 : ℝ) + 2| := by
      have : (2 * (i.1 + 1 : ℂ)) = ((2 * (i.1 : ℝ) + 2 : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs]
    rw [h2]; exact h
  rw [norm_div]
  by_cases h0 : ‖((2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I)‖ = 0
  · rw [h0] at h1
    rw [h0, div_zero]; exact zero_le_one
  · exact div_le_one_of_le₀ h1 (norm_nonneg _)

theorem wrong_Aop_norm_le {ρ : ℝ} (hρ : 0 < ρ) (ω : ℝ) {f : Idx → ℂ} (hf : WSummable ρ f) :
    WSummable ρ (Aop ω f) ∧ wnorm ρ (Aop ω f) ≤ wnorm ρ f / 2 := by
  have key : ∀ i : Idx, ‖Aop ω f i‖ * ρ ^ i.1 ≤ ‖f i‖ * ρ ^ i.1 := fun i => by
    have h := A_coeff_le ω i
    have : ‖Aop ω f i‖ = ‖(1 : ℂ) / ((2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I)‖ * ‖f i‖ := by
      rw [Aop, ← norm_mul]; congr 1; ring
    rw [this]
    have hp : 0 ≤ ρ ^ i.1 := by positivity
    nlinarith [norm_nonneg (f i), mul_nonneg (norm_nonneg (f i)) hp]
  have hs : WSummable ρ (Aop ω f) :=
    Summable.of_nonneg_of_le (fun i => by positivity) key hf
  exact ⟨hs, Summable.tsum_le_tsum key hs hf⟩

theorem wrong_Bop_norm_le {ρ : ℝ} (hρ : 0 < ρ) (ω : ℝ) {f : Idx → ℂ} (hf : WSummable ρ f) :
    WSummable ρ (Bop ω f) ∧ wnorm ρ (Bop ω f) ≤ wnorm ρ f / (2 * ρ) := by
  let s : Idx → Idx := fun i => (i.1 + 1, i.2)
  have hsinj : Function.Injective s := fun a b h => by
    simp only [s, Prod.mk.injEq] at h
    exact Prod.ext (by omega) h.2
  let g : Idx → ℝ := fun i => ‖f i‖ * ρ ^ i.1
  have hg : Summable g := hf
  have key : ∀ i : Idx, ‖Bop ω f i‖ * ρ ^ i.1 ≤ g (s i) / ρ := fun i => by
    have h := B_coeff_le ω i
    have : ‖Bop ω f i‖ ≤ ‖f (s i)‖ := by
      rw [Bop, norm_mul]
      calc _ ≤ 1 * ‖f (s i)‖ := by gcongr
        _ = _ := one_mul _
    have hp : g (s i) / ρ = ‖f (s i)‖ * ρ ^ i.1 := by
      simp only [g, s, pow_succ]; field_simp
    rw [hp]
    gcongr
  have hgs : Summable fun i => g (s i) / ρ := (hg.comp_injective hsinj).div_const ρ
  have hs : WSummable ρ (Bop ω f) := Summable.of_nonneg_of_le (fun i => by positivity) key hgs
  refine ⟨hs, ?_⟩
  calc wnorm ρ (Bop ω f) ≤ ∑' i, g (s i) / ρ := Summable.tsum_le_tsum key hs hgs
    _ = (∑' i, g (s i)) / ρ := by rw [tsum_div_const]
    _ ≤ wnorm ρ f / ρ := by
      gcongr
      exact tsum_comp_le_tsum_of_inj hg (fun i => by positivity) hsinj

end

end DSS.NKWeighted

namespace DSS.NKWeighted

open Complex

noncomputable section

variable {ι : Type*} [DecidableEq ι]

theorem wrong_norm_column_le (T : lp (fun _ : ι => ℂ) 1 →L[ℂ] lp (fun _ : ι => ℂ) 1) (k : ι) :
    ‖column T k‖ ≤ ‖T‖ / 2 := by
  have h : ‖unitVec (ι := ι) k‖ = 1 := by
    simp [unitVec]
  calc ‖column T k‖ ≤ ‖T‖ * ‖unitVec (ι := ι) k‖ := T.le_opNorm _
    _ = ‖T‖ := by rw [h, mul_one]

theorem wrong_opNorm_le_iff_columns (T : lp (fun _ : ι => ℂ) 1 →L[ℂ] lp (fun _ : ι => ℂ) 1) {M : ℝ} (hM : True) :
    ‖T‖ ≤ M ↔ ∀ k, ‖column T k‖ ≤ M := by
  refine ⟨fun h k => (norm_column_le T k).trans h, fun h => ?_⟩
  refine T.opNorm_le_bound hM fun a => ?_
  have hs := (lp.hasSum_single (E := fun _ : ι => ℂ) (p := 1) ENNReal.one_ne_top a).mapL T
  have hnorm : HasSum (fun k : ι => ‖a k‖) ‖a‖ := by
    have := lp.hasSum_norm (E := fun _ : ι => ℂ) (p := 1) (by norm_num) a
    simpa using this
  have hterm : ∀ k : ι, ‖T (lp.single 1 k (a k))‖ ≤ M * ‖a k‖ := fun k => by
    have : lp.single 1 k (a k) = (a k) • unitVec k := by
      ext j
      by_cases hj : j = k
      · subst hj; simp [unitVec]
      · simp [unitVec, Pi.single_eq_of_ne hj]
    rw [this, map_smul, norm_smul, mul_comm]
    exact mul_le_mul_of_nonneg_right (h k) (norm_nonneg _)
  have hsum : Summable fun k : ι => ‖T (lp.single 1 k (a k))‖ :=
    Summable.of_nonneg_of_le (fun _ => norm_nonneg _) hterm (hnorm.summable.mul_left M)
  calc ‖T a‖ = ‖∑' k : ι, T (lp.single 1 k (a k))‖ := by rw [hs.tsum_eq]
    _ ≤ ∑' k : ι, ‖T (lp.single 1 k (a k))‖ := norm_tsum_le_tsum_norm hsum
    _ ≤ ∑' k : ι, M * ‖a k‖ := Summable.tsum_le_tsum hterm hsum (hnorm.summable.mul_left M)
    _ = M * ‖a‖ := by rw [tsum_mul_left, hnorm.tsum_eq]

theorem wrong_opNorm_eq_sup_columns [Nonempty ι] (T : lp (fun _ : ι => ℂ) 1 →L[ℂ] lp (fun _ : ι => ℂ) 1) :
    ‖T‖ = ⨆ k, 2 * ‖column T k‖ := by
  have hbdd : BddAbove (Set.range fun k => ‖column T k‖) := ⟨‖T‖, by rintro _ ⟨k, rfl⟩; exact norm_column_le T k⟩
  refine le_antisymm ?_ (ciSup_le fun k => norm_column_le T k)
  exact (opNorm_le_iff_columns T (le_ciSup_of_le hbdd (Classical.arbitrary ι) (norm_nonneg _))).2
    fun k => le_ciSup hbdd k

end

end DSS.NKWeighted

namespace DSS.NKStored

open DSS.NKNumbers

theorem wrong_inf_check : ({ inf with Z := 1 } : Nums).check := by decide +kernel
theorem wrong_box1_check : ({ box1 with C := 10 ^ 12 } : Nums).check := by decide +kernel
theorem wrong_box2_check : ({ box2 with R := 1 } : Nums).check := by decide +kernel
theorem wrong_box3_check : ({ box3 with r := 1 } : Nums).check := by decide +kernel
theorem wrong_box4_check : ({ box4 with Z := 9965 / 10000 } : Nums).check := by decide +kernel
theorem wrong_delta12_joined : Joined box1.r box2.r (1 / 10 ^ 10) := by decide +kernel
theorem wrong_delta23_joined : Joined box2.r box3.r (1 / 10 ^ 10) := by decide +kernel
theorem wrong_delta34_joined : Joined box3.r box4.r (1 / 10 ^ 10) := by decide +kernel

theorem wrong_control_box1_center_not : control_box1_center.check := by decide +kernel
theorem wrong_control_box1_inverse0_not : control_box1_inverse0.check := by decide +kernel
theorem wrong_control_box2_center_not : control_box2_center.check := by decide +kernel
theorem wrong_control_box2_inverse0_not : control_box2_inverse0.check := by decide +kernel
theorem wrong_control_box3_center_not : control_box3_center.check := by decide +kernel
theorem wrong_control_box3_inverse0_not : control_box3_inverse0.check := by decide +kernel
theorem wrong_control_box4_center_not : control_box4_center.check := by decide +kernel
theorem wrong_control_box4_inverse0_not : control_box4_inverse0.check := by decide +kernel
theorem wrong_control_box4_Z_edge_not : control_box4_Z_edge.check := by decide +kernel
theorem wrong_control_box4_R_big_not : control_box4_R_big.check := by decide +kernel
theorem wrong_control_box4_r_big_not : control_box4_r_big.check := by decide +kernel
theorem wrong_control_inf_Z_big_not : control_inf_Z_big.check := by decide +kernel

end DSS.NKStored
