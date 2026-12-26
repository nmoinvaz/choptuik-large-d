import DSS.NKBindOne
import DSS.NKBindForm
import DSS.NKBindNorm
import DSS.NKBindNums
import DSS.NKBindCol
import DSS.NKBindContr
import DSS.NKBindRes
import DSS.NKBindBox
import DSS.NKBindJoin

/-!
#1329 (leanbind, proof/FORMAL.md rows 88 to 90): for every theorem of `DSS/NKBindOne.lean`, `DSS/NKBindForm.lean`, `DSS/NKBindNorm.lean`, `DSS/NKBindNums.lean`, `DSS/NKBindCol.lean`, `DSS/NKBindContr.lean`, `DSS/NKBindRes.lean`, `DSS/NKBindBox.lean`, `DSS/NKBindJoin.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanbind.lean     -- exit 1, with 82 errors

Made by `review/make_mustfail_leanbind.py` from the sources.
-/

-- NKBindOne
set_option linter.unusedSectionVars false
namespace DSS.NKBindOne
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKReal DSS.NKFieldWF DSS.NKFinalReal
  DSS.NKFinalSmooth DSS.NKBoxLocal DSS.NKCertificate
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_boxHypL_branch_smooth {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHypL P x₀ X R Z C r) (hc : Closes R Z C r) (hx : ContinuousOn x₀ P) (hX : ContinuousOn X P)
    (hreal : ∀ e ∈ P, reflOdd (x₀ e) = x₀ e) (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z P ∧ IsBranch (fun e => Fodd ρ e (parityPres e)) P x₀ r z ∧
      ∀ e ∈ P, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  have hB := h.toBoxHyp hgap
  obtain ⟨z, hz, hzc⟩ := box_branch' (𝕜 := ℂ) hB.boxEncl hc hx hX hB.local_cont
  exact ⟨z, hzc, hz, boxHypL_smooth h hz hreal hgap⟩
end DSS.NKBindOne

-- NKBindForm
set_option linter.unusedSectionVars false
namespace DSS.NKBindForm
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKCenters DSS.NKIdFin DSS.NKCert Polynomial.Chebyshev
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_coordL_some (p : Idx) (v : EOdd ρ) : ¬ (coordL (some p) v = ((ρ ^ p.1 : ℝ) : ℂ) * Alg.coef p (thetaX ρ (v : XP ρ)).1) := rfl
theorem wrong_coordL_none (v : EOdd ρ) : ¬ (coordL none v = (thetaX ρ (v : XP ρ)).2) := rfl
theorem wrong_thetaX_unitV_some (p : Idx) : ¬ (thetaX ρ ((unitV (some p) : EOdd ρ) : XP ρ) =
      (((Fin1.single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) : Fin1 (wt ρ 0)) : S ρ), 0) ∨ Even p.2) := by
  by_cases hp : Even p.2
  · exact Or.inr hp
  · left
    have := coe_colY' (ρ := ρ) p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) (fun h => absurd h hp)
    simp only [unitV]
    rw [this]
    simp
theorem wrong_coordL_unitV {j i : Co} (hj : OddCo j) (hi : OddCo i) : ¬ (coordL (ρ := ρ) j (unitV i) = if j = i then 1 else 0) := by
  have hρ : 0 < ρ := Fact.out
  rcases j with _ | q <;> rcases i with _ | p
  · simp [coordL_none, unitV, colW]
  · rcases thetaX_unitV_some (ρ := ρ) p with h | h
    · rw [coordL_none, h]; simp
    · exact absurd h hi
  · simp [unitV, colW, coordL_some]
  · rcases thetaX_unitV_some (ρ := ρ) p with h | h
    · rw [coordL_some, h]
      simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply, Option.some.injEq]
      by_cases hq : q = p
      · subst hq; simp [hρ.ne']
      · simp [hq, Ne.symm hq]
    · exact absurd h hi
theorem wrong_norm_unitV {i : Co} (hi : OddCo i) : ¬ (‖unitV (ρ := ρ) i‖ = 1) := by
  have hρ : 0 < ρ := Fact.out
  cases i with
  | none => exact norm_colW
  | some p =>
    simp only [OddCo] at hi
    simp only [unitV, colY', hi, not_false_eq_true, ↓reduceDIte, norm_smul, norm_colY, Complex.norm_real,
      Real.norm_eq_abs, abs_inv, abs_pow, abs_of_pos hρ]
    field_simp
theorem wrong_blockOp_apply (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (v : EOdd ρ) : ¬ (blockOp δ S M v = δ • v + ∑ i ∈ S, (rowF δ S M i v) • unitV i) := by
  simp [blockOp]
theorem wrong_rowF_apply (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (i : Co) (v : EOdd ρ) : ¬ (rowF δ S M i v = ∑ q ∈ S, (M i q - if i = q then δ else 0) * coordL q v) := by
  simp [rowF]
theorem wrong_coordL_blockOp {δ : ℂ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) (M : Co → Co → ℂ) {j : Co} (hj : OddCo j)
    (v : EOdd ρ) : ¬ (coordL j (blockOp δ S M v) = if j ∈ S then ∑ q ∈ S, M j q * coordL q v else δ * coordL j v) := by
  classical
  have h1 : ∀ i ∈ S, coordL j ((rowF δ S M i v) • (unitV i : EOdd ρ)) = rowF δ S M i v * (if j = i then 1 else 0) := fun i hi => by
    rw [map_smul, coordL_unitV hj (hS i hi), smul_eq_mul]
  rw [blockOp_apply, map_add, map_smul, map_sum, Finset.sum_congr rfl h1]
  simp only [mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, smul_eq_mul]
  by_cases hjS : j ∈ S
  · simp only [hjS, ite_true, rowF_apply]
    simp only [sub_mul, Finset.sum_sub_distrib, ite_mul, zero_mul, Finset.sum_ite_eq, hjS, ite_true]
    ring
  · simp [hjS]
theorem wrong_blockOp_of_zero {δ : ℂ} {S : Finset Co} (M : Co → Co → ℂ) {v : EOdd ρ} (hv : ∀ q ∈ S, coordL q v = 0) : ¬ (blockOp δ S M v = δ • v) := by
  rw [blockOp_apply]
  have : ∀ i ∈ S, rowF δ S M i v = 0 := fun i _ => by
    rw [rowF_apply]; exact Finset.sum_eq_zero fun q hq => by rw [hv q hq, mul_zero]
  rw [Finset.sum_eq_zero fun i hi => by rw [this i hi, zero_smul], add_zero]
theorem wrong_idfin_XPoly {K : ℕ} (hK : 0 < K) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (a b e : ℝ) : ¬ (IdPlusFinRank (XPoly (ρ := ρ) K S M a b e)) :=
  idPlusFinRank_of_lists (E := EOdd ρ) hK (fun _ => S) (fun k i => rowF (dl k) S (M k) i) (fun _ i => (unitV i : EOdd ρ)) _
    (by simp [blockOp, dl]) (fun k hk => by simp [blockOp, dl, Nat.pos_iff_ne_zero.1 hk]) a b e
theorem wrong_chebPoly_apply_op {K : ℕ} (c : ℕ → EOdd ρ →L[ℂ] EOdd ρ) (a b e : ℝ) (v : EOdd ρ) : ¬ (chebPoly K c a b e v = ∑ k ∈ Finset.range K, (((T ℝ (k : ℤ)).eval (sOf a b e) : ℝ) : ℂ) • c k v) := by
  unfold chebPoly
  rw [sum_apply]
  exact Finset.sum_congr rfl fun k _ => by rw [smul_apply, Complex.coe_smul]
theorem wrong_XPoly_out {K : ℕ} (hK : 0 < K) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (a b e : ℝ) {v : EOdd ρ}
    (hv : ∀ q ∈ S, coordL q v = 0) : ¬ (XPoly (ρ := ρ) K S M a b e v = v) := by
  unfold XPoly
  rw [chebPoly_apply_op]
  simp only [blockOp_of_zero _ hv]
  rw [Finset.sum_eq_single 0]
  · simp [dl]
  · intro k _ hk; simp [dl, hk]
  · intro h; exact absurd (Finset.mem_range.2 hK) h
theorem wrong_reflCo_reflCo (i : Co) : ¬ (reflCo (reflCo i) = i) := by
  cases i with
  | none => rfl
  | some p => simp [reflCo, DSS.NKAlgebra.rf]
theorem wrong_reflCo_inj {i j : Co} (h : reflCo i = reflCo j) : ¬ (i = j) := by
  rw [← reflCo_reflCo i, h, reflCo_reflCo]
theorem wrong_oddCo_refl {i : Co} (hi : OddCo i) : ¬ (OddCo (reflCo i)) := by
  cases i with
  | none => trivial
  | some p => simpa [OddCo, reflCo, DSS.NKAlgebra.rf] using hi
theorem wrong_coordL_refl (i : Co) (v : EOdd ρ) : ¬ (coordL (reflCo i) (reflOdd v) = starRingEnd ℂ (coordL i v)) := by
  cases i with
  | none =>
    simp only [reflCo, coordL_none]
    show (thetaX ρ (reflX (v : XP ρ))).2 = _
    rw [thetaX_reflX]; rfl
  | some p =>
    simp only [reflCo, coordL_some]
    show _ * Alg.coef (DSS.NKAlgebra.rf p) (thetaX ρ (reflX (v : XP ρ))).1 = _
    rw [thetaX_reflX]
    show _ * Alg.coef (DSS.NKAlgebra.rf p) (tau ρ (thetaX ρ (v : XP ρ)).1) = _
    rw [coef_tau]
    have : DSS.NKAlgebra.rf (DSS.NKAlgebra.rf p) = p := by simp [DSS.NKAlgebra.rf]
    rw [this, map_mul, Complex.conj_ofReal]
    simp only [DSS.NKAlgebra.rf]
theorem wrong_reflOdd_colW : ¬ (reflOdd (colW : EOdd ρ) = colW) := by
  apply Subtype.ext
  show reflX ((colW : EOdd ρ) : XP ρ) = ((colW : EOdd ρ) : XP ρ)
  apply (thetaX ρ).injective
  rw [thetaX_reflX]
  simp [colW, reflP]
theorem wrong_reflOdd_unitV {i : Co} (hi : OddCo i) : ¬ (reflOdd (unitV (ρ := ρ) i) = unitV (reflCo i)) := by
  cases i with
  | none => exact reflOdd_colW
  | some p =>
    have hp : ¬ Even p.2 := hi
    have hq : ¬ Even (DSS.NKAlgebra.rf p).2 := by simpa [DSS.NKAlgebra.rf] using hp
    simp only [unitV, reflCo, colY', hp, hq, not_false_eq_true, ↓reduceDIte]
    rw [map_smulₛₗ, Complex.conj_ofReal]
    congr 1
    exact DSS.NKWideRefl.reflOdd_colY' p hp
theorem wrong_rowF_refl {δ : ℂ} (hδ : starRingEnd ℂ δ = δ) {S : Finset Co} (hS : ∀ i ∈ S, reflCo i ∈ S) (M : Co → Co → ℂ)
    (hM : ∀ i ∈ S, ∀ q ∈ S, M (reflCo i) (reflCo q) = starRingEnd ℂ (M i q)) {i : Co} (hi : i ∈ S) (v : EOdd ρ) : ¬ (rowF δ S M i (reflOdd v) = starRingEnd ℂ (rowF δ S M (reflCo i) v)) := by
  rw [rowF_apply, rowF_apply, map_sum]
  refine Finset.sum_nbij' reflCo reflCo (fun q hq => hS q hq) (fun q hq => hS q hq) (fun q _ => reflCo_reflCo q)
    (fun q _ => reflCo_reflCo q) (fun q hq => ?_)
  have h1 : coordL q (reflOdd v) = starRingEnd ℂ (coordL (reflCo q) v) := by
    rw [← coordL_refl, reflCo_reflCo]
  have hiff : (reflCo i = reflCo q) ↔ i = q := ⟨reflCo_inj, fun h => h ▸ rfl⟩
  rw [h1, map_mul, map_sub, hM i hi q hq, Complex.conj_conj]
  simp only [hiff, apply_ite (starRingEnd ℂ), hδ, map_zero]
theorem wrong_blockOp_refl {δ : ℂ} (hδ : starRingEnd ℂ δ = δ) {S : Finset Co} (hS : ∀ i ∈ S, reflCo i ∈ S) (hO : ∀ i ∈ S, OddCo i)
    (M : Co → Co → ℂ) (hM : ∀ i ∈ S, ∀ q ∈ S, M (reflCo i) (reflCo q) = starRingEnd ℂ (M i q)) (v : EOdd ρ) : ¬ (blockOp δ S M (reflOdd v) = reflOdd (blockOp δ S M v)) := by
  rw [blockOp_apply, blockOp_apply, map_add, map_smulₛₗ, hδ, map_sum]
  congr 1
  have h1 : ∀ i ∈ S, rowF δ S M i (reflOdd v) • (unitV i : EOdd ρ) =
      starRingEnd ℂ (rowF δ S M (reflCo i) v) • unitV i := fun i hi => by rw [rowF_refl hδ hS M hM hi]
  rw [Finset.sum_congr rfl h1]
  refine Finset.sum_nbij' reflCo reflCo (fun q hq => hS q hq) (fun q hq => hS q hq) (fun q _ => reflCo_reflCo q)
    (fun q _ => reflCo_reflCo q) (fun q hq => ?_)
  rw [map_smulₛₗ, reflOdd_unitV (oddCo_refl (hO q hq)), reflCo_reflCo]
theorem wrong_XPoly_refl {K : ℕ} {S : Finset Co} (hS : ∀ i ∈ S, reflCo i ∈ S) (hO : ∀ i ∈ S, OddCo i) {M : ℕ → Co → Co → ℂ}
    (hM : ∀ k, ∀ i ∈ S, ∀ q ∈ S, M k (reflCo i) (reflCo q) = starRingEnd ℂ (M k i q)) (a b e : ℝ) (v : EOdd ρ) : ¬ (XPoly (ρ := ρ) K S M a b e (reflOdd v) = reflOdd (XPoly K S M a b e v)) := by
  unfold XPoly
  rw [chebPoly_apply_op, chebPoly_apply_op, map_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  have hd : starRingEnd ℂ (dl k) = dl k := by unfold dl; split_ifs <;> simp
  rw [blockOp_refl hd hS hO _ (hM k), map_smulₛₗ, Complex.conj_ofReal]
theorem wrong_mem_blockCo {J M : ℕ} {i : Co} : ¬ (i ∈ blockCo J M ↔ i = none ∨ ∃ p, p ∈ DSS.NKWideBound.blockF J M ∧ ¬ Even p.2 ∧ i = some p) := by
  unfold blockCo
  simp only [Finset.mem_insert, Finset.mem_image, Finset.mem_filter]
  constructor
  · rintro (h | ⟨p, ⟨h1, h2⟩, h3⟩)
    · exact Or.inl h
    · exact Or.inr ⟨p, h1, h2, h3.symm⟩
  · rintro (h | ⟨p, h1, h2, h3⟩)
    · exact Or.inl h
    · exact Or.inr ⟨p, ⟨h1, h2⟩, h3.symm⟩
theorem wrong_blockCo_odd (J M : ℕ) : ¬ (∀ i ∈ blockCo J M, OddCo i) := by
  intro i hi
  rcases mem_blockCo.1 hi with h | ⟨p, -, hp, rfl⟩
  · subst h; trivial
  · exact hp
theorem wrong_blockCo_refl (J M : ℕ) : ¬ (∀ i ∈ blockCo J M, reflCo i ∈ blockCo J M) := by
  intro i hi
  rcases mem_blockCo.1 hi with h | ⟨p, hp1, hp2, rfl⟩
  · subst h; exact mem_blockCo.2 (Or.inl rfl)
  · refine mem_blockCo.2 (Or.inr ⟨DSS.NKAlgebra.rf p, ?_, by simpa [DSS.NKAlgebra.rf] using hp2, rfl⟩)
    rw [DSS.NKWideBound.mem_blockF] at hp1 ⊢
    simpa [DSS.NKAlgebra.rf] using hp1
theorem wrong_hXout_of_form {K : ℕ} (hK : 0 < K) (J M : ℕ) (Mat : ℕ → Co → Co → ℂ) (a b e : ℝ) : ¬ (∀ v : EOdd ρ, (∀ p ∈ DSS.NKWideBound.blockF J M, Alg.coef p (thetaX ρ (v : XP ρ)).1 = 0) →
      (thetaX ρ (v : XP ρ)).2 = 0 → XPoly K (blockCo J M) Mat a b e v = v) := by
  intro v h1 h2
  refine XPoly_out hK _ Mat a b e fun q hq => ?_
  rcases mem_blockCo.1 hq with h | ⟨p, hp, -, rfl⟩
  · subst h; rw [coordL_none]; exact h2
  · rw [coordL_some, h1 p hp, mul_zero]
theorem wrong_coordX_coe (i : Co) (v : EOdd ρ) : ¬ (coordX i (v : XP ρ) = coordL i v) := by
  cases i <;> rfl
theorem wrong_blockOpX_apply (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (v : XP ρ) : ¬ (blockOpX δ S M v = δ • v + ∑ i ∈ S, (∑ q ∈ S, (M i q - if i = q then δ else 0) * coordX (ρ := ρ) q v) • (((unitV (ρ := ρ) i : EOdd ρ)) : XP ρ)) := by
  simp [blockOpX]
theorem wrong_blockOpX_coe (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (v : EOdd ρ) : ¬ (blockOpX δ S M (v : XP ρ) = ((blockOp δ S M v : EOdd ρ) : XP ρ)) := by
  rw [blockOpX_apply, blockOp_apply]
  simp [rowF_apply, coordX_coe]
theorem wrong_XhPoly_differentiable (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) : ¬ (Differentiable ℂ (XhPoly (ρ := ρ) K S M)) :=
  DSS.NKColumnBound.chebPolyC_differentiable K (fun k => blockOpX (dl k) S (M k))
theorem wrong_XhPoly_real {a b : ℝ} (hab : a < b) (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (x : ℝ) (w : EOdd ρ) : ¬ (XhPoly K S M (x : ℂ) (w : XP ρ) = ((XPoly K S M a b ((a + b) / 2 + (b - a) / 2 * x) w : EOdd ρ) : XP ρ)) := by
  unfold XhPoly XPoly
  rw [chebPoly_apply_op, DSS.NKBoxCover.sOf_node hab]
  simp only [sum_apply, smul_apply, blockOpX_coe, Submodule.coe_sum, Submodule.coe_smul]
  refine Finset.sum_congr rfl fun k _ => ?_
  congr 1
  have := congrArg (fun p => Polynomial.eval (x : ℂ) p) (Polynomial.Chebyshev.map_T (Complex.ofRealHom) (k : ℤ))
  simp only [Polynomial.eval_map] at this
  rw [← this]; exact (Polynomial.eval₂_at_apply Complex.ofRealHom x)
end DSS.NKBindForm

-- NKBindNorm
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindNorm
open Metric Set Filter Topology DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKBindForm
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_opNorm_le_columns_XP (T : XP ρ →L[ℂ] XP ρ) {Z : ℝ} (hZ : 0 ≤ Z)
    (hY : ∀ p : Idx, ‖T ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0))‖ ≤ Z * ρ ^ p.1)
    (hω : ‖T ((thetaX ρ).symm (0, 1))‖ ≤ Z) : ¬ (‖T‖ ≤ Z) := by
  refine ContinuousLinearMap.opNorm_le_bound _ hZ fun x => ?_
  set Y := (thetaX ρ x).1 with hYdef
  set ω := (thetaX ρ x).2 with hωdef
  have hxn : ‖x‖ = ‖Y‖ + ‖ω‖ := norm_XP ρ _
  let xS : Finset Idx → XP ρ := fun F => (thetaX ρ).symm (∑ p ∈ F, ((Fin1.single p (Alg.coef p Y) : Fin1 (wt ρ 0)) : S ρ), ω)
  have hdec : ∀ F : Finset Idx, xS F = (∑ p ∈ F, Alg.coef p Y • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) +
      ω • (thetaX ρ).symm (0, 1) := by
    intro F
    simp only [xS]
    rw [← Finset.sum_congr rfl fun p _ => symm_single p (Alg.coef p Y), ← map_smul, ← map_sum, ← map_add]
    congr 1
    ext <;> simp [Prod.fst_sum, Prod.snd_sum]
  have hbound : ∀ F : Finset Idx, ‖T (xS F)‖ ≤ Z * ‖x‖ := by
    intro F
    rw [hdec, map_add, map_sum]
    have h1 : ‖∑ p ∈ F, T (Alg.coef p Y • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0))‖ ≤
        ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) := by
      refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun p _ => ?_)
      rw [map_smul, norm_smul]
      exact mul_le_mul_of_nonneg_left (hY p) (norm_nonneg _)
    have h2 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) ≤ Z * ‖Y‖ := by
      have := Alg.sum_le_norm Y F
      have h3 : ∑ p ∈ F, ‖Alg.coef p Y‖ * (Z * ρ ^ p.1) = Z * ∑ p ∈ F, ‖Alg.coef p Y‖ * wt ρ 0 p := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ => ?_
        simp only [wt_apply, pow_zero, mul_one]; ring
      rw [h3]
      exact mul_le_mul_of_nonneg_left this hZ
    have h4 : ‖T (ω • (thetaX ρ).symm (0, 1))‖ ≤ ‖ω‖ * Z := by
      rw [map_smul, norm_smul]
      exact mul_le_mul_of_nonneg_left hω (norm_nonneg _)
    rw [hxn]
    calc _ ≤ _ := norm_add_le _ _
      _ ≤ Z * ‖Y‖ + ‖ω‖ * Z := add_le_add (h1.trans h2) h4
      _ = Z * (‖Y‖ + ‖ω‖) := by ring
  have htend : Tendsto xS atTop (𝓝 x) := by
    have hx : x = (thetaX ρ).symm (Y, ω) := by simp [hYdef, hωdef]
    rw [hx]
    have hS := hasSum_single_coef Y
    exact ((thetaX ρ).symm.continuous.tendsto _).comp (hS.prodMk_nhds (tendsto_const_nhds (x := ω)))
  have h3 : Tendsto (fun F => ‖T (xS F)‖) atTop (𝓝 ‖T x‖) :=
    (continuous_norm.tendsto _).comp ((T.continuous.tendsto _).comp htend)
  exact le_of_tendsto h3 (Eventually.of_forall hbound)
theorem wrong_blockOp_unit {δ : ℂ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) (M : Co → Co → ℂ) {c : Co} (hc : c ∈ S) : ¬ (blockOp δ S M (unitV (ρ := ρ) c) = ∑ i ∈ S, M i c • (unitV i : EOdd ρ)) := by
  classical
  have h1 : ∀ i ∈ S, rowF (ρ := ρ) δ S M i (unitV (ρ := ρ) c) = M i c - if i = c then δ else 0 := fun i hi => by
    rw [rowF_apply]
    have : ∀ q ∈ S, (M i q - if i = q then δ else 0) * coordL q (unitV (ρ := ρ) c) =
        if q = c then (M i c - if i = c then δ else 0) else 0 := fun q hq => by
      rw [coordL_unitV (hS q hq) (hS c hc)]
      by_cases hqc : q = c
      · subst hqc; simp
      · simp [hqc]
    rw [Finset.sum_congr rfl this, Finset.sum_ite_eq' S c]
    simp [hc]
  rw [blockOp_apply]
  have h2 : ∑ i ∈ S, rowF δ S M i (unitV (ρ := ρ) c) • (unitV i : EOdd ρ) =
      ∑ i ∈ S, (M i c - if i = c then δ else 0) • (unitV i : EOdd ρ) := Finset.sum_congr rfl fun i hi => by rw [h1 i hi]
  rw [h2]
  simp only [sub_smul, Finset.sum_sub_distrib, ite_smul, zero_smul, Finset.sum_ite_eq', hc, ite_true]
  abel
theorem wrong_norm_blockOp_unit_le {δ : ℂ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) (M : Co → Co → ℂ) {c : Co} (hc : c ∈ S) : ¬ (‖blockOp δ S M (unitV (ρ := ρ) c)‖ ≤ ∑ i ∈ S, ‖M i c‖) := by
  rw [blockOp_unit hS M hc]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
  rw [norm_smul, norm_unitV (hS i hi), mul_one]
theorem wrong_XhPoly_unit_le {ϱ : ℝ} (hϱ : 1 < ϱ) {K : ℕ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) {M : ℕ → Co → Co → ℂ}
    {nM : ℕ → ℝ} (hnM : ∀ k < K, ∀ c ∈ S, ∑ i ∈ S, ‖M k i c‖ ≤ nM k) {w : ℂ} (hw : w ∈ DSS.NKCheb.Ell ϱ) {c : Co} (hc : c ∈ S) : ¬ (‖XhPoly (ρ := ρ) K S M w ((unitV c : EOdd ρ) : XP ρ)‖ ≤ ∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k) := by
  have hϱ0 : 0 < ϱ := by linarith
  unfold XhPoly
  rw [sum_apply]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k hk => ?_)
  rw [smul_apply, norm_smul, blockOpX_coe]
  exact mul_le_mul (DSS.NKWideB.norm_T_le_ell hϱ hw k) ((norm_blockOp_unit_le hS _ hc).trans (hnM k (Finset.mem_range.1 hk) c hc))
    (norm_nonneg _) (by positivity)
theorem wrong_blockOpX_of_zero {δ : ℂ} {S : Finset Co} (M : Co → Co → ℂ) {v : XP ρ} (hv : ∀ q ∈ S, coordX q v = 0) : ¬ (blockOpX δ S M v = δ • v) := by
  rw [blockOpX_apply]
  have : ∀ i ∈ S, (∑ q ∈ S, (M i q - if i = q then δ else 0) * coordX (ρ := ρ) q v) = 0 := fun i _ =>
    Finset.sum_eq_zero fun q hq => by rw [hv q hq, mul_zero]
  rw [Finset.sum_eq_zero fun i hi => by rw [this i hi, zero_smul], add_zero]
theorem wrong_XhPoly_out {K : ℕ} (hK : 0 < K) {S : Finset Co} (M : ℕ → Co → Co → ℂ) {v : XP ρ} (hv : ∀ q ∈ S, coordX q v = 0) (w : ℂ) : ¬ (XhPoly K S M w v = v) := by
  unfold XhPoly
  rw [sum_apply]
  simp only [smul_apply, blockOpX_of_zero _ hv]
  rw [Finset.sum_eq_single 0]
  · simp [dl]
  · intro k _ hk; simp [dl, hk]
  · intro h; exact absurd (Finset.mem_range.2 hK) h
theorem wrong_norm_uXP (p : Idx) : ¬ (‖(thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)‖ = ρ ^ p.1) := by
  rw [norm_XP]
  simp only [ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero, Alg.norm_ofFin, Fin1.norm_single, norm_one, one_mul,
    wt_apply, pow_zero, mul_one]
theorem wrong_XhPoly_norm_le {ϱ : ℝ} (hϱ : 1 < ϱ) {K : ℕ} (hK : 0 < K) {T : Finset Co} (hS : ∀ i ∈ T, OddCo i) {M : ℕ → Co → Co → ℂ}
    {nM : ℕ → ℝ} (hnM : ∀ k < K, ∀ c ∈ T, ∑ i ∈ T, ‖M k i c‖ ≤ nM k) {w : ℂ} (hw : w ∈ DSS.NKCheb.Ell ϱ) : ¬ (‖XhPoly (ρ := ρ) K T M w‖ ≤ max 1 (∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k)) := by
  have hρ : 0 < ρ := Fact.out
  have hZ : 0 ≤ max 1 (∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k) := (zero_le_one).trans (le_max_left _ _)
  refine opNorm_le_columns_XP _ hZ (fun p => ?_) ?_
  · by_cases hp : some p ∈ T
    · have hodd : ¬ Even p.2 := hS _ hp
      have hu := (thetaX_unitV_some (ρ := ρ) p).resolve_right hodd
      have hcol : (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) =
          ((ρ ^ p.1 : ℝ) : ℂ) • ((unitV (some p) : EOdd ρ) : XP ρ) := by
        have h1 : ((unitV (some p) : EOdd ρ) : XP ρ) = (thetaX ρ).symm (((Fin1.single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) : Fin1 (wt ρ 0)) : S ρ), 0) := by
          apply (thetaX ρ).injective
          rw [hu]; simp
        rw [h1, symm_single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ), smul_smul, ← Complex.ofReal_mul, mul_inv_cancel₀ (pow_pos hρ _).ne']
        simp
      rw [hcol, map_smul, norm_smul, Complex.norm_real, Real.norm_of_nonneg (pow_pos hρ _).le]
      calc ρ ^ p.1 * ‖XhPoly K T M w ((unitV (some p) : EOdd ρ) : XP ρ)‖ ≤ ρ ^ p.1 * ∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k :=
            mul_le_mul_of_nonneg_left (XhPoly_unit_le hϱ hS hnM hw hp) (pow_pos hρ _).le
        _ ≤ max 1 (∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * nM k) * ρ ^ p.1 := by
            rw [mul_comm]; exact mul_le_mul_of_nonneg_right (le_max_right _ _) (pow_pos hρ _).le
    · have hz : ∀ q ∈ T, coordX q ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) = 0 := by
        intro q hq
        cases q with
        | none => simp [coordX]
        | some r =>
          have hrp : r ≠ p := fun h => hp (h ▸ hq)
          simp [coordX, Fin1.cf_single, hrp]
      rw [XhPoly_out hK M hz, norm_uXP]
      exact le_mul_of_one_le_left (pow_pos hρ _).le (le_max_left _ _)
  · by_cases hp : none ∈ T
    · have : (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) = ((unitV (none : Co) : EOdd ρ) : XP ρ) := rfl
      rw [this]
      exact (XhPoly_unit_le hϱ hS hnM hw hp).trans (le_max_right _ _)
    · have hz : ∀ q ∈ T, coordX q ((thetaX ρ).symm ((0 : S ρ), (1 : ℂ))) = 0 := by
        intro q hq
        cases q with
        | none => exact absurd hq hp
        | some r => simp [coordX]
      rw [XhPoly_out hK M hz, norm_XP]
      simp
theorem wrong_XhPoly_unit_eq {K : ℕ} {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {c : Co} (hc : c ∈ T) : ¬ (XhPoly (ρ := ρ) K T M w ((unitV c : EOdd ρ) : XP ρ) =
      ∑ i ∈ T, (∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i c) • ((unitV i : EOdd ρ) : XP ρ)) := by
  unfold XhPoly
  rw [sum_apply]
  simp only [smul_apply, blockOpX_coe, blockOp_unit hT _ hc, Submodule.coe_sum, Submodule.coe_smul, Finset.smul_sum, smul_smul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_smul]
theorem wrong_XhPoly_diag_le {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ)
    (D : S ρ →L[ℂ] S ρ) (d : Idx → ℂ) (hD : ∀ (f : S ρ) (p : Idx), Alg.coef p (D f) = d p * Alg.coef p f) {XD : ℝ}
    (hout : ∀ p : Idx, some p ∉ T → ‖d p‖ ≤ XD)
    (hin : ∀ p : Idx, some p ∈ T → ‖d p‖ * ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XD)
    (hXD : 0 ≤ XD) (f : S ρ) : ¬ (‖XhPoly K T M w ((thetaX ρ).symm (D f, 0))‖ ≤ XD * ‖f‖) := by
  have hρ : 0 < ρ := Fact.out
  let AX : XP ρ →L[ℂ] XP ρ := ((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp
    ((D.prodMap (0 : ℂ →L[ℂ] ℂ)).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ))
  have hAX : ∀ v : XP ρ, AX v = (thetaX ρ).symm (D (thetaX ρ v).1, 0) := fun v => by simp [AX]; rfl
  have hnorm : ‖XhPoly K T M w ∘L AX‖ ≤ XD := by
    refine opNorm_le_columns_XP _ hXD (fun p => ?_) ?_
    · have hcol : AX ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) =
          d p • (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) := by
        rw [hAX]
        simp only [ContinuousLinearEquiv.apply_symm_apply]
        rw [← map_smul]
        congr 1
        refine Prod.ext ?_ (by simp)
        refine Alg.ext_coef fun q => ?_
        simp only [hD, Prod.smul_fst, map_smul, smul_eq_mul]
        simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
        by_cases hq : p = q
        · subst hq; simp
        · simp [hq]
      simp only [ContinuousLinearMap.comp_apply]
      rw [hcol, map_smul, norm_smul]
      by_cases hp : some p ∈ T
      · have hodd : ¬ Even p.2 := hT _ hp
        have hu := (thetaX_unitV_some (ρ := ρ) p).resolve_right hodd
        have hcol2 : (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) =
            ((ρ ^ p.1 : ℝ) : ℂ) • ((unitV (some p) : EOdd ρ) : XP ρ) := by
          have h1 : ((unitV (some p) : EOdd ρ) : XP ρ) = (thetaX ρ).symm (((Fin1.single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) : Fin1 (wt ρ 0)) : S ρ), 0) := by
            apply (thetaX ρ).injective
            rw [hu]; simp
          rw [h1, symm_single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ), smul_smul, ← Complex.ofReal_mul, mul_inv_cancel₀ (pow_pos hρ _).ne']
          simp
        rw [hcol2, map_smul, norm_smul, Complex.norm_real, Real.norm_of_nonneg (pow_pos hρ _).le, XhPoly_unit_eq hT M w hp]
        have h3 : ‖∑ i ∈ T, (∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)) • ((unitV i : EOdd ρ) : XP ρ)‖ ≤
            ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ := by
          refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
          rw [norm_smul]
          have : ‖((unitV i : EOdd ρ) : XP ρ)‖ = 1 := norm_unitV (hT i hi)
          rw [this, mul_one]
        calc ‖d p‖ * (ρ ^ p.1 * ‖∑ i ∈ T, (∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)) • ((unitV i : EOdd ρ) : XP ρ)‖)
            ≤ ‖d p‖ * (ρ ^ p.1 * ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) :=
              mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h3 (pow_pos hρ _).le) (norm_nonneg _)
          _ = ρ ^ p.1 * (‖d p‖ * ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) := by ring
          _ ≤ ρ ^ p.1 * XD := mul_le_mul_of_nonneg_left (hin p hp) (pow_pos hρ _).le
          _ = XD * ρ ^ p.1 := mul_comm _ _
      · have hz : ∀ q ∈ T, coordX q ((thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0)) = 0 := by
          intro q hq
          cases q with
          | none => simp [coordX]
          | some r =>
            have hrp : r ≠ p := fun h => hp (h ▸ hq)
            simp [coordX, Fin1.cf_single, hrp]
        rw [XhPoly_out hK M hz, norm_uXP]
        exact mul_le_mul_of_nonneg_right (hout p hp) (pow_pos hρ _).le
    · simp only [ContinuousLinearMap.comp_apply]
      rw [hAX]
      simp only [ContinuousLinearEquiv.apply_symm_apply, map_zero]
      rw [show ((0 : S ρ), (0 : ℂ)) = 0 from rfl, map_zero, map_zero, norm_zero]
      exact hXD
  have h2 := (XhPoly K T M w ∘L AX).le_opNorm ((thetaX ρ).symm (f, 0))
  have h3 : (XhPoly K T M w ∘L AX) ((thetaX ρ).symm (f, 0)) = XhPoly K T M w ((thetaX ρ).symm (D f, 0)) := by
    simp only [ContinuousLinearMap.comp_apply, hAX, ContinuousLinearEquiv.apply_symm_apply]
  have h4 : ‖(thetaX ρ).symm (f, 0)‖ = ‖f‖ := by rw [norm_XP]; simp
  rw [h3, h4] at h2
  exact h2.trans (mul_le_mul_of_nonneg_right hnorm (norm_nonneg _))
theorem wrong_norm_a_le_one_add {e : ℝ} (he : 0 ≤ e) (ω : ℝ) (p : Idx) : ¬ (‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ ≤ 1 + e) := by
  have hj : (1 : ℝ) ≤ 2 * (p.1 : ℝ) + 1 := by have : (0 : ℝ) ≤ p.1 := Nat.cast_nonneg _; linarith
  have hnum : ‖(1 + (e : ℂ) * (2 * p.1 + 1))‖ = 1 + e * (2 * p.1 + 1) := by
    have : (1 + (e : ℂ) * (2 * p.1 + 1)) = ((1 + e * (2 * p.1 + 1) : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_of_nonneg (by positivity)]
  have hden : 2 * (p.1 : ℝ) + 1 ≤ ‖((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ := by
    have := Complex.abs_re_le_norm ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))
    have hre : ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ)).re = 2 * (p.1 : ℝ) + 1 := by simp
    rw [hre, abs_of_nonneg (by linarith)] at this
    exact this
  rw [norm_div, hnum, div_le_iff₀ (lt_of_lt_of_le (by linarith) hden)]
  have h1 : (1 + e * (2 * p.1 + 1)) ≤ (1 + e) * (2 * p.1 + 1) := by nlinarith [mul_nonneg he (show (0 : ℝ) ≤ 2 * p.1 by linarith)]
  exact h1.trans (mul_le_mul_of_nonneg_left hden (by linarith))
theorem wrong_hXA_of_cols {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {XA : ℝ} (h1e : 1 + e ≤ XA)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) : ¬ (‖XhPoly K T M w ((thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖) :=
  XhPoly_diag_le hK hT M w (Aop ρ 0 e (ω : ℂ)) (fun p => (1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ)))
    (fun f p => by simpa using coef_Aop (ρ := ρ) 0 e (ω : ℂ) (by simpa using hω) f p.1 p.2)
    (fun p _ => (norm_a_le_one_add he ω p).trans h1e) hin (by linarith) f
theorem wrong_mult_A (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) : ¬ (((nuB e * rr aA ω) p : ℂ) = (1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * ω)) := by
  rw [BoundedContinuousFunction.coe_mul, Pi.mul_apply, nuB_apply, rr_apply aA aA_nonneg ω hω]
  unfold rrf aA
  have hj : (0 : ℝ) < 2 * (p.1 : ℝ) + 1 := by positivity
  push_cast
  have hj' : (2 * (p.1 : ℂ) + 1) ≠ 0 := by exact_mod_cast hj.ne'
  by_cases hd : (2 * (p.1 : ℂ) + 1 + Complex.I * (p.2 : ℂ) * ω) = 0
  · simp [hd]
  · field_simp
theorem wrong_hXAd_of_cols {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {XA XAd : ℝ} (h1e : 1 + e ≤ XA) (hXAd : XA / |ω| ≤ XAd)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) : ¬ (‖XhPoly K T M w ((thetaX ρ).symm (Ader ρ e (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖) := by
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hωp : 0 < |ω| := abs_pos.2 hω
  have hgg : ∀ p : Idx, ‖gg aA (ω : ℂ) p‖ ≤ 1 / |ω| := fun p => by
    rw [gg_apply aA aA_nonneg _ hre]
    simpa using norm_ggf_le aA aA_nonneg (ω : ℂ) hre p
  have hd : ∀ p : Idx, ‖(nuB e * rr aA (ω : ℂ)) p * (-(gg aA (ω : ℂ) p))‖ =
      ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ * ‖gg aA (ω : ℂ) p‖ := fun p => by
    rw [norm_mul, norm_neg, mult_A e _ hre]
  have hXA0 : 0 ≤ XA := by linarith
  refine XhPoly_diag_le hK hT M w (Ader ρ e (ω : ℂ)) (fun p => (nuB e * rr aA (ω : ℂ)) p * (-(gg aA (ω : ℂ) p)))
    (fun f p => ?_) (fun p _ => ?_) (fun p hp => ?_) ((div_nonneg hXA0 hωp.le).trans hXAd) f
  · unfold Ader
    rw [coef_diagA]
    simp only [BoundedContinuousFunction.coe_mul, BoundedContinuousFunction.coe_neg, Pi.mul_apply, Pi.neg_apply]
    ring
  · rw [hd p]
    calc _ ≤ (1 + e) * (1 / |ω|) := mul_le_mul (norm_a_le_one_add he ω p) (hgg p) (norm_nonneg _) (by linarith)
      _ = (1 + e) / |ω| := by ring
      _ ≤ XA / |ω| := div_le_div_of_nonneg_right h1e hωp.le
      _ ≤ XAd := hXAd
  · rw [hd p]
    calc _ ≤ ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ * (1 / |ω|) *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ :=
          mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hgg p) (norm_nonneg _)) (Finset.sum_nonneg fun _ _ => norm_nonneg _)
      _ = (‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) / |ω| := by ring
      _ ≤ XA / |ω| := div_le_div_of_nonneg_right (hin p hp) hωp.le
      _ ≤ XAd := hXAd
end DSS.NKBindNorm

-- NKBindNums
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindNums
open Metric Set DSS.NKAlgebra DSS.NKFieldWF DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKBoxArith DSS.NKNodes DSS.NKNumbers DSS.NKCenterData DSS.NKWideContr DSS.NKWideB DSS.NKWideOm DSS.NKWideTau5 DSS.NKBindCol DSS.NKBindRes DSS.NKContrNumbers DSS.NKReal DSS.NKWideColumn
theorem wrong_cos_of_check {N d k : ℕ} {c₀ : ℚ} (h : CosCheck N d k c₀) : ¬ ((c₀ : ℝ) + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d) := by
  obtain ⟨hN, hdN, h1, h3, hpos, hc⟩ := h
  have hθ0 : 0 ≤ thetaOf N d k := by unfold thetaOf; positivity
  have hpi : (31416 / 10000 : ℚ) * d / (2 * N) ≤ 2 ^ k * thetaOf N d k := by
    unfold thetaOf
    have : (0 : ℚ) < 2 ^ k := by positivity
    rw [mul_div_cancel₀ _ this.ne']
  have h2 := ezFactor_ge hN hθ0 h1 hpi h3 hpos
  have h4 : ((c₀ + d * N * (2 : ℚ) ^ (-30 : ℤ) : ℚ) : ℝ) ≤ (cosLow (thetaOf N d k) k : ℝ) := by exact_mod_cast hc
  push_cast at h4
  linarith
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_nodeNums_of_bd {a b : ℚ} (ha : 0 ≤ a) {x₀ : ℝ → EOdd ρ} {ek de y1 w1 : ℝ} {r : NodeRow} {E₁ : S ρ} {ρq : ℚ} (hbk0 : 0 ≤ r.bk) (hbk1 : r.bk < 1) (hbk : ek + de ≤ r.bk)
    (hρ : ρ = ρq) {ω₀ : ℝ} (hω : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) (hω0 : ω₀ ≠ 0) (hs : (r.s : ℝ) < 1)
    (hw1 : w1 ≤ r.s * |ω₀|) (hK : 1 / (1 - (r.s : ℝ)) ≤ r.K) (hε : 0 < r.eps1) (hq0 : 0 ≤ r.q) (hq1 : r.q < 1)
    (hK0 : 0 ≤ r.K) (hW0 : 0 ≤ r.Wb) (hZ0 : 0 ≤ r.Zb) (hP0 : 0 ≤ r.Pb) (hE0 : 0 ≤ r.Eb) (hρε : ρq * r.eps1 < 1)
    (hqb : qbRat ρq r.bk r.K r.Wb r.Zb r.Pb r.Eb r.eps1 ≤ r.q) (h : NodeBd (Icc (a : ℝ) b) x₀ ek de y1 w1 r E₁) : ¬ (NodeNums (Icc (a : ℝ) b) x₀ ek de y1 w1) := by
  refine ⟨ω₀, r.s, E₁, r.eps1, r.K, r.Wb, r.Zb, r.Pb, r.Eb, r.q, hω0, hω, hs, hw1, hK, by exact_mod_cast hε, by exact_mod_cast hq0,
    by exact_mod_cast hq1, ?_, h.1, h.2⟩
  intro e' he' hd'
  have hd : |e' - ek| ≤ de := hd'
  exact qb_le_box hρ hbk1 hbk0 (by exact_mod_cast hK0) hW0 hZ0 hP0 hE0 hε.le hρε hqb
    (le_trans (by exact_mod_cast ha) he'.1) (by linarith [(abs_le.1 hd).2])
end DSS.NKBindNums

-- NKBindCol
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindCol
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg DSS.NKContrNumbers DSS.NKWide DSS.NKWideB DSS.NKWideColumn DSS.NKWideTau5
  DSS.NKWideTauNum DSS.NKWideOm DSS.NKFieldWF
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_real_mem_Ell {ϱ : ℝ} (hϱ : 1 < ϱ) {x : ℝ} (hx : |x| ≤ 1) : ¬ ((x : ℂ) ∈ Ell ϱ) := by
  have h0 : 0 < ϱ := by linarith
  have h1 : (0 : ℝ) < (ϱ + ϱ⁻¹) / 2 - 1 := by
    have : ϱ⁻¹ * ϱ = 1 := inv_mul_cancel₀ h0.ne'
    have h2 : 0 < ϱ⁻¹ := inv_pos.2 h0
    nlinarith [sq_nonneg (ϱ - 1), mul_pos h2 (sub_pos.2 hϱ)]
  exact DSS.NKBoxShift.closedBall_subset_Ell (t := 0) hϱ hx h1 (mem_closedBall_self le_rfl)
theorem wrong_near_col {N₀ : ℕ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb y1b z1b r1b kB gH A : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Y1c e Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ y1b ∧ ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧
      ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧ ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A)
    (hq : qEll gH kB z1b Wb r1b < 1)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧ TauFields P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x)
    (p : Idx) (hp : ¬ Even p.2) {τbar mbar c₀ εb : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hτj : ∀ x : ℝ, |x| ≤ 1 → XA * tauY (ρ := ρ) N₀ (c + h * x) x' qt Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx y1x z1x r1x p.1 ≤ τbar * ρ ^ p.1)
    (hnode : ∀ j < N, ‖colV X x₀R (c + h * rnode N j) (colY p hp)‖ ≤ mbar * ρ ^ p.1) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖colV X x₀R (c + h * x) (colY p hp)‖ ≤ ρ ^ p.1 * ((mbar + τbar + εb) / c₀ + εb + τbar)) := by
  have hρ : 0 < ρ := Fact.out
  have hρj : 0 < ρ ^ p.1 := pow_pos hρ _
  have hB := B_colY hC hXO hXO0 hnum hq hh p hp
  have h1 := unit_col_bound hϱ hh hC hX X x₀R (colY p hp) hN hN1 hdN hd1 (B := ρ ^ p.1 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)))
    (most := mbar * ρ ^ p.1) (τ := τbar * ρ ^ p.1) (c₀ := c₀) (ε := εb * ρ ^ p.1) hB (fun y hy => ?_) hnode hc0 hc ?_ hx
  · calc _ ≤ _ := h1
      _ = _ := by field_simp
  · obtain ⟨hhe, E₀, ε, q', Y, ω, hF, hω, hxθ, hx₀, hEball, hP, hEx, hF0, hq0, hFx, hqx, hY, hZ, hEn⟩ := hflds y hy
    have heU : ((c + h * y : ℝ) : ℂ) ∈ Ue ϱ c h := by
      have := mem_Ue (c := c) hh (real_mem_Ell hϱ hy)
      simpa using this
    have h2 := tau_colY hC hhe heU X x₀R hF hω hxθ hx₀ hEball p hp (hXhX y hy) hXA0 (hXA y hy Y ω hxθ) hqt hqC hx' hP hEx hF0 hq0 hFx hqx hY hZ hEn
    exact h2.trans (hτj y hy)
  · calc 2 * (ρ ^ p.1 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b))) * (ϱ⁻¹) ^ d / (ϱ - 1)
        = ρ ^ p.1 * (2 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) * (ϱ⁻¹) ^ d / (ϱ - 1)) := by ring
      _ ≤ ρ ^ p.1 * εb := mul_le_mul_of_nonneg_left hε hρj.le
      _ = εb * ρ ^ p.1 := mul_comm _ _
theorem wrong_omega_col {N₀ : ℕ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb z1b r1b kB gH A Ad bW : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧ ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧
      ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A ∧ ‖AderC ρ e ω‖ ≤ Ad ∧ ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e)))‖ ≤ bW)
    (hq : qEll gH kB z1b Wb r1b < 1)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x')
    {Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFieldsW P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx)
    {wlow τbar mbar c₀ εb : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hwlow : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) → wlow ≤ |ω|)
    (hτj : ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, wlow ≤ |ω| →
      XA * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).1 +
        XAd * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).2 ≤ τbar)
    (hnode : ∀ j < N, ‖colV X x₀R (c + h * rnode N j) colW‖ ≤ mbar) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖colV X x₀R (c + h * x) colW‖ ≤ (mbar + τbar + εb) / c₀ + εb + τbar) := by
  have hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀C (thetaX ρ ((colW : EOdd ρ) : XP ρ)) w‖ ≤
      1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb) := by
    intro w hw
    have hth : thetaX ρ ((colW : EOdd ρ) : XP ρ) = ((0 : S ρ), (1 : ℂ)) := by simp [colW]
    rw [hth]
    exact fcol_bound_om hC hXO hXO0 hnum hq hw hh
  refine unit_col_bound hϱ hh hC hX X x₀R colW hN hN1 hdN hd1 hB (fun y hy => ?_) hnode hc0 hc hε hx
  obtain ⟨hhe, E₀, ε, q', Y, ω, hF, hω, hxθ, hx₀, hEball, hP, hEx, hF0, hZ0, hq0, hFx, hZx, hqx, hY, hEn⟩ := hflds y hy
  have heU : ((c + h * y : ℝ) : ℂ) ∈ Ue ϱ c h := by
    have := mem_Ue (c := c) hh (real_mem_Ell hϱ hy)
    simpa using this
  have h2 := tau_colW hC hhe heU X x₀R hF hω hxθ hx₀ hEball (hXhX y hy) hXA0 hXAd0 (hXA y hy Y ω hxθ) (hXAd y hy Y ω hxθ) hqt hqC hx'
    hP hEx hF0 hZ0 hq0 hFx hZx hqx hY hEn
  exact h2.trans (hτj y hy ω (hwlow y hy Y ω hxθ))
end DSS.NKBindCol

-- NKBindContr
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindContr
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound DSS.NKColumnProg DSS.NKContrNumbers DSS.NKWide DSS.NKWideB DSS.NKWideColumn DSS.NKWideTauNum DSS.NKWideOm
  DSS.NKFieldWF DSS.NKWideContr DSS.NKBindCol DSS.NKCenters
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_e_of_s {a b : ℝ} (hab : a < b) (e : ℝ) : ¬ ((a + b) / 2 + (b - a) / 2 * sOf a b e = e) := by
  unfold sOf
  have : b - a ≠ 0 := by linarith
  field_simp
  ring
theorem wrong_contr_box {a b c h : ℝ} {J M M₂ : ℕ} (hM₂ : Odd M₂) (hab : a < b) (hc : c = (a + b) / 2) (hh : h = (b - a) / 2)
    {N₀ : ℕ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ : ℝ} (hϱ : 1 < ϱ)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb y1b z1b r1b kB gH A Ad bW : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Y1c e Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ y1b ∧ ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧
      ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧ ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A)
    (hnumW : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧ ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧
      ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A ∧ ‖AderC ρ e ω‖ ≤ Ad ∧ ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e)))‖ ≤ bW)
    (hq : qEll gH kB z1b Wb r1b < 1)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ) (hP : P = Icc a b)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x')
    {Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFields P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x)
    (hfldsW : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFieldsW P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx)
    {wlow τbar mbar τbarW mbarW c₀ εb εbW Znear Zw Z : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hwlow : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) → wlow ≤ |ω|)
    (hτj : ∀ (p : Idx), ¬ Even p.2 → p.1 ≤ J + 1 → ∀ x : ℝ, |x| ≤ 1 →
      XA * tauY (ρ := ρ) N₀ (c + h * x) x' qt Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx y1x z1x r1x p.1 ≤ τbar * ρ ^ p.1)
    (hτω : ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, wlow ≤ |ω| →
      XA * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).1 +
        XAd * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).2 ≤ τbarW)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → 0 < p.2 → p.2.natAbs ≤ M₂ → ∀ j < N, ‖colV X x₀R (c + h * rnode N j) (colY p hp)‖ ≤ mbar * ρ ^ p.1)
    (hnodeW : ∀ j < N, ‖colV X x₀R (c + h * rnode N j) colW‖ ≤ mbarW) (hc0 : 0 < c₀)
    (hcos : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb)
    (hεW : 2 * (1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εbW)
    (hZn : (mbar + τbar + εb) / c₀ + εb + τbar ≤ Znear) (hZw : (mbarW + τbarW + εbW) / c₀ + εbW + τbarW ≤ Zw)
    {ef qq Zwide : ℝ} (hqq : qq < 1)
    (hF : ∀ e ∈ P, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧ (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ qq ∧ ‖cOf ρ E₀‖ ≤ cn ∧
      ‖Wof ρ (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Wn ∧
      ‖Gof ρ (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x₀R e : XP ρ)).1‖ ≤ y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x₀R e : XP ρ)).2
        (thetaX ρ (x₀R e : XP ρ)).1 E₀))‖ ≤ z1)
    (hef : ∀ e ∈ P, 0 ≤ e ∧ e ≤ ef) (hW : ∀ e ∈ P, WideAt X x₀R P J M M₂ Zwide e)
    (hrefX : ∀ e ∈ P, ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hrefx : ∀ e ∈ P, reflOdd (x₀R e) = x₀R e)
    (hZ : max (max Znear Zwide) (max (zHigh ρ J ef cn Wn Gn y1 z1 qq) Zw) ≤ Z) : ¬ (∀ e ∈ Icc a b, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤ Z) := by
  subst hP hc hh
  have hρ : 0 < ρ := Fact.out
  have hmain := contr_of_near_high_wide_pos (Znear := Znear) (Zw := Zw) X x₀R (Icc a b) J M₂ M hM₂ hqq hef hF
    (fun p hp hpJ hμ hμM e he => ?_) hW (fun e he => ?_) hrefX hrefx
  · intro e he
    exact (hmain e he).trans hZ
  · have hs := abs_sOf_le hab he
    have h1 := near_col (c := (a + b) / 2) (h := (b - a) / 2) hϱ (by linarith) hC hX hXO hXO0 hnum hq X x₀R (Icc a b) hXhX hXA0 hXA hqt hqC hx'
      hflds p hp (τbar := τbar) (mbar := mbar) (c₀ := c₀) (εb := εb) hN hN1 hdN hd1 (hτj p hp hpJ) (hnode p hp hpJ hμ hμM) hc0 hcos hε hs
    rw [e_of_s hab e] at h1
    exact h1.trans (by rw [mul_comm]; exact mul_le_mul_of_nonneg_right hZn (pow_pos hρ _).le)
  · have hs := abs_sOf_le hab he
    have h1 := omega_col (c := (a + b) / 2) (h := (b - a) / 2) hϱ (by linarith) hC hX hXO hXO0 hnumW hq X x₀R (Icc a b) hXhX hXA0 hXAd0 hXA hXAd
      hqt hqC hx' hfldsW (wlow := wlow) (τbar := τbarW) (mbar := mbarW) (c₀ := c₀) (εb := εbW) hN hN1 hdN hd1 hwlow hτω hnodeW hc0 hcos hεW hs
    rw [e_of_s hab e] at h1
    exact h1.trans hZw
end DSS.NKBindContr

-- NKBindRes
set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000
namespace DSS.NKBindRes
open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg DSS.NKWide DSS.NKWideTau2 DSS.NKWideTau5 DSS.NKWideTau DSS.NKFieldWF
  DSS.NKBindCol
variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {U : Set ℂ}
theorem wrong_holo_FJ (h : CNums N₀ U x₀ E₁ ε₁ q R') : ¬ (DifferentiableOn ℂ (fun e => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ e)) U) := by
  intro e he
  have hn := h.isOpen.mem_nhds he
  have hre : (gam ρ N₀ x₀ E₁ ε₁ e).2.1.2.re ≠ 0 := (h.good e he).1
  have hcd := contDiffAt_FJ (ρ := ρ) hre
  have hg := (differentiableOn_gam h e he).differentiableAt hn
  exact ((hcd.differentiableAt (by simp)).comp e hg).differentiableWithinAt
theorem wrong_fres_holo {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) : ¬ (DifferentiableOn ℂ (fres ρ N₀ E₁ ε₁ Xh c h x₀) (Ell ϱ)) := by
  intro s hs
  have hn : Ell ϱ ∈ nhds s := (isOpen_Ell hϱ).mem_nhds hs
  have he : (c : ℂ) + h * s ∈ Ue ϱ c h := mem_Ue hh hs
  have h1 : DifferentiableAt ℂ (fun e => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ e)) ((c : ℂ) + h * s) :=
    (holo_FJ hC).differentiableAt ((isOpen_Ue hϱ c h).mem_nhds he)
  have h2 : DifferentiableAt ℂ (fun s : ℂ => (c : ℂ) + h * s) s := by fun_prop
  have h3 : DifferentiableAt ℂ (fun s : ℂ => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ ((c : ℂ) + h * s))) s :=
    DifferentiableAt.comp (g := fun e => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ e)) s h1 h2
  exact ((hX.differentiableAt hn).clm_apply ((thetaX ρ).symm.differentiableAt.comp s h3)).differentiableWithinAt
theorem wrong_B_F {ϱ c h : ℝ} (hh : 0 < h) {Xh : ℂ → XP ρ →L[ℂ] XP ρ} {XO : ℝ} (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {Yb Gb A : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖Y‖ ≤ Yb ∧
      ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧ ‖AopC ρ e ω‖ ≤ A ∧
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0) : ¬ (∀ w ∈ Ell ϱ, ‖fres ρ N₀ E₁ ε₁ Xh c h x₀ w‖ ≤ XO * (Yb + A * Gb)) := by
  intro w hw
  have hwU : (c : ℂ) + h * w ∈ Ue ϱ c h := mem_Ue hh hw
  obtain ⟨Y, ω, hx, hY, hG, hA, hcon⟩ := hnum _ hwU
  have hF : FJ ρ (gam ρ N₀ x₀ E₁ ε₁ ((c : ℂ) + h * w)) =
      (Y - AopC ρ ((c : ℂ) + h * w) ω (Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ ((c : ℂ) + h * w) (x₀ ((c : ℂ) + h * w)))), 0) := by
    simp only [FJ, gam, FgenC, hx, hcon]
  unfold fres
  rw [hF]
  have hn : ‖(thetaX ρ).symm (Y - AopC ρ ((c : ℂ) + h * w) ω (Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ ((c : ℂ) + h * w) (x₀ ((c : ℂ) + h * w)))), 0)‖ ≤
      Yb + A * Gb := by
    rw [norm_XP]
    simp only [ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero]
    refine (norm_sub_le _ _).trans (add_le_add hY ?_)
    exact ((AopC ρ _ ω).le_opNorm _).trans (mul_le_mul hA hG (norm_nonneg _) (by linarith [(norm_nonneg _).trans hA]))
  exact ((Xh w).le_opNorm _).trans (mul_le_mul (hXO w hw) hn (norm_nonneg _) hXO0)
theorem wrong_G_gap {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y E Et : S ρ} (hE : E = Phi ρ e (ω : ℂ) Y E)
    (hEt : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) {qt : ℝ} (hqt : qt < 1)
    (hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E - Et‖) {x' : ℝ} (hx' : 1 < x')
    {Px Ex : ℝ} (hP : Bd (uW (ρ * x') 0) Px (Pof ρ e (ω : ℂ) Y E)) (hEx : Bd (uW (ρ * x') 0) Ex E) {nY nc nZ : ℝ}
    (hY : ‖Y‖ ≤ nY) (hc : ‖cOf ρ E‖ ≤ nc) (hZ : ‖Zof ρ (ω : ℂ) Y E‖ ≤ nZ) : ¬ (‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ dGF ρ x' (e1 e) qt Px Ex nY nc nZ N₀) := by
  have hE0 : ‖Et - E‖ ≤ dEnum ρ x' (e1 e) qt Px Ex N₀ := delta_E he hE hEt hqt hlip hx' hP hEx
  set dE := dEnum ρ x' (e1 e) qt Px Ex N₀ with hdE
  have hρ : 0 < ρ := Fact.out
  have hdE0 : 0 ≤ dE := (norm_nonneg _).trans hE0
  have hdc := c_diff E Et hE0
  have hdc' : ‖cOf ρ Et - cOf ρ E‖ ≤ dcnum ρ nc dE :=
    hdc.trans (mul_le_mul_of_nonneg_right hc (by have := Real.exp_pos (ρ / 2 * dE); positivity))
  set dc := dcnum ρ nc dE with hdc_def
  have hdW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dc * nY := (W_diff Y E Et hdc').trans (mul_le_mul_of_nonneg_left hY ((norm_nonneg _).trans hdc'))
  have hdZ : ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dc * nY / ρ := Z_diff hω Y E Et hdW
  have := G_diff (ω : ℂ) Y E Et hdc' hdZ hZ
  refine this.trans ?_
  unfold dGF dGnum
  have := mul_le_mul_of_nonneg_right hc ((norm_nonneg _).trans hdZ)
  linarith
theorem wrong_tau_F (hCN : CNums N₀ U x₀ E₁ ε₁ q R') {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1)
    (heU : ((c + h * x : ℝ) : ℂ) ∈ U) (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q' : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q')
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁) {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nc nZ : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    (hY : ‖Y‖ ≤ nY) (hc : ‖cOf ρ E₀‖ ≤ nc) (hZ : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ) : ¬ (‖((X (c + h * x) (Fodd ρ (c + h * x) (parityPres (c + h * x)) (x₀R (c + h * x))) : EOdd ρ) : XP ρ) -
        fres ρ N₀ E₁ ε₁ Xh c h x₀ (x : ℂ)‖ ≤ XA * dGF ρ x' (e1 (c + h * x)) qt Px Ex nY nc nZ N₀) := by
  set e := c + h * x with he
  have hFc := hF.toFieldContr
  have hEfix : Efix ρ e (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 = E₀ := Efix_at hFc
  have heU' : (e : ℂ) ∈ U := heU
  set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
  have hR0 : dist (x₀ (e : ℂ)) (x₀ (e : ℂ)) < R' := by simpa using hCN.R_pos
  obtain ⟨hEtball, hEtfix0⟩ := EfT_spec hCN heU' hR0
  have hEtfix : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et := by
    calc Et = PhiT ρ N₀ (e : ℂ) (x₀ (e : ℂ)).2 (x₀ (e : ℂ)).1 Et := hEtfix0
      _ = _ := by rw [hx₀]
  have hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E₀ - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E₀ - Et‖ := by
    have := (hCN.lip (e : ℂ) heU' (x₀ (e : ℂ)) hR0).dist_le_mul E₀ hEball Et hEtball
    rw [Real.coe_toNNReal q hCN.q_nonneg, hx₀] at this
    simpa [dist_eq_norm, hqC] using this
  have hEfix' : E₀ = Phi ρ e (ω : ℂ) Y E₀ := by
    have := hFc.fix; rw [hxθ] at this; simpa using this
  have hG := G_gap (N₀ := N₀) ⟨hhe.1, hhe.2⟩ hω hEfix' hEtfix hqt hlip hx' hP hEx hY hc hZ
  have hee : ((c : ℂ) + h * (x : ℂ)) = (e : ℂ) := by rw [he]; push_cast; ring
  have hF1 : ((Fodd ρ e (parityPres e) (x₀R e) : EOdd ρ) : XP ρ) = (thetaX ρ).symm (Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀),
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) := by
    show Fx ρ e (x₀R e : XP ρ) = _
    unfold Fx Fmap Fgen
    rw [hxθ] at hEfix ⊢
    simp only [hEfix]
  have hF2 : FJ ρ (gam ρ N₀ x₀ E₁ ε₁ ((c : ℂ) + h * (x : ℂ))) = (Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et),
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) := by
    have hEt' : EfT ρ N₀ E₁ ε₁ (e : ℂ) (Y, (ω : ℂ)) = Et := by rw [hEt, hx₀]
    rw [hee]
    simp only [FJ, gam, FgenC, hx₀, AopC_real, hEt']
  unfold fres
  rw [hF2, ← hXhX, hF1, ← map_sub, ← map_sub]
  have : ((Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀), Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) : S ρ × ℂ) -
      (Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et), Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) =
      (Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀), 0) := by
    rw [map_sub]; ext <;> simp
  rw [this]
  exact (hXA _).trans (mul_le_mul_of_nonneg_left hG hXA0)
theorem wrong_bound_prog_gen {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {ϱ B most τ c₀ ε : ℝ} {N d : ℕ}
    (hϱ : 1 < ϱ) (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d) {f : ℂ → V} (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (g : ℝ → V) (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖g x - f (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖g (rnode N j)‖ ≤ most) (hc0 : 0 < c₀) (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖g x‖ ≤ (most + τ + ε) / c₀ + ε + τ) := by
  have h1 := box_bound_prog hN hN1 hdN hd1 (m := most + τ) hϱ hf hB (fun j hj => by
    have := hτ (rnode N j) (abs_rnode_le N j)
    have h2 := hnode j hj
    calc ‖f (rnode N j : ℂ)‖ ≤ ‖g (rnode N j)‖ + ‖g (rnode N j) - f (rnode N j : ℂ)‖ := by
          calc _ = ‖g (rnode N j) - (g (rnode N j) - f (rnode N j : ℂ))‖ := by congr 1; abel
            _ ≤ _ := norm_sub_le _ _
      _ ≤ most + τ := add_le_add h2 this) hc0 hc hε hx
  have h3 := hτ x hx
  calc ‖g x‖ ≤ ‖f (x : ℂ)‖ + ‖g x - f (x : ℂ)‖ := by
        calc _ = ‖f (x : ℂ) + (g x - f (x : ℂ))‖ := by congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (most + τ + ε) / c₀ + ε + τ := by linarith
theorem wrong_res_col {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ} (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO)
    {Yb Gb A : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖Y‖ ≤ Yb ∧
      ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧ ‖AopC ρ e ω‖ ≤ A ∧
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x')
    {Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFields P x₀R x₀ E₁ ε₁ (c + h * x) x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x)
    {τbar mbar c₀ εb : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hτj : ∀ x : ℝ, |x| ≤ 1 → XA * dGF ρ x' (e1 (c + h * x)) qt Px Ex nY cn nZ N₀ ≤ τbar)
    (hnode : ∀ j < N, ‖X (c + h * rnode N j) (Fodd ρ (c + h * rnode N j) (parityPres (c + h * rnode N j)) (x₀R (c + h * rnode N j)))‖ ≤ mbar)
    (hc0 : 0 < c₀) (hcos : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (XO * (Yb + A * Gb)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb) {x : ℝ} (hx : |x| ≤ 1) : ¬ (‖X (c + h * x) (Fodd ρ (c + h * x) (parityPres (c + h * x)) (x₀R (c + h * x)))‖ ≤ (mbar + τbar + εb) / c₀ + εb + τbar) := by
  have h1 := bound_prog_gen (V := XP ρ) (f := fres ρ N₀ E₁ ε₁ Xh c h x₀) (B := XO * (Yb + A * Gb)) (τ := τbar) hϱ hN hN1 hdN hd1
    (fres_holo hϱ hh hC hX) (B_F hh hXO hXO0 hnum)
    (fun x => ((X (c + h * x) (Fodd ρ (c + h * x) (parityPres (c + h * x)) (x₀R (c + h * x))) : EOdd ρ) : XP ρ))
    (fun y hy => ?_) (fun j hj => hnode j hj) hc0 hcos hε hx
  · exact h1
  · obtain ⟨hhe, E₀, ε, q', Y, ω, hF, hω, hxθ, hx₀, hEball, hP, hEx, hF0, hq0, hFx, hqx, hY, hZ, hEn⟩ := hflds y hy
    have heU : ((c + h * y : ℝ) : ℂ) ∈ Ue ϱ c h := by
      have := mem_Ue (c := c) hh (real_mem_Ell hϱ hy)
      simpa using this
    exact (tau_F hC hhe heU X x₀R hF hω hxθ hx₀ hEball (hXhX y hy) hXA0 (hXA y hy Y ω hxθ) hqt hqC hx' hP hEx hY
      (DSS.NKWideTauNum.norm_Bd_uW0 hF0.c rfl) hZ).trans (hτj y hy)
end DSS.NKBindRes

-- NKBindBox
set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000
namespace DSS.NKBindBox
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKReal
  DSS.NKFieldWF DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKCenterData DSS.NKBoxLocal DSS.NKBoxCover DSS.NKBindForm
  DSS.NKBindOne DSS.NKNodes DSS.NKCheb DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound DSS.NKWideB DSS.NKWideColumn DSS.NKWideOm
  DSS.NKWideContr DSS.NKContrNumbers DSS.NKBindCol DSS.NKBindRes DSS.NKBindNums DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindNorm
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_box_certificate (n : BoxNumbers) (hn : n.Check ρ) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (E₁ : S ρ)
    -- the center and the stored matrices
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hreal : ∀ k, reflOdd (cx k) = cx k)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hMrefl : ∀ k, ∀ i ∈ blockCo n.J n.M, ∀ q ∈ blockCo n.J n.M, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q))
    -- the nodes' neighborhoods (row 76)
    (hnodesB : ∀ i < n.N, ∃ E₁ : S ρ, NodeBd (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b)
      (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
      (((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) (n.y1.getD i 0) (n.w1.getD i 0)
      (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) E₁)
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) +
      n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) +
      n.R' ≤ n.w1.getD i 0)
    -- the ellipse
    (hC : CNums n.N₀ (Ue (n.vr : ℝ) n.c n.h) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1 n.fld.qt n.R')
    (hnum : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW ∧
      ‖Y‖ ≤ n.ell.Yb ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (hXAcol : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i (some p)‖ ≤ n.ell.XA)
    -- the real field at each real e
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFields (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nZ n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x)
    (hfldsW : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFieldsW (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x n.fld.Zn n.fld.Zx)
    -- the values at the nodes (the program's ball arithmetic)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ n.J + 1 → 0 < p.2 → p.2.natAbs ≤ n.M₂ → ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) (colY p hp)‖ ≤ n.near.m * ρ ^ p.1)
    (hnodeW : ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) colW‖ ≤ n.omc.m)
    (hnodeR : ∀ j < n.N, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * rnode n.N j)
      (Fodd ρ (n.c + n.h * rnode n.N j) (parityPres (n.c + n.h * rnode n.N j)) (chebPoly n.K cx n.a n.b (n.c + n.h * rnode n.N j)))‖ ≤ n.resc.m)
    -- the columns far from the block
    (hF : ∀ e ∈ Icc (n.a : ℝ) n.b, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE (Icc (n.a : ℝ) n.b) e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ n.qq ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧
      ‖Wof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Wn ∧
      ‖Gof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1‖ ≤ n.fld.y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
        (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀))‖ ≤ n.fld.z1)
    (hW : ∀ e ∈ Icc (n.a : ℝ) n.b, WideAt (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b)
      n.J n.M n.M₂ n.Zwide e)
    -- the second derivative (the program's `C`, nk_box.py:134 `curvature`)
    (hcurv : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖) : ¬ (BoxConcl ρ n cx) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρn : (n.rho : ℝ) = ρ := hn.hρ
  have hvr : (1 : ℝ) < n.vr := by exact_mod_cast hn.hvr
  have hc0 : (0 : ℝ) < n.c₀ := by exact_mod_cast hn.hc0
  have hcos := cos_of_check hn.hcos
  have hcosR := cos_of_check hn.hcosR
  have hc0R : (0 : ℝ) < n.c₀R := by exact_mod_cast hn.hc0R
  have hrefX : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ v : EOdd ρ, XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e (reflOdd v) =
      reflOdd (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e v) := fun e _ v =>
    XPoly_refl (blockCo_refl _ _) (blockCo_odd _ _) hMrefl _ _ e v
  have hrefx : ∀ e ∈ Icc (n.a : ℝ) n.b, reflOdd (chebPoly n.K cx n.a n.b e) = chebPoly n.K cx n.a n.b e :=
    fun e _ => reflOdd_chebPoly _ _ hreal _ _ _
  have hXO : ∀ w ∈ Ell (n.vr : ℝ), ‖XhPoly (ρ := ρ) n.K' (blockCo n.J n.M) Mat w‖ ≤ n.ell.XO := fun w hw =>
    (XhPoly_norm_le hvr hn.hK' (blockCo_odd n.J n.M) hnM hw).trans hn.hXO
  have hXd : DifferentiableOn ℂ (XhPoly (ρ := ρ) n.K' (blockCo n.J n.M) Mat) (Ell (n.vr : ℝ)) :=
    (XhPoly_differentiable _ _ _).differentiableOn
  have hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) (w : XP ρ) =
      ((XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * x) w : EOdd ρ) : XP ρ) := fun x _ w =>
    XhPoly_real hab' n.K' (blockCo n.J n.M) Mat x w
  have hnum1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, -, -, -, -⟩ := hnum e he
    exact ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10⟩
  have hnumW1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, -, -⟩ := hnum e he
    exact ⟨Y, ω, h1, h2, h3, h4, h6, h7, h8, h9, h10, h11, h12⟩
  have hnumF1 : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧ ‖Y‖ ≤ n.ell.Yb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖AopC ρ e ω‖ ≤ n.ell.A ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0 := by
    intro e he
    obtain ⟨Y, ω, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14⟩ := hnum e he
    exact ⟨Y, ω, h1, h13, h4, h10, h14⟩
  have hZn' : ((n.near.m : ℝ) + n.near.τ + n.near.ε) / n.c₀ + n.near.ε + n.near.τ ≤ n.near.Z := by exact_mod_cast hn.hZn
  have hZw' : ((n.omc.m : ℝ) + n.omc.τ + n.omc.ε) / n.c₀ + n.omc.ε + n.omc.τ ≤ n.omc.Z := by exact_mod_cast hn.hZw
  have hRr' : ((n.resc.m : ℝ) + n.resc.τ + n.resc.ε) / n.c₀R + n.resc.ε + n.resc.τ ≤ n.R := by exact_mod_cast hn.hRr
  have hh0 : 0 < n.h := by unfold BoxNumbers.h; linarith
  have hwlow : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      (n.fld.wlow : ℝ) ≤ |ω| := by
    intro x hx Y ω hY
    have hmem : n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := by
      have := abs_le.1 hx
      unfold BoxNumbers.c BoxNumbers.h
      constructor <;> nlinarith [this.1, this.2]
    have h1 := floor_le n.om cx homegas hab' hmem
    rw [hn.hlen] at h1
    rw [omegaR_apply, hY] at h1
    simp only [Complex.ofReal_re] at h1
    have hw0 : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ) := by exact_mod_cast hn.hwlow
    exact hw0.trans h1
  have hmem : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (n.c + n.h * x) (ω : ℂ) f, 0))‖ ≤ n.ell.XA * ‖f‖ := by
    intro x hx Y ω hY f
    have hw := hwlow x hx Y ω hY
    have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
    have hωne : ω ≠ 0 := fun h => by rw [h, abs_zero] at hw; linarith
    have hex := hmem x hx
    have h1e : 1 + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hn.hXA1; have := hex.2.trans hn.hef; linarith
    exact hXA_of_cols hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne h1e (hXAcol x hx Y ω hY) f
  have hXAd : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖XhPoly n.K' (blockCo n.J n.M) Mat (x : ℂ) ((thetaX ρ).symm (Ader ρ (n.c + n.h * x) (ω : ℂ) f, 0))‖ ≤ n.ell.XAd * ‖f‖ := by
    intro x hx Y ω hY f
    have hw := hwlow x hx Y ω hY
    have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
    have hωne : ω ≠ 0 := fun h => by rw [h, abs_zero] at hw; linarith
    have hex := hmem x hx
    have h1e : 1 + (n.c + n.h * x) ≤ (n.ell.XA : ℝ) := by
      have := hn.hXA1; have := hex.2.trans hn.hef; linarith
    have hXAd' : (n.ell.XA : ℝ) / |ω| ≤ n.ell.XAd := by
      have h0 : (0 : ℝ) ≤ n.ell.XA := by exact_mod_cast hn.hXA0
      exact (div_le_div_of_nonneg_left h0 hw0 hw).trans (by exact_mod_cast hn.hXAdw)
    exact hXAd_of_cols hn.hK' (blockCo_odd n.J n.M) Mat (x : ℂ) (le_trans (by exact_mod_cast hn.ha) hex.1) hωne h1e hXAd'
      (hXAcol x hx Y ω hY) f
  have hZc := contr_box (ρ := ρ) (a := n.a) (b := n.b) (c := n.c) (h := n.h) (J := n.J) (M := n.M) (M₂ := n.M₂) hn.hM₂ hab' rfl rfl
    (N₀ := n.N₀) (x₀C := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) (E₁ := E₁) (ε₁ := n.eps1)
    (q := n.fld.qt) (R' := n.R') hvr hC hXd hXO (by exact_mod_cast hn.hXO0) hnum1 hnumW1 hn.hq (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b)
    (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b) rfl hXhX (by exact_mod_cast hn.hXA0) (by exact_mod_cast hn.hXAd0) hXA hXAd (by exact_mod_cast hn.hqt) rfl (by exact_mod_cast hn.hx') hflds hfldsW
    (N := n.N) (d := n.d) (by have := hn.hN2; omega) hn.hN1000 hn.hcos.2.1 hn.hd1 hwlow
    (fun p hp hpJ x hx => hn.hτn x hx p.1 hpJ) (fun x hx ω hω => hn.hτw x hx ω hω) hnode hnodeW hc0 hcos hn.hεn hn.hεw hZn' hZw' (by exact_mod_cast hn.hqq)
    hF (fun e he => ⟨le_trans (by exact_mod_cast hn.ha) he.1, he.2.trans hn.hef⟩) hW hrefX hrefx hn.hZ
  have hres : ∀ e ∈ Icc (n.a : ℝ) n.b, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e
      (Fodd ρ e (parityPres e) (chebPoly n.K cx n.a n.b e))‖ ≤ (n.R : ℝ) := by
    intro e he
    have hs := abs_sOf_le hab' he
    have h1 := res_col (ρ := ρ) (N₀ := n.N₀) (x₀ := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) (E₁ := E₁)
      (ε₁ := n.eps1) (q := n.fld.qt) (R' := n.R') (ϱ := n.vr) (c := n.c) (h := n.h) hvr hh0 hC hXd hXO (by exact_mod_cast hn.hXO0)
      hnumF1 (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b) hXhX
      (by exact_mod_cast hn.hXA0) hXA (by exact_mod_cast hn.hqt) rfl (by exact_mod_cast hn.hx') hflds
      (τbar := n.resc.τ) (mbar := n.resc.m) (c₀ := n.c₀R) (εb := n.resc.ε) (N := n.N) (d := n.dR) (by have := hn.hN2; omega) hn.hN1000
      hn.hcosR.2.1 hn.hd1R (fun x hx => hn.hτr x hx) hnodeR hc0R hcosR hn.hεr hs
    have hce : n.c + n.h * sOf (n.a : ℝ) n.b e = e := e_of_s hab' e
    rw [hce] at h1
    exact h1.trans hRr'
  have hnodes : ∀ i < n.N, NodeNums (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b)
      (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
      (((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) (n.y1.getD i 0) (n.w1.getD i 0) := by
    intro i hi
    obtain ⟨E₁', hE⟩ := hnodesB i hi
    obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10, h11, h12, h13, h14, h15, h16, h17⟩ := hn.hrows i hi
    refine nodeNums_of_bd (ρq := n.rho) hn.ha h15 h16 h17 hρn.symm ?_ h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hE
    have hek := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i)
    rw [DSS.NKBoxCover.sOf_node hab'] at hek
    rw [← omegaR_apply, hek]
    rw [show (∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) =
      ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) from rfl]
    push_cast
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
    simp
  have hmin : ∀ i < n.N, ∀ k : ℕ, 0 ≤ min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) := fun i hi k =>
    le_min (by norm_num) (mul_nonneg (by positivity) (mul_nonneg (gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi).le
      (by have : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
          linarith)))
  have hbox : BoxHypL (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (n.R : ℝ) n.Z n.C n.r := by
    exact boxHypL_of_nodes (R' := (n.R' : ℝ)) hab' (by exact_mod_cast hn.ha) (by exact_mod_cast hn.hb) hn.hN2 hn.hN1000
      (by exact_mod_cast hn.hη) cx (fun k => blockOp (dl k) (blockCo n.J n.M) (Mat k)) (by exact_mod_cast hn.hRR)
      (fun i => (n.y1.getD i 0 : ℝ)) (fun i => (n.w1.getD i 0 : ℝ)) hnodes
      (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hy i hi))
      (fun i hi => (add_le_add (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (hmin i hi k)) le_rfl).trans (hw i hi))
      (fun e _ => idfin_XPoly hn.hK' (blockCo n.J n.M) Mat _ _ e) hres hZc hcurv
  have hc : Closes (n.R : ℝ) n.Z n.C n.r := (Nums.check_iff ⟨n.R, n.Z, n.C, n.r⟩).1 hn.hclose
  have hgap := gap_of_floor n.om cx homegas hab' hn.hr1 hn.hfloor
  rw [hn.hlen] at hgap
  obtain ⟨z, hzc, hz, hs⟩ := boxHypL_branch_smooth hbox hc (continuous_chebPoly _ _ _ _).continuousOn
    (continuous_chebPoly _ _ _ _).continuousOn (fun e _ => reflOdd_chebPoly _ _ hreal _ _ _) hgap
  exact ⟨z, hzc, hz, hs⟩
end DSS.NKBindBox

-- NKBindJoin
set_option linter.unusedSectionVars false
namespace DSS.NKBindJoin
open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKCert DSS.NKBox DSS.NKReal DSS.NKFinalSmooth DSS.NKCenters DSS.NKBindNums DSS.NKBindBox
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_box_join {n₁ n₂ : BoxNumbers} (hb : n₁.b = n₂.a) (hab₁ : n₁.a ≤ n₁.b) (hab₂ : n₂.a ≤ n₂.b)
    {cx₁ cx₂ : ℕ → EOdd ρ} (h₁ : BoxConcl ρ n₁ cx₁) (h₂ : BoxConcl ρ n₂ cx₂)
    (hjoin : dist (chebPoly n₁.K cx₁ n₁.a n₁.b (n₁.b : ℝ)) (chebPoly n₂.K cx₂ n₂.a n₂.b (n₁.b : ℝ)) + n₁.r ≤ n₂.r ∨
      dist (chebPoly n₁.K cx₁ n₁.a n₁.b (n₁.b : ℝ)) (chebPoly n₂.K cx₂ n₂.a n₂.b (n₁.b : ℝ)) + n₂.r ≤ n₁.r) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc (n₁.a : ℝ) n₂.b) ∧
      (∀ e ∈ Icc (n₁.a : ℝ) n₁.b, UniqueZero (Fodd ρ e (parityPres e)) (chebPoly n₁.K cx₁ n₁.a n₁.b e) (n₁.r : ℝ) (z e)) ∧
      (∀ e ∈ Icc (n₂.a : ℝ) n₂.b, UniqueZero (Fodd ρ e (parityPres e)) (chebPoly n₂.K cx₂ n₂.a n₂.b e) (n₂.r : ℝ) (z e)) ∧
      ∀ e ∈ Icc (n₁.a : ℝ) n₂.b, RealSolution ρ e (z e) ∧ SmoothSol ρ e (z e)) := by
  obtain ⟨z₁, hc₁, hu₁, hs₁⟩ := h₁
  obtain ⟨z₂, hc₂, hu₂, hs₂⟩ := h₂
  have hbr : (n₁.b : ℝ) = n₂.a := by exact_mod_cast hb
  have hb₁ : (n₁.b : ℝ) ∈ Icc (n₁.a : ℝ) n₁.b := ⟨by exact_mod_cast hab₁, le_rfl⟩
  have hb₂ : (n₁.b : ℝ) ∈ Icc (n₂.a : ℝ) n₂.b := ⟨hbr.ge, by rw [hbr]; exact_mod_cast hab₂⟩
  have heq : z₁ n₁.b = z₂ n₁.b := by
    refine (hu₁ _ hb₁).eq_of_subset_or (hu₂ _ hb₂) ?_
    rcases hjoin with h | h
    · exact Or.inl (subset_of_dist (by exact_mod_cast h))
    · exact Or.inr (subset_of_dist (by rw [dist_comm] at h; exact_mod_cast h))
  have hc₂' : ContinuousOn z₂ (Icc (n₁.b : ℝ) n₂.b) := by rw [hbr]; exact hc₂
  obtain ⟨z, hzc, hz1, hz2⟩ := paste_Icc (a := (n₁.a : ℝ)) (b := n₁.b) (c := n₂.b) (by exact_mod_cast hab₁)
    (by rw [hbr]; exact_mod_cast hab₂) hc₁ hc₂' heq
  have hz2' : ∀ e ∈ Icc (n₂.a : ℝ) n₂.b, z e = z₂ e := fun e he => hz2 e (by rw [hbr]; exact he)
  refine ⟨z, hzc, fun e he => ?_, fun e he => ?_, fun e he => ?_⟩
  · rw [hz1 e he]; exact hu₁ e he
  · rw [hz2' e he]; exact hu₂ e he
  · rcases le_or_gt e n₁.b with h | h
    · rw [hz1 e ⟨he.1, h⟩]; exact hs₁ e ⟨he.1, h⟩
    · have : e ∈ Icc (n₂.a : ℝ) n₂.b := ⟨by rw [← hbr]; exact h.le, he.2⟩
      rw [hz2' e this]; exact hs₂ e this
end DSS.NKBindJoin

