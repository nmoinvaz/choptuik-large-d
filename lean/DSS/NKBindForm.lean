import DSS.NKWideContr
import DSS.NKWideRefl
import DSS.NKIdFin
import DSS.NKColumnBound
import DSS.NKBoxCover


/-!
# `X′` of a box from its stored matrices (proof/A_all.md §7 "The center and the inverse are polynomials"; nk_point.py:254-270; #1329, leanbind)

`X′(e) = Σ_{k<K} T_k(s) X_k` (`XPoly`, `NKCenters.chebPoly`). Each `X_k` (`blockOp`) is `δ_k` (`dl`: 1 for `k = 0`, else 0) outside the block
`S` and the stored matrix `M k` on it, in the units of the norm (`coordL i` is `ρ^j Y_{jμ}` or `ω`, `unitV i` the unit vector, `coordL_unitV`):
`X_k v = δ_k v + Σ_{i∈S} (Σ_{q∈S} (M k i q − δ_k [i = q]) coordL q v) unitV i`. From that form alone:

* `idfin_XPoly`: `X′ = 1 + finite rank` (the field `idfin` of `BoxHyp`);
* `XPoly_out`, `hXout_of_form`: `X′` fixes every vector with no coordinate in the block and no `ω` (`hXout` of `wide_column`);
* `blockOpX`, `XhPoly`: the same block operators on all of `XP ρ`, `X̂(s) = Σ_k T_k(s) X̂_k` for complex `s` (entire); `XhPoly_real`: at real `s = x` it
  extends `X′(c + h x)` (`hXhX`).
* `XPoly_refl`: `X′(e)` commutes with `reflOdd` at real `e` when `M k (refl i) (refl q) = conj (M k i q)` on the block (nk_point.py:254-270
  makes the stored matrix commute with the reflection; `hrefX`).

The matrices are the stored ones: the hypothesis is only their form (a finite block, `S` closed under the reflection `blockCo_refl`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKBindForm

open Metric Set DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKCenters DSS.NKIdFin DSS.NKCert Polynomial.Chebyshev

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The block's coordinates: `some p` the harmonic `p`, `none` the frequency `ω`. -/
abbrev Co := Option Idx

/-- Odd harmonics and `ω`: the coordinates of `EOdd`. -/
def OddCo : Co → Prop
  | some p => ¬ Even p.2
  | none => True

/-- The coordinate of `v` at `i` in units of the norm: `ρ^j Y_{jμ}`, or `ω`. -/
noncomputable def coordL : Co → EOdd ρ →L[ℂ] ℂ
  | some p => ((ρ ^ p.1 : ℝ) : ℂ) • ((Alg.coef p).comp ((ContinuousLinearMap.fst ℂ (S ρ) ℂ).comp
      ((thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ).comp (Xodd ρ).subtypeL)))
  | none => (ContinuousLinearMap.snd ℂ (S ρ) ℂ).comp ((thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ).comp (Xodd ρ).subtypeL)

/-- The unit vector of norm one at `i`: `ρ^{-j} u^j e^{iμθ}`, or `(0, 1)`. -/
noncomputable def unitV : Co → EOdd ρ
  | some p => (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) • colY' p
  | none => colW

theorem coordL_some (p : Idx) (v : EOdd ρ) :
    coordL (some p) v = ((ρ ^ p.1 : ℝ) : ℂ) * Alg.coef p (thetaX ρ (v : XP ρ)).1 := rfl

theorem coordL_none (v : EOdd ρ) : coordL none v = (thetaX ρ (v : XP ρ)).2 := rfl

theorem thetaX_unitV_some (p : Idx) :
    thetaX ρ ((unitV (some p) : EOdd ρ) : XP ρ) =
      (((Fin1.single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) : Fin1 (wt ρ 0)) : S ρ), 0) ∨ Even p.2 := by
  by_cases hp : Even p.2
  · exact Or.inr hp
  · left
    have := coe_colY' (ρ := ρ) p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) (fun h => absurd h hp)
    simp only [unitV]
    rw [this]
    simp

theorem coordL_unitV {j i : Co} (hj : OddCo j) (hi : OddCo i) :
    coordL (ρ := ρ) j (unitV i) = if j = i then 1 else 0 := by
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


theorem norm_unitV {i : Co} (hi : OddCo i) : ‖unitV (ρ := ρ) i‖ = 1 := by
  have hρ : 0 < ρ := Fact.out
  cases i with
  | none => exact norm_colW
  | some p =>
    simp only [OddCo] at hi
    simp only [unitV, colY', hi, not_false_eq_true, ↓reduceDIte, norm_smul, norm_colY, Complex.norm_real,
      Real.norm_eq_abs, abs_inv, abs_pow, abs_of_pos hρ]
    field_simp

/-- **A block operator**: `δ` outside the block `S`, the matrix `M` (in the units of the norm) on it. -/
noncomputable def rowF (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (i : Co) : EOdd ρ →L[ℂ] ℂ :=
  ∑ q ∈ S, (M i q - if i = q then δ else 0) • coordL q

noncomputable def blockOp (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) : EOdd ρ →L[ℂ] EOdd ρ :=
  δ • (1 : EOdd ρ →L[ℂ] EOdd ρ) + ∑ i ∈ S, (rowF δ S M i).smulRight (unitV i)

theorem blockOp_apply (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (v : EOdd ρ) :
    blockOp δ S M v = δ • v + ∑ i ∈ S, (rowF δ S M i v) • unitV i := by
  simp [blockOp]

theorem rowF_apply (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (i : Co) (v : EOdd ρ) :
    rowF δ S M i v = ∑ q ∈ S, (M i q - if i = q then δ else 0) * coordL q v := by
  simp [rowF]

theorem coordL_blockOp {δ : ℂ} {S : Finset Co} (hS : ∀ i ∈ S, OddCo i) (M : Co → Co → ℂ) {j : Co} (hj : OddCo j)
    (v : EOdd ρ) :
    coordL j (blockOp δ S M v) = if j ∈ S then ∑ q ∈ S, M j q * coordL q v else δ * coordL j v := by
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


theorem blockOp_of_zero {δ : ℂ} {S : Finset Co} (M : Co → Co → ℂ) {v : EOdd ρ} (hv : ∀ q ∈ S, coordL q v = 0) :
    blockOp δ S M v = δ • v := by
  rw [blockOp_apply]
  have : ∀ i ∈ S, rowF δ S M i v = 0 := fun i _ => by
    rw [rowF_apply]; exact Finset.sum_eq_zero fun q hq => by rw [hv q hq, mul_zero]
  rw [Finset.sum_eq_zero fun i hi => by rw [this i hi, zero_smul], add_zero]

/-- `1` at `k = 0`, `0` above: the part of `X_k` outside the block. -/
def dl (k : ℕ) : ℂ := if k = 0 then 1 else 0

/-- **The inverse of a box**: `X(e) = Σ_{k<K} T_k(s) X_k` with `X_k` the block `S` with the stored matrix `M k` (in the units of the
norm) and the identity outside it for `k = 0`, zero for `k ≥ 1`. -/
noncomputable def XPoly (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (a b : ℝ) : ℝ → EOdd ρ →L[ℂ] EOdd ρ :=
  chebPoly K (fun k => blockOp (dl k) S (M k)) a b

theorem idfin_XPoly {K : ℕ} (hK : 0 < K) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (a b e : ℝ) :
    IdPlusFinRank (XPoly (ρ := ρ) K S M a b e) :=
  idPlusFinRank_of_lists (E := EOdd ρ) hK (fun _ => S) (fun k i => rowF (dl k) S (M k) i) (fun _ i => (unitV i : EOdd ρ)) _
    (by simp [blockOp, dl]) (fun k hk => by simp [blockOp, dl, Nat.pos_iff_ne_zero.1 hk]) a b e

theorem chebPoly_apply_op {K : ℕ} (c : ℕ → EOdd ρ →L[ℂ] EOdd ρ) (a b e : ℝ) (v : EOdd ρ) :
    chebPoly K c a b e v = ∑ k ∈ Finset.range K, (((T ℝ (k : ℤ)).eval (sOf a b e) : ℝ) : ℂ) • c k v := by
  unfold chebPoly
  rw [sum_apply]
  exact Finset.sum_congr rfl fun k _ => by rw [smul_apply, Complex.coe_smul]

/-- **`X′` is the identity outside the block** (`hXout` of `wide_column`): a vector with no coordinate in the block and no `ω` is
fixed. -/
theorem XPoly_out {K : ℕ} (hK : 0 < K) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (a b e : ℝ) {v : EOdd ρ}
    (hv : ∀ q ∈ S, coordL q v = 0) : XPoly (ρ := ρ) K S M a b e v = v := by
  unfold XPoly
  rw [chebPoly_apply_op]
  simp only [blockOp_of_zero _ hv]
  rw [Finset.sum_eq_single 0]
  · simp [dl]
  · intro k _ hk; simp [dl, hk]
  · intro h; exact absurd (Finset.mem_range.2 hK) h


/-! ### The reflection -/

/-- `μ ↦ −μ` on the coordinates. -/
def reflCo : Co → Co
  | none => none
  | some p => some (DSS.NKAlgebra.rf p)

theorem reflCo_reflCo (i : Co) : reflCo (reflCo i) = i := by
  cases i with
  | none => rfl
  | some p => simp [reflCo, DSS.NKAlgebra.rf]

theorem reflCo_inj {i j : Co} (h : reflCo i = reflCo j) : i = j := by
  rw [← reflCo_reflCo i, h, reflCo_reflCo]

theorem oddCo_refl {i : Co} (hi : OddCo i) : OddCo (reflCo i) := by
  cases i with
  | none => trivial
  | some p => simpa [OddCo, reflCo, DSS.NKAlgebra.rf] using hi

theorem coordL_refl (i : Co) (v : EOdd ρ) : coordL (reflCo i) (reflOdd v) = starRingEnd ℂ (coordL i v) := by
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

theorem reflOdd_colW : reflOdd (colW : EOdd ρ) = colW := by
  apply Subtype.ext
  show reflX ((colW : EOdd ρ) : XP ρ) = ((colW : EOdd ρ) : XP ρ)
  apply (thetaX ρ).injective
  rw [thetaX_reflX]
  simp [colW, reflP]

theorem reflOdd_unitV {i : Co} (hi : OddCo i) : reflOdd (unitV (ρ := ρ) i) = unitV (reflCo i) := by
  cases i with
  | none => exact reflOdd_colW
  | some p =>
    have hp : ¬ Even p.2 := hi
    have hq : ¬ Even (DSS.NKAlgebra.rf p).2 := by simpa [DSS.NKAlgebra.rf] using hp
    simp only [unitV, reflCo, colY', hp, hq, not_false_eq_true, ↓reduceDIte]
    rw [map_smulₛₗ, Complex.conj_ofReal]
    congr 1
    exact DSS.NKWideRefl.reflOdd_colY' p hp

theorem rowF_refl {δ : ℂ} (hδ : starRingEnd ℂ δ = δ) {S : Finset Co} (hS : ∀ i ∈ S, reflCo i ∈ S) (M : Co → Co → ℂ)
    (hM : ∀ i ∈ S, ∀ q ∈ S, M (reflCo i) (reflCo q) = starRingEnd ℂ (M i q)) {i : Co} (hi : i ∈ S) (v : EOdd ρ) :
    rowF δ S M i (reflOdd v) = starRingEnd ℂ (rowF δ S M (reflCo i) v) := by
  rw [rowF_apply, rowF_apply, map_sum]
  refine Finset.sum_nbij' reflCo reflCo (fun q hq => hS q hq) (fun q hq => hS q hq) (fun q _ => reflCo_reflCo q)
    (fun q _ => reflCo_reflCo q) (fun q hq => ?_)
  have h1 : coordL q (reflOdd v) = starRingEnd ℂ (coordL (reflCo q) v) := by
    rw [← coordL_refl, reflCo_reflCo]
  have hiff : (reflCo i = reflCo q) ↔ i = q := ⟨reflCo_inj, fun h => h ▸ rfl⟩
  rw [h1, map_mul, map_sub, hM i hi q hq, Complex.conj_conj]
  simp only [hiff, apply_ite (starRingEnd ℂ), hδ, map_zero]

theorem blockOp_refl {δ : ℂ} (hδ : starRingEnd ℂ δ = δ) {S : Finset Co} (hS : ∀ i ∈ S, reflCo i ∈ S) (hO : ∀ i ∈ S, OddCo i)
    (M : Co → Co → ℂ) (hM : ∀ i ∈ S, ∀ q ∈ S, M (reflCo i) (reflCo q) = starRingEnd ℂ (M i q)) (v : EOdd ρ) :
    blockOp δ S M (reflOdd v) = reflOdd (blockOp δ S M v) := by
  rw [blockOp_apply, blockOp_apply, map_add, map_smulₛₗ, hδ, map_sum]
  congr 1
  have h1 : ∀ i ∈ S, rowF δ S M i (reflOdd v) • (unitV i : EOdd ρ) =
      starRingEnd ℂ (rowF δ S M (reflCo i) v) • unitV i := fun i hi => by rw [rowF_refl hδ hS M hM hi]
  rw [Finset.sum_congr rfl h1]
  refine Finset.sum_nbij' reflCo reflCo (fun q hq => hS q hq) (fun q hq => hS q hq) (fun q _ => reflCo_reflCo q)
    (fun q _ => reflCo_reflCo q) (fun q hq => ?_)
  rw [map_smulₛₗ, reflOdd_unitV (oddCo_refl (hO q hq)), reflCo_reflCo]

theorem XPoly_refl {K : ℕ} {S : Finset Co} (hS : ∀ i ∈ S, reflCo i ∈ S) (hO : ∀ i ∈ S, OddCo i) {M : ℕ → Co → Co → ℂ}
    (hM : ∀ k, ∀ i ∈ S, ∀ q ∈ S, M k (reflCo i) (reflCo q) = starRingEnd ℂ (M k i q)) (a b e : ℝ) (v : EOdd ρ) :
    XPoly (ρ := ρ) K S M a b e (reflOdd v) = reflOdd (XPoly K S M a b e v) := by
  unfold XPoly
  rw [chebPoly_apply_op, chebPoly_apply_op, map_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  have hd : starRingEnd ℂ (dl k) = dl k := by unfold dl; split_ifs <;> simp
  rw [blockOp_refl hd hS hO _ (hM k), map_smulₛₗ, Complex.conj_ofReal]

/-- The block of the note: the odd harmonics of the powers `≤ J`, `|μ| ≤ M`, and `ω`. -/
noncomputable def blockCo (J M : ℕ) : Finset Co :=
  insert none (((DSS.NKWideBound.blockF J M).filter (fun p => ¬ Even p.2)).image some)

theorem mem_blockCo {J M : ℕ} {i : Co} :
    i ∈ blockCo J M ↔ i = none ∨ ∃ p, p ∈ DSS.NKWideBound.blockF J M ∧ ¬ Even p.2 ∧ i = some p := by
  unfold blockCo
  simp only [Finset.mem_insert, Finset.mem_image, Finset.mem_filter]
  constructor
  · rintro (h | ⟨p, ⟨h1, h2⟩, h3⟩)
    · exact Or.inl h
    · exact Or.inr ⟨p, h1, h2, h3.symm⟩
  · rintro (h | ⟨p, h1, h2, h3⟩)
    · exact Or.inl h
    · exact Or.inr ⟨p, ⟨h1, h2⟩, h3.symm⟩

theorem blockCo_odd (J M : ℕ) : ∀ i ∈ blockCo J M, OddCo i := by
  intro i hi
  rcases mem_blockCo.1 hi with h | ⟨p, -, hp, rfl⟩
  · subst h; trivial
  · exact hp

theorem blockCo_refl (J M : ℕ) : ∀ i ∈ blockCo J M, reflCo i ∈ blockCo J M := by
  intro i hi
  rcases mem_blockCo.1 hi with h | ⟨p, hp1, hp2, rfl⟩
  · subst h; exact mem_blockCo.2 (Or.inl rfl)
  · refine mem_blockCo.2 (Or.inr ⟨DSS.NKAlgebra.rf p, ?_, by simpa [DSS.NKAlgebra.rf] using hp2, rfl⟩)
    rw [DSS.NKWideBound.mem_blockF] at hp1 ⊢
    simpa [DSS.NKAlgebra.rf] using hp1

/-- **`hXout`**: the program's `X′` is the identity outside the block. -/
theorem hXout_of_form {K : ℕ} (hK : 0 < K) (J M : ℕ) (Mat : ℕ → Co → Co → ℂ) (a b e : ℝ) :
    ∀ v : EOdd ρ, (∀ p ∈ DSS.NKWideBound.blockF J M, Alg.coef p (thetaX ρ (v : XP ρ)).1 = 0) →
      (thetaX ρ (v : XP ρ)).2 = 0 → XPoly K (blockCo J M) Mat a b e v = v := by
  intro v h1 h2
  refine XPoly_out hK _ Mat a b e fun q hq => ?_
  rcases mem_blockCo.1 hq with h | ⟨p, hp, -, rfl⟩
  · subst h; rw [coordL_none]; exact h2
  · rw [coordL_some, h1 p hp, mul_zero]

/-- The coordinate of a vector of `XP ρ` (all harmonics): `coordL` is its restriction to `EOdd ρ`. -/
noncomputable def coordX : Co → XP ρ →L[ℂ] ℂ
  | some p => ((ρ ^ p.1 : ℝ) : ℂ) • ((Alg.coef p).comp ((ContinuousLinearMap.fst ℂ (S ρ) ℂ).comp
      (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)))
  | none => (ContinuousLinearMap.snd ℂ (S ρ) ℂ).comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ)

theorem coordX_coe (i : Co) (v : EOdd ρ) : coordX i (v : XP ρ) = coordL i v := by
  cases i <;> rfl

/-- **`X̂_k` on the whole space `XP ρ`**: the same block operator, the identity (times `δ`) on every other harmonic. -/
noncomputable def blockOpX (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) : XP ρ →L[ℂ] XP ρ :=
  δ • (1 : XP ρ →L[ℂ] XP ρ) + ∑ i ∈ S, (∑ q ∈ S, (M i q - if i = q then δ else 0) • coordX (ρ := ρ) q).smulRight
    (((unitV (ρ := ρ) i : EOdd ρ)) : XP ρ)

theorem blockOpX_apply (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (v : XP ρ) :
    blockOpX δ S M v = δ • v + ∑ i ∈ S, (∑ q ∈ S, (M i q - if i = q then δ else 0) * coordX (ρ := ρ) q v) • (((unitV (ρ := ρ) i : EOdd ρ)) : XP ρ) := by
  simp [blockOpX]

theorem blockOpX_coe (δ : ℂ) (S : Finset Co) (M : Co → Co → ℂ) (v : EOdd ρ) :
    blockOpX δ S M (v : XP ρ) = ((blockOp δ S M v : EOdd ρ) : XP ρ) := by
  rw [blockOpX_apply, blockOp_apply]
  simp [rowF_apply, coordX_coe]

/-- **`X̂(s)`**: the polynomial in the complex variable `s` of the box, with the coefficients `X̂_k`. -/
noncomputable def XhPoly (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (s : ℂ) : XP ρ →L[ℂ] XP ρ :=
  ∑ k ∈ Finset.range K, ((T ℂ (k : ℤ)).eval s) • blockOpX (dl k) S (M k)

theorem XhPoly_differentiable (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) :
    Differentiable ℂ (XhPoly (ρ := ρ) K S M) :=
  DSS.NKColumnBound.chebPolyC_differentiable K (fun k => blockOpX (dl k) S (M k))

/-- **`hXhX`**: at a real `s = x` the extension `X̂` is `X′(c + h x)` on `EOdd`. -/
theorem XhPoly_real {a b : ℝ} (hab : a < b) (K : ℕ) (S : Finset Co) (M : ℕ → Co → Co → ℂ) (x : ℝ) (w : EOdd ρ) :
    XhPoly K S M (x : ℂ) (w : XP ρ) = ((XPoly K S M a b ((a + b) / 2 + (b - a) / 2 * x) w : EOdd ρ) : XP ρ) := by
  unfold XhPoly XPoly
  rw [chebPoly_apply_op, DSS.NKBoxCover.sOf_node hab]
  simp only [sum_apply, smul_apply, blockOpX_coe, Submodule.coe_sum, Submodule.coe_smul]
  refine Finset.sum_congr rfl fun k _ => ?_
  congr 1
  have := congrArg (fun p => Polynomial.eval (x : ℂ) p) (Polynomial.Chebyshev.map_T (Complex.ofRealHom) (k : ℤ))
  simp only [Polynomial.eval_map] at this
  rw [← this]; exact (Polynomial.eval₂_at_apply Complex.ofRealHom x)


end DSS.NKBindForm
