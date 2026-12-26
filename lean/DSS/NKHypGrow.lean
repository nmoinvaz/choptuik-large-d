import DSS.NKWideB
import DSS.NKWideDelta
import DSS.NKWideTau2
import DSS.NKBindNums
import DSS.NKBindCol
import DSS.NKBoxCover
import DSS.NKLipT
import DSS.NKBindBox

/-!
# `grow` (nk_point.py:167): the norms of the fields at every `(Y′, ω′, e′)` in reach (proof/A_all.md §7; #1329, leanhyp)

Statements of `box_certificate` that spoke about every real `e` of a box, or every point of an ellipse or a ball, are derived here from numbers at finitely
many points (the nodes), by the program's own `grow`. What is proved:

* **`grow` (nk_point.py:167).** `Pair r σ α Δ f f′` (`f` has weighted size `α`, `f′ − f` at most `Δ`) with `Pair.add/sub/mul/smul`: the telescoped bound
  `|Πa′ − Πa| ≤ Π(α+Δ) − Πα`. `bd_exp_sub_one`. `grow_pairs`: if `Y, ω, e, E` move to `Y′, ω′, e′, E″` (`‖Y′ − Y‖_w ≤ y1`, `|e′ − e| ≤ de`, the
  multipliers of `B` change by at most `k − 1` of themselves, `‖E″ − E‖_w ≤ d`), every one of `c, W, Z, G, P, Y₁, Z₁, R₁` at the new point is bounded by `growOut`
  (the program's formulas), and `Q = P + e₁uE(P − E)` changes by at most `maj(up) − maj(base)`. `grow_step`, `grow_bounds`, `grow_real`: the fixed point of
  `Φ′` (the limit of its iterates from `E`) is within `d` of `E` in the weight if `stepG d ≤ d` (the program's `step`, with its `1e-12` term), with all the
  fields. `bop_mult_near`: the difference form `|m′ − m| ≤ (k − 1)|m|` of the multipliers of `B` near a real `ω₀` (`k = 1/(1 − s)`): `|m′| ≤ k|m|`, the
  program's comment, does not give it. The slope test of `grow` (`step(1.01d + 1e-9) − step(d) < 0.0099d + 1e-9`) is not used: the existence of `E′` comes from
  the contraction of `Φ′` in the base norm on the node's ball (`nodeBd_fixed`), and the weighted bound from `step(d) ≤ d` alone.
* **Item 2.** `nodeBd_of_numbers`, `nodeNums_of_node` (the row of a node from the node's fields: replaces `hnodesB`), `nodeBd_fixed`, `fieldContrE_node`,
  `cell_norms`, `cell_key`, `flds_of_nodes` (`hflds`, `hfldsW`), `hF_of_nodes` (`hF`), `tauFields_of_norms`.
* **Item 4.** `cnums_ellipse` (`hC`), `ellipse_fields`, `hnum_ellipse` (`hnum`), `norm_HopT_le`, `norm_AopC_near`, `norm_AderC_near`, `norm_Bder_le_C`,
  `norm_chebPolyC_sub_le`, `chebPolyC_gauge`.
* **Item 5.** `hW_of_nodes` (`WideAt` at every real `e`: the field of the cell, its norms at the weights `(ρ, σ_l)` by `cell_sigma_at`, the column sums `wX` by
  `norm_XPoly_colY_le`, `aw` by `hXAcol_of_nodes`), `NodeSigOK`.
* **Item 7.** `hXAcol_of_nodes` (`hXAcol` at every real `e` from the column sums at the nodes), `norm_a_le_odd`, `norm_a_cell`, `colsum_move`.

What stays a hypothesis (each a named argument, and in the table of `lean/review/leanhyp_table.md`): `NodeOK` (at each node, the fields' norms `g1`, `gx` at the
weights `ρ`, `ρx′` of the center's field, a value at one point, and the arithmetic `step(d) ≤ d`, `grow ≤ row`, `step(0) < (1 − q) ε₁`);
`hdE`/`dE`, `dEx` (the bound of `(H′ − H) Q(E)`: the program's `change`, nk_box.py:91, computes it from the rows of the midpoint field and the radius `d` of its
enclosure, which is not reproduced here); `hEball` (the real field lies in the ball of the ellipse: the real field against the field of `Φ̃`); the moves of the
center over the ellipse (`hmY`, `hmW`) and the bounds `hgH`, `hYb` that the lemmas above give from the coefficients; `ykx` (the weighted norms of the
center's coefficients); `hnM`; `xa0` (the column sums at the nodes); `NodeQ` (`q ≤ qq`). Not done here: items 3 (`hcurv`) and 6 (the parity
lemma). The capstone `box_certificate_nodes` has `hcurv` and the parity condition `Check.hXA1` left.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypGrow

open Metric Set DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

section Pair

variable {r σ : ℝ}

/-- `f` has weighted size `α` and `f′` differs from it by at most `Δ`. -/
def Pair (r σ α Δ : ℝ) (f f' : S ρ) : Prop := Bd (uW r σ) α f ∧ Bd (uW r σ) Δ (f' - f)

theorem bd_one {r : ℝ} (σ : ℝ) : Bd (uW r σ) 1 (1 : S ρ) := by
  classical
  intro F
  have hk : ∀ q : Idx, Alg.coef q (1 : S ρ) = if ((0 : ℕ), (0 : ℤ)) = q then 1 else 0 := by
    intro q
    have h1 : (((1 : Fin1 (wt ρ 0)) : Alg (wt ρ 0))) = (1 : S ρ) := rfl
    rw [← h1, Alg.coef_coe, Fin1.one_eq]
    simp [Finsupp.single_apply]
    rfl
  simp only [hk]
  have hv : uW r σ ((0 : ℕ), (0 : ℤ)) = 1 := by simp [uW]
  calc ∑ q ∈ F, ‖(if ((0 : ℕ), (0 : ℤ)) = q then (1 : ℂ) else 0)‖ * uW r σ q ≤
        ∑ q ∈ F, (if ((0 : ℕ), (0 : ℤ)) = q then uW r σ q else 0) := by
        refine Finset.sum_le_sum fun q _ => ?_
        split_ifs <;> simp
    _ ≤ 1 := by
        rw [Finset.sum_ite_eq]
        split_ifs
        · rw [hv]
        · exact zero_le_one

theorem Pair.upper (hr : 0 < r) {α Δ : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') :
    Bd (uW r σ) (α + Δ) f' := by
  have := h.1.add (uW_nonneg hr.le σ) h.2
  simpa using this

theorem Pair.of_bd {α α' Δ : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') (h' : Bd (uW r σ) α' f) : Pair r σ α' Δ f f' :=
  ⟨h', h.2⟩

theorem Pair.mono {α α' Δ Δ' : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') (ha : α ≤ α') (hd : Δ ≤ Δ') :
    Pair r σ α' Δ' f f' := ⟨h.1.mono_C ha, h.2.mono_C hd⟩

theorem Pair.refl {α : ℝ} {f : S ρ} (h : Bd (uW r σ) α f) : Pair r σ α 0 f f := ⟨h, by simpa using Bd.zero (v := uW r σ) (le_refl (0 : ℝ))⟩

theorem Pair.add (hr : 0 < r) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f') (h2 : Pair r σ α₂ Δ₂ g g') :
    Pair r σ (α₁ + α₂) (Δ₁ + Δ₂) (f + g) (f' + g') := by
  refine ⟨h1.1.add (uW_nonneg hr.le σ) h2.1, ?_⟩
  have := h1.2.add (uW_nonneg hr.le σ) h2.2
  have e : f' + g' - (f + g) = (f' - f) + (g' - g) := by abel
  rw [e]; exact this

theorem Pair.sub (hr : 0 < r) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f') (h2 : Pair r σ α₂ Δ₂ g g') :
    Pair r σ (α₁ + α₂) (Δ₁ + Δ₂) (f - g) (f' - g') := by
  refine ⟨h1.1.sub (uW_nonneg hr.le σ) h2.1, ?_⟩
  have := h1.2.sub (uW_nonneg hr.le σ) h2.2
  have e : f' - g' - (f - g) = (f' - f) - (g' - g) := by abel
  rw [e]; exact this

theorem Pair.mul (hr : 0 < r) (hσ : 0 ≤ σ) {α₁ Δ₁ α₂ Δ₂ : ℝ} {f f' g g' : S ρ} (h1 : Pair r σ α₁ Δ₁ f f')
    (h2 : Pair r σ α₂ Δ₂ g g') :
    Pair r σ (α₁ * α₂) ((α₁ + Δ₁) * (α₂ + Δ₂) - α₁ * α₂) (f * g) (f' * g') := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  refine ⟨Bd.mul1 hn hn hm h1.1 h2.1, ?_⟩
  have e1 : f' * g' - f * g = (f' - f) * g' + f * (g' - g) := by ring
  have b1 := Bd.mul1 hn hn hm h1.2 (h2.upper hr)
  have b2 := Bd.mul1 hn hn hm h1.1 h2.2
  rw [e1]
  refine (b1.add hn b2).mono_C (le_of_eq ?_)
  ring

theorem Pair.smul (hr : 0 < r) {α Δ αa Δa : ℝ} {f f' : S ρ} (h : Pair r σ α Δ f f') {a a' : ℂ} (ha : ‖a‖ ≤ αa)
    (ha' : ‖a' - a‖ ≤ Δa) :
    Pair r σ (αa * α) ((αa + Δa) * (α + Δ) - αa * α) (a • f) (a' • f') := by
  have hn := uW_nonneg hr.le σ
  have hα : 0 ≤ α := h.1.nonneg
  have hΔ : 0 ≤ Δ := h.2.nonneg
  refine ⟨(h.1.smul a).mono_C (mul_le_mul_of_nonneg_right ha hα), ?_⟩
  have e1 : a' • f' - a • f = (a' - a) • f' + a • (f' - f) := by rw [sub_smul, smul_sub]; abel
  have b1 := (h.upper hr).smul (a' - a)
  have b2 := h.2.smul a
  rw [e1]
  refine ((b1.add hn b2)).mono_C ?_
  have : ‖a' - a‖ * (α + Δ) ≤ Δa * (α + Δ) := mul_le_mul_of_nonneg_right ha' (by linarith)
  have : ‖a‖ * Δ ≤ αa * Δ := mul_le_mul_of_nonneg_right ha hΔ
  nlinarith


theorem Bd.sum_range {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {c : ℕ → ℝ} {g : ℕ → S ρ} (h : ∀ i, Bd v (c i) (g i)) (n : ℕ) :
    Bd v (∑ i ∈ Finset.range n, c i) (∑ i ∈ Finset.range n, g i) := by
  induction n with
  | zero => simpa using Bd.zero (v := v) (le_refl (0 : ℝ))
  | succ n ih => rw [Finset.sum_range_succ, Finset.sum_range_succ]; exact ih.add hv (h n)

theorem Bd.sum_mem {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {ι : Type*} (t : Finset ι) {c : ι → ℝ} {g : ι → S ρ}
    (h : ∀ i ∈ t, Bd v (c i) (g i)) : Bd v (∑ i ∈ t, c i) (∑ i ∈ t, g i) := by
  classical
  induction t using Finset.induction_on with
  | empty => simpa using Bd.zero (v := v) (le_refl (0 : ℝ))
  | insert a t ha ih =>
    rw [Finset.sum_insert ha, Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self a t)).add hv (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

theorem bd_pow (hr : 0 < r) (hσ : 0 ≤ σ) {A : ℝ} {a : S ρ} (h : Bd (uW r σ) A a) (n : ℕ) : Bd (uW r σ) (A ^ n) (a ^ n) := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  induction n with
  | zero => simpa using bd_one (ρ := ρ) (r := r) σ
  | succ n ih => rw [pow_succ, pow_succ]; exact Bd.mul1 hn hn hm ih h

/-- **`exp a − 1`** in a weight: `‖exp a − 1‖ ≤ exp A − 1`. -/
theorem bd_exp_sub_one (hr : 0 < r) (hσ : 0 ≤ σ) {A : ℝ} {a : S ρ} (h : Bd (uW r σ) A a) :
    Bd (uW r σ) (Real.exp A - 1) (NormedSpace.exp a - 1) := by
  have hn := uW_nonneg hr.le σ
  have hA : 0 ≤ A := h.nonneg
  have hs : HasSum (fun n : ℕ => ((n.factorial : ℂ)⁻¹) • a ^ n) (NormedSpace.exp a) := by
    have := NormedSpace.expSeries_hasSum_exp (𝕂 := ℂ) a
    simpa [NormedSpace.expSeries_apply_eq] using this
  have ht := (hs.tendsto_sum_nat.comp (tendsto_add_atTop_nat 1)).sub_const (1 : S ρ)
  refine Bd.of_tendsto (l := atTop) ht (Eventually.of_forall fun N => ?_)
  have h1 : (∑ i ∈ Finset.range (N + 1), ((i.factorial : ℂ)⁻¹) • a ^ i) - 1 =
      ∑ i ∈ Finset.range N, ((((i + 1).factorial : ℂ)⁻¹) • a ^ (i + 1)) := by
    rw [Finset.sum_range_succ']; simp
  simp only [Function.comp_apply]
  rw [h1]
  have h2 := Bd.sum_range hn (c := fun i => A ^ (i + 1) / ((i + 1).factorial : ℝ)) (g := fun i => ((((i + 1).factorial : ℂ)⁻¹) • a ^ (i + 1)))
    (fun i => by
      have := (bd_pow hr hσ h (i + 1)).smul (((i + 1).factorial : ℂ)⁻¹)
      refine this.mono_C (le_of_eq ?_)
      rw [norm_inv, Complex.norm_natCast]; ring) N
  refine h2.mono_C ?_
  have h3 := Real.sum_le_exp_of_nonneg hA (N + 1)
  rw [Finset.sum_range_succ'] at h3
  simp only [pow_zero, Nat.factorial_zero, Nat.cast_one, div_one] at h3
  linarith

end Pair


section Fields

variable {r σ : ℝ}

/-- `Q = P + t u E (P − E)`, the argument of `H` (`t` stands for `e₁`, `ee` for `e`). -/
noncomputable def Qg (tt ee ω : ℂ) (Y E : S ρ) : S ρ := PofC ρ ee ω Y E + tt • (uEl ρ * (E * (PofC ρ ee ω Y E - E)))

noncomputable def Y1g (tt : ℂ) (Y E : S ρ) : S ρ := (1 + tt • (uEl ρ * E)) * Y

noncomputable def Z1g (tt ee ω : ℂ) (Y E : S ρ) : S ρ := (1 + tt • (uEl ρ * E)) * (ee • (uEl ρ * Zof ρ ω Y E))

noncomputable def R1g (tt ee ω : ℂ) (Y E : S ρ) : S ρ := tt • (uEl ρ * (PofC ρ ee ω Y E - (2 : ℂ) • E))

theorem Qg_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : Qg (e1 e : ℂ) (e : ℂ) ω Y E = Qof e ω Y E := rfl

theorem Z1g_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : Z1g (e1 e : ℂ) (e : ℂ) ω Y E = Z1of e ω Y E := rfl

theorem R1g_real (e : ℝ) (ω : ℂ) (Y E : S ρ) : R1g (e1 e : ℂ) (e : ℂ) ω Y E = R1of e ω Y E := rfl

theorem Y1g_real (e : ℝ) (Y E : S ρ) : Y1g (e1 e : ℂ) Y E = (1 + (e1 e : ℂ) • (uEl ρ * E)) * Y := rfl

theorem pair_Id (hr : 0 < r) {d : ℝ} {g : S ρ} (hg : Bd (uW r σ) d g) :
    Bd (uW r σ) (r * d / 2) ((1 / 2 : ℂ) • integ ρ 0 g) := by
  rw [uW_eq_vW] at hg
  have := bd_half (Bd.integ_vW hr hg)
  rwa [← uW_eq_vW] at this

/-- **`c` moves by `‖c‖ (e^{rd/2} − 1)`** when `E` moves by `d`. -/
theorem pair_c (hr : 0 < r) (hσ : 0 ≤ σ) {nc d : ℝ} {E E'' : S ρ} (hc : Bd (uW r σ) nc (cOf ρ E))
    (hd : Bd (uW r σ) d (E'' - E)) :
    Pair r σ nc (nc * (Real.exp (r * d / 2) - 1)) (cOf ρ E) (cOf ρ E'') := by
  have hn := uW_nonneg hr.le σ
  have hm : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  refine ⟨hc, ?_⟩
  have h1 := bd_exp_sub_one hr hσ (pair_Id hr hd)
  have h2 := Bd.mul1 hn hn hm hc h1
  have : cOf ρ E'' - cOf ρ E = cOf ρ E * (NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 (E'' - E)) - 1) := by
    rw [cOf_sub E'' E]; ring
  rwa [this]

theorem pair_W (hr : 0 < r) (hσ : 0 ≤ σ) {nc ny dc dy nW : ℝ} {Y Y'' E E'' : S ρ} (hc : Pair r σ nc dc (cOf ρ E) (cOf ρ E''))
    (hy : Pair r σ ny dy Y Y'') (hW : Bd (uW r σ) nW (Wof ρ Y E)) :
    Pair r σ nW ((nc + dc) * (ny + dy) - nc * ny) (Wof ρ Y E) (Wof ρ Y'' E'') :=
  (Pair.mul hr hσ hc hy).of_bd hW

/-- **`Z = B(ω) W` at another `ω′`** with `|m′ − m| ≤ (k − 1)|m|` coefficientwise for the multipliers of `B`. -/
theorem pair_Z (hr : 0 < r) {ω : ℝ} (hω : ω ≠ 0) {ω' : ℂ} {k : ℝ} (hk1 : 1 ≤ k)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {nZ dW : ℝ} {W W'' : S ρ} (hZ : Bd (uW r σ) nZ (Bop ρ 0 (ω : ℂ) W)) (hW : Bd (uW r σ) dW (W'' - W)) :
    Pair r σ nZ ((k - 1) * (nZ + r⁻¹ * dW) + r⁻¹ * dW) (Bop ρ 0 (ω : ℂ) W) (Bop ρ 0 ω' W'') := by
  have hn := uW_nonneg hr.le σ
  refine ⟨hZ, ?_⟩
  have hW' : Bd (vW r σ 0) dW (W'' - W) := by rwa [← uW_eq_vW]
  have hB : Bd (uW r σ) (r⁻¹ * dW) (Bop ρ 0 (ω : ℂ) (W'' - W)) := by
    rw [uW_eq_vW]; exact Bd.Bop_vW hr hω hW'
  have hBW : Bd (uW r σ) (nZ + r⁻¹ * dW) (Bop ρ 0 (ω : ℂ) W'') := by
    have := hZ.add hn hB
    rw [← map_add] at this
    simpa using this
  have e1 : Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W =
      (Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W'') + Bop ρ 0 (ω : ℂ) (W'' - W) := by rw [map_sub]; abel
  rw [e1]
  have hk0 : 0 ≤ k - 1 := by linarith
  have hC : 0 ≤ nZ + r⁻¹ * dW := hBW.nonneg
  have hdiff : Bd (uW r σ) ((k - 1) * (nZ + r⁻¹ * dW)) (Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W'') := by
    intro F
    calc ∑ p ∈ F, ‖Alg.coef p (Bop ρ 0 ω' W'' - Bop ρ 0 (ω : ℂ) W'')‖ * uW r σ p
        ≤ ∑ p ∈ F, (k - 1) * (‖Alg.coef p (Bop ρ 0 (ω : ℂ) W'')‖ * uW r σ p) := by
          refine Finset.sum_le_sum fun p _ => ?_
          rw [map_sub, ← mul_assoc]
          exact mul_le_mul_of_nonneg_right (hk W'' p) (hn p)
      _ = (k - 1) * ∑ p ∈ F, ‖Alg.coef p (Bop ρ 0 (ω : ℂ) W'')‖ * uW r σ p := by rw [Finset.mul_sum]
      _ ≤ (k - 1) * (nZ + r⁻¹ * dW) := mul_le_mul_of_nonneg_left (hBW F) hk0
  exact hdiff.add hn hB

end Fields


section Program

/-- The program's `t(e) = e/(1−e)` (`grow`: `t`). -/
noncomputable def tp (e : ℝ) : ℝ := e / (1 - e)

/-- The program's `p(y, z, e) = (y² + e r z²)/2`. -/
noncomputable def pp (r y z e : ℝ) : ℝ := (y * y + e * r * z * z) / 2

/-- The program's `maj(y, z, E, e) = p + t(e) r E (p + E)`. -/
noncomputable def maj (r y z E e : ℝ) : ℝ := pp r y z e + tp e * r * E * (pp r y z e + E)

/-- The program's `f(e, E) = 1 + t(e) r E`. -/
noncomputable def ff (r e E : ℝ) : ℝ := 1 + tp e * r * E

/-- The ten norms of `grow`'s input `n` and output (`Y, c, W, Z, G, E, P, Y1, Z1, R1`). -/
structure GN where
  Y : ℝ
  c : ℝ
  W : ℝ
  Z : ℝ
  G : ℝ
  E : ℝ
  P : ℝ
  Y1 : ℝ
  Z1 : ℝ
  R1 : ℝ

/-- `W(d) = n.c (exp(r d/2) y − n.Y)`, `y = n.Y + y1`. -/
noncomputable def Wd (r y1 d : ℝ) (n : GN) : ℝ := n.c * (Real.exp (r * d / 2) * (n.Y + y1) - n.Y)

/-- `Z(d) = k (n.Z + W(d)/r)`. -/
noncomputable def Zd (r y1 k d : ℝ) (n : GN) : ℝ := k * (n.Z + Wd r y1 d n / r)

/-- The program's `step(d) = dE + gH (maj(y, Z(d), E + d, b) − base) + 1e-12 base`, `b = e + de`. -/
noncomputable def stepG (r e de y1 k dE gH : ℝ) (n : GN) (d : ℝ) : ℝ :=
  dE + gH * (maj r (n.Y + y1) (Zd r y1 k d n) (n.E + d) (e + de) - maj r n.Y n.Z n.E e) + 1e-12 * maj r n.Y n.Z n.E e

/-- The dictionary `grow` returns for a `d` (without its final factor `1 + 1e-12`, which only enlarges). -/
noncomputable def growOut (r e de y1 k : ℝ) (n : GN) (d : ℝ) : GN :=
  let y := n.Y + y1
  let c := n.c * Real.exp (r * d / 2)
  let z := Zd r y1 k d n
  let E := n.E + d
  let b := e + de
  let P := n.P + pp r y z b - pp r n.Y n.Z e
  { Y := y, c := c, W := n.W + Wd r y1 d n, Z := z, G := n.G + c * z - n.c * n.Z, E := E, P := P,
    Y1 := n.Y1 + y * ff r b E - n.Y * ff r e n.E,
    Z1 := n.Z1 + b * r * ff r b E * z - e * r * ff r e n.E * n.Z,
    R1 := n.R1 + tp b * r * (P + 2 * E) - tp e * r * (n.P + 2 * n.E) }

/-- **The numbers `n` bound the fields at `(Y, ω, e)`** with `ee` for `e` and `tt` for `e₁`: the norms `Σ |f_p| r^j e^{σ|μ|}`. -/
structure FieldNorms (r σ : ℝ) (ee tt ω : ℂ) (Y E : S ρ) (n : GN) : Prop where
  hY : Bd (uW r σ) n.Y Y
  hc : Bd (uW r σ) n.c (cOf ρ E)
  hW : Bd (uW r σ) n.W (Wof ρ Y E)
  hZ : Bd (uW r σ) n.Z (Zof ρ ω Y E)
  hG : Bd (uW r σ) n.G (Gof ρ ω Y E)
  hE : Bd (uW r σ) n.E E
  hP : Bd (uW r σ) n.P (PofC ρ ee ω Y E)
  hY1 : Bd (uW r σ) n.Y1 (Y1g tt Y E)
  hZ1 : Bd (uW r σ) n.Z1 (Z1g tt ee ω Y E)
  hR1 : Bd (uW r σ) n.R1 (R1g tt ee ω Y E)

end Program


section Step

variable {r σ : ℝ}

theorem norm_ofReal_le_self {x : ℝ} (hx : 0 ≤ x) : ‖(x : ℂ)‖ ≤ x := by
  rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hx]

theorem tp_nonneg {e : ℝ} (he : 0 ≤ e) (h1 : e < 1) : 0 ≤ tp e := div_nonneg he (by linarith)

/-- **The pairs of every field** when `Y, ω, e, E` move to `Y′, ω′, e′, E″` (`‖Y′ − Y‖ ≤ y1`, `‖E″ − E‖ ≤ d`, `|e′ − e| ≤ de`,
`|t′ − t| ≤ t(e + de) − t(e)`, the multipliers of `B` change by at most `k − 1` of themselves): the fields at the new point are
bounded by the program's formulas, and `Q` changes by at most `maj(up) − maj(base)`. -/
theorem grow_pairs (hr : 0 < r) (hσ : 0 ≤ σ) {e de y1 k d : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E'' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y)) (hd : Bd (uW r σ) d (E'' - E))
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖) :
    FieldNorms r σ ee' tt' ω' Y' E'' (growOut r e de y1 k n d) ∧
      Pair r σ (maj r n.Y n.Z n.E e) (maj r (n.Y + y1) (Zd r y1 k d n) (n.E + d) (e + de) - maj r n.Y n.Z n.E e)
        (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) (Qg tt' ee' ω' Y' E'') := by
  have hn0 := uW_nonneg hr.le σ
  have he1 : e < 1 := by linarith
  have hne : ‖(e : ℂ)‖ ≤ e := norm_ofReal_le_self he
  have hnt : ‖(tp e : ℂ)‖ ≤ tp e := norm_ofReal_le_self (tp_nonneg he he1)
  have pY : Pair r σ n.Y y1 Y Y' := ⟨hn.hY, hy⟩
  have pE : Pair r σ n.E d E E'' := ⟨hn.hE, hd⟩
  have pc := pair_c hr hσ hn.hc hd
  have pW := pair_W hr hσ pc pY hn.hW
  have pZ := pair_Z hr (ω := ω) hω (ω' := ω') hk1 hk (hn.hZ : Bd (uW r σ) n.Z (Bop ρ 0 (ω : ℂ) (Wof ρ Y E))) pW.2
  have hzeq : n.Z + ((k - 1) * (n.Z + r⁻¹ * ((n.c + n.c * (Real.exp (r * d / 2) - 1)) * (n.Y + y1) - n.c * n.Y)) +
      r⁻¹ * ((n.c + n.c * (Real.exp (r * d / 2) - 1)) * (n.Y + y1) - n.c * n.Y)) = Zd r y1 k d n := by
    unfold Zd Wd; ring
  have pu : Pair r σ r 0 (uEl ρ) (uEl ρ) := Pair.refl (bd_uEl hr.le σ)
  -- P
  have pZZ := Pair.mul hr hσ pZ pZ
  have pYY := Pair.mul hr hσ pY pY
  have pPs := Pair.add hr pYY (Pair.smul hr (Pair.mul hr hσ pu pZZ) hne hee)
  have pP0 := Pair.smul hr pPs (a := (1 / 2 : ℂ)) (a' := (1 / 2 : ℂ)) (αa := 1 / 2) (Δa := 0) (by simp) (by simp)
  have pP : Pair r σ (pp r n.Y n.Z e) (pp r (n.Y + y1) (Zd r y1 k d n) (e + de) - pp r n.Y n.Z e)
      (PofC ρ (e : ℂ) (ω : ℂ) Y E) (PofC ρ ee' ω' Y' E'') := by
    refine pP0.mono (le_of_eq ?_) (le_of_eq ?_)
    · unfold pp; ring
    · rw [← hzeq]; unfold pp; ring
  -- Q
  have pPE := Pair.sub hr pP pE
  have pQ0 := Pair.add hr pP (Pair.smul hr (Pair.mul hr hσ pu (Pair.mul hr hσ pE pPE)) hnt htt)
  have pQ : Pair r σ (maj r n.Y n.Z n.E e) (maj r (n.Y + y1) (Zd r y1 k d n) (n.E + d) (e + de) - maj r n.Y n.Z n.E e)
      (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) (Qg tt' ee' ω' Y' E'') := by
    refine pQ0.mono (le_of_eq ?_) (le_of_eq ?_)
    · unfold maj; ring
    · unfold maj; ring
  refine ⟨⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩, pQ⟩
  · exact (pY.upper hr).mono_C (le_of_eq rfl)
  · refine ((pc.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut]; ring
  · refine ((pW.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut, Wd]; ring
  · refine ((pZ.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut]; rw [← hzeq]
  · have pG := (Pair.mul hr hσ pc pZ).of_bd hn.hG
    refine ((pG.upper hr)).mono_C (le_of_eq ?_)
    simp only [growOut]; rw [← hzeq]; ring
  · exact (pE.upper hr).mono_C (le_of_eq rfl)
  · refine (pP.of_bd hn.hP |>.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut]; ring
  · have ptE := Pair.smul hr (Pair.mul hr hσ pu pE) hnt htt
    have p1 := Pair.add hr (Pair.refl (bd_one (ρ := ρ) (r := r) σ)) ptE
    have pY1 := (Pair.mul hr hσ p1 pY).of_bd hn.hY1
    refine (pY1.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut, ff, tp]; ring
  · have ptE := Pair.smul hr (Pair.mul hr hσ pu pE) hnt htt
    have p1 := Pair.add hr (Pair.refl (bd_one (ρ := ρ) (r := r) σ)) ptE
    have pZu := Pair.smul hr (Pair.mul hr hσ pu pZ) hne hee
    have pZ1 := (Pair.mul hr hσ p1 pZu).of_bd hn.hZ1
    refine (pZ1.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut, ff, tp]; rw [← hzeq]; ring
  · have p2E := Pair.smul hr pE (a := (2 : ℂ)) (a' := (2 : ℂ)) (αa := 2) (Δa := 0) (by simp) (by simp)
    have pPm := Pair.sub hr (pP.of_bd hn.hP) p2E
    have pR := (Pair.smul hr (Pair.mul hr hσ pu pPm) hnt htt).of_bd hn.hR1
    refine (pR.upper hr).mono_C (le_of_eq ?_)
    simp only [growOut, tp, pp]; rw [← hzeq]; ring


/-- **One step of `grow`'s iteration**: if `E = H Q(E)` and `E″` is within `d` of `E`, then `Φ′(E″) = H′ Q′(E″)` is within
`dE + gH (maj(up) − maj(base))` of `E`, where `dE` bounds `(H′ − H) Q(E)` and `gH` is the norm of `H′`. -/
theorem grow_step (hr : 0 < r) (hσ : 0 ≤ σ) {e de y1 k d dE gH : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E'' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y)) (hd : Bd (uW r σ) d (E'' - E))
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {H H' : S ρ →L[ℂ] S ρ} (hfix : E = H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) (hdE : Bd (uW r σ) dE
      (H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) - H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)))
    (hgH : ∀ (C : ℝ) (f : S ρ), Bd (uW r σ) C f → Bd (uW r σ) (gH * C) (H' f)) :
    Bd (uW r σ) (stepG r e de y1 k dE gH n d) (H' (Qg tt' ee' ω' Y' E'') - E) := by
  have hn0 := uW_nonneg hr.le σ
  obtain ⟨-, pQ⟩ := grow_pairs hr hσ he hde hb hk1 hω hn hy hd hee htt hk
  have h1 := hgH _ _ pQ.2
  have h2 : H' (Qg tt' ee' ω' Y' E'') - E = (H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) - H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) +
      H' (Qg tt' ee' ω' Y' E'' - Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) := by
    rw [map_sub]; nth_rewrite 1 [hfix]; abel
  rw [h2]
  refine (hdE.add hn0 h1).mono_C ?_
  have : 0 ≤ maj r n.Y n.Z n.E e := pQ.1.nonneg
  unfold stepG; linarith

/-- **`grow`**: the fixed point `E′` of `Φ′` (the limit of its iterates from `E`) is within `d` of `E` in the weight, whenever
`step(d) ≤ d`, and every field at `(Y′, ω′, e′, E′)` is bounded by the program's formulas (`growOut`). -/
theorem grow_bounds (hr : 0 < r) (hσ : 0 ≤ σ) {e de y1 k d dE gH : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y))
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {H H' : S ρ →L[ℂ] S ρ} (hfix : E = H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) (hdE : Bd (uW r σ) dE
      (H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) - H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)))
    (hgH : ∀ (C : ℝ) (f : S ρ), Bd (uW r σ) C f → Bd (uW r σ) (gH * C) (H' f))
    (hd0 : 0 ≤ d) (hstep : stepG r e de y1 k dE gH n d ≤ d)
    (hlim : Tendsto (fun m : ℕ => (fun F => H' (Qg tt' ee' ω' Y' F))^[m] E) atTop (𝓝 E')) :
    Bd (uW r σ) d (E' - E) ∧ FieldNorms r σ ee' tt' ω' Y' E' (growOut r e de y1 k n d) := by
  have hall : ∀ m : ℕ, Bd (uW r σ) d ((fun F => H' (Qg tt' ee' ω' Y' F))^[m] E - E) := by
    intro m
    induction m with
    | zero => simpa using Bd.zero (v := uW r σ) hd0
    | succ m ih =>
      rw [Function.iterate_succ_apply']
      exact (grow_step hr hσ he hde hb hk1 hω hn hy ih hee htt hk hfix hdE hgH).mono_C hstep
  have hd : Bd (uW r σ) d (E' - E) :=
    Bd.of_tendsto (l := atTop) (hlim.sub_const E) (Eventually.of_forall hall)
  exact ⟨hd, (grow_pairs hr hσ he hde hb hk1 hω hn hy hd hee htt hk).1⟩

/-- **The iterates converge** to a fixed point in a ball on which `Φ′` maps into itself and is `q`-Lipschitz, `q < 1`. -/
theorem tendsto_iterate_of_lip {α : Type*} [NormedAddCommGroup α] {Φ : α → α} {B : Set α} {q : NNReal} (hq : (q : ℝ) < 1)
    (hmap : Set.MapsTo Φ B B) (hlip : LipschitzOnWith q Φ B) {E E' : α} (hE : E ∈ B) (hE' : E' ∈ B) (hfix : Φ E' = E') :
    Tendsto (fun m : ℕ => Φ^[m] E) atTop (𝓝 E') := by
  have hb : ∀ m : ℕ, ‖Φ^[m] E - E'‖ ≤ (q : ℝ) ^ m * ‖E - E'‖ := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      have hm : Φ^[m] E ∈ B := hmap.iterate m hE
      rw [Function.iterate_succ_apply']
      have h1 := hlip.dist_le_mul (Φ^[m] E) hm E' hE'
      rw [hfix, dist_eq_norm, dist_eq_norm] at h1
      calc ‖Φ (Φ^[m] E) - E'‖ ≤ q * ‖Φ^[m] E - E'‖ := h1
        _ ≤ q * ((q : ℝ) ^ m * ‖E - E'‖) := mul_le_mul_of_nonneg_left ih q.2
        _ = (q : ℝ) ^ (m + 1) * ‖E - E'‖ := by ring
  rw [tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero (fun m => norm_nonneg _) hb ?_
  simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one q.2 hq).mul_const ‖E - E'‖


/-- **`e₁` moves by at most `t(e + de) − t(e)`** when `e` moves by `de` (`e′` real or complex). -/
theorem norm_tt_sub {e de : ℝ} (hde : 0 ≤ de) (hb : e + de < 1) {ee' : ℂ} (hee : ‖ee' - (e : ℂ)‖ ≤ de) :
    ‖ee' / (1 - ee') - (tp e : ℂ)‖ ≤ tp (e + de) - tp e := by
  have he1 : e < 1 := by linarith
  have h1 : 1 - e - de ≤ ‖1 - ee'‖ := by
    have h2 : ‖(1 - (e : ℂ))‖ = 1 - e := by
      have : (1 - (e : ℂ)) = ((1 - e : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
    have h3 : (1 - (e : ℂ)) = (1 - ee') + (ee' - (e : ℂ)) := by ring
    have := norm_sub_norm_le (1 - (e : ℂ)) (ee' - (e : ℂ))
    rw [← h3, h2] at *
    have h4 : ‖(1 - (e : ℂ)) - (ee' - (e : ℂ))‖ = ‖1 - ee'‖ := by congr 1; ring
    rw [h4] at this
    linarith
  have hpos : 0 < 1 - e - de := by linarith
  have h1' : 0 < ‖1 - ee'‖ := lt_of_lt_of_le hpos h1
  have hne : (1 - ee') ≠ 0 := norm_pos_iff.1 h1'
  have he1c : (1 - (e : ℂ)) ≠ 0 := by
    intro h; have : (e : ℂ) = 1 := by linear_combination -h
    have := congrArg Complex.re this; simp at this; linarith
  have heq : ee' / (1 - ee') - (tp e : ℂ) = (ee' - (e : ℂ)) / ((1 - ee') * (1 - (e : ℂ))) := by
    unfold tp; push_cast
    field_simp
    ring
  rw [heq, norm_div, norm_mul]
  have h2 : ‖(1 - (e : ℂ))‖ = 1 - e := by
    have : (1 - (e : ℂ)) = ((1 - e : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by linarith)]
  rw [h2]
  have h5 : tp (e + de) - tp e = de / ((1 - e - de) * (1 - e)) := by
    unfold tp
    have : (1 - (e + de)) ≠ 0 := by linarith
    have : (1 - e) ≠ 0 := by linarith
    field_simp
    ring
  rw [h5, div_le_div_iff₀ (by positivity) (by positivity)]
  have h6 : 0 < 1 - e := by linarith
  calc ‖ee' - (e : ℂ)‖ * ((1 - e - de) * (1 - e)) ≤ de * ((1 - e - de) * (1 - e)) :=
        mul_le_mul_of_nonneg_right hee (by positivity)
    _ ≤ de * (‖1 - ee'‖ * (1 - e)) := by
        refine mul_le_mul_of_nonneg_left ?_ hde
        exact mul_le_mul_of_nonneg_right h1 h6.le


/-- **`grow` at real `e′`** (the real equation `Φ = H Q`): `E = Φ_e(E)`, a ball `B` on which `Φ_{e′, ω′}(·; Y′)` maps into itself and is
`q`-Lipschitz (the base-norm contraction of the node), `E, E′ ∈ B`, `E′` a fixed point. The weighted bound
`‖E′ − E‖ ≤ d` and every field at `(Y′, ω′, e′)` follow from `step(d) ≤ d`, where `dE` bounds `(H_{e′} − H_e) Q(E)` and `gH = 1`. -/
theorem grow_real (hr : 0 < r) (hσ : 0 ≤ σ) {e e' de y1 k d dE : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1)
    (he' : |e' - e| ≤ de) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' : ℂ} {Y Y' E E' : S ρ}
    (hn : FieldNorms r σ (e : ℂ) (e1 e : ℂ) (ω : ℂ) Y E n)
    (hy : Bd (uW r σ) y1 (Y' - Y))
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    (hfix : E = Phi ρ e (ω : ℂ) Y E)
    (hdE : Bd (uW r σ) dE (Hop ρ 0 e' (Qof e (ω : ℂ) Y E) - Hop ρ 0 e (Qof e (ω : ℂ) Y E)))
    {B : Set (S ρ)} {q : NNReal} (hq : (q : ℝ) < 1) (hmap : Set.MapsTo (Phi ρ e' ω' Y') B B)
    (hlip : LipschitzOnWith q (Phi ρ e' ω' Y') B) (hE : E ∈ B) (hE' : E' ∈ B) (hfix' : E' = Phi ρ e' ω' Y' E')
    (hd0 : 0 ≤ d) (hstep : stepG r e de y1 k dE 1 n d ≤ d) :
    Bd (uW r σ) d (E' - E) ∧ FieldNorms r σ (e' : ℂ) (e1 e' : ℂ) ω' Y' E' (growOut r e de y1 k n d) := by
  have hee : ‖(e' : ℂ) - (e : ℂ)‖ ≤ de := by
    rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]; exact he'
  have htt : ‖(e1 e' : ℂ) - (tp e : ℂ)‖ ≤ tp (e + de) - tp e := by
    have h1 := norm_tt_sub hde hb hee
    have : ((e1 e' : ℝ) : ℂ) = (e' : ℂ) / (1 - (e' : ℂ)) := by unfold e1; push_cast; ring
    rwa [this]
  have hlim : Tendsto (fun m : ℕ => (fun F => Hop ρ 0 e' (Qg (e1 e' : ℂ) (e' : ℂ) ω' Y' F))^[m] E) atTop (𝓝 E') :=
    tendsto_iterate_of_lip hq hmap hlip hE hE' hfix'.symm
  have hfixg : E = Hop ρ 0 e (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) := hfix
  exact grow_bounds hr hσ he hde hb hk1 hω hn hy hee htt hk hfixg hdE (fun C f hf => by
    rw [one_mul]; rw [uW_eq_vW] at hf ⊢; exact bd_Hop hr.le e' hf) hd0 hstep hlim


/-- **The multipliers of `B` near a real `ω₀`** (the program's `k = 1/(1 − w₁/w)`, `grow`'s `1/|a + iμω′| ≤ k/|a + iμω|`): for `‖ω′ − ω₀‖ ≤ s|ω₀|`,
`s < 1`, each coefficient of `B(ω′) g − B(ω₀) g` is at most `1/(1−s) − 1` of the coefficient of `B(ω₀) g`. This is the difference form that
`grow`'s `G`, `P` and `Z₁` formulas need; the inequality `|m′| ≤ k|m|` alone does not give it. -/
theorem bop_mult_near {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) {ω' : ℂ} {s : ℝ} (hs : s < 1) (hω : ‖ω' - (ω₀ : ℂ)‖ ≤ s * |ω₀|) (g : S ρ)
    (p : Idx) :
    ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤ (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := by
  obtain ⟨j, μ⟩ := p
  have hω0 : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : 0 ≤ s := by
    by_contra h
    push Not at h
    nlinarith [norm_nonneg (ω' - (ω₀ : ℂ))]
  have hre : ω'.re ≠ 0 := by
    intro h0
    have h1 : |ω₀| ≤ ‖ω' - (ω₀ : ℂ)‖ := by
      have := Complex.abs_re_le_norm (ω' - (ω₀ : ℂ))
      simpa [h0, abs_sub_comm] using this
    nlinarith
  have hre0 : (ω₀ : ℂ).re ≠ 0 := by simpa using hω₀
  rw [coef_Bop ρ 0 ω' hre g j μ, coef_Bop ρ 0 (ω₀ : ℂ) hre0 g j μ, ← sub_mul, norm_mul, norm_mul]
  rw [← mul_assoc]
  refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
  have hk0 : 0 ≤ 1 / (1 - s) - 1 := by
    have : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ (by linarith)]; linarith
    linarith
  by_cases hμ : μ = 0
  · subst hμ
    simp only [Int.cast_zero, mul_zero, zero_mul, add_zero, sub_self, norm_zero]
    exact mul_nonneg hk0 (norm_nonneg _)
  have ha : (2 * ((j : ℂ) + 1)) ≠ 0 := by
    have : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
    intro h; have := congrArg Complex.re h; simp at this; linarith
  have hμr : (μ : ℝ) ≠ 0 := by exact_mod_cast hμ
  have hx'0 : ‖(2 * ((j : ℂ) + 1) + Complex.I * μ * ω')‖ ≥ |(μ : ℝ)| * ((1 - s) * |ω₀|) := by
    have h1 := Complex.abs_im_le_norm (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')
    have h2 : (2 * ((j : ℂ) + 1) + Complex.I * μ * ω').im = μ * ω'.re := by simp
    rw [h2, abs_mul] at h1
    have h3 : (1 - s) * |ω₀| ≤ |ω'.re| := by
      have := Complex.abs_re_le_norm (ω' - (ω₀ : ℂ))
      have h4 : |ω₀| - |ω'.re| ≤ |(ω' - (ω₀ : ℂ)).re| := by
        have : (ω' - (ω₀ : ℂ)).re = ω'.re - ω₀ := by simp
        rw [this]
        have := abs_sub_abs_le_abs_sub ω₀ ω'.re
        rw [abs_sub_comm] at this; exact this
      nlinarith
    calc |(μ : ℝ)| * ((1 - s) * |ω₀|) ≤ |(μ : ℝ)| * |ω'.re| := mul_le_mul_of_nonneg_left h3 (abs_nonneg _)
      _ ≤ _ := h1
  have hpos : 0 < |(μ : ℝ)| * ((1 - s) * |ω₀|) := by
    have : 0 < 1 - s := by linarith
    positivity
  have hx' : (2 * ((j : ℂ) + 1) + Complex.I * μ * ω') ≠ 0 := by
    intro h; rw [h, norm_zero] at hx'0; linarith
  have hx : (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ)) ≠ 0 := by
    intro h
    have := congrArg Complex.im h; simp at this
    rcases this with h | h
    · exact hμ h
    · exact hω₀ h
  have heq : (2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * ω') - (2 * ((j : ℂ) + 1)) /
      (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ)) =
      (2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ)) *
        (Complex.I * μ * ((ω₀ : ℂ) - ω') / (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')) := by
    field_simp; ring
  have hq : ‖Complex.I * μ * ((ω₀ : ℂ) - ω') / (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')‖ ≤ 1 / (1 - s) - 1 := by
    rw [norm_div, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast]
    have hn : ‖(ω₀ : ℂ) - ω'‖ ≤ s * |ω₀| := by rw [norm_sub_rev]; exact hω
    rw [div_le_iff₀ (lt_of_lt_of_le hpos hx'0)]
    have h1s : 0 < 1 - s := by linarith
    have h1s' : (1 - s) ≠ 0 := h1s.ne'
    have : 1 / (1 - s) - 1 = s / (1 - s) := by field_simp; ring
    rw [this]
    calc (|(μ : ℝ)|) * ‖(ω₀ : ℂ) - ω'‖ ≤ |(μ : ℝ)| * (s * |ω₀|) := mul_le_mul_of_nonneg_left hn (abs_nonneg _)
      _ = s / (1 - s) * (|(μ : ℝ)| * ((1 - s) * |ω₀|)) := by field_simp
      _ ≤ _ := mul_le_mul_of_nonneg_left hx'0 (div_nonneg hs0 h1s.le)
  rw [heq, norm_mul]
  calc ‖(2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ))‖ * ‖Complex.I * μ * ((ω₀ : ℂ) - ω') /
        (2 * ((j : ℂ) + 1) + Complex.I * μ * ω')‖
      ≤ ‖(2 * ((j : ℂ) + 1)) / (2 * ((j : ℂ) + 1) + Complex.I * μ * (ω₀ : ℂ))‖ * (1 / (1 - s) - 1) :=
        mul_le_mul_of_nonneg_left hq (norm_nonneg _)
    _ = _ := mul_comm _ _


theorem bd_iff_norm {C : ℝ} {f : S ρ} : Bd (uW ρ 0) C f ↔ ‖f‖ ≤ C := by
  have : uW ρ 0 = fun p : Idx => ρ ^ p.1 := funext fun p => by simp [uW]
  rw [this]; exact bd_wt_iff

theorem FieldNorms.base {e : ℂ} {tt ω : ℂ} {Y E : S ρ} {n : GN} (h : FieldNorms ρ 0 e tt ω Y E n) :
    ‖Y‖ ≤ n.Y ∧ ‖E‖ ≤ n.E := ⟨bd_iff_norm.1 h.hY, bd_iff_norm.1 h.hE⟩

/-- **The fields on a ball of `E`** (the weight `ρ`, `σ = 0`, so plain norms): the center's fields at `(Y, ω, e)` with norms `n`, `E₁` within
`d₁` of `E`, and `(Y′, ω′, e′)` in reach. Then on `closedBall E₁ ε₁`, `‖W‖, ‖Z‖, ‖P‖, ‖E″‖` are at most the program's `growOut` at `d = ε₁ + d₁`
(the numbers `Wb, Zb, Pb, Eb` of `NodeBd` and of `CNums`'s `hbd`). -/
theorem ball_bounds {e de y1 k d₁ ε₁ : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E₁ : S ρ}
    (hn : FieldNorms ρ 0 (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : ‖Y' - Y‖ ≤ y1) (hE₁ : ‖E₁ - E‖ ≤ d₁)
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖) :
    ∀ E'' ∈ Metric.closedBall E₁ ε₁,
      ‖Wof ρ Y' E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).W ∧ ‖Zof ρ ω' Y' E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).Z ∧
      ‖PofC ρ ee' ω' Y' E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).P ∧ ‖E''‖ ≤ (growOut ρ e de y1 k n (ε₁ + d₁)).E := by
  intro E'' hE''
  have hd : ‖E'' - E‖ ≤ ε₁ + d₁ := by
    have h1 : ‖E'' - E₁‖ ≤ ε₁ := by simpa [dist_eq_norm] using Metric.mem_closedBall.1 hE''
    calc ‖E'' - E‖ = ‖(E'' - E₁) + (E₁ - E)‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add h1 hE₁)
  have hdb : Bd (uW ρ 0) (ε₁ + d₁) (E'' - E) := bd_iff_norm.2 hd
  have hyb : Bd (uW ρ 0) y1 (Y' - Y) := bd_iff_norm.2 hy
  have hρ : 0 < ρ := Fact.out
  have := (grow_pairs hρ le_rfl he hde hb hk1 hω hn hyb hdb hee htt hk).1
  exact ⟨bd_iff_norm.1 this.hW, bd_iff_norm.1 this.hZ, bd_iff_norm.1 this.hP, bd_iff_norm.1 this.hE⟩


/-- **The residual of `E₁` at the moved point**: `‖H′ Q′(E₁) − E‖ ≤ step(d₁)` when `‖E₁ − E‖ ≤ d₁` (weight `ρ`). -/
theorem res_bound {e de y1 k d₁ dE gH : ℝ} (he : 0 ≤ e) (hde : 0 ≤ de) (hb : e + de < 1) (hk1 : 1 ≤ k)
    {n : GN} {ω : ℝ} (hω : ω ≠ 0) {ω' ee' tt' : ℂ} {Y Y' E E₁ : S ρ}
    (hn : FieldNorms ρ 0 (e : ℂ) (tp e : ℂ) (ω : ℂ) Y E n)
    (hy : ‖Y' - Y‖ ≤ y1) (hE₁ : ‖E₁ - E‖ ≤ d₁)
    (hee : ‖ee' - (e : ℂ)‖ ≤ de) (htt : ‖tt' - (tp e : ℂ)‖ ≤ tp (e + de) - tp e)
    (hk : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖ ≤
      (k - 1) * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) g)‖)
    {H H' : S ρ →L[ℂ] S ρ} (hfix : E = H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)) (hdE : ‖H' (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E) -
      H (Qg (tp e : ℂ) (e : ℂ) (ω : ℂ) Y E)‖ ≤ dE)
    (hgH : ∀ f : S ρ, ‖H' f‖ ≤ gH * ‖f‖) (hgH0 : 0 ≤ gH) :
    ‖H' (Qg tt' ee' ω' Y' E₁) - E‖ ≤ stepG ρ e de y1 k dE gH n d₁ := by
  have hρ : 0 < ρ := Fact.out
  have hd₁ : 0 ≤ d₁ := (norm_nonneg _).trans hE₁
  refine bd_iff_norm.1 (grow_step hρ le_rfl he hde hb hk1 hω hn (bd_iff_norm.2 hy) (bd_iff_norm.2 hE₁) hee htt hk hfix
    (bd_iff_norm.2 hdE) (fun C f hf => bd_iff_norm.2 ?_))
  have := (bd_iff_norm.1 hf)
  exact (hgH f).trans (mul_le_mul_of_nonneg_left this hgH0)


end Step

section Node

/-- **`NodeBd` from the numbers at the node** (`NKBindNums.nodeNums_of_bd`'s input, row 76): the node's center fields at `(Y_k, ω₀, e_k)` with norms `n` (value
at one point), `E₁ = E` (its fixed point), the moves `y1`, `w1 ≤ s|ω₀|`, `de`, and `dE` (the bound of `(H_{e′} − H_{e_k}) Q(E)`). Every
`NodeBd` number (`Wb, Zb, Pb, Eb` on the ball of radius `ε₁` about `E`, the residual of `E`) is the program's `growOut` at `d = ε₁` and
`step(0)`. -/
theorem nodeBd_of_numbers {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 s dE : ℝ} (hek : 0 ≤ ek) (hde : 0 ≤ de) (hb : ek + de < 1)
    {n : GN} {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) {E : S ρ}
    (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) (hs0 : 0 ≤ s) (hs : s < 1) (hw1 : w1 ≤ s * |ω₀|)
    (hdE : ∀ e' ∈ P, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE)
    (r : NodeRow) (hWb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).W ≤ r.Wb)
    (hZb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).Z ≤ r.Zb) (hPb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).P ≤ r.Pb)
    (hEb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).E ≤ r.Eb)
    (hres : stepG ρ ek de y1 (1 / (1 - s)) dE 1 n 0 < (1 - (r.q : ℝ)) * r.eps1) :
    NodeBd P x₀ ek de y1 w1 r E := by
  have hs1 : 0 < 1 - s := by linarith
  have hk1 : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ hs1]; linarith
  have hnorm : ∀ e' : ℝ, |e' - ek| ≤ de → ‖(e' : ℂ) - (ek : ℂ)‖ ≤ de ∧ ‖(e1 e' : ℂ) - (tp ek : ℂ)‖ ≤ tp (ek + de) - tp ek := by
    intro e' he'
    have hee : ‖(e' : ℂ) - (ek : ℂ)‖ ≤ de := by
      rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]; exact he'
    refine ⟨hee, ?_⟩
    have h1 := norm_tt_sub hde hb hee
    have : ((e1 e' : ℝ) : ℂ) = (e' : ℂ) / (1 - (e' : ℂ)) := by unfold e1; push_cast; ring
    rwa [this]
  have hmult : ∀ y : S ρ × ℂ, ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 → ∀ (g : S ρ) (p : Idx),
      ‖Alg.coef p (Bop ρ 0 y.2 g) - Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤ (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := by
    intro y hy g p
    rw [hθ] at hy
    exact bop_mult_near hω₀ hs (hy.trans hw1) g p
  have hfixg : E = Hop ρ 0 ek (Qg (tp ek : ℂ) (ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) := hfix
  have hgH' : ∀ (e' : ℝ) (f : S ρ), ‖Hop ρ 0 e' f‖ ≤ 1 * ‖f‖ := fun e' f => by
    rw [one_mul]; exact ((Hop ρ 0 e').le_opNorm f).trans (mul_le_of_le_one_left (norm_nonneg _) (norm_Hop_le ρ 0 e'))
  constructor
  · intro e' he' hd y hy1 hy2
    obtain ⟨hee, htt⟩ := hnorm e' hd
    have := ball_bounds (d₁ := 0) (ε₁ := r.eps1) hek hde hb hk1 hω₀ (ω' := y.2) (ee' := (e' : ℂ)) (tt' := (e1 e' : ℂ))
      (Y' := y.1) (E₁ := E) hn hy1 (by simp) hee htt (hmult y hy2)
    refine ⟨fun E'' hE'' => ?_, fun E'' hE'' => ?_, fun E'' hE'' => ?_, fun E'' hE'' => ?_⟩
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.1.trans hWb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.1.trans hZb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.2.1.trans hPb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.2.2.trans hEb
  · intro e' he' hd y hy1 hy2
    obtain ⟨hee, htt⟩ := hnorm e' hd
    have h1 := res_bound (d₁ := 0) (dE := dE) (gH := 1) hek hde hb hk1 hω₀ (ω' := y.2) (ee' := (e' : ℂ)) (tt' := (e1 e' : ℂ))
      (Y' := y.1) (E₁ := E) hn hy1 (by simp) hee htt (hmult y hy2) (H := Hop ρ 0 ek) (H' := Hop ρ 0 e') hfixg (hdE e' he' hd)
      (hgH' e') zero_le_one
    have h2 : Phi ρ e' y.2 y.1 E = Hop ρ 0 e' (Qg (e1 e' : ℂ) (e' : ℂ) y.2 y.1 E) := rfl
    rw [h2]
    exact lt_of_le_of_lt h1 hres


/-- **The contraction on the node's ball**, from `NodeBd` and the arithmetic of the row (`NodeArith`): for every `e′` in the cell and every `(Y, ω)` in reach,
`Φ_{e′}(·; Y, ω)` maps `closedBall E₁ ε₁` into itself and is `q`-Lipschitz there, so it has one fixed point `E*` in it. -/
theorem nodeBd_fixed {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 w1 s : ℝ} {r : NodeRow} {E₁ : S ρ} {ω₀ : ℝ} {ρq : ℚ} (hρq : ρ = ρq)
    (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) (hs : s < 1) (hw1 : w1 ≤ s * |ω₀|) (hK : 1 / (1 - s) ≤ (r.K : ℝ))
    (hε : 0 < r.eps1) (hq0 : 0 ≤ r.q) (hq1 : r.q < 1) (hK0 : 0 ≤ r.K) (hW0 : 0 ≤ r.Wb) (hZ0 : 0 ≤ r.Zb) (hP0 : 0 ≤ r.Pb) (hE0 : 0 ≤ r.Eb)
    (hρε : ρq * r.eps1 < 1) (hqb : qbRat ρq r.bk r.K r.Wb r.Zb r.Pb r.Eb r.eps1 ≤ r.q) (hbk0 : 0 ≤ r.bk) (hbk1 : r.bk < 1)
    (hbk : ek + de ≤ r.bk) (hPnn : ∀ e' ∈ P, 0 ≤ e') (h : NodeBd P x₀ ek de y1 w1 r E₁) :
    ∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1 → ‖y.2 - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1 →
      Set.MapsTo (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) (closedBall E₁ (r.eps1 : ℝ)) ∧
      LipschitzOnWith ((r.q : ℝ).toNNReal) (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) ∧ ∃ E ∈ closedBall E₁ (r.eps1 : ℝ), E = Phi ρ e' y.2 y.1 E := by
  intro e' he' hd y hy1 hy2
  have hρ : 0 < ρ := Fact.out
  have hq0' : (0 : ℝ) ≤ r.q := by exact_mod_cast hq0
  have hq1' : (r.q : ℝ) < 1 := by exact_mod_cast hq1
  have hε' : (0 : ℝ) < r.eps1 := by exact_mod_cast hε
  have he0 := hPnn e' he'
  have he1 : e' ≤ r.bk := by linarith [(abs_le.1 hd).2]
  have he1' : e' < 1 := lt_of_le_of_lt he1 (by exact_mod_cast hbk1)
  have hqe : qb ρ e' (r.K : ℝ) (r.Wb : ℝ) (r.Zb : ℝ) (r.Pb : ℝ) (r.Eb : ℝ) (r.eps1 : ℝ) ≤ (r.q : ℝ) :=
    qb_le_box hρq hbk1 hbk0 hK0 hW0 hZ0 hP0 hE0 hε.le hρε hqb he0 he1
  obtain ⟨hW, hZ, hP, hE⟩ := h.1 e' he' hd y hy1 hy2
  have hB : ‖Bop ρ 0 y.2‖ ≤ (r.K : ℝ) / ρ := by
    have h3 : ‖y.2 - (ω₀ : ℂ)‖ ≤ s * |ω₀| := by rw [← hθ]; exact hy2.trans hw1
    have := norm_Bop_near (ρ := ρ) hω₀ hs h3
    refine this.trans ?_
    calc 1 / ρ * (1 / (1 - s)) ≤ 1 / ρ * (r.K : ℝ) := mul_le_mul_of_nonneg_left hK (by positivity)
      _ = (r.K : ℝ) / ρ := by ring
  have hlip := lip_Phi (ρ := ρ) ⟨he0, he1'⟩ hε'.le hB hW hZ hP hE
  have hlip' : ∀ E ∈ closedBall E₁ (r.eps1 : ℝ), ∀ E' ∈ closedBall E₁ (r.eps1 : ℝ),
      ‖Phi ρ e' y.2 y.1 E - Phi ρ e' y.2 y.1 E'‖ ≤ (r.q : ℝ) * ‖E - E'‖ := fun E hE E' hE' =>
    (hlip E hE E' hE').trans (mul_le_mul_of_nonneg_right hqe (norm_nonneg _))
  have hres := h.2 e' he' hd y hy1 hy2
  have hmap : Set.MapsTo (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) (closedBall E₁ (r.eps1 : ℝ)) := fun E hE => by
    rw [mem_closedBall, dist_eq_norm]
    have h1 := hlip' E hE E₁ (mem_closedBall_self hε'.le)
    have h2 : ‖E - E₁‖ ≤ r.eps1 := by simpa [dist_eq_norm] using mem_closedBall.1 hE
    calc ‖Phi ρ e' y.2 y.1 E - E₁‖ = ‖(Phi ρ e' y.2 y.1 E - Phi ρ e' y.2 y.1 E₁) + (Phi ρ e' y.2 y.1 E₁ - E₁)‖ := by congr 1; abel
      _ ≤ _ := norm_add_le _ _
      _ ≤ r.q * r.eps1 + (1 - r.q) * r.eps1 := add_le_add (h1.trans (mul_le_mul_of_nonneg_left h2 hq0')) hres.le
      _ = r.eps1 := by ring
  have hLip : LipschitzOnWith ((r.q : ℝ).toNNReal) (Phi ρ e' y.2 y.1) (closedBall E₁ (r.eps1 : ℝ)) := by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal _ hq0']
    exact hlip' E hE E' hE'
  have hqn : (((r.q : ℝ).toNNReal : NNReal) : ℝ) < 1 := by rwa [Real.coe_toNNReal _ hq0']
  exact ⟨hmap, hLip, exists_fix_of_contr hqn hε' y.2 y.1 hmap hLip⟩


/-- **`NodeNums` from the numbers at the node** (replaces `hnodesB` of `box_certificate`): the arithmetic of the row (`NodeArith`) and the node's own
numbers: the center's fields at `(Y_k, ω₀, e_k)` with norms `n` (a value at one point), their fixed point `E`, `dE` bounding
`(H_{e′} − H_{e_k}) Q(E)` over the cell, and the row's `Wb, Zb, Pb, Eb` at least `grow`'s output at `d = ε₁` and the row's `q` with
`step(0) < (1 − q) ε₁`. -/
theorem nodeNums_of_node {a b : ℚ} (ha : 0 ≤ a) {x₀ : ℝ → EOdd ρ} {ek de y1 w1 dE : ℝ} {r : NodeRow} {ρq : ℚ} (hρ : ρ = ρq) {ω₀ : ℝ}
    (hω : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) (hω0 : ω₀ ≠ 0) (hbk0 : 0 ≤ r.bk) (hbk1 : r.bk < 1) (hbk : ek + de ≤ r.bk)
    (hek0 : 0 ≤ ek) (hde0 : 0 ≤ de) (hs0 : 0 ≤ (r.s : ℝ)) (hs : (r.s : ℝ) < 1) (hw1 : w1 ≤ r.s * |ω₀|) (hK : 1 / (1 - (r.s : ℝ)) ≤ r.K)
    (hε : 0 < r.eps1) (hq0 : 0 ≤ r.q) (hq1 : r.q < 1) (hK0 : 0 ≤ r.K) (hW0 : 0 ≤ r.Wb) (hZ0 : 0 ≤ r.Zb) (hP0 : 0 ≤ r.Pb) (hE0 : 0 ≤ r.Eb)
    (hρε : ρq * r.eps1 < 1) (hqb : qbRat ρq r.bk r.K r.Wb r.Zb r.Pb r.Eb r.eps1 ≤ r.q)
    {n : GN} {E : S ρ} (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)
    (hdE : ∀ e' ∈ Icc (a : ℝ) b, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE)
    (hWb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).W ≤ r.Wb)
    (hZb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).Z ≤ r.Zb)
    (hPb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).P ≤ r.Pb)
    (hEb : (growOut ρ ek de y1 (1 / (1 - (r.s : ℝ))) n (r.eps1 : ℝ)).E ≤ r.Eb)
    (hres : stepG ρ ek de y1 (1 / (1 - (r.s : ℝ))) dE 1 n 0 < (1 - (r.q : ℝ)) * r.eps1) :
    NodeNums (Icc (a : ℝ) b) x₀ ek de y1 w1 := by
  have hbd := nodeBd_of_numbers (P := Icc (a : ℝ) b) hek0 hde0 (by have : (r.bk : ℝ) < 1 := by exact_mod_cast hbk1
                                                                   linarith) hω0 hω hn hfix hs0 hs hw1 hdE r hWb hZb hPb hEb hres
  exact nodeNums_of_bd ha hbk0 hbk1 hbk hρ hω hω0 hs hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb hbd


/-- `NKFieldWF.fieldContrE_of_lip` with the constant `q` kept and the fixed point in the ball (a copy of its proof). -/
theorem fieldContrE_of_lip' {P : Set ℝ} (hP : P ⊆ Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ} (hx : x.2.re ≠ 0)
    {E₁ : S ρ} {ε₁ q : ℝ} (hq0 : 0 ≤ q) (hq : q < 1) (hε : 0 < ε₁)
    (hLy : ∀ᶠ y in 𝓝 x, ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e y.2 y.1 E - Phi ρ e y.2 y.1 E'‖ ≤ q * ‖E - E'‖)
    (hLe : ∀ᶠ e' in 𝓝[P] e, ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e' x.2 x.1 E - Phi ρ e' x.2 x.1 E'‖ ≤ q * ‖E - E'‖)
    (hres : ‖Phi ρ e x.2 x.1 E₁ - E₁‖ < (1 - q) * ε₁) :
    ∃ (E₀ : S ρ) (ε : ℝ), E₀ ∈ closedBall E₁ ε₁ ∧ FieldContrE P e x E₀ ε q.toNNReal := by
  have hq1 : 0 < 1 - q := by linarith
  have hlip : ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e x.2 x.1 E - Phi ρ e x.2 x.1 E'‖ ≤ q * ‖E - E'‖ := hLy.self_of_nhds
  set Φ := Phi ρ e x.2 x.1 with hΦ
  have hmap : MapsTo Φ (closedBall E₁ ε₁) (closedBall E₁ ε₁) := fun E hE => by
    rw [mem_closedBall, dist_eq_norm]
    have h1 := hlip E hE E₁ (mem_closedBall_self hε.le)
    have h2 : ‖E - E₁‖ ≤ ε₁ := by simpa [dist_eq_norm] using mem_closedBall.1 hE
    calc ‖Φ E - E₁‖ = ‖(Φ E - Φ E₁) + (Φ E₁ - E₁)‖ := by congr 1; abel
      _ ≤ ‖Φ E - Φ E₁‖ + ‖Φ E₁ - E₁‖ := norm_add_le _ _
      _ ≤ q * ε₁ + (1 - q) * ε₁ := add_le_add (h1.trans (mul_le_mul_of_nonneg_left h2 hq0)) hres.le
      _ = ε₁ := by ring
  have hLip : LipschitzOnWith q.toNNReal Φ (closedBall E₁ ε₁) := by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal q hq0]
    exact hlip E hE E' hE'
  have hqn : (q.toNNReal : ℝ) < 1 := by rwa [Real.coe_toNNReal q hq0]
  obtain ⟨E₀, hE₀, hfix⟩ := exists_fix_of_contr hqn hε x.2 x.1 hmap hLip
  have hdist : ‖E₀ - E₁‖ < ε₁ := by
    have h1 := hlip E₀ hE₀ E₁ (mem_closedBall_self hε.le)
    have h3 : ‖E₀ - E₁‖ ≤ q * ‖E₀ - E₁‖ + ‖Φ E₁ - E₁‖ := by
      calc ‖E₀ - E₁‖ = ‖(Φ E₀ - Φ E₁) + (Φ E₁ - E₁)‖ := by
            rw [sub_add_sub_cancel, show Φ E₀ = E₀ from hfix.symm]
        _ ≤ ‖Φ E₀ - Φ E₁‖ + ‖Φ E₁ - E₁‖ := norm_add_le _ _
        _ ≤ _ := add_le_add h1 le_rfl
    nlinarith [norm_nonneg (E₀ - E₁)]
  set ε := ε₁ - ‖E₀ - E₁‖ with hεdef
  have hεpos : 0 < ε := by linarith
  have hsub : closedBall E₀ ε ⊆ closedBall E₁ ε₁ := fun E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    calc ‖E - E₁‖ = ‖(E - E₀) + (E₀ - E₁)‖ := by congr 1; abel
      _ ≤ ‖E - E₀‖ + ‖E₀ - E₁‖ := norm_add_le _ _
      _ ≤ ε + ‖E₀ - E₁‖ := add_le_add hE le_rfl
      _ = ε₁ := by rw [hεdef]; ring
  have hmapsto : ∀ (Ψ : S ρ → S ρ), (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Ψ E - Ψ E'‖ ≤ q * ‖E - E'‖) →
      ‖Ψ E₀ - E₀‖ < (1 - q) * ε → MapsTo Ψ (closedBall E₀ ε) (closedBall E₀ ε) := fun Ψ hΨ hr E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    have h1 := hΨ E (hsub (by simpa [dist_eq_norm] using hE)) E₀ hE₀
    calc ‖Ψ E - E₀‖ = ‖(Ψ E - Ψ E₀) + (Ψ E₀ - E₀)‖ := by congr 1; abel
      _ ≤ ‖Ψ E - Ψ E₀‖ + ‖Ψ E₀ - E₀‖ := norm_add_le _ _
      _ ≤ q * ε + (1 - q) * ε := add_le_add (h1.trans (mul_le_mul_of_nonneg_left hE hq0)) hr.le
      _ = ε := by ring
  have hlipsub : ∀ (Ψ : S ρ → S ρ), (∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁, ‖Ψ E - Ψ E'‖ ≤ q * ‖E - E'‖) →
      LipschitzOnWith q.toNNReal Ψ (closedBall E₀ ε) := fun Ψ hΨ => by
    refine LipschitzOnWith.of_dist_le_mul fun E hE E' hE' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal q hq0]
    exact hΨ E (hsub hE) E' (hsub hE')
  have hr0 : 0 < (1 - q) * ε := mul_pos hq1 hεpos
  have hfix' : Phi ρ e x.2 x.1 E₀ = E₀ := hfix.symm
  have hcy : ∀ᶠ y in 𝓝 x, ‖Phi ρ e y.2 y.1 E₀ - E₀‖ < (1 - q) * ε := by
    have h := (continuousAt_Phi_y e hx E₀).tendsto
    rw [hfix'] at h
    exact (tendsto_iff_norm_sub_tendsto_zero.1 h).eventually_lt_const hr0
  have hce : ∀ᶠ e' in 𝓝[P] e, ‖Phi ρ e' x.2 x.1 E₀ - E₀‖ < (1 - q) * ε := by
    have h := (((continuousOn_Phi x.2 x.1 E₀).mono hP) e he).tendsto
    rw [hfix'] at h
    exact (tendsto_iff_norm_sub_tendsto_zero.1 h).eventually_lt_const hr0
  refine ⟨E₀, ε, hE₀, ⟨⟨hx, hqn, hεpos, hfix, ?_⟩, ?_⟩⟩
  · filter_upwards [hLy, hcy] with y hy hy'
    exact ⟨hmapsto _ hy hy', hlipsub _ hy⟩
  · filter_upwards [hLe, hce] with e' hy hy'
    exact ⟨hmapsto _ hy hy', hlipsub _ hy⟩


/-- **`FieldContrE` at a point strictly inside a cell, with the constant of the node's row**: from the Lipschitz bound `q` and the residual on the node's
ball for every `e′` of the cell and every `(Y, ω)` in reach (the data of `NodeBd`), at a center whose `R′`-neighborhood is in reach. -/
theorem fieldContrE_node {P : Set ℝ} (hP : P ⊆ Ico 0 1) {ek de y1 w1 R' e q ε₁ : ℝ} {Yk : S ρ} {ωk : ℂ} {E₁ : S ρ}
    (hq0 : 0 ≤ q) (hq1 : q < 1) (hε : 0 < ε₁)
    (hlip : ∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - Yk‖ ≤ y1 → ‖y.2 - ωk‖ ≤ w1 → ∀ E ∈ closedBall E₁ ε₁, ∀ E' ∈ closedBall E₁ ε₁,
      ‖Phi ρ e' y.2 y.1 E - Phi ρ e' y.2 y.1 E'‖ ≤ q * ‖E - E'‖)
    (hres : ∀ e' ∈ P, |e' - ek| ≤ de → ∀ y : S ρ × ℂ, ‖y.1 - Yk‖ ≤ y1 → ‖y.2 - ωk‖ ≤ w1 → ‖Phi ρ e' y.2 y.1 E₁ - E₁‖ < (1 - q) * ε₁)
    (he : e ∈ P) (hde : |e - ek| < de) {Y : S ρ} {ω : ℂ} (hY : ‖Y - Yk‖ + R' ≤ y1) (hω : ‖ω - ωk‖ + R' ≤ w1) (hR' : 0 < R')
    (hre : ω.re ≠ 0) :
    ∃ (E₀ : S ρ) (ε : ℝ), E₀ ∈ closedBall E₁ ε₁ ∧ FieldContrE P e (Y, ω) E₀ ε q.toNNReal := by
  have hU : ∀ᶠ y in 𝓝 ((Y, ω) : S ρ × ℂ), ‖y.1 - Y‖ < R' ∧ ‖y.2 - ω‖ < R' := by
    have hopen : IsOpen {y : S ρ × ℂ | ‖y.1 - Y‖ < R' ∧ ‖y.2 - ω‖ < R'} :=
      have hc1 : Continuous fun y : S ρ × ℂ => ‖y.1 - Y‖ := by fun_prop
      have hc2 : Continuous fun y : S ρ × ℂ => ‖y.2 - ω‖ := by fun_prop
      (isOpen_lt hc1 continuous_const).inter (isOpen_lt hc2 continuous_const)
    exact hopen.mem_nhds ⟨by simpa using hR', by simpa using hR'⟩
  have hreach : ∀ y : S ρ × ℂ, ‖y.1 - Y‖ < R' → ‖y.2 - ω‖ < R' → ‖y.1 - Yk‖ ≤ y1 ∧ ‖y.2 - ωk‖ ≤ w1 := fun y h1 h2 => by
    constructor
    · have := norm_sub_le_norm_sub_add_norm_sub y.1 Y Yk
      linarith
    · have := norm_sub_le_norm_sub_add_norm_sub y.2 ω ωk
      linarith
  have hI : Icc (e - (de - |e - ek|)) (e + (de - |e - ek|)) ∈ 𝓝 e := Icc_mem_nhds (by linarith) (by linarith)
  refine fieldContrE_of_lip' hP he hre hq0 hq1 hε ?_ ?_ ?_
  · filter_upwards [hU] with y hy
    obtain ⟨h1, h2⟩ := hreach y hy.1 hy.2
    exact fun E hE E' hE' => hlip e he (by linarith [abs_nonneg (e - ek)]) y h1 h2 E hE E' hE'
  · filter_upwards [eventually_mem_nhdsWithin, nhdsWithin_le_nhds hI] with e' he' hI'
    have hd' : |e' - ek| ≤ de := by
      have h1 : |e' - e| ≤ de - |e - ek| := by rw [abs_le]; constructor <;> linarith [hI'.1, hI'.2]
      calc |e' - ek| = |(e' - e) + (e - ek)| := by ring_nf
        _ ≤ |e' - e| + |e - ek| := abs_add_le _ _
        _ ≤ de := by linarith
    obtain ⟨h1, h2⟩ := hreach (Y, ω) (by simpa using hR') (by simpa using hR')
    exact fun E hE E' hE' => hlip e' he' hd' (Y, ω) h1 h2 E hE E' hE'
  · exact hres e he (by linarith [abs_nonneg (e - ek)]) (Y, ω) (by linarith) (by linarith)

end Node


section Tau

variable {r σ : ℝ}

theorem FieldNorms.toFieldBd {e : ℝ} {ω : ℂ} {Y E : S ρ} {n : GN} (h : FieldNorms r σ (e : ℂ) (e1 e : ℂ) ω Y E n) :
    FieldBd r σ e ω Y E n.c n.W n.G n.Y1 n.Z1 n.R1 :=
  ⟨h.hc, h.hW, h.hG, h.hY1, h.hZ1, h.hR1⟩

/-- **`TauFields` from the norms of the fields at the weights `ρ` and `ρx′`** (the packaging of the real field's numbers: nk_box.py:102-109):
`E₀` is the fixed point of the contraction `FieldContrE`, in the ball of the ellipse, and `n₁`, `nₓ` bound its fields at the two weights. -/
theorem tauFields_of_norms {P : Set ℝ} {x₀R : ℝ → EOdd ρ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ e x' : ℝ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} {Y : S ρ} {ω : ℝ}
    (hF : FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q) (hω : ω ≠ 0) (hθ : thetaX ρ (x₀R e : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀C (e : ℂ) = (Y, (ω : ℂ))) (hball : E₀ ∈ closedBall E₁ ε₁) {n₁ nₓ : GN}
    (h1 : FieldNorms ρ 0 (e : ℂ) (e1 e : ℂ) (ω : ℂ) Y E₀ n₁) (hx : FieldNorms (ρ * x') 0 (e : ℂ) (e1 e : ℂ) (ω : ℂ) Y E₀ nₓ)
    {Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ}
    (hPx : nₓ.P ≤ Px) (hEx : nₓ.E ≤ Ex) (hnY : n₁.Y ≤ nY) (hnZ : n₁.Z ≤ nZ) (hnE : n₁.E ≤ nE)
    (hcn : n₁.c ≤ cn) (hWn : n₁.W ≤ Wn) (hGn : n₁.G ≤ Gn) (hy1 : n₁.Y1 ≤ y1) (hz1 : n₁.Z1 ≤ z1) (hr1 : n₁.R1 ≤ r1)
    (hcx : nₓ.c ≤ cx) (hWx : nₓ.W ≤ Wx) (hGx : nₓ.G ≤ Gx) (hy1x : nₓ.Y1 ≤ y1x) (hz1x : nₓ.Z1 ≤ z1x) (hr1x : nₓ.R1 ≤ r1x)
    (hq1 : qB Wn z1 r1 < 1) (hqx : qB Wx z1x r1x < 1) :
    TauFields P x₀R x₀C E₁ ε₁ e x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x := by
  refine ⟨E₀, ε, q, Y, ω, hF, hω, hθ, hx₀, hball, (hx.hP).mono_C hPx, (hx.hE).mono_C hEx, ?_, hq1, ?_, hqx,
    (bd_iff_norm.1 h1.hY).trans hnY, (bd_iff_norm.1 h1.hZ).trans hnZ, (bd_iff_norm.1 h1.hE).trans hnE⟩
  · have := h1.toFieldBd
    exact ⟨this.c.mono_C hcn, this.W.mono_C hWn, this.G.mono_C hGn, this.Y1.mono_C hy1, this.Z1.mono_C hz1, this.R1.mono_C hr1⟩
  · have := hx.toFieldBd
    exact ⟨this.c.mono_C hcx, this.W.mono_C hWx, this.G.mono_C hGx, this.Y1.mono_C hy1x, this.Z1.mono_C hz1x, this.R1.mono_C hr1x⟩

/-- The same with the extra `Z` norms of `TauFieldsW` (the column of `ω`). -/
theorem tauFieldsW_of_norms {P : Set ℝ} {x₀R : ℝ → EOdd ρ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ e x' : ℝ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} {Y : S ρ} {ω : ℝ}
    (hF : FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q) (hω : ω ≠ 0) (hθ : thetaX ρ (x₀R e : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀C (e : ℂ) = (Y, (ω : ℂ))) (hball : E₀ ∈ closedBall E₁ ε₁) {n₁ nₓ : GN}
    (h1 : FieldNorms ρ 0 (e : ℂ) (e1 e : ℂ) (ω : ℂ) Y E₀ n₁) (hx : FieldNorms (ρ * x') 0 (e : ℂ) (e1 e : ℂ) (ω : ℂ) Y E₀ nₓ)
    {Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ}
    (hPx : nₓ.P ≤ Px) (hEx : nₓ.E ≤ Ex) (hnY : n₁.Y ≤ nY) (hnE : n₁.E ≤ nE)
    (hcn : n₁.c ≤ cn) (hWn : n₁.W ≤ Wn) (hGn : n₁.G ≤ Gn) (hy1 : n₁.Y1 ≤ y1) (hz1 : n₁.Z1 ≤ z1) (hr1 : n₁.R1 ≤ r1)
    (hcx : nₓ.c ≤ cx) (hWx : nₓ.W ≤ Wx) (hGx : nₓ.G ≤ Gx) (hy1x : nₓ.Y1 ≤ y1x) (hz1x : nₓ.Z1 ≤ z1x) (hr1x : nₓ.R1 ≤ r1x)
    (hZn : n₁.Z ≤ Zn) (hZx : nₓ.Z ≤ Zx) (hq1 : qB Wn z1 r1 < 1) (hqx : qB Wx z1x r1x < 1) :
    TauFieldsW P x₀R x₀C E₁ ε₁ e x' Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx := by
  refine ⟨E₀, ε, q, Y, ω, hF, hω, hθ, hx₀, hball, (hx.hP).mono_C hPx, (hx.hE).mono_C hEx, ?_, ?_, hq1, ?_, ?_, hqx,
    (bd_iff_norm.1 h1.hY).trans hnY, (bd_iff_norm.1 h1.hE).trans hnE⟩
  · have := h1.toFieldBd
    exact ⟨this.c.mono_C hcn, this.W.mono_C hWn, this.G.mono_C hGn, this.Y1.mono_C hy1, this.Z1.mono_C hz1, this.R1.mono_C hr1⟩
  · rw [← uW_eq_vW]; exact h1.hZ.mono_C hZn
  · have := hx.toFieldBd
    exact ⟨this.c.mono_C hcx, this.W.mono_C hWx, this.G.mono_C hGx, this.Y1.mono_C hy1x, this.Z1.mono_C hz1x, this.R1.mono_C hr1x⟩
  · rw [← uW_eq_vW]; exact hx.hZ.mono_C hZx

end Tau


section Center

variable {r σ : ℝ}

/-- **The weighted move of a Chebyshev center** between two points of `[a, b]`: `Σ_k ‖c_k‖_w min(2, k²|s − s′|)`, `‖c_k‖_w` the weighted
norm of the coefficient (the program's `normY(σ, x) @ k2`). -/
theorem bd_yR_chebPoly_sub (hr : 0 < r) {a b e e' : ℝ} (hab : a < b) (he : e ∈ Icc a b) (he' : e' ∈ Icc a b) {K : ℕ}
    (c : ℕ → EOdd ρ) {yw : ℕ → ℝ} (hc : ∀ k < K, Bd (uW r σ) (yw k) (yR (c k))) :
    Bd (uW r σ) (∑ k ∈ Finset.range K, yw k * min 2 ((k : ℝ) ^ 2 * |sOf a b e - sOf a b e'|))
      (yR (chebPoly K c a b e) - yR (chebPoly K c a b e')) := by
  have hn := uW_nonneg hr.le σ
  have hs := abs_sOf_le hab he
  have hs' := abs_sOf_le hab he'
  have h1 : yR (chebPoly K c a b e) - yR (chebPoly K c a b e') =
      ∑ k ∈ Finset.range K, (((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (sOf a b e) -
        (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (sOf a b e') : ℝ) : ℂ) • yR (c k) := by
    unfold chebPoly
    rw [map_sum, map_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [map_smul, map_smul, ← sub_smul, Complex.coe_smul]
  rw [h1]
  have h2 := Bd.sum_mem hn (Finset.range K) (c := fun k => yw k * min 2 ((k : ℝ) ^ 2 * |sOf a b e - sOf a b e'|))
    (g := fun k => (((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (sOf a b e) -
        (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (sOf a b e') : ℝ) : ℂ) • yR (c k)) (fun k hk => by
      have hk' := Finset.mem_range.1 hk
      have := (hc k hk').smul (((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (sOf a b e) - (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (sOf a b e') : ℝ) : ℂ)
      refine this.mono_C ?_
      rw [Complex.norm_real, Real.norm_eq_abs, mul_comm]
      exact mul_le_mul_of_nonneg_left (abs_T_sub_le_min k hs hs') (hc k hk').nonneg)
  exact h2


/-- The center's `Y` over a cell, in the weight `(r, σ)`: `‖Y(e) − Y(e_k)‖_w ≤ Σ_k yw_k min(2, k² g)` when `|s − s_k| < g`. -/
theorem center_move_Y (hr : 0 < r) {a b e ek g : ℝ} (hab : a < b) (he : e ∈ Icc a b) (hek : ek ∈ Icc a b) {K : ℕ} (c : ℕ → EOdd ρ)
    {yw : ℕ → ℝ} (hc : ∀ k < K, Bd (uW r σ) (yw k) (yR (c k))) (hlt : |sOf a b e - sOf a b ek| ≤ g) :
    Bd (uW r σ) (∑ k ∈ Finset.range K, yw k * min 2 ((k : ℝ) ^ 2 * g))
      ((thetaX ρ ((chebPoly K c a b e : EOdd ρ) : XP ρ)).1 - (thetaX ρ ((chebPoly K c a b ek : EOdd ρ) : XP ρ)).1) := by
  have h := bd_yR_chebPoly_sub hr hab he hek c hc
  refine h.mono_C (Finset.sum_le_sum fun k hk => ?_)
  have hk0 : 0 ≤ yw k := (hc k (Finset.mem_range.1 hk)).nonneg
  exact mul_le_mul_of_nonneg_left (min_le_min_left _ (mul_le_mul_of_nonneg_left hlt (by positivity))) hk0

theorem center_move_ω {a b e ek g : ℝ} (hab : a < b) (he : e ∈ Icc a b) (hek : ek ∈ Icc a b) {K : ℕ} (c : ℕ → EOdd ρ)
    (hlt : |sOf a b e - sOf a b ek| ≤ g) :
    ‖(thetaX ρ ((chebPoly K c a b e : EOdd ρ) : XP ρ)).2 - (thetaX ρ ((chebPoly K c a b ek : EOdd ρ) : XP ρ)).2‖ ≤
      ∑ k ∈ Finset.range K, ‖omegaR (c k)‖ * min 2 ((k : ℝ) ^ 2 * g) := by
  have h1 := norm_chebPoly_sub_le K (fun k => omegaR (c k)) a b e ek (abs_sOf_le hab he) (abs_sOf_le hab hek)
  rw [← chebPoly_map (omegaR (ρ := ρ)) K c a b e, ← chebPoly_map (omegaR (ρ := ρ)) K c a b ek, ← map_sub] at h1
  have h2 : ‖(thetaX ρ ((chebPoly K c a b e : EOdd ρ) : XP ρ)).2 - (thetaX ρ ((chebPoly K c a b ek : EOdd ρ) : XP ρ)).2‖ =
      ‖omegaR (chebPoly K c a b e - chebPoly K c a b ek)‖ := by
    rw [map_sub, omegaR_apply, omegaR_apply]
  rw [h2]
  refine h1.trans (Finset.sum_le_sum fun k _ => ?_)
  exact mul_le_mul_of_nonneg_left (min_le_min_left _ (mul_le_mul_of_nonneg_left hlt (by positivity))) (norm_nonneg _)

/-- The center's `ω` is real when the coefficients are the stored rationals. -/
theorem center_omega_real (l : List ℚ) (c : ℕ → EOdd ρ) (hω : ∀ k < l.length, omegaR (c k) = ((l.getD k 0 : ℚ) : ℂ)) (a b e : ℝ) :
    ∃ ω : ℝ, (thetaX ρ ((chebPoly l.length c a b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) := by
  refine ⟨∑ k ∈ Finset.range l.length, (Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (sOf a b e) * ((l.getD k 0 : ℚ) : ℝ), ?_⟩
  rw [← omegaR_apply, omegaR_chebPoly]
  push_cast
  refine Finset.sum_congr rfl fun k hk => ?_
  rw [← Complex.coe_smul, hω k (Finset.mem_range.1 hk)]
  simp

end Center


section Cell

/-- The numbers one node adds to its row: the norms `g1` (weight `ρ`) and `gx` (weight `ρx′`) of the center's fields at the node, the weighted
move `y1x` of `Y` over the cell at weight `ρx′`, the bounds `dE1, dEx` of `(H_{e′} − H_e) Q(E)` in the two weights, and the two `d`
with `step(d) ≤ d`. -/
structure NodeD where
  g1 : GN
  gx : GN
  y1x : ℝ
  dE1 : ℝ
  dEx : ℝ
  d1 : ℝ
  dx : ℝ

/-- **The fixed point of a cell and its norms in both weights.** At `e′` in the cell of node `ek` (`|e′ − ek| ≤ de`), with the center `(Y′, ω′)` at `e′` in reach
(`Y′` within `y1` in the weight `ρ` and `y1x` in the weight `ρx′`, `ω′` within `w1 ≤ s|ω₀|`), the fixed point `E′` of the node's ball is the field of
`FieldContrE` and its fields have the program's `growOut` as bounds in both weights (the numbers `n.fld`). -/
theorem cell_norms {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {ek de y1 y1x w1 s dE dEx d dx x' : ℝ} {r : NodeRow} {ρq : ℚ} (hρq : ρ = ρq) (hx' : 1 < x')
    {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) (hθ : (thetaX ρ (x₀ ek : XP ρ)).2 = (ω₀ : ℂ)) (hek0 : 0 ≤ ek) (hde0 : 0 ≤ de) (hs0 : 0 ≤ s) (hs : s < 1)
    (hw1 : w1 ≤ s * |ω₀|) (hK : 1 / (1 - s) ≤ (r.K : ℝ)) (hε : 0 < r.eps1) (hq0 : 0 ≤ r.q) (hq1 : r.q < 1) (hK0 : 0 ≤ r.K) (hW0 : 0 ≤ r.Wb)
    (hZ0 : 0 ≤ r.Zb) (hP0 : 0 ≤ r.Pb) (hE0 : 0 ≤ r.Eb) (hρε : ρq * r.eps1 < 1) (hqb : qbRat ρq r.bk r.K r.Wb r.Zb r.Pb r.Eb r.eps1 ≤ r.q)
    (hbk0 : 0 ≤ r.bk) (hbk1 : r.bk < 1) (hbk : ek + de ≤ r.bk) (hPnn : ∀ e' ∈ P, 0 ≤ e')
    {n nx : GN} {E : S ρ} (hn : FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E n)
    (hnx : FieldNorms (ρ * x') 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E nx)
    (hfix : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)
    (hdE : ∀ e' ∈ P, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)‖ ≤ dE)
    (hdEx : ∀ e' ∈ P, |e' - ek| ≤ de → Bd (uW (ρ * x') 0) dEx (Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E)))
    (hWb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).W ≤ r.Wb) (hZb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).Z ≤ r.Zb)
    (hPb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).P ≤ r.Pb) (hEb : (growOut ρ ek de y1 (1 / (1 - s)) n (r.eps1 : ℝ)).E ≤ r.Eb)
    (hres : stepG ρ ek de y1 (1 / (1 - s)) dE 1 n 0 < (1 - (r.q : ℝ)) * r.eps1)
    (hd0 : 0 ≤ d) (hstep : stepG ρ ek de y1 (1 / (1 - s)) dE 1 n d ≤ d)
    (hdx0 : 0 ≤ dx) (hstepx : stepG (ρ * x') ek de y1x (1 / (1 - s)) dEx 1 nx dx ≤ dx)
    {e' : ℝ} (he' : e' ∈ P) (hd : |e' - ek| ≤ de) {Y' : S ρ} {ω' : ℂ} (hy1 : ‖Y' - (thetaX ρ (x₀ ek : XP ρ)).1‖ ≤ y1)
    (hy1x : Bd (uW (ρ * x') 0) y1x (Y' - (thetaX ρ (x₀ ek : XP ρ)).1)) (hy2 : ‖ω' - (thetaX ρ (x₀ ek : XP ρ)).2‖ ≤ w1)
    {E' : S ρ} (hE' : E' = Phi ρ e' ω' Y' E') :
    FieldNorms ρ 0 (e' : ℂ) (e1 e' : ℂ) ω' Y' E' (growOut ρ ek de y1 (1 / (1 - s)) n d) ∧
      FieldNorms (ρ * x') 0 (e' : ℂ) (e1 e' : ℂ) ω' Y' E' (growOut (ρ * x') ek de y1x (1 / (1 - s)) nx dx) := by
  have hρ : 0 < ρ := Fact.out
  have hrx : 0 < ρ * x' := by nlinarith
  have hs1 : 0 < 1 - s := by linarith
  have hk1 : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ hs1]; linarith
  have hb : ek + de < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hnode := nodeBd_of_numbers (P := P) hek0 hde0 hb hω₀ hθ hn hfix hs0 hs hw1 hdE r hWb hZb hPb hEb hres
  obtain ⟨hmap, hlip, Es, hEs, hfixs⟩ := nodeBd_fixed hρq hω₀ hθ hs hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb hbk0 hbk1 hbk hPnn
    hnode e' he' hd (Y', ω') hy1 hy2
  have hEE : E' = Es := Phi_unique e' ω' Y' hE' hfixs
  have hE'B : E' ∈ closedBall E (r.eps1 : ℝ) := hEE ▸ hEs
  have hEB : E ∈ closedBall E (r.eps1 : ℝ) := mem_closedBall_self (by exact_mod_cast hε.le)
  have hq1' : (((r.q : ℝ).toNNReal : NNReal) : ℝ) < 1 := by
    rw [Real.coe_toNNReal _ (by exact_mod_cast hq0)]; exact_mod_cast hq1
  have hmult : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 ω' g) - Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤
      (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := fun g p => by
    have h3 : ‖ω' - (ω₀ : ℂ)‖ ≤ s * |ω₀| := by rw [← hθ]; exact hy2.trans hw1
    exact bop_mult_near hω₀ hs h3 g p
  have hfixg : E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ (x₀ ek : XP ρ)).1 E := hfix
  refine ⟨(grow_real hρ le_rfl hek0 hde0 hb hd hk1 hω₀ hn (bd_iff_norm.2 hy1) hmult hfixg (bd_iff_norm.2 (hdE e' he' hd)) hq1' hmap hlip
    hEB hE'B hE' hd0 hstep).2, (grow_real hrx le_rfl hek0 hde0 hb hd hk1 hω₀ hnx hy1x hmult hfixg (hdEx e' he' hd) hq1' hmap hlip hEB hE'B hE'
    hdx0 hstepx).2⟩


/-- The node `i` of a box: `e_i = c + h · rnode N i`. -/
noncomputable def ekB (n : BoxNumbers) (i : ℕ) : ℝ := ((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * rnode n.N i

/-- The neighborhood of node `i`: `h · gap_i · (1 + η)`. -/
noncomputable def deB (n : BoxNumbers) (i : ℕ) : ℝ := ((n.b : ℝ) - n.a) / 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))

/-- **The box's numbers dominate `grow`'s output at every node**, in the weight `ρ` (`g`) and the weight `ρx′` (`gx`): the program's `n.fld`. -/
structure FldCover (n : BoxNumbers) (g gx : GN) : Prop where
  nY : g.Y ≤ n.fld.nY
  nZ : g.Z ≤ n.fld.nZ
  nE : g.E ≤ n.fld.nE
  cn : g.c ≤ n.fld.cn
  Wn : g.W ≤ n.fld.Wn
  Gn : g.G ≤ n.fld.Gn
  y1 : g.Y1 ≤ n.fld.y1
  z1 : g.Z1 ≤ n.fld.z1
  r1 : g.R1 ≤ n.fld.r1
  Px : gx.P ≤ n.fld.Px
  Ex : gx.E ≤ n.fld.Ex
  cx : gx.c ≤ n.fld.cx
  Wx : gx.W ≤ n.fld.Wx
  Gx : gx.G ≤ n.fld.Gx
  y1x : gx.Y1 ≤ n.fld.y1x
  z1x : gx.Z1 ≤ n.fld.z1x
  r1x : gx.R1 ≤ n.fld.r1x
  Zn : g.Z ≤ n.fld.Zn
  Zx : gx.Z ≤ n.fld.Zx


/-- **What is true at node `i`** (values at one point and arithmetic, the data of the program's `Norms` at the node): the center's fields
at `(Y_k, ω₀, e_k)`, their fixed point `E`, the norms `g1`, `gx` of the fields at the weights `ρ`, `ρx′`, the bounds `dE1`, `dEx` of the change
of `H` over the cell, `step(d) ≤ d` in both weights, and the row's `Wb, Zb, Pb, Eb` and `q`. -/
def NodeOK (n : BoxNumbers) (cx : ℕ → EOdd ρ) (D : NodeD) (i : ℕ) : Prop :=
  let r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩
  let k : ℝ := 1 / (1 - (r.s : ℝ))
  let ek := ekB n i
  let de := deB n i
  let y1 : ℝ := (n.y1.getD i 0 : ℚ)
  ∃ (E : S ρ) (ω₀ : ℝ), ω₀ ≠ 0 ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) ∧
    E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E ∧
    FieldNorms ρ 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E D.g1 ∧
    FieldNorms (ρ * n.fld.x') 0 (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E D.gx ∧
    (∀ e' ∈ Icc (n.a : ℝ) n.b, |e' - ek| ≤ de → ‖Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E)‖ ≤ D.dE1) ∧
    (∀ e' ∈ Icc (n.a : ℝ) n.b, |e' - ek| ≤ de → Bd (uW (ρ * n.fld.x') 0) D.dEx (Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E))) ∧
    (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).W ≤ r.Wb ∧ (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).Z ≤ r.Zb ∧
    (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).P ≤ r.Pb ∧ (growOut ρ ek de y1 k D.g1 (r.eps1 : ℝ)).E ≤ r.Eb ∧
    stepG ρ ek de y1 k D.dE1 1 D.g1 0 < (1 - (r.q : ℝ)) * r.eps1 ∧
    0 ≤ D.d1 ∧ stepG ρ ek de y1 k D.dE1 1 D.g1 D.d1 ≤ D.d1 ∧
    0 ≤ D.dx ∧ stepG (ρ * n.fld.x') ek de D.y1x k D.dEx 1 D.gx D.dx ≤ D.dx ∧
    FldCover n (growOut ρ ek de y1 k D.g1 D.d1) (growOut (ρ * n.fld.x') ek de D.y1x k D.gx D.dx)

end Cell


section Flds

/-- The numbers a cell needs besides the node's: `NodeQ` asks `q ≤ qq` of the row (the contraction constant of `hF`). -/
def NodeQ (n : BoxNumbers) (i : ℕ) : Prop := ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) ≤ n.qq

/-- **The node's ball at a point of its cell**: what `cell_key` knows about the node `i` whose cell holds `e`, for the later weights (`hW`): the node's fixed point `E`
and `ω₀`, the contraction `Φ_e(·; Y_e, ω_e)` on the ball of the row about `E`, which holds `E₀`, and the geometry of the cell. -/
structure CellBall (n : BoxNumbers) (cx : ℕ → EOdd ρ) (e : ℝ) (i : ℕ) (E E₀ : S ρ) (ω₀ : ℝ) : Prop where
  hi : i < n.N
  he : e ∈ Icc (n.a : ℝ) n.b
  hlt : |sOf (n.a : ℝ) n.b e - sOf (n.a : ℝ) n.b (ekB n i)| ≤ gapAt n.N (rnode n.N) i * (1 + n.eta)
  hde : |e - ekB n i| ≤ deB n i
  hθ : (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ)
  hω₀ : ω₀ ≠ 0
  hfix : E = Phi ρ (ekB n i) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 E
  hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s
  hs1 : ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ) < 1
  hw1 : ((n.w1.getD i 0 : ℚ) : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s * |ω₀|
  hwe : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 - (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ (n.w1.getD i 0 : ℚ)
  hmap : Set.MapsTo (Phi ρ e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1)
    (closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) (closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ))
  hlip : LipschitzOnWith (((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal)
    (Phi ρ e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1)
    (closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ))
  hq1 : ((((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal : NNReal) : ℝ) < 1
  hE₀B : E₀ ∈ closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)
  hfixE : E₀ = Phi ρ e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀


/-- **The field at each real `e` of the box, from the numbers at the nodes** (the common part of `hflds`, `hfldsW`, `hF`): at every `e = c + h x` there
are `E₀` (with `FieldContrE`, constant the row's `q ≤ qq`) and `ω` real with `ω ≠ 0`, and the fields at `E₀` have, in both weights, norms
at most `grow`'s output of the node whose cell holds `e` (`FldCover`). -/
theorem cell_key (n : BoxNumbers) (hn : n.Check ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i) :
    ∀ x : ℝ, |x| ≤ 1 → ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ) (n₁ nₓ : GN),
      FieldContrE (Icc (n.a : ℝ) n.b) (n.c + n.h * x) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)) E₀ ε q ∧
      (q : ℝ) ≤ n.qq ∧ ω ≠ 0 ∧
      thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) ∧
      FieldNorms ρ 0 ((n.c + n.h * x : ℝ) : ℂ) (e1 (n.c + n.h * x) : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 E₀ n₁ ∧
      FieldNorms (ρ * n.fld.x') 0 ((n.c + n.h * x : ℝ) : ℂ) (e1 (n.c + n.h * x) : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 E₀ nₓ ∧
      FldCover n n₁ nₓ ∧ ∃ (i : ℕ) (E : S ρ) (ω₀ : ℝ), CellBall n cx (n.c + n.h * x) i E E₀ ω₀ := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρn : (n.rho : ℝ) = ρ := hn.hρ
  have hρ : 0 < ρ := Fact.out
  have hx' : (1 : ℝ) < n.fld.x' := by exact_mod_cast hn.hx'
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  have hmemx : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hsx : ∀ x : ℝ, sOf (n.a : ℝ) n.b (n.c + n.h * x) = x := fun x => sOf_node hab' x
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  intro x hx
  have he := hmemx x hx
  obtain ⟨i, hi, hlt⟩ := cover_lt hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hη hx
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hlt' : |sOf (n.a : ℝ) n.b (n.c + n.h * x) - sOf (n.a : ℝ) n.b (ekB n i)| ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := by
    rw [hsx x, hsk]; exact hlt.le
  have hdiff : (n.c + n.h * x) - ekB n i = ((n.b : ℝ) - n.a) / 2 * (x - rnode n.N i) := by
    unfold ekB BoxNumbers.c BoxNumbers.h; ring
  have hde : |(n.c + n.h * x) - ekB n i| ≤ deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_le_mul_of_nonneg_left hlt.le hh.le
  have hde' : |(n.c + n.h * x) - ekB n i| < deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_lt_mul_of_pos_left hlt hh
  have hde0 : 0 ≤ deB n i := by
    unfold deB; exact mul_nonneg hh.le (mul_nonneg hgap.le (by linarith))
  have hok' := hok i hi
  dsimp only [NodeOK] at hok'
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, hdE, hdEx, hWb, hZb, hPb, hEb, hres, hd1, hstep, hdx, hstepx, hcov⟩ := hok'
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  have hωsum : ω₀ = ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) := by
    have h1 := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (ekB n i)
    rw [hsk, omegaR_apply, hθ] at h1
    have h2 : ((∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) : ℂ) =
        ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i) : ℝ) • omegaR (cx k) := by
      push_cast
      refine Finset.sum_congr rfl fun k hk => ?_
      rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
      simp
    exact_mod_cast h1.trans h2.symm
  obtain ⟨hω0', hs1, hw1, hK, hε, hq0, hq1, hK0, hW0, hZ0, hP0, hE0, hρε, hqb, hbk0, hbk1, hbk⟩ := har
  rw [← hωsum] at hw1
  obtain ⟨ω, hωc⟩ := center_omega_real n.om cx homegas n.a n.b (n.c + n.h * x)
  rw [hn.hlen] at hωc
  have hωfloor := floor_le n.om cx homegas hab' he
  rw [hn.hlen, omegaR_apply, hωc] at hωfloor
  have hfl : (0 : ℝ) < ((floor n.om : ℚ) : ℝ) := by
    have : (1 : ℝ) ≤ ((floor n.om : ℚ) : ℝ) := by exact_mod_cast hn.hfloor
    linarith
  have hωne : ω ≠ 0 := by
    intro h0
    simp only [Complex.ofReal_re, h0, abs_zero] at hωfloor
    linarith
  have hyb : ∀ (r' σ : ℝ), 0 < r' → ∀ (yw : ℕ → ℝ), (∀ k < n.K, Bd (uW r' σ) (yw k) (yR (cx k))) →
      Bd (uW r' σ) (∑ k ∈ Finset.range n.K, yw k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))))
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
          (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1) := fun r' σ hr' yw hc =>
    center_move_Y hr' hab' he hekmem cx hc hlt'
  have hy1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ + n.R' ≤ (n.y1.getD i 0 : ℚ) := by
    have := (bd_iff_norm.1 (hyb ρ 0 hρ (fun k => (n.yk.getD k 0 : ℚ)) (fun k hk => bd_iff_norm.2 (hynorm k hk))))
    linarith [hy i hi]
  have hy1x' := (hyb (ρ * n.fld.x') 0 (by nlinarith) ykx hykx).mono_C (hy1x i hi)
  have hw1' : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ + n.R' ≤ (n.w1.getD i 0 : ℚ) := by
    have := center_move_ω hab' he hekmem (K := n.K) cx hlt'
    have h2 : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
        (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) *
          min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) :=
      this.trans (Finset.sum_le_sum fun k hk =>
        mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (le_min (by norm_num) (by positivity)))
    linarith [hw i hi]
  have hy1b : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1‖ ≤ (n.y1.getD i 0 : ℚ) := by linarith
  have hw1b : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2‖ ≤ (n.w1.getD i 0 : ℚ) := by linarith
  have hw1nn : (0 : ℝ) ≤ (n.w1.getD i 0 : ℚ) := (norm_nonneg _).trans hw1b
  have hωpos : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg hωpos) (not_lt.2 (hw1nn.trans hw1))
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hnode := nodeBd_of_numbers (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0
    hbkl hω₀ hθ hn1 hfix hs0 hs1 hw1 hdE (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hWb hZb hPb hEb hres
  have hfx := nodeBd_fixed (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) hρn.symm hω₀ hθ hs1 hw1 hK hε hq0 hq1 hK0 hW0 hZ0 hP0 hE0 hρε hqb
    hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hnode
  have hq0' : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q := by exact_mod_cast hq0
  have hq1' : ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ) < 1 := by exact_mod_cast hq1
  have hε' : (0 : ℝ) < (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 := by exact_mod_cast hε
  have hsub : Icc (n.a : ℝ) n.b ⊆ Ico 0 1 := fun e' he' =>
    ⟨le_trans (by exact_mod_cast hn.ha) he'.1, lt_of_le_of_lt he'.2 (by exact_mod_cast hn.hb)⟩
  have hFc := fieldContrE_node (P := Icc (n.a : ℝ) n.b) hsub (ek := ekB n i) (de := deB n i) (y1 := (n.y1.getD i 0 : ℚ))
    (w1 := (n.w1.getD i 0 : ℚ)) (R' := n.R') (q := ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ))
    (ε₁ := ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ)) (Yk := (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1)
    (ωk := (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2) (E₁ := E) hq0' hq1' hε'
    (fun e' he' hd y hy1 hy2 E₂ hE₂ E₃ hE₃ => by
      obtain ⟨-, hL, -⟩ := hfx e' he' hd y hy1 hy2
      have := hL.dist_le_mul E₂ hE₂ E₃ hE₃
      rw [Real.coe_toNNReal _ hq0', dist_eq_norm, dist_eq_norm] at this
      exact this)
    (fun e' he' hd y hy1 hy2 => hnode.2 e' he' hd y hy1 hy2) he hde' (Y := (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1)
    (ω := (ω : ℂ)) hy1' (by rw [← hωc]; exact hw1') hRR (by simpa using hωne)
  obtain ⟨E₀, ε, hE₀B, hF⟩ := hFc
  have hF' : FieldContrE (Icc (n.a : ℝ) n.b) (n.c + n.h * x) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)) E₀ ε
      ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal := by
    have hθe : thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) =
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) := Prod.ext rfl hωc
    rw [hθe]; exact hF
  have hfixE : E₀ = Phi ρ (n.c + n.h * x) (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2
      (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1 E₀ := hF'.toFieldContr.fix
  have hFN := cell_norms (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (ek := ekB n i) (de := deB n i)
    (r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hρn.symm hx' hω₀ hθ (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0 hs0 hs1 hw1 hK hε hq0 hq1 hK0
    hW0 hZ0 hP0 hE0 hρε hqb hbk0 hbk1 hbk (fun e' he' => le_trans (by exact_mod_cast hn.ha) he'.1) hn1 hnx hfix hdE hdEx hWb hZb hPb hEb hres
    hd1 hstep hdx hstepx he hde hy1b hy1x' hw1b hfixE
  obtain ⟨F1, F2⟩ := hFN
  rw [hωc] at F1 F2
  have hqi : (((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal : ℝ) ≤ n.qq := by
    rw [Real.coe_toNNReal _ hq0']; exact hqn i hi
  have hcb : CellBall n cx (n.c + n.h * x) i E E₀ ω₀ := by
    obtain ⟨hmap, hlip, -⟩ := hfx (n.c + n.h * x) he hde ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1,
      (thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).2) hy1b hw1b
    have hq1n : ((((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal : NNReal) : ℝ) < 1 := by
      rw [Real.coe_toNNReal _ hq0']; exact hq1'
    exact ⟨hi, he, hlt', hde, hθ, hω₀, hfix, hs0, hs1, hw1, hw1b, hmap, hlip, hq1n, hE₀B, hfixE⟩
  exact ⟨E₀, ε, _, ω, _, _, hF', hqi, hωne, Prod.ext rfl hωc, F1, F2, hcov, i, E, ω₀, hcb⟩

/-- **`hflds` and `hfldsW` of `box_certificate` from the numbers at the nodes** (`cell_key`, then `tauFields_of_norms`). What stays beyond `NodeOK`:
`hEball` (the real field lies in the ball of the ellipse, from `grow` on the ellipse: item 4) and the arithmetic `qB < 1`. -/
theorem flds_of_nodes (n : BoxNumbers) (hn : n.Check ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (E₁ : S ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i)
    (hEball : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ E₀ : S ρ, E₀ = Phi ρ e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ → E₀ ∈ closedBall E₁ (n.eps1 : ℝ))
    (hq : qB n.fld.Wn n.fld.z1 n.fld.r1 < 1) (hqx : qB n.fld.Wx n.fld.z1x n.fld.r1x < 1) :
    (∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFields (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nZ n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x) ∧
    (∀ x : ℝ, |x| ≤ 1 → (0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1) ∧
      TauFieldsW (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1
        (n.c + n.h * x) n.fld.x' n.fld.Px n.fld.Ex n.fld.nY n.fld.nE n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1
        n.fld.cx n.fld.Wx n.fld.Gx n.fld.y1x n.fld.z1x n.fld.r1x n.fld.Zn n.fld.Zx) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have key := cell_key n hn hr0 cx nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn
  have hmemx : ∀ x : ℝ, |x| ≤ 1 → n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := fun x hx => by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  have hrange : ∀ x : ℝ, |x| ≤ 1 → 0 ≤ n.c + n.h * x ∧ n.c + n.h * x < 1 := fun x hx =>
    ⟨le_trans (by exact_mod_cast hn.ha) (hmemx x hx).1, lt_of_le_of_lt (hmemx x hx).2 (by exact_mod_cast hn.hb)⟩
  have hx₀ : ∀ x : ℝ, ∀ (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) =
      ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) →
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b ((n.c + n.h * x : ℝ) : ℂ) =
        ((thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ)).1, (ω : ℂ)) := fun x ω hθ => by
    rw [chebPolyC_real]; exact hθ
  constructor
  · intro x hx
    obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, -, hω, hθ, h1, hx1, hcov, -⟩ := key x hx
    refine ⟨hrange x hx, tauFields_of_norms hF hω hθ (hx₀ x ω hθ) (hEball _ (hmemx x hx) E₀ hF.toFieldContr.fix) h1 hx1 hcov.Px hcov.Ex
      hcov.nY hcov.nZ hcov.nE hcov.cn hcov.Wn hcov.Gn hcov.y1 hcov.z1 hcov.r1 hcov.cx hcov.Wx hcov.Gx hcov.y1x hcov.z1x hcov.r1x hq hqx⟩
  · intro x hx
    obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, -, hω, hθ, h1, hx1, hcov, -⟩ := key x hx
    refine ⟨hrange x hx, tauFieldsW_of_norms hF hω hθ (hx₀ x ω hθ) (hEball _ (hmemx x hx) E₀ hF.toFieldContr.fix) h1 hx1 hcov.Px hcov.Ex
      hcov.nY hcov.nE hcov.cn hcov.Wn hcov.Gn hcov.y1 hcov.z1 hcov.r1 hcov.cx hcov.Wx hcov.Gx hcov.y1x hcov.z1x hcov.r1x hcov.Zn hcov.Zx hq hqx⟩

/-- **`hF` of `box_certificate` (the far columns) from the numbers at the nodes**. -/
theorem hF_of_nodes (n : BoxNumbers) (hn : n.Check ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE (Icc (n.a : ℝ) n.b) e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ n.qq ∧ ‖cOf ρ E₀‖ ≤ n.fld.cn ∧
      ‖Wof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Wn ∧
      ‖Gof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀‖ ≤ n.fld.Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1‖ ≤ n.fld.y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
        (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀))‖ ≤ n.fld.z1 := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have key := cell_key n hn hr0 cx nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn
  intro e he
  have hxs : |sOf (n.a : ℝ) n.b e| ≤ 1 := abs_sOf_le hab' he
  have hce : n.c + n.h * sOf (n.a : ℝ) n.b e = e := DSS.NKBindContr.e_of_s hab' e
  obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, hqq, hω, hθ, h1, hx1, hcov, -⟩ := key _ hxs
  rw [hce] at hF hθ h1
  refine ⟨E₀, ε, q, ω, hω, by rw [hθ], hF, hqq, ?_, ?_, ?_, ?_, ?_⟩
  · exact (bd_iff_norm.1 h1.hc).trans hcov.cn
  · exact (bd_iff_norm.1 h1.hW).trans hcov.Wn
  · have := bd_iff_norm.1 h1.hG; rw [hθ] at this ⊢; exact this.trans hcov.Gn
  · exact (bd_iff_norm.1 h1.hY1).trans hcov.y1
  · have := bd_iff_norm.1 h1.hZ1; rw [hθ] at this ⊢; exact this.trans hcov.z1

end Flds


section Ellipse

theorem norm_Ell_lt {ϱ : ℝ} (hϱ : 1 < ϱ) {w : ℂ} (hw : w ∈ Ell ϱ) : ‖w‖ < (ϱ + ϱ⁻¹) / 2 := by
  have h : ‖w - 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹ := by rw [Ell_eq_foci hϱ] at hw; exact hw
  have h2 : ‖w - 1‖ + ‖w + 1‖ ≥ 2 * ‖w‖ := by
    have : (2 : ℂ) * w = (w - 1) + (w + 1) := by ring
    calc 2 * ‖w‖ = ‖(2 : ℂ) * w‖ := by simp
      _ = ‖(w - 1) + (w + 1)‖ := by rw [this]
      _ ≤ _ := norm_add_le _ _
  linarith

/-- A point `e = c + h s` of the ellipse is within `h (ϱ + ϱ⁻¹)/2` of `c`. -/
theorem norm_sub_of_mem_Ue {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) {e : ℂ} (he : e ∈ Ue ϱ c h) :
    ‖e - (c : ℂ)‖ ≤ h * ((ϱ + ϱ⁻¹) / 2) := by
  have h1 := norm_Ell_lt hϱ he
  have : e - (c : ℂ) = (h : ℂ) * ((e - c) / h) := by
    have : (h : ℂ) ≠ 0 := by exact_mod_cast hh.ne'
    field_simp
  rw [this, norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hh]
  exact mul_le_mul_of_nonneg_left h1.le hh.le


/-- **`hC` of `box_certificate` from the numbers of the ellipse**: `CNums` on `Ue ϱ c h` from the fields' norms at the middle node (`e = c`, `(Y, ω_c)`),
the moves `y1`, `w1` of the center over the ellipse, `‖H̃‖ ≤ gH` and the change `dE` of `H` there, and the arithmetic of the ball
(`Wb, Zb, Pb, Eb` at least `grow`'s output at `d = ε₁`, `qbT ≤ q < 1`, `step(0) < (1 − q) ε₁`). -/
theorem cnums_ellipse {N₀ : ℕ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hc0 : 0 ≤ c) {x₀C : ℂ → S ρ × ℂ}
    (hx : Differentiable ℂ x₀C) {n : GN} {ωc : ℝ} (hωc : ωc ≠ 0) {Y E : S ρ}
    (hn : FieldNorms ρ 0 (c : ℂ) (tp c : ℂ) (ωc : ℂ) Y E n) (hfix : E = Phi ρ c (ωc : ℂ) Y E)
    {y1 w1 s R' dE gH ε₁ q K Wb Zb Pb Eb : ℝ}
    (hb : c + h * ((ϱ + ϱ⁻¹) / 2) < 1) (hlow : -(1 / (2 * (N₀ : ℝ) + 1)) < c - h * ((ϱ + ϱ⁻¹) / 2))
    (hs0 : 0 ≤ s) (hs : s < 1) (hK : 1 / (1 - s) ≤ K) (hR : 0 < R') (hε : 0 < ε₁) (hq0 : 0 ≤ q) (hq1 : q < 1)
    (hmY : ∀ e ∈ Ue ϱ c h, ‖(x₀C e).1 - Y‖ ≤ y1) (hmW : ∀ e ∈ Ue ϱ c h, ‖(x₀C e).2 - (ωc : ℂ)‖ ≤ w1)
    (hw1R : w1 + R' ≤ s * |ωc|)
    (hdE : ∀ e ∈ Ue ϱ c h, ‖HopT ρ N₀ e (Qof c (ωc : ℂ) Y E) - Hop ρ 0 c (Qof c (ωc : ℂ) Y E)‖ ≤ dE)
    (hgH : ∀ e ∈ Ue ϱ c h, ‖HopT ρ N₀ e‖ ≤ gH) (hgH0 : 0 ≤ gH)
    (hWb : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) (y1 + R') (1 / (1 - s)) n ε₁).W ≤ Wb)
    (hZb : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) (y1 + R') (1 / (1 - s)) n ε₁).Z ≤ Zb)
    (hPb : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) (y1 + R') (1 / (1 - s)) n ε₁).P ≤ Pb)
    (hEb : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) (y1 + R') (1 / (1 - s)) n ε₁).E ≤ Eb)
    (hqb : qbT ρ gH (c + h * ((ϱ + ϱ⁻¹) / 2)) (tp (c + h * ((ϱ + ϱ⁻¹) / 2))) K Wb Zb Pb Eb ε₁ ≤ q)
    (hres : stepG ρ c (h * ((ϱ + ϱ⁻¹) / 2)) (y1 + R') (1 / (1 - s)) dE gH n 0 < (1 - q) * ε₁) :
    CNums N₀ (Ue ϱ c h) x₀C E ε₁ q R' := by
  have hρ : 0 < ρ := Fact.out
  set al := (ϱ + ϱ⁻¹) / 2 with hal
  have hal0 : 0 ≤ h * al := mul_nonneg hh.le (by have : 0 < ϱ := by linarith
                                                 positivity)
  have hs1 : 0 < 1 - s := by linarith
  have hk1 : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ hs1]; linarith
  have hωpos : 0 < |ωc| := abs_pos.2 hωc
  have hnorm : ∀ e ∈ Ue ϱ c h, ‖e - (c : ℂ)‖ ≤ h * al := fun e he => norm_sub_of_mem_Ue hϱ hh he
  have hreach : ∀ e ∈ Ue ϱ c h, ∀ y : S ρ × ℂ, dist y (x₀C e) < R' → ‖y.1 - Y‖ ≤ y1 + R' ∧ ‖y.2 - (ωc : ℂ)‖ ≤ w1 + R' := by
    intro e he y hy
    rw [dist_eq_norm, Prod.norm_def, max_lt_iff] at hy
    constructor
    · have := norm_sub_le_norm_sub_add_norm_sub y.1 (x₀C e).1 Y
      have h2 : ‖y.1 - (x₀C e).1‖ < R' := by simpa using hy.1
      linarith [hmY e he]
    · have := norm_sub_le_norm_sub_add_norm_sub y.2 (x₀C e).2 (ωc : ℂ)
      have h2 : ‖y.2 - (x₀C e).2‖ < R' := by simpa using hy.2
      linarith [hmW e he]
  have hmult : ∀ e ∈ Ue ϱ c h, ∀ y : S ρ × ℂ, dist y (x₀C e) < R' → ∀ (g : S ρ) (p : Idx),
      ‖Alg.coef p (Bop ρ 0 y.2 g) - Alg.coef p (Bop ρ 0 (ωc : ℂ) g)‖ ≤ (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ωc : ℂ) g)‖ := by
    intro e he y hy g p
    exact bop_mult_near hωc hs (by linarith [(hreach e he y hy).2]) g p
  have hee : ∀ e ∈ Ue ϱ c h, ‖e - (c : ℂ)‖ ≤ h * al := hnorm
  have htt : ∀ e ∈ Ue ϱ c h, ‖e / (1 - e) - (tp c : ℂ)‖ ≤ tp (c + h * al) - tp c := fun e he => norm_tt_sub hal0 hb (hee e he)
  have hgH' : ∀ e ∈ Ue ϱ c h, ∀ f : S ρ, ‖HopT ρ N₀ e f‖ ≤ gH * ‖f‖ := fun e he f =>
    ((HopT ρ N₀ e).le_opNorm f).trans (mul_le_mul_of_nonneg_right (hgH e he) (norm_nonneg _))
  have hfixg : E = Hop ρ 0 c (Qg (tp c : ℂ) (c : ℂ) (ωc : ℂ) Y E) := hfix
  refine cnums_of_numbers (ωc := ωc) (isOpen_Ue hϱ c h) hx.differentiableOn ?_ hε hq0 hq1 hR hωc hs hK ?_ hqb ?_ ?_ hgH ?_ ?_
  · refine good_of_numbers hs hR (fun e he => by linarith [hmW e he]) fun e he => ?_
    have h1 := hnorm e he
    have h2 : ‖e‖ ≤ c + h * al := by
      calc ‖e‖ = ‖(e - (c : ℂ)) + (c : ℂ)‖ := by ring_nf
        _ ≤ ‖e - (c : ℂ)‖ + ‖(c : ℂ)‖ := norm_add_le _ _
        _ ≤ h * al + c := add_le_add h1 (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hc0])
        _ = c + h * al := by ring
    refine ⟨lt_of_le_of_lt h2 hb, ?_⟩
    have h3 : |(e - (c : ℂ)).re| ≤ h * al := (Complex.abs_re_le_norm _).trans h1
    have h4 : (e - (c : ℂ)).re = e.re - c := by simp
    rw [h4] at h3
    have := (abs_le.1 h3).1
    linarith
  · exact fun e he => by linarith [hmW e he]
  · intro e he
    have h1 := hnorm e he
    calc ‖e‖ = ‖(e - (c : ℂ)) + (c : ℂ)‖ := by ring_nf
      _ ≤ ‖e - (c : ℂ)‖ + ‖(c : ℂ)‖ := norm_add_le _ _
      _ ≤ h * al + c := add_le_add h1 (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hc0])
      _ = c + h * al := by ring
  · intro e he
    have := htt e he
    calc ‖e / (1 - e)‖ = ‖(e / (1 - e) - (tp c : ℂ)) + (tp c : ℂ)‖ := by ring_nf
      _ ≤ ‖e / (1 - e) - (tp c : ℂ)‖ + ‖(tp c : ℂ)‖ := norm_add_le _ _
      _ ≤ (tp (c + h * al) - tp c) + tp c := add_le_add this (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (tp_nonneg hc0 (by linarith))])
      _ = tp (c + h * al) := by ring
  · intro e he y hy
    obtain ⟨hy1, hy2⟩ := hreach e he y hy
    have := ball_bounds (d₁ := 0) (ε₁ := ε₁) hc0 hal0 hb hk1 hωc (ω' := y.2) (ee' := e) (tt' := e / (1 - e)) (Y' := y.1) (E₁ := E) hn hy1
      (by simp) (hee e he) (htt e he) (hmult e he y hy)
    refine ⟨fun E'' hE'' => ?_, fun E'' hE'' => ?_, fun E'' hE'' => ?_, fun E'' hE'' => ?_⟩
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.1.trans hWb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.1.trans hZb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.2.1.trans hPb
    · have h := this E'' hE''; simp only [add_zero] at h; exact h.2.2.2.trans hEb
  · intro e he y hy
    obtain ⟨hy1, hy2⟩ := hreach e he y hy
    have h1 := res_bound (d₁ := 0) (dE := dE) (gH := gH) hc0 hal0 hb hk1 hωc (ω' := y.2) (ee' := e) (tt' := e / (1 - e)) (Y' := y.1) (E₁ := E)
      hn hy1 (by simp) (hee e he) (htt e he) (hmult e he y hy) (H := Hop ρ 0 c) (H' := HopT ρ N₀ e) hfixg (hdE e he) (hgH' e he) hgH0
    exact lt_of_le_of_lt h1 hres


/-- **The six field norms of `hnum` on the ellipse** (`grow` with `H̃`): for every `e` of the ellipse, the fixed point `EfT` of `Φ̃` in the ball
has `c, W, G, Y₁, Z₁, R₁` at most the program's `growOut` at `d`, whenever `step(d) ≤ d`. -/
theorem ellipse_fields {N₀ : ℕ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hc0 : 0 ≤ c) {x₀C : ℂ → S ρ × ℂ} {n : GN} {ωc : ℝ} (hωc : ωc ≠ 0)
    {Y E : S ρ} (hn : FieldNorms ρ 0 (c : ℂ) (tp c : ℂ) (ωc : ℂ) Y E n) (hfix : E = Phi ρ c (ωc : ℂ) Y E)
    {y1 w1 s R' dE gH ε₁ q d : ℝ} (hb : c + h * ((ϱ + ϱ⁻¹) / 2) < 1) (hs0 : 0 ≤ s) (hs : s < 1)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E ε₁ q R')
    (hmY : ∀ e ∈ Ue ϱ c h, ‖(x₀C e).1 - Y‖ ≤ y1) (hmW : ∀ e ∈ Ue ϱ c h, ‖(x₀C e).2 - (ωc : ℂ)‖ ≤ w1) (hw1 : w1 ≤ s * |ωc|)
    (hdE : ∀ e ∈ Ue ϱ c h, ‖HopT ρ N₀ e (Qof c (ωc : ℂ) Y E) - Hop ρ 0 c (Qof c (ωc : ℂ) Y E)‖ ≤ dE)
    (hgH : ∀ e ∈ Ue ϱ c h, ‖HopT ρ N₀ e‖ ≤ gH) (hgH0 : 0 ≤ gH) (hd0 : 0 ≤ d)
    (hstep : stepG ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) dE gH n d ≤ d) :
    ∀ e ∈ Ue ϱ c h, ∃ (Y' : S ρ) (ω' : ℂ), x₀C e = (Y', ω') ∧
      ‖cOf ρ (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).c ∧
      ‖Wof ρ Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).W ∧
      ‖Gof ρ ω' Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).G ∧
      ‖Y1c e Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).Y1 ∧
      ‖Z1c e ω' Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).Z1 ∧
      ‖R1c e ω' Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).R1 ∧
      ‖Zof ρ ω' Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).Z := by
  intro e he
  have hρ : 0 < ρ := Fact.out
  set al := (ϱ + ϱ⁻¹) / 2 with hal
  have hal0 : 0 ≤ h * al := mul_nonneg hh.le (by have : 0 < ϱ := by linarith
                                                 positivity)
  have hs1 : 0 < 1 - s := by linarith
  have hk1 : 1 ≤ 1 / (1 - s) := by rw [le_div_iff₀ hs1]; linarith
  have hee : ‖e - (c : ℂ)‖ ≤ h * al := norm_sub_of_mem_Ue hϱ hh he
  have htt : ‖e / (1 - e) - (tp c : ℂ)‖ ≤ tp (c + h * al) - tp c := norm_tt_sub hal0 hb hee
  have hωw : ‖(x₀C e).2 - (ωc : ℂ)‖ ≤ s * |ωc| := (hmW e he).trans hw1
  have hmult : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 (x₀C e).2 g) - Alg.coef p (Bop ρ 0 (ωc : ℂ) g)‖ ≤
      (1 / (1 - s) - 1) * ‖Alg.coef p (Bop ρ 0 (ωc : ℂ) g)‖ := fun g p => bop_mult_near hωc hs hωw g p
  have hgH' : ∀ (C : ℝ) (f : S ρ), Bd (uW ρ 0) C f → Bd (uW ρ 0) (gH * C) (HopT ρ N₀ e f) := fun C f hf => by
    have := bd_iff_norm.1 hf
    exact bd_iff_norm.2 (((HopT ρ N₀ e).le_opNorm f).trans ((mul_le_mul_of_nonneg_right (hgH e he) (norm_nonneg _)).trans
      (mul_le_mul_of_nonneg_left this hgH0)))
  have hR0 : dist (x₀C e) (x₀C e) < R' := by simpa using hC.R_pos
  obtain ⟨hEB, hEfix⟩ := EfT_spec hC he hR0
  have hmap := maps_ball hC he hR0
  have hq1 : (((q.toNNReal : NNReal)) : ℝ) < 1 := by rw [Real.coe_toNNReal _ hC.q_nonneg]; exact hC.q_lt
  have hlim : Tendsto (fun m : ℕ => (fun F => HopT ρ N₀ e (Qg (e / (1 - e) : ℂ) e (x₀C e).2 (x₀C e).1 F))^[m] E) atTop
      (𝓝 (EfT ρ N₀ E ε₁ e (x₀C e))) :=
    tendsto_iterate_of_lip hq1 (by exact hmap) (hC.lip e he (x₀C e) hR0) (mem_closedBall_self hC.ε_pos.le) hEB hEfix.symm
  have hfixg : E = Hop ρ 0 c (Qg (tp c : ℂ) (c : ℂ) (ωc : ℂ) Y E) := hfix
  have hres := (grow_bounds hρ le_rfl hc0 hal0 hb hk1 hωc (ω' := (x₀C e).2) (ee' := e) (tt' := e / (1 - e)) (Y' := (x₀C e).1)
    (E' := EfT ρ N₀ E ε₁ e (x₀C e)) hn (bd_iff_norm.2 (hmY e he)) hee htt hmult
    (H := Hop ρ 0 c) (H' := HopT ρ N₀ e) hfixg (bd_iff_norm.2 (hdE e he)) hgH' hd0 hstep hlim).2
  refine ⟨(x₀C e).1, (x₀C e).2, rfl, bd_iff_norm.1 hres.hc, bd_iff_norm.1 hres.hW, bd_iff_norm.1 hres.hG, bd_iff_norm.1 hres.hY1,
    bd_iff_norm.1 hres.hZ1, bd_iff_norm.1 hres.hR1, bd_iff_norm.1 hres.hZ⟩



/-- `‖rr a ω‖ ≤ 1/(1 − s)` near a real `ω₀` (the proof of `norm_Bop_near`, for any level `a ≥ 0`). -/
theorem norm_rr_near (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) {ω : ℂ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1)
    (hω : ‖ω - (ω₀ : ℂ)‖ ≤ s * |ω₀|) : ‖rr a ω‖ ≤ 1 / (1 - s) := by
  have hω0 : 0 < |ω₀| := abs_pos.2 hω₀
  have hre : ω.re ≠ 0 := by
    intro h0
    have h1 : |ω₀| ≤ ‖ω - (ω₀ : ℂ)‖ := by
      have := Complex.abs_re_le_norm (ω - (ω₀ : ℂ))
      simpa [h0, abs_sub_comm] using this
    nlinarith
  have hC : 0 < 1 - s := by linarith
  refine BoundedContinuousFunction.norm_le (by positivity) |>.2 fun p => ?_
  rw [rr_apply a ha ω hre]
  unfold rrf
  set ap := a p with hap
  have ha0 : 0 ≤ ap := ha p
  set D := (ap : ℂ) + Complex.I * (p.2 : ℂ) * ω with hD
  set D₀ := (ap : ℂ) + Complex.I * (p.2 : ℂ) * (ω₀ : ℂ) with hD₀
  have h1 : ‖D - D₀‖ ≤ s * ‖D₀‖ := by
    have : D - D₀ = Complex.I * (p.2 : ℂ) * (ω - (ω₀ : ℂ)) := by rw [hD, hD₀]; ring
    rw [this, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast]
    calc |(p.2 : ℝ)| * ‖ω - (ω₀ : ℂ)‖ ≤ |(p.2 : ℝ)| * (s * |ω₀|) := mul_le_mul_of_nonneg_left hω (abs_nonneg _)
      _ = s * (|(p.2 : ℝ)| * |ω₀|) := by ring
      _ ≤ s * ‖D₀‖ := mul_le_mul_of_nonneg_left (DSS.NKAlgebra.norm_den_ge ap p.2 ω₀) hs0
  have h2 : ap ≤ ‖D₀‖ := by
    have := Complex.abs_re_le_norm D₀
    have hre0 : D₀.re = ap := by simp [hD₀]
    rw [hre0, abs_of_nonneg ha0] at this
    exact this
  have h3 : (1 - s) * ‖D₀‖ ≤ ‖D‖ := by
    have := norm_sub_norm_le D₀ D
    rw [norm_sub_rev] at this
    linarith
  rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg ha0]
  by_cases hD0 : ‖D‖ = 0
  · rw [hD0, div_zero]; positivity
  · have hpos : 0 < ‖D‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hD0)
    rw [div_le_div_iff₀ hpos hC]
    nlinarith

theorem norm_nuBC_le (e : ℂ) : ‖nuBC e‖ ≤ 1 + ‖e‖ := by
  refine (BoundedContinuousFunction.norm_le (by positivity)).2 fun p => ?_
  have h1 : 0 < 2 * (p.1 : ℝ) + 1 := by positivity
  have h2 : 1 / (2 * (p.1 : ℝ) + 1) ≤ 1 := by rw [div_le_one h1]; linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
  show ‖(((1 / (2 * (p.1 : ℝ) + 1) : ℝ) : ℂ)) + e‖ ≤ 1 + ‖e‖
  refine (norm_add_le _ _).trans (add_le_add ?_ le_rfl)
  rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  exact h2

/-- **`‖A_e(ω)‖` near a real `ω₀`**: `≤ (1 + |e|)/(1 − s)`. -/
theorem norm_AopC_near {e : ℂ} {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) {ω : ℂ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) (hω : ‖ω - (ω₀ : ℂ)‖ ≤ s * |ω₀|) :
    ‖AopC ρ e ω‖ ≤ (1 + ‖e‖) * (1 / (1 - s)) := by
  unfold AopC
  refine (norm_diagA_le _).trans ((norm_mul_le _ _).trans ?_)
  exact mul_le_mul (norm_nuBC_le e) (norm_rr_near aA aA_nonneg hω₀ hs0 hs hω) (norm_nonneg _) (by positivity)

theorem abs_re_ge_near {ω₀ : ℝ} {ω : ℂ} {s : ℝ} (hω : ‖ω - (ω₀ : ℂ)‖ ≤ s * |ω₀|) : (1 - s) * |ω₀| ≤ |ω.re| := by
  have h := Complex.abs_re_le_norm (ω - (ω₀ : ℂ))
  have h4 : (ω - (ω₀ : ℂ)).re = ω.re - ω₀ := by simp
  rw [h4] at h
  have := abs_sub_abs_le_abs_sub ω₀ ω.re
  rw [abs_sub_comm] at this
  nlinarith [h.trans hω]

/-- **`‖Ȧ_e(ω)‖` near a real `ω₀`** (`∂_ω a_p = −(iμ/(a+iμω)) a_p`, `|iμ/(a+iμω)| ≤ 1/|Re ω|`). -/
theorem norm_AderC_near {e : ℂ} {ω₀ : ℝ} (hω₀ : ω₀ ≠ 0) {ω : ℂ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) (hω : ‖ω - (ω₀ : ℂ)‖ ≤ s * |ω₀|) :
    ‖AderC ρ e ω‖ ≤ (1 + ‖e‖) * (1 / (1 - s)) * (1 / ((1 - s) * |ω₀|)) := by
  have hωre := abs_re_ge_near hω
  have hω0 : 0 < |ω₀| := abs_pos.2 hω₀
  have hC : 0 < 1 - s := by linarith
  have hre : ω.re ≠ 0 := by
    intro h0; rw [h0, abs_zero] at hωre; nlinarith [mul_pos hC hω0]
  have hgg : ‖gg aA ω‖ ≤ 1 / ((1 - s) * |ω₀|) := by
    have h1 : ‖gg aA ω‖ ≤ 1 / |ω.re| := norm_gg_le aA aA_nonneg ω hre
    refine h1.trans ?_
    exact one_div_le_one_div_of_le (by positivity) hωre
  unfold AderC
  refine (norm_diagA_le _).trans ((norm_mul_le _ _).trans ?_)
  rw [norm_neg]
  calc ‖nuBC e‖ * ‖gg aA ω * rr aA ω‖ ≤ (1 + ‖e‖) * (‖gg aA ω‖ * ‖rr aA ω‖) :=
        mul_le_mul (norm_nuBC_le e) (norm_mul_le _ _) (norm_nonneg _) (by positivity)
    _ ≤ (1 + ‖e‖) * ((1 / ((1 - s) * |ω₀|)) * (1 / (1 - s))) :=
        mul_le_mul_of_nonneg_left (mul_le_mul hgg (norm_rr_near aA aA_nonneg hω₀ hs0 hs hω) (norm_nonneg _) (by positivity)) (by positivity)
    _ = _ := by ring

/-- **`‖Ḃ f‖ ≤ ‖B f‖/|Re ω|`** for a complex `ω` with `Re ω ≠ 0`. -/
theorem norm_Bder_le_C {ω : ℂ} (hre : ω.re ≠ 0) (f : S ρ) : ‖Bder ρ ω f‖ ≤ 1 / |ω.re| * ‖Bop ρ 0 ω f‖ := by
  rw [← bd_wt_iff]
  refine Bd.of_le (g := Bop ρ 0 ω f) (fun p => ?_) ((bd_wt_iff.2 le_rfl).scale (c := 1 / |ω.re|) (by positivity))
  obtain ⟨j, μ⟩ := p
  rw [coef_Bder ω f j μ, coef_Bop ρ 0 ω hre]
  have hrr : rr aB ω (j + 1, μ) = (2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω) := by
    rw [rr_apply aB aB_nonneg ω hre]
    unfold rrf aB
    push_cast
    ring_nf
  have hgg : ‖gg aB ω (j + 1, μ)‖ ≤ 1 / |ω.re| :=
    (BoundedContinuousFunction.norm_coe_le_norm (gg aB ω) (j + 1, μ)).trans (norm_gg_le aB aB_nonneg ω hre)
  rw [← hrr]
  simp only [norm_mul, norm_neg]
  have h0 : 0 ≤ ‖rr aB ω (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1 :=
    mul_nonneg (mul_nonneg (norm_nonneg _) (norm_nonneg _)) (pow_nonneg (Fact.out : 0 < ρ).le _)
  calc ‖gg aB ω (j + 1, μ)‖ * ‖rr aB ω (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1
      = ‖gg aB ω (j + 1, μ)‖ * (‖rr aB ω (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1) := by ring
    _ ≤ 1 / |ω.re| * (‖rr aB ω (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ * ρ ^ (j, μ).1) := mul_le_mul_of_nonneg_right hgg h0
    _ = _ := by ring

end Ellipse

section CenterC

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]

theorem chebPolyC_fst (K : ℕ) (cf : ℕ → S ρ × ℂ) (a b : ℝ) (e : ℂ) :
    (chebPolyC K cf a b e).1 = chebPolyC K (fun k => (cf k).1) a b e := by
  unfold chebPolyC; simp [Prod.fst_sum]

theorem chebPolyC_snd (K : ℕ) (cf : ℕ → S ρ × ℂ) (a b : ℝ) (e : ℂ) :
    (chebPolyC K cf a b e).2 = chebPolyC K (fun k => (cf k).2) a b e := by
  unfold chebPolyC; simp [Prod.snd_sum]

theorem norm_chebPolyC_le {ϱ : ℝ} (hϱ : 1 < ϱ) (K : ℕ) (cf : ℕ → V) {s : ℂ} (hs : s ∈ Ell ϱ) :
    ‖∑ k ∈ Finset.range K, ((Polynomial.Chebyshev.T ℂ (k : ℤ)).eval s) • cf k‖ ≤
      ∑ k ∈ Finset.range K, ‖cf k‖ * ((ϱ ^ k + (ϱ ^ k)⁻¹) / 2) := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [norm_smul, mul_comm]
  exact mul_le_mul_of_nonneg_left (DSS.NKWideB.norm_T_le_ell hϱ hs k) (norm_nonneg _)

theorem norm_T_zero_le (k : ℕ) : ‖(Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (0 : ℂ)‖ ≤ 1 := by
  have h : (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((0 : ℝ) : ℂ) = (((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (0 : ℝ) : ℝ) : ℂ) := by
    have := congrArg (fun p => Polynomial.eval ((0 : ℝ) : ℂ) p) (Polynomial.Chebyshev.map_T (Complex.ofRealHom) (k : ℤ))
    simp only [Polynomial.eval_map] at this
    rw [← this]; exact Polynomial.eval₂_at_apply Complex.ofRealHom (0 : ℝ)
  have h0 : ((0 : ℝ) : ℂ) = 0 := by simp
  rw [h0] at h
  rw [h, Complex.norm_real, Real.norm_eq_abs]
  exact Polynomial.Chebyshev.abs_eval_T_real_le_one _ (by simp)

/-- **The move of a complex Chebyshev center over the ellipse**: `‖P(e) − P(c)‖ ≤ Σ ‖c_k‖ (t_k + 1)`, `t_k = (ϱ^k + ϱ^{-k})/2`
(the note: `|T_k(s′) − T_k(0)| ≤ t_k + 1`). -/
theorem norm_chebPolyC_sub_le {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (K : ℕ) (cf : ℕ → V) {a b : ℝ} (hc : c = (a + b) / 2)
    (hh' : h = (b - a) / 2) {e : ℂ} (he : e ∈ Ue ϱ c h) :
    ‖chebPolyC K cf a b e - chebPolyC K cf a b (c : ℂ)‖ ≤ ∑ k ∈ Finset.range K, ‖cf k‖ * ((ϱ ^ k + (ϱ ^ k)⁻¹) / 2 + 1) := by
  subst hc hh'
  have hs : ((e - (((a + b) / 2 : ℝ) : ℂ)) / (((b - a) / 2 : ℝ) : ℂ)) ∈ Ell ϱ := he
  unfold chebPolyC
  have h0 : (((((a + b) / 2 : ℝ) : ℂ) - (((a + b) / 2 : ℝ) : ℂ)) / (((b - a) / 2 : ℝ) : ℂ)) = 0 := by simp
  rw [h0, ← Finset.sum_sub_distrib]
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [← sub_smul, norm_smul, mul_comm]
  refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
  exact (norm_sub_le _ _).trans (add_le_add (DSS.NKWideB.norm_T_le_ell hϱ hs k) (norm_T_zero_le k))


/-- The gauge `Y_{0,1} + Y_{0,−1} = 0` is linear, so a center whose coefficients satisfy it satisfies it on the whole ellipse. -/
theorem chebPolyC_gauge (K : ℕ) (cf : ℕ → S ρ × ℂ) (a b : ℝ) (hk : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (cf k).1 +
    Alg.coef ((0 : ℕ), (-1 : ℤ)) (cf k).1 = 0) (e : ℂ) :
    Alg.coef ((0 : ℕ), (1 : ℤ)) (chebPolyC K cf a b e).1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) (chebPolyC K cf a b e).1 = 0 := by
  rw [chebPolyC_fst]
  unfold chebPolyC
  rw [map_sum, map_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_eq_zero fun k _ => ?_
  rw [map_smul, map_smul, ← smul_add, hk k, smul_zero]

end CenterC


section HopTSec

/-- **`‖H̃_e‖ ≤ (1 + |e|)/(1 − (2N₀+1) max(0, −Re e))`** (the note's bound of `|H̃|`; `hc e m = (1−e)/(1 + e(2m+1))`). -/
theorem norm_HopT_le {N₀ : ℕ} {e : ℂ} (he1 : ‖e‖ < 1) (hlast : 0 < 1 - (2 * (N₀ : ℝ) + 1) * max 0 (-e.re)) :
    ‖HopT ρ N₀ e‖ ≤ (1 + ‖e‖) / (1 - (2 * (N₀ : ℝ) + 1) * max 0 (-e.re)) := by
  set last := 1 - (2 * (N₀ : ℝ) + 1) * max 0 (-e.re) with hl
  have hB0 : 0 ≤ (1 + ‖e‖) / last := by positivity
  have h1e : (1 : ℂ) - e ≠ 0 := by
    intro h
    have : e = 1 := by linear_combination -h
    rw [this] at he1; simp at he1
  have hcoef : ∀ m : ℕ, m ≤ N₀ → ‖hc e m‖ ≤ (1 + ‖e‖) / last := by
    intro m hm
    have hden : ‖1 + e * (2 * (m : ℂ) + 1)‖ ≥ last := by
      have h1 := Complex.re_le_norm (1 + e * (2 * (m : ℂ) + 1))
      have h2 : (1 + e * (2 * (m : ℂ) + 1)).re = 1 + (2 * (m : ℝ) + 1) * e.re := by simp [Complex.mul_re]; ring
      rw [h2] at h1
      have h3 : (2 * (N₀ : ℝ) + 1) * max 0 (-e.re) ≥ (2 * (m : ℝ) + 1) * max 0 (-e.re) := by
        have : (m : ℝ) ≤ N₀ := by exact_mod_cast hm
        exact mul_le_mul_of_nonneg_right (by linarith) (le_max_left _ _)
      have h4 : (2 * (m : ℝ) + 1) * max 0 (-e.re) ≥ -((2 * (m : ℝ) + 1) * e.re) := by
        have : max 0 (-e.re) ≥ -e.re := le_max_right _ _
        nlinarith [(by positivity : (0 : ℝ) ≤ 2 * (m : ℝ) + 1)]
      linarith
    have hdpos : 0 < ‖1 + e * (2 * (m : ℂ) + 1)‖ := lt_of_lt_of_le hlast hden
    have hne : (1 + e * (2 * (m : ℂ) + 1)) ≠ 0 := norm_pos_iff.1 hdpos
    have heq : hc e m = (1 - e) / (1 + e * (2 * (m : ℂ) + 1)) := by
      unfold hc
      rw [show (1 + e / (1 - e) * (2 * (m : ℂ) + 2)) = (1 + e * (2 * (m : ℂ) + 1)) / (1 - e) by field_simp; ring, one_div_div]
    rw [heq, norm_div]
    have hn1 : ‖(1 : ℂ) - e‖ ≤ 1 + ‖e‖ := by simpa using norm_sub_le (1 : ℂ) e
    exact (div_le_div₀ (by positivity) hn1 hlast hden)
  refine ContinuousLinearMap.opNorm_le_bound _ hB0 fun f => ?_
  rw [← bd_iff_norm (ρ := ρ)]
  have hf : Bd (fun p : Idx => ρ ^ p.1) ‖f‖ f := bd_wt_iff.2 le_rfl
  have h2 := hf.scale (c := (1 + ‖e‖) / last) hB0
  refine Bd.of_le (fun p => ?_) (h2.mono_C (le_of_eq (by ring)))
  obtain ⟨j, μ⟩ := p
  have hu : uW ρ 0 (j, μ) = ρ ^ j := by simp [uW]
  rw [coef_HopT, norm_mul, hu]
  have hm := hcoef (min j N₀) (min_le_right _ _)
  have : 0 ≤ ‖Alg.coef (j, μ) f‖ * ρ ^ j := mul_nonneg (norm_nonneg _) (pow_nonneg (Fact.out : 0 < ρ).le _)
  calc ‖hc e (min j N₀)‖ * ‖Alg.coef (j, μ) f‖ * ρ ^ j = ‖hc e (min j N₀)‖ * (‖Alg.coef (j, μ) f‖ * ρ ^ j) := by ring
    _ ≤ (1 + ‖e‖) / last * (‖Alg.coef (j, μ) f‖ * ρ ^ j) := mul_le_mul_of_nonneg_right hm this
    _ = _ := by ring

end HopTSec


section Hnum

/-- **`hnum` of `box_certificate`** (the norms on the ellipse), from `grow` on the ellipse and the bounds of `A`, `Ȧ`, `B`, `Ḃ`, `H̃`, `Y`:
every `e` of `Ue ϱ c h` has `x₀C e = (Y, ω)` with all the norms of `hnum`, given the program's numbers (`cb, Wb, Gb, y1b, z1b, r1b` at least `grow`'s output
at `d`; `A, Ad, bW, kB, gH, Yb` at least the bounds proved above) and `Y_{0,1} + Y_{0,−1} = 0` for the coefficients of the center. -/
theorem hnum_ellipse {N₀ : ℕ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hc0 : 0 ≤ c) {x₀C : ℂ → S ρ × ℂ} {n : GN} {ωc : ℝ} (hωc : ωc ≠ 0)
    {Y E : S ρ} (hn : FieldNorms ρ 0 (c : ℂ) (tp c : ℂ) (ωc : ℂ) Y E n) (hfix : E = Phi ρ c (ωc : ℂ) Y E)
    {y1 w1 s R' dE gH ε₁ q d : ℝ} (hb : c + h * ((ϱ + ϱ⁻¹) / 2) < 1) (hs0 : 0 ≤ s) (hs : s < 1)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E ε₁ q R')
    (hmY : ∀ e ∈ Ue ϱ c h, ‖(x₀C e).1 - Y‖ ≤ y1) (hmW : ∀ e ∈ Ue ϱ c h, ‖(x₀C e).2 - (ωc : ℂ)‖ ≤ w1) (hw1 : w1 ≤ s * |ωc|)
    (hdE : ∀ e ∈ Ue ϱ c h, ‖HopT ρ N₀ e (Qof c (ωc : ℂ) Y E) - Hop ρ 0 c (Qof c (ωc : ℂ) Y E)‖ ≤ dE)
    (hgH : ∀ e ∈ Ue ϱ c h, ‖HopT ρ N₀ e‖ ≤ gH) (hgH0 : 0 ≤ gH) (hd0 : 0 ≤ d)
    (hstep : stepG ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) dE gH n d ≤ d)
    {cb Wb Gb y1b z1b r1b kB A Ad bW Yb : ℝ}
    (hcb : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).c ≤ cb)
    (hWb : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).W ≤ Wb)
    (hGb : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).G ≤ Gb)
    (hy1b : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).Y1 ≤ y1b)
    (hz1b : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).Z1 ≤ z1b)
    (hr1b : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).R1 ≤ r1b)
    (hYb : ∀ e ∈ Ue ϱ c h, ‖(x₀C e).1‖ ≤ Yb)
    (hgauge : ∀ e ∈ Ue ϱ c h, Alg.coef ((0 : ℕ), (1 : ℤ)) (x₀C e).1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) (x₀C e).1 = 0)
    (hkB : 1 / (1 - s) ≤ kB) (hA : (1 + (c + h * ((ϱ + ϱ⁻¹) / 2))) * (1 / (1 - s)) ≤ A)
    (hAd : (1 + (c + h * ((ϱ + ϱ⁻¹) / 2))) * (1 / (1 - s)) * (1 / ((1 - s) * |ωc|)) ≤ Ad)
    (hbW : (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).Z * (1 / ((1 - s) * |ωc|)) ≤ bW) :
    ∀ e ∈ Ue ϱ c h, ∃ (Y' : S ρ) (ω' : ℂ), x₀C e = (Y', ω') ∧
      ‖cOf ρ (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ cb ∧ ‖Wof ρ Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ Wb ∧
      ‖Gof ρ ω' Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ Gb ∧ ‖Y1c e Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ y1b ∧
      ‖Z1c e ω' Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ z1b ∧ ‖R1c e ω' Y' (EfT ρ N₀ E ε₁ e (x₀C e))‖ ≤ r1b ∧
      ‖Bop ρ 0 ω'‖ ≤ kB / ρ ∧ ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω'‖ ≤ A ∧ ‖AderC ρ e ω'‖ ≤ Ad ∧
      ‖Bder ρ ω' (Wof ρ Y' (EfT ρ N₀ E ε₁ e (x₀C e)))‖ ≤ bW ∧ ‖Y'‖ ≤ Yb ∧
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y' + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y' = 0 := by
  intro e he
  have hρ : 0 < ρ := Fact.out
  have hal0 : 0 ≤ h * ((ϱ + ϱ⁻¹) / 2) := mul_nonneg hh.le (by have : 0 < ϱ := by linarith
                                                              positivity)
  have hs1 : 0 < 1 - s := by linarith
  have hωpos : 0 < |ωc| := abs_pos.2 hωc
  obtain ⟨Y', ω', hx, h1, h2, h3, h4, h5, h6, h7⟩ := ellipse_fields hϱ hh hc0 hωc hn hfix hb hs0 hs hC hmY hmW hw1 hdE hgH hgH0 hd0 hstep e he
  have hω : ‖ω' - (ωc : ℂ)‖ ≤ s * |ωc| := by rw [← (show (x₀C e).2 = ω' by rw [hx])]; exact (hmW e he).trans hw1
  have hae : ‖e‖ ≤ c + h * ((ϱ + ϱ⁻¹) / 2) := by
    have h1 := norm_sub_of_mem_Ue hϱ hh he
    calc ‖e‖ = ‖(e - (c : ℂ)) + (c : ℂ)‖ := by ring_nf
      _ ≤ ‖e - (c : ℂ)‖ + ‖(c : ℂ)‖ := norm_add_le _ _
      _ ≤ h * ((ϱ + ϱ⁻¹) / 2) + c := add_le_add h1 (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hc0])
      _ = c + h * ((ϱ + ϱ⁻¹) / 2) := by ring
  have hre : ω'.re ≠ 0 := by
    have := abs_re_ge_near hω
    intro h0; rw [h0, abs_zero] at this; nlinarith [mul_pos hs1 hωpos]
  refine ⟨Y', ω', hx, h1.trans hcb, h2.trans hWb, h3.trans hGb, h4.trans hy1b, h5.trans hz1b, h6.trans hr1b, ?_, hgH e he, ?_, ?_, ?_, ?_, ?_⟩
  · have := norm_Bop_near (ρ := ρ) hωc hs hω
    refine this.trans ?_
    calc 1 / ρ * (1 / (1 - s)) ≤ 1 / ρ * kB := mul_le_mul_of_nonneg_left hkB (by positivity)
      _ = kB / ρ := by ring
  · refine (norm_AopC_near hωc hs0 hs hω).trans ?_
    exact le_trans (mul_le_mul_of_nonneg_right (by linarith) (by positivity)) hA
  · refine (norm_AderC_near hωc hs0 hs hω).trans ?_
    refine le_trans ?_ hAd
    gcongr
  · have hZ := h7
    refine (norm_Bder_le_C hre _).trans ?_
    have hr : 1 / |ω'.re| ≤ 1 / ((1 - s) * |ωc|) := one_div_le_one_div_of_le (by positivity) (abs_re_ge_near hω)
    calc 1 / |ω'.re| * ‖Bop ρ 0 ω' (Wof ρ Y' (EfT ρ N₀ E ε₁ e (x₀C e)))‖ ≤ 1 / ((1 - s) * |ωc|) *
          (growOut ρ c (h * ((ϱ + ϱ⁻¹) / 2)) y1 (1 / (1 - s)) n d).Z := mul_le_mul hr hZ (norm_nonneg _) (by positivity)
      _ ≤ bW := by rw [mul_comm]; exact hbW
  · have := hYb e he; rw [show (x₀C e).1 = Y' by rw [hx]] at this; exact this
  · have := hgauge e he; rw [show (x₀C e).1 = Y' by rw [hx]] at this; exact this

end Hnum


section XACell

open DSS.NKWideDelta in
/-- `|a_p(e, ω)| ≤ 1/√(1 + ω_low²) + e` for an odd harmonic `μ` and `|ω| ≥ ω_low` (the program's `Amax`). -/
theorem norm_a_le_odd {e : ℝ} (he : 0 ≤ e) {wlow ω : ℝ} (hw : 0 < wlow) (hω : wlow ≤ |ω|) (j : ℕ) {μ : ℤ} (hμ : ¬ Even μ) :
    ‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * μ * (ω : ℂ))‖ ≤ 1 / Real.sqrt (1 + wlow ^ 2) + e := by
  rw [norm_a he j μ ω]
  have hμ1 : (1 : ℝ) ≤ |(μ : ℝ)| := by
    have : μ ≠ 0 := fun h => hμ (by simp [h])
    have : 1 ≤ μ.natAbs := Int.natAbs_pos.2 this
    have h2 : |(μ : ℝ)| = (μ.natAbs : ℝ) := by rw [Nat.cast_natAbs, Int.cast_abs]
    rw [h2]; exact_mod_cast this
  have hνω : wlow ≤ |(μ : ℝ) * ω| := by
    rw [abs_mul]; nlinarith [abs_nonneg ω]
  have hdn := dn_ge_a (j := j) (ν := μ) hw.le hνω
  have h1 : Real.sqrt (1 + wlow ^ 2) ≤ Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + wlow ^ 2) := by
    apply Real.sqrt_le_sqrt
    have : (1 : ℝ) ≤ 2 * (j : ℝ) + 1 := by linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
    nlinarith
  have hs : 0 < Real.sqrt (1 + wlow ^ 2) := Real.sqrt_pos.2 (by positivity)
  have hdnpos : 0 < dn j μ ω := dn_pos j μ ω
  have h2 : 1 / dn j μ ω ≤ 1 / Real.sqrt (1 + wlow ^ 2) := one_div_le_one_div_of_le hs (h1.trans hdn)
  have h3 : (2 * (j : ℝ) + 1) / dn j μ ω ≤ 1 := by
    rw [div_le_one hdnpos]
    unfold dn
    apply Real.le_sqrt_of_sq_le
    nlinarith [sq_nonneg ((μ : ℝ) * ω)]
  have h4 : e * ((2 * (j : ℝ) + 1) / dn j μ ω) ≤ e := mul_le_of_le_one_right he h3
  linarith

/-- **`|a_p|` over a cell**: `|a(e, ω)| ≤ k (|a(e₀, ω₀)| + de)` when `|e − e₀| ≤ de`, `‖ω − ω₀‖ ≤ s|ω₀|`, `k = 1/(1−s)`. -/
theorem norm_a_cell {e e₀ de : ℝ} (hde : |e - e₀| ≤ de) {ω₀ ω : ℝ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) (hω : |ω - ω₀| ≤ s * |ω₀|) (j : ℕ) (μ : ℤ) :
    ‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * μ * (ω : ℂ))‖ ≤
      1 / (1 - s) * (‖(1 + (e₀ : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * μ * (ω₀ : ℂ))‖ + de) := by
  have hs1 : 0 < 1 - s := by linarith
  have hj : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
  set D := (2 * j + 1 : ℂ) + Complex.I * μ * (ω : ℂ) with hD
  set D₀ := (2 * j + 1 : ℂ) + Complex.I * μ * (ω₀ : ℂ) with hD₀
  have hD0n : 2 * (j : ℝ) + 1 ≤ ‖D₀‖ := by
    have := Complex.abs_re_le_norm D₀
    have hre : D₀.re = 2 * (j : ℝ) + 1 := by simp [hD₀]
    rw [hre, abs_of_pos hj] at this; exact this
  have h1 : ‖D - D₀‖ ≤ s * ‖D₀‖ := by
    have : D - D₀ = Complex.I * (μ : ℂ) * ((ω : ℂ) - (ω₀ : ℂ)) := by rw [hD, hD₀]; ring
    rw [this, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]
    calc |(μ : ℝ)| * |ω - ω₀| ≤ |(μ : ℝ)| * (s * |ω₀|) := mul_le_mul_of_nonneg_left hω (abs_nonneg _)
      _ = s * (|(μ : ℝ)| * |ω₀|) := by ring
      _ ≤ s * ‖D₀‖ := by
        have h5 := DSS.NKAlgebra.norm_den_ge (2 * (j : ℝ) + 1) μ ω₀
        have h6 : (((2 * (j : ℝ) + 1 : ℝ)) : ℂ) = 2 * (j : ℂ) + 1 := by push_cast; ring
        rw [h6] at h5
        exact mul_le_mul_of_nonneg_left h5 hs0
  have h3 : (1 - s) * ‖D₀‖ ≤ ‖D‖ := by
    have := norm_sub_norm_le D₀ D
    rw [norm_sub_rev] at this
    linarith
  have hN : ‖(1 + (e : ℂ) * (2 * j + 1))‖ ≤ ‖(1 + (e₀ : ℂ) * (2 * j + 1))‖ + de * (2 * (j : ℝ) + 1) := by
    have : (1 + (e : ℂ) * (2 * j + 1)) = (1 + (e₀ : ℂ) * (2 * j + 1)) + ((e - e₀ : ℝ) : ℂ) * (2 * j + 1) := by push_cast; ring
    rw [this]
    refine (norm_add_le _ _).trans (add_le_add le_rfl ?_)
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs]
    have : ‖(2 * (j : ℂ) + 1)‖ = 2 * (j : ℝ) + 1 := by
      have : (2 * (j : ℂ) + 1) = ((2 * (j : ℝ) + 1 : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hj]
    rw [this]
    exact mul_le_mul_of_nonneg_right hde hj.le
  have hD0pos : 0 < ‖D₀‖ := lt_of_lt_of_le hj hD0n
  rw [norm_div, norm_div]
  have hde0 : 0 ≤ de := (abs_nonneg _).trans hde
  by_cases hDz : ‖D‖ = 0
  · rw [hDz, div_zero]; exact mul_nonneg (by positivity) (add_nonneg (by positivity) hde0)
  have hDpos : 0 < ‖D‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hDz)
  rw [div_le_iff₀ hDpos]
  have hk : 1 / (1 - s) * (‖(1 + (e₀ : ℂ) * (2 * j + 1))‖ / ‖D₀‖ + de) * ‖D‖ ≥
      1 / (1 - s) * (‖(1 + (e₀ : ℂ) * (2 * j + 1))‖ / ‖D₀‖ + de) * ((1 - s) * ‖D₀‖) :=
    mul_le_mul_of_nonneg_left h3 (by positivity)
  have hk2 : 1 / (1 - s) * (‖(1 + (e₀ : ℂ) * (2 * j + 1))‖ / ‖D₀‖ + de) * ((1 - s) * ‖D₀‖) =
      ‖(1 + (e₀ : ℂ) * (2 * j + 1))‖ + de * ‖D₀‖ := by field_simp
  have hk3 : de * (2 * (j : ℝ) + 1) ≤ de * ‖D₀‖ := mul_le_mul_of_nonneg_left hD0n hde0
  linarith

/-- The combination of `xa_cell`: a product of a multiplier and a column sum over a cell. -/
theorem xa_cell {a a₀ C₀ Cx XA₀ k de nXs gx Af : ℝ} (hk : 0 ≤ k) (hde : 0 ≤ de) (hgx : 0 ≤ gx) (ha : 0 ≤ a)
    (hC0 : 0 ≤ C₀) (hCx : Cx ≤ C₀ + gx) (hacell : a ≤ k * (a₀ + de)) (hnode : a₀ * C₀ ≤ XA₀) (hC0n : C₀ ≤ nXs)
    (haf : a ≤ Af) : a * Cx ≤ XA₀ * k + nXs * k * de + gx * Af := by
  have h1 : a * Cx ≤ a * (C₀ + gx) := mul_le_mul_of_nonneg_left hCx ha
  have h2 : a * C₀ ≤ k * (a₀ + de) * C₀ := mul_le_mul_of_nonneg_right hacell hC0
  have h3 : a * gx ≤ Af * gx := mul_le_mul_of_nonneg_right haf hgx
  have h4 : k * (a₀ * C₀) ≤ k * XA₀ := mul_le_mul_of_nonneg_left hnode hk
  have h5 : k * de * C₀ ≤ k * de * nXs := mul_le_mul_of_nonneg_left hC0n (mul_nonneg hk hde)
  nlinarith

end XACell


section XAColumns

theorem T_eval_ofReal (k : ℕ) (x : ℝ) : (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) = (((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval x : ℝ) : ℂ) := by
  have := congrArg (fun p => Polynomial.eval ((x : ℝ) : ℂ) p) (Polynomial.Chebyshev.map_T (Complex.ofRealHom) (k : ℤ))
  simp only [Polynomial.eval_map] at this
  rw [← this]; exact Polynomial.eval₂_at_apply Complex.ofRealHom x

/-- **The column sums of `X′` over a cell** (nk_box.py:97 `grownX`): `Σ_i |Σ_k T_k(x) M_k(i, p)| ≤ Σ_i |Σ_k T_k(x₀) M_k(i, p)| + Σ_k nX_k min(2, k²|x − x₀|)`. -/
theorem colsum_move {Co' : Type*} (blk : Finset Co') (K : ℕ) (M : ℕ → Co' → ℂ) (nX : ℕ → ℝ) (hM : ∀ k < K, ∑ i ∈ blk, ‖M k i‖ ≤ nX k)
    {x x₀ : ℝ} (hx : |x| ≤ 1) (hx₀ : |x₀| ≤ 1) :
    ∑ i ∈ blk, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * M k i‖ ≤
      ∑ i ∈ blk, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x₀ : ℂ) * M k i‖ +
        ∑ k ∈ Finset.range K, nX k * min 2 ((k : ℝ) ^ 2 * |x - x₀|) := by
  have h1 : ∀ i ∈ blk, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * M k i‖ ≤
      ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x₀ : ℂ) * M k i‖ +
        ∑ k ∈ Finset.range K, min 2 ((k : ℝ) ^ 2 * |x - x₀|) * ‖M k i‖ := by
    intro i _
    have e1 : ∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * M k i =
        ∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x₀ : ℂ) * M k i +
          ∑ k ∈ Finset.range K, ((Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) - (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x₀ : ℂ)) * M k i := by
      rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun k _ => by ring
    rw [e1]
    refine (norm_add_le _ _).trans (add_le_add le_rfl ((norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)))
    rw [norm_mul, T_eval_ofReal, T_eval_ofReal, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_right (abs_T_sub_le_min k hx hx₀) (norm_nonneg _)
  calc ∑ i ∈ blk, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * M k i‖
      ≤ ∑ i ∈ blk, (‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x₀ : ℂ) * M k i‖ +
        ∑ k ∈ Finset.range K, min 2 ((k : ℝ) ^ 2 * |x - x₀|) * ‖M k i‖) := Finset.sum_le_sum h1
    _ = ∑ i ∈ blk, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x₀ : ℂ) * M k i‖ +
        ∑ k ∈ Finset.range K, min 2 ((k : ℝ) ^ 2 * |x - x₀|) * ∑ i ∈ blk, ‖M k i‖ := by
      rw [Finset.sum_add_distrib, Finset.sum_comm]
      congr 1
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [Finset.mul_sum]
    _ ≤ _ := by
      refine add_le_add le_rfl (Finset.sum_le_sum fun k hk => ?_)
      rw [mul_comm]
      exact mul_le_mul_of_nonneg_right (hM k (Finset.mem_range.1 hk)) (le_min (by norm_num) (by positivity))

end XAColumns


section XAnodes

/-- **`hXAcol` of `box_certificate` from the numbers at the nodes** (nk_box.py:97): at each node `i` the weighted column sums
`|a_p(e_i, ω_i)| · Σ_i |Σ_k T_k(x_i) M_k(i, p)| ≤ xa0 i` (a value at one point), and
`xa0 k + (Σ nX) k de + (Σ nX_k min(2, k² gap)) · Af ≤ XA`, `k = 1/(1−s)`, `Af = 1/√(1+ω_low²) + e_f`. -/
theorem hXAcol_of_nodes (n : BoxNumbers) (hn : n.Check ρ) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ n.w1.getD i 0)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → Idx → ℝ) (XAf : Idx → ℝ)
    (hnode : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i p)
    (hnum : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa0 i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ XAf p) :
    ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ ((chebPoly n.K cx n.a n.b (n.c + n.h * x) : EOdd ρ) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i (some p)‖ ≤ XAf p := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  intro x hx Y ω hθ p hp
  have he : n.c + n.h * x ∈ Icc (n.a : ℝ) n.b := by
    have := abs_le.1 hx
    unfold BoxNumbers.c BoxNumbers.h
    constructor <;> nlinarith [this.1, this.2]
  obtain ⟨i, hi, hlt⟩ := cover_lt hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hη hx
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hgn : 0 ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := mul_nonneg hgap.le (by linarith)
  have hmin : ∀ k : ℕ, 0 ≤ min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) := fun k =>
    le_min (by norm_num) (mul_nonneg (by positivity) hgn)
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hsx : sOf (n.a : ℝ) n.b (n.c + n.h * x) = x := sOf_node hab' x
  have hlt' : |sOf (n.a : ℝ) n.b (n.c + n.h * x) - sOf (n.a : ℝ) n.b (ekB n i)| ≤ gapAt n.N (rnode n.N) i * (1 + n.eta) := by
    rw [hsx, hsk]; exact hlt.le
  have hdiff : (n.c + n.h * x) - ekB n i = ((n.b : ℝ) - n.a) / 2 * (x - rnode n.N i) := by
    unfold ekB BoxNumbers.c BoxNumbers.h; ring
  have hde : |(n.c + n.h * x) - ekB n i| ≤ deB n i := by
    rw [hdiff, abs_mul, abs_of_pos hh]
    exact mul_le_mul_of_nonneg_left hlt.le hh.le
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  obtain ⟨hω0', hs1, hw1, -⟩ := har
  set Ω₀ : ℝ := ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) with hΩ₀
  have hθk : (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (Ω₀ : ℂ) := by
    rw [← omegaR_apply, omegaR_chebPoly, hsk, hΩ₀]
    push_cast
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
    simp
  have hmv := center_move_ω hab' he hekmem (K := n.K) cx hlt'
  rw [hθ, hθk] at hmv
  have hmv2 : ‖(ω : ℂ) - (Ω₀ : ℂ)‖ ≤ (n.w1.getD i 0 : ℚ) := by
    refine hmv.trans ((Finset.sum_le_sum fun k hk => ?_).trans (hw i hi))
    exact mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (hmin k)
  have hωabs : |ω - Ω₀| ≤ (n.w1.getD i 0 : ℚ) := by
    have := hmv2; rw [← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs] at this; exact this
  have hΩne : Ω₀ ≠ 0 := hω0'
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg (abs_pos.2 hΩne)) (not_lt.2 ((abs_nonneg _).trans (hωabs.trans hw1)))
  have hωs : |ω - Ω₀| ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s * |Ω₀| := hωabs.trans hw1
  have hwlow : (n.fld.wlow : ℝ) ≤ |ω| := by
    have h1 := floor_le n.om cx homegas hab' he
    rw [hn.hlen, omegaR_apply, hθ] at h1
    simp only [Complex.ofReal_re] at h1
    exact (by exact_mod_cast hn.hwlow : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ)).trans h1
  have hw0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  have he0 : 0 ≤ n.c + n.h * x := le_trans (by exact_mod_cast hn.ha) he.1
  have hefb : n.c + n.h * x ≤ n.ef := he.2.trans (by exact_mod_cast hn.hef)
  have hblk : ∀ k < n.K', ∑ i' ∈ blockCo n.J n.M, ‖Mat k i' (some p)‖ ≤ (n.nX.getD k 0 : ℚ) := fun k hk => hnM k hk (some p) hp
  have hnX0 : ∀ k < n.K', (0 : ℝ) ≤ (n.nX.getD k 0 : ℚ) := fun k hk =>
    (Finset.sum_nonneg fun _ _ => norm_nonneg _).trans (hblk k hk)
  have hr1 : |rnode n.N i| ≤ 1 := abs_rnode_le n.N i
  have hCx := colsum_move (blockCo n.J n.M) n.K' (fun k i' => Mat k i' (some p)) (fun k => (n.nX.getD k 0 : ℚ)) hblk hx hr1
  set gcell : ℝ := ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) with hgcell
  have hgx : ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * |x - rnode n.N i|) ≤ gcell := by
    refine Finset.sum_le_sum fun k hk => mul_le_mul_of_nonneg_left (min_le_min_left _ ?_) (hnX0 k (Finset.mem_range.1 hk))
    exact mul_le_mul_of_nonneg_left (by simpa [hsx, hsk] using hlt'.trans (le_refl _)) (by positivity)
  have hgcell0 : 0 ≤ gcell := Finset.sum_nonneg fun k hk => mul_nonneg (hnX0 k (Finset.mem_range.1 hk)) (hmin k)
  have hT1 : ∀ k : ℕ, ‖(Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ)‖ ≤ 1 := fun k => by
    rw [T_eval_ofReal, Complex.norm_real, Real.norm_eq_abs]; exact Polynomial.Chebyshev.abs_eval_T_real_le_one _ hr1
  have hC0n : ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤
      ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) := by
    calc _ ≤ ∑ i' ∈ blockCo n.J n.M, ∑ k ∈ Finset.range n.K', ‖Mat k i' (some p)‖ := by
          refine Finset.sum_le_sum fun i' _ => (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
          rw [norm_mul]; exact mul_le_of_le_one_left (norm_nonneg _) (hT1 k)
      _ = ∑ k ∈ Finset.range n.K', ∑ i' ∈ blockCo n.J n.M, ‖Mat k i' (some p)‖ := Finset.sum_comm
      _ ≤ _ := Finset.sum_le_sum fun k hk => hblk k (Finset.mem_range.1 hk)
  have hmu : ¬ Even p.2 := by
    obtain h | ⟨q, -, hq, hqq⟩ := mem_blockCo.1 hp
    · exact absurd h (by simp)
    · have : q = p := Option.some.inj hqq.symm
      rw [← this]; exact hq
  have hs1' : (0 : ℝ) < 1 - (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by linarith
  have hk0 : 0 ≤ 1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ)) := by positivity
  have hde0 : 0 ≤ deB n i := (abs_nonneg _).trans hde
  have hxa := xa_cell (a := ‖(1 + ((n.c + n.h * x : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖)
    (a₀ := ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (Ω₀ : ℂ))‖)
    (C₀ := ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖)
    (Cx := ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i' (some p)‖)
    (XA₀ := xa0 i p) (k := 1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (de := deB n i)
    (nXs := ∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) (gx := gcell) (Af := 1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef)
    hk0 hde0 hgcell0 (norm_nonneg _) (Finset.sum_nonneg fun _ _ => norm_nonneg _)
    (hCx.trans (add_le_add le_rfl hgx))
    (norm_a_cell hde hs0 hs1 hωs p.1 p.2) (hnode i hi Ω₀ hθk p hp) hC0n
    ((norm_a_le_odd he0 hw0 hwlow p.1 hmu).trans (add_le_add le_rfl hefb))
  exact hxa.trans (hnum i hi p hp)

end XAnodes

section EllBox

/-- **`hC` and `hnum` of `box_certificate` from the numbers of the ellipse** (`cnums_ellipse`, `hnum_ellipse`, `norm_chebPolyC_sub_le`, `norm_HopT_le`): the
middle node's fields `g` at `e = c` (a value at one point), the coefficient norms `yk`, `wk` (the moves `Σ ‖c_k‖ (t_k + 1)` over the ellipse), `dE` (the bound of
`(H̃ − H) Q` over the ellipse: the program's `change`), and arithmetic. -/
theorem hC_hnum_of_numbers (n : BoxNumbers) (hn : n.Check ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (E₁ : S ρ)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0)
    {ωc : ℝ} (hωc : ωc ≠ 0) {g : GN} {y1 w1 s dE d Wb Zb Pb Eb : ℝ}
    (hxc2 : (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).2 = (ωc : ℂ))
    (hn0 : FieldNorms ρ 0 (n.c : ℂ) (tp n.c : ℂ) (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁ g)
    (hfix : E₁ = Phi ρ n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁)
    (hb : n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2) < 1)
    (hlow : -(1 / (2 * (n.N₀ : ℝ) + 1)) < n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))
    (hs0 : 0 ≤ s) (hs : s < 1) (hK : 1 / (1 - s) ≤ n.ell.kB) (hε : 0 < (n.eps1 : ℝ)) (hq0 : 0 ≤ (n.fld.qt : ℝ))
    (hy1 : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ y1)
    (hw1c : ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ w1)
    (hw1R : w1 + n.R' ≤ s * |ωc|)
    (hdE : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖HopT ρ n.N₀ e (Qof n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁) -
      Hop ρ 0 n.c (Qof n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁)‖ ≤ dE)
    (hlast : 0 < 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))))
    (hgHn : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) /
      (1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)))) ≤ n.ell.gH)
    (hWb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).W ≤ Wb)
    (hZb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).Z ≤ Zb)
    (hPb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).P ≤ Pb)
    (hEb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).E ≤ Eb)
    (hqb : qbT ρ n.ell.gH (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (tp (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) n.ell.kB Wb Zb Pb Eb n.eps1 ≤ n.fld.qt)
    (hres : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) dE n.ell.gH g 0 < (1 - n.fld.qt) * n.eps1)
    (hd0 : 0 ≤ d) (hstep : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) dE n.ell.gH g d ≤ d)
    (hcb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).c ≤ n.ell.cb)
    (hWb' : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).W ≤ n.ell.Wb)
    (hGb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).G ≤ n.ell.Gb)
    (hy1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Y1 ≤ n.ell.y1b)
    (hz1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z1 ≤ n.ell.z1b)
    (hr1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).R1 ≤ n.ell.r1b)
    (hA : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) ≤ n.ell.A)
    (hAd : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) * (1 / ((1 - s) * |ωc|)) ≤ n.ell.Ad)
    (hbW : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z * (1 / ((1 - s) * |ωc|)) ≤ n.ell.bW)
    (hYb : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2) ≤ n.ell.Yb) :
    CNums n.N₀ (Ue (n.vr : ℝ) n.c n.h) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1 n.fld.qt n.R' ∧
    ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW ∧
      ‖Y‖ ≤ n.ell.Yb ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0 := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hϱ : (1 : ℝ) < n.vr := by exact_mod_cast hn.hvr
  have hh : 0 < n.h := by unfold BoxNumbers.h; linarith
  have hc0 : 0 ≤ n.c := by
    have : (0 : ℝ) ≤ n.a := by exact_mod_cast hn.ha
    unfold BoxNumbers.c; linarith
  have hRR : (0 : ℝ) < n.R' := lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR)
  have hq1 : (n.fld.qt : ℝ) < 1 := by exact_mod_cast hn.hqt
  have hcdef : n.c = ((n.a : ℝ) + n.b) / 2 := rfl
  have hhdef : n.h = ((n.b : ℝ) - n.a) / 2 := rfl
  set al := (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2) with hal
  set x₀C := chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b with hx₀C
  have hdiff : Differentiable ℂ x₀C := chebPolyC_diff _ _ _ _
  have hmY : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖(x₀C e).1 - (x₀C (n.c : ℂ)).1‖ ≤ y1 := by
    intro e he
    have h1 := norm_chebPolyC_sub_le hϱ hh n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).1) hcdef hhdef he
    rw [hx₀C, chebPolyC_fst, chebPolyC_fst]
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hy1)
    exact mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (by positivity)
  have hmW : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖(x₀C e).2 - (ωc : ℂ)‖ ≤ w1 := by
    intro e he
    have h1 := norm_chebPolyC_sub_le hϱ hh n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).2) hcdef hhdef he
    rw [← hxc2, hx₀C, chebPolyC_snd, chebPolyC_snd]
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hw1c)
    exact mul_le_mul_of_nonneg_right (hwnorm k (Finset.mem_range.1 hk)) (by positivity)
  have hal0 : 0 ≤ al := by have : (0 : ℝ) < n.vr := by linarith
                           rw [hal]; positivity
  have hhal : 0 ≤ n.h * al := mul_nonneg hh.le hal0
  have hnum0 : 0 ≤ 1 + (n.c + n.h * al) := by linarith
  have hgH0 : 0 ≤ (n.ell.gH : ℝ) := le_trans (div_nonneg hnum0 hlast.le) hgHn
  have hgH : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH := by
    intro e he
    have h1 := norm_sub_of_mem_Ue hϱ hh he
    have hae : ‖e‖ ≤ n.c + n.h * al := by
      calc ‖e‖ = ‖(e - (n.c : ℂ)) + (n.c : ℂ)‖ := by ring_nf
        _ ≤ ‖e - (n.c : ℂ)‖ + ‖(n.c : ℂ)‖ := norm_add_le _ _
        _ ≤ n.h * al + n.c := add_le_add h1 (by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg hc0])
        _ = n.c + n.h * al := by ring
    have he1 : ‖e‖ < 1 := lt_of_le_of_lt hae hb
    have hre : n.c - n.h * al ≤ e.re := by
      have h3 : |(e - (n.c : ℂ)).re| ≤ n.h * al := (Complex.abs_re_le_norm _).trans h1
      have h4 : (e - (n.c : ℂ)).re = e.re - n.c := by simp
      rw [h4] at h3
      linarith [(abs_le.1 h3).1]
    have hmax : max 0 (-e.re) ≤ max 0 (-(n.c - n.h * al)) := max_le_max le_rfl (by linarith)
    have hlastE : 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * al)) ≤ 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-e.re) :=
      sub_le_sub_left (mul_le_mul_of_nonneg_left hmax (by positivity)) _
    refine (norm_HopT_le he1 (lt_of_lt_of_le hlast hlastE)).trans (le_trans ?_ hgHn)
    exact div_le_div₀ hnum0 (by linarith [hae]) hlast hlastE
  have hRR' : (0 : ℝ) ≤ n.R' := hRR.le
  have hC := cnums_ellipse (ρ := ρ) (N₀ := n.N₀) (ϱ := (n.vr : ℝ)) (c := n.c) (h := n.h) hϱ hh hc0 hdiff hωc (Y := (x₀C (n.c : ℂ)).1) (E := E₁)
    (n := g) hn0 hfix (y1 := y1) (w1 := w1) (s := s) (R' := n.R') (dE := dE) (gH := n.ell.gH) (ε₁ := n.eps1) (q := n.fld.qt) (K := n.ell.kB)
    (Wb := Wb) (Zb := Zb) (Pb := Pb) (Eb := Eb) hb hlow hs0 hs hK hRR hε hq0 hq1 hmY hmW hw1R hdE hgH hgH0 hWb hZb hPb hEb hqb hres
  have hYb' : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖(x₀C e).1‖ ≤ n.ell.Yb := by
    intro e he
    have hs' : ((e - (((((n.a : ℝ) + n.b) / 2 : ℝ)) : ℂ)) / ((((n.b : ℝ) - n.a) / 2 : ℝ) : ℂ)) ∈ Ell (n.vr : ℝ) := he
    have h1 := norm_chebPolyC_le hϱ n.K (fun k => (thetaX ρ ((cx k : EOdd ρ) : XP ρ)).1) hs'
    rw [hx₀C, chebPolyC_fst]
    unfold chebPolyC
    refine h1.trans (le_trans (Finset.sum_le_sum fun k hk => ?_) hYb)
    exact mul_le_mul_of_nonneg_right (hynorm k (Finset.mem_range.1 hk)) (by positivity)
  have hgauge' : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, Alg.coef ((0 : ℕ), (1 : ℤ)) (x₀C e).1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) (x₀C e).1 = 0 := fun e _ =>
    chebPolyC_gauge n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b hgaugek e
  refine ⟨hC, fun e he => ?_⟩
  exact hnum_ellipse (ρ := ρ) (N₀ := n.N₀) (ϱ := (n.vr : ℝ)) (c := n.c) (h := n.h) hϱ hh hc0 hωc hn0 hfix hb hs0 hs hC hmY hmW (by linarith) hdE hgH hgH0 hd0 hstep
    hcb hWb' hGb hy1b hz1b hr1b hYb' hgauge' hK hA hAd hbW e he


/-- **The numbers of the ellipse** (replace `hC` and `hnum` of `box_certificate`): the middle node's fields `g` at `e = c`, the moves `y1`, `w1` of the center over the
ellipse, `s`, `dE`, `d`, the ball's `Wb, Zb, Pb, Eb`, and the inequalities between them and `n.ell`, `n.eps1`, `n.fld.qt`. -/
structure EllData (ρ : ℝ) [Fact (0 < ρ)] (n : BoxNumbers) (cx : ℕ → EOdd ρ) (E₁ : S ρ) where
  ωc : ℝ
  hωc : ωc ≠ 0
  g : GN
  y1 : ℝ
  w1 : ℝ
  s : ℝ
  dE : ℝ
  d : ℝ
  Wb : ℝ
  Zb : ℝ
  Pb : ℝ
  Eb : ℝ
  hxc2 : (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).2 = (ωc : ℂ)
  hn0 : FieldNorms ρ 0 (n.c : ℂ) (tp n.c : ℂ) (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁ g
  hfix : E₁ = Phi ρ n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁
  hb : n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2) < 1
  hlow : -(1 / (2 * (n.N₀ : ℝ) + 1)) < n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)
  hs0 : 0 ≤ s
  hs : s < 1
  hK : 1 / (1 - s) ≤ n.ell.kB
  hε : 0 < (n.eps1 : ℝ)
  hq0 : 0 ≤ (n.fld.qt : ℝ)
  hy1 : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ y1
  hw1c : ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2 + 1) ≤ w1
  hw1R : w1 + n.R' ≤ s * |ωc|
  hdE : ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ‖HopT ρ n.N₀ e (Qof n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁) -
      Hop ρ 0 n.c (Qof n.c (ωc : ℂ) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b (n.c : ℂ)).1 E₁)‖ ≤ dE
  hlast : 0 < 1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)))
  hgHn : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) /
      (1 - (2 * (n.N₀ : ℝ) + 1) * max 0 (-(n.c - n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)))) ≤ n.ell.gH
  hWb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).W ≤ Wb
  hZb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).Z ≤ Zb
  hPb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).P ≤ Pb
  hEb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) g (n.eps1 : ℝ)).E ≤ Eb
  hqb : qbT ρ n.ell.gH (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (tp (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) n.ell.kB Wb Zb Pb Eb n.eps1 ≤ n.fld.qt
  hres : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) (y1 + n.R') (1 / (1 - s)) dE n.ell.gH g 0 < (1 - n.fld.qt) * n.eps1
  hd0 : 0 ≤ d
  hstep : stepG ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) dE n.ell.gH g d ≤ d
  hcb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).c ≤ n.ell.cb
  hWb' : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).W ≤ n.ell.Wb
  hGb : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).G ≤ n.ell.Gb
  hy1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Y1 ≤ n.ell.y1b
  hz1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z1 ≤ n.ell.z1b
  hr1b : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).R1 ≤ n.ell.r1b
  hA : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) ≤ n.ell.A
  hAd : (1 + (n.c + n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2))) * (1 / (1 - s)) * (1 / ((1 - s) * |ωc|)) ≤ n.ell.Ad
  hbW : (growOut ρ n.c (n.h * (((n.vr : ℝ) + (n.vr : ℝ)⁻¹) / 2)) y1 (1 / (1 - s)) g d).Z * (1 / ((1 - s) * |ωc|)) ≤ n.ell.bW
  hYb : ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * (((n.vr : ℝ) ^ k + ((n.vr : ℝ) ^ k)⁻¹) / 2) ≤ n.ell.Yb

theorem hC_hnum_of_data (n : BoxNumbers) (hn : n.Check ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (E₁ : S ρ)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0) (hell : EllData ρ n cx E₁) :
    CNums n.N₀ (Ue (n.vr : ℝ) n.c n.h) (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b) E₁ n.eps1 n.fld.qt n.R' ∧
    ∀ e ∈ Ue (n.vr : ℝ) n.c n.h, ∃ (Y : S ρ) (ω : ℂ),
      chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e = (Y, ω) ∧
      ‖cOf ρ (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.cb ∧
      ‖Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Wb ∧
      ‖Gof ρ ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.Gb ∧
      ‖Y1c e Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.y1b ∧
      ‖Z1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.z1b ∧
      ‖R1c e ω Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e))‖ ≤ n.ell.r1b ∧
      ‖Bop ρ 0 ω‖ ≤ n.ell.kB / ρ ∧ ‖HopT ρ n.N₀ e‖ ≤ n.ell.gH ∧ ‖AopC ρ e ω‖ ≤ n.ell.A ∧ ‖AderC ρ e ω‖ ≤ n.ell.Ad ∧
      ‖Bder ρ ω (Wof ρ Y (EfT ρ n.N₀ E₁ n.eps1 e (chebPolyC n.K (fun k => thetaX ρ ((cx k : EOdd ρ) : XP ρ)) n.a n.b e)))‖ ≤ n.ell.bW ∧
      ‖Y‖ ≤ n.ell.Yb ∧ Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0 :=
  hC_hnum_of_numbers n hn hr0 cx E₁ hynorm hwnorm hgaugek (ωc := hell.ωc) hell.hωc (g := hell.g) (y1 := hell.y1) (w1 := hell.w1) (s := hell.s) (dE := hell.dE) (d := hell.d) (Wb := hell.Wb) (Zb := hell.Zb) (Pb := hell.Pb) (Eb := hell.Eb) hell.hxc2 hell.hn0 hell.hfix hell.hb hell.hlow hell.hs0 hell.hs hell.hK hell.hε hell.hq0 hell.hy1 hell.hw1c hell.hw1R hell.hdE hell.hlast hell.hgHn hell.hWb hell.hZb hell.hPb hell.hEb hell.hqb hell.hres hell.hd0 hell.hstep hell.hcb hell.hWb' hell.hGb hell.hy1b hell.hz1b hell.hr1b hell.hA hell.hAd hell.hbW hell.hYb

end EllBox

section WX

/-- **The weight `wX` of `WideAt` from the column sums**: `‖X′(e) (u^j e^{iμθ}, 0)‖ ≤ ρ^j Σ_{i∈S} |Σ_k T_k(x) M_k(i, p)|` at `e = c + h x` (nk_point.py:324: `wt`). -/
theorem norm_XPoly_colY_le {a b : ℝ} (hab : a < b) {K J M : ℕ} (Mat : ℕ → Co → Co → ℂ) (x : ℝ) (p : Idx) (hp : ¬ Even p.2)
    (hpb : some p ∈ blockCo J M) :
    ‖XPoly K (blockCo J M) Mat a b ((a + b) / 2 + (b - a) / 2 * x) (colY (ρ := ρ) p hp)‖ ≤
      ρ ^ p.1 * ∑ i ∈ blockCo J M, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval (x : ℂ) * Mat k i (some p)‖ := by
  have hρ : 0 < ρ := Fact.out
  have hT := blockCo_odd J M
  have hu := (thetaX_unitV_some (ρ := ρ) p).resolve_right hp
  have hcol2 : ((colY p hp : EOdd ρ) : XP ρ) = ((ρ ^ p.1 : ℝ) : ℂ) • ((unitV (some p) : EOdd ρ) : XP ρ) := by
    have h1 : ((unitV (some p) : EOdd ρ) : XP ρ) = (thetaX ρ).symm (((Fin1.single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ) : Fin1 (wt ρ 0)) : S ρ), 0) := by
      apply (thetaX ρ).injective
      rw [hu]; simp
    show (thetaX ρ).symm (((Fin1.single p 1 : Fin1 (wt ρ 0)) : S ρ), 0) = _
    rw [h1, DSS.NKAlgebra.symm_single p (((ρ ^ p.1)⁻¹ : ℝ) : ℂ), smul_smul, ← Complex.ofReal_mul, mul_inv_cancel₀ (pow_pos hρ _).ne']
    simp
  have h0 : ‖XPoly K (blockCo J M) Mat a b ((a + b) / 2 + (b - a) / 2 * x) (colY (ρ := ρ) p hp)‖ =
      ‖XhPoly K (blockCo J M) Mat (x : ℂ) ((colY p hp : EOdd ρ) : XP ρ)‖ := by
    rw [XhPoly_real hab]; rfl
  rw [h0, hcol2, map_smul, norm_smul, Complex.norm_real, Real.norm_of_nonneg (pow_pos hρ _).le, DSS.NKBindNorm.XhPoly_unit_eq hT Mat (x : ℂ) hpb]
  refine mul_le_mul_of_nonneg_left ?_ (pow_pos hρ _).le
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi => ?_)
  rw [norm_smul]
  have : ‖((unitV i : EOdd ρ) : XP ρ)‖ = 1 := norm_unitV (hT i hi)
  rw [this, mul_one]

end WX

section Sigma

/-- **`grow` in another weight at a point of a cell** (the `σ`-weights of `WideAt`, nk_point.py:340-343): from the node's fields at the weight `(ρ, σ)` (a value at one point),
the weighted move `y1σ` of the center over the cell, the change `dEσ` of `H` in that weight and `step(d) ≤ d`, the real field `E₀` of the cell has the norms `growOut`
at the weight `(ρ, σ)`. The contraction of the ball is the one `cell_key` found (`CellBall`). -/
theorem cell_sigma_at (n : BoxNumbers) (hn : n.Check ρ) (cx : ℕ → EOdd ρ) {e : ℝ} {i : ℕ} {E E₀ : S ρ} {ω₀ : ℝ} (hcb : CellBall n cx e i E E₀ ω₀)
    {σ y1σ dEσ dσ : ℝ} (hσ : 0 ≤ σ) {g : GN} (ykσ : ℕ → ℝ) (hykσ : ∀ k < n.K, Bd (uW ρ σ) (ykσ k) (yR (cx k)))
    (hy1σ : ∑ k ∈ Finset.range n.K, ykσ k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ y1σ)
    (hg : FieldNorms ρ σ (ekB n i : ℂ) (tp (ekB n i) : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 E g)
    (hdE : Bd (uW ρ σ) dEσ (Hop ρ 0 e (Qof (ekB n i) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 E) -
      Hop ρ 0 (ekB n i) (Qof (ekB n i) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1 E)))
    (hd0 : 0 ≤ dσ) (hstep : stepG ρ (ekB n i) (deB n i) y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) dEσ 1 g dσ ≤ dσ) :
    FieldNorms ρ σ (e : ℂ) (e1 e : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀
      (growOut ρ (ekB n i) (deB n i) y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) g dσ) := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρ : 0 < ρ := Fact.out
  have har := hn.hrows i hcb.hi
  dsimp only [NodeArith] at har
  obtain ⟨-, -, -, -, hε, -, -, -, -, -, -, -, -, -, -, hbk1, hbk⟩ := har
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hek0 : 0 ≤ ekB n i := le_trans (by exact_mod_cast hn.ha) hekmem.1
  have hde0 : 0 ≤ deB n i := (abs_nonneg _).trans hcb.hde
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  have hs1 : 0 < 1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ) := by linarith [hcb.hs1]
  have hk1 : 1 ≤ 1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ)) := by rw [le_div_iff₀ hs1]; linarith [hcb.hs0]
  have hy := center_move_Y (r := ρ) (σ := σ) hρ hab' hcb.he hekmem cx hykσ hcb.hlt
  have hy' : Bd (uW ρ σ) y1σ ((thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 -
      (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).1) := hy.mono_C hy1σ
  have hmult : ∀ (g : S ρ) (p : Idx), ‖Alg.coef p (Bop ρ 0 (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 g) -
      Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ ≤ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ)) - 1) * ‖Alg.coef p (Bop ρ 0 (ω₀ : ℂ) g)‖ := by
    intro g' p
    have h3 : ‖(thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 - (ω₀ : ℂ)‖ ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s * |ω₀| := by
      have := hcb.hwe; rw [hcb.hθ] at this; exact this.trans hcb.hw1
    exact bop_mult_near hcb.hω₀ hcb.hs1 h3 g' p
  have hq1 : (((((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).q : ℝ).toNNReal) : NNReal) : ℝ) < 1 := hcb.hq1
  have hEB : E ∈ closedBall E ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).eps1 : ℝ) := mem_closedBall_self (by exact_mod_cast hε.le)
  exact (grow_real hρ hσ hek0 hde0 hbkl hcb.hde hk1 hcb.hω₀ hg hy' hmult hcb.hfix hdE hq1 hcb.hmap hcb.hlip hEB hcb.hE₀B hcb.hfixE hd0 hstep).2

end Sigma

section HW

/-- The numbers one node adds for a weight `(ρ, σ)`: the fields' norms `g` there, the weighted move `y1σ` of the center over the cell, the bound `dEσ` of the change of `H`
in that weight and `dσ` with `step(dσ) ≤ dσ`. -/
structure NodeS where
  g : GN
  y1σ : ℝ
  dEσ : ℝ
  dσ : ℝ

/-- **What is true at node `i` in the weight `(ρ, σ)`** (the program's `Norms(mt, sigma=g, exact=ex, near=near)`, nk_point.py:340-345). -/
def NodeSigOK (n : BoxNumbers) (cx : ℕ → EOdd ρ) (σ : ℝ) (D : NodeS) (i : ℕ) : Prop :=
  let r := n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩
  let k : ℝ := 1 / (1 - (r.s : ℝ))
  let ek := ekB n i
  ∃ (E : S ρ) (ω₀ : ℝ), ω₀ ≠ 0 ∧ (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) ∧
    E = Phi ρ ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E ∧
    FieldNorms ρ σ (ek : ℂ) (tp ek : ℂ) (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E D.g ∧
    (∀ e' ∈ Icc (n.a : ℝ) n.b, |e' - ek| ≤ deB n i → Bd (uW ρ σ) D.dEσ (Hop ρ 0 e' (Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E) -
      Hop ρ 0 ek (Qof ek (ω₀ : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b ek : EOdd ρ) : XP ρ)).1 E))) ∧
    0 ≤ D.dσ ∧ stepG ρ ek (deB n i) D.y1σ k D.dEσ 1 D.g D.dσ ≤ D.dσ

/-- **`hW` of `box_certificate` from the numbers at the nodes**: at every real `e` of the box the numbers of the program's `wide` (`WideAt`) hold: the real field of the cell
(`cell_key`), its norms at the weights `(ρ, σ_l)` (`cell_sigma_at`; `mv m` is the program's `moved(m)`, the least `op e^{-σ m}` over the weights), the column sums
`wX` of `X′` (`norm_XPoly_colY_le`), `aw m` the bound of `wX |a_p|` at the harmonic `m` (`hXAcol_of_nodes`), the identity of `X′` outside the block (`hXout_of_form`),
and the arithmetic `wideNum ≤ Zwide`. -/
theorem hW_of_nodes (n : BoxNumbers) (hn : n.Check ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → Idx → ℝ) (aw : ℕ → ℝ)
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i p)
    (hnumAW : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xa0 i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ aw p.2.natAbs)
    (L : ℕ) (σ : ℕ → ℝ) (hσ0 : ∀ l < L, 0 ≤ σ l) (ykσ : ℕ → ℕ → ℝ)
    (hykσ : ∀ l < L, ∀ k < n.K, Bd (uW ρ (σ l)) (ykσ l k) (yR (cx k))) (nodeσ : ℕ → ℕ → NodeS)
    (hy1σ : ∀ i < n.N, ∀ l < L, ∑ k ∈ Finset.range n.K, ykσ l k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nodeσ i l).y1σ)
    (hokσ : ∀ i < n.N, ∀ l < L, NodeSigOK n cx (σ l) (nodeσ i l) i) (mv : ℕ → ℝ)
    (hmv : ∀ i < n.N, ∀ m : ℕ, ∃ l < L,
      qB (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 < 1 ∧
      opB ρ (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).c
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).G
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Y1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 *
        Real.exp (-(σ l * m)) ≤ mv m)
    (kk : ℕ) (hkk : kk + n.M ≤ n.M₂ + 1) (haw0 : ∀ m, 0 ≤ aw m)
    (hq : qB n.fld.Wn n.fld.z1 n.fld.r1 < 1) (hqx : qB n.fld.Wx n.fld.z1x n.fld.r1x < 1)
    (hwide : wideNum ρ n.J n.M n.M₂ kk (n.fld.wlow : ℝ) n.ef n.fld.x' n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1 n.fld.cx n.fld.Wx n.fld.Gx
      n.fld.y1x n.fld.z1x n.fld.r1x mv aw ≤ n.Zwide) :
    ∀ e ∈ Icc (n.a : ℝ) n.b, WideAt (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (Icc (n.a : ℝ) n.b)
      n.J n.M n.M₂ n.Zwide e := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hρ : 0 < ρ := Fact.out
  have hRpos : (0 : ℝ) ≤ n.R' := (lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR : (n.r : ℝ) < n.R')).le
  have hw' : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ n.w1.getD i 0 :=
    fun i hi => by linarith [hw i hi]
  have hXAc := hXAcol_of_nodes n hn cx Mat homegas hwnorm hw' hnM xa0 (fun p => aw p.2.natAbs) hnodeXA (fun i hi p hp => hnumAW i hi p hp)
  have key := cell_key n hn hr0 cx nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn
  intro e he
  have hxs : |sOf (n.a : ℝ) n.b e| ≤ 1 := abs_sOf_le hab' he
  have hce : n.c + n.h * sOf (n.a : ℝ) n.b e = e := DSS.NKBindContr.e_of_s hab' e
  obtain ⟨E₀, ε, q, ω, n₁, nₓ, hF, hqq, hω, hθ, h1, hx1, hcov, i, E, ω₀, hcb⟩ := key _ hxs
  have hXAe := hXAc _ hxs
  rw [hce] at hF hθ h1 hx1 hcb hXAe
  have he0 : 0 ≤ e := le_trans (by exact_mod_cast hn.ha) he.1
  have hefb : e ≤ n.ef := he.2.trans (by exact_mod_cast hn.hef)
  have hωs : (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2 = (ω : ℂ) := congrArg Prod.snd hθ
  have hwf : (n.fld.wlow : ℝ) ≤ |ω| := by
    have h1' := floor_le n.om cx homegas hab' he
    rw [hn.hlen, omegaR_apply, hωs] at h1'
    simp only [Complex.ofReal_re] at h1'
    exact (by exact_mod_cast hn.hwlow : (n.fld.wlow : ℝ) ≤ (floor n.om : ℝ)).trans h1'
  have hwf0 : (0 : ℝ) < n.fld.wlow := by exact_mod_cast hn.hwlow0
  set wX : Idx → ℝ := fun p => ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((sOf (n.a : ℝ) n.b e : ℝ) : ℂ) * Mat k i' (some p)‖ with hwX
  have hcolY : ∀ p : Idx, p ∈ blockF n.J n.M → ¬ Even p.2 → some p ∈ blockCo n.J n.M := fun p hp hp2 => mem_blockCo.2 (Or.inr ⟨p, hp, hp2, rfl⟩)
  have hFbd : ∀ (r' σ' : ℝ) (m : GN), FieldNorms r' σ' (e : ℂ) (e1 e : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ m →
      FieldBd r' σ' e (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ m.c m.W m.G m.Y1 m.Z1 m.R1 := fun r' σ' m h => h.toFieldBd
  refine ⟨E₀, ε, q, ω, n.ef, n.fld.wlow, n.fld.x', kk, wX, aw, mv, n.fld.cn, n.fld.Wn, n.fld.Gn, n.fld.y1, n.fld.z1, n.fld.r1, n.fld.cx, n.fld.Wx,
    n.fld.Gx, n.fld.y1x, n.fld.z1x, n.fld.r1x, hF, hω, hωs, he0, hefb, hwf0, hwf, fun p => Finset.sum_nonneg fun _ _ => norm_nonneg _, hkk,
    hXout_of_form hn.hK' n.J n.M Mat n.a n.b e, ?_, haw0, ?_, ?_, hq, by exact_mod_cast hn.hx', ?_, hqx, ?_, hwide⟩
  · intro p hp hpF
    have := norm_XPoly_colY_le (ρ := ρ) hab' (K := n.K') (J := n.J) (M := n.M) Mat (sOf (n.a : ℝ) n.b e) p hp (hcolY p hpF hp)
    rw [show ((n.a : ℝ) + n.b) / 2 + ((n.b : ℝ) - n.a) / 2 * sOf (n.a : ℝ) n.b e = e from hce] at this
    rw [mul_comm]; exact this
  · intro p hpF hp2
    have h2 := hXAe ((thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1) ω hθ p (hcolY p hpF hp2)
    have h3 := DSS.NKWideDelta.norm_a he0 p.1 p.2 ω
    rw [h3] at h2
    rw [mul_comm]; exact h2
  · have := hFbd ρ 0 n₁ h1
    exact ⟨this.c.mono_C hcov.cn, this.W.mono_C hcov.Wn, this.G.mono_C hcov.Gn, this.Y1.mono_C hcov.y1, this.Z1.mono_C hcov.z1, this.R1.mono_C hcov.r1⟩
  · have := hFbd (ρ * n.fld.x') 0 nₓ hx1
    exact ⟨this.c.mono_C hcov.cx, this.W.mono_C hcov.Wx, this.G.mono_C hcov.Gx, this.Y1.mono_C hcov.y1x, this.Z1.mono_C hcov.z1x, this.R1.mono_C hcov.r1x⟩
  · intro m
    obtain ⟨l, hl, hqB, hop⟩ := hmv i hcb.hi m
    obtain ⟨E'', ω₀'', hω₀'', hθ'', hfix'', hg, hdE'', hd0'', hstep''⟩ := hokσ i hcb.hi l hl
    have hωeq : ω₀'' = ω₀ := by
      have : (ω₀'' : ℂ) = (ω₀ : ℂ) := by rw [← hθ'', hcb.hθ]
      exact_mod_cast this
    subst hωeq
    have hEE : E'' = E := Phi_unique (ekB n i) (ω₀'' : ℂ) _ hfix'' hcb.hfix
    subst hEE
    have hs := cell_sigma_at n hn cx hcb (hσ0 l hl) (ykσ l) (hykσ l hl) (hy1σ i hcb.hi l hl) hg (hdE'' e hcb.he hcb.hde) hd0'' hstep''
    have hs' : FieldNorms ρ (σ l) (e : ℂ) (e1 e : ℂ) (ω : ℂ) (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ) := by
      rw [← hωs]; exact hs
    exact ⟨σ l, _, _, _, _, _, _, hσ0 l hl, hFbd ρ (σ l) _ hs', hqB, hop⟩

end HW

section Capstone

/-- `NodeBd` of every node from `NodeOK` (the replacement of `hnodesB`). -/
theorem nodeBd_of_ok (n : BoxNumbers) (hn : n.Check ρ) (cx : ℕ → EOdd ρ) (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hw1nn : ∀ i < n.N, (0 : ℝ) ≤ n.w1.getD i 0) :
    ∀ i < n.N, ∃ E₁ : S ρ, NodeBd (Icc (n.a : ℝ) n.b) (chebPoly n.K cx n.a n.b) (ekB n i) (deB n i) (n.y1.getD i 0) (n.w1.getD i 0)
      (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) E₁ := by
  have hab' : (n.a : ℝ) < n.b := by exact_mod_cast hn.hab
  have hη : (0 : ℝ) < n.eta := by exact_mod_cast hn.hη
  intro i hi
  have hh : 0 < ((n.b : ℝ) - n.a) / 2 := by linarith
  have hgap := gapAt_pos hn.hN2 (fun j hj => rnode_strictAnti hn.hN2 hn.hN1000 hj) hi
  have hekmem : ekB n i ∈ Icc (n.a : ℝ) n.b := by
    have h1 := abs_le.1 (abs_rnode_le n.N i)
    unfold ekB
    constructor <;> nlinarith [h1.1, h1.2]
  have hde0 : 0 ≤ deB n i := by
    unfold deB; exact mul_nonneg hh.le (mul_nonneg hgap.le (by linarith))
  have hsk : sOf (n.a : ℝ) n.b (ekB n i) = rnode n.N i := sOf_node hab' _
  have hok' := hok i hi
  dsimp only [NodeOK] at hok'
  obtain ⟨E, ω₀, hω₀, hθ, hfix, hn1, hnx, hdE, hdEx, hWb, hZb, hPb, hEb, hres, hd1, hstep, hdx, hstepx, hcov⟩ := hok'
  have har := hn.hrows i hi
  dsimp only [NodeArith] at har
  have hωsum : ω₀ = ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) := by
    have h1 := omegaR_chebPoly (ρ := ρ) n.K cx n.a n.b (ekB n i)
    rw [hsk, omegaR_apply, hθ] at h1
    have h2 : ((∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i)) * (n.om.getD k 0 : ℚ) : ℝ) : ℂ) =
        ∑ k ∈ Finset.range n.K, ((Polynomial.Chebyshev.T ℝ (k : ℤ)).eval (rnode n.N i) : ℝ) • omegaR (cx k) := by
      push_cast
      refine Finset.sum_congr rfl fun k hk => ?_
      rw [← Complex.coe_smul, homegas k (by rw [hn.hlen]; exact Finset.mem_range.1 hk)]
      simp
    exact_mod_cast h1.trans h2.symm
  obtain ⟨hω0', hs1, hw1, hK, hε, hq0, hq1, hK0, hW0, hZ0, hP0, hE0, hρε, hqb, hbk0, hbk1, hbk⟩ := har
  rw [← hωsum] at hw1
  have hωpos : 0 < |ω₀| := abs_pos.2 hω₀
  have hs0 : (0 : ℝ) ≤ (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s := by
    by_contra hneg
    push Not at hneg
    exact absurd (mul_neg_of_neg_of_pos hneg hωpos) (not_lt.2 ((hw1nn i hi).trans hw1))
  have hbkl : ekB n i + deB n i < 1 := lt_of_le_of_lt hbk (by exact_mod_cast hbk1)
  exact ⟨E, nodeBd_of_numbers (P := Icc (n.a : ℝ) n.b) (x₀ := chebPoly n.K cx n.a n.b) (le_trans (by exact_mod_cast hn.ha) hekmem.1) hde0
    hbkl hω₀ hθ hn1 hfix hs0 hs1 hw1 hdE (n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩) hWb hZb hPb hEb hres⟩


/-- **`box_certificate_nodes`**: `box_certificate` with `hnodesB`, `hflds`, `hfldsW`, `hF` and `hXAcol` replaced by numbers at the nodes (`NodeOK`, the
column sums `xa0`, the weighted norms `ykx` of the center) and arithmetic. `hC` and `hnum` are replaced by the numbers of the ellipse (`EllData`, `hC_hnum_of_data`). `hW` is replaced by the numbers of `hW_of_nodes`. Kept as hypotheses: `hnM`, `hnode`, `hnodeW`, `hnodeR`, `hcurv`, `hEball`, and the stored center. -/
theorem box_certificate_nodes (n : BoxNumbers) (hn : n.Check ρ) (hr0 : 0 ≤ (n.r : ℝ)) (cx : ℕ → EOdd ρ) (Mat : ℕ → Co → Co → ℂ) (E₁ : S ρ)
    (nd : ℕ → NodeD)
    (homegas : ∀ k < n.om.length, omegaR (cx k) = ((n.om.getD k 0 : ℚ) : ℂ))
    (hreal : ∀ k, reflOdd (cx k) = cx k)
    (hynorm : ∀ k < n.K, ‖yR (cx k)‖ ≤ (n.yk.getD k 0 : ℚ)) (hwnorm : ∀ k < n.K, ‖omegaR (cx k)‖ ≤ (n.wk.getD k 0 : ℚ))
    (hMrefl : ∀ k, ∀ i ∈ blockCo n.J n.M, ∀ q ∈ blockCo n.J n.M, Mat k (reflCo i) (reflCo q) = starRingEnd ℂ (Mat k i q))
    (hy : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.yk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.y1.getD i 0)
    (hw : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) + n.R' ≤ n.w1.getD i 0)
    (hgaugek : ∀ k, Alg.coef ((0 : ℕ), (1 : ℤ)) (yR (cx k)) + Alg.coef ((0 : ℕ), (-1 : ℤ)) (yR (cx k)) = 0) (hell : EllData ρ n cx E₁)
    (hnM : ∀ k < n.K', ∀ c ∈ blockCo n.J n.M, ∑ i ∈ blockCo n.J n.M, ‖Mat k i c‖ ≤ (n.nX.getD k 0 : ℚ))
    (xa0 : ℕ → ℝ)
    (hnodeXA : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xa0 i)
    (hnumXA : ∀ i < n.N, xa0 i * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ n.ell.XA)
    (ykx : ℕ → ℝ) (hykx : ∀ k < n.K, Bd (uW (ρ * n.fld.x') 0) (ykx k) (yR (cx k)))
    (hy1x : ∀ i < n.N, ∑ k ∈ Finset.range n.K, ykx k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nd i).y1x)
    (hok : ∀ i < n.N, NodeOK n cx (nd i) i) (hqn : ∀ i < n.N, NodeQ n i)
    (hEball : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ E₀ : S ρ, E₀ = Phi ρ e (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).2
      (thetaX ρ ((chebPoly n.K cx n.a n.b e : EOdd ρ) : XP ρ)).1 E₀ → E₀ ∈ closedBall E₁ (n.eps1 : ℝ))
    (hq : qB n.fld.Wn n.fld.z1 n.fld.r1 < 1) (hqx : qB n.fld.Wx n.fld.z1x n.fld.r1x < 1)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ n.J + 1 → 0 < p.2 → p.2.natAbs ≤ n.M₂ → ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) (colY p hp)‖ ≤ n.near.m * ρ ^ p.1)
    (hnodeW : ∀ j < n.N,
      ‖colV (XPoly n.K' (blockCo n.J n.M) Mat n.a n.b) (chebPoly n.K cx n.a n.b) (n.c + n.h * rnode n.N j) colW‖ ≤ n.omc.m)
    (hnodeR : ∀ j < n.N, ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b (n.c + n.h * rnode n.N j)
      (Fodd ρ (n.c + n.h * rnode n.N j) (parityPres (n.c + n.h * rnode n.N j)) (chebPoly n.K cx n.a n.b (n.c + n.h * rnode n.N j)))‖ ≤ n.resc.m)
    (xaW : ℕ → Idx → ℝ) (aw : ℕ → ℝ)
    (hnodeXAW : ∀ i < n.N, ∀ ω₀ : ℝ, (thetaX ρ ((chebPoly n.K cx n.a n.b (ekB n i) : EOdd ρ) : XP ρ)).2 = (ω₀ : ℂ) →
      ∀ p : Idx, some p ∈ blockCo n.J n.M →
        ‖(1 + ((ekB n i : ℝ) : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω₀ : ℂ))‖ *
          ∑ i' ∈ blockCo n.J n.M, ‖∑ k ∈ Finset.range n.K', (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval ((rnode n.N i : ℝ) : ℂ) * Mat k i' (some p)‖ ≤ xaW i p)
    (hnumAW : ∀ i < n.N, ∀ p : Idx, some p ∈ blockCo n.J n.M → xaW i p * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ)) * (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) * deB n i +
      (∑ k ∈ Finset.range n.K', (n.nX.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta)))) *
        (1 / Real.sqrt (1 + (n.fld.wlow : ℝ) ^ 2) + n.ef) ≤ aw p.2.natAbs)
    (L : ℕ) (σ : ℕ → ℝ) (hσ0 : ∀ l < L, 0 ≤ σ l) (ykσ : ℕ → ℕ → ℝ)
    (hykσ : ∀ l < L, ∀ k < n.K, Bd (uW ρ (σ l)) (ykσ l k) (yR (cx k))) (nodeσ : ℕ → ℕ → NodeS)
    (hy1σ : ∀ i < n.N, ∀ l < L, ∑ k ∈ Finset.range n.K, ykσ l k * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ (nodeσ i l).y1σ)
    (hokσ : ∀ i < n.N, ∀ l < L, NodeSigOK n cx (σ l) (nodeσ i l) i) (mv : ℕ → ℝ)
    (hmv : ∀ i < n.N, ∀ m : ℕ, ∃ l < L,
      qB (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 < 1 ∧
      opB ρ (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).c
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).W
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).G
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Y1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).Z1
        (growOut ρ (ekB n i) (deB n i) (nodeσ i l).y1σ (1 / (1 - ((n.rows.getD i ⟨0, 0, 0, 0, 0, 0, 0, 0, 0⟩).s : ℝ))) (nodeσ i l).g (nodeσ i l).dσ).R1 *
        Real.exp (-(σ l * m)) ≤ mv m)
    (kk : ℕ) (hkk : kk + n.M ≤ n.M₂ + 1) (haw0 : ∀ m, 0 ≤ aw m)
    (hwide : wideNum ρ n.J n.M n.M₂ kk (n.fld.wlow : ℝ) n.ef n.fld.x' n.fld.cn n.fld.Wn n.fld.Gn n.fld.y1 n.fld.z1 n.fld.r1 n.fld.cx n.fld.Wx n.fld.Gx
      n.fld.y1x n.fld.z1x n.fld.r1x mv aw ≤ n.Zwide)
    (hcurv : ∀ e ∈ Icc (n.a : ℝ) n.b, ∀ x ∈ closedBall (chebPoly n.K cx n.a n.b e) (n.r : ℝ),
      ‖XPoly n.K' (blockCo n.J n.M) Mat n.a n.b e ∘L (dFodd (fun e => parityPres e) e x -
        dFodd (fun e => parityPres e) e (chebPoly n.K cx n.a n.b e))‖ ≤ (n.C : ℝ) * ‖x - chebPoly n.K cx n.a n.b e‖)
    (hw1nn : ∀ i < n.N, (0 : ℝ) ≤ n.w1.getD i 0) :
    BoxConcl ρ n cx := by
  have hRpos : (0 : ℝ) ≤ n.R' := (lt_of_le_of_lt hr0 (by exact_mod_cast hn.hRR : (n.r : ℝ) < n.R')).le
  have hw' : ∀ i < n.N, ∑ k ∈ Finset.range n.K, (n.wk.getD k 0 : ℝ) * min 2 ((k : ℝ) ^ 2 * (gapAt n.N (rnode n.N) i * (1 + n.eta))) ≤ n.w1.getD i 0 :=
    fun i hi => by linarith [hw i hi]
  have hflds := flds_of_nodes n hn hr0 cx E₁ nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn hEball hq hqx
  exact box_certificate n hn cx Mat E₁ homegas hreal hynorm hwnorm hMrefl (nodeBd_of_ok n hn cx nd homegas hok hw1nn) hy hw (hC_hnum_of_data n hn hr0 cx E₁ hynorm hwnorm hgaugek hell).1
    (hC_hnum_of_data n hn hr0 cx E₁ hynorm hwnorm hgaugek hell).2 hnM
    (hXAcol_of_nodes n hn cx Mat homegas hwnorm hw' hnM (fun i _ => xa0 i) (fun _ => n.ell.XA) hnodeXA (fun i hi _ _ => hnumXA i hi)) hflds.1 hflds.2 hnode hnodeW hnodeR
    (hF_of_nodes n hn hr0 cx nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn)
    (hW_of_nodes n hn hr0 cx Mat nd homegas hynorm hwnorm hy hw ykx hykx hy1x hok hqn hnM xaW aw hnodeXAW hnumAW L σ hσ0 ykσ hykσ nodeσ hy1σ hokσ mv hmv kk hkk haw0 hq hqx hwide) hcurv

end Capstone

end DSS.NKHypGrow
