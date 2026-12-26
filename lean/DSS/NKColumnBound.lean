import DSS.NKBoxShift
import DSS.NKComplexCol

/-!
# The box bound for the columns, with no analyticity hypothesis (proof/A_all.md §7; row 78; #1329)

* `foci_sum`, `Ell_eq_foci`, `isOpen_Ell`: the ellipse `Ell ϱ` (image of the annulus) is `{w : ‖w − 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹}`, so it is open.
* `chebPolyC_differentiable`: a Chebyshev polynomial in a complex `s` is entire.
* `column_holo`: for the map `F̃` of `NKComplexE`, a holomorphic center on the ellipse (in `e = c + h s`), the numbers `CNums`
  of the note's `grow` on it and a holomorphic family `Xh(s)`: `s ↦ h − Xh(s) F̃′(x₀(s); e(s)) h` is holomorphic on `Ell ϱ`.
* `column_bound_box`: with the bound `B` of that function on the ellipse and its values at the program's nodes, it is bounded on
  `[−1, 1]` by `(m + 2⁻³¹ B/(a−1) + ε)/c + ε`; `column_bound_box_real` adds `τ`, the difference between the real column of `F′` and
  the column of `F̃′` (the `H` frozen above `N₀`), a hypothesis (`τ` of the note).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKColumnBound

open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxShift DSS.NKAlgebra DSS.NKComplexE DSS.NKComplexCol Polynomial.Chebyshev

theorem foci_sum {z w : ℂ} (hz : z ≠ 0) (hw : w = (z + z⁻¹) / 2) : ‖w - 1‖ + ‖w + 1‖ = ‖z‖ + ‖z‖⁻¹ := by
  have h2z : (2 : ℂ) * z ≠ 0 := mul_ne_zero two_ne_zero hz
  have hw1 : w - 1 = (z - 1) ^ 2 / (2 * z) := by
    rw [hw]; field_simp; ring
  have hw2 : w + 1 = (z + 1) ^ 2 / (2 * z) := by
    rw [hw]; field_simp; ring
  have ht : 0 < ‖z‖ := norm_pos_iff.2 hz
  have hpar : ‖z - 1‖ ^ 2 + ‖z + 1‖ ^ 2 = 2 * (‖z‖ ^ 2 + 1) := by
    have := parallelogram_law_with_norm ℝ z 1
    rw [norm_one] at this
    nlinarith [this]
  rw [hw1, hw2, norm_div, norm_div, norm_pow, norm_pow, norm_mul]
  have h2 : ‖(2 : ℂ)‖ = 2 := by simp
  rw [h2, ← add_div, hpar]
  field_simp

theorem Ell_eq_foci {ϱ : ℝ} (hϱ : 1 < ϱ) : Ell ϱ = {w : ℂ | ‖w - 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹} := by
  ext w
  constructor
  · rintro ⟨z, ⟨h1, h2⟩, hw⟩
    have hϱ0 : 0 < ϱ := by linarith
    have hz : z ≠ 0 := by
      intro h0; rw [h0, norm_zero] at h1; exact absurd h1 (not_lt.2 (inv_pos.2 hϱ0).le)
    show ‖w - 1‖ + ‖w + 1‖ < ϱ + ϱ⁻¹
    rw [foci_sum hz hw]
    have ht : 0 < ‖z‖ := norm_pos_iff.2 hz
    have hm : ϱ * ϱ⁻¹ = 1 := mul_inv_cancel₀ hϱ0.ne'
    have hprod : (‖z‖ - ϱ) * (‖z‖ - ϱ⁻¹) < 0 := mul_neg_of_neg_of_pos (by linarith) (by linarith)
    have h3 : ‖z‖ ^ 2 + 1 < (ϱ + ϱ⁻¹) * ‖z‖ := by nlinarith
    have h4 : ‖z‖⁻¹ * ‖z‖ = 1 := inv_mul_cancel₀ ht.ne'
    have h5 : (‖z‖ + ‖z‖⁻¹) * ‖z‖ < (ϱ + ϱ⁻¹) * ‖z‖ := by nlinarith
    exact lt_of_mul_lt_mul_right h5 ht.le
  · intro h
    exact mem_Ell_of_foci hϱ h

theorem isOpen_Ell {ϱ : ℝ} (hϱ : 1 < ϱ) : IsOpen (Ell ϱ) := by
  rw [Ell_eq_foci hϱ]
  exact isOpen_lt (by fun_prop) continuous_const

theorem chebPolyC_differentiable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] (K : ℕ) (c : ℕ → V) :
    Differentiable ℂ (fun s : ℂ => ∑ k ∈ Finset.range K, ((T ℂ (k : ℤ)).eval s) • c k) := by
  refine Differentiable.fun_sum fun k _ => ?_
  exact (Polynomial.differentiable _).smul_const _

section Column

variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

/-- The box's `e`-plane image of the ellipse: `e = c + h s`, `s ∈ Ell ϱ`. -/
def Ue (ϱ c h : ℝ) : Set ℂ := {e : ℂ | (e - c) / h ∈ Ell ϱ}

theorem isOpen_Ue {ϱ : ℝ} (hϱ : 1 < ϱ) (c h : ℝ) : IsOpen (Ue ϱ c h) :=
  (isOpen_Ell hϱ).preimage (by fun_prop)

theorem mem_Ue {ϱ c h : ℝ} (hh : 0 < h) {s : ℂ} (hs : s ∈ Ell ϱ) : (c : ℂ) + h * s ∈ Ue ϱ c h := by
  show (((c : ℂ) + h * s) - c) / h ∈ Ell ϱ
  have : (h : ℂ) ≠ 0 := by exact_mod_cast hh.ne'
  convert hs using 1
  field_simp
  ring

/-- **The column of `1 − Xh F̃′` in the variable `s` of the ellipse**, as a vector of `XP ρ` (the sum norm of the note):
`h − Xh(s) F̃′(x₀(e); e) h` at `e = c + h s`. -/
noncomputable def fcol (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (E₁ : S ρ) (ε₁ : ℝ) (Xh : ℂ → XP ρ →L[ℂ] XP ρ) (c h : ℝ)
    (x₀ : ℂ → S ρ × ℂ) (hd : S ρ × ℂ) (s : ℂ) : XP ρ :=
  (thetaX ρ).symm hd - Xh s ((thetaX ρ).symm (colT ρ N₀ E₁ ε₁ ((c : ℂ) + h * s) (x₀ ((c : ℂ) + h * s)) hd))

/-- **The columns are holomorphic on the ellipse** (the analyticity hypothesis of `nodes_to_box_sharp`, proved): the numbers of
the note's `grow` on the ellipse (`CNums` on `Ue`) and a holomorphic `Xh` give a holomorphic column. -/
theorem column_holo {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) :
    DifferentiableOn ℂ (fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd) (Ell ϱ) := by
  intro s hs
  have hn : Ell ϱ ∈ nhds s := (isOpen_Ell hϱ).mem_nhds hs
  have he : (c : ℂ) + h * s ∈ Ue ϱ c h := mem_Ue hh hs
  have h1 : DifferentiableAt ℂ (fun e => colT ρ N₀ E₁ ε₁ e (x₀ e) hd) ((c : ℂ) + h * s) :=
    (holo_colT hC hd).differentiableAt ((isOpen_Ue hϱ c h).mem_nhds he)
  have h2 : DifferentiableAt ℂ (fun s : ℂ => (c : ℂ) + h * s) s := by fun_prop
  have h3 : DifferentiableAt ℂ (fun s : ℂ => colT ρ N₀ E₁ ε₁ ((c : ℂ) + h * s) (x₀ ((c : ℂ) + h * s)) hd) s :=
    DifferentiableAt.comp (g := fun e => colT ρ N₀ E₁ ε₁ e (x₀ e) hd) s h1 h2
  have h4 := (hX.differentiableAt hn).clm_apply ((thetaX ρ).symm.differentiableAt.comp s h3)
  exact ((differentiableAt_const _).sub h4).differentiableWithinAt

/-- **The columns bound the box** (`box_bound_shift` for the columns): with `B` the bound of the column on the ellipse, `m` that at
the nodes `rnode N j`, `d < N`, `c₀ ≤ cos(πd/(2N))`, `ε ≥ 2Bϱ^{-d}/(ϱ − 1)`: `‖f(x)‖ ≤ (m + 2⁻³¹ B/(a − 1) + ε)/c₀ + ε` on `[−1, 1]`. -/
theorem column_bound_box {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) {N d : ℕ} (hN : 0 < N) (hdN : d < N)
    {B m c₀ ε : ℝ} (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd w‖ ≤ B)
    (hnode : ∀ j < N, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ ≤ m) (hc0 : 0 < c₀) (hc : c₀ ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) :
    ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ ≤ (m + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c₀ + ε :=
  box_bound_shift hN hdN hϱ (column_holo hϱ hh hC hX hd) hB hnode hc0 hc hε hx

/-- **The real columns, with `τ`**: if the real column `colR` of `1 − X′F′` differs from the column of `F̃` by at most `τ` on
`[−1, 1]` (the note's `τ`: `H` frozen above `N₀`, a hypothesis) and is at most `most` at the nodes, then on the whole box
`‖colR x‖ ≤ (most + τ + 2⁻³¹ B/(a − 1) + ε)/c₀ + ε + τ`. -/
theorem column_bound_box_real {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) (hd : S ρ × ℂ) {N d : ℕ} (hN : 0 < N) (hdN : d < N)
    {B most τ c₀ ε : ℝ} (hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd w‖ ≤ B) (colR : ℝ → XP ρ)
    (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖colR (rnode N j)‖ ≤ most) (hc0 : 0 < c₀) (hc : c₀ ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) :
    ‖colR x‖ ≤ (most + τ + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c₀ + ε + τ := by
  have h1 := column_bound_box hϱ hh hC hX hd hN hdN (m := most + τ) hB (fun j hj => by
    have := hτ (rnode N j) (abs_rnode_le N j)
    have h2 := hnode j hj
    calc ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ ≤ ‖colR (rnode N j)‖ +
          ‖colR (rnode N j) - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ)‖ := by
          calc _ = ‖colR (rnode N j) - (colR (rnode N j) - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (rnode N j : ℂ))‖ := by
                congr 1; abel
            _ ≤ _ := norm_sub_le _ _
      _ ≤ most + τ := add_le_add h2 this) hc0 hc hε hx
  have h3 := hτ x hx
  calc ‖colR x‖ ≤ ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ + ‖colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ)‖ := by
        calc _ = ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ) + (colR x - fcol ρ N₀ E₁ ε₁ Xh c h x₀ hd (x : ℂ))‖ := by
              congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (most + τ + (2 : ℝ)⁻¹ / 2 ^ 30 * (B / ((ϱ + ϱ⁻¹) / 2 - 1)) + ε) / c₀ + ε + τ := by linarith

end Column

section CenterC

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]

/-- **The Chebyshev polynomial in a complex `e`**: `Σ_{k<K} T_k((e − c)/h) c_k`, `c = (a+b)/2`, `h = (b−a)/2`. -/
noncomputable def chebPolyC (K : ℕ) (cf : ℕ → V) (a b : ℝ) (e : ℂ) : V :=
  ∑ k ∈ Finset.range K, ((T ℂ (k : ℤ)).eval ((e - (((a + b) / 2 : ℝ) : ℂ)) / (((b - a) / 2 : ℝ) : ℂ))) • cf k

theorem chebPolyC_diff (K : ℕ) (cf : ℕ → V) (a b : ℝ) : Differentiable ℂ (chebPolyC K cf a b) := by
  have h1 : Differentiable ℂ (fun s : ℂ => ∑ k ∈ Finset.range K, ((T ℂ (k : ℤ)).eval s) • cf k) := chebPolyC_differentiable K cf
  have h2 : Differentiable ℂ (fun e : ℂ => (e - (((a + b) / 2 : ℝ) : ℂ)) / (((b - a) / 2 : ℝ) : ℂ)) := by fun_prop
  exact h1.comp h2

/-- **At real `e` it is the real polynomial** `chebPoly` (with the coefficients `cf k = θ (cx k)`). -/
theorem chebPolyC_real {ρ : ℝ} [Fact (0 < ρ)] (K : ℕ) (cx : ℕ → DSS.NKAlgebra.EOdd ρ) (a b e : ℝ) :
    chebPolyC K (fun k => DSS.NKAlgebra.thetaX ρ ((cx k : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ)) a b (e : ℂ) =
      DSS.NKAlgebra.thetaX ρ ((DSS.NKCenters.chebPoly K cx a b e : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ) := by
  unfold chebPolyC DSS.NKCenters.chebPoly
  have hs : ((e : ℂ) - (((a + b) / 2 : ℝ) : ℂ)) / (((b - a) / 2 : ℝ) : ℂ) = ((DSS.NKCenters.sOf a b e : ℝ) : ℂ) := by
    unfold DSS.NKCenters.sOf; push_cast; ring
  rw [hs]
  have hT : ∀ k : ℕ, (T ℂ (k : ℤ)).eval ((DSS.NKCenters.sOf a b e : ℝ) : ℂ) = (((T ℝ (k : ℤ)).eval (DSS.NKCenters.sOf a b e) : ℝ) : ℂ) := by
    intro k
    have := congrArg (fun p => Polynomial.eval ((DSS.NKCenters.sOf a b e : ℝ) : ℂ) p) (Polynomial.Chebyshev.map_T (Complex.ofRealHom) (k : ℤ))
    simp only [Polynomial.eval_map] at this
    rw [← this]; exact Polynomial.eval₂_at_apply Complex.ofRealHom (DSS.NKCenters.sOf a b e)
  simp only [hT]
  have : ∀ (r : ℝ) (x : DSS.NKAlgebra.EOdd ρ), ((r : ℝ) • x : DSS.NKAlgebra.EOdd ρ) = (r : ℂ) • x := fun r x => (Complex.coe_smul r x).symm
  rw [show ((∑ k ∈ Finset.range K, ((T ℝ (k : ℤ)).eval (DSS.NKCenters.sOf a b e)) • cx k : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ) =
    ∑ k ∈ Finset.range K, (((T ℝ (k : ℤ)).eval (DSS.NKCenters.sOf a b e) : ℝ) : ℂ) • ((cx k : DSS.NKAlgebra.EOdd ρ) : DSS.NKAlgebra.XP ρ) from by
      rw [Submodule.coe_sum]; refine Finset.sum_congr rfl fun k _ => ?_; rw [Submodule.coe_smul_of_tower, ← Complex.coe_smul]]
  rw [map_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [map_smul]

end CenterC

end DSS.NKColumnBound
