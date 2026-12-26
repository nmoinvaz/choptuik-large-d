import DSS.EchoFreeLiftGlue
import DSS.EchoFreeLiftX
import DSS.EchoFreeUnif

/-!
# Theorem 1, the lift to x, item 3b: one solution from the center to the cone (proof/FORMAL.md row 97; #1329)

Not in Lean: that E1–E4 are the Einstein–scalar equations.
-/

namespace DSS.EchoFreeLiftSol

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX DSS.EchoFreeCone
  DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif DSS.CentreSeries

noncomputable section

/-- The plane system in x: −fld · dw/dx = dψ/dx, with κ = 2a²/(1 − 2a²), N = n/(2 (1 − 2a²)), for y = 1 + w, χ = 1 − ψ. -/
theorem fld_dpx {n a x y χ : ℝ} (hn : 1 < n) (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1) (hy : 1 < y) (hx : x ≠ 0) :
    -(fld (2 * a ^ 2 / (1 - 2 * a ^ 2)) (n / (2 * (1 - 2 * a ^ 2))) y χ) * dwx a x (y - 1) (1 - χ) =
      dpx n x (y - 1) (1 - χ) := by
  have h1 : 1 - 2 * a ^ 2 ≠ 0 := by linarith
  have hκ : 0 ≤ 2 * a ^ 2 / (1 - 2 * a ^ 2) := div_nonneg (by positivity) (by linarith)
  have hB := (br_pos hκ hy χ).ne'
  have h0 : y - 1 ≠ 0 := by linarith
  have h2 : y - 1 + 2 ≠ 0 := by linarith
  have hS : qw a (y - 1) (1 - χ) - 1 =
      -(1 - 2 * a ^ 2) * br (2 * a ^ 2 / (1 - 2 * a ^ 2)) y χ / ((y - 1) * (y - 1 + 2)) := by
    unfold qw br
    field_simp
    ring
  unfold fld dwx dpx
  rw [hS]
  field_simp
  ring

theorem formula_solves {n a x₁ xc y₁ : ℝ} {χ Y : ℝ → ℝ} (hn : 1 < n) (ha : 0 < a) (ha1 : 2 * a ^ 2 < 1)
    (hx₁ : 0 < x₁) (hYI : ∀ x ∈ Ioo x₁ xc, Y x ∈ Ioo 1 y₁)
    (hYd : ∀ x ∈ Ioo x₁ xc, HasDerivAt Y (dwx a x (Y x - 1) (1 - χ (Y x))) x)
    (hχ : ∀ y ∈ Ioo 1 y₁, HasDerivAt χ (fld (2 * a ^ 2 / (1 - 2 * a ^ 2)) (n / (2 * (1 - 2 * a ^ 2))) y (χ y)) y) :
    Solves n (fun x => bw n a (Y x - 1) (1 - χ (Y x))) (fun x => cw x (Y x - 1))
      (fun x => pw a (Y x - 1) (1 - χ (Y x))) (fun x => mw a (Y x - 1) (1 - χ (Y x))) (Ioo x₁ xc) := by
  intro x hx
  have hx0 : x ≠ 0 := by linarith [hx.1]
  have hy := hYI x hx
  have hw : HasDerivAt (fun t => Y t - 1) (dwx a x (Y x - 1) (1 - χ (Y x))) x := (hYd x hx).sub_const 1
  have hψ : HasDerivAt (fun t => 1 - χ (Y t)) (dpx n x (Y x - 1) (1 - χ (Y x))) x := by
    have := ((hχ _ hy).comp x (hYd x hx)).const_sub 1
    refine this.congr_deriv ?_
    rw [← fld_dpx (χ := χ (Y x)) hn ha ha1 hy.1 hx0]
    ring
  have h0 : Y x - 1 ≠ 0 := by linarith [hy.1]
  have h2 : Y x - 1 + 2 ≠ 0 := by linarith [hy.1]
  obtain ⟨hb, hc, hp, hm⟩ := hasDerivAt_lift (n := n) (a := a) hn.ne' hx0 hw hψ h0 h2 rfl rfl
  exact ⟨_, _, _, _, hb, hc, hp, hm, lift_eqs hn.ne' hx0 h0 h2, lift_M hn.ne' hx0 h0 h2⟩

/-- The center's series fields are the formula fields at (w, ψ) = (y − 1, 1 − χ) of the center's curve. -/
theorem series_eq_formula {n a x : ℝ} (hn : 1 < n) (ha : 0 < a) (hx : |x| < rho0 n a) (hx0 : 0 < x)
    (hxc : x < ev (cS n a) x) :
    ev (bS n a) x = bw n a (yc n a x - 1) (1 - chic n a x) ∧ ev (cS n a) x = cw x (yc n a x - 1) ∧
    ev (pS n a) x = pw a (yc n a x - 1) (1 - chic n a x) ∧ ev (mS n a) x = mw a (yc n a x - 1) (1 - chic n a x) := by
  have hβ := beta_center (a := a) hn hx hx0.ne'
  have hM := center_M (a := a) hn hx hx0.ne'
  have hbc := center_beta (a := a) hn hx
  set b := ev (bS n a) x with hb
  set c := ev (cS n a) x with hc
  set p := ev (pS n a) x with hp
  set m := ev (mS n a) x with hm
  have hw : yc n a x - 1 = c / x - 1 := rfl
  have hw0 : 0 < c / x - 1 := by
    rw [sub_pos, lt_div_iff₀ hx0]; linarith
  have hψ : 1 - chic n a x = (c / x - 1) * p / a := by unfold chic; rw [hw]; ring
  rw [hw, hψ]
  have hn1 : n - 1 ≠ 0 := by linarith
  have hcx : c = x * (1 + (c / x - 1)) := by field_simp; ring
  have hne : c - x ≠ 0 := by intro h; linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · have hG := DSS.EchoFreeAlgebra.G_eq (n := n) (b := b) (c := c) (p := p) (m := m) hx0.ne' hM
    have hS := DSS.EchoFreeAlgebra.S4a (x := x) (c := c) (p := p) (m := m) hx0.ne' (by rw [hβ]; exact ha.ne')
    rw [hβ] at hS
    have hpsi : DSS.EchoFreeAlgebra.psi x c p m = (c / x - 1) * p / a := by
      unfold DSS.EchoFreeAlgebra.psi; rw [hβ]; rfl
    rw [hpsi] at hS
    have hW : DSS.EchoFreeAlgebra.W x c = c / x - 1 := rfl
    rw [hW] at hS
    have hd : (c / x - 1) * (c / x - 1 + 2) ≠ 0 := by positivity
    have hq : DSS.EchoFreeAlgebra.qq x c p m = qw a (c / x - 1) ((c / x - 1) * p / a) := by
      unfold qw
      rw [eq_div_iff hd]
      exact hS
    unfold bw
    rw [← hq, ← hG]
    field_simp
    ring
  · unfold cw; field_simp; ring
  · unfold pw; field_simp
  · unfold mw
    have h1 : (c / x - 1) * p - (c / x - 1 + 2) * m = 2 * a := by
      have hcx2 : c + x = x * (c / x - 1 + 2) := by field_simp; ring
      have hcx1 : c - x = x * (c / x - 1) := by field_simp
      rw [hcx1, hcx2] at hbc
      apply mul_left_cancel₀ hx0.ne'
      linear_combination hbc
    have hd2 : c / x - 1 + 2 ≠ 0 := by positivity
    generalize c / x - 1 = W at *
    field_simp
    linear_combination (-1 : ℝ) * h1

end

end DSS.EchoFreeLiftSol
