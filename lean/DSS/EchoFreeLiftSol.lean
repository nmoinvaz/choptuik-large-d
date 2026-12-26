import DSS.EchoFreeLiftGlue
import DSS.EchoFreeLiftX
import DSS.EchoFreeUnif

/-!
# Theorem 1, the lift to x, item 3b: one solution from the center to the cone (proof/FORMAL.md row 97; #1329)

Not in Lean: that E1–E4 are the Einstein–scalar equations.
-/

namespace DSS.EchoFreeLiftSol

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftAlg DSS.EchoFreeLiftGlue DSS.EchoFreeLiftX DSS.EchoFreeCone
  DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeUnif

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

end

end DSS.EchoFreeLiftSol
