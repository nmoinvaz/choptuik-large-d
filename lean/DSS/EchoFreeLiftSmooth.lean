import DSS.EchoFreeLiftGlue
import DSS.EchoFreeCenter

/-!
# Theorem 1, the lift to x, item 4b: smoothness (proof/FORMAL.md row 98; #1329)

* `contDiffOn_ev`: the sum of a series with `Ok ρ` is C^∞ on (−ρ, ρ).
* `solves_smooth`: fields that solve E1–E4 on an open set where x, x − c, x + c ≠ 0 are C^∞ there (bootstrap: the derivative of
  each field is a rational function of the fields, with E1–E4).

Not in Lean: that E1–E4 are the Einstein–scalar equations.
-/

namespace DSS.EchoFreeLiftSmooth

open Set Filter Topology DSS.CssConstraint DSS.EchoFreeLiftGlue DSS.EchoFreeCenter PowerSeries
open scoped ContDiff PowerSeries

noncomputable section

theorem contDiffOn_ev_nat {ρ : ℝ} : ∀ (k : ℕ) (f : ℝ⟦X⟧), Ok ρ f → ContDiffOn ℝ k (ev f) (Ioo (-ρ) ρ)
  | 0, f, hf => by
    simp only [Nat.cast_zero, contDiffOn_zero]
    intro x hx
    exact (hasDerivAt_ev hf (abs_lt.2 ⟨hx.1, hx.2⟩)).continuousAt.continuousWithinAt
  | k + 1, f, hf => by
    rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen isOpen_Ioo]
    refine ⟨fun x hx => (hasDerivAt_ev hf (abs_lt.2 ⟨hx.1, hx.2⟩)).differentiableAt.differentiableWithinAt,
      fun h => absurd h (by simp), ?_⟩
    refine (contDiffOn_ev_nat k (d⁄dX f) hf.deriv).congr fun x hx => ?_
    exact (hasDerivAt_ev hf (abs_lt.2 ⟨hx.1, hx.2⟩)).deriv

theorem contDiffOn_ev {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) : ContDiffOn ℝ ∞ (ev f) (Ioo (-ρ) ρ) :=
  contDiffOn_infty.2 fun k => contDiffOn_ev_nat k f hf

theorem contDiffAt_ev {ρ : ℝ} {f : ℝ⟦X⟧} (hf : Ok ρ f) {x : ℝ} (hx : |x| < ρ) : ContDiffAt ℝ ∞ (ev f) x :=
  (contDiffOn_ev hf).contDiffAt (isOpen_Ioo.mem_nhds (abs_lt.1 hx))

/-- **Bootstrap.** Fields that solve E1–E4 on an open set, with x, x − c, x + c ≠ 0 there, are C^∞ there. -/
theorem solves_smooth {n : ℝ} {b c p m : ℝ → ℝ} {U : Set ℝ} (hU : IsOpen U) (hs : Solves n b c p m U)
    (hx : ∀ x ∈ U, x ≠ 0 ∧ x - c x ≠ 0 ∧ x + c x ≠ 0) :
    ContDiffOn ℝ ∞ b U ∧ ContDiffOn ℝ ∞ c U ∧ ContDiffOn ℝ ∞ p U ∧ ContDiffOn ℝ ∞ m U := by
  have hder : ∀ x ∈ U, HasDerivAt b (Gb n x (b x) (p x) (m x)) x ∧ HasDerivAt c (Gc n x (b x) (c x)) x ∧
      HasDerivAt p (Gp n x (b x) (c x) (p x) (m x)) x ∧ HasDerivAt m (Gm n x (b x) (c x) (p x) (m x)) x := by
    intro x hxU
    obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, -⟩ := hs x hxU
    obtain ⟨e1, e2, e3, e4⟩ := eqs_solve h5 (hx x hxU).1 (hx x hxU).2.1 (hx x hxU).2.2
    subst e1 e2 e3 e4
    exact ⟨h1, h2, h3, h4⟩
  have key : ∀ k : ℕ, ContDiffOn ℝ k b U ∧ ContDiffOn ℝ k c U ∧ ContDiffOn ℝ k p U ∧ ContDiffOn ℝ k m U := by
    intro k
    induction k with
    | zero =>
      simp only [Nat.cast_zero, contDiffOn_zero]
      refine ⟨?_, ?_, ?_, ?_⟩ <;> intro x hxU
      · exact (hder x hxU).1.continuousAt.continuousWithinAt
      · exact (hder x hxU).2.1.continuousAt.continuousWithinAt
      · exact (hder x hxU).2.2.1.continuousAt.continuousWithinAt
      · exact (hder x hxU).2.2.2.continuousAt.continuousWithinAt
    | succ k ih =>
      obtain ⟨ihb, ihc, ihp, ihm⟩ := ih
      have hx0 : ∀ x ∈ U, x ≠ 0 := fun x hxU => (hx x hxU).1
      have hx1 : ∀ x ∈ U, x - c x ≠ 0 := fun x hxU => (hx x hxU).2.1
      have hx2 : ∀ x ∈ U, x + c x ≠ 0 := fun x hxU => (hx x hxU).2.2
      have hid : ContDiffOn ℝ k (fun x : ℝ => x) U := contDiffOn_id
      refine ⟨?_, ?_, ?_, ?_⟩
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).1.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gb n x (b x) (p x) (m x)) ?_ fun x hxU => (hder x hxU).1.deriv
        unfold Gb
        exact ((ihb.mul ((ihp.pow 2).add (ihm.pow 2))).sub ((contDiffOn_const.mul ihb).mul (ihb.sub contDiffOn_const))).div
          hid hx0
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).2.1.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gc n x (b x) (c x)) ?_ fun x hxU => (hder x hxU).2.1.deriv
        unfold Gc
        exact ((contDiffOn_const.mul ihc).mul (ihb.sub contDiffOn_const)).div hid hx0
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).2.2.1.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gp n x (b x) (c x) (p x) (m x)) ?_ fun x hxU => (hder x hxU).2.2.1.deriv
        unfold Gp
        exact ((((contDiffOn_const.mul ihc).mul (ihb.sub contDiffOn_const)).mul ihp).sub (ihc.mul ihp)
          |>.add ((contDiffOn_const.mul ihc).mul (ihp.add ihm))).div (hid.mul (hid.sub ihc))
          fun x hxU => mul_ne_zero (hx0 x hxU) (hx1 x hxU)
      · rw [Nat.cast_succ, contDiffOn_succ_iff_deriv_of_isOpen hU]
        refine ⟨fun x hxU => (hder x hxU).2.2.2.differentiableAt.differentiableWithinAt, fun h => absurd h (by simp), ?_⟩
        refine ContDiffOn.congr (f := fun x => Gm n x (b x) (c x) (p x) (m x)) ?_ fun x hxU => (hder x hxU).2.2.2.deriv
        unfold Gm
        exact (((((contDiffOn_const.mul ihc).mul (ihb.sub contDiffOn_const)).neg.mul ihm).add
          (ihc.mul ihm)).sub ((contDiffOn_const.mul ihc).mul (ihp.add ihm))).div (hid.mul (hid.add ihc))
          fun x hxU => mul_ne_zero (hx0 x hxU) (hx2 x hxU)
  exact ⟨contDiffOn_infty.2 fun k => (key k).1, contDiffOn_infty.2 fun k => (key k).2.1,
    contDiffOn_infty.2 fun k => (key k).2.2.1, contDiffOn_infty.2 fun k => (key k).2.2.2⟩

end

end DSS.EchoFreeLiftSmooth
