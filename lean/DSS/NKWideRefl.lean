import DSS.NKWideBound

/-!
# The reflection `μ → −μ` of the columns (proof/A_all.md §3 "By the reflection only μ > 0 is needed"; nk_point.py; row 82; #1329)

`reflOdd` is `Y_{j,μ} ↦ conj Y_{j,−μ}` on `𝒜₁ × ℂ`. At a real `x` (`reflOdd x = x`) the derivative `dF` commutes with it
(`dFodd_refl`), so does `1 − X dF` if `X` does (`colV_refl`), and the column `(j, −μ)` is the reflection of the column `(j, μ)`
(`reflOdd_colY`): they have the same norm (`norm_colV_neg`).

Hypotheses (named): `X e` commutes with `reflOdd` (the program makes `X′` commute with the reflection: nk_point.py `inverse`);
the center is real.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideRefl

open DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKWide DSS.NKWideBound Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The reflection as an `ℝ`-linear continuous map. -/
noncomputable def reflR : EOdd ρ →L[ℝ] EOdd ρ :=
  LinearMap.mkContinuous
    { toFun := fun x => reflOdd x
      map_add' := fun x y => map_add reflOdd x y
      map_smul' := fun r x => by
        simp only [RingHom.id_apply]
        rw [show (r • x : EOdd ρ) = (r : ℂ) • x from (Complex.coe_smul r x).symm, map_smulₛₗ]
        simp [Complex.coe_smul] } 1 (fun x => by show ‖reflOdd x‖ ≤ 1 * ‖x‖; rw [one_mul]; exact (norm_reflOdd x).le)

theorem reflR_apply (x : EOdd ρ) : reflR x = reflOdd x := rfl

/-- **`dF` commutes with the reflection at a real point.** -/
theorem dFodd_refl (hp : ∀ e, ParityPres ρ e) {e : ℝ} {x : EOdd ρ} (hx : reflOdd x = x)
    (hd : HasFDerivAt (Fodd ρ e (hp e)) (dFodd hp e x) x) (v : EOdd ρ) :
    dFodd hp e x (reflOdd v) = reflOdd (dFodd hp e x v) := by
  set F := Fodd ρ e (hp e) with hF
  set L := dFodd hp e x with hL
  have hpath : ∀ w : EOdd ρ, HasDerivAt (fun t : ℝ => x + t • w) w 0 := fun w => by
    simpa using HasDerivAt.const_add x (HasDerivAt.smul_const (hasDerivAt_id (0 : ℝ)) w)
  have hdR : ∀ w : EOdd ρ, HasFDerivAt F (L.restrictScalars ℝ) ((fun t : ℝ => x + t • w) 0) := fun w => by
    simpa using hd.restrictScalars ℝ
  have h1 : HasDerivAt (fun t : ℝ => F (x + t • reflOdd v)) (L (reflOdd v)) 0 := by
    have := (hdR (reflOdd v)).comp_hasDerivAt (0 : ℝ) (hpath (reflOdd v))
    exact this
  have h2 : HasDerivAt (fun t : ℝ => reflOdd (F (x + t • v))) (reflOdd (L v)) 0 := by
    have h3 : HasDerivAt (fun t : ℝ => F (x + t • v)) (L v) 0 := by
      have := (hdR v).comp_hasDerivAt (0 : ℝ) (hpath v)
      exact this
    have := (reflR (ρ := ρ)).hasFDerivAt.comp_hasDerivAt (0 : ℝ) h3
    exact this
  have heq : (fun t : ℝ => F (x + t • reflOdd v)) = fun t : ℝ => reflOdd (F (x + t • v)) := by
    funext t
    rw [hF, ← Fodd_reflOdd e (hp e)]
    congr 1
    rw [map_add, hx]
    congr 1
    rw [show (t • v : EOdd ρ) = (t : ℂ) • v from (Complex.coe_smul t v).symm, map_smulₛₗ]
    simp [Complex.coe_smul]
  rw [heq] at h1
  exact h1.unique h2

/-- **The column `(j, −μ)` is the reflection of the column `(j, μ)`.** -/
theorem reflOdd_colY' (p : Idx) (hp : ¬ Even p.2) :
    reflOdd (colY (ρ := ρ) p hp) = colY (p.1, -p.2) (by simpa using hp) := by
  apply Subtype.ext
  show reflX ((colY (ρ := ρ) p hp : EOdd ρ) : XP ρ) = ((colY (ρ := ρ) (p.1, -p.2) (by simpa using hp) : EOdd ρ) : XP ρ)
  apply (thetaX ρ).injective
  rw [thetaX_reflX]
  simp only [colY, reflP, ContinuousLinearEquiv.apply_symm_apply]
  refine Prod.ext ?_ (by simp)
  show tau ρ _ = _
  refine Alg.ext_coef fun q => ?_
  rw [coef_tau]
  simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply, rf]
  by_cases h : q = (p.1, -p.2)
  · subst h; simp
  · have : p ≠ (q.1, -q.2) := fun h' => h (by rw [h']; simp)
    have h2 : (p.1, -p.2) ≠ q := fun h' => h h'.symm
    simp [this, h2]

/-- The same with any `q = (j, −μ)`. -/
theorem reflOdd_colY (p q : Idx) (hq : q = (p.1, -p.2)) (hp : ¬ Even p.2) (hq' : ¬ Even q.2) :
    reflOdd (colY (ρ := ρ) p hp) = colY q hq' := by
  subst hq
  exact reflOdd_colY' p hp

end DSS.NKWideRefl
