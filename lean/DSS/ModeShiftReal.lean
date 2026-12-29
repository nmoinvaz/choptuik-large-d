import DSS.ModeShift
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.ContDiff.Operations

/-!
# The shift theorem at D = ∞ for real functions of (s, t) (proof/A_all_modes_shift.md §1; #1329 item 1)

`DSS/ModeShift.lean` proves the Proposition in an abstract algebra with two derivations. Here the algebra
is that of the smooth real functions of (s, t) on the whole plane, `ds` and `dt` are the partial
derivatives, and `D = c⁻¹ dt` for a smooth `c` with no zero. `curve` builds the `Curve` of
`DSS/ModeShift.lean` from a rapidity `φ` and a `c` with c_s = σ κ² c and φ_s = D² φ, so the Proposition holds
for these functions with true derivatives. The domain is the whole plane, so the equations are not
confined to the region s ≥ 0 or t < 0 of the solutions.
-/

open scoped ContDiff

namespace DSS.ModeShift.Real

noncomputable section

/-- The smooth real functions of (s, t). -/
def Smooth : Subalgebra ℝ (ℝ × ℝ → ℝ) where
  carrier := {f | ContDiff ℝ ∞ f}
  mul_mem' := by
    intro a b ha hb
    exact ContDiff.mul (show ContDiff ℝ ∞ a from ha) (show ContDiff ℝ ∞ b from hb)
  add_mem' := by
    intro a b ha hb
    exact ContDiff.add (show ContDiff ℝ ∞ a from ha) (show ContDiff ℝ ∞ b from hb)
  algebraMap_mem' := fun r => show ContDiff ℝ ∞ fun _ => r from contDiff_const

theorem sm_cd (f : Smooth) : ContDiff ℝ ∞ f.1 := f.2

theorem sm_diff (f : Smooth) (q : ℝ × ℝ) : DifferentiableAt ℝ f.1 q :=
  ((sm_cd f).differentiable (by simp)) q

theorem smooth_fderiv (f : Smooth) (v : ℝ × ℝ) : ContDiff ℝ ∞ fun q => fderiv ℝ f.1 q v :=
  ((sm_cd f).fderiv_right (m := ∞) le_rfl).clm_apply contDiff_const

/-- The partial derivative along `v`. -/
def dirD (v : ℝ × ℝ) : Derivation ℝ Smooth Smooth where
  toFun f := ⟨fun q => fderiv ℝ f.1 q v, smooth_fderiv f v⟩
  map_add' f g := by
    refine Subtype.ext (funext fun q => ?_)
    show fderiv ℝ (f.1 + g.1) q v = fderiv ℝ f.1 q v + fderiv ℝ g.1 q v
    rw [fderiv_add (sm_diff f q) (sm_diff g q)]; rfl
  map_smul' r f := by
    refine Subtype.ext (funext fun q => ?_)
    show fderiv ℝ (r • f.1) q v = r * fderiv ℝ f.1 q v
    rw [fderiv_const_smul (sm_diff f q)]; rfl
  map_one_eq_zero' := by
    refine Subtype.ext (funext fun q => ?_)
    show fderiv ℝ (fun _ => (1 : ℝ)) q v = 0
    simp
  leibniz' f g := by
    refine Subtype.ext (funext fun q => ?_)
    show fderiv ℝ (fun y => f.1 y * g.1 y) q v = f.1 q * fderiv ℝ g.1 q v + g.1 q * fderiv ℝ f.1 q v
    rw [fderiv_fun_mul (sm_diff f q) (sm_diff g q)]
    simp

/-- ∂_s. -/
def ds : Derivation ℝ Smooth Smooth := dirD (1, 0)

/-- ∂_t. -/
def dt : Derivation ℝ Smooth Smooth := dirD (0, 1)

theorem fderiv_dir (f : Smooth) (v w : ℝ × ℝ) (q : ℝ × ℝ) :
    fderiv ℝ (fun y => fderiv ℝ f.1 y w) q v = fderiv ℝ (fderiv ℝ f.1) q v w := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f.1) q :=
    ((sm_cd f).fderiv_right (m := ∞) le_rfl).differentiable (by simp) q
  rw [fderiv_clm_apply hd (differentiableAt_const w)]
  simp

/-- The mixed partial derivatives agree. -/
theorem ds_dt (f : Smooth) : ds (dt f) = dt (ds f) := by
  refine Subtype.ext (funext fun q => ?_)
  show fderiv ℝ (fun y => fderiv ℝ f.1 y (0, 1)) q (1, 0) = fderiv ℝ (fun y => fderiv ℝ f.1 y (1, 0)) q (0, 1)
  rw [fderiv_dir, fderiv_dir]
  exact ((sm_cd f).contDiffAt.isSymmSndFDerivAt (by simp) _ _)

/-- D = c⁻¹ ∂_t, for a smooth `c` with no zero (`cinv` is c⁻¹). -/
def Dt (cinv : Smooth) : Derivation ℝ Smooth Smooth := cinv • dt

/-- The background of the note as smooth functions of (s, t): c has no zero (`hc`: c⁻¹ c = 1), c_s = σ κ² c
with κ = D φ, and φ_s = D² φ. The result is a `Curve`, so `shift_lin` and `err_ds` hold for it with true
partial derivatives. -/
def curve (c cinv φ : Smooth) (σ : ℝ) (hc : cinv * c = 1)
    (hcs : ds c = algebraMap ℝ Smooth σ * (Dt cinv φ) ^ 2 * c) (hφ : ds φ = Dt cinv (Dt cinv φ)) :
    Curve ℝ Smooth where
  ds := ds
  D := Dt cinv
  φ := φ
  σ := algebraMap ℝ Smooth σ
  ds_σ := Derivation.map_algebraMap _ _
  D_σ := Derivation.map_algebraMap _ _
  comm x := by
    have h1 : ds cinv = -(cinv ^ 2) * ds c := by
      have := congrArg ds hc
      rw [Derivation.leibniz, Derivation.map_one_eq_zero] at this
      simp only [smul_eq_mul] at this
      linear_combination cinv * this - (ds cinv) * hc
    have h2 : Dt cinv x = cinv * dt x := rfl
    have h3 : ds (cinv * dt x) = cinv * ds (dt x) + dt x * ds cinv := by
      rw [Derivation.leibniz]; simp
    rw [h2, h3, ds_dt, h1, hcs]
    show _ = cinv * dt (ds x) - _
    linear_combination (-(algebraMap ℝ Smooth σ * (Dt cinv φ) ^ 2 * dt x * cinv)) * hc
  heat := hφ

/-- **The Proposition for real functions** (item 1 of #1329): with `ds` and `dt` the partial derivatives, a
smooth u with u_s = D² u and a smooth a with a_s = σ (κ² a + κ D D u − D u D κ) give the smooth solution
(D D u + κ a, D a + σ κ D u) of the linearized equations. -/
theorem shift_lin_real (c cinv φ : Smooth) (σ : ℝ) (hc : cinv * c = 1)
    (hcs : ds c = algebraMap ℝ Smooth σ * (Dt cinv φ) ^ 2 * c) (hφ : ds φ = Dt cinv (Dt cinv φ))
    {u a : Smooth} (hu : ds u = Dt cinv (Dt cinv u))
    (ha : (curve c cinv φ σ hc hcs hφ).AEq u a) :
    (curve c cinv φ σ hc hcs hφ).Lin (Dt cinv (Dt cinv u) + Dt cinv φ * a)
      (Dt cinv a + algebraMap ℝ Smooth σ * Dt cinv φ * Dt cinv u) :=
  Curve.shift_lin _ hu ha

end

end DSS.ModeShift.Real
