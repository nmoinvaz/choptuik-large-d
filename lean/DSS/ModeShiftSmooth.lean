import DSS.ModeShiftSeries
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.MeanValue

/-!
# Smooth functions of τ as the base of the series frame (#1329 item 5)

`DSS/ModeShiftSeries.lean` builds the frame over any `Base`. Here is one: the smooth functions ℝ → ℂ of τ = ln(−t)
with ∂_τ, the shift of τ by `h` (half an echo) and e = e^{−τ}, whose factor under the shift is ℓ = e^h. It shows
that the hypotheses of `Base` hold for the functions the note uses. Periodicity in τ is not part of the base: it
enters through the conditions of `ODE0`.
-/

namespace DSS.ModeShift.Series

noncomputable section

open Derivation
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

/-- The smooth functions of τ. -/
def smoothFns : Subalgebra ℂ (ℝ → ℂ) where
  carrier := {f | ContDiff ℝ ∞ f}
  mul_mem' := fun {a b} (ha : ContDiff ℝ ∞ a) (hb : ContDiff ℝ ∞ b) => ha.mul hb
  add_mem' := fun {a b} (ha : ContDiff ℝ ∞ a) (hb : ContDiff ℝ ∞ b) => ha.add hb
  algebraMap_mem' := fun c => (contDiff_const : ContDiff ℝ ∞ fun _ : ℝ => c)
  zero_mem' := (contDiff_const : ContDiff ℝ ∞ fun _ : ℝ => (0 : ℂ))
  one_mem' := (contDiff_const : ContDiff ℝ ∞ fun _ : ℝ => (1 : ℂ))

theorem sm (f : smoothFns) : ContDiff ℝ ∞ f.1 := f.2

theorem sm_deriv (f : smoothFns) : ContDiff ℝ ∞ (deriv f.1) := (contDiff_infty_iff_deriv.1 (sm f)).2

theorem sm_dat (f : smoothFns) (x : ℝ) : DifferentiableAt ℝ f.1 x := (contDiff_infty_iff_deriv.1 (sm f)).1 x

/-- ∂_τ on smooth functions. -/
def smoothD : Derivation ℂ smoothFns smoothFns where
  toFun f := ⟨deriv f.1, sm_deriv f⟩
  map_add' f g := Subtype.ext (funext fun x => deriv_add (sm_dat f x) (sm_dat g x))
  map_smul' c f := Subtype.ext (funext fun x => deriv_const_smul c (sm_dat f x))
  map_one_eq_zero' := Subtype.ext (funext fun x => deriv_const x 1)
  leibniz' f g := Subtype.ext (funext fun x => by
    have := deriv_mul (sm_dat f x) (sm_dat g x)
    show deriv (f * g).1 x = f.1 x * deriv g.1 x + g.1 x * deriv f.1 x
    rw [show (f * g).1 = f.1 * g.1 from rfl, this]
    ring)

/-- The shift of τ by `h`. -/
def shiftτ (h : ℝ) : smoothFns →ₐ[ℂ] smoothFns where
  toFun f := ⟨fun τ => f.1 (τ + h), (sm f).comp (contDiff_id.add contDiff_const)⟩
  map_one' := rfl
  map_mul' _ _ := rfl
  map_zero' := rfl
  map_add' _ _ := rfl
  commutes' _ := rfl

/-- e^{−τ}. -/
def expNeg : smoothFns :=
  ⟨fun τ => Complex.exp (-(τ : ℂ)),
    show ContDiff ℝ ∞ fun τ : ℝ => Complex.exp (-(τ : ℂ)) from
      Complex.contDiff_exp.comp (contDiff_neg.comp Complex.ofRealCLM.contDiff)⟩

/-- e^{τ}. -/
def expPos : smoothFns :=
  ⟨fun τ => Complex.exp (τ : ℂ),
    show ContDiff ℝ ∞ fun τ : ℝ => Complex.exp (τ : ℂ) from Complex.contDiff_exp.comp Complex.ofRealCLM.contDiff⟩

/-- The base of the series frame made of smooth functions of τ, with the shift by `h` and ℓ = e^h. -/
def smoothBase (h : ℝ) : Base ℂ smoothFns where
  d := smoothD
  T := shiftτ h
  e := expNeg
  ℓ := Complex.exp h
  ℓ_ne := Complex.exp_ne_zero _
  e_unit := isUnit_iff_exists_inv.2 ⟨expPos, Subtype.ext (funext fun τ => by
    show Complex.exp (-(τ : ℂ)) * Complex.exp (τ : ℂ) = 1
    rw [← Complex.exp_add]; simp)⟩
  d_e := Subtype.ext (funext fun τ => by
    show deriv (fun τ : ℝ => Complex.exp (-(τ : ℂ))) τ = -Complex.exp (-(τ : ℂ))
    have : HasDerivAt (fun τ : ℝ => Complex.exp (-(τ : ℂ))) (Complex.exp (-(τ : ℂ)) * (-1)) τ :=
      ((hasDerivAt_id τ).ofReal_comp.neg).cexp
    rw [this.deriv]; ring)
  T_e := Subtype.ext (funext fun τ => by
    show Complex.exp h * Complex.exp (-((τ + h : ℝ) : ℂ)) = Complex.exp (-(τ : ℂ))
    rw [← Complex.exp_add]; congr 1; push_cast; ring)
  d_T f := Subtype.ext (funext fun τ => by
    show deriv (fun y => f.1 (y + h)) τ = deriv f.1 (τ + h)
    exact deriv_comp_add_const (f := f.1) (a := h) (x := τ))
  const f hf := Subtype.ext (funext fun τ => by
    show f.1 (τ + h) = f.1 τ
    exact is_const_of_deriv_eq_zero (fun x => sm_dat f x) (fun x => congrFun (congrArg Subtype.val hf) x) _ _)

end

end DSS.ModeShift.Series
