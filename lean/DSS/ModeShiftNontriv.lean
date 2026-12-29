import DSS.ModeShiftSmoothBack
import DSS.ModeShiftBack
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-!
# The shift theorem on a background with φ ≠ 0 (#1329, third piece)

`DSS/ModeShiftBack.lean` builds, over any `Base`, the one background with given data at s = 0. Here the base is the
smooth functions of τ. For every smooth φ₀ with φ₀(τ + h) = ε φ₀(τ) and every unit a₀ = e^{−τ} p, p smooth, nowhere
zero, of period h (the free choice of c at s = 0, a₀ = −e^{−τ}/c(0, τ)) there is a background `dataBack` over
`smoothBase h` with φ = φ₀ and a = a₀ at z = 0, and it is the only one (`dataBack_unique`). So the series form of the
theorem (`smooth_onto`, `smooth_inj`, `smooth_multiplicity`, valid for every background over the smooth base)
holds for these backgrounds. `cosBack` is one with all hypotheses discharged: φ₀ = cos(2πτ/T), h = T/2, ε = −1,
a₀ = e^{−τ}, and its three theorems carry only σ ≠ 0 and ν ∉ {1, ℓ, −ℓ}, ℓ = e^{T/2}.

What this does not give. The series in z are formal and may diverge: the data at s = 0 of a real solution are special,
and for φ₀ = cos(2πτ/T) there is no reason that the series has a positive radius or that it is a solution of the
nonlinear problem with a regular center. Regularity at the center (r = 0) is not used anywhere: φ₀ and a₀ are free
apart from the periodicity. The statements are therefore about the formal power series in z of the linear problem on a
formal background, not about a solution of the field equations.
-/

namespace DSS.ModeShift.Series

noncomputable section

open Derivation PowerSeries
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

theorem expNeg_mul_unit {p : smoothFns} (hp : IsUnit p) : IsUnit (expNeg * p) :=
  (smoothBase 0).e_unit.mul hp

theorem expNeg_mul_period (h : ℝ) {p : smoothFns} (hT : shiftτ h p = p) :
    (smoothBase h).ℓ • (smoothBase h).T (expNeg * p) = expNeg * p := by
  rw [map_mul, show (smoothBase h).T p = p from hT, ← smul_mul_assoc]
  exact congrArg (· * p) (smoothBase h).T_e

/-- The background over `smoothBase h` with φ(0, τ) = φ₀ and a(0, τ) = e^{−τ} p, from the existence theorem. -/
def dataBack (h : ℝ) (σ ε : ℂ) (hε : ε * ε = 1) (φ₀ : smoothFns) (hφ : shiftτ h φ₀ = ε • φ₀) (p : smoothFns)
    (hp : IsUnit p) (hT : shiftτ h p = p) : Back (smoothBase h) :=
  Classical.choose (Back.exists_of_data (smoothBase h) (σ := σ) hε (expNeg_mul_unit hp) hφ (expNeg_mul_period h hT))

section Data

variable {h : ℝ} {σ ε : ℂ} {hε : ε * ε = 1} {φ₀ : smoothFns} {hφ : shiftτ h φ₀ = ε • φ₀} {p : smoothFns}
  {hp : IsUnit p} {hT : shiftτ h p = p}

theorem dataBack_spec : (dataBack h σ ε hε φ₀ hφ p hp hT).σ = σ ∧ (dataBack h σ ε hε φ₀ hφ p hp hT).ε = ε ∧
    coeff 0 (dataBack h σ ε hε φ₀ hφ p hp hT).φ = φ₀ ∧
    coeff 0 (dataBack h σ ε hε φ₀ hφ p hp hT).a = expNeg * p :=
  Classical.choose_spec
    (Back.exists_of_data (smoothBase h) (σ := σ) hε (expNeg_mul_unit hp) hφ (expNeg_mul_period h hT))

/-- **Uniqueness.** Every background over `smoothBase h` with these data is `dataBack`. -/
theorem dataBack_unique (b : Back (smoothBase h)) (h1 : b.σ = σ) (h2 : b.ε = ε) (h3 : coeff 0 b.φ = φ₀)
    (h4 : coeff 0 b.a = expNeg * p) : b = dataBack h σ ε hε φ₀ hφ p hp hT := by
  obtain ⟨s1, s2, s3, s4⟩ := dataBack_spec (h := h) (σ := σ) (ε := ε) (hε := hε) (φ₀ := φ₀) (hφ := hφ) (p := p)
    (hp := hp) (hT := hT)
  exact Back.unique_of_data b _ (h1.trans s1.symm) (h2.trans s2.symm) (h3.trans s3.symm) (h4.trans s4.symm)

/-- **Existence and uniqueness** over the smooth base. -/
theorem smooth_existsUnique (h : ℝ) (σ ε : ℂ) (hε : ε * ε = 1) (φ₀ : smoothFns) (hφ : shiftτ h φ₀ = ε • φ₀)
    (p : smoothFns) (hp : IsUnit p) (hT : shiftτ h p = p) :
    ∃! b : Back (smoothBase h), b.σ = σ ∧ b.ε = ε ∧ coeff 0 b.φ = φ₀ ∧ coeff 0 b.a = expNeg * p :=
  Back.existsUnique_of_data (smoothBase h) hε (expNeg_mul_unit hp) hφ (expNeg_mul_period h hT)

end Data

/-- **Multiplicity on a background with data φ₀** (φ₀ ≠ 0 allowed): for σ ≠ 0 and ν ∉ {1, ℓ, εℓ}. -/
theorem dataBack_multiplicity (h : ℝ) {σ ε : ℂ} (hε : ε * ε = 1) {φ₀ : smoothFns} (hφ : shiftτ h φ₀ = ε • φ₀)
    {p : smoothFns} (hp : IsUnit p) (hT : shiftτ h p = p) (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1)
    (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ ε * Complex.exp h) (k : ℕ) :
    Nonempty ((dataBack h σ ε hε φ₀ hφ p hp hT).frame.Uk ν k ≃ₗ[ℂ]
      (dataBack h σ ε hε φ₀ hφ p hp hT).frame.Wk ν k) := by
  have hs := dataBack_spec (h := h) (σ := σ) (ε := ε) (hε := hε) (φ₀ := φ₀) (hφ := hφ) (p := p) (hp := hp)
    (hT := hT)
  exact Back.smooth_multiplicity _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; exact h2) k

/-- cos(2πτ/T). -/
def cosτ (T : ℝ) : smoothFns :=
  ⟨fun τ => ((Real.cos (2 * Real.pi / T * τ) : ℝ) : ℂ),
    show ContDiff ℝ ∞ fun τ : ℝ => ((Real.cos (2 * Real.pi / T * τ) : ℝ) : ℂ) from
      Complex.ofRealCLM.contDiff.comp (Real.contDiff_cos.comp (contDiff_const.mul contDiff_id))⟩

/-- The half period flips the sign: cos(2π(τ + T/2)/T) = −cos(2πτ/T). -/
theorem cosτ_shift {T : ℝ} (hT : T ≠ 0) : shiftτ (T / 2) (cosτ T) = (-1 : ℂ) • cosτ T := by
  refine Subtype.ext (funext fun τ => ?_)
  show ((Real.cos (2 * Real.pi / T * (τ + T / 2)) : ℝ) : ℂ) = (-1 : ℂ) * ((Real.cos (2 * Real.pi / T * τ) : ℝ) : ℂ)
  have : 2 * Real.pi / T * (τ + T / 2) = 2 * Real.pi / T * τ + Real.pi := by field_simp
  rw [this, Real.cos_add_pi]
  push_cast
  ring

theorem cosτ_ne_zero (T : ℝ) : cosτ T ≠ 0 := fun h0 => by
  have := congrFun (congrArg Subtype.val h0) 0
  simp [cosτ] at this

/-- The background with φ₀ = cos(2πτ/T), h = T/2, ε = −1 and a₀ = e^{−τ}. -/
def cosBack (T : ℝ) (hT : T ≠ 0) (σ : ℂ) : Back (smoothBase (T / 2)) :=
  dataBack (T / 2) σ (-1) (by norm_num) (cosτ T) (cosτ_shift hT) 1 isUnit_one (map_one _)

theorem cosBack_spec (T : ℝ) (hT : T ≠ 0) (σ : ℂ) :
    (cosBack T hT σ).σ = σ ∧ (cosBack T hT σ).ε = -1 ∧ coeff 0 (cosBack T hT σ).φ = cosτ T ∧
      coeff 0 (cosBack T hT σ).a = expNeg * 1 :=
  dataBack_spec

/-- The background is not the trivial one: φ ≠ 0. -/
theorem cosBack_φ_ne (T : ℝ) (hT : T ≠ 0) (σ : ℂ) : (cosBack T hT σ).φ ≠ 0 := fun h0 => by
  have := (cosBack_spec T hT σ).2.2.1
  rw [h0, map_zero] at this
  exact cosτ_ne_zero T this.symm

/-- **Onto** on the background of cos(2πτ/T): nothing assumed but σ ≠ 0 and ν ∉ {1, ℓ, −ℓ}, ℓ = e^{T/2}. -/
theorem cosBack_onto (T : ℝ) (hT : T ≠ 0) {σ : ℂ} (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1)
    (h1 : ν ≠ Complex.exp (T / 2 : ℝ)) (h2 : ν ≠ -Complex.exp (T / 2 : ℝ)) (k : ℕ) (p g : (smoothFns)⟦X⟧)
    (hy : (((cosBack T hT σ).frame.SY - ν • 1) ^ k) (p, g) = 0) (hL : (cosBack T hT σ).frame.C.Lin p g)
    (hg : (cosBack T hT σ).frame.ev g = 0) :
    ∃ u a : (smoothFns)⟦X⟧, (((cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^ k) u = 0 ∧
      (cosBack T hT σ).frame.C.ds u = (cosBack T hT σ).frame.C.D ((cosBack T hT σ).frame.C.D u) ∧
      (cosBack T hT σ).frame.C.AEq u a ∧
      ((((cosBack T hT σ).frame.ε * (cosBack T hT σ).frame.ℓ) • (cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^ k)
        a = 0 ∧
      (cosBack T hT σ).frame.ev ((cosBack T hT σ).frame.C.D a +
        (cosBack T hT σ).frame.C.σ * (cosBack T hT σ).frame.C.κ * (cosBack T hT σ).frame.C.D u) = 0 ∧
      (cosBack T hT σ).frame.C.D ((cosBack T hT σ).frame.C.D u) + (cosBack T hT σ).frame.C.κ * a = p ∧
      (cosBack T hT σ).frame.C.D a +
        (cosBack T hT σ).frame.C.σ * (cosBack T hT σ).frame.C.κ * (cosBack T hT σ).frame.C.D u = g := by
  have hs := cosBack_spec T hT σ
  exact Back.smooth_onto _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; simpa using h2) k p g hy hL hg

/-- **One to one** on the background of cos(2πτ/T). -/
theorem cosBack_inj (T : ℝ) (hT : T ≠ 0) {σ : ℂ} (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1)
    (h1 : ν ≠ Complex.exp (T / 2 : ℝ)) (h2 : ν ≠ -Complex.exp (T / 2 : ℝ)) (k : ℕ) {u a : (smoothFns)⟦X⟧}
    (hu : (((cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : (cosBack T hT σ).frame.C.ds u = (cosBack T hT σ).frame.C.D ((cosBack T hT σ).frame.C.D u))
    (hA : (cosBack T hT σ).frame.C.AEq u a)
    (ha : ((((cosBack T hT σ).frame.ε * (cosBack T hT σ).frame.ℓ) • (cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^
      k) a = 0)
    (h00 : (cosBack T hT σ).frame.Lop ((cosBack T hT σ).frame.C.D u, a) = 0) : u = 0 ∧ a = 0 := by
  have hs := cosBack_spec T hT σ
  exact Back.smooth_inj _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; simpa using h2) k hu hds hA ha h00

/-- **Multiplicity** on the background of cos(2πτ/T). -/
theorem cosBack_multiplicity (T : ℝ) (hT : T ≠ 0) {σ : ℂ} (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1)
    (h1 : ν ≠ Complex.exp (T / 2 : ℝ)) (h2 : ν ≠ -Complex.exp (T / 2 : ℝ)) (k : ℕ) :
    Nonempty ((cosBack T hT σ).frame.Uk ν k ≃ₗ[ℂ] (cosBack T hT σ).frame.Wk ν k) := by
  have hs := cosBack_spec T hT σ
  exact Back.smooth_multiplicity _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; simpa using h2) k

end

end DSS.ModeShift.Series
