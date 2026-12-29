import DSS.ModeShiftODE0

/-!
# A smooth background and the theorems of the note without a named hypothesis (#1329, second piece, item 2)

`smoothBack` is a background over `smoothBase h` with φ = 0 (*trivial*: κ = 0, so there is no coupling between f and
a, and the constant vectors of the frame are the constant pairs) and a = e^{−τ} p(τ) with p smooth, nowhere zero
and of period h. It makes the periodicity of the coefficients concrete (S_a: ℓ T a = a is T p = p) and shows that
`Back` is not empty. A background with φ ≠ 0 needs the recursion of φ and a in z, which is not built here.
`ode0` holds for every background over `smoothBase h`, this one included, so the three final theorems follow with
no named hypothesis.
-/

namespace DSS.ModeShift.Series

noncomputable section

open Derivation PowerSeries
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

/-- A series with only the constant term x. -/
theorem ds_C (B : Base ℂ smoothFns) (x : smoothFns) : ds B (PowerSeries.C x) = 0 := by
  ext n
  rw [coeff_ds]; simp [coeff_C]

theorem Sr_C (B : Base ℂ smoothFns) (x : smoothFns) : Sr B (PowerSeries.C x) = PowerSeries.C (B.T x) := by
  ext n
  rw [coeff_Sr]; simp only [coeff_C]; split_ifs <;> simp

/-- The background with φ = 0 and a = e^{−τ} p, p a unit of period h. -/
def smoothBack (h : ℝ) (p : smoothFns) (hp : IsUnit p) (hT : shiftτ h p = p) (σ ε : ℂ) (hε : ε * ε = 1) :
    Back (smoothBase h) where
  a := PowerSeries.C (expNeg * p)
  φ := 0
  σ := σ
  ε := ε
  a_unit := (isUnit_iff_exists_inv.2 ⟨expPos, Subtype.ext (funext fun τ => by
      show Complex.exp (-(τ : ℂ)) * Complex.exp (τ : ℂ) = 1
      rw [← Complex.exp_add]; simp)⟩ : IsUnit expNeg).mul hp |>.map (PowerSeries.C)
  ε_sq := hε
  heat := by simp
  ds_a := by rw [ds_C]; simp
  S_a := by
    rw [Sr_C]
    show Complex.exp h • PowerSeries.C ((smoothBase h).T (expNeg * p)) = PowerSeries.C (expNeg * p)
    have h0 : Complex.exp h • (smoothBase h).T (expNeg * p) = expNeg * p := by
      rw [map_mul, show (smoothBase h).T p = p from hT, ← smul_mul_assoc]
      exact congrArg (· * p) (smoothBase h).T_e
    refine PowerSeries.ext fun n => ?_
    simp only [coeff_smul, coeff_C]
    split_ifs
    · exact h0
    · simp
  S_φ := by simp

namespace Back

variable {h : ℝ} (b : Back (smoothBase h))

/-- **Onto** (item 5) on smooth functions of τ: no named hypothesis, only σ ≠ 0 and the exclusions
ν ≠ 1 (λ ≢ 2 + iω), ν ≠ ε ℓ (λ ≢ 1) and ν ≠ ℓ (the other root of the half echo, when ε = −1). -/
theorem smooth_onto (hσ : b.σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ b.ε * Complex.exp h)
    (k : ℕ) (p g : (smoothFns)⟦X⟧) (hy : ((b.frame.SY - ν • 1) ^ k) (p, g) = 0) (hL : b.frame.C.Lin p g)
    (hg : b.frame.ev g = 0) :
    ∃ u a : (smoothFns)⟦X⟧, ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0 ∧
      b.frame.C.ds u = b.frame.C.D (b.frame.C.D u) ∧ b.frame.C.AEq u a ∧
      (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0 ∧
      b.frame.ev (b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u) = 0 ∧
      b.frame.C.D (b.frame.C.D u) + b.frame.C.κ * a = p ∧
      b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u = g :=
  b.series_onto (b.ode0 hσ h1 h2) h0 h2 k p g hy hL hg

/-- **One to one** (item 4) on smooth functions of τ. -/
theorem smooth_inj (hσ : b.σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ b.ε * Complex.exp h)
    (k : ℕ) {u a : (smoothFns)⟦X⟧} (hu : ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : b.frame.C.ds u = b.frame.C.D (b.frame.C.D u)) (hA : b.frame.C.AEq u a)
    (ha : (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0)
    (h00 : b.frame.Lop (b.frame.C.D u, a) = 0) : u = 0 ∧ a = 0 :=
  b.series_inj (b.ode0 hσ h1 h2) h0 h2 k hu hds hA ha h00

/-- **Multiplicity** (item 6) on smooth functions of τ. -/
theorem smooth_multiplicity (hσ : b.σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h)
    (h2 : ν ≠ b.ε * Complex.exp h) (k : ℕ) : Nonempty (b.frame.Uk ν k ≃ₗ[ℂ] b.frame.Wk ν k) :=
  b.series_multiplicity (b.ode0 hσ h1 h2) h0 h2 k

end Back

/-- The background `smoothBack` with p = 1, ε = 1: the smooth base carries a background, and the multiplicity
theorem holds on it with nothing assumed but σ ≠ 0 and ν ∉ {1, ℓ}. -/
theorem smoothBack_multiplicity (h : ℝ) {σ ν : ℂ} (hσ : σ ≠ 0) (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h) (k : ℕ) :
    Nonempty ((smoothBack h 1 isUnit_one (map_one _) σ 1 (one_mul 1)).frame.Uk ν k ≃ₗ[ℂ]
      (smoothBack h 1 isUnit_one (map_one _) σ 1 (one_mul 1)).frame.Wk ν k) :=
  (smoothBack h 1 isUnit_one (map_one _) σ 1 (one_mul 1)).smooth_multiplicity hσ h0 h1 (by simpa [smoothBack] using h1) k

end

end DSS.ModeShift.Series
