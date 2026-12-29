import DSS.ModeShiftODE
import Mathlib.Analysis.SpecialFunctions.Pow.Complex

/-!
# The two ordinary differential equations at s = 0 on smooth functions of τ (#1329, second piece, item 1)

At s = 0 the map of the Proposition is (f, a) ↦ (α f′ + κ₀ a, α a′ + σ κ₀ f) with α = a(0, τ), a unit,
and κ₀ = α φ₀′ (φ₀ = φ(0, τ)). With k = φ₀′ it is α (f′ + k a, a′ + σ k f): a 2 × 2 system whose matrix k N has
N² = σ, so it is solved in the coordinates f ± a/s (s² = σ) by two scalar equations y′ = ∓ s k y + r.
-/

namespace DSS.ModeShift.Series

noncomputable section

open Derivation
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

local notation "𝐂" => algebraMap ℂ smoothFns

theorem dC (c : ℂ) (y : smoothFns) : smoothD (𝐂 c * y) = 𝐂 c * smoothD y := by
  rw [Derivation.leibniz, Derivation.map_algebraMap]; simp [smul_eq_mul]

/-- The pair equations at s = 0, on smooth functions: has a solution for every right side (σ ≠ 0, α a unit).
This is `L0_onto` of the note's "Onto", step 1, before the choice of the power. -/
theorem pair_solve {σ : ℂ} (hσ : σ ≠ 0) (α k : smoothFns) (hα : IsUnit α) (p g : smoothFns) :
    ∃ f a : smoothFns, α * smoothD f + α * k * a = p ∧ α * smoothD a + 𝐂 σ * (α * k) * f = g := by
  obtain ⟨s, hs⟩ : ∃ s : ℂ, s ^ 2 = σ := ⟨σ ^ ((2 : ℕ) : ℂ)⁻¹, Complex.cpow_nat_inv_pow σ two_ne_zero⟩
  have hs0 : s ≠ 0 := fun h => hσ (by rw [← hs, h]; norm_num)
  obtain ⟨ι, hι⟩ := hα.exists_right_inv
  obtain ⟨up, hup⟩ := ode1 (-(𝐂 s * k)) (ι * (p + 𝐂 s⁻¹ * g))
  obtain ⟨um, hum⟩ := ode1 (𝐂 s * k) (ι * (p - 𝐂 s⁻¹ * g))
  have hss : 𝐂 s * 𝐂 s⁻¹ = 1 := by rw [← map_mul, mul_inv_cancel₀ hs0, map_one]
  have hσs : 𝐂 σ = 𝐂 s * 𝐂 s := by rw [← map_mul, ← hs]; ring_nf
  have h2 : 𝐂 (2 : ℂ)⁻¹ * 2 = 1 := by
    rw [show (2 : smoothFns) = 𝐂 (2 : ℂ) from (map_ofNat 𝐂 2).symm, ← map_mul]; norm_num
  refine ⟨𝐂 (2 : ℂ)⁻¹ * (up + um), 𝐂 (2 : ℂ)⁻¹ * (𝐂 s * (up - um)), ?_, ?_⟩
  · rw [dC, map_add, hup, hum]
    linear_combination p * hι + p * α * ι * h2
  · rw [dC, dC, map_sub, hup, hum, hσs]
    linear_combination g * (𝐂 s * 𝐂 s⁻¹) * hι + g * hss + g * α * ι * (𝐂 s * 𝐂 s⁻¹) * h2

/-- exp (−s φ₀) and exp (s φ₀): the components of a constant vector of the frame. -/
def Em (s : ℂ) (φ : smoothFns) : smoothFns := sexp (-(𝐂 s * φ))

def Ep (s : ℂ) (φ : smoothFns) : smoothFns := sexp (𝐂 s * φ)

theorem d_Em (s : ℂ) (φ : smoothFns) : smoothD (Em s φ) = -(𝐂 s * smoothD φ) * Em s φ := by
  rw [Em, smoothD_sexp, map_neg, dC]

theorem d_Ep (s : ℂ) (φ : smoothFns) : smoothD (Ep s φ) = 𝐂 s * smoothD φ * Ep s φ := by
  rw [Ep, smoothD_sexp, dC]

theorem Ep_Em (s : ℂ) (φ : smoothFns) : Ep s φ * Em s φ = 1 := sexp_mul_neg _

/-- The vector of the kernel of the pair equations with constants A, B. -/
def psi (s : ℂ) (φ : smoothFns) (A B : ℂ) : smoothFns × smoothFns :=
  (𝐂 2⁻¹ * (𝐂 A * Em s φ + 𝐂 B * Ep s φ), 𝐂 2⁻¹ * (𝐂 s * (𝐂 A * Em s φ - 𝐂 B * Ep s φ)))

/-- The pair equations (f, a) ↦ (α f′ + α k a, α a′ + σ α k f) vanish. -/
def KerP (σ : ℂ) (α k : smoothFns) (v : smoothFns × smoothFns) : Prop :=
  α * smoothD v.1 + α * k * v.2 = 0 ∧ α * smoothD v.2 + 𝐂 σ * (α * k) * v.1 = 0

theorem psi_ker {s σ : ℂ} (hs : s * s = σ) (α φ : smoothFns) (A B : ℂ) :
    KerP σ α (smoothD φ) (psi s φ A B) := by
  have hσ : 𝐂 σ = 𝐂 s * 𝐂 s := by rw [← map_mul, hs]
  constructor
  · simp only [psi, dC, map_sub, map_add, Derivation.leibniz, d_Em, d_Ep, Derivation.map_algebraMap, smul_eq_mul,
      smul_zero, add_zero]
    ring
  · simp only [psi, dC, map_sub, map_add, Derivation.leibniz, d_Em, d_Ep, Derivation.map_algebraMap, smul_eq_mul,
      smul_zero, add_zero, hσ]
    ring

theorem ker_psi {s σ : ℂ} (hs : s * s = σ) (hs0 : s ≠ 0) {α : smoothFns} (hα : IsUnit α) (φ : smoothFns)
    {v : smoothFns × smoothFns} (hv : KerP σ α (smoothD φ) v) : ∃ A B : ℂ, v = psi s φ A B := by
  obtain ⟨ι, hι⟩ := hα.exists_right_inv
  obtain ⟨f, a⟩ := v
  obtain ⟨h1, h2⟩ := hv
  simp only at h1 h2
  have e1 : smoothD f = -(smoothD φ * a) := by
    linear_combination ι * h1 - (smoothD f + smoothD φ * a) * hι
  have hσ : 𝐂 σ = 𝐂 s * 𝐂 s := by rw [← map_mul, hs]
  have e2 : smoothD a = -(𝐂 s * 𝐂 s * (smoothD φ * f)) := by
    rw [hσ] at h2
    linear_combination ι * h2 - (smoothD a + 𝐂 s * 𝐂 s * (smoothD φ * f)) * hι
  have hss : 𝐂 s * 𝐂 s⁻¹ = 1 := by rw [← map_mul, mul_inv_cancel₀ hs0, map_one]
  have h2' : 𝐂 (2 : ℂ)⁻¹ * 2 = 1 := by
    rw [show (2 : smoothFns) = 𝐂 (2 : ℂ) from (map_ofNat 𝐂 2).symm, ← map_mul]; norm_num
  obtain ⟨A, hA⟩ := ode_hom (-(𝐂 s * φ)) (f + 𝐂 s⁻¹ * a) (by
    rw [map_neg, dC, map_add, dC, e1, e2]
    linear_combination (smoothD φ * a - 𝐂 s * smoothD φ * f) * hss)
  obtain ⟨B, hB⟩ := ode_hom (𝐂 s * φ) (f - 𝐂 s⁻¹ * a) (by
    rw [dC, map_sub, dC, e1, e2]
    linear_combination (smoothD φ * a + 𝐂 s * smoothD φ * f) * hss)
  refine ⟨A, B, ?_⟩
  have hA' : f + 𝐂 s⁻¹ * a = 𝐂 A * Em s φ := by rw [hA, Algebra.smul_def]; rfl
  have hB' : f - 𝐂 s⁻¹ * a = 𝐂 B * Ep s φ := by rw [hB, Algebra.smul_def]; rfl
  refine Prod.ext ?_ ?_
  · show f = 𝐂 2⁻¹ * (𝐂 A * Em s φ + 𝐂 B * Ep s φ)
    rw [← hA', ← hB']
    linear_combination (-f) * h2'
  · show a = 𝐂 2⁻¹ * (𝐂 s * (𝐂 A * Em s φ - 𝐂 B * Ep s φ))
    rw [← hA', ← hB']
    linear_combination (-a) * hss - a * (𝐂 s * 𝐂 s⁻¹) * h2'

theorem psi1_apply (s : ℂ) (φ : smoothFns) (A B : ℂ) (τ : ℝ) :
    (psi s φ A B).1.1 τ = 2⁻¹ * (A * Complex.exp (-(s * φ.1 τ)) + B * Complex.exp (s * φ.1 τ)) := rfl

theorem psi2_apply (s : ℂ) (φ : smoothFns) (A B : ℂ) (τ : ℝ) :
    (psi s φ A B).2.1 τ = 2⁻¹ * (s * (A * Complex.exp (-(s * φ.1 τ)) - B * Complex.exp (s * φ.1 τ))) := rfl

theorem psi_inj {s : ℂ} (hs0 : s ≠ 0) (φ : smoothFns) {A B A' B' : ℂ} (h : psi s φ A B = psi s φ A' B') :
    A = A' ∧ B = B' := by
  have h1 := congrFun (congrArg Subtype.val (congrArg Prod.fst h)) 0
  have h2 := congrFun (congrArg Subtype.val (congrArg Prod.snd h)) 0
  rw [psi1_apply, psi1_apply] at h1
  rw [psi2_apply, psi2_apply] at h2
  have hx : Complex.exp (-(s * φ.1 0)) ≠ 0 := Complex.exp_ne_zero _
  have hy : Complex.exp (s * φ.1 0) ≠ 0 := Complex.exp_ne_zero _
  set x := Complex.exp (-(s * φ.1 0))
  set y := Complex.exp (s * φ.1 0)
  have e1 : A * x + B * y = A' * x + B' * y := by
    linear_combination 2 * h1
  have e2 : A * x - B * y = A' * x - B' * y := by
    have hh : s * (A * x - B * y) = s * (A' * x - B' * y) := by linear_combination 2 * h2
    exact mul_left_cancel₀ hs0 hh
  have ex : (A - A') * x = 0 := by linear_combination (e1 + e2) / 2
  have ey : (B - B') * y = 0 := by linear_combination (e1 - e2) / 2
  exact ⟨sub_eq_zero.1 ((mul_eq_zero.1 ex).resolve_right hx), sub_eq_zero.1 ((mul_eq_zero.1 ey).resolve_right hy)⟩

end

end DSS.ModeShift.Series
