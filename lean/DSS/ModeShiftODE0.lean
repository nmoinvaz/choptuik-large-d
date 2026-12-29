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

theorem shift_Em (h : ℝ) (s : ℂ) (φ : smoothFns) : shiftτ h (Em s φ) = Em s (shiftτ h φ) := by
  show sexp (shiftτ h (-(𝐂 s * φ))) = sexp (-(𝐂 s * shiftτ h φ))
  rw [map_neg, map_mul, AlgHom.commutes]

theorem shift_Ep (h : ℝ) (s : ℂ) (φ : smoothFns) : shiftτ h (Ep s φ) = Ep s (shiftτ h φ) := by
  show sexp (shiftτ h (𝐂 s * φ)) = sexp (𝐂 s * shiftτ h φ)
  rw [map_mul, AlgHom.commutes]

theorem shift_psi_one (h : ℝ) (s : ℂ) (φ : smoothFns) (hφ : shiftτ h φ = φ) (ℓ ν A B : ℂ) :
    (ℓ • shiftτ h (psi s φ A B).1 - ν • (psi s φ A B).1, (1 * ℓ) • shiftτ h (psi s φ A B).2 - ν • (psi s φ A B).2) =
      psi s φ ((ℓ - ν) * A) ((ℓ - ν) * B) := by
  simp only [psi, map_mul, map_add, map_sub, AlgHom.commutes, shift_Em, shift_Ep, hφ, Algebra.smul_def, one_mul,
    map_sub]
  refine Prod.ext ?_ ?_ <;> (show _ = _; ring)

theorem shift_psi_neg (h : ℝ) (s : ℂ) (φ : smoothFns) (hφ : shiftτ h φ = -φ) (ℓ ν A B : ℂ) :
    (ℓ • shiftτ h (psi s φ A B).1 - ν • (psi s φ A B).1, ((-1) * ℓ) • shiftτ h (psi s φ A B).2 - ν • (psi s φ A B).2) =
      psi s φ (ℓ * B - ν * A) (ℓ * A - ν * B) := by
  have e1 : Em s (shiftτ h φ) = Ep s φ := by rw [hφ]; unfold Em Ep; congr 1; ring
  have e2 : Ep s (shiftτ h φ) = Em s φ := by rw [hφ]; unfold Em Ep; congr 1; ring
  simp only [psi, map_mul, map_add, map_sub, AlgHom.commutes, shift_Em, shift_Ep, e1, e2, Algebra.smul_def, map_neg,
    map_one, map_sub]
  refine Prod.ext ?_ ?_ <;> (show _ = _; ring)

/-- **The kernel under the shift** (`L0_ker`). The solutions of the pair equations are the constant vectors of the
frame, ψ(A, B). The half-echo shift maps ψ(A, B) to ℓ ψ(A, B) (ε = 1) or ℓ ψ(B, A) (ε = −1). So
(ℓ T − ν, ε ℓ T − ν) is one to one and onto on them exactly when ν ≠ ℓ and ν ≠ ε ℓ: these are the two exclusions of
the note on the power of f, λ ≢ 1 (mod iω). Needs σ = s² ≠ 0. -/
theorem pair_ker {s σ : ℂ} (hs : s * s = σ) (hs0 : s ≠ 0) {α : smoothFns} (hα : IsUnit α) (φ : smoothFns) (h : ℝ)
    {ε ℓ ν : ℂ} (hε : ε = 1 ∨ ε = -1) (hφ : shiftτ h φ = ε • φ) (h1 : ν ≠ ℓ) (h2 : ν ≠ ε * ℓ)
    (w : smoothFns × smoothFns) (hw : KerP σ α (smoothD φ) w) :
    ∃! v : smoothFns × smoothFns, KerP σ α (smoothD φ) v ∧
      (ℓ • shiftτ h v.1 - ν • v.1, (ε * ℓ) • shiftτ h v.2 - ν • v.2) = w := by
  obtain ⟨X, Y, hw'⟩ := ker_psi hs hs0 hα φ hw
  subst hw'
  rcases hε with rfl | rfl
  · rw [one_smul] at hφ
    have hc : ℓ - ν ≠ 0 := sub_ne_zero.2 (Ne.symm h1)
    refine ⟨psi s φ ((ℓ - ν)⁻¹ * X) ((ℓ - ν)⁻¹ * Y), ⟨psi_ker hs α φ _ _, ?_⟩, ?_⟩
    · rw [shift_psi_one h s φ hφ, mul_inv_cancel_left₀ hc, mul_inv_cancel_left₀ hc]
    · rintro v ⟨hk, he⟩
      obtain ⟨A, B, rfl⟩ := ker_psi hs hs0 hα φ hk
      rw [shift_psi_one h s φ hφ] at he
      obtain ⟨e1, e2⟩ := psi_inj hs0 φ he
      rw [← e1, ← e2, inv_mul_cancel_left₀ hc, inv_mul_cancel_left₀ hc]
  · rw [neg_one_smul] at hφ
    have h3 : ν ≠ -ℓ := by simpa using h2
    have hd : ν ^ 2 - ℓ ^ 2 ≠ 0 := by
      intro hd
      have : (ν - ℓ) * (ν + ℓ) = 0 := by linear_combination hd
      rcases mul_eq_zero.1 this with h | h
      · exact h1 (sub_eq_zero.1 h)
      · exact h3 (eq_neg_of_add_eq_zero_left h)
    refine ⟨psi s φ ((-ν * X - ℓ * Y) / (ν ^ 2 - ℓ ^ 2)) ((-ν * Y - ℓ * X) / (ν ^ 2 - ℓ ^ 2)),
      ⟨psi_ker hs α φ _ _, ?_⟩, ?_⟩
    · rw [shift_psi_neg h s φ hφ]
      congr 1 <;> (field_simp; ring)
    · rintro v ⟨hk, he⟩
      obtain ⟨A, B, rfl⟩ := ker_psi hs hs0 hα φ hk
      rw [shift_psi_neg h s φ hφ] at he
      obtain ⟨e1, e2⟩ := psi_inj hs0 φ he
      congr 1
      · field_simp; linear_combination (-ν) * e1 + (-ℓ) * e2
      · field_simp; linear_combination (-ℓ) * e1 + (-ν) * e2

namespace Back

variable {h : ℝ} (b : Back (smoothBase h))

/-- α = a(0, τ). -/
def alpha : smoothFns := evA (K := ℂ) b.a

/-- φ₀ = φ(0, τ). -/
def phi0 : smoothFns := PowerSeries.coeff 0 b.φ

theorem alpha_unit : IsUnit b.alpha := b.a_unit.map (evA (K := ℂ))

theorem phi0_shift : shiftτ h b.phi0 = b.ε • b.phi0 := by
  have := congrArg (PowerSeries.coeff 0) b.S_φ
  have h0 : (smoothBase h).T b.phi0 = b.ε • b.phi0 := by simpa [phi0] using this
  exact h0

theorem L0_apply (x : smoothFns × smoothFns) :
    b.frame.L0 x = (b.alpha * smoothD x.1 + b.alpha * smoothD b.phi0 * x.2,
      b.alpha * smoothD x.2 + 𝐂 b.σ * (b.alpha * smoothD b.phi0) * x.1) := by
  have hk : b.frame.κ0 = b.alpha * smoothD b.phi0 := by
    show evA (K := ℂ) (b.a * Tz (smoothBase h) b.φ) = _
    rw [map_mul]; simp [alpha, phi0, coeff_Tz]; rfl
  have hs : b.frame.ev b.frame.C.σ = 𝐂 b.σ := by
    show evA (K := ℂ) (algebraMap ℂ _ b.σ) = _
    exact AlgHom.commutes _ _
  show (b.frame.D0 x.1 + b.frame.κ0 * x.2, b.frame.D0 x.2 + b.frame.ev b.frame.C.σ * b.frame.κ0 * x.1) = _
  rw [hk, hs]; rfl

theorem SXB_apply (x : smoothFns × smoothFns) :
    b.frame.SXB x = (Complex.exp h • shiftτ h x.1, (b.ε * Complex.exp h) • shiftτ h x.2) := rfl

/-- **`ODE0` for smooth functions of τ.** The three conditions at s = 0 hold on the smooth functions, for every
background over `smoothBase h`, when σ ≠ 0 and ν ∉ {ℓ, ε ℓ} (ℓ = e^h).
- `D0_onto`: D₀ = α ∂_τ, solved by integration; no exclusion.
- `L0_onto`: the pair equations, solved by two variation-of-constants integrals; no exclusion.
- `L0_ker`: the constant vectors of the frame, one to one and onto under ν − (ℓ T, ε ℓ T): the exclusions
  λ ≢ 1 (mod iω) of the note, ν ≠ ℓ and ν ≠ ε ℓ.
The periodicity of the coefficients is `S_a` and `S_φ` of `Back`: ℓ T α = α and T φ₀ = ε φ₀. -/
theorem ode0 (hσ : b.σ ≠ 0) {ν : ℂ} (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ b.ε * Complex.exp h) : b.ODE0 ν := by
  obtain ⟨s, hs⟩ : ∃ s : ℂ, s * s = b.σ := ⟨b.σ ^ ((2 : ℕ) : ℂ)⁻¹, by
    rw [← sq]; exact Complex.cpow_nat_inv_pow _ two_ne_zero⟩
  have hs0 : s ≠ 0 := fun h0 => hσ (by rw [← hs, h0]; simp)
  have hε : b.ε = 1 ∨ b.ε = -1 := mul_self_eq_one_iff.1 b.ε_sq
  obtain ⟨ι, hι⟩ := b.alpha_unit.exists_right_inv
  refine ⟨?_, ?_, ?_⟩
  · rintro ⟨p, g⟩
    obtain ⟨f, a, e1, e2⟩ := pair_solve hσ b.alpha (smoothD b.phi0) b.alpha_unit p g
    exact ⟨(f, a), by rw [L0_apply]; exact Prod.ext e1 e2⟩
  · intro w hw
    rw [L0_apply] at hw
    obtain ⟨u, hv, hu'⟩ := pair_ker hs hs0 b.alpha_unit b.phi0 h hε b.phi0_shift h1 h2 w
      ⟨(Prod.ext_iff.1 hw).1, (Prod.ext_iff.1 hw).2⟩
    have hL : ∀ v : smoothFns × smoothFns, b.frame.L0 v = 0 ↔ KerP b.σ b.alpha (smoothD b.phi0) v := fun v => by
      rw [L0_apply, Prod.ext_iff]; simp [KerP]
    have hX : ∀ v : smoothFns × smoothFns, b.frame.SXB v - ν • v =
        (Complex.exp h • shiftτ h v.1 - ν • v.1, (b.ε * Complex.exp h) • shiftτ h v.2 - ν • v.2) := fun v => by
      rw [SXB_apply]; rfl
    exact ⟨u, ⟨(hL u).2 hv.1, by rw [hX]; exact hv.2⟩, fun v' hv' =>
      hu' v' ⟨(hL v').1 hv'.1, by rw [← hX]; exact hv'.2⟩⟩
  · intro w
    obtain ⟨y, hy⟩ := antideriv (ι * w)
    refine ⟨y, ?_⟩
    rw [D0_apply]
    show b.alpha * smoothD y = w
    rw [hy]
    linear_combination w * hι

end Back

end

end DSS.ModeShift.Series
