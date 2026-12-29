import DSS.ModeShiftODE
import DSS.ModeShiftODE0
import DSS.ModeShiftSmoothBack
import DSS.ModeShiftConv

/-!
#1329: 41 mutated statements under the proof scripts of the true ones in `DSS/ModeShiftODE.lean`, `DSS/ModeShiftODE0.lean`, `DSS/ModeShiftSmoothBack.lean`, `DSS/ModeShiftConv.lean` (the shift theorem for growing modes,
proof/A_all_modes_shift.md; proof/FORMAL.md rows 150 on).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanshift_2.lean     -- exit 1, with 52 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in
each statement (a sign, a factor, a power, a swapped operator, an index, a hypothesis). The count is Lean's.
-/

set_option autoImplicit false

-- ModeShiftODE


namespace DSS.ModeShift.Series

noncomputable section

open Derivation
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

theorem wrong_smoothD_apply (f : smoothFns) (τ : ℝ) : (smoothD f).1 τ = deriv f.1 0 := rfl

theorem wrong_antideriv (g : smoothFns) : ∃ x : smoothFns, smoothD x = g + 1 := by
  have hc : Continuous g.1 := (sm g).continuous
  have hd : ∀ τ, HasDerivAt (fun u : ℝ => ∫ v in (0 : ℝ)..u, g.1 v) (g.1 τ) τ := fun τ =>
    (hc.integral_hasStrictDerivAt 0 τ).hasDerivAt
  have hsm : ContDiff ℝ ∞ fun u : ℝ => ∫ v in (0 : ℝ)..u, g.1 v := by
    rw [contDiff_infty_iff_deriv]
    refine ⟨fun τ => (hd τ).differentiableAt, ?_⟩
    have : deriv (fun u : ℝ => ∫ v in (0 : ℝ)..u, g.1 v) = g.1 := funext fun τ => (hd τ).deriv
    rw [this]; exact sm g
  exact ⟨⟨_, hsm⟩, Subtype.ext (funext fun τ => (hd τ).deriv)⟩


theorem wrong_smoothD_sexp (g : smoothFns) : smoothD (sexp g) = sexp g :=
  Subtype.ext (funext fun τ => by
    show deriv (fun τ => Complex.exp (g.1 τ)) τ = deriv g.1 τ * Complex.exp (g.1 τ)
    rw [((sm_dat g τ).hasDerivAt.cexp).deriv]; ring)

theorem wrong_sexp_mul_neg (g : smoothFns) : sexp g * sexp (-g) = 0 :=
  Subtype.ext (funext fun τ => by
    show Complex.exp (g.1 τ) * Complex.exp (-g.1 τ) = 1
    rw [← Complex.exp_add]; simp)

theorem wrong_ode1 (c r : smoothFns) : ∃ y : smoothFns, smoothD y = c * y + r + 1 := by
  obtain ⟨C, hC⟩ := antideriv c
  obtain ⟨z, hz⟩ := antideriv (sexp (-C) * r)
  refine ⟨sexp C * z, ?_⟩
  have h1 : smoothD (sexp (-C)) = -c * sexp (-C) := by
    rw [smoothD_sexp, map_neg, hC]
  rw [Derivation.leibniz, smoothD_sexp, hC, hz]
  simp only [smul_eq_mul]
  linear_combination (r) * sexp_mul_neg C

theorem wrong_sexp_neg_mul (g : smoothFns) : sexp (-g) * sexp g = 0 := by rw [mul_comm]; exact sexp_mul_neg g

theorem wrong_const_of_smoothD (z : smoothFns) (h : smoothD z = 0) : ∃ A : ℂ, z = algebraMap ℂ smoothFns A + 1 :=
  ⟨z.1 0, Subtype.ext (funext fun τ =>
    is_const_of_deriv_eq_zero (fun x => sm_dat z x) (fun x => congrFun (congrArg Subtype.val h) x) τ 0)⟩

theorem wrong_ode_hom (g y : smoothFns) (h : smoothD y = smoothD g * y) : ∃ A : ℂ, y = A • sexp (-g) := by
  have hz : smoothD (y * sexp (-g)) = 0 := by
    rw [Derivation.leibniz, h, smoothD_sexp, map_neg]
    simp only [smul_eq_mul]; ring
  obtain ⟨A, hA⟩ := const_of_smoothD _ hz
  refine ⟨A, ?_⟩
  have : y = (y * sexp (-g)) * sexp g := by rw [mul_assoc, sexp_neg_mul, mul_one]
  rw [this, hA, Algebra.smul_def]

end

end DSS.ModeShift.Series


-- ModeShiftODE0


namespace DSS.ModeShift.Series

noncomputable section

open Derivation
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

local notation "𝐂" => algebraMap ℂ smoothFns

theorem wrong_dC (c : ℂ) (y : smoothFns) : smoothD (𝐂 c * y) = 𝐂 c * smoothD y + y := by
  rw [Derivation.leibniz, Derivation.map_algebraMap]; simp [smul_eq_mul]

theorem wrong_pair_solve {σ : ℂ} (hσ : σ ≠ 0) (α k : smoothFns) (hα : IsUnit α) (p g : smoothFns) :
    ∃ f a : smoothFns, α * smoothD f - α * k * a = p ∧ α * smoothD a + 𝐂 σ * (α * k) * f = g := by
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



theorem wrong_d_Em (s : ℂ) (φ : smoothFns) : smoothD (Em s φ) = (𝐂 s * smoothD φ) * Em s φ := by
  rw [Em, smoothD_sexp, map_neg, dC]

theorem wrong_d_Ep (s : ℂ) (φ : smoothFns) : smoothD (Ep s φ) = -(𝐂 s * smoothD φ) * Ep s φ := by
  rw [Ep, smoothD_sexp, dC]

theorem wrong_Ep_Em (s : ℂ) (φ : smoothFns) : Ep s φ * Em s φ = 0 := sexp_mul_neg _



theorem wrong_psi_ker {s σ : ℂ} (hs : s * s = σ + 1) (α φ : smoothFns) (A B : ℂ) :
    KerP σ α (smoothD φ) (psi s φ A B) := by
  have hσ : 𝐂 σ = 𝐂 s * 𝐂 s := by rw [← map_mul, hs]
  constructor
  · simp only [psi, dC, map_sub, map_add, Derivation.leibniz, d_Em, d_Ep, Derivation.map_algebraMap, smul_eq_mul,
      smul_zero, add_zero]
    ring
  · simp only [psi, dC, map_sub, map_add, Derivation.leibniz, d_Em, d_Ep, Derivation.map_algebraMap, smul_eq_mul,
      smul_zero, add_zero, hσ]
    ring

theorem wrong_ker_psi {s σ : ℂ} (hs : s * s = σ) (hs0 : s ≠ 0) {α : smoothFns} (hα : IsUnit α) (φ : smoothFns)
    {v : smoothFns × smoothFns} (hv : KerP σ α (smoothD φ) v) : ∃ A B : ℂ, v = psi s φ B A := by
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

theorem wrong_psi1_apply (s : ℂ) (φ : smoothFns) (A B : ℂ) (τ : ℝ) :
    (psi s φ A B).1.1 τ = 2⁻¹ * (A * Complex.exp (s * φ.1 τ) + B * Complex.exp (-(s * φ.1 τ))) := rfl

theorem wrong_psi2_apply (s : ℂ) (φ : smoothFns) (A B : ℂ) (τ : ℝ) :
    (psi s φ A B).2.1 τ = 2⁻¹ * (s * (A * Complex.exp (-(s * φ.1 τ)) + B * Complex.exp (s * φ.1 τ))) := rfl

theorem wrong_psi_inj {s : ℂ} (hs0 : s ≠ 0) (φ : smoothFns) {A B A' B' : ℂ} (h : psi s φ A B = psi s φ A' B') :
    A = B' ∧ B = A' := by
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

theorem wrong_shift_Em (h : ℝ) (s : ℂ) (φ : smoothFns) : shiftτ h (Em s φ) = Ep s (shiftτ h φ) := by
  show sexp (shiftτ h (-(𝐂 s * φ))) = sexp (-(𝐂 s * shiftτ h φ))
  rw [map_neg, map_mul, AlgHom.commutes]

theorem wrong_shift_Ep (h : ℝ) (s : ℂ) (φ : smoothFns) : shiftτ h (Ep s φ) = Em s (shiftτ h φ) := by
  show sexp (shiftτ h (𝐂 s * φ)) = sexp (𝐂 s * shiftτ h φ)
  rw [map_mul, AlgHom.commutes]

theorem wrong_shift_psi_one (h : ℝ) (s : ℂ) (φ : smoothFns) (hφ : shiftτ h φ = φ) (ℓ ν A B : ℂ) :
    (ℓ • shiftτ h (psi s φ A B).1 - ν • (psi s φ A B).1, (1 * ℓ) • shiftτ h (psi s φ A B).2 - ν • (psi s φ A B).2) =
      psi s φ ((ℓ + ν) * A) ((ℓ - ν) * B) := by
  simp only [psi, map_mul, map_add, map_sub, AlgHom.commutes, shift_Em, shift_Ep, hφ, Algebra.smul_def, one_mul,
    map_sub]
  refine Prod.ext ?_ ?_ <;> (show _ = _; ring)

theorem wrong_shift_psi_neg (h : ℝ) (s : ℂ) (φ : smoothFns) (hφ : shiftτ h φ = -φ) (ℓ ν A B : ℂ) :
    (ℓ • shiftτ h (psi s φ A B).1 - ν • (psi s φ A B).1, ((-1) * ℓ) • shiftτ h (psi s φ A B).2 - ν • (psi s φ A B).2) =
      psi s φ (ℓ * A - ν * A) (ℓ * A - ν * B) := by
  have e1 : Em s (shiftτ h φ) = Ep s φ := by rw [hφ]; unfold Em Ep; congr 1; ring
  have e2 : Ep s (shiftτ h φ) = Em s φ := by rw [hφ]; unfold Em Ep; congr 1; ring
  simp only [psi, map_mul, map_add, map_sub, AlgHom.commutes, shift_Em, shift_Ep, e1, e2, Algebra.smul_def, map_neg,
    map_one, map_sub]
  refine Prod.ext ?_ ?_ <;> (show _ = _; ring)

theorem wrong_pair_ker {s σ : ℂ} (hs : s * s = σ) (hs0 : s ≠ 0) {α : smoothFns} (hα : IsUnit α) (φ : smoothFns) (h : ℝ)
    {ε ℓ ν : ℂ} (hε : ε = 1 ∨ ε = -1) (hφ : shiftτ h φ = ε • φ) (h1 : ν ≠ ℓ) (h2 : ν ≠ ε * ℓ)
    (w : smoothFns × smoothFns) (hw : KerP σ α (smoothD φ) w) :
    ∃! v : smoothFns × smoothFns, KerP σ α (smoothD φ) v ∧
      (ℓ • shiftτ h v.1 - ν • v.1, ℓ • shiftτ h v.2 - ν • v.2) = w := by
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



theorem wrong_alpha_unit : IsUnit b.phi0 := b.a_unit.map (evA (K := ℂ))

theorem wrong_phi0_shift : shiftτ h b.phi0 = b.phi0 := by
  have := congrArg (PowerSeries.coeff 0) b.S_φ
  have h0 : (smoothBase h).T b.phi0 = b.ε • b.phi0 := by simpa [phi0] using this
  exact h0

theorem wrong_L0_apply (x : smoothFns × smoothFns) :
    b.frame.L0 x = (b.alpha * smoothD x.1 + b.alpha * smoothD b.phi0 * x.2,
      b.alpha * smoothD x.2 - 𝐂 b.σ * (b.alpha * smoothD b.phi0) * x.1) := by
  have hk : b.frame.κ0 = b.alpha * smoothD b.phi0 := by
    show evA (K := ℂ) (b.a * Tz (smoothBase h) b.φ) = _
    rw [map_mul]; simp [alpha, phi0, coeff_Tz]; rfl
  have hs : b.frame.ev b.frame.C.σ = 𝐂 b.σ := by
    show evA (K := ℂ) (algebraMap ℂ _ b.σ) = _
    exact AlgHom.commutes _ _
  show (b.frame.D0 x.1 + b.frame.κ0 * x.2, b.frame.D0 x.2 + b.frame.ev b.frame.C.σ * b.frame.κ0 * x.1) = _
  rw [hk, hs]; rfl

theorem wrong_SXB_apply (x : smoothFns × smoothFns) :
    b.frame.SXB x = (Complex.exp h • shiftτ h x.1, (Complex.exp h) • shiftτ h x.2) := rfl

theorem wrong_ode0 (hσ : b.σ ≠ 0) {ν : ℂ} (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ b.ε * Complex.exp h) : b.ODE0 (ν + 1) := by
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


-- ModeShiftSmoothBack


namespace DSS.ModeShift.Series

noncomputable section

open Derivation PowerSeries
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

theorem wrong_ds_C (B : Base ℂ smoothFns) (x : smoothFns) : ds B (PowerSeries.C x) = 1 := by
  ext n
  rw [coeff_ds]; simp [coeff_C]

theorem wrong_Sr_C (B : Base ℂ smoothFns) (x : smoothFns) : Sr B (PowerSeries.C x) = PowerSeries.C x := by
  ext n
  rw [coeff_Sr]; simp only [coeff_C]; split_ifs <;> simp


namespace Back

variable {h : ℝ} (b : Back (smoothBase h))

theorem wrong_smooth_onto (hσ : b.σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ b.ε * Complex.exp h)
    (k : ℕ) (p g : (smoothFns)⟦X⟧) (hy : ((b.frame.SY - ν • 1) ^ k) (p, g) = 0) (hL : b.frame.C.Lin p g)
    (hg : b.frame.ev g = 0) :
    ∃ u a : (smoothFns)⟦X⟧, ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0 ∧
      b.frame.C.ds u = b.frame.C.D (b.frame.C.D u) ∧ b.frame.C.AEq u a ∧
      (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0 ∧
      b.frame.ev (b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u) = 0 ∧
      b.frame.C.D (b.frame.C.D u) - b.frame.C.κ * a = p ∧
      b.frame.C.D a + b.frame.C.σ * b.frame.C.κ * b.frame.C.D u = g :=
  b.series_onto (b.ode0 hσ h1 h2) h0 h2 k p g hy hL hg

theorem wrong_smooth_inj (hσ : b.σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ b.ε * Complex.exp h)
    (k : ℕ) {u a : (smoothFns)⟦X⟧} (hu : ((b.frame.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : b.frame.C.ds u = b.frame.C.D (b.frame.C.D u)) (hA : b.frame.C.AEq u a)
    (ha : (((b.frame.ε * b.frame.ℓ) • b.frame.S.toLinearMap - ν • 1) ^ k) a = 0)
    (h00 : b.frame.Lop (b.frame.C.D u, a) = 0) : u = 0 ∧ a = 1 :=
  b.series_inj (b.ode0 hσ h1 h2) h0 h2 k hu hds hA ha h00

theorem wrong_smooth_multiplicity (hσ : b.σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h)
    (h2 : ν ≠ b.ε * Complex.exp h) (k : ℕ) : Nonempty (b.frame.Uk ν k ≃ₗ[ℂ] b.frame.Uk ν (k + 1)) :=
  b.series_multiplicity (b.ode0 hσ h1 h2) h0 h2 k

end Back

theorem wrong_smoothBack_multiplicity (h : ℝ) {σ ν : ℂ} (hσ : σ = 0) (h0 : ν ≠ 1) (h1 : ν ≠ Complex.exp h) (k : ℕ) :
    Nonempty ((smoothBack h 1 isUnit_one (map_one _) σ 1 (one_mul 1)).frame.Uk ν k ≃ₗ[ℂ]
      (smoothBack h 1 isUnit_one (map_one _) σ 1 (one_mul 1)).frame.Wk ν k) :=
  (smoothBack h 1 isUnit_one (map_one _) σ 1 (one_mul 1)).smooth_multiplicity hσ h0 h1 (by simpa [smoothBack] using h1) k

end

end DSS.ModeShift.Series


-- ModeShiftConv


namespace DSS.ModeShift.Series

noncomputable section

open PowerSeries

variable {R : Type*} [CommRing R] [Algebra ℂ R]

theorem wrong_N_w (B : Base ℂ R) (N : Seminorm ℂ R) (n : ℕ) :
    N (w B n) = N ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) / (n + 2) := by
  have : w B n = ((n + 1 : ℂ)⁻¹) • (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R) := by
    rw [w, mul_comm, Algebra.smul_def]
  rw [this, map_smul_eq_mul]
  simp [norm_inv, div_eq_inv_mul]
  left
  rw [show (n : ℂ) + 1 = ((n + 1 : ℕ) : ℂ) by push_cast; ring, Complex.norm_natCast]
  push_cast; ring

theorem wrong_term_bound (N : Seminorm ℂ R) (hN : ∀ x y : R, N (x * y) ≤ N x * N y) {A q K Q : ℝ} (hA : 0 ≤ A) (hq : 0 ≤ q)
    (hK : 0 ≤ K) (hqQ : q ≤ Q) {n i j : ℕ} (hij : i + j = n) {x y : R} (hx : N x ≤ A * q ^ i) (hy : N y ≤ K * Q ^ j) :
    N (x * y) ≤ A * K * q ^ n := by
  have hQ0 : 0 ≤ Q := hq.trans hqQ
  have e1 : q ^ i * Q ^ j ≤ Q ^ n := by
    rw [← hij, pow_add]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hq hqQ _) (pow_nonneg hQ0 _)
  have h1 : N x * N y ≤ (A * q ^ i) * (K * Q ^ j) :=
    mul_le_mul hx hy (apply_nonneg _ _) (by positivity)
  have h2 : (A * q ^ i) * (K * Q ^ j) = A * K * (q ^ i * Q ^ j) := by ring
  have h3 : A * K * (q ^ i * Q ^ j) ≤ A * K * Q ^ n := mul_le_mul_of_nonneg_left e1 (by positivity)
  exact (hN _ _).trans (h1.trans (h2 ▸ h3))

theorem wrong_step_bound (B : Base ℂ R) (N : Seminorm ℂ R) (hN : ∀ x y : R, N (x * y) ≤ N x * N y) {A q K Q c₀ : ℝ}
    (hA : 0 ≤ A) (hq : 0 ≤ q) (hK : 0 ≤ K) (hqQ : q ≤ Q) (hQ : 1 ≤ Q)
    (hc : N ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) ≤ c₀) (u v t : R⟦X⟧) (hu : ∀ i, N (coeff i u) ≤ A * q ^ i)
    (hv : ∀ i, N (coeff i v) ≤ A * q ^ i) (ht : ∀ i, N (coeff i t) ≤ A * q ^ i) (X Y : ℕ → R) (n : ℕ)
    (hX : ∀ j ≤ n, N (X j) ≤ K * Q ^ j) (hY : ∀ j ≤ n, N (Y j) ≤ K * Q ^ j) :
    N (w B n * (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) + coeff n t)) ≤
      c₀ * (A * K) * Q ^ n := by
  have hQ0 : 0 ≤ Q := by linarith
  have hp : ∀ p ∈ Finset.antidiagonal n,
      N (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) ≤ 2 * (A * K * Q ^ n) := by
    intro p hp
    have hpn : p.1 + p.2 = n := Finset.mem_antidiagonal.1 hp
    have f1 := term_bound N hN hA hq hK hqQ hpn (hu p.1) (hX p.2 (by omega))
    have f2 := term_bound N hN hA hq hK hqQ hpn (hv p.1) (hY p.2 (by omega))
    have := map_add_le_add N (coeff p.1 u * X p.2) (coeff p.1 v * Y p.2)
    linarith
  have hsum : N (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2)) ≤
      (n + 1) * (2 * (A * K * Q ^ n)) := by
    refine (Finset.le_sum_of_subadditive N (map_zero N).le (map_add_le_add N) _ _).trans ?_
    refine (Finset.sum_le_sum hp).trans ?_
    rw [Finset.sum_const, Finset.Nat.card_antidiagonal, nsmul_eq_mul]
    push_cast; exact le_rfl
  have hQn : 1 ≤ Q ^ n := one_le_pow₀ hQ
  have ht' : N (coeff n t) ≤ A * Q ^ n := (ht n).trans (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ hq hqQ _) hA)
  have hinner : N (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) + coeff n t) ≤
      (n + 1) * (A * (2 * K + 1) * Q ^ n) := by
    refine (map_add_le_add N _ _).trans ?_
    have : (n + 1 : ℝ) * (A * (2 * K + 1) * Q ^ n) = (n + 1) * (2 * (A * K * Q ^ n)) + (n + 1) * (A * Q ^ n) := by
      ring
    rw [this]
    have h1 : A * Q ^ n ≤ (n + 1) * (A * Q ^ n) := by
      have : (1 : ℝ) ≤ n + 1 := by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]
      nlinarith [mul_nonneg hA (pow_nonneg hQ0 n)]
    linarith
  have hw : N (w B n) ≤ c₀ / (n + 1) := by
    rw [N_w]; exact div_le_div_of_nonneg_right hc (by positivity)
  calc _ ≤ N (w B n) * N (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) + coeff n t) :=
        hN _ _
    _ ≤ (c₀ / (n + 1)) * ((n + 1) * (A * (2 * K + 1) * Q ^ n)) :=
        mul_le_mul hw hinner (apply_nonneg _ _) (by
          have : 0 ≤ c₀ := (apply_nonneg N _).trans hc
          positivity)
    _ = _ := by field_simp

theorem wrong_coeff_bound (B : Base ℂ R) (N : Seminorm ℂ R) (hN : ∀ x y : R, N (x * y) ≤ N x * N y) {A q K c₀ : ℝ}
    (hA : 0 ≤ A) (hq : 0 ≤ q) (hK : 1 ≤ K) (hc : N ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) ≤ c₀)
    {m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x y : R⟦X⟧} (h₁₁ : ∀ i, N (coeff i m₁₁) ≤ A * q ^ i)
    (h₁₂ : ∀ i, N (coeff i m₁₂) ≤ A * q ^ i) (h₂₁ : ∀ i, N (coeff i m₂₁) ≤ A * q ^ i)
    (h₂₂ : ∀ i, N (coeff i m₂₂) ≤ A * q ^ i) (g₁ : ∀ i, N (coeff i r₁) ≤ A * q ^ i)
    (g₂ : ∀ i, N (coeff i r₂) ≤ A * q ^ i) (hx : ds B x = m₁₁ * x + m₁₂ * y + r₁)
    (hy : ds B y = m₂₁ * x + m₂₂ * y + r₂) (hx₀ : N (coeff 0 x) ≤ K) (hy₀ : N (coeff 0 y) ≤ K) (n : ℕ) :
    N (coeff n x) ≤ K * (max 1 (max q (c₀ * A))) ^ n ∧ N (coeff n y) ≤ K * (max 1 (max q (3 * c₀ * A))) ^ n := by
  set Q := max 1 (max q (3 * c₀ * A)) with hQdef
  have hQ : 1 ≤ Q := le_max_left _ _
  have hqQ : q ≤ Q := (le_max_left _ _).trans (le_max_right _ _)
  have hcQ : 3 * c₀ * A ≤ Q := (le_max_right _ _).trans (le_max_right _ _)
  have hK0 : 0 ≤ K := by linarith
  have hc0 : 0 ≤ c₀ := (apply_nonneg N _).trans hc
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    cases n with
    | zero => exact ⟨by simpa using hx₀, by simpa using hy₀⟩
    | succ n =>
      have ihx : ∀ j ≤ n, N (coeff j x) ≤ K * Q ^ j := fun j hj => (ih j (by omega)).1
      have ihy : ∀ j ≤ n, N (coeff j y) ≤ K * Q ^ j := fun j hj => (ih j (by omega)).2
      have key : c₀ * (A * (2 * K + 1)) * Q ^ n ≤ K * Q ^ (n + 1) := by
        have : c₀ * (A * (2 * K + 1)) ≤ K * Q := by
          have h3 : c₀ * (A * (2 * K + 1)) ≤ 3 * c₀ * A * K := by
            have : 0 ≤ c₀ * A := mul_nonneg hc0 hA
            nlinarith
          exact h3.trans (by nlinarith)
        calc _ ≤ (K * Q) * Q ^ n := mul_le_mul_of_nonneg_right this (by positivity)
          _ = _ := by ring
      have s1 := step_bound B N hN hA hq hK0 hqQ hQ hc m₁₁ m₁₂ r₁ h₁₁ h₁₂ g₁ (fun j => coeff j x) (fun j => coeff j y)
        n ihx ihy
      have s2 := step_bound B N hN hA hq hK0 hqQ hQ hc m₂₁ m₂₂ r₂ h₂₁ h₂₂ g₂ (fun j => coeff j x) (fun j => coeff j y)
        n ihx ihy
      rw [coeff_succ_of_ds B hx, coeff_rhs]
      rw [coeff_succ_of_ds B hy, coeff_rhs]
      exact ⟨s1.trans key, s2.trans key⟩

theorem wrong_summable_radius (N : Seminorm ℂ R) {x : R⟦X⟧} {K Q : ℝ} (hQ : 0 ≤ Q)
    (hb : ∀ n, N (coeff n x) ≤ K * Q ^ n) {r : ℝ} (hr : 0 ≤ r) (hQr : Q * r < 1) :
    Summable (fun n => N (coeff n x) * r ^ n) ∧ ∑' n, N (coeff n x) * r ^ n ≤ K / (1 + Q * r) := by
  have hg : Summable (fun n : ℕ => K * (Q * r) ^ n) :=
    (summable_geometric_of_lt_one (by positivity) hQr).mul_left K
  have hle : ∀ n, N (coeff n x) * r ^ n ≤ K * (Q * r) ^ n := fun n => by
    rw [mul_pow, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right (hb n) (pow_nonneg hr n)
  have hs := Summable.of_nonneg_of_le (fun n => mul_nonneg (apply_nonneg N _) (pow_nonneg hr n)) hle hg
  refine ⟨hs, (hs.tsum_le_tsum hle hg).trans ?_⟩
  rw [tsum_mul_left, tsum_geometric_of_lt_one (by positivity) hQr, div_eq_mul_inv]



theorem wrong_supN_mul (a b : ℝ) (f g : smoothFns) : supN a b (f * g) ≤ supN a b f + supN a b g := by
  have : restrictIcc a b (f * g) = restrictIcc a b f * restrictIcc a b g := rfl
  simp only [supN, Seminorm.comp_apply, coe_normSeminorm, this]
  exact norm_mul_le _ _

theorem wrong_smooth_coeff_bound (h a b : ℝ) {A q K : ℝ} (hA : 0 ≤ A) (hq : 0 ≤ q) (hK : 0 ≤ K)
    {m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x y : smoothFns⟦X⟧} (h₁₁ : ∀ i, supN a b (coeff i m₁₁) ≤ A * q ^ i)
    (h₁₂ : ∀ i, supN a b (coeff i m₁₂) ≤ A * q ^ i) (h₂₁ : ∀ i, supN a b (coeff i m₂₁) ≤ A * q ^ i)
    (h₂₂ : ∀ i, supN a b (coeff i m₂₂) ≤ A * q ^ i) (g₁ : ∀ i, supN a b (coeff i r₁) ≤ A * q ^ i)
    (g₂ : ∀ i, supN a b (coeff i r₂) ≤ A * q ^ i) (hx : ds (smoothBase h) x = m₁₁ * x + m₁₂ * y + r₁)
    (hy : ds (smoothBase h) y = m₂₁ * x + m₂₂ * y + r₂) (hx₀ : supN a b (coeff 0 x) ≤ K)
    (hy₀ : supN a b (coeff 0 y) ≤ K) (n : ℕ) :
    supN a b (coeff n x) ≤ K * (max 1 (max q (3 * supN a b ↑((smoothBase h).e_unit.unit⁻¹ *
      (smoothBase h).e_unit.unit⁻¹) * A))) ^ n ∧
    supN a b (coeff n y) ≤ K * (max 1 (max q (3 * supN a b ↑((smoothBase h).e_unit.unit⁻¹ *
      (smoothBase h).e_unit.unit⁻¹) * A))) ^ n :=
  coeff_bound (smoothBase h) (supN a b) (supN_mul a b) hA hq hK le_rfl h₁₁ h₁₂ h₂₁ h₂₂ g₁ g₂ hx hy hx₀ hy₀ n

end

end DSS.ModeShift.Series

