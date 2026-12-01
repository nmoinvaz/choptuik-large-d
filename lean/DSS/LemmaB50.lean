import Mathlib

/-!
# Lemma B5.0 of proof/C_selection.md §9 (#1135, FORMAL.md row 12)

The exact self-similar equations of C_selection.md §1, with n = D − 2 and G = (n − 1)c(b − 1),

    x c_x = (n − 1)c(b − 1),  x b_x = b(p² + m²) − (n − 1)b(b − 1),
    x(x − c)p_x = −ωx p_θ + Gp − cp + (n/2)c(p + m),  x(x + c)m_x = −ωx m_θ − Gm + cm − (n/2)c(p + m),

are written with every term on the left (`Rc`, `Rb`, `Rp`, `Rm`; this transcription is the trusted step). In the
inner variables x = ξ/ν, y = p − m, σ = √n(p + m), b = 1 + η/n, with ν = n^(−1/2), they become 𝓘 + ν²𝓠₁ + ν⁴𝓠₂
after the p − m equation is multiplied by ν. 𝓘 and the 𝓠 are polynomials in (y, σ, η, c) and their first
derivatives, and only even powers of ν occur, so the corrections are integer powers of 1/n.

- `eq_c`, `eq_b`, `eq_y`, `eq_s`: the four identities in jet variables (each value and derivative at the point an
  independent number), for every ν ≠ 0.
- `outer_jets`, `lemmaB50`: for inner fields y, σ, η, c of (ξ, θ) with the partial derivatives used, the outer fields
  p, m, b, c of (x, θ) that they define have, at x = ξ/ν, the values and derivatives of the substitution (∂_x = ν∂_ξ),
  so §1's residuals of those fields are the four expansions.
- `nu_of_n`: with ν = 1/√n for n > 0, n = ν⁻², x = √n ξ and ν² = 1/n, ν⁴ = 1/n².
- `eq_cM`, `eq_bM`, `eq_yM`, `eq_sM`: the same for §1's M-harmonic model, where every binary product is replaced by
  its projection onto the harmonics of its result: Pe for the even results (products in the b and c equations, and
  c(b − 1)), Po for the odd ones (products in the p and m equations). The fields lie in any commutative ℝ-algebra
  (functions of θ), Pe and Po are any ℝ-linear maps, and the 𝓘 and 𝓠 carry the same projections. Only linearity
  is used. `model_id`: with Pe = Po the identity on ℝ the model is §1's equations.
- `leading_inner`: with η = ½y² the leading equations 𝓘 = 0 are the README's inner problem.

Not proved here: the model with fields of (x, θ) and their derivatives (the model identities are in jet variables,
and ∂_x = ν∂_ξ acts on each harmonic as in `outer_jets`); the slow-manifold remark on η and the consequence for the
inner multipliers; and B5.1.

Controls, false statements proved false: `control_no_nu` (the p − m equation not multiplied by ν has a ν⁻¹ term),
`control_unscaled_sigma` (σ = p + m without √n gives a ν⁻¹ term), `control_b_quartic` (the b equation without its ν⁴
term), `control_c_sign` (the c correction with the opposite sign), `control_readme_sign` (the README's σ equation
with c(1 − ½y²)y), `control_model_unprojected` (the model's c identity with c·η in place of Pe(c·η)).
-/

noncomputable section

namespace DSS.LemmaB50

/-! ## 1. The identities in jet variables -/

/-- The jets of the inner fields y, σ, η, c at one point (ξ, θ). -/
structure Jet where
  (y yξ yθ s sξ sθ e eξ c cξ : ℝ)

/-- The c equation of §1 with every term on the left. -/
def Rc (x n c cx b : ℝ) : ℝ := x * cx - (n - 1) * c * (b - 1)
/-- The b equation. -/
def Rb (x n b bx p m : ℝ) : ℝ := x * bx - b * (p ^ 2 + m ^ 2) + (n - 1) * b * (b - 1)
/-- The p equation, G = (n − 1)c(b − 1). -/
def Rp (x n ω c b p px pθ m : ℝ) : ℝ :=
  x * (x - c) * px + ω * x * pθ - (n - 1) * c * (b - 1) * p + c * p - n / 2 * c * (p + m)
/-- The m equation. -/
def Rm (x n ω c b m mx mθ p : ℝ) : ℝ :=
  x * (x + c) * mx + ω * x * mθ + (n - 1) * c * (b - 1) * m - c * m + n / 2 * c * (p + m)

variable (ν ξ ω : ℝ) (J : Jet)

/-- Outer values and derivatives from the inner jets: x = ξ/ν, n = ν⁻², p = (y + νσ)/2, m = (νσ − y)/2,
b = 1 + ν²η, ∂_x = ν∂_ξ. -/
def xo : ℝ := ξ / ν
def no : ℝ := 1 / ν ^ 2
def po : ℝ := (J.y + ν * J.s) / 2
def mo : ℝ := (ν * J.s - J.y) / 2
def bo : ℝ := 1 + ν ^ 2 * J.e
def pxo : ℝ := ν * (J.yξ + ν * J.sξ) / 2
def mxo : ℝ := ν * (ν * J.sξ - J.yξ) / 2
def pθo : ℝ := (J.yθ + ν * J.sθ) / 2
def mθo : ℝ := (ν * J.sθ - J.yθ) / 2
def bxo : ℝ := ν ^ 3 * J.eξ
def cxo : ℝ := ν * J.cξ

/-- The inner problem and its corrections (proof/C_selection.md §9). -/
def Ic : ℝ := ξ * J.cξ - J.c * J.e
def Q1c : ℝ := J.c * J.e
def Ib : ℝ := J.e - J.y ^ 2 / 2
def Q1b : ℝ := ξ * J.eξ + J.e ^ 2 - J.e * J.y ^ 2 / 2 - J.e - J.s ^ 2 / 2
def Q2b : ℝ := -(J.e * (2 * J.e + J.s ^ 2)) / 2
def Iy : ℝ := ξ ^ 2 * J.yξ + ω * ξ * J.yθ - J.c * J.s
def Q1y : ℝ := J.c * (J.s - ξ * J.sξ - J.e * J.s)
def Q2y : ℝ := J.c * J.e * J.s
def Is : ℝ := ξ ^ 2 * J.sξ + ω * ξ * J.sθ - J.c * ξ * J.yξ + J.c * (1 - J.e) * J.y
def Q1s : ℝ := J.c * J.e * J.y

variable {ν}

theorem eq_c (hν : ν ≠ 0) :
    Rc (xo ν ξ) (no ν) J.c (cxo ν J) (bo ν J) = Ic ξ J + ν ^ 2 * Q1c J := by
  simp only [Rc, xo, no, cxo, bo, Ic, Q1c]
  field_simp
  ring

theorem eq_b (hν : ν ≠ 0) :
    Rb (xo ν ξ) (no ν) (bo ν J) (bxo ν J) (po ν J) (mo ν J) = Ib J + ν ^ 2 * Q1b ξ J + ν ^ 4 * Q2b J := by
  simp only [Rb, xo, no, bo, bxo, po, mo, Ib, Q1b, Q2b]
  field_simp
  ring

theorem eq_y (hν : ν ≠ 0) :
    ν * (Rp (xo ν ξ) (no ν) ω J.c (bo ν J) (po ν J) (pxo ν J) (pθo ν J) (mo ν J) -
      Rm (xo ν ξ) (no ν) ω J.c (bo ν J) (mo ν J) (mxo ν J) (mθo ν J) (po ν J)) =
      Iy ξ ω J + ν ^ 2 * Q1y ξ J + ν ^ 4 * Q2y J := by
  simp only [Rp, Rm, xo, no, bo, po, mo, pxo, mxo, pθo, mθo, Iy, Q1y, Q2y]
  field_simp
  ring

theorem eq_s (hν : ν ≠ 0) :
    Rp (xo ν ξ) (no ν) ω J.c (bo ν J) (po ν J) (pxo ν J) (pθo ν J) (mo ν J) +
      Rm (xo ν ξ) (no ν) ω J.c (bo ν J) (mo ν J) (mxo ν J) (mθo ν J) (po ν J) =
      Is ξ ω J + ν ^ 2 * Q1s J := by
  simp only [Rp, Rm, xo, no, bo, po, mo, pxo, mxo, pθo, mθo, Is, Q1s]
  field_simp
  ring

/-! ## 2. Fields -/

variable (ν : ℝ) (Y S H C : ℝ → ℝ → ℝ)

/-- The outer fields at (x, θ) made from inner fields at (νx, θ). -/
def pF (x θ : ℝ) : ℝ := (Y (ν * x) θ + ν * S (ν * x) θ) / 2
def mF (x θ : ℝ) : ℝ := (ν * S (ν * x) θ - Y (ν * x) θ) / 2
def bF (x θ : ℝ) : ℝ := 1 + ν ^ 2 * H (ν * x) θ
def cF (x θ : ℝ) : ℝ := C (ν * x) θ

/-- The inner jets at (ξ, θ), by `deriv`. -/
def innerJet (ξ θ : ℝ) : Jet :=
  ⟨Y ξ θ, deriv (fun t => Y t θ) ξ, deriv (fun t => Y ξ t) θ, S ξ θ, deriv (fun t => S t θ) ξ,
    deriv (fun t => S ξ t) θ, H ξ θ, deriv (fun t => H t θ) ξ, C ξ θ, deriv (fun t => C t θ) ξ⟩

/-- §1's four residuals of the outer fields at (x, θ), with n = ν⁻². -/
def outerC (x θ : ℝ) : ℝ :=
  Rc x (1 / ν ^ 2) (cF ν C x θ) (deriv (fun t => cF ν C t θ) x) (bF ν H x θ)
def outerB (x θ : ℝ) : ℝ :=
  Rb x (1 / ν ^ 2) (bF ν H x θ) (deriv (fun t => bF ν H t θ) x) (pF ν Y S x θ) (mF ν Y S x θ)
def outerP (ω x θ : ℝ) : ℝ :=
  Rp x (1 / ν ^ 2) ω (cF ν C x θ) (bF ν H x θ) (pF ν Y S x θ) (deriv (fun t => pF ν Y S t θ) x)
    (deriv (fun t => pF ν Y S x t) θ) (mF ν Y S x θ)
def outerM (ω x θ : ℝ) : ℝ :=
  Rm x (1 / ν ^ 2) ω (cF ν C x θ) (bF ν H x θ) (mF ν Y S x θ) (deriv (fun t => mF ν Y S t θ) x)
    (deriv (fun t => mF ν Y S x t) θ) (pF ν Y S x θ)

variable {ν Y S H C}

/-- ∂_x of a field composed with x ↦ νx, at x = ξ/ν: ν times its ξ-derivative at ξ. -/
lemma hasDerivAt_scaled (hν : ν ≠ 0) {F : ℝ → ℝ} {ξ : ℝ} (hF : DifferentiableAt ℝ F ξ) :
    HasDerivAt (fun x => F (ν * x)) (ν * deriv F ξ) (ξ / ν) := by
  have h := HasDerivAt.comp_of_eq (hh₂ := hF.hasDerivAt) (hh := (hasDerivAt_id' (ξ / ν)).const_mul ν)
    (hy := (mul_div_cancel₀ ξ hν).symm)
  convert h using 1
  · rfl
  · ring

theorem outer_jets (hν : ν ≠ 0) {ξ θ : ℝ} (hY : DifferentiableAt ℝ (fun t => Y t θ) ξ)
    (hYθ : DifferentiableAt ℝ (fun t => Y ξ t) θ) (hS : DifferentiableAt ℝ (fun t => S t θ) ξ)
    (hSθ : DifferentiableAt ℝ (fun t => S ξ t) θ) (hH : DifferentiableAt ℝ (fun t => H t θ) ξ)
    (hC : DifferentiableAt ℝ (fun t => C t θ) ξ) :
    let J := innerJet Y S H C ξ θ
    pF ν Y S (ξ / ν) θ = po ν J ∧ mF ν Y S (ξ / ν) θ = mo ν J ∧ bF ν H (ξ / ν) θ = bo ν J ∧
      cF ν C (ξ / ν) θ = J.c ∧ deriv (fun t => pF ν Y S t θ) (ξ / ν) = pxo ν J ∧
      deriv (fun t => mF ν Y S t θ) (ξ / ν) = mxo ν J ∧ deriv (fun t => bF ν H t θ) (ξ / ν) = bxo ν J ∧
      deriv (fun t => cF ν C t θ) (ξ / ν) = cxo ν J ∧ deriv (fun t => pF ν Y S (ξ / ν) t) θ = pθo ν J ∧
      deriv (fun t => mF ν Y S (ξ / ν) t) θ = mθo ν J := by
  intro J
  have hx : ν * (ξ / ν) = ξ := mul_div_cancel₀ ξ hν
  have dY := hasDerivAt_scaled hν hY
  have dS := hasDerivAt_scaled hν hS
  have dH := hasDerivAt_scaled hν hH
  have dC := hasDerivAt_scaled hν hC
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp only [pF, po, J, innerJet, hx]
  · simp only [mF, mo, J, innerJet, hx]
  · simp only [bF, bo, J, innerJet, hx]
  · simp only [cF, J, innerJet, hx]
  · have hp : HasDerivAt (fun t => pF ν Y S t θ)
        ((ν * deriv (fun t => Y t θ) ξ + ν * (ν * deriv (fun t => S t θ) ξ)) / 2) (ξ / ν) :=
      (dY.add (dS.const_mul ν)).div_const 2
    rw [hp.deriv]
    simp only [pxo, J, innerJet]
    ring
  · have hm : HasDerivAt (fun t => mF ν Y S t θ)
        ((ν * (ν * deriv (fun t => S t θ) ξ) - ν * deriv (fun t => Y t θ) ξ) / 2) (ξ / ν) :=
      ((dS.const_mul ν).sub dY).div_const 2
    rw [hm.deriv]
    simp only [mxo, J, innerJet]
    ring
  · have hb : HasDerivAt (fun t => bF ν H t θ) (ν ^ 2 * (ν * deriv (fun t => H t θ) ξ)) (ξ / ν) :=
      (dH.const_mul (ν ^ 2)).const_add 1
    rw [hb.deriv]
    simp only [bxo, J, innerJet]
    ring
  · have hc : HasDerivAt (fun t => cF ν C t θ) (ν * deriv (fun t => C t θ) ξ) (ξ / ν) := dC
    rw [hc.deriv]
    simp only [cxo, J, innerJet]
  · simp only [pF, hx]
    have hp : HasDerivAt (fun t => (Y ξ t + ν * S ξ t) / 2)
        ((deriv (fun t => Y ξ t) θ + ν * deriv (fun t => S ξ t) θ) / 2) θ :=
      (hYθ.hasDerivAt.add (hSθ.hasDerivAt.const_mul ν)).div_const 2
    rw [hp.deriv]
    simp only [pθo, J, innerJet]
  · simp only [mF, hx]
    have hm : HasDerivAt (fun t => (ν * S ξ t - Y ξ t) / 2)
        ((ν * deriv (fun t => S ξ t) θ - deriv (fun t => Y ξ t) θ) / 2) θ :=
      ((hSθ.hasDerivAt.const_mul ν).sub hYθ.hasDerivAt).div_const 2
    rw [hm.deriv]
    simp only [mθo, J, innerJet]

/-- Lemma B5.0: in the inner variables the exact equations read 𝓘 + ν²𝓠₁ + ν⁴𝓠₂, with the p − m equation
multiplied by ν. -/
theorem lemmaB50 (hν : ν ≠ 0) {ξ θ ω : ℝ} (hY : DifferentiableAt ℝ (fun t => Y t θ) ξ)
    (hYθ : DifferentiableAt ℝ (fun t => Y ξ t) θ) (hS : DifferentiableAt ℝ (fun t => S t θ) ξ)
    (hSθ : DifferentiableAt ℝ (fun t => S ξ t) θ) (hH : DifferentiableAt ℝ (fun t => H t θ) ξ)
    (hC : DifferentiableAt ℝ (fun t => C t θ) ξ) :
    let J := innerJet Y S H C ξ θ
    outerC ν H C (ξ / ν) θ = Ic ξ J + ν ^ 2 * Q1c J ∧
      outerB ν Y S H (ξ / ν) θ = Ib J + ν ^ 2 * Q1b ξ J + ν ^ 4 * Q2b J ∧
      ν * (outerP ν Y S H C ω (ξ / ν) θ - outerM ν Y S H C ω (ξ / ν) θ) =
        Iy ξ ω J + ν ^ 2 * Q1y ξ J + ν ^ 4 * Q2y J ∧
      outerP ν Y S H C ω (ξ / ν) θ + outerM ν Y S H C ω (ξ / ν) θ = Is ξ ω J + ν ^ 2 * Q1s J := by
  intro J
  obtain ⟨h1, h2, h3, h4, h5, h6, h7, h8, h9, h10⟩ := outer_jets hν hY hYθ hS hSθ hH hC
  simp only [outerC, outerB, outerP, outerM, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10]
  exact ⟨eq_c ξ J hν, eq_b ξ J hν, eq_y ξ ω J hν, eq_s ξ ω J hν⟩

/-! ## 3. ν = n^(−1/2) -/

/-- With ν = 1/√n: ν ≠ 0, n = ν⁻², x = ξ/ν = √n ξ, ν² = 1/n and ν⁴ = 1/n². -/
theorem nu_of_n {n : ℝ} (hn : 0 < n) (ξ : ℝ) :
    (√n)⁻¹ ≠ 0 ∧ no (√n)⁻¹ = n ∧ xo (√n)⁻¹ ξ = √n * ξ ∧ ((√n)⁻¹) ^ 2 = 1 / n ∧ ((√n)⁻¹) ^ 4 = 1 / n ^ 2 := by
  have hs : √n ^ 2 = n := Real.sq_sqrt hn.le
  have h0 : √n ≠ 0 := (Real.sqrt_pos.mpr hn).ne'
  refine ⟨inv_ne_zero h0, ?_, ?_, ?_, ?_⟩
  · simp only [no, inv_pow, hs, one_div, inv_inv]
  · simp only [xo, div_inv_eq_mul]
    ring
  · rw [inv_pow, hs, one_div]
  · rw [show (4 : ℕ) = 2 * 2 from rfl, pow_mul, inv_pow, hs, one_div, inv_pow]

/-! ## 4. The M-harmonic model -/

section Model

variable {A : Type*} [CommRing A] [Algebra ℝ A] (Pe Po : A →ₗ[ℝ] A)

/-- §1's M-harmonic model with every term on the left, each binary product replaced by its projection: Pe onto the
even harmonics (b, c), Po onto the odd ones (p, m). -/
def RcM (x n : ℝ) (c cx b : A) : A := x • cx - (n - 1) • Pe (c * (b - 1))
def RbM (x n : ℝ) (b bx p m : A) : A := x • bx - Pe (b * Pe (p ^ 2 + m ^ 2)) + (n - 1) • Pe (b * (b - 1))
def RpM (x n ω : ℝ) (c b p px pθ m : A) : A :=
  x ^ 2 • px - x • Po (c * px) + (ω * x) • pθ - (n - 1) • Po (Pe (c * (b - 1)) * p) + Po (c * p) -
    (n / 2) • Po (c * (p + m))
def RmM (x n ω : ℝ) (c b m mx mθ p : A) : A :=
  x ^ 2 • mx + x • Po (c * mx) + (ω * x) • mθ + (n - 1) • Po (Pe (c * (b - 1)) * m) - Po (c * m) +
    (n / 2) • Po (c * (p + m))

/-- The substitution in A: p = (y + νσ)/2, m = (νσ − y)/2, b = 1 + ν²η, ∂_x = ν∂_ξ. -/
def pM (ν : ℝ) (y s : A) : A := (1 / 2 : ℝ) • (y + ν • s)
def mM (ν : ℝ) (y s : A) : A := (1 / 2 : ℝ) • (ν • s - y)
def bM (ν : ℝ) (e : A) : A := 1 + ν ^ 2 • e
def pxM (ν : ℝ) (yξ sξ : A) : A := (ν / 2) • (yξ + ν • sξ)
def mxM (ν : ℝ) (yξ sξ : A) : A := (ν / 2) • (ν • sξ - yξ)

variable {ν : ℝ} (hν : ν ≠ 0) (ξ ω : ℝ) (y yξ yθ s sξ sθ e eξ c cξ : A)
include hν

theorem eq_cM :
    RcM Pe (ξ / ν) (1 / ν ^ 2) c (ν • cξ) (bM ν e) = (ξ • cξ - Pe (c * e)) + ν ^ 2 • Pe (c * e) := by
  simp only [RcM, bM, add_sub_cancel_left, mul_smul_comm, map_smul, smul_smul]
  match_scalars <;> field_simp
  ring

theorem eq_bM :
    RbM Pe (ξ / ν) (1 / ν ^ 2) (bM ν e) (ν ^ 3 • eξ) (pM ν y s) (mM ν y s) =
      (Pe e - (1 / 2 : ℝ) • Pe (Pe (y * y))) +
        ν ^ 2 • (ξ • eξ + Pe (e * e) - Pe e - (1 / 2 : ℝ) • Pe (Pe (s * s)) - (1 / 2 : ℝ) • Pe (e * Pe (y * y))) +
        ν ^ 4 • (-Pe (e * e) - (1 / 2 : ℝ) • Pe (e * Pe (s * s))) := by
  simp only [RbM, bM, pM, mM, pow_two, add_sub_cancel_left, one_mul, mul_smul_comm, smul_mul_assoc, map_smul,
    smul_smul, mul_add, mul_sub, add_mul, sub_mul, map_add, map_sub, smul_add, smul_sub]
  match_scalars <;> field_simp <;> ring

theorem eq_yM :
    ν • (RpM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (pM ν y s) (pxM ν yξ sξ) (pM ν yθ sθ) (mM ν y s) -
      RmM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (mM ν y s) (mxM ν yξ sξ) (mM ν yθ sθ) (pM ν y s)) =
      (ξ ^ 2 • yξ + (ω * ξ) • yθ - Po (c * s)) +
        ν ^ 2 • (Po (c * s) - ξ • Po (c * sξ) - Po (Pe (c * e) * s)) + ν ^ 4 • Po (Pe (c * e) * s) := by
  simp only [RpM, RmM, bM, pM, mM, pxM, mxM, add_sub_cancel_left, mul_smul_comm, smul_mul_assoc, map_smul,
    smul_smul, mul_add, mul_sub, sub_mul, map_add, map_sub, smul_add, smul_sub]
  match_scalars <;> field_simp <;> ring

theorem eq_sM :
    RpM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (pM ν y s) (pxM ν yξ sξ) (pM ν yθ sθ) (mM ν y s) +
      RmM Pe Po (ξ / ν) (1 / ν ^ 2) ω c (bM ν e) (mM ν y s) (mxM ν yξ sξ) (mM ν yθ sθ) (pM ν y s) =
      (ξ ^ 2 • sξ + (ω * ξ) • sθ - ξ • Po (c * yξ) + Po (c * y) - Po (Pe (c * e) * y)) +
        ν ^ 2 • Po (Pe (c * e) * y) := by
  simp only [RpM, RmM, bM, pM, mM, pxM, mxM, add_sub_cancel_left, mul_smul_comm, smul_mul_assoc, map_smul,
    smul_smul, mul_add, mul_sub, sub_mul, map_add, map_sub, smul_add, smul_sub]
  match_scalars <;> field_simp <;> ring

omit hν in
/-- With A = ℝ and Pe = Po the identity the model is §1's equations. -/
theorem model_id (x n ω c cx b bx p px pθ m mx mθ : ℝ) :
    RcM LinearMap.id x n c cx b = Rc x n c cx b ∧ RbM LinearMap.id x n b bx p m = Rb x n b bx p m ∧
      RpM LinearMap.id LinearMap.id x n ω c b p px pθ m = Rp x n ω c b p px pθ m ∧
      RmM LinearMap.id LinearMap.id x n ω c b m mx mθ p = Rm x n ω c b m mx mθ p := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    simp only [RcM, RbM, RpM, RmM, Rc, Rb, Rp, Rm, LinearMap.id_apply, smul_eq_mul] <;> ring

end Model

/-! ## 5. The leading order -/

/-- With η = ½y², 𝓘 = 0 is the README's inner problem: Ly = cσ, Lσ = cξy_ξ + c(½y² − 1)y, ξc_ξ = ½cy², with
L = ξ²∂_ξ + ωξ∂_θ, and the b equation holds. -/
theorem leading_inner (ξ ω : ℝ) (J : Jet) (hη : J.e = J.y ^ 2 / 2) :
    (Iy ξ ω J = 0 ↔ ξ ^ 2 * J.yξ + ω * ξ * J.yθ = J.c * J.s) ∧
      (Is ξ ω J = 0 ↔ ξ ^ 2 * J.sξ + ω * ξ * J.sθ = J.c * ξ * J.yξ + J.c * (J.y ^ 2 / 2 - 1) * J.y) ∧
      (Ic ξ J = 0 ↔ ξ * J.cξ = J.c * J.y ^ 2 / 2) ∧ Ib J = 0 := by
  simp only [Iy, Is, Ic, Ib, hη]
  refine ⟨⟨fun h => by linear_combination h, fun h => by linear_combination h⟩,
    ⟨fun h => by linear_combination h, fun h => by linear_combination h⟩,
    ⟨fun h => by linear_combination h, fun h => by linear_combination h⟩, by ring⟩

/-! ## 6. Controls: false statements proved false -/

/-- Without the factor ν the p − m equation has a ν⁻¹ term: at ν = ½, ξ = 1, y_ξ = 1 and every other jet 0 it is
2, and 𝓘 is 1. -/
theorem control_no_nu :
    ¬ ∀ (ν ξ ω : ℝ) (J : Jet), ν ≠ 0 →
      Rp (xo ν ξ) (no ν) ω J.c (bo ν J) (po ν J) (pxo ν J) (pθo ν J) (mo ν J) -
        Rm (xo ν ξ) (no ν) ω J.c (bo ν J) (mo ν J) (mxo ν J) (mθo ν J) (po ν J) =
        Iy ξ ω J + ν ^ 2 * Q1y ξ J + ν ^ 4 * Q2y J := by
  intro h
  have := h (1 / 2) 1 0 ⟨0, 1, 0, 0, 0, 0, 0, 0, 0, 0⟩ (by norm_num)
  norm_num [Rp, Rm, xo, no, bo, po, mo, pxo, mxo, pθo, mθo, Iy, Q1y, Q2y] at this

/-- With σ = p + m, without √n, the p + m equation has a ν⁻¹ term: at ν = ½, ξ = 1, σ_ξ = 1 and every other jet 0
it is 2, and 𝓘 is 1. -/
theorem control_unscaled_sigma :
    ¬ ∀ (ν ξ ω : ℝ) (J : Jet), ν ≠ 0 →
      Rp (xo ν ξ) (no ν) ω J.c (bo ν J) ((J.y + J.s) / 2) (ν * (J.yξ + J.sξ) / 2) ((J.yθ + J.sθ) / 2)
          ((J.s - J.y) / 2) +
        Rm (xo ν ξ) (no ν) ω J.c (bo ν J) ((J.s - J.y) / 2) (ν * (J.sξ - J.yξ) / 2) ((J.sθ - J.yθ) / 2)
          ((J.y + J.s) / 2) =
        Is ξ ω J + ν ^ 2 * Q1s J := by
  intro h
  have := h (1 / 2) 1 0 ⟨0, 0, 0, 0, 1, 0, 0, 0, 0, 0⟩ (by norm_num)
  norm_num [Rp, Rm, xo, no, bo, Is, Q1s] at this

/-- The b equation is not 𝓘 + ν²𝓠₁ alone: at ν = 1, η = 1 and every other jet 0 the ν⁴ term is −1. -/
theorem control_b_quartic :
    ¬ ∀ (ν ξ : ℝ) (J : Jet), ν ≠ 0 →
      Rb (xo ν ξ) (no ν) (bo ν J) (bxo ν J) (po ν J) (mo ν J) = Ib J + ν ^ 2 * Q1b ξ J := by
  intro h
  have := h 1 0 ⟨0, 0, 0, 0, 0, 0, 1, 0, 0, 0⟩ one_ne_zero
  norm_num [Rb, xo, no, bo, bxo, po, mo, Ib, Q1b] at this

/-- The c correction is +ν²cη, not −ν²cη: false at ν = 1, c = η = 1. -/
theorem control_c_sign :
    ¬ ∀ (ν ξ : ℝ) (J : Jet), ν ≠ 0 →
      Rc (xo ν ξ) (no ν) J.c (cxo ν J) (bo ν J) = Ic ξ J - ν ^ 2 * Q1c J := by
  intro h
  have := h 1 0 ⟨0, 0, 0, 0, 0, 0, 1, 0, 1, 0⟩ one_ne_zero
  norm_num [Rc, xo, no, cxo, bo, Ic, Q1c] at this

/-- The σ equation with c(1 − ½y²)y in place of c(½y² − 1)y does not follow: at ξ = c = y = 1, η = ½,
σ_ξ = −½ and every other jet 0, 𝓘 = 0 holds, and the two sides are −½ and ½. -/
theorem control_readme_sign :
    ¬ ∀ (ξ ω : ℝ) (J : Jet), J.e = J.y ^ 2 / 2 → Is ξ ω J = 0 →
      ξ ^ 2 * J.sξ + ω * ξ * J.sθ = J.c * ξ * J.yξ + J.c * (1 - J.y ^ 2 / 2) * J.y := by
  intro h
  have := h 1 0 ⟨1, 0, 0, 0, -1 / 2, 0, 1 / 2, 0, 1, 0⟩ (by norm_num) (by norm_num [Is])
  norm_num at this

/-- The model's c identity needs the projection: with Pe = 0 on ℝ, c·η in place of Pe(c·η) fails at ν = ½,
c = η = 1. -/
theorem control_model_unprojected :
    ¬ ∀ (ν ξ c cξ e : ℝ), ν ≠ 0 →
      RcM (0 : ℝ →ₗ[ℝ] ℝ) (ξ / ν) (1 / ν ^ 2) c (ν • cξ) (bM ν e) = (ξ • cξ - c * e) + ν ^ 2 • (c * e) := by
  intro h
  have := h (1 / 2) 0 1 0 1 (by norm_num)
  norm_num [RcM, bM] at this

end DSS.LemmaB50

end
