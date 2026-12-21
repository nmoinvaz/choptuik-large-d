import DSS.ZEqSumDiff
import DSS.SuperCrit

/-!
# The change of variables to z = β²x² − 1 (notes/SUPERCRITICAL.md §2.1; proof/FORMAL.md row 26(a); #1321, part 2)

For a point (x, τ) with z = β(τ)² x² − 1 > 0, w = √z, and Ŷ, Ĉ, Û, Ŝ functions of (z, τ) differentiable at (z, τ) (`HasZD`:
a Fréchet derivative Ŷ_z dz + Ŷ_D dτ), the fields of (x, τ) are

    y = √2 (x/w) Ŷ,  c = w Ĉ,  u = Û,  σ = √2 x² Ŝ,  p = (σ + y)/2,  m = (σ − y)/2,  b = 1 + u/(n − 1)

(`yF`, `cF`, `uF`, `sF`, `pF`, `mF`, `bF`; the composite F(z(x, τ), τ) is `F (zf β x τ) τ`).

* The two derivative rules (`x_dx_rule`, `dt_rule`): for any such F, x ∂_x [F(z(x, τ), τ)] = 2(z + 1) F_z, and
  ∂_τ at fixed x of F(z(x, τ), τ) is F_D + 2(β′/β)(z + 1) F_z, where F_D is the derivative at fixed z.
* The derivatives of the fields (`hasDerivAt_yF_x`, ..., `hasDerivAt_sF_t`): y_x = (√2/w)(−Ŷ/z + 2(z + 1)Ŷ_z),
  y_τ = (√2 x/w)(Ŷ_D − q₁Ŷ + q₂Ŷ_z), c_x = (z + 1)/(x w) (Ĉ + 2zĈ_z), u_x = 2(z + 1)Û_z/x, σ_x = √2 x (2Ŝ + 2(z + 1)Ŝ_z),
  σ_τ = √2 x² (Ŝ_D + q₂Ŝ_z), with q₁ = (β′/β)(z + 1)/z and q₂ = 2(β′/β)(z + 1).
* The equations (`zvars_iff`): for n ≠ 0, 1, the paper's four equations for p, m, b, c (`PE1`–`PE4`, derivatives taken
  with `deriv`) hold at (x, τ) exactly when the four z-equations `zE1`, `zE2`, `zA`, `zB` vanish. The factors are
  E1 = w·zE1, E2 = n·zE2, (A) = (√2 x²/w) n·zA, (B) = √2 x·zB (`core_E1`, `core_E2`, `core_A`, `core_B`).

The z-equations are those of `SuperCrit.lean` symbol for symbol. Its residuals `resA`, `resB`, `resE1`, `resE2` are
instances of the generic ones here (`gA`, `gB`, `gE1`, `gE2`, `gLA`, `gMop`, over any commutative ring, with ε a ring
element) by `rfl` (`dict_resA`, ..., `dict_LA`), the coefficients `U0`, `q1`, `q2`, `p1`, `p2`, `x2` too (`dict_U0`, ...).
`zE1`, `zE2`, `zA`, `zB` are the same generic residuals over ℝ, with ε = 1/n, the coefficients written by the same
`cU0`, `cq1`, ... at (z, z⁻¹, β⁻¹, β′), `d` = ∂_z and `D` = ∂_τ at fixed z read as the numbers Ŷ_z, Ŷ_D. In the series
ring the factor ε multiplies n: ε(n − 1 + U) = 1 − ε + εU, and here ε = 1/n gives the same.
-/

open PowerSeries
open scoped PowerSeries

namespace DSS.ZEq

noncomputable section

open DSS.EEGMap

/-! ## Generic residuals -/

section Generic

variable {T : Type*} [CommRing T]

/-- Y-part of (A): `nzi Y + t Y_z − q1 Y + Y_D + q2 Y_z`, with nzi = −1/z, t = 2(z + 1). -/
def gLA (nzi t q1 q2 Y Yz YD : T) : T := nzi * Y + t * Yz - q1 * Y + YD + q2 * Yz

/-- 2S + 2(z + 1) S_z. -/
def gMop (two t S Sz : T) : T := two * S + t * Sz

/-- (A) times ε, left side minus right side. -/
def gA (e z Cc U S LAY MS : T) : T := e * (LAY - z * Cc * MS) - z * Cc * (1 - e + e * U) * S

/-- (B), left side minus right side. -/
def gB (x2 q2 two t nzi Cc U Y Yz S Sz SD : T) : T :=
  x2 * (gMop two t S Sz + SD + q2 * Sz) - Cc * (nzi * Y + t * Yz) - Cc * (U - 1) * Y

/-- E1, left side minus right side. -/
def gE1 (U0 t Cc Cz U : T) : T := U0 * Cc + t * Cz - Cc * U

/-- E2 times ε, left side minus right side. -/
def gE2 (e t p1 p2 Y U Uz S : T) : T := e * (t * Uz) - (1 - e + e * U) * (p1 * Y * Y + p2 * S * S - U)

/-- U₀ = (z + 1)/z. -/
def cU0 (z zi : T) : T := (z + 1) * zi

/-- (β′/β)(z + 1)/z. -/
def cq1 (bi Db z zi : T) : T := Db * bi * (z + 1) * zi

/-- 2(β′/β)(z + 1). -/
def cq2 (bi Db z : T) : T := 2 * Db * bi * (z + 1)

/-- (z + 1)/(β² z). -/
def cp1 (z zi bi : T) : T := (z + 1) * bi * bi * zi

/-- (z + 1)²/β⁴. -/
def cp2 (z bi : T) : T := (z + 1) ^ 2 * bi ^ 4

/-- x² = (z + 1)/β². -/
def cx2 (z bi : T) : T := (z + 1) * bi * bi

end Generic

/-! ## The residuals of `SuperCrit.lean` are instances of the generic ones -/

section Dictionary

open DSS.SuperCrit

variable {R : Type*} [CommRing R] [Algebra ℚ R] (s : Setup R)

theorem dict_U0 : U0 s = cU0 s.z s.zi := rfl

theorem dict_q1 : q1 s = cq1 s.bi (s.D s.b) s.z s.zi := rfl

theorem dict_q2 : q2 s = cq2 s.bi (s.D s.b) s.z := rfl

theorem dict_p1 : p1 s = cp1 s.z s.zi s.bi := rfl

theorem dict_p2 : p2 s = cp2 s.z s.bi := rfl

theorem dict_x2 : x2 s = cx2 s.z s.bi := rfl

theorem dict_LA (Y : R⟦X⟧) :
    LA s Y = gLA (C (-s.zi)) (C (2 * (s.z + 1))) (C (q1 s)) (C (q2 s)) Y (dS s.d Y) (dS s.D Y) := rfl

theorem dict_Mop (S : R⟦X⟧) : Mop s S = gMop (C 2) (C (2 * (s.z + 1))) S (dS s.d S) := rfl

theorem dict_resA (Y Cc U S : R⟦X⟧) : resA s Y Cc U S = gA X (C s.z) Cc U S (LA s Y) (Mop s S) := rfl

theorem dict_resB (Y Cc U S : R⟦X⟧) :
    resB s Y Cc U S = gB (C (x2 s)) (C (q2 s)) (C 2) (C (2 * (s.z + 1))) (C (-s.zi)) Cc U Y (dS s.d Y) S
      (dS s.d S) (dS s.D S) := rfl

theorem dict_resE1 (Cc U : R⟦X⟧) : resE1 s Cc U = gE1 (C (U0 s)) (C (2 * (s.z + 1))) Cc (dS s.d Cc) U := rfl

theorem dict_resE2 (Y U S : R⟦X⟧) :
    resE2 s Y U S = gE2 X (C (2 * (s.z + 1))) (C (p1 s)) (C (p2 s)) Y U (dS s.d U) S := rfl

end Dictionary

/-! ## The z-equations at a point -/

/-- E1 at (z, τ): Ĉ, Ĉ_z, Û. -/
def zE1 (z C Cz U : ℝ) : ℝ := gE1 (cU0 z z⁻¹) (2 * (z + 1)) C Cz U

/-- E2 times ε = 1/n at (z, τ). -/
def zE2 (n β z Y U Uz S : ℝ) : ℝ := gE2 n⁻¹ (2 * (z + 1)) (cp1 z z⁻¹ β⁻¹) (cp2 z β⁻¹) Y U Uz S

/-- (A) times ε = 1/n at (z, τ), Y_z and Y_D the derivatives of Ŷ, Ŝ_z that of Ŝ. -/
def zA (n β β' z Y Yz YD C U S Sz : ℝ) : ℝ :=
  gA n⁻¹ z C U S (gLA (-z⁻¹) (2 * (z + 1)) (cq1 β⁻¹ β' z z⁻¹) (cq2 β⁻¹ β' z) Y Yz YD) (gMop 2 (2 * (z + 1)) S Sz)

/-- (B) at (z, τ). -/
def zB (β β' z Y Yz C U S Sz SD : ℝ) : ℝ :=
  gB (cx2 z β⁻¹) (cq2 β⁻¹ β' z) 2 (2 * (z + 1)) (-z⁻¹) C U Y Yz S Sz SD

/-! ## The algebra of the four equations -/

theorem iff_of_eq_mul {a b k : ℝ} (hk : k ≠ 0) (h : a = k * b) : a = 0 ↔ b = 0 := by
  rw [h, mul_eq_zero]
  simp [hk]

theorem sqrt2_ne' : Real.sqrt 2 ≠ 0 := sqrt2_ne

/-- E1 = w · (the z-form), with c = w Ĉ and c_x = (z + 1)/(x w) (Ĉ + 2zĈ_z). -/
theorem core_E1 (x w z C Cz U : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hwz : w ^ 2 = z) :
    E1r x (w * C) ((z + 1) / (x * w) * (C + 2 * z * Cz)) U = w * zE1 z C Cz U := by
  subst hwz
  unfold E1r zE1 gE1 cU0
  field_simp

/-- E2 = n · (the z-form), with y = √2 (x/w) Ŷ, σ = √2 x² Ŝ, u_x = 2(z + 1) Û_z/x, and P's coefficients x²/z, x⁴. -/
theorem core_E2 (x w z n Y U Uz S : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hn : n ≠ 0) (hwz : w ^ 2 = z) :
    E2r x n U (2 * (z + 1) * Uz / x) (Real.sqrt 2 * (x / w) * Y) (Real.sqrt 2 * x ^ 2 * S)
      = n * gE2 n⁻¹ (2 * (z + 1)) (x ^ 2 * z⁻¹) (x ^ 4) Y U Uz S := by
  subst hwz
  simp only [E2r, gE2, mul_pow, div_pow, sqrt2_sq]
  field_simp

/-- (A) = (√2 x²/w) n · (the z-form). -/
theorem core_A (x w z n Y Yz YD C U S Sz q1 q2 : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hn : n ≠ 0) (hwz : w ^ 2 = z) :
    Ar x n (w * C) U (Real.sqrt 2 * (x / w) * Y) (Real.sqrt 2 / w * (-Y / z + 2 * (z + 1) * Yz))
        (Real.sqrt 2 * x / w * (YD - q1 * Y + q2 * Yz)) (Real.sqrt 2 * x ^ 2 * S)
        (Real.sqrt 2 * x * (2 * S + 2 * (z + 1) * Sz))
      = Real.sqrt 2 * x ^ 2 / w * n *
        gA n⁻¹ z C U S (gLA (-z⁻¹) (2 * (z + 1)) q1 q2 Y Yz YD) (gMop 2 (2 * (z + 1)) S Sz) := by
  subst hwz
  unfold Ar gA gLA gMop
  field_simp
  ring

/-- (B) = √2 x · (the z-form). -/
theorem core_B (x w z Y Yz C U S Sz SD q2 : ℝ) (hx : x ≠ 0) (hw : w ≠ 0) (hwz : w ^ 2 = z) :
    Br x (w * C) U (Real.sqrt 2 * (x / w) * Y) (Real.sqrt 2 / w * (-Y / z + 2 * (z + 1) * Yz))
        (Real.sqrt 2 * x ^ 2 * S) (Real.sqrt 2 * x * (2 * S + 2 * (z + 1) * Sz))
        (Real.sqrt 2 * x ^ 2 * (SD + q2 * Sz))
      = Real.sqrt 2 * x * gB (x ^ 2) q2 2 (2 * (z + 1)) (-z⁻¹) C U Y Yz S Sz SD := by
  subst hwz
  unfold Br gB gMop
  field_simp
  ring

/-! ## The fields and the two derivative rules -/

/-- z = β(τ)² x² − 1. -/
def zf (β : ℝ → ℝ) (x τ : ℝ) : ℝ := β τ ^ 2 * x ^ 2 - 1

/-- F is differentiable at (z, τ) with the partial derivatives F_z and F_D (∂_τ at fixed z). -/
def HasZD (F : ℝ → ℝ → ℝ) (Fz FD z τ : ℝ) : Prop :=
  HasFDerivAt (fun q : ℝ × ℝ => F q.1 q.2)
    (Fz • ContinuousLinearMap.fst ℝ ℝ ℝ + FD • ContinuousLinearMap.snd ℝ ℝ ℝ) (z, τ)

/-- y = √2 (x/w) Ŷ. -/
def yF (β : ℝ → ℝ) (Yh : ℝ → ℝ → ℝ) (x τ : ℝ) : ℝ :=
  Real.sqrt 2 * (x / Real.sqrt (zf β x τ)) * Yh (zf β x τ) τ

/-- c = w Ĉ. -/
def cF (β : ℝ → ℝ) (Ch : ℝ → ℝ → ℝ) (x τ : ℝ) : ℝ := Real.sqrt (zf β x τ) * Ch (zf β x τ) τ

/-- u = Û. -/
def uF (β : ℝ → ℝ) (Uh : ℝ → ℝ → ℝ) (x τ : ℝ) : ℝ := Uh (zf β x τ) τ

/-- σ = √2 x² Ŝ. -/
def sF (β : ℝ → ℝ) (Sh : ℝ → ℝ → ℝ) (x τ : ℝ) : ℝ := Real.sqrt 2 * x ^ 2 * Sh (zf β x τ) τ

/-- p = (σ + y)/2. -/
def pF (β : ℝ → ℝ) (Yh Sh : ℝ → ℝ → ℝ) (x τ : ℝ) : ℝ := (sF β Sh x τ + yF β Yh x τ) / 2

/-- m = (σ − y)/2. -/
def mF (β : ℝ → ℝ) (Yh Sh : ℝ → ℝ → ℝ) (x τ : ℝ) : ℝ := (sF β Sh x τ - yF β Yh x τ) / 2

/-- b = 1 + u/(n − 1). -/
def bF (β : ℝ → ℝ) (n : ℝ) (Uh : ℝ → ℝ → ℝ) (x τ : ℝ) : ℝ := 1 + uF β Uh x τ / (n - 1)

section Calculus

variable {β : ℝ → ℝ} {β' x τ : ℝ} {F : ℝ → ℝ → ℝ} {Fz FD : ℝ}

theorem hasDerivAt_zf_x (β : ℝ → ℝ) (x τ : ℝ) : HasDerivAt (fun x' => zf β x' τ) (2 * β τ ^ 2 * x) x := by
  have h := ((hasDerivAt_pow 2 x).const_mul (β τ ^ 2)).sub_const 1
  exact h.congr_deriv (by norm_num; ring)

theorem hasDerivAt_zf_t (hβ : HasDerivAt β β' τ) (x : ℝ) :
    HasDerivAt (fun τ' => zf β x τ') (2 * β τ * β' * x ^ 2) τ := by
  have h := ((hβ.pow 2).mul_const (x ^ 2)).sub_const 1
  exact h.congr_deriv (by norm_num)

theorem zf_ne (hz : 0 < zf β x τ) : x ≠ 0 := by
  rintro rfl
  unfold zf at hz
  norm_num at hz

theorem zf_beta_ne (hz : 0 < zf β x τ) : β τ ≠ 0 := by
  intro h
  unfold zf at hz
  rw [h] at hz
  norm_num at hz

theorem hasDerivAt_comp_x (β : ℝ → ℝ) (x τ : ℝ) (hF : HasZD F Fz FD (zf β x τ) τ) :
    HasDerivAt (fun x' => F (zf β x' τ) τ) (Fz * (2 * β τ ^ 2 * x)) x := by
  have h1 : HasDerivAt (fun x' => (zf β x' τ, τ)) (2 * β τ ^ 2 * x, 0) x :=
    (hasDerivAt_zf_x β x τ).prodMk (hasDerivAt_const x τ)
  have h2 := HasFDerivAt.comp_hasDerivAt (f := fun x' => (zf β x' τ, τ)) x hF h1
  simpa [HasZD, Function.comp_def] using h2

theorem hasDerivAt_comp_t (hβ : HasDerivAt β β' τ) (x : ℝ) (hF : HasZD F Fz FD (zf β x τ) τ) :
    HasDerivAt (fun τ' => F (zf β x τ') τ') (Fz * (2 * β τ * β' * x ^ 2) + FD) τ := by
  have h1 : HasDerivAt (fun τ' => (zf β x τ', τ')) (2 * β τ * β' * x ^ 2, 1) τ :=
    (hasDerivAt_zf_t hβ x).prodMk (hasDerivAt_id τ)
  have h2 := HasFDerivAt.comp_hasDerivAt (f := fun τ' => (zf β x τ', τ')) τ hF h1
  simpa [HasZD, Function.comp_def] using h2

/-- x ∂_x [F(z(x, τ), τ)] = 2(z + 1) F_z. -/
theorem x_dx_rule (hF : HasZD F Fz FD (zf β x τ) τ) :
    x * deriv (fun x' => F (zf β x' τ) τ) x = 2 * (zf β x τ + 1) * Fz := by
  rw [(hasDerivAt_comp_x β x τ hF).deriv]
  unfold zf
  ring

/-- ∂_τ at fixed x of F(z(x, τ), τ) is F_D + 2(β′/β)(z + 1) F_z. -/
theorem dt_rule (hβ : HasDerivAt β β' τ) (hβ0 : β τ ≠ 0) (hF : HasZD F Fz FD (zf β x τ) τ) :
    deriv (fun τ' => F (zf β x τ') τ') τ = FD + 2 * (β' / β τ) * (zf β x τ + 1) * Fz := by
  rw [(hasDerivAt_comp_t hβ x hF).deriv]
  unfold zf
  field_simp
  ring

theorem zf_facts (hz : 0 < zf β x τ) :
    √(zf β x τ) ≠ 0 ∧ √(zf β x τ) ^ 2 = zf β x τ ∧ β τ ^ 2 = (zf β x τ + 1) / x ^ 2 := by
  have hx := zf_ne hz
  refine ⟨(Real.sqrt_pos.mpr hz).ne', Real.sq_sqrt hz.le, ?_⟩
  field_simp
  unfold zf
  ring

/-- y_x = (√2/w)(−Ŷ/z + 2(z + 1)Ŷ_z). -/
theorem hasDerivAt_yF_x (β : ℝ → ℝ) (x τ : ℝ) {Yh : ℝ → ℝ → ℝ} {Yz YD : ℝ} (hz : 0 < zf β x τ)
    (hY : HasZD Yh Yz YD (zf β x τ) τ) :
    HasDerivAt (fun x' => yF β Yh x' τ)
      (Real.sqrt 2 / √(zf β x τ) *
        (-Yh (zf β x τ) τ / zf β x τ + 2 * (zf β x τ + 1) * Yz)) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hsq := (hasDerivAt_zf_x β x τ).sqrt hz.ne'
  have hd := (hasDerivAt_id' x).div hsq hw
  have hm := (hd.const_mul (Real.sqrt 2)).mul (hasDerivAt_comp_x β x τ hY)
  refine hm.congr_deriv ?_
  simp only [Pi.div_apply]
  rw [hB]
  generalize Yh (zf β x τ) τ = Y
  generalize √(zf β x τ) = w at hw hw2 ⊢
  generalize zf β x τ = Z at hw2 hz ⊢
  subst hw2
  field_simp
  ring

/-- y_τ = (√2 x/w)(Ŷ_D − q₁Ŷ + q₂Ŷ_z). -/
theorem hasDerivAt_yF_t {β' : ℝ} (hβ : HasDerivAt β β' τ) (x : ℝ) {Yh : ℝ → ℝ → ℝ} {Yz YD : ℝ}
    (hz : 0 < zf β x τ) (hY : HasZD Yh Yz YD (zf β x τ) τ) :
    HasDerivAt (fun τ' => yF β Yh x τ')
      (Real.sqrt 2 * x / √(zf β x τ) *
        (YD - cq1 (β τ)⁻¹ β' (zf β x τ) (zf β x τ)⁻¹ * Yh (zf β x τ) τ + cq2 (β τ)⁻¹ β' (zf β x τ) * Yz)) τ := by
  have hx := zf_ne hz
  have hb0 := zf_beta_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hsq := (hasDerivAt_zf_t hβ x).sqrt hz.ne'
  have hd := (hasDerivAt_const τ x).div hsq hw
  have hm := (hd.const_mul (Real.sqrt 2)).mul (hasDerivAt_comp_t hβ x hY)
  refine hm.congr_deriv ?_
  have hq : 2 * β τ * β' * x ^ 2 = 2 * β' * (β τ)⁻¹ * (zf β x τ + 1) := by
    unfold zf
    field_simp
    ring
  rw [hq]
  simp only [Pi.div_apply]
  unfold cq1 cq2
  generalize Yh (zf β x τ) τ = Y
  generalize √(zf β x τ) = w at hw hw2 ⊢
  generalize zf β x τ = Z at hw2 hz ⊢
  subst hw2
  field_simp
  ring

/-- c_x = (z + 1)/(x w) (Ĉ + 2zĈ_z). -/
theorem hasDerivAt_cF_x (β : ℝ → ℝ) (x τ : ℝ) {Ch : ℝ → ℝ → ℝ} {Cz CD : ℝ} (hz : 0 < zf β x τ)
    (hC : HasZD Ch Cz CD (zf β x τ) τ) :
    HasDerivAt (fun x' => cF β Ch x' τ)
      ((zf β x τ + 1) / (x * √(zf β x τ)) * (Ch (zf β x τ) τ + 2 * zf β x τ * Cz)) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hsq := (hasDerivAt_zf_x β x τ).sqrt hz.ne'
  have hm := hsq.mul (hasDerivAt_comp_x β x τ hC)
  refine hm.congr_deriv ?_
  rw [hB]
  generalize Ch (zf β x τ) τ = C
  generalize √(zf β x τ) = w at hw hw2 ⊢
  generalize zf β x τ = Z at hw2 hz ⊢
  subst hw2
  field_simp

/-- u_x = 2(z + 1) Û_z/x. -/
theorem hasDerivAt_uF_x (β : ℝ → ℝ) (x τ : ℝ) {Uh : ℝ → ℝ → ℝ} {Uz UD : ℝ} (hz : 0 < zf β x τ)
    (hU : HasZD Uh Uz UD (zf β x τ) τ) :
    HasDerivAt (fun x' => uF β Uh x' τ) (2 * (zf β x τ + 1) * Uz / x) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  refine (hasDerivAt_comp_x β x τ hU).congr_deriv ?_
  rw [hB]
  field_simp

/-- σ_x = √2 x (2Ŝ + 2(z + 1)Ŝ_z). -/
theorem hasDerivAt_sF_x (β : ℝ → ℝ) (x τ : ℝ) {Sh : ℝ → ℝ → ℝ} {Sz SD : ℝ} (hz : 0 < zf β x τ)
    (hS : HasZD Sh Sz SD (zf β x τ) τ) :
    HasDerivAt (fun x' => sF β Sh x' τ)
      (Real.sqrt 2 * x * (2 * Sh (zf β x τ) τ + 2 * (zf β x τ + 1) * Sz)) x := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, hB⟩ := zf_facts hz
  have hm := ((hasDerivAt_pow 2 x).const_mul (Real.sqrt 2)).mul (hasDerivAt_comp_x β x τ hS)
  refine hm.congr_deriv ?_
  rw [hB]
  norm_num
  field_simp

/-- σ_τ = √2 x² (Ŝ_D + q₂Ŝ_z). -/
theorem hasDerivAt_sF_t {β' : ℝ} (hβ : HasDerivAt β β' τ) (x : ℝ) {Sh : ℝ → ℝ → ℝ} {Sz SD : ℝ}
    (hz : 0 < zf β x τ) (hS : HasZD Sh Sz SD (zf β x τ) τ) :
    HasDerivAt (fun τ' => sF β Sh x τ')
      (Real.sqrt 2 * x ^ 2 * (SD + cq2 (β τ)⁻¹ β' (zf β x τ) * Sz)) τ := by
  have hx := zf_ne hz
  have hb0 := zf_beta_ne hz
  have hm := (hasDerivAt_const τ (Real.sqrt 2 * x ^ 2)).mul (hasDerivAt_comp_t hβ x hS)
  refine hm.congr_deriv ?_
  have hq : 2 * β τ * β' * x ^ 2 = 2 * β' * (β τ)⁻¹ * (zf β x τ + 1) := by
    unfold zf
    field_simp
    ring
  rw [hq]
  unfold cq2
  ring

end Calculus

/-! ## The equations -/

theorem cx2_eq {β : ℝ → ℝ} {x τ : ℝ} (hz : 0 < zf β x τ) : cx2 (zf β x τ) (β τ)⁻¹ = x ^ 2 := by
  have hb0 := zf_beta_ne hz
  unfold cx2 zf
  field_simp
  ring

theorem cp1_eq {β : ℝ → ℝ} {x τ : ℝ} (hz : 0 < zf β x τ) : cp1 (zf β x τ) (zf β x τ)⁻¹ (β τ)⁻¹ = x ^ 2 * (zf β x τ)⁻¹ := by
  have hb0 := zf_beta_ne hz
  have hz0 := hz.ne'
  unfold cp1 zf at *
  field_simp
  ring

theorem cp2_eq {β : ℝ → ℝ} {x τ : ℝ} (hz : 0 < zf β x τ) : cp2 (zf β x τ) (β τ)⁻¹ = x ^ 4 := by
  have hb0 := zf_beta_ne hz
  unfold cp2 zf
  field_simp
  ring

/-- **The change of variables.** At a point (x, τ) with z = β(τ)² x² − 1 > 0, for β differentiable at τ and
Ŷ, Ĉ, Û, Ŝ differentiable at (z, τ), n ≠ 0, 1: the paper's four equations (eq:E12–eq:E4, with ∂_τ for ω ∂_θ) for
p = (σ + y)/2, m = (σ − y)/2, b = 1 + u/(n − 1) and c, with y = √2 (x/w) Ŷ, c = w Ĉ, u = Û, σ = √2 x² Ŝ, hold exactly
when the four z-equations `zE1`, `zE2`, `zA`, `zB` (the instances of `SuperCrit.lean`'s residuals at ε = 1/n) vanish. -/
theorem zvars_iff (n β' x τ : ℝ) {β : ℝ → ℝ} {Yh Ch Uh Sh : ℝ → ℝ → ℝ} {Yz YD Cz CD Uz UD Sz SD : ℝ}
    (hn0 : n ≠ 0) (hn1 : n ≠ 1) (hz : 0 < zf β x τ) (hβ : HasDerivAt β β' τ)
    (hY : HasZD Yh Yz YD (zf β x τ) τ) (hC : HasZD Ch Cz CD (zf β x τ) τ)
    (hU : HasZD Uh Uz UD (zf β x τ) τ) (hS : HasZD Sh Sz SD (zf β x τ) τ) :
    (PE1 x n (cF β Ch x τ) (deriv (fun x' => cF β Ch x' τ) x) (bF β n Uh x τ) ∧
      PE2 x n (bF β n Uh x τ) (deriv (fun x' => bF β n Uh x' τ) x) (pF β Yh Sh x τ) (mF β Yh Sh x τ) ∧
      PE3 x n (cF β Ch x τ) (bF β n Uh x τ) (pF β Yh Sh x τ) (deriv (fun x' => pF β Yh Sh x' τ) x)
        (deriv (fun τ' => pF β Yh Sh x τ') τ) (mF β Yh Sh x τ) ∧
      PE4 x n (cF β Ch x τ) (bF β n Uh x τ) (pF β Yh Sh x τ) (mF β Yh Sh x τ)
        (deriv (fun x' => mF β Yh Sh x' τ) x) (deriv (fun τ' => mF β Yh Sh x τ') τ)) ↔
      (zE1 (zf β x τ) (Ch (zf β x τ) τ) Cz (Uh (zf β x τ) τ) = 0 ∧
        zE2 n (β τ) (zf β x τ) (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz (Sh (zf β x τ) τ) = 0 ∧
        zA n (β τ) β' (zf β x τ) (Yh (zf β x τ) τ) Yz YD (Ch (zf β x τ) τ) (Uh (zf β x τ) τ)
          (Sh (zf β x τ) τ) Sz = 0 ∧
        zB (β τ) β' (zf β x τ) (Yh (zf β x τ) τ) Yz (Ch (zf β x τ) τ) (Uh (zf β x τ) τ) (Sh (zf β x τ) τ) Sz SD
          = 0) := by
  have hx := zf_ne hz
  obtain ⟨hw, hw2, -⟩ := zf_facts hz
  have dy_x := hasDerivAt_yF_x β x τ hz hY
  have dy_t := hasDerivAt_yF_t hβ x hz hY
  have dc_x := hasDerivAt_cF_x β x τ hz hC
  have du_x := hasDerivAt_uF_x β x τ hz hU
  have ds_x := hasDerivAt_sF_x β x τ hz hS
  have ds_t := hasDerivAt_sF_t hβ x hz hS
  have dp_x : HasDerivAt (fun x' => pF β Yh Sh x' τ) _ x := (ds_x.add dy_x).div_const 2
  have dp_t : HasDerivAt (fun τ' => pF β Yh Sh x τ') _ τ := (ds_t.add dy_t).div_const 2
  have dm_x : HasDerivAt (fun x' => mF β Yh Sh x' τ) _ x := (ds_x.sub dy_x).div_const 2
  have dm_t : HasDerivAt (fun τ' => mF β Yh Sh x τ') _ τ := (ds_t.sub dy_t).div_const 2
  have db_x : HasDerivAt (fun x' => bF β n Uh x' τ) _ x := (du_x.div_const (n - 1)).const_add 1
  rw [dp_x.deriv, dp_t.deriv, dm_x.deriv, dm_t.deriv, db_x.deriv, dc_x.deriv]
  refine Iff.trans (sumdiff_ysu x n (cF β Ch x τ) _ (uF β Uh x τ) _ (yF β Yh x τ) _ _ (sF β Sh x τ) _ _ hn1) ?_
  have e1 := core_E1 x (√(zf β x τ)) (zf β x τ) (Ch (zf β x τ) τ) Cz (Uh (zf β x τ) τ) hx hw hw2
  have e2 := core_E2 x (√(zf β x τ)) (zf β x τ) n (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz
    (Sh (zf β x τ) τ) hx hw hn0 hw2
  have e3 := core_A x (√(zf β x τ)) (zf β x τ) n (Yh (zf β x τ) τ) Yz YD (Ch (zf β x τ) τ)
    (Uh (zf β x τ) τ) (Sh (zf β x τ) τ) Sz (cq1 (β τ)⁻¹ β' (zf β x τ) (zf β x τ)⁻¹)
    (cq2 (β τ)⁻¹ β' (zf β x τ)) hx hw hn0 hw2
  have e4 := core_B x (√(zf β x τ)) (zf β x τ) (Yh (zf β x τ) τ) Yz (Ch (zf β x τ) τ) (Uh (zf β x τ) τ)
    (Sh (zf β x τ) τ) Sz SD (cq2 (β τ)⁻¹ β' (zf β x τ)) hx hw hw2
  have k2 : zE2 n (β τ) (zf β x τ) (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz (Sh (zf β x τ) τ)
      = gE2 n⁻¹ (2 * (zf β x τ + 1)) (x ^ 2 * (zf β x τ)⁻¹) (x ^ 4) (Yh (zf β x τ) τ) (Uh (zf β x τ) τ) Uz
        (Sh (zf β x τ) τ) := by
    unfold zE2
    rw [cp1_eq hz, cp2_eq hz]
  have k4 : zB (β τ) β' (zf β x τ) (Yh (zf β x τ) τ) Yz (Ch (zf β x τ) τ) (Uh (zf β x τ) τ) (Sh (zf β x τ) τ) Sz SD
      = gB (x ^ 2) (cq2 (β τ)⁻¹ β' (zf β x τ)) 2 (2 * (zf β x τ + 1)) (-(zf β x τ)⁻¹) (Ch (zf β x τ) τ)
        (Uh (zf β x τ) τ) (Yh (zf β x τ) τ) Yz (Sh (zf β x τ) τ) Sz SD := by
    unfold zB
    rw [cx2_eq hz]
  rw [k2, k4]
  unfold zA
  unfold cF uF yF sF
  have hkA : Real.sqrt 2 * x ^ 2 / √(zf β x τ) * n ≠ 0 :=
    mul_ne_zero (div_ne_zero (mul_ne_zero sqrt2_ne (pow_ne_zero 2 hx)) hw) hn0
  have hkB : Real.sqrt 2 * x ≠ 0 := mul_ne_zero sqrt2_ne hx
  rw [iff_of_eq_mul hw e1, iff_of_eq_mul hn0 e2, iff_of_eq_mul hkA e3, iff_of_eq_mul hkB e4]

/-! ## Controls -/

/-- Control of `x_dx_rule`: without the factor 2, for β = 1, F(z, τ) = z at x = 1 (the derivative is 2). -/
theorem control_x_dx :
    ¬ ∀ x : ℝ, x * deriv (fun x' => zf (fun _ => (1 : ℝ)) x' 0) x = (zf (fun _ => (1 : ℝ)) x 0 + 1) * 1 := by
  intro h
  have h1 := h 1
  rw [(hasDerivAt_zf_x (fun _ => (1 : ℝ)) 1 0).deriv] at h1
  norm_num [zf] at h1

/-- Control of `dt_rule`: without the β′ term, for β = id, F(z, τ) = z at x = τ = 1 (F_D = 0, the derivative is 2). -/
theorem control_dt : ¬ deriv (fun τ' => zf id 1 τ') 1 = 0 := by
  rw [(hasDerivAt_zf_t (hasDerivAt_id (1 : ℝ)) 1).deriv]
  norm_num

/-- Control of `zvars_iff`'s E1: with U₀ = 1/z for (z + 1)/z the residual changes, at z = C = 1, C_z = U = 0. -/
theorem control_zE1 : ¬ ∀ z C Cz U : ℝ, gE1 z⁻¹ (2 * (z + 1)) C Cz U = zE1 z C Cz U := by
  intro h
  have := h 1 1 0 0
  norm_num [zE1, gE1, cU0] at this

/-- Control of `zA`: with ε = 1 for ε = 1/n, at n = 2, β = z = C = S = 1, β′ = 0 and the rest 0 (−3/2 against −2). -/
theorem control_eps : ¬ ∀ n : ℝ, zA n 1 0 1 0 0 0 1 0 1 0 = zA 1 1 0 1 0 0 0 1 0 1 0 := by
  intro h
  have := h 2
  norm_num [zA, gA, gLA, gMop, cq1, cq2] at this

end

end DSS.ZEq
