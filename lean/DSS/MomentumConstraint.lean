import Mathlib

/-!
# The momentum constraint in the Choptuik form and the Gundlach form (notes/LIT_GAPS_DSS.md §2; #1130)

The notes and the solvers call these two form A and form S.

Variables of `solver/dss.py` and `hp/src/model.rs`: n = D − 2, x = r/(−t), τ = −ln(−t), fields p, m, a, c, and

  H_rhs = ½[p² + m² + (n − 1)(1 − a²)],   flux = c (p² − m²)/(2x).

Einstein's two constraints are x a_x/a = H_rhs (Hamiltonian) and (a_τ + x a_x)/a = flux (momentum).

Each PDE identity is stated in jet variables: every partial derivative at the point is an independent real number,
and the equations, with the differential consequences used, are hypotheses. A name ending in `τ` or `x` is that
partial derivative; `aτx` is the mixed one, ∂_x a_τ = ∂_τ a_x. The x-equations of c, p and m are those of
`solver/lit_gaps_dss/mc_check.py`, multiplied by x (x − c), x (x + c) and x, so that x = ±c needs no exclusion.

Each identity has a control: a mutated statement shown false at one rational point. The point satisfies every
hypothesis of the mutated statement, so it also shows that those hypotheses can be met.
-/

namespace DSS.MomentumConstraint

open Filter Topology

noncomputable section

/-- H_rhs = ½[p² + m² + (n − 1)(1 − a²)], the right-hand side of the Hamiltonian constraint x a_x/a = H_rhs. -/
def hrhs (n p m a : ℝ) : ℝ := (p ^ 2 + m ^ 2 + (n - 1) * (1 - a ^ 2)) / 2

/-- ∂_τ H_rhs by the chain rule, from the jets p_τ, m_τ, a_τ (`hasDerivAt_hrhsτ` proves it is the derivative). -/
def hrhsτ (n p m a pτ mτ aτ : ℝ) : ℝ := p * pτ + m * mτ - (n - 1) * a * aτ

/-- ∂_x H_rhs by the chain rule, from the jets p_x, m_x, a_x (`hasDerivAt_hrhs` proves it is the derivative). -/
def hrhsx (n p m a px mx ax : ℝ) : ℝ := p * px + m * mx - (n - 1) * a * ax

/-- flux = c (p² − m²)/(2x), the right-hand side of the momentum constraint (a_τ + x a_x)/a = flux. -/
def flux (x p m c : ℝ) : ℝ := c * (p ^ 2 - m ^ 2) / (2 * x)

/-- ∂_x flux by the chain rule, from the jets p_x, m_x, c_x (`hasDerivAt_flux` proves it is the derivative). -/
def fluxx (x p m c px mx cx : ℝ) : ℝ :=
  cx * (p ^ 2 - m ^ 2) / (2 * x) + c * (p * px - m * mx) / x - c * (p ^ 2 - m ^ 2) / (2 * x ^ 2)

/-- The x-equation of c (both forms): x c_x = (n − 1) c (a² − 1), i.e. x c_x = G with B = 1/a². -/
def ceq (n x a c cx : ℝ) : Prop := x * cx = (n - 1) * c * (a ^ 2 - 1)

/-- The x-equation of p (both forms), `mc_check.py`'s p_x times x (x − c). -/
def peq (n x p m c pτ px cx : ℝ) : Prop :=
  x * (x - c) * px = -x * pτ + x * cx * p - c * p + n * c * (p + m) / 2

/-- The x-equation of m (both forms), `mc_check.py`'s m_x times x (x + c). -/
def meq (n x p m c mτ mx cx : ℝ) : Prop :=
  x * (x + c) * mx = -x * mτ - x * cx * m + c * m - n * c * (p + m) / 2

/-! ## 1. The Choptuik form: the momentum residual obeys x E_x = −(n − 1) a² E -/

/-- The Choptuik form's momentum residual E = (a_τ + x a_x)/a − flux. -/
def resA (x p m a c aτ ax : ℝ) : ℝ := (aτ + x * ax) / a - flux x p m c

/-- ∂_x E by the chain rule (`hasDerivAt_resA` proves it is the derivative). -/
def resAx (x p m a c aτ ax px mx cx aτx axx : ℝ) : ℝ :=
  (aτx + ax + x * axx) / a - (aτ + x * ax) * ax / a ^ 2 - fluxx x p m c px mx cx

/-- **Choptuik form identity.** Along the Choptuik form's x-equations, with the Hamiltonian constraint x a_x = a H_rhs
integrated for a (`ha`), its x-derivative (`hax`) and its τ-derivative (`haτ`, where ∂_x a_τ = ∂_τ a_x), the momentum
residual E = (a_τ + x a_x)/a − flux satisfies x E_x = −(n − 1) a² E. Replaces check A of `mc_check.py`. -/
theorem choptuik_identity (n x p m a c pτ mτ aτ px mx ax cx aτx axx : ℝ) (hx : x ≠ 0) (ha0 : a ≠ 0)
    (hc : ceq n x a c cx) (hp : peq n x p m c pτ px cx) (hm : meq n x p m c mτ mx cx)
    (ha : x * ax = a * hrhs n p m a)
    (hax : ax + x * axx = ax * hrhs n p m a + a * hrhsx n p m a px mx ax)
    (haτ : x * aτx = aτ * hrhs n p m a + a * hrhsτ n p m a pτ mτ aτ) :
    x * resAx x p m a c aτ ax px mx cx aτx axx = -(n - 1) * a ^ 2 * resA x p m a c aτ ax := by
  unfold ceq peq meq at *
  unfold resAx resA fluxx flux
  unfold hrhs hrhsx hrhsτ at *
  linear_combination (norm := skip) (x / a) * hax + (1 / a) * haτ + (p / x) * hp + (m / x) * hm
    - ((aτ + x * ax) / a ^ 2) * ha + ((p - m) * (p + m) / (2 * x)) * hc
  field_simp
  ring

/-! ## 2. The Gundlach form: the Hamiltonian residual obeys H_τ = (n − 1) a² H -/

/-- The Gundlach form's Hamiltonian residual H = x a_x/a − H_rhs. -/
def resS (n x p m a ax : ℝ) : ℝ := x * ax / a - hrhs n p m a

/-- ∂_τ H by the chain rule, with a_{xτ} = `aτx` (`hasDerivAt_resS` proves it is the derivative). -/
def resSτ (n x p m a pτ mτ aτ ax aτx : ℝ) : ℝ :=
  x * aτx / a - x * ax * aτ / a ^ 2 - hrhsτ n p m a pτ mτ aτ

/-- **Gundlach form identity.** Along the Gundlach form's x-equations of c, p and m, with a slaved at each x by the
momentum constraint with a_x replaced by H_rhs, a_τ/a = flux − H_rhs (`hs`, times a), and the x-derivative of that
slaving (`hsx`, where ∂_x a_τ = ∂_τ a_x), the Hamiltonian residual H = x a_x/a − H_rhs satisfies H_τ = (n − 1) a² H.
Here a_x is free. Replaces check S of `mc_check.py`. -/
theorem gundlach_identity (n x p m a c pτ mτ aτ px mx ax cx aτx : ℝ) (hx : x ≠ 0) (ha0 : a ≠ 0)
    (hc : ceq n x a c cx) (hp : peq n x p m c pτ px cx) (hm : meq n x p m c mτ mx cx)
    (hs : aτ = a * (flux x p m c - hrhs n p m a))
    (hsx : aτx = ax * (flux x p m c - hrhs n p m a)
      + a * (fluxx x p m c px mx cx - hrhsx n p m a px mx ax)) :
    resSτ n x p m a pτ mτ aτ ax aτx = (n - 1) * a ^ 2 * resS n x p m a ax := by
  unfold ceq peq meq at *
  unfold resSτ resS
  unfold fluxx flux hrhs hrhsx hrhsτ at *
  linear_combination (norm := skip) (x / a) * hsx - (p / x) * hp - (m / x) * hm
    - ((x * ax - (n - 1) * a ^ 3) / a ^ 2) * hs - ((p - m) * (p + m) / (2 * x)) * hc
  field_simp
  ring

/-! ## 3. The Gundlach form's slaving in terms of B = 1/a² -/

/-- q = ((x − c) p² + (x + c) m²)/x. -/
def qS (x p m c : ℝ) : ℝ := ((x - c) * p ^ 2 + (x + c) * m ^ 2) / x

/-- **Slaving forms.** With B = 1/a² and B_τ = −2 a_τ/a³ (its chain rule; B_τ = ω B_θ), the three forms of the
Gundlach form's slaving are equivalent: a_τ/a = flux − H_rhs, ω B_θ = [(n − 1) + q] B − (n − 1), and (ω∂_θ − (n − 1) −
q)(B − 1) = q. Replaces the slaving of `mc_check.py` (the Gundlach form) against notes/LIT_GAPS_DSS.md §2 (S) and
`derive_s.py`'s E5 and check 1. -/
theorem slaving_forms (n x p m a c aτ B Bτ : ℝ) (hx : x ≠ 0) (ha0 : a ≠ 0) (hB : B = 1 / a ^ 2)
    (hBτ : Bτ = -2 * aτ / a ^ 3) :
    (aτ / a = flux x p m c - hrhs n p m a ↔ Bτ = ((n - 1) + qS x p m c) * B - (n - 1)) ∧
      (Bτ = ((n - 1) + qS x p m c) * B - (n - 1) ↔
        Bτ - ((n - 1) + qS x p m c) * (B - 1) = qS x p m c) := by
  have key : Bτ - (((n - 1) + qS x p m c) * B - (n - 1))
      = (-2 / a ^ 2) * (aτ / a - (flux x p m c - hrhs n p m a)) := by
    subst hB hBτ
    unfold qS flux hrhs
    field_simp
    ring
  have h2 : (-2 / a ^ 2 : ℝ) ≠ 0 := by
    have : a ^ 2 ≠ 0 := pow_ne_zero 2 ha0
    exact div_ne_zero (by norm_num) this
  refine ⟨⟨fun h => ?_, fun h => ?_⟩, ⟨fun h => ?_, fun h => ?_⟩⟩
  · have : Bτ - (((n - 1) + qS x p m c) * B - (n - 1)) = 0 := by rw [key, h, sub_self, mul_zero]
    linarith
  · have h0 : (-2 / a ^ 2) * (aτ / a - (flux x p m c - hrhs n p m a)) = 0 := by rw [← key, h, sub_self]
    rcases mul_eq_zero.mp h0 with h' | h'
    · exact absurd h' h2
    · linarith
  · linear_combination h
  · linear_combination h

/-- B = 1/a² has τ-derivative −2 a_τ/a³: the chain rule assumed by `slaving_forms`. -/
theorem hasDerivAt_B {A : ℝ → ℝ} {τ aτ : ℝ} (hA : HasDerivAt A aτ τ) (ha0 : A τ ≠ 0) :
    HasDerivAt (fun s => 1 / A s ^ 2) (-2 * aτ / A τ ^ 3) τ := by
  have h := (hasDerivAt_const τ (1 : ℝ)).fun_div (hA.fun_pow 2) (pow_ne_zero 2 ha0)
  convert h using 1
  field_simp
  ring

/-! ## The derivatives in the conclusions are the chain rule -/

/-- `resAx` is the x-derivative of the Choptuik form's residual, for differentiable fields of x (τ fixed). `Aτ` is a_τ
and `Ax` is a_x as functions of x; a's derivative is `Ax x`. -/
theorem hasDerivAt_resA {P M A C Aτ Ax : ℝ → ℝ} {x px mx cx aτx axx : ℝ} (hx : x ≠ 0) (ha0 : A x ≠ 0)
    (hP : HasDerivAt P px x) (hM : HasDerivAt M mx x) (hA : HasDerivAt A (Ax x) x) (hC : HasDerivAt C cx x)
    (hAτ : HasDerivAt Aτ aτx x) (hAx : HasDerivAt Ax axx x) :
    HasDerivAt (fun y => resA y (P y) (M y) (A y) (C y) (Aτ y) (Ax y))
      (resAx x (P x) (M x) (A x) (C x) (Aτ x) (Ax x) px mx cx aτx axx) x := by
  have h1 := (hAτ.fun_add ((hasDerivAt_id' x).fun_mul hAx)).fun_div hA ha0
  have h2 := (hC.fun_mul ((hP.fun_pow 2).fun_sub (hM.fun_pow 2))).fun_div
    ((hasDerivAt_id' x).const_mul 2) (mul_ne_zero two_ne_zero hx)
  convert h1.fun_sub h2 using 1
  · rfl
  unfold resAx fluxx
  field_simp
  ring

/-- `resSτ` is the τ-derivative of the Gundlach form's residual, for differentiable fields of τ (x fixed). `Ax` is a_x
as a function of τ, and its τ-derivative is a_{xτ} = `aτx`. -/
theorem hasDerivAt_resS {P M A Ax : ℝ → ℝ} {n x τ pτ mτ aτ aτx : ℝ} (ha0 : A τ ≠ 0)
    (hP : HasDerivAt P pτ τ) (hM : HasDerivAt M mτ τ) (hA : HasDerivAt A aτ τ) (hAx : HasDerivAt Ax aτx τ) :
    HasDerivAt (fun s => resS n x (P s) (M s) (A s) (Ax s))
      (resSτ n x (P τ) (M τ) (A τ) pτ mτ aτ (Ax τ) aτx) τ := by
  have h1 := (hAx.const_mul x).fun_div hA ha0
  have h2 := (((hP.fun_pow 2).fun_add (hM.fun_pow 2)).fun_add
    ((hA.fun_pow 2).const_sub 1 |>.const_mul (n - 1))).div_const 2
  convert h1.fun_sub h2 using 1
  · rfl
  unfold resSτ hrhsτ
  field_simp
  ring

/-- `hrhsx` is the derivative of H_rhs along one variable, x or τ, for differentiable fields of that variable. -/
theorem hasDerivAt_hrhs {P M A : ℝ → ℝ} {n y pd md ad : ℝ} (hP : HasDerivAt P pd y)
    (hM : HasDerivAt M md y) (hA : HasDerivAt A ad y) :
    HasDerivAt (fun s => hrhs n (P s) (M s) (A s)) (hrhsx n (P y) (M y) (A y) pd md ad) y := by
  have h := (((hP.fun_pow 2).fun_add (hM.fun_pow 2)).fun_add
    ((hA.fun_pow 2).const_sub 1 |>.const_mul (n - 1))).div_const 2
  convert h using 1
  · rfl
  unfold hrhsx
  field_simp
  ring

/-- `hrhsτ` is the τ-derivative of H_rhs (the same formula as `hrhsx`). -/
theorem hasDerivAt_hrhsτ {P M A : ℝ → ℝ} {n τ pτ mτ aτ : ℝ} (hP : HasDerivAt P pτ τ)
    (hM : HasDerivAt M mτ τ) (hA : HasDerivAt A aτ τ) :
    HasDerivAt (fun s => hrhs n (P s) (M s) (A s)) (hrhsτ n (P τ) (M τ) (A τ) pτ mτ aτ) τ :=
  hasDerivAt_hrhs hP hM hA

/-- `fluxx` is the x-derivative of flux = c (p² − m²)/(2x), for differentiable fields of x and x ≠ 0. -/
theorem hasDerivAt_flux {P M C : ℝ → ℝ} {x px mx cx : ℝ} (hx : x ≠ 0) (hP : HasDerivAt P px x)
    (hM : HasDerivAt M mx x) (hC : HasDerivAt C cx x) :
    HasDerivAt (fun y => flux y (P y) (M y) (C y)) (fluxx x (P x) (M x) (C x) px mx cx) x := by
  have h := (hC.fun_mul ((hP.fun_pow 2).fun_sub (hM.fun_pow 2))).fun_div
    ((hasDerivAt_id' x).const_mul 2) (mul_ne_zero two_ne_zero hx)
  convert h using 1
  · rfl
  unfold fluxx
  field_simp
  ring

/-! ## The differential consequences are derivatives of the equations -/

/-- `choptuik_identity`'s `hax` is the x-derivative of the Hamiltonian constraint: if y a_x(y) = a(y) H_rhs(y) at every
y near x (τ fixed), then a_x + x a_xx = a_x H_rhs + a ∂_x H_rhs at x. -/
theorem choptuik_hax {P M A Ax : ℝ → ℝ} {n x px mx axx : ℝ} (hP : HasDerivAt P px x)
    (hM : HasDerivAt M mx x) (hA : HasDerivAt A (Ax x) x) (hAx : HasDerivAt Ax axx x)
    (ha : ∀ᶠ y in 𝓝 x, y * Ax y = A y * hrhs n (P y) (M y) (A y)) :
    Ax x + x * axx = Ax x * hrhs n (P x) (M x) (A x) + A x * hrhsx n (P x) (M x) (A x) px mx (Ax x) := by
  have h := ((hasDerivAt_id' x).fun_mul hAx).unique
    ((hA.fun_mul (hasDerivAt_hrhs hP hM hA)).congr_of_eventuallyEq ha)
  linear_combination h

/-- `choptuik_identity`'s `haτ` is the τ-derivative of the Hamiltonian constraint at fixed x: if x a_x(s) = a(s)
H_rhs(s) at every s near τ, and a_x has τ-derivative a_xτ, then x a_xτ = a_τ H_rhs + a ∂_τ H_rhs at τ. -/
theorem choptuik_haτ {P M A Ax : ℝ → ℝ} {n x τ pτ mτ aτ axτ : ℝ} (hP : HasDerivAt P pτ τ)
    (hM : HasDerivAt M mτ τ) (hA : HasDerivAt A aτ τ) (hAx : HasDerivAt Ax axτ τ)
    (ha : ∀ᶠ s in 𝓝 τ, x * Ax s = A s * hrhs n (P s) (M s) (A s)) :
    x * axτ = aτ * hrhs n (P τ) (M τ) (A τ) + A τ * hrhsτ n (P τ) (M τ) (A τ) pτ mτ aτ :=
  (hAx.const_mul x).unique ((hA.fun_mul (hasDerivAt_hrhsτ hP hM hA)).congr_of_eventuallyEq ha)

/-- `gundlach_identity`'s `hsx` is the x-derivative of the slaving: if a_τ(y) = a(y) (flux − H_rhs)(y) at every y near x
(τ fixed), and a_τ has x-derivative a_τx, then a_τx = a_x (flux − H_rhs) + a ∂_x(flux − H_rhs) at x. -/
theorem gundlach_hsx {P M A C Aτ : ℝ → ℝ} {n x px mx ax cx aτx : ℝ} (hx : x ≠ 0) (hP : HasDerivAt P px x)
    (hM : HasDerivAt M mx x) (hA : HasDerivAt A ax x) (hC : HasDerivAt C cx x) (hAτ : HasDerivAt Aτ aτx x)
    (hs : ∀ᶠ y in 𝓝 x, Aτ y = A y * (flux y (P y) (M y) (C y) - hrhs n (P y) (M y) (A y))) :
    aτx = ax * (flux x (P x) (M x) (C x) - hrhs n (P x) (M x) (A x))
      + A x * (fluxx x (P x) (M x) (C x) px mx cx - hrhsx n (P x) (M x) (A x) px mx ax) :=
  hAτ.unique ((hA.fun_mul ((hasDerivAt_flux hx hP hM hC).fun_sub (hasDerivAt_hrhs hP hM hA))).congr_of_eventuallyEq hs)

/-! ## The identities for differentiable fields, with no hand derivative in the statement

The fields p, m, a, c, a_τ, a_x are real functions of (τ, x), written `p τ x`. `aT` and `aX` are the fields a_τ and
a_x; the proofs use that they are a's partial derivatives only at the point (`haτ`, `hax`). `aτx` is both the
x-derivative of a_τ (`haTx`) and the τ-derivative of a_x (`haXτ`): equal mixed partials, which hold for C² fields by
Schwarz's theorem and are assumed here. The x-equations of c, p and m are needed only at the point; the constraint
that each form integrates or imposes is needed on a neighbourhood, so that its derivative can be taken. -/

/-- **Choptuik form identity for fields.** If the Hamiltonian constraint x a_x = a H_rhs holds near (τ, x) along x and
along τ, and c, p, m obey their x-equations at (τ, x), then E(x) = (a_τ + x a_x)/a − flux satisfies x E'(x) = −(n − 1)
a² E, where E' is Mathlib's `deriv` of E along x at fixed τ. -/
theorem choptuik_fields {p m a c aT aX : ℝ → ℝ → ℝ} {n τ x pτ mτ px mx cx aτx axx : ℝ} (hx : x ≠ 0)
    (ha0 : a τ x ≠ 0)
    (hpτ : HasDerivAt (fun s => p s x) pτ τ) (hmτ : HasDerivAt (fun s => m s x) mτ τ)
    (haτ : HasDerivAt (fun s => a s x) (aT τ x) τ) (haXτ : HasDerivAt (fun s => aX s x) aτx τ)
    (hpx : HasDerivAt (p τ) px x) (hmx : HasDerivAt (m τ) mx x) (hax : HasDerivAt (a τ) (aX τ x) x)
    (hcx : HasDerivAt (c τ) cx x) (haTx : HasDerivAt (aT τ) aτx x) (haXx : HasDerivAt (aX τ) axx x)
    (hc : ceq n x (a τ x) (c τ x) cx) (hp : peq n x (p τ x) (m τ x) (c τ x) pτ px cx)
    (hm : meq n x (p τ x) (m τ x) (c τ x) mτ mx cx)
    (hHx : ∀ᶠ y in 𝓝 x, y * aX τ y = a τ y * hrhs n (p τ y) (m τ y) (a τ y))
    (hHτ : ∀ᶠ s in 𝓝 τ, x * aX s x = a s x * hrhs n (p s x) (m s x) (a s x)) :
    x * deriv (fun y => resA y (p τ y) (m τ y) (a τ y) (c τ y) (aT τ y) (aX τ y)) x
      = -(n - 1) * a τ x ^ 2 * resA x (p τ x) (m τ x) (a τ x) (c τ x) (aT τ x) (aX τ x) := by
  rw [(hasDerivAt_resA (Ax := aX τ) hx ha0 hpx hmx hax hcx haTx haXx).deriv]
  exact choptuik_identity n x (p τ x) (m τ x) (a τ x) (c τ x) pτ mτ (aT τ x) px mx (aX τ x) cx aτx axx hx ha0
    hc hp hm hHx.self_of_nhds (choptuik_hax hpx hmx hax haXx hHx)
    (choptuik_haτ (P := fun s => p s x) (M := fun s => m s x) (A := fun s => a s x) (Ax := fun s => aX s x)
      hpτ hmτ haτ haXτ hHτ)

/-- **Gundlach form identity for fields.** If the Gundlach form's slaving a_τ = a (flux − H_rhs) holds near (τ, x)
along x, and c, p, m obey their x-equations at (τ, x), then H(τ) = x a_x/a − H_rhs satisfies H'(τ) = (n − 1) a² H,
where H' is Mathlib's `deriv` of H along τ at fixed x. a_x is free. -/
theorem gundlach_fields {p m a c aT aX : ℝ → ℝ → ℝ} {n τ x pτ mτ px mx cx aτx : ℝ} (hx : x ≠ 0)
    (ha0 : a τ x ≠ 0)
    (hpτ : HasDerivAt (fun s => p s x) pτ τ) (hmτ : HasDerivAt (fun s => m s x) mτ τ)
    (haτ : HasDerivAt (fun s => a s x) (aT τ x) τ) (haXτ : HasDerivAt (fun s => aX s x) aτx τ)
    (hpx : HasDerivAt (p τ) px x) (hmx : HasDerivAt (m τ) mx x) (hax : HasDerivAt (a τ) (aX τ x) x)
    (hcx : HasDerivAt (c τ) cx x) (haTx : HasDerivAt (aT τ) aτx x)
    (hc : ceq n x (a τ x) (c τ x) cx) (hp : peq n x (p τ x) (m τ x) (c τ x) pτ px cx)
    (hm : meq n x (p τ x) (m τ x) (c τ x) mτ mx cx)
    (hS : ∀ᶠ y in 𝓝 x, aT τ y = a τ y * (flux y (p τ y) (m τ y) (c τ y) - hrhs n (p τ y) (m τ y) (a τ y))) :
    deriv (fun s => resS n x (p s x) (m s x) (a s x) (aX s x)) τ
      = (n - 1) * a τ x ^ 2 * resS n x (p τ x) (m τ x) (a τ x) (aX τ x) := by
  rw [(hasDerivAt_resS (P := fun s => p s x) (M := fun s => m s x) (A := fun s => a s x)
    (Ax := fun s => aX s x) ha0 hpτ hmτ haτ haXτ).deriv]
  exact gundlach_identity n x (p τ x) (m τ x) (a τ x) (c τ x) pτ mτ (aT τ x) px mx (aX τ x) cx aτx hx ha0
    hc hp hm hS.self_of_nhds (gundlach_hsx hx hpx hmx hax hcx haTx hS)

/-! ## Controls: each mutated statement is false at one rational point -/

/-- Control of `choptuik_identity`: with n in place of n − 1 the identity fails (x E_x = 18, −n a² E = 27). -/
theorem choptuik_control :
    ¬ ∀ n x p m a c pτ mτ aτ px mx ax cx aτx axx : ℝ, x ≠ 0 → a ≠ 0 →
      ceq n x a c cx → peq n x p m c pτ px cx → meq n x p m c mτ mx cx →
      x * ax = a * hrhs n p m a →
      ax + x * axx = ax * hrhs n p m a + a * hrhsx n p m a px mx ax →
      x * aτx = aτ * hrhs n p m a + a * hrhsτ n p m a pτ mτ aτ →
      x * resAx x p m a c aτ ax px mx cx aτx axx = -n * a ^ 2 * resA x p m a c aτ ax := by
  intro h
  have := h 3 (1 / 2) 1 0 2 (1 / 4) 0 0 1 13 (-1) (-10) 3 (-21) 282
    (by norm_num) (by norm_num) (by norm_num [ceq]) (by norm_num [peq]) (by norm_num [meq])
    (by norm_num [hrhs]) (by norm_num [hrhs, hrhsx]) (by norm_num [hrhs, hrhsτ])
  norm_num [resAx, resA, fluxx, flux] at this

/-- Control of `gundlach_identity` (`mc_check.py --mutate=flux`): with the flux term of the slaving flipped, in `hs` and
in its x-derivative `hsx`, the identity fails (H_τ = 9, (n − 1) a² H = 22). -/
theorem gundlach_control :
    ¬ ∀ n x p m a c pτ mτ aτ px mx ax cx aτx : ℝ, x ≠ 0 → a ≠ 0 →
      ceq n x a c cx → peq n x p m c pτ px cx → meq n x p m c mτ mx cx →
      aτ = a * (-flux x p m c - hrhs n p m a) →
      aτx = ax * (-flux x p m c - hrhs n p m a) + a * (-fluxx x p m c px mx cx - hrhsx n p m a px mx ax) →
      resSτ n x p m a pτ mτ aτ ax aτx = (n - 1) * a ^ 2 * resS n x p m a ax := by
  intro h
  have := h 3 (1 / 2) 1 0 2 (1 / 4) 0 0 (9 / 2) 13 (-1) 1 3 (-135 / 4)
    (by norm_num) (by norm_num) (by norm_num [ceq]) (by norm_num [peq]) (by norm_num [meq])
    (by norm_num [flux, hrhs]) (by norm_num [flux, fluxx, hrhs, hrhsx])
  norm_num [resSτ, resS, hrhs, hrhsτ] at this

/-- Control of `slaving_forms`: with (x − c) and (x + c) swapped in q, the first equivalence fails (the slaving holds,
B_τ = −11/8, and the mutated right-hand side is −9/8). -/
theorem slaving_control :
    ¬ ∀ n x p m a c aτ B Bτ : ℝ, x ≠ 0 → a ≠ 0 → B = 1 / a ^ 2 → Bτ = -2 * aτ / a ^ 3 →
      (aτ / a = flux x p m c - hrhs n p m a ↔
        Bτ = ((n - 1) + ((x + c) * p ^ 2 + (x - c) * m ^ 2) / x) * B - (n - 1)) := by
  intro h
  have := h 3 (1 / 2) 1 0 2 (1 / 4) (11 / 2) (1 / 4) (-11 / 8)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  norm_num [flux, hrhs] at this

/-- Control of `hasDerivAt_hrhs`: with n in place of n − 1 the derivative is wrong for p = m = 0, a(y) = y at y = 1,
n = 3 (−3 against −2). -/
theorem hasDerivAt_hrhs_control :
    ¬ ∀ (P M A : ℝ → ℝ) (n y pd md ad : ℝ), HasDerivAt P pd y → HasDerivAt M md y → HasDerivAt A ad y →
      HasDerivAt (fun s => hrhs n (P s) (M s) (A s)) (P y * pd + M y * md - n * A y * ad) y := by
  intro h
  have h1 := h (fun _ => 0) (fun _ => 0) (fun s => s) 3 1 0 0 1 (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (hasDerivAt_id' _)
  have h2 := hasDerivAt_hrhs (n := 3) (hasDerivAt_const (1 : ℝ) (0 : ℝ)) (hasDerivAt_const (1 : ℝ) (0 : ℝ))
    (hasDerivAt_id' (1 : ℝ))
  have := h1.unique h2
  norm_num [hrhsx] at this

/-- Control of `hasDerivAt_flux`: without the term −c (p² − m²)/(2x²) the derivative is wrong for p(y) = y, m = 0,
c = 1 at x = 1 (1 against 1/2). -/
theorem hasDerivAt_flux_control :
    ¬ ∀ (P M C : ℝ → ℝ) (x px mx cx : ℝ), x ≠ 0 → HasDerivAt P px x → HasDerivAt M mx x → HasDerivAt C cx x →
      HasDerivAt (fun y => flux y (P y) (M y) (C y))
        (cx * (P x ^ 2 - M x ^ 2) / (2 * x) + C x * (P x * px - M x * mx) / x) x := by
  intro h
  have h1 := h (fun s => s) (fun _ => 0) (fun _ => 1) 1 1 0 0 one_ne_zero (hasDerivAt_id' _)
    (hasDerivAt_const _ _) (hasDerivAt_const _ _)
  have h2 := hasDerivAt_flux (x := 1) one_ne_zero (hasDerivAt_id' _) (hasDerivAt_const (1 : ℝ) (0 : ℝ))
    (hasDerivAt_const (1 : ℝ) (1 : ℝ))
  have := h1.unique h2
  norm_num [fluxx] at this

/-- Control of `hasDerivAt_resA`: without the a_x of (x a_x)' = a_x + x a_xx the derivative is wrong for p(y) = y,
m = 0, a(y) = y, c = 1, a_τ = 0, a_x = 1 at x = 1 (−3/2 against −1/2). -/
theorem hasDerivAt_resA_control :
    ¬ ∀ (P M A C Aτ Ax : ℝ → ℝ) (x px mx cx aτx axx : ℝ), x ≠ 0 → A x ≠ 0 → HasDerivAt P px x →
      HasDerivAt M mx x → HasDerivAt A (Ax x) x → HasDerivAt C cx x → HasDerivAt Aτ aτx x →
      HasDerivAt Ax axx x →
      HasDerivAt (fun y => resA y (P y) (M y) (A y) (C y) (Aτ y) (Ax y))
        ((aτx + x * axx) / A x - (Aτ x + x * Ax x) * Ax x / A x ^ 2 - fluxx x (P x) (M x) (C x) px mx cx) x := by
  intro h
  have h1 := h (fun s => s) (fun _ => 0) (fun s => s) (fun _ => 1) (fun _ => 0) (fun _ => 1) 1 1 0 0 0 0
    one_ne_zero one_ne_zero (hasDerivAt_id' _) (hasDerivAt_const _ _) (hasDerivAt_id' _) (hasDerivAt_const _ _)
    (hasDerivAt_const _ _) (hasDerivAt_const _ _)
  have h2 := hasDerivAt_resA (P := fun s => s) (M := fun _ => 0) (A := fun s => s) (C := fun _ => 1)
    (Aτ := fun _ => 0) (Ax := fun _ => 1) (x := 1) one_ne_zero one_ne_zero (hasDerivAt_id' _)
    (hasDerivAt_const _ _) (hasDerivAt_id' _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
  have := h1.unique h2
  norm_num [resAx, fluxx] at this

/-- Control of `hasDerivAt_resS`: without the term −x a_x a_τ/a² of the quotient rule the derivative is wrong for
p = m = 0, a(s) = s, a_x = 1 at τ = 1, x = 1, n = 3 (2 against 1). -/
theorem hasDerivAt_resS_control :
    ¬ ∀ (P M A Ax : ℝ → ℝ) (n x τ pτ mτ aτ aτx : ℝ), A τ ≠ 0 → HasDerivAt P pτ τ → HasDerivAt M mτ τ →
      HasDerivAt A aτ τ → HasDerivAt Ax aτx τ →
      HasDerivAt (fun s => resS n x (P s) (M s) (A s) (Ax s))
        (x * aτx / A τ - hrhsτ n (P τ) (M τ) (A τ) pτ mτ aτ) τ := by
  intro h
  have h1 := h (fun _ => 0) (fun _ => 0) (fun s => s) (fun _ => 1) 3 1 1 0 0 1 0 one_ne_zero
    (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_id' _) (hasDerivAt_const _ _)
  have h2 := hasDerivAt_resS (P := fun _ => 0) (M := fun _ => 0) (A := fun s => s) (Ax := fun _ => 1) (n := 3)
    (x := 1) (τ := 1) one_ne_zero (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_id' _)
    (hasDerivAt_const _ _)
  have := h1.unique h2
  norm_num [resSτ, hrhsτ] at this

/-- Control of `hasDerivAt_B`: −a_τ/a³ is not the derivative of 1/a² for a(s) = s at τ = 1 (−1 against −2). -/
theorem hasDerivAt_B_control :
    ¬ ∀ (A : ℝ → ℝ) (τ aτ : ℝ), HasDerivAt A aτ τ → A τ ≠ 0 →
      HasDerivAt (fun s => 1 / A s ^ 2) (-aτ / A τ ^ 3) τ := by
  intro h
  have := (h (fun s => s) 1 1 (hasDerivAt_id' _) one_ne_zero).unique
    (hasDerivAt_B (A := fun s => s) (hasDerivAt_id' (1 : ℝ)) one_ne_zero)
  norm_num at this

/-- Control of `choptuik_hax`: without the a_x of (x a_x)' the consequence fails for n = 1, p = m = 1, a(y) = y,
a_x = 1 at x = 1, where x a_x = a H_rhs holds everywhere (0 against 1). -/
theorem choptuik_hax_control :
    ¬ ∀ (P M A Ax : ℝ → ℝ) (n x px mx axx : ℝ), HasDerivAt P px x → HasDerivAt M mx x →
      HasDerivAt A (Ax x) x → HasDerivAt Ax axx x →
      (∀ᶠ y in 𝓝 x, y * Ax y = A y * hrhs n (P y) (M y) (A y)) →
      x * axx = Ax x * hrhs n (P x) (M x) (A x) + A x * hrhsx n (P x) (M x) (A x) px mx (Ax x) := by
  intro h
  have := h (fun _ => 1) (fun _ => 1) (fun s => s) (fun _ => 1) 1 1 0 0 0 (hasDerivAt_const _ _)
    (hasDerivAt_const _ _) (hasDerivAt_id' _) (hasDerivAt_const _ _)
    (Eventually.of_forall fun y => by norm_num [hrhs])
  norm_num [hrhs, hrhsx] at this

/-- Control of `choptuik_haτ`: without the term a_τ H_rhs the consequence fails for n = 1, p = m = 1, a(s) = s,
a_x(s) = s at τ = 1, x = 1, where x a_x = a H_rhs holds everywhere (1 against 0). -/
theorem choptuik_haτ_control :
    ¬ ∀ (P M A Ax : ℝ → ℝ) (n x τ pτ mτ aτ axτ : ℝ), HasDerivAt P pτ τ → HasDerivAt M mτ τ →
      HasDerivAt A aτ τ → HasDerivAt Ax axτ τ →
      (∀ᶠ s in 𝓝 τ, x * Ax s = A s * hrhs n (P s) (M s) (A s)) →
      x * axτ = A τ * hrhsτ n (P τ) (M τ) (A τ) pτ mτ aτ := by
  intro h
  have := h (fun _ => 1) (fun _ => 1) (fun s => s) (fun s => s) 1 1 1 0 0 1 1 (hasDerivAt_const _ _)
    (hasDerivAt_const _ _) (hasDerivAt_id' _) (hasDerivAt_id' _)
    (Eventually.of_forall fun s => by norm_num [hrhs])
  norm_num [hrhsτ] at this

/-- Control of `gundlach_hsx` (`mc_check.py --mutate=flux`): with the flux term flipped the consequence fails for n = 1,
p = 1, m = 0, c = 1, a = 1 and a_τ = a (flux − H_rhs) at x = 1 (−1/2 against 1/2). -/
theorem gundlach_hsx_control :
    ¬ ∀ (P M A C Aτ : ℝ → ℝ) (n x px mx ax cx aτx : ℝ), x ≠ 0 → HasDerivAt P px x → HasDerivAt M mx x →
      HasDerivAt A ax x → HasDerivAt C cx x → HasDerivAt Aτ aτx x →
      (∀ᶠ y in 𝓝 x, Aτ y = A y * (flux y (P y) (M y) (C y) - hrhs n (P y) (M y) (A y))) →
      aτx = ax * (-flux x (P x) (M x) (C x) - hrhs n (P x) (M x) (A x))
        + A x * (-fluxx x (P x) (M x) (C x) px mx cx - hrhsx n (P x) (M x) (A x) px mx ax) := by
  intro h
  have hd := (hasDerivAt_const (1 : ℝ) (1 : ℝ)).fun_mul ((hasDerivAt_flux (x := 1) one_ne_zero
    (hasDerivAt_const (1 : ℝ) (1 : ℝ)) (hasDerivAt_const (1 : ℝ) (0 : ℝ)) (hasDerivAt_const (1 : ℝ) (1 : ℝ))).fun_sub
    (hasDerivAt_hrhs (n := 1) (hasDerivAt_const (1 : ℝ) (1 : ℝ)) (hasDerivAt_const (1 : ℝ) (0 : ℝ))
      (hasDerivAt_const (1 : ℝ) (1 : ℝ))))
  have := h (fun _ => 1) (fun _ => 0) (fun _ => 1) (fun _ => 1) _ 1 1 0 0 0 0 _ one_ne_zero
    (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) hd
    (Eventually.of_forall fun y => rfl)
  norm_num [flux, fluxx, hrhs, hrhsx] at this

/-- Control of `choptuik_fields`: with n in place of n − 1 the identity fails for the fields p = m = 1, a(τ, x) = x,
c = 1/2, a_τ = 0, a_x = 1 at (τ, x) = (0, 1), n = 1, which meet every hypothesis (x E' = 0 against −n a² E = −1). -/
theorem choptuik_fields_control :
    ¬ ∀ (p m a c aT aX : ℝ → ℝ → ℝ) (n τ x pτ mτ px mx cx aτx axx : ℝ), x ≠ 0 → a τ x ≠ 0 →
      HasDerivAt (fun s => p s x) pτ τ → HasDerivAt (fun s => m s x) mτ τ →
      HasDerivAt (fun s => a s x) (aT τ x) τ → HasDerivAt (fun s => aX s x) aτx τ →
      HasDerivAt (p τ) px x → HasDerivAt (m τ) mx x → HasDerivAt (a τ) (aX τ x) x →
      HasDerivAt (c τ) cx x → HasDerivAt (aT τ) aτx x → HasDerivAt (aX τ) axx x →
      ceq n x (a τ x) (c τ x) cx → peq n x (p τ x) (m τ x) (c τ x) pτ px cx →
      meq n x (p τ x) (m τ x) (c τ x) mτ mx cx →
      (∀ᶠ y in 𝓝 x, y * aX τ y = a τ y * hrhs n (p τ y) (m τ y) (a τ y)) →
      (∀ᶠ s in 𝓝 τ, x * aX s x = a s x * hrhs n (p s x) (m s x) (a s x)) →
      x * deriv (fun y => resA y (p τ y) (m τ y) (a τ y) (c τ y) (aT τ y) (aX τ y)) x
        = -n * a τ x ^ 2 * resA x (p τ x) (m τ x) (a τ x) (c τ x) (aT τ x) (aX τ x) := by
  intro h
  have hF := h (fun _ _ => 1) (fun _ _ => 1) (fun _ y => y) (fun _ _ => 1 / 2) (fun _ _ => 0) (fun _ _ => 1)
    1 0 1 0 0 0 0 0 0 0 one_ne_zero one_ne_zero (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (hasDerivAt_id' _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (by norm_num [ceq]) (by norm_num [peq]) (by norm_num [meq])
    (Eventually.of_forall fun y => by norm_num [hrhs]) (Eventually.of_forall fun s => by norm_num [hrhs])
  have hT := choptuik_fields (p := fun _ _ => 1) (m := fun _ _ => 1) (a := fun _ y => y) (c := fun _ _ => 1 / 2)
    (aT := fun _ _ => 0) (aX := fun _ _ => 1) (n := 1) (τ := 0) (x := 1) (pτ := 0) (mτ := 0) (px := 0) (mx := 0)
    (cx := 0) (aτx := 0) (axx := 0) one_ne_zero one_ne_zero (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (hasDerivAt_id' _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (by norm_num [ceq]) (by norm_num [peq]) (by norm_num [meq])
    (Eventually.of_forall fun y => by norm_num [hrhs]) (Eventually.of_forall fun s => by norm_num [hrhs])
  have := hF.symm.trans hT
  norm_num [resA, flux] at this

/-- Control of `gundlach_fields`: with n in place of n − 1 the identity fails for the fields p = m = 1, a(τ, x) = 1 − τ,
c = 1/2, a_τ = −1, a_x = 0 at (τ, x) = (0, 1), n = 1, which meet every hypothesis (H' = 0 against n a² H = −1). -/
theorem gundlach_fields_control :
    ¬ ∀ (p m a c aT aX : ℝ → ℝ → ℝ) (n τ x pτ mτ px mx cx aτx : ℝ), x ≠ 0 → a τ x ≠ 0 →
      HasDerivAt (fun s => p s x) pτ τ → HasDerivAt (fun s => m s x) mτ τ →
      HasDerivAt (fun s => a s x) (aT τ x) τ → HasDerivAt (fun s => aX s x) aτx τ →
      HasDerivAt (p τ) px x → HasDerivAt (m τ) mx x → HasDerivAt (a τ) (aX τ x) x →
      HasDerivAt (c τ) cx x → HasDerivAt (aT τ) aτx x →
      ceq n x (a τ x) (c τ x) cx → peq n x (p τ x) (m τ x) (c τ x) pτ px cx →
      meq n x (p τ x) (m τ x) (c τ x) mτ mx cx →
      (∀ᶠ y in 𝓝 x, aT τ y = a τ y * (flux y (p τ y) (m τ y) (c τ y) - hrhs n (p τ y) (m τ y) (a τ y))) →
      deriv (fun s => resS n x (p s x) (m s x) (a s x) (aX s x)) τ
        = n * a τ x ^ 2 * resS n x (p τ x) (m τ x) (a τ x) (aX τ x) := by
  intro h
  have ha : HasDerivAt (fun s : ℝ => 1 - s) (-1) 0 := by
    simpa using (hasDerivAt_id' (0 : ℝ)).const_sub 1
  have hF := h (fun _ _ => 1) (fun _ _ => 1) (fun s _ => 1 - s) (fun _ _ => 1 / 2) (fun _ _ => -1)
    (fun _ _ => 0) 1 0 1 0 0 0 0 0 0 one_ne_zero (by norm_num) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    ha (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (by norm_num [ceq]) (by norm_num [peq]) (by norm_num [meq])
    (Eventually.of_forall fun y => by norm_num [flux, hrhs])
  have hT := gundlach_fields (p := fun _ _ => 1) (m := fun _ _ => 1) (a := fun s _ => 1 - s) (c := fun _ _ => 1 / 2)
    (aT := fun _ _ => -1) (aX := fun _ _ => 0) (n := 1) (τ := 0) (x := 1) (pτ := 0) (mτ := 0) (px := 0) (mx := 0)
    (cx := 0) (aτx := 0) one_ne_zero (by norm_num) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    ha (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (hasDerivAt_const _ _) (hasDerivAt_const _ _)
    (by norm_num [ceq]) (by norm_num [peq]) (by norm_num [meq])
    (Eventually.of_forall fun y => by norm_num [flux, hrhs])
  have := hF.symm.trans hT
  norm_num [resS, hrhs] at this

end

end DSS.MomentumConstraint
