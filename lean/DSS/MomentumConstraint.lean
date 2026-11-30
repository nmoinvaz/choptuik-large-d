import Mathlib

/-!
# The momentum constraint in form A and form S (notes/LIT_GAPS_DSS.md §2; #1130)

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

noncomputable section

/-- H_rhs = ½[p² + m² + (n − 1)(1 − a²)], the right-hand side of the Hamiltonian constraint x a_x/a = H_rhs. -/
def hrhs (n p m a : ℝ) : ℝ := (p ^ 2 + m ^ 2 + (n - 1) * (1 - a ^ 2)) / 2

/-- ∂_τ H_rhs by the chain rule, from the jets p_τ, m_τ, a_τ. -/
def hrhsτ (n p m a pτ mτ aτ : ℝ) : ℝ := p * pτ + m * mτ - (n - 1) * a * aτ

/-- ∂_x H_rhs by the chain rule, from the jets p_x, m_x, a_x. -/
def hrhsx (n p m a px mx ax : ℝ) : ℝ := p * px + m * mx - (n - 1) * a * ax

/-- flux = c (p² − m²)/(2x), the right-hand side of the momentum constraint (a_τ + x a_x)/a = flux. -/
def flux (x p m c : ℝ) : ℝ := c * (p ^ 2 - m ^ 2) / (2 * x)

/-- ∂_x flux by the chain rule, from the jets p_x, m_x, c_x. -/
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

/-! ## 1. Form A: the momentum residual obeys x E_x = −(n − 1) a² E -/

/-- Form A's momentum residual E = (a_τ + x a_x)/a − flux. -/
def resA (x p m a c aτ ax : ℝ) : ℝ := (aτ + x * ax) / a - flux x p m c

/-- ∂_x E by the chain rule (`hasDerivAt_resA` proves it is the derivative). -/
def resAx (x p m a c aτ ax px mx cx aτx axx : ℝ) : ℝ :=
  (aτx + ax + x * axx) / a - (aτ + x * ax) * ax / a ^ 2 - fluxx x p m c px mx cx

/-- **Form A identity.** Along form A's x-equations, with the Hamiltonian constraint x a_x = a H_rhs integrated for a
(`ha`), its x-derivative (`hax`) and its τ-derivative (`haτ`, where ∂_x a_τ = ∂_τ a_x), the momentum residual
E = (a_τ + x a_x)/a − flux satisfies x E_x = −(n − 1) a² E. Replaces check A of `mc_check.py`. -/
theorem formA_identity (n x p m a c pτ mτ aτ px mx ax cx aτx axx : ℝ) (hx : x ≠ 0) (ha0 : a ≠ 0)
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

/-! ## 2. Form S: the Hamiltonian residual obeys H_τ = (n − 1) a² H -/

/-- Form S's Hamiltonian residual H = x a_x/a − H_rhs. -/
def resS (n x p m a ax : ℝ) : ℝ := x * ax / a - hrhs n p m a

/-- ∂_τ H by the chain rule, with a_{xτ} = `aτx` (`hasDerivAt_resS` proves it is the derivative). -/
def resSτ (n x p m a pτ mτ aτ ax aτx : ℝ) : ℝ :=
  x * aτx / a - x * ax * aτ / a ^ 2 - hrhsτ n p m a pτ mτ aτ

/-- **Form S identity.** Along form S's x-equations of c, p and m, with a slaved at each x by the momentum constraint
with a_x replaced by H_rhs, a_τ/a = flux − H_rhs (`hs`, times a), and the x-derivative of that slaving (`hsx`, where
∂_x a_τ = ∂_τ a_x), the Hamiltonian residual H = x a_x/a − H_rhs satisfies H_τ = (n − 1) a² H. Here a_x is free.
Replaces check S of `mc_check.py`. -/
theorem formS_identity (n x p m a c pτ mτ aτ px mx ax cx aτx : ℝ) (hx : x ≠ 0) (ha0 : a ≠ 0)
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

/-! ## 3. Form S's slaving in terms of B = 1/a² -/

/-- q = ((x − c) p² + (x + c) m²)/x. -/
def qS (x p m c : ℝ) : ℝ := ((x - c) * p ^ 2 + (x + c) * m ^ 2) / x

/-- **Slaving forms.** With B = 1/a² and B_τ = −2 a_τ/a³ (its chain rule; B_τ = ω B_θ), the three forms of form S's
slaving are equivalent: a_τ/a = flux − H_rhs, ω B_θ = [(n − 1) + q] B − (n − 1), and
(ω∂_θ − (n − 1) − q)(B − 1) = q. Replaces the slaving of `mc_check.py` (form S) against notes/LIT_GAPS_DSS.md §2 (S)
and `derive_s.py`'s E5 and check 1. -/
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

/-- `resAx` is the x-derivative of form A's residual, for differentiable fields of x (τ fixed). `Aτ` is a_τ and `Ax`
is a_x as functions of x; a's derivative is `Ax x`. -/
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

/-- `resSτ` is the τ-derivative of form S's residual, for differentiable fields of τ (x fixed). `Ax` is a_x as a
function of τ, and its τ-derivative is a_{xτ} = `aτx`. -/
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

/-! ## Controls: each mutated statement is false at one rational point -/

/-- Control of `formA_identity`: with n in place of n − 1 the identity fails (x E_x = 18, −n a² E = 27). -/
theorem formA_control :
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

/-- Control of `formS_identity` (`mc_check.py --mutate=flux`): with the flux term of the slaving flipped, in `hs` and
in its x-derivative `hsx`, the identity fails (H_τ = 9, (n − 1) a² H = 22). -/
theorem formS_control :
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

end

end DSS.MomentumConstraint
