import DSS.CssConstraint

/-!
# Theorem 1, the lift to x, item 1: the inverse algebra (proof/FORMAL.md row 97; #1329)

Fields of x from a curve (w, ψ) of the plane (w = c/x − 1, ψ = W p/β, with β = a):

  q = 2a² (2w (1 − ψ) − ψ²)/(w (w + 2)),  b = 1 + q/(n − 1),  c = x (1 + w),  p = a ψ/w,  m = −a (2 − ψ)/(w + 2).

If w and ψ have the derivatives dw/dx = (1 + w)(q − 1)/x and dψ/dx = n (1 + w)(w − (1 + w) ψ)/(x w (w + 2)), then these
fields have derivatives with E1–E4 (`DSS.CssConstraint.Eqs`) and M = 0 (`Mc`), for every n ≠ 1, x ≠ 0, w ≠ 0, w + 2 ≠ 0
(`lift_eqs`, `lift_M`). They are identities of rational functions: the constants N and κ do not occur, only a and n.

* `hasDerivAt_lift`: if w and ψ have those derivatives at x (w x ≠ 0, w x + 2 ≠ 0), the four fields have the derivatives
  `jb`, `jc`, `jp`, `jm` (the right sides of E1–E4 solved for the derivatives), by the chain rule.
* The pointwise form at w = 0 is not stated: with ψ = w s, p = a s and q = 2a² (2 (1 − w s) − w s²)/(w + 2) have no division by w,
  and at w = 0 the equations E1, E2, E4 do not involve s′ (its coefficients carry a factor w), while E3 reduces to the constraint
  (q − 1) p + (n/2)(p + m) = 0, that is s (0) = N/(N − 1). The cone point is reached in `DSS/EchoFreeLiftCone.lean` by continuity of the
  C^∞ fields (`solvesAt_limit`), not by a pointwise identity.

Not in Lean: that E1–E4 are the Einstein–scalar equations. Controls: the mutated statements of `review/MustFail_leanlift.lean`;
`review/check_leanlift.py` redoes the identities with sympy (`--mutate=e3`, `psi_sign`, `M_sign` exit 1).
-/

namespace DSS.EchoFreeLiftAlg

open DSS.CssConstraint

noncomputable section

/-- q = 2a² (2w (1 − ψ) − ψ²)/(w (w + 2)). -/
def qw (a w ψ : ℝ) : ℝ := 2 * a ^ 2 * (2 * w * (1 - ψ) - ψ ^ 2) / (w * (w + 2))

/-- b = 1 + q/(n − 1). -/
def bw (n a w ψ : ℝ) : ℝ := 1 + qw a w ψ / (n - 1)

/-- c = x (1 + w). -/
def cw (x w : ℝ) : ℝ := x * (1 + w)

/-- p = a ψ/w. -/
def pw (a w ψ : ℝ) : ℝ := a * ψ / w

/-- m = −a (2 − ψ)/(w + 2). -/
def mw (a w ψ : ℝ) : ℝ := -a * (2 - ψ) / (w + 2)

/-- dw/dx = (1 + w)(q − 1)/x. -/
def dwx (a x w ψ : ℝ) : ℝ := (1 + w) * (qw a w ψ - 1) / x

/-- dψ/dx = n (1 + w)(w − (1 + w) ψ)/(x w (w + 2)). -/
def dpx (n x w ψ : ℝ) : ℝ := n * (1 + w) * (w - (1 + w) * ψ) / (x * (w * (w + 2)))

/-- The derivatives that E1–E4 ask for, in closed form. -/
def jb (n a x w ψ : ℝ) : ℝ :=
  (bw n a w ψ * (pw a w ψ ^ 2 + mw a w ψ ^ 2) - (n - 1) * bw n a w ψ * (bw n a w ψ - 1)) / x

def jc (a w ψ : ℝ) : ℝ := (1 + w) * qw a w ψ

def jp (n a x w ψ : ℝ) : ℝ :=
  (cw x w * qw a w ψ * pw a w ψ - cw x w * pw a w ψ + n / 2 * cw x w * (pw a w ψ + mw a w ψ)) / (x * (x - cw x w))

def jm (n a x w ψ : ℝ) : ℝ :=
  (-(cw x w * qw a w ψ) * mw a w ψ + cw x w * mw a w ψ - n / 2 * cw x w * (pw a w ψ + mw a w ψ)) /
    (x * (x + cw x w))

theorem bw_sub_one {n : ℝ} (hn : n ≠ 1) (a w ψ : ℝ) : (n - 1) * (bw n a w ψ - 1) = qw a w ψ := by
  have : n - 1 ≠ 0 := sub_ne_zero.2 hn
  unfold bw; field_simp; ring

/-- **M = 0**: (n − 1)(b − 1) − p² − m² + (c/x)(p² − m²) vanishes. -/
theorem lift_M {n a x w ψ : ℝ} (hn : n ≠ 1) (hx : x ≠ 0) (h0 : w ≠ 0) (h2 : w + 2 ≠ 0) :
    Mc n x (bw n a w ψ) (cw x w) (pw a w ψ) (mw a w ψ) = 0 := by
  have hq := bw_sub_one hn a w ψ
  unfold Mc cw pw mw
  rw [hq]
  unfold qw
  field_simp
  ring

/-- **E1–E4** for the closed-form derivatives. -/
theorem lift_eqs {n a x w ψ : ℝ} (hn : n ≠ 1) (hx : x ≠ 0) (h0 : w ≠ 0) (h2 : w + 2 ≠ 0) :
    Eqs n x (bw n a w ψ) (cw x w) (pw a w ψ) (mw a w ψ) (jb n a x w ψ) (jc a w ψ) (jp n a x w ψ) (jm n a x w ψ) := by
  have hq := bw_sub_one hn a w ψ
  have e1 : x - cw x w ≠ 0 := by unfold cw; intro h; apply mul_ne_zero hx h0; linarith
  have e2 : x + cw x w ≠ 0 := by
    unfold cw; intro h; apply mul_ne_zero hx h2; linarith
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold jc cw
    rw [mul_comm (1 + w) (qw a w ψ)]
    have : (n - 1) * (x * (1 + w)) * (bw n a w ψ - 1) = x * (1 + w) * ((n - 1) * (bw n a w ψ - 1)) := by ring
    rw [this, hq]; ring
  · unfold jb
    field_simp
  · unfold jp
    have : (n - 1) * cw x w * (bw n a w ψ - 1) = cw x w * ((n - 1) * (bw n a w ψ - 1)) := by ring
    rw [this, hq]
    field_simp
  · unfold jm
    have : -((n - 1) * cw x w * (bw n a w ψ - 1)) = -(cw x w * ((n - 1) * (bw n a w ψ - 1))) := by ring
    rw [this, hq]
    field_simp

/-! ### The fields have derivatives -/

theorem hasDerivAt_qw {a x : ℝ} {w ψ : ℝ → ℝ} {w' ψ' : ℝ} (hw : HasDerivAt w w' x) (hψ : HasDerivAt ψ ψ' x)
    (h0 : w x ≠ 0) (h2 : w x + 2 ≠ 0) :
    HasDerivAt (fun t => qw a (w t) (ψ t))
      (2 * a ^ 2 * (((2 * w' * (1 - ψ x) - 2 * w x * ψ' - 2 * ψ x * ψ') * (w x * (w x + 2))) -
        (2 * w x * (1 - ψ x) - ψ x ^ 2) * (w' * (w x + 2) + w x * w')) / (w x * (w x + 2)) ^ 2) x := by
  have hG : HasDerivAt (fun t => 2 * w t * (1 - ψ t) - ψ t ^ 2)
      (2 * w' * (1 - ψ x) - 2 * w x * ψ' - 2 * ψ x * ψ') x := by
    have := ((hw.const_mul 2).mul (hψ.const_sub 1)).sub (hψ.pow 2)
    refine this.congr_deriv ?_
    simp only [Nat.cast_ofNat]
    ring
  have hH : HasDerivAt (fun t => w t * (w t + 2)) (w' * (w x + 2) + w x * w') x := hw.mul (hw.add_const 2)
  have := (hG.const_mul (2 * a ^ 2)).div hH (mul_ne_zero h0 h2)
  exact this.congr_deriv (by ring)

theorem hasDerivAt_lift {n a x : ℝ} {w ψ : ℝ → ℝ} {w' ψ' : ℝ} (hn : n ≠ 1) (hx : x ≠ 0)
    (hw : HasDerivAt w w' x) (hψ : HasDerivAt ψ ψ' x) (h0 : w x ≠ 0) (h2 : w x + 2 ≠ 0)
    (ew : w' = dwx a x (w x) (ψ x)) (eψ : ψ' = dpx n x (w x) (ψ x)) :
    HasDerivAt (fun t => bw n a (w t) (ψ t)) (jb n a x (w x) (ψ x)) x ∧
    HasDerivAt (fun t => cw t (w t)) (jc a (w x) (ψ x)) x ∧
    HasDerivAt (fun t => pw a (w t) (ψ t)) (jp n a x (w x) (ψ x)) x ∧
    HasDerivAt (fun t => mw a (w t) (ψ t)) (jm n a x (w x) (ψ x)) x := by
  have hn1 : n - 1 ≠ 0 := sub_ne_zero.2 hn
  have hq := hasDerivAt_qw (a := a) hw hψ h0 h2
  subst ew eψ
  refine ⟨?_, ?_, ?_, ?_⟩
  · refine ((hq.div_const (n - 1)).const_add 1).congr_deriv ?_
    unfold jb bw pw mw dwx dpx qw
    field_simp
    ring
  · refine ((hasDerivAt_id' x).mul (hw.const_add 1)).congr_deriv ?_
    unfold jc dwx qw
    field_simp
    ring
  · refine ((hψ.const_mul a).div hw h0).congr_deriv ?_
    unfold jp cw pw mw dwx dpx qw
    rw [show x - x * (1 + w x) = -(x * w x) by ring]
    field_simp
    ring
  · refine (((hψ.const_sub 2).const_mul (-a)).div (hw.add_const 2) h2).congr_deriv ?_
    unfold jm cw pw mw dwx dpx qw
    rw [show x + x * (1 + w x) = x * (w x + 2) by ring]
    field_simp
    ring

end

end DSS.EchoFreeLiftAlg
