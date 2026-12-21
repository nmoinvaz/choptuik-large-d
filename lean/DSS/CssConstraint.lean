import Mathlib

/-!
# The momentum constraint along E1–E4 (notes/SUPERCRITICAL.md §2.6; proof/FORMAL.md row 41; #1311)

E1–E4 are the self-similar equations of the repository (README "Large D"; `hp/src/model.rs`), for fields b, c, p, m of
x with G = (n − 1) c (b − 1):

* E1: x c′ = (n − 1) c (b − 1);
* E2: x b′ = b (p² + m²) − (n − 1) b (b − 1);
* E3: x (x − c) p′ = G p − c p + (n/2) c (p + m);
* E4: x (x + c) m′ = −G m + c m − (n/2) c (p + m).

They do not contain the momentum constraint G_tr = κ_E T_tr, which for a CSS solution is the algebraic relation
M = 0 with M = (n − 1)(b − 1) − p² − m² + (c/x)(p² − m²) (`Mc`). The note says that along E1–E4, x M′ = −(n − 1) b M for
every n (`brady_map.py`, check 2b), so M = 0 holds everywhere once it holds at one point. It also says that
κ_B ∝ c (p − m)/x − (p + m) is constant (`brady_map.py`, check 2, stated there at n = 2).

* `jet_M`, `jet_K`: the two identities in jet variables (values and derivatives at a point as independent numbers, E1–E4
  as hypotheses), with x, x − c, x + c non-zero.
* `hasDerivAt_Mc`, `hasDerivAt_Kc`: the same for fields differentiable at x, with `HasDerivAt`: M has derivative
  −(n − 1) b M/x, and c (p − m)/x − (p + m) has derivative 0. The second holds for every n, not only n = 2.

Not in Lean: that E1–E4 are the Einstein–scalar equations (the transcription), the map to Brady's variables
(`brady_map.py` check 3), and the integration of x M′ = −(n − 1) b M (M ≠ 0 grows like x^(−(n−1) b) toward the centre).
Each identity has a control, a mutated statement proved false at a rational point.
-/

namespace DSS.CssConstraint

noncomputable section

/-- The constraint M. -/
def Mc (n x b c p m : ℝ) : ℝ := (n - 1) * (b - 1) - p ^ 2 - m ^ 2 + c / x * (p ^ 2 - m ^ 2)

/-- The derivative of M along fields with derivatives b′, c′, p′, m′ at x. -/
def dMc (n x c p m b' c' p' m' : ℝ) : ℝ :=
  (n - 1) * b' - 2 * p * p' - 2 * m * m' + (c' * x - c) / x ^ 2 * (p ^ 2 - m ^ 2)
    + c / x * (2 * p * p' - 2 * m * m')

/-- κ_B up to the constant factor 1/(2√(2π)). -/
def Kc (x c p m : ℝ) : ℝ := c * (p - m) / x - (p + m)

/-- The derivative of K. -/
def dKc (x c p m c' p' m' : ℝ) : ℝ :=
  c' * (p - m) / x + c * (p' - m') / x - c * (p - m) / x ^ 2 - (p' + m')

/-- E1–E4 at a point, as equations between values and derivatives. -/
structure Eqs (n x b c p m b' c' p' m' : ℝ) : Prop where
  e1 : x * c' = (n - 1) * c * (b - 1)
  e2 : x * b' = b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1)
  e3 : x * (x - c) * p' = (n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m)
  e4 : x * (x + c) * m' = -((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m)

theorem jet_M {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0)
    (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    x * dMc n x c p m b' c' p' m' = -((n - 1) * b * Mc n x b c p m) := by
  have hc' : c' = (n - 1) * c * (b - 1) / x := by field_simp; linarith [h.e1]
  have hb' : b' = (b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1)) / x := by field_simp; linarith [h.e2]
  have hp' : p' = ((n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m)) / (x * (x - c)) := by
    field_simp; linarith [h.e3]
  have hm' : m' = (-((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m)) / (x * (x + c)) := by
    field_simp; linarith [h.e4]
  subst hc' hb' hp' hm'
  simp only [dMc, Mc]
  field_simp
  ring

theorem jet_K {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0)
    (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) : dKc x c p m c' p' m' = 0 := by
  have hc' : c' = (n - 1) * c * (b - 1) / x := by field_simp; linarith [h.e1]
  have hp' : p' = ((n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m)) / (x * (x - c)) := by
    field_simp; linarith [h.e3]
  have hm' : m' = (-((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m)) / (x * (x + c)) := by
    field_simp; linarith [h.e4]
  subst hc' hp' hm'
  simp only [dKc]
  field_simp
  ring

theorem hasDerivAt_dMc {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hb : HasDerivAt b b' x) (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (hx : x ≠ 0) :
    HasDerivAt (fun y => Mc n y (b y) (c y) (p y) (m y)) (dMc n x (c x) (p x) (m x) b' c' p' m') x := by
  have hd := (((hb.sub_const 1).const_mul (n - 1)).sub (hp.pow 2) |>.sub (hm.pow 2)).add
    ((hc.div (hasDerivAt_id' x) hx).mul ((hp.pow 2).sub (hm.pow 2)))
  convert hd using 1
  · funext y; simp [Mc]; try ring
  · simp [dMc]; try ring

theorem hasDerivAt_Mc {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hb : HasDerivAt b b' x) (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0) :
    HasDerivAt (fun y => Mc n y (b y) (c y) (p y) (m y)) (-((n - 1) * b x * Mc n x (b x) (c x) (p x) (m x)) / x)
      x := by
  have key := jet_M h hx h1 h2
  convert hasDerivAt_dMc hb hc hp hm hx using 1
  rw [div_eq_iff hx]
  linarith [key]

theorem hasDerivAt_dKc {x : ℝ} {c p m : ℝ → ℝ} {c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x) (hx : x ≠ 0) :
    HasDerivAt (fun y => Kc y (c y) (p y) (m y)) (dKc x (c x) (p x) (m x) c' p' m') x := by
  have hd := ((hc.mul (hp.sub hm)).div (hasDerivAt_id' x) hx).sub (hp.add hm)
  convert hd using 1
  · funext y; simp [Kc]; try ring
  · simp [dKc]
    field_simp
    try ring

theorem hasDerivAt_Kc {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0) :
    HasDerivAt (fun y => Kc y (c y) (p y) (m y)) 0 x := by
  have := hasDerivAt_dKc hc hp hm hx
  rwa [jet_K h hx h1 h2] at this

/-- Control: M's derivative with the opposite sign is false at n = 2, x = 1, b = 3, c = m = 0, p = 1. -/
theorem control_jet_M_sign : ¬ ∀ (n x b c p m b' c' p' m' : ℝ), Eqs n x b c p m b' c' p' m' → x ≠ 0 →
    x - c ≠ 0 → x + c ≠ 0 → x * dMc n x c p m b' c' p' m' = (n - 1) * b * Mc n x b c p m := by
  intro h
  have h1 := h 2 1 3 0 1 0 (-3) 0 0 0 ⟨by norm_num, by norm_num, by norm_num, by norm_num⟩ (by norm_num)
    (by norm_num) (by norm_num)
  norm_num [dMc, Mc] at h1

/-- Control: K's derivative is not 1: false at the same point. -/
theorem control_jet_K_const : ¬ ∀ (n x b c p m b' c' p' m' : ℝ), Eqs n x b c p m b' c' p' m' → x ≠ 0 →
    x - c ≠ 0 → x + c ≠ 0 → dKc x c p m c' p' m' = 1 := by
  intro h
  have h1 := h 2 1 3 0 1 0 (-3) 0 0 0 ⟨by norm_num, by norm_num, by norm_num, by norm_num⟩ (by norm_num)
    (by norm_num) (by norm_num)
  norm_num [dKc] at h1

end

end DSS.CssConstraint
