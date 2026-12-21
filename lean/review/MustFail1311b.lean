import DSS

/-!
#1311: 6 mutated statements under the proof scripts of the true ones in `DSS/CssConstraint.lean` (the momentum
constraint along E1–E4, proof/FORMAL.md row 41). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1311b.lean     -- exit 1, with 6 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x` (the sign of x M′ = −(n − 1) b M in jet variables and for
fields; K′ = 1 in place of 0, in jet variables and for fields; a stray +1 in the jet derivative of M; the jet
derivative of K negated). The two controls of the file are proved false in it and are not broken here. Made by copying
the true theorems and changing one thing in each statement.
-/

set_option autoImplicit false

namespace DSS.CssConstraint

noncomputable section

theorem wrong_jet_M {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0)
    (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    x * dMc n x c p m b' c' p' m' = ((n - 1) * b * Mc n x b c p m) := by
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

theorem wrong_jet_K {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0)
    (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) : dKc x c p m c' p' m' = 1 := by
  have hc' : c' = (n - 1) * c * (b - 1) / x := by field_simp; linarith [h.e1]
  have hp' : p' = ((n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m)) / (x * (x - c)) := by
    field_simp; linarith [h.e3]
  have hm' : m' = (-((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m)) / (x * (x + c)) := by
    field_simp; linarith [h.e4]
  subst hc' hp' hm'
  simp only [dKc]
  field_simp
  ring

theorem wrong_hasDerivAt_dMc {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hb : HasDerivAt b b' x) (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (hx : x ≠ 0) :
    HasDerivAt (fun y => Mc n y (b y) (c y) (p y) (m y)) (dMc n x (c x) (p x) (m x) b' c' p' m' + 1) x := by
  have hd := (((hb.sub_const 1).const_mul (n - 1)).sub (hp.pow 2) |>.sub (hm.pow 2)).add
    ((hc.div (hasDerivAt_id' x) hx).mul ((hp.pow 2).sub (hm.pow 2)))
  convert hd using 1
  · funext y; simp [Mc]; try ring
  · simp [dMc]; try ring

theorem wrong_hasDerivAt_Mc {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hb : HasDerivAt b b' x) (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0) :
    HasDerivAt (fun y => Mc n y (b y) (c y) (p y) (m y)) (((n - 1) * b x * Mc n x (b x) (c x) (p x) (m x)) / x)
      x := by
  have key := jet_M h hx h1 h2
  convert hasDerivAt_dMc hb hc hp hm hx using 1
  rw [div_eq_iff hx]
  linarith [key]

theorem wrong_hasDerivAt_dKc {x : ℝ} {c p m : ℝ → ℝ} {c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x) (hx : x ≠ 0) :
    HasDerivAt (fun y => Kc y (c y) (p y) (m y)) (-dKc x (c x) (p x) (m x) c' p' m') x := by
  have hd := ((hc.mul (hp.sub hm)).div (hasDerivAt_id' x) hx).sub (hp.add hm)
  convert hd using 1
  · funext y; simp [Kc]; try ring
  · simp [dKc]
    field_simp
    try ring

theorem wrong_hasDerivAt_Kc {n x : ℝ} {b c p m : ℝ → ℝ} {b' c' p' m' : ℝ}
    (hc : HasDerivAt c c' x) (hp : HasDerivAt p p' x) (hm : HasDerivAt m m' x)
    (h : Eqs n x (b x) (c x) (p x) (m x) b' c' p' m') (hx : x ≠ 0) (h1 : x - c x ≠ 0) (h2 : x + c x ≠ 0) :
    HasDerivAt (fun y => Kc y (c y) (p y) (m y)) 1 x := by
  have := hasDerivAt_dKc hc hp hm hx
  rwa [jet_K h hx h1 h2] at this

end

end DSS.CssConstraint
