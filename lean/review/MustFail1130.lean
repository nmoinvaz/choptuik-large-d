import DSS

/-!
#1130: five mutated identities under the proofs of the true ones. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1130.lean      -- exit 1, with five errors

It shows that the proof scripts of `DSS/MomentumConstraint.lean`, `DSS/FactoredGundlach.lean` and `DSS/MobiusForm.lean`
do not close a false goal. Each mutation is also proved false at a rational point there (the `_control` theorems).
-/

namespace DSS.Review1130

open Matrix DSS.MomentumConstraint DSS.FactoredGundlach

/-- The Choptuik form with n in place of n − 1. -/
theorem wrongA (n x p m a c pτ mτ aτ px mx ax cx aτx axx : ℝ) (hx : x ≠ 0) (ha0 : a ≠ 0)
    (hc : ceq n x a c cx) (hp : peq n x p m c pτ px cx) (hm : meq n x p m c mτ mx cx)
    (ha : x * ax = a * hrhs n p m a)
    (hax : ax + x * axx = ax * hrhs n p m a + a * hrhsx n p m a px mx ax)
    (haτ : x * aτx = aτ * hrhs n p m a + a * hrhsτ n p m a pτ mτ aτ) :
    x * resAx x p m a c aτ ax px mx cx aτx axx = -n * a ^ 2 * resA x p m a c aτ ax := by
  unfold ceq peq meq at *
  unfold resAx resA fluxx flux
  unfold hrhs hrhsx hrhsτ at *
  linear_combination (norm := skip) (x / a) * hax + (1 / a) * haτ + (p / x) * hp + (m / x) * hm
    - ((aτ + x * ax) / a ^ 2) * ha + ((p - m) * (p + m) / (2 * x)) * hc
  field_simp
  ring

/-- The Gundlach form with the flux term of the slaving flipped (`mc_check.py --mutate=flux`). -/
theorem wrongS (n x p m a c pτ mτ aτ px mx ax cx aτx : ℝ) (hx : x ≠ 0) (ha0 : a ≠ 0)
    (hc : ceq n x a c cx) (hp : peq n x p m c pτ px cx) (hm : meq n x p m c mτ mx cx)
    (hs : aτ = a * (-flux x p m c - hrhs n p m a))
    (hsx : aτx = ax * (-flux x p m c - hrhs n p m a)
      + a * (-fluxx x p m c px mx cx - hrhsx n p m a px mx ax)) :
    resSτ n x p m a pτ mτ aτ ax aτx = (n - 1) * a ^ 2 * resS n x p m a ax := by
  unfold ceq peq meq at *
  unfold resSτ resS
  unfold fluxx flux hrhs hrhsx hrhsτ at *
  linear_combination (norm := skip) (x / a) * hsx - (p / x) * hp - (m / x) * hm
    - ((x * ax - (n - 1) * a ^ 3) / a ^ 2) * hs - ((p - m) * (p + m) / (2 * x)) * hc
  field_simp
  ring

/-- The band determinant with S0' = 1/(x (x² + 1)) (`derive_s.py --mutate=8`). -/
theorem wrongBand (x ω j : ℝ) (hx : x ≠ 0) (hx1 : x ^ 2 ≠ 1) :
    (phaseN x ω 1 (j * (1 / (x * (x ^ 2 + 1)))) 0).det = j * (j - 1) / (x ^ 2 - 1) := by
  have hd : x ^ 2 - 1 ≠ 0 := sub_ne_zero.mpr hx1
  have hd' : x ^ 2 + 1 ≠ 0 := by positivity
  rw [phaseN_det_real]
  field_simp
  ring

/-- The centre rows with x p1_x = (s + 1) X P (`derive_s.py --mutate=14`). -/
theorem wrongCentre (n x ω cz pz s X P M C Bt Pθ p1x : ℝ) (hx : x ≠ 0) (hx1 : x ^ 2 ≠ 1)
    (hpx : x * p1x = (s + 1) * X * P) :
    rowGp n x ω cz 1 (pz * x) (-(pz * x)) pz (X * C) (X * Bt) (X * P) (X * M) p1x (X * Pθ)
        = X * ((muC cz n s *ᵥ ![P, M]) 0 + x * ((s + n / (x ^ 2 - 1)) * P - cz * n * x * P / (x ^ 2 - 1)
          + ω * Pθ + (n - 1) * cz * pz * Bt)) := by
  have hd : x ^ 2 - 1 ≠ 0 := sub_ne_zero.mpr hx1
  have ep : p1x = (s + 1) * X * P / x := by rw [eq_div_iff hx, mul_comm]; exact hpx
  subst ep
  simp [rowGp, dg, g0, muC, mulVec, dotProduct, Fin.sum_univ_two]
  field_simp
  ring

/-- The G-frame p row's derivative with −λ in place of λ (`derive_s.py --mutate=13`), under the proof script of
`hasDerivAt_rowGp`. -/
theorem wrongRowGp (n x ω c0 B0 p0 m0 p0x p0θ c1 B1 p1 m1 p1x p1θ E Ex : ℝ) (hB : B0 ≠ 0)
    (hEx : Ex = E * (n * S0d x)) :
    HasDerivAt (fun ε => rowP n x ω (c0 + ε * (E * c1)) (g0 n (c0 + ε * (E * c1)) (B0 + ε * (E * B1)))
        (p0 + ε * (E * p1)) (m0 + ε * (E * m1)) (p0x + ε * (Ex * p1 + E * p1x)) (p0θ + ε * (E * p1θ)))
      (E * (rowGp n x ω c0 B0 p0 m0 p0x c1 B1 p1 m1 p1x p1θ
        - 2 * x * (x - c0) * (n / (x * (x ^ 2 - 1))) * p1)) 0 := by
  have lin : ∀ u v : ℝ, HasDerivAt (fun ε : ℝ => u + ε * v) v 0 := fun u v => by
    simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const v).const_add u
  have hc := lin c0 (E * c1)
  have hp := lin p0 (E * p1)
  have hinv := (hasDerivAt_const (0 : ℝ) (1 : ℝ)).fun_div (lin B0 (E * B1)) (by simpa using hB)
  have hg := (hc.const_mul (n - 1)).fun_mul (hinv.sub_const 1)
  have h := (((((hc.const_sub x).const_mul x).fun_mul (lin p0x (Ex * p1 + E * p1x))).fun_add
    ((lin p0θ (E * p1θ)).const_mul (ω * x))).fun_sub (hg.fun_mul hp)).fun_add (hc.fun_mul hp) |>.fun_sub
    ((hc.const_mul (n / 2)).fun_mul (hp.fun_add (lin m0 (E * m1))))
  convert h using 1
  · rfl
  subst hEx
  have hl : n / (x * (x ^ 2 - 1)) = n * S0d x := by unfold S0d; ring
  unfold rowGp dg g0
  rw [hl]
  simp only [zero_mul, add_zero]
  field_simp
  ring

end DSS.Review1130
