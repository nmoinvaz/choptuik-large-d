import DSS

/-!
#1135: 25 mutated statements under the proof scripts of the true ones in `DSS/Proposition3Orders.lean` (sections 1–3:
eq:E12, the series S1–S4 and their coefficients; FORMAL.md row 7). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135zr.lean      -- exit 1, with 26 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135zr.py`, which copies each true theorem and changes only its
statement.
-/

namespace DSS.Proposition3Orders

open PowerSeries Set Filter Topology
open DSS.Proposition3 DSS.Proposition3Cons

noncomputable section

/-- n + 1 in place of n: false at u.b = u.c = 1, d.b = 1, every other entry 0, where lin1 moves from −(n − 1) to −n and
a derivative is unique (check_orders.py, part 5). -/
theorem wrong_hasDerivAt_E1 (n x : ℝ) (u d : Pt12) :
    HasDerivAt (fun t => E1 n x (line12 u d t)) (lin1 (n + 1) x u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (L u.cx d.cx).const_mul x
  have h2 := ((L u.c d.c).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)
  convert h1.sub h2 using 1
  · funext t; simp only [E1, line12, Pi.mul_apply, Pi.sub_apply]
  · simp only [lin1]; ring

/-- 2·lin2 in place of lin2: false at n = 2, u.b = d.b = 1, every other entry 0, where lin2 = 1 and a derivative is
unique (check_orders.py, part 5). -/
theorem wrong_hasDerivAt_E2 (n x : ℝ) (u d : Pt12) :
    HasDerivAt (fun t => E2 n x (line12 u d t)) (2 * lin2 n x u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (L u.bx d.bx).const_mul x
  have h2 := (L u.b d.b).mul (((L u.p d.p).mul (L u.p d.p)).add ((L u.m d.m).mul (L u.m d.m)))
  have h3 := ((L u.b d.b).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)
  convert (h1.sub h2).add h3 using 1
  · funext t; simp only [E2, line12, Pi.mul_apply, Pi.add_apply, Pi.sub_apply]; ring
  · simp only [lin2, Pi.mul_apply, Pi.add_apply]; ring

/-- E² in place of E: false at E = 2, n = 2, u.b = u.c = 1, d.b = 1, every other entry 0, −2 against −4
(check_orders.py, part 5). -/
theorem wrong_lin1_smul (n x E : ℝ) (u d : Pt12) : lin1 n x u (smul12 E d) = E ^ 2 * lin1 n x u d := by
  simp only [lin1, smul12]; ring

/-- E + 1 in place of E: false at E = 0, n = 2, u.b = d.b = 1, every other entry 0, 0 against 1 (check_orders.py, part
5). -/
theorem wrong_lin2_smul (n x E : ℝ) (u d : Pt12) : lin2 n x u (smul12 E d) = (E + 1) * lin2 n x u d := by
  simp only [lin2, smul12]; ring

/-- h in place of h²: false at h = 2, b = c = β = 1, every other input 0, 3 against 3/2 (check_orders.py, part 5). -/
theorem wrong_S1_link (h x dPhi p m b bx c cx u v be bex ga gax : ℝ) (hh : h ≠ 0) :
    S1 h x dPhi b c be ga gax = h * lin1 (1 / h ^ 2) x ⟨p, m, b, bx, c, cx⟩ (pert12 h dPhi u v be bex ga gax) := by
  simp only [S1, lin1, pert12, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

/-- n = 1/h in place of 1/h²: false at h = 2, b = β = 1, every other input 0, −3 against −2 (check_orders.py, part 5).
-/
theorem wrong_S2_link (h x dPhi p m b bx c cx u v be bex ga gax : ℝ) (hh : h ≠ 0) :
    S2 h x dPhi p m b u v be bex =
      h ^ 2 * lin2 (1 / h) x ⟨p, m, b, bx, c, cx⟩ (pert12 h dPhi u v be bex ga gax) := by
  simp only [S2, lin2, pert12, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

/-- h ≠ 1 in place of h ≠ 0: false at h = 0, b = c = u = 1, every other input 0, where S3 = −1/2 and h²·lin3 = 0
(check_orders.py, part 5). -/
theorem wrong_S3_link (h x w dPhi p px pt m mx mt b c u ux ut v vx vt be ga : ℝ) (hh : h ≠ 1) :
    S3 h x w dPhi p px m b c u ux ut v be ga =
      h ^ 2 * lin3 (1 / h ^ 2) x w ⟨p, px, pt, m, mx, mt, b, c⟩ (pert34 h dPhi u ux ut v vx vt be ga) := by
  simp only [S3, lin3, pert34, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

/-- n = 1/h² + 1 in place of 1/h²: false at h = 1, b = c = u = 1, every other input 0, 1/2 against 1 (check_orders.py,
part 5). -/
theorem wrong_S4_link (h x w dPhi p px pt m mx mt b c u ux ut v vx vt be ga : ℝ) (hh : h ≠ 0) :
    S4 h x w dPhi p m mx b c u v vx vt be ga =
      h ^ 2 * lin4 (1 / h ^ 2 + 1) x w ⟨p, px, pt, m, mx, mt, b, c⟩ (pert34 h dPhi u ux ut v vx vt be ga) := by
  simp only [S4, lin4, pert34, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

section maps
variable {R R' : Type*} [CommRing R] [CommRing R'] [Algebra ℝ R] [Algebra ℝ R'] (φ : R →ₐ[ℝ] R')

/-- x + 1 in place of x on the right: false at R = R′ = ℝ, φ the identity, X = x = 0, Φ′ = γ = 1, every other input 0, 1
against 0 (check_orders.py, part 5). -/
theorem wrong_S1_map (X : R) (x dPhi : ℝ) (b c be ga gax : R) :
    φ (S1 X x dPhi b c be ga gax) = S1 (φ X) (x + 1) dPhi (φ b) (φ c) (φ be) (φ ga) (φ gax) := by
  simp only [S1, map_sub, map_mul, map_add, map_pow, map_one, AlgHom.commutes]
end maps

section maps
variable {R R' : Type*} [CommRing R] [CommRing R'] [Algebra ℝ R] [Algebra ℝ R'] (φ : R →ₐ[ℝ] R')

/-- u and v exchanged on the right: false at R = R′ = ℝ, φ the identity, X = p = b = u = 1, every other input 0, −2
against 0 (check_orders.py, part 5). -/
theorem wrong_S2_map (X : R) (x dPhi : ℝ) (p m b u v be bex : R) :
    φ (S2 X x dPhi p m b u v be bex) = S2 (φ X) x dPhi (φ p) (φ m) (φ b) (φ v) (φ u) (φ be) (φ bex) := by
  simp only [S2, map_sub, map_mul, map_add, map_pow, map_one, map_ofNat, AlgHom.commutes]
end maps

section maps
variable {R R' : Type*} [CommRing R] [CommRing R'] [Algebra ℝ R] [Algebra ℝ R'] (φ : R →ₐ[ℝ] R')

/-- v in place of u on the right: false at R = R′ = ℝ, φ the identity, X = x = 0, b = c = u = 1, every other input 0,
−1/2 against 0 (check_orders.py, part 5). -/
theorem wrong_S3_map (X : R) (x w dPhi : ℝ) (p px m b c u ux ut v be ga : R) :
    φ (S3 X x w dPhi p px m b c u ux ut v be ga) =
      S3 (φ X) x w dPhi (φ p) (φ px) (φ m) (φ b) (φ c) (φ v) (φ ux) (φ ut) (φ v) (φ be) (φ ga) := by
  simp only [S3, map_sub, map_mul, map_add, map_pow, map_one, AlgHom.commutes]
end maps

section maps
variable {R R' : Type*} [CommRing R] [CommRing R'] [Algebra ℝ R] [Algebra ℝ R'] (φ : R →ₐ[ℝ] R')

/-- u in place of v on the right: false at R = R′ = ℝ, φ the identity, X = x = 0, b = c = u = 1, every other input 0,
1/2 against 1 (check_orders.py, part 5). -/
theorem wrong_S4_map (X : R) (x w dPhi : ℝ) (p m mx b c u v vx vt be ga : R) :
    φ (S4 X x w dPhi p m mx b c u v vx vt be ga) =
      S4 (φ X) x w dPhi (φ p) (φ m) (φ mx) (φ b) (φ c) (φ u) (φ u) (φ vx) (φ vt) (φ be) (φ ga) := by
  simp only [S4, map_sub, map_mul, map_add, map_pow, map_one, AlgHom.commutes]
end maps

/-- h in place of h²: false at the constant polynomials b = c = u = 1, every other input 0, h = 2, 7/2 against 7/4
(check_orders.py, part 5). -/
theorem wrong_S3_trunc (x w dPhi : ℝ) (p px m b c u ux ut v be ga : Polynomial ℝ) (pt mx mt vx vt : ℝ) :
    S3 (X : ℝ⟦X⟧) x w dPhi p px m b c u ux ut v be ga =
      ((S3 (R := Polynomial ℝ) Polynomial.X x w dPhi p px m b c u ux ut v be ga : Polynomial ℝ) : ℝ⟦X⟧) ∧
    ∀ h : ℝ, h ≠ 0 → (S3 (R := Polynomial ℝ) Polynomial.X x w dPhi p px m b c u ux ut v be ga).eval h =
      h * lin3 (1 / h ^ 2) x w ⟨p.eval h, px.eval h, pt, m.eval h, mx, mt, b.eval h, c.eval h⟩
        (pert34 h dPhi (u.eval h) (ux.eval h) (ut.eval h) (v.eval h) vx vt (be.eval h) (ga.eval h)) := by
  constructor
  · have := S3_map (Polynomial.coeToPowerSeries.algHom ℝ) Polynomial.X x w dPhi p px m b c u ux ut v be ga
    simpa [Polynomial.coeToPowerSeries.algHom_apply] using this.symm
  · intro h hh
    have := S3_map (Polynomial.aeval h) Polynomial.X x w dPhi p px m b c u ux ut v be ga
    simp only [Polynomial.coe_aeval_eq_eval, Polynomial.eval_X] at this
    rw [this]
    exact S3_link h x w dPhi _ _ pt _ mx mt _ _ _ _ _ _ vx vt _ _ hh

/-- X^(j+1) in place of X^j: false at X = 0 (the zero series), j = 0, b = c = u = 1, every other input 0, −1/2 against 0
(check_orders.py, part 5). -/
theorem wrong_S3_shift (X : ℝ⟦X⟧) (j : ℕ) (x w dPhi : ℝ) (p px m b c u ux ut v be ga : ℝ⟦X⟧) :
    S3 X x w dPhi p px m b c (X ^ j * u) (X ^ j * ux) (X ^ j * ut) (X ^ j * v) (X ^ j * be) (X ^ j * ga) =
      X ^ (j + 1) * S3 X x w dPhi p px m b c u ux ut v be ga := by
  simp only [S3]; ring

/-- X^(j+1)·v in place of X^j·v: false at X = 0 (the zero series), j = 0, b = c = v = 1, every other input 0, 0 against
1/2 (check_orders.py, part 5). -/
theorem wrong_S4_shift (X : ℝ⟦X⟧) (j : ℕ) (x w dPhi : ℝ) (p m mx b c u v vx vt be ga : ℝ⟦X⟧) :
    S4 X x w dPhi p m mx b c (X ^ j * u) (X ^ (j + 1) * v) (X ^ j * vx) (X ^ j * vt) (X ^ j * be) (X ^ j * ga) =
      X ^ j * S4 X x w dPhi p m mx b c u v vx vt be ga := by
  simp only [S4]; ring

/-- +β_k in place of −β_k: false at k = 0, b = c = β = 1, every other input 0, −1 against 1 (check_orders.py, part 5).
-/
theorem wrong_coeffS1 {k : ℕ} (x dPhi : ℝ) (b c be ga gax : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1) (hc0 : coeff 0 c = 1)
    (hbe : X ^ k ∣ be) (hga : X ^ k ∣ ga) (hgax : X ^ k ∣ gax) :
    coeff k (S1 X x dPhi b c be ga gax) = -x * dPhi * coeff k ga + coeff k be := by
  obtain ⟨b', hb'⟩ := hb
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨ga', rfl⟩ := hga
  obtain ⟨gax', rfl⟩ := hgax
  have eb : b = 1 + X ^ 3 * b' := by rw [← hb']; ring
  subst eb
  have key : S1 X x dPhi (1 + X ^ 3 * b') c (X ^ k * be') (X ^ k * ga') (X ^ k * gax') =
      X ^ k * (algebraMap ℝ ℝ⟦X⟧ x * (X ^ 2 * gax' - algebraMap ℝ ℝ⟦X⟧ dPhi * ga')
        - (1 - X ^ 2) * (ga' * (X ^ 3 * b') + c * be')) := by
    simp only [S1]; ring
  rw [key]
  have hc0' : constantCoeff c = 1 := by rw [← coeff_zero_eq_constantCoeff_apply]; exact hc0
  simp only [coeff_X_pow_mul', le_refl, ite_true, Nat.sub_self]
  simp [hc0']
  ring

/-- k < j + 4 in place of k < j + 3: false at k = 3, j = 0, p = m = X, b = u = 1, every other input 0, where order 3 of
S2 is −2 and (1 − xΦ′)β₃ = 0 (check_orders.py, part 5). -/
theorem wrong_coeffS2 {k j : ℕ} (hk : k < j + 4) (x dPhi : ℝ) (p m b u v be bex : ℝ⟦X⟧) (hp : X ∣ p) (hm : X ∣ m)
    (hb : X ^ 3 ∣ b - 1) (hu : X ^ j ∣ u) (hv : X ^ j ∣ v) (hbe : X ^ k ∣ be) (hbex : X ^ k ∣ bex) :
    coeff k (S2 X x dPhi p m b u v be bex) = (1 - x * dPhi) * coeff k be := by
  obtain ⟨b', hb'⟩ := hb
  obtain ⟨p', rfl⟩ := hp
  obtain ⟨m', rfl⟩ := hm
  obtain ⟨u', rfl⟩ := hu
  obtain ⟨v', rfl⟩ := hv
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨bex', rfl⟩ := hbex
  have eb : b = 1 + X ^ 3 * b' := by rw [← hb']; ring
  subst eb
  have key : S2 X x dPhi (X * p') (X * m') (1 + X ^ 3 * b') (X ^ j * u') (X ^ j * v') (X ^ k * be') (X ^ k * bex') =
      X ^ k * (algebraMap ℝ ℝ⟦X⟧ x * (X ^ 2 * bex' - algebraMap ℝ ℝ⟦X⟧ dPhi * be')
        - X ^ 2 * be' * (X ^ 2 * p' ^ 2 + X ^ 2 * m' ^ 2) + (1 - X ^ 2) * be' * (1 + 2 * X ^ 3 * b'))
      - X ^ (j + 3) * (2 * (1 + X ^ 3 * b') * (p' * u' + m' * v')) := by
    simp only [S2]; ring
  rw [key, map_sub]
  simp only [coeff_X_pow_mul', le_refl, ite_true, Nat.sub_self, show ¬ j + 3 ≤ k by omega, ite_false, sub_zero]
  simp
  ring

/-- X²cv in place of X²cu: false at c = u = 1, every other input 0, coefficient 2, 1 against 0 (check_orders.py, part
5). -/
theorem wrong_S3_expand (x w dPhi : ℝ) (p' px m' b' c u ux ut v be' ga' : ℝ⟦X⟧) :
    S3 X x w dPhi (X * p') px (X * m') (1 + X ^ 3 * b') c u ux ut v (X ^ 3 * be') (X ^ 3 * ga') =
      algebraMap ℝ ℝ⟦X⟧ x * (algebraMap ℝ ℝ⟦X⟧ x - c) * (X ^ 2 * ux - algebraMap ℝ ℝ⟦X⟧ dPhi * u)
        + X ^ 2 * algebraMap ℝ ℝ⟦X⟧ (w * x) * ut + X ^ 2 * (c * v) - algebraMap ℝ ℝ⟦X⟧ (1 / 2) * c * (u + v)
        + X ^ 3 * (-(X ^ 2 * algebraMap ℝ ℝ⟦X⟧ x * ga' * px)
          - (1 - X ^ 2) * (ga' * X ^ 3 * b' + c * be') * X * p' - (1 - X ^ 2) * c * b' * u
          + X ^ 2 * ga' * X * p' - algebraMap ℝ ℝ⟦X⟧ (1 / 2) * ga' * (X * p' + X * m')) := by
  simp only [S3]; ring

/-- +X²cv in place of −X²cv: false at c = v = 1, every other input 0, coefficient 2, −1 against 1 (check_orders.py, part
5). -/
theorem wrong_S4_expand (x w dPhi : ℝ) (p' m' mx b' c u v vx vt be' ga' : ℝ⟦X⟧) :
    S4 X x w dPhi (X * p') (X * m') mx (1 + X ^ 3 * b') c u v vx vt (X ^ 3 * be') (X ^ 3 * ga') =
      algebraMap ℝ ℝ⟦X⟧ x * (algebraMap ℝ ℝ⟦X⟧ x + c) * (X ^ 2 * vx - algebraMap ℝ ℝ⟦X⟧ dPhi * v)
        + X ^ 2 * algebraMap ℝ ℝ⟦X⟧ (w * x) * vt + X ^ 2 * (c * v) + algebraMap ℝ ℝ⟦X⟧ (1 / 2) * c * (u + v)
        + X ^ 3 * (X ^ 2 * algebraMap ℝ ℝ⟦X⟧ x * ga' * mx
          + (1 - X ^ 2) * (ga' * X ^ 3 * b' + c * be') * X * m' + (1 - X ^ 2) * c * b' * v
          - X ^ 2 * ga' * X * m' + algebraMap ℝ ℝ⟦X⟧ (1 / 2) * ga' * (X * p' + X * m')) := by
  simp only [S4]; ring

/-- u₀ − v₀ in place of u₀ + v₀: false at b = c = v = 1, every other input 0, −1/2 against 1/2 (check_orders.py, part
5). -/
theorem wrong_coeff0S3 (x w dPhi : ℝ) (p px m b c u ux ut v be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1) (hc0 : coeff 0 c = 1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 0 (S3 X x w dPhi p px m b c u ux ut v be ga) =
      -x * (x - 1) * dPhi * coeff 0 u - (coeff 0 u - coeff 0 v) / 2 := by
  obtain ⟨b', hb'⟩ := hb
  obtain ⟨p', rfl⟩ := hp
  obtain ⟨m', rfl⟩ := hm
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨ga', rfl⟩ := hga
  have eb : b = 1 + X ^ 3 * b' := by rw [← hb']; ring
  subst eb
  have hc0' : constantCoeff c = 1 := by rw [← coeff_zero_eq_constantCoeff_apply]; exact hc0
  rw [S3_expand]
  simp [hc0']
  ring

/-- −u₀ in place of +u₀: false at b = c = u = 1, G₁ = 0, every other input 0, 1 against −1 (check_orders.py, part 5). -/
theorem wrong_coeff2S3 (x w dPhi G1 : ℝ) (p px m b c u ux ut v be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 2 (S3 X x w dPhi p px m b c u ux ut v be ga) =
      -x * (x - 1) * dPhi * coeff 2 u - (coeff 2 u + coeff 2 v) / 2 - x * G1 * dPhi * coeff 0 u
        + x * (x - 1) * coeff 0 ux + w * x * coeff 0 ut - coeff 0 u + G1 * (coeff 0 u + coeff 0 v) / 2 := by
  obtain ⟨b', hb'⟩ := hb
  obtain ⟨p', rfl⟩ := hp
  obtain ⟨m', rfl⟩ := hm
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨ga', rfl⟩ := hga
  have eb : b = 1 + X ^ 3 * b' := by rw [← hb']; ring
  subst eb
  rw [S3_expand]
  simp [coeff_mul, Finset.Nat.antidiagonal_succ, coeff_X_pow, coeff_X, hc0, hc1, hc2]
  ring

/-- x − 1 in place of x + 1: false at x = Φ′ = 1, b = c = v = 1, every other input 0, −3/2 against 1/2 (check_orders.py,
part 5). -/
theorem wrong_coeff0S4 (x w dPhi : ℝ) (p m mx b c u v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1) (hc0 : coeff 0 c = 1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 0 (S4 X x w dPhi p m mx b c u v vx vt be ga) =
      -x * (x - 1) * dPhi * coeff 0 v + (coeff 0 u + coeff 0 v) / 2 := by
  obtain ⟨b', hb'⟩ := hb
  obtain ⟨p', rfl⟩ := hp
  obtain ⟨m', rfl⟩ := hm
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨ga', rfl⟩ := hga
  have eb : b = 1 + X ^ 3 * b' := by rw [← hb']; ring
  subst eb
  have hc0' : constantCoeff c = 1 := by rw [← coeff_zero_eq_constantCoeff_apply]; exact hc0
  rw [S4_expand]
  simp [hc0']
  ring

/-- +v₀ in place of −v₀: false at b = c = v = 1, G₁ = 0, every other input 0, −1 against 1 (check_orders.py, part 5). -/
theorem wrong_coeff2S4 (x w dPhi G1 : ℝ) (p m mx b c u v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 2 (S4 X x w dPhi p m mx b c u v vx vt be ga) =
      -x * (x + 1) * dPhi * coeff 2 v + (coeff 2 u + coeff 2 v) / 2 + x * G1 * dPhi * coeff 0 v
        + x * (x + 1) * coeff 0 vx + w * x * coeff 0 vt + coeff 0 v - G1 * (coeff 0 u + coeff 0 v) / 2 := by
  obtain ⟨b', hb'⟩ := hb
  obtain ⟨p', rfl⟩ := hp
  obtain ⟨m', rfl⟩ := hm
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨ga', rfl⟩ := hga
  have eb : b = 1 + X ^ 3 * b' := by rw [← hb']; ring
  subst eb
  rw [S4_expand]
  simp [coeff_mul, Finset.Nat.antidiagonal_succ, coeff_X_pow, coeff_X, hc0, hc1, hc2]
  ring

/-- order j + 1 in place of j + 2: false at j = 0, b = c = u = 1, G₁ = 0, every other input 0, where order 1 of S3 is 0
and T31 = 1 (check_orders.py, part 5). -/
theorem wrong_coeffS3 {j : ℕ} (x w dPhi G1 : ℝ) (p px m b c u ux ut v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1) (hp : X ∣ p) (hm : X ∣ m)
    (hu : X ^ j ∣ u) (hux : X ^ j ∣ ux) (hut : X ^ j ∣ ut) (hv : X ^ j ∣ v)
    (hbe : X ^ (j + 3) ∣ be) (hga : X ^ (j + 3) ∣ ga) :
    coeff j (S3 X x w dPhi p px m b c u ux ut v be ga) = T30 (pjc x w dPhi G1 j u ux ut v vx vt) ∧
      coeff (j + 1) (S3 X x w dPhi p px m b c u ux ut v be ga) = T31 (pjc x w dPhi G1 j u ux ut v vx vt) := by
  obtain ⟨u', rfl⟩ := hu
  obtain ⟨ux', rfl⟩ := hux
  obtain ⟨ut', rfl⟩ := hut
  obtain ⟨v', rfl⟩ := hv
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨ga', rfl⟩ := hga
  have e3 : ∀ f : ℝ⟦X⟧, X ^ (j + 3) * f = X ^ j * (X ^ 3 * f) := fun f => by ring
  have hbe3 : (X : ℝ⟦X⟧) ^ 3 ∣ X ^ 3 * be' := dvd_mul_right _ _
  have hga3 : (X : ℝ⟦X⟧) ^ 3 ∣ X ^ 3 * ga' := dvd_mul_right _ _
  rw [e3, e3, S3_shift]
  simp only [pjc, pj, T30, T31, coeff_X_pow_mul', le_refl, ite_true, Nat.sub_self,
    show j ≤ j + 2 by omega, Nat.add_sub_cancel_left]
  exact ⟨coeff0S3 x w dPhi p px m b c u' ux' ut' v' _ _ hb hc0 hp hm hbe3 hga3,
    coeff2S3 x w dPhi G1 p px m b c u' ux' ut' v' _ _ hb hc0 hc1 hc2 hp hm hbe3 hga3⟩

/-- γ at order j + 1 in place of j + 3: false at j = 0, b = c = 1, p = γ = X, G₁ = 0, every other input 0, where order 2
of S4 is 1/2 and T41 = 0 (check_orders.py, part 5). -/
theorem wrong_coeffS4 {j : ℕ} (x w dPhi G1 : ℝ) (p m mx b c u ux ut v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1) (hp : X ∣ p) (hm : X ∣ m)
    (hu : X ^ j ∣ u) (hv : X ^ j ∣ v) (hvx : X ^ j ∣ vx) (hvt : X ^ j ∣ vt)
    (hbe : X ^ (j + 3) ∣ be) (hga : X ^ (j + 1) ∣ ga) :
    coeff j (S4 X x w dPhi p m mx b c u v vx vt be ga) = T40 (pjc x w dPhi G1 j u ux ut v vx vt) ∧
      coeff (j + 2) (S4 X x w dPhi p m mx b c u v vx vt be ga) = T41 (pjc x w dPhi G1 j u ux ut v vx vt) := by
  obtain ⟨u', rfl⟩ := hu
  obtain ⟨v', rfl⟩ := hv
  obtain ⟨vx', rfl⟩ := hvx
  obtain ⟨vt', rfl⟩ := hvt
  obtain ⟨be', rfl⟩ := hbe
  obtain ⟨ga', rfl⟩ := hga
  have e3 : ∀ f : ℝ⟦X⟧, X ^ (j + 3) * f = X ^ j * (X ^ 3 * f) := fun f => by ring
  have hbe3 : (X : ℝ⟦X⟧) ^ 3 ∣ X ^ 3 * be' := dvd_mul_right _ _
  have hga3 : (X : ℝ⟦X⟧) ^ 3 ∣ X ^ 3 * ga' := dvd_mul_right _ _
  rw [e3, e3, S4_shift]
  simp only [pjc, pj, T40, T41, coeff_X_pow_mul', le_refl, ite_true, Nat.sub_self,
    show j ≤ j + 2 by omega, Nat.add_sub_cancel_left]
  exact ⟨coeff0S4 x w dPhi p m mx b c u' v' vx' vt' _ _ hb hc0 hp hm hbe3 hga3,
    coeff2S4 x w dPhi G1 p m mx b c u' v' vx' vt' _ _ hb hc0 hc1 hc2 hp hm hbe3 hga3⟩

end

end DSS.Proposition3Orders
