import DSS.Proposition3Cons

/-!
# Proposition 3 of the math paper, (iii): the WKB orders past the first (#1135)

`DSS/Proposition3.lean` proves Proposition 3 at the leading order: δp = e^(−nΦ)(A + O(ε)) solves eq:E3–eq:E4 at the
orders n and n⁰ only if δm = e^(−nΦ)A(1 − x)/(1 + x) and A solves eq:transport. This file keeps every order of
h = n^(−1/2). The perturbation is δp = e^(−nΦ) Σⱼ hʲUⱼ(x, θ), and δm, δb, δc the same with Vⱼ, Bⱼ, Cⱼ. At each point
the background is a series in h with p and m of order h, b = 1 + O(h³) and c = 1 − h²F(θ)²(1 − x²) + O(h³)
(`Background`), the form of Proposition 1's background. This file proves:

1. eq:E12 with every term on the left, and its linearization (`E1`, `E2`, `lin1`, `lin2`, `hasDerivAt_E1`,
   `hasDerivAt_E2`);
2. h²e^(nΦ) times each linearized equation is one expression Sᵢ over any commutative ℝ-algebra, with X for h: at real
   h ≠ 0 it is h² linᵢ at n = 1/h² (`S1_link`–`S4_link`), algebra maps commute with it (`S1_map`–`S4_map`), and for
   polynomials in h its power series is the polynomial whose value at h is that of the equation (`S3_trunc`);
3. the orders of the series: once β and γ start at order k, and u and v at an order j > k − 3, order k of S1 is
   −xΦ′γₖ − βₖ and of S2 is (1 − xΦ′)βₖ (`coeffS1`, `coeffS2`); once u and v start at order j and β, γ at order j + 3,
   orders j and j + 2 of S3 and S4 are T30, T31, T40 and T41 of `DSS/Proposition3.lean` with A = Uⱼ, a₁ = U_{j+2} and
   G₁ = F²(1 − x²) (`coeffS3`, `coeffS4`); the order-1 term of c is 0, so U_{j+1} does not enter;
4. on the strip 0 < x < 1, for a perturbation that solves every order (`Solves`): if Uᵢ = Vᵢ = 0 for i < j₀, then
   Bₖ = Cₖ = 0 for k ≤ j₀ + 2 (`bc_vanish`), so δb and δc are O(h^(j₀+3)e^(−nΦ)), ε^(3/2)e^(−nΦ) at j₀ = 0;
   V_{j₀} = A(1 − x)/(1 + x) with A = U_{j₀}, and A solves eq:transport (`lowest`); for continuous F and n > 2, if at
   every order j the coefficient e^(−nΦ)(Uⱼ − Vⱼ) of hʲ in δp − δm is bounded near x = 0 on every characteristic,
   then Uⱼ = Vⱼ = Bⱼ = Cⱼ = 0 on the strip for every j (`no_fast_mode`);
5. controls, false statements proved false: `no_fast_mode` at n = 2, by the free wave U₀ = x/(1 − x),
   V₀ = x/(1 + x) at F = 0, ω = 0, which solves every order and has the fast mode 2 (`control_n2`); `no_fast_mode`
   with boundedness at order 0 only, by the same wave at order 1 (`control_order0`); `coeff2S3` with b = 1 + O(h²)
   (`control_b2`); `coeffS2` without p = O(h) (`control_p0`).

The statements are about formal series in h at each point. That a solution regular at the centre at fixed n has a WKB
series whose terms are bounded there is the reading the paper flags ("If the regularity of a solution at the centre
carries over…"), and is not proved here. Neither are uniformity in n, the convergence of the series, or that
Proposition 1's background has the form `Background`.
-/

namespace DSS.Proposition3Orders

open PowerSeries Set Filter Topology
open DSS.Proposition3 DSS.Proposition3Cons

noncomputable section

/-! ## 1. eq:E12 and its linearization -/

/-- The values at one point of p, m, b, ∂ₓb, c and ∂ₓc. -/
structure Pt12 where
  p : ℝ
  m : ℝ
  b : ℝ
  bx : ℝ
  c : ℝ
  cx : ℝ

/-- The first of eq:E12 with every term on the left: x cₓ − (n − 1)c(b − 1). -/
def E1 (n x : ℝ) (u : Pt12) : ℝ := x * u.cx - (n - 1) * u.c * (u.b - 1)

/-- The second of eq:E12 with every term on the left: x bₓ − b(p² + m²) + (n − 1)b(b − 1). -/
def E2 (n x : ℝ) (u : Pt12) : ℝ := x * u.bx - u.b * (u.p ^ 2 + u.m ^ 2) + (n - 1) * u.b * (u.b - 1)

/-- The point u + t·δ. -/
def line12 (u d : Pt12) (t : ℝ) : Pt12 :=
  ⟨u.p + t * d.p, u.m + t * d.m, u.b + t * d.b, u.bx + t * d.bx, u.c + t * d.c, u.cx + t * d.cx⟩

/-- The point E·δ. -/
def smul12 (E : ℝ) (d : Pt12) : Pt12 := ⟨E * d.p, E * d.m, E * d.b, E * d.bx, E * d.c, E * d.cx⟩

/-- E1 linearized about u in the direction δ. -/
def lin1 (n x : ℝ) (u d : Pt12) : ℝ := x * d.cx - (n - 1) * (d.c * (u.b - 1) + u.c * d.b)

/-- E2 linearized about u in the direction δ. -/
def lin2 (n x : ℝ) (u d : Pt12) : ℝ :=
  x * d.bx - d.b * (u.p ^ 2 + u.m ^ 2) - 2 * u.b * (u.p * d.p + u.m * d.m) + (n - 1) * d.b * (2 * u.b - 1)

/-- `lin1` is the derivative of E1 along u + tδ at t = 0. -/
theorem hasDerivAt_E1 (n x : ℝ) (u d : Pt12) :
    HasDerivAt (fun t => E1 n x (line12 u d t)) (lin1 n x u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (L u.cx d.cx).const_mul x
  have h2 := ((L u.c d.c).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)
  convert h1.sub h2 using 1
  · funext t; simp only [E1, line12, Pi.mul_apply, Pi.sub_apply]
  · simp only [lin1]; ring

/-- `lin2` is the derivative of E2 along u + tδ at t = 0. -/
theorem hasDerivAt_E2 (n x : ℝ) (u d : Pt12) :
    HasDerivAt (fun t => E2 n x (line12 u d t)) (lin2 n x u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (L u.bx d.bx).const_mul x
  have h2 := (L u.b d.b).mul (((L u.p d.p).mul (L u.p d.p)).add ((L u.m d.m).mul (L u.m d.m)))
  have h3 := ((L u.b d.b).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)
  convert (h1.sub h2).add h3 using 1
  · funext t; simp only [E2, line12, Pi.mul_apply, Pi.add_apply, Pi.sub_apply]; ring
  · simp only [lin2, Pi.mul_apply, Pi.add_apply]; ring

theorem lin1_smul (n x E : ℝ) (u d : Pt12) : lin1 n x u (smul12 E d) = E * lin1 n x u d := by
  simp only [lin1, smul12]; ring

theorem lin2_smul (n x E : ℝ) (u d : Pt12) : lin2 n x u (smul12 E d) = E * lin2 n x u d := by
  simp only [lin2, smul12]; ring

/-! ## 2. The equations as series in h -/

/-- h²e^(nΦ)δE1 with X for h = n^(−1/2): δb = e^(−nΦ)β, δc = e^(−nΦ)γ, `be`, `ga`, `gax` the series of β, γ, ∂ₓγ,
`dPhi` = Φ′(x). -/
def S1 {R : Type*} [CommRing R] [Algebra ℝ R] (X : R) (x dPhi : ℝ) (b c be ga gax : R) : R :=
  algebraMap ℝ R x * (X ^ 2 * gax - algebraMap ℝ R dPhi * ga) - (1 - X ^ 2) * (ga * (b - 1) + c * be)

/-- h²e^(nΦ)δE2: δp = e^(−nΦ)u, δm = e^(−nΦ)v, `bex` the series of ∂ₓβ. -/
def S2 {R : Type*} [CommRing R] [Algebra ℝ R] (X : R) (x dPhi : ℝ) (p m b u v be bex : R) : R :=
  algebraMap ℝ R x * (X ^ 2 * bex - algebraMap ℝ R dPhi * be) - X ^ 2 * be * (p ^ 2 + m ^ 2)
    - 2 * X ^ 2 * b * (p * u + m * v) + (1 - X ^ 2) * be * (2 * b - 1)

/-- h²e^(nΦ)δE3: `ux`, `ut` the series of ∂ₓu, ∂_θu, `px` that of the background's ∂ₓp. -/
def S3 {R : Type*} [CommRing R] [Algebra ℝ R] (X : R) (x w dPhi : ℝ) (p px m b c u ux ut v be ga : R) : R :=
  algebraMap ℝ R x * (algebraMap ℝ R x - c) * (X ^ 2 * ux - algebraMap ℝ R dPhi * u)
    - X ^ 2 * algebraMap ℝ R x * ga * px + X ^ 2 * algebraMap ℝ R (w * x) * ut
    - (1 - X ^ 2) * (ga * (b - 1) + c * be) * p - (1 - X ^ 2) * c * (b - 1) * u + X ^ 2 * (ga * p + c * u)
    - algebraMap ℝ R (1 / 2) * ga * (p + m) - algebraMap ℝ R (1 / 2) * c * (u + v)

/-- h²e^(nΦ)δE4: `vx`, `vt` the series of ∂ₓv, ∂_θv, `mx` that of the background's ∂ₓm. -/
def S4 {R : Type*} [CommRing R] [Algebra ℝ R] (X : R) (x w dPhi : ℝ) (p m mx b c u v vx vt be ga : R) : R :=
  algebraMap ℝ R x * (algebraMap ℝ R x + c) * (X ^ 2 * vx - algebraMap ℝ R dPhi * v)
    + X ^ 2 * algebraMap ℝ R x * ga * mx + X ^ 2 * algebraMap ℝ R (w * x) * vt
    + (1 - X ^ 2) * (ga * (b - 1) + c * be) * m + (1 - X ^ 2) * c * (b - 1) * v - X ^ 2 * (ga * m + c * v)
    + algebraMap ℝ R (1 / 2) * ga * (p + m) + algebraMap ℝ R (1 / 2) * c * (u + v)

/-- The perturbation of eq:E12 divided by e^(−nΦ), at n = 1/h²: ∂ₓ of e^(−nΦ)β is e^(−nΦ)(−nΦ′β + ∂ₓβ). -/
def pert12 (h dPhi u v be bex ga gax : ℝ) : Pt12 :=
  ⟨u, v, be, -(1 / h ^ 2 * dPhi) * be + bex, ga, -(1 / h ^ 2 * dPhi) * ga + gax⟩

/-- The perturbation of eq:E3, eq:E4 divided by e^(−nΦ), at n = 1/h². -/
def pert34 (h dPhi u ux ut v vx vt be ga : ℝ) : Pt :=
  ⟨u, -(1 / h ^ 2 * dPhi) * u + ux, ut, v, -(1 / h ^ 2 * dPhi) * v + vx, vt, be, ga⟩

theorem S1_link (h x dPhi p m b bx c cx u v be bex ga gax : ℝ) (hh : h ≠ 0) :
    S1 h x dPhi b c be ga gax = h ^ 2 * lin1 (1 / h ^ 2) x ⟨p, m, b, bx, c, cx⟩ (pert12 h dPhi u v be bex ga gax) := by
  simp only [S1, lin1, pert12, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

theorem S2_link (h x dPhi p m b bx c cx u v be bex ga gax : ℝ) (hh : h ≠ 0) :
    S2 h x dPhi p m b u v be bex =
      h ^ 2 * lin2 (1 / h ^ 2) x ⟨p, m, b, bx, c, cx⟩ (pert12 h dPhi u v be bex ga gax) := by
  simp only [S2, lin2, pert12, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

theorem S3_link (h x w dPhi p px pt m mx mt b c u ux ut v vx vt be ga : ℝ) (hh : h ≠ 0) :
    S3 h x w dPhi p px m b c u ux ut v be ga =
      h ^ 2 * lin3 (1 / h ^ 2) x w ⟨p, px, pt, m, mx, mt, b, c⟩ (pert34 h dPhi u ux ut v vx vt be ga) := by
  simp only [S3, lin3, pert34, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

theorem S4_link (h x w dPhi p px pt m mx mt b c u ux ut v vx vt be ga : ℝ) (hh : h ≠ 0) :
    S4 h x w dPhi p m mx b c u v vx vt be ga =
      h ^ 2 * lin4 (1 / h ^ 2) x w ⟨p, px, pt, m, mx, mt, b, c⟩ (pert34 h dPhi u ux ut v vx vt be ga) := by
  simp only [S4, lin4, pert34, Algebra.algebraMap_self, RingHom.id_apply]
  field_simp
  ring

section maps
variable {R R' : Type*} [CommRing R] [CommRing R'] [Algebra ℝ R] [Algebra ℝ R'] (φ : R →ₐ[ℝ] R')

theorem S1_map (X : R) (x dPhi : ℝ) (b c be ga gax : R) :
    φ (S1 X x dPhi b c be ga gax) = S1 (φ X) x dPhi (φ b) (φ c) (φ be) (φ ga) (φ gax) := by
  simp only [S1, map_sub, map_mul, map_add, map_pow, map_one, AlgHom.commutes]

theorem S2_map (X : R) (x dPhi : ℝ) (p m b u v be bex : R) :
    φ (S2 X x dPhi p m b u v be bex) = S2 (φ X) x dPhi (φ p) (φ m) (φ b) (φ u) (φ v) (φ be) (φ bex) := by
  simp only [S2, map_sub, map_mul, map_add, map_pow, map_one, map_ofNat, AlgHom.commutes]

theorem S3_map (X : R) (x w dPhi : ℝ) (p px m b c u ux ut v be ga : R) :
    φ (S3 X x w dPhi p px m b c u ux ut v be ga) =
      S3 (φ X) x w dPhi (φ p) (φ px) (φ m) (φ b) (φ c) (φ u) (φ ux) (φ ut) (φ v) (φ be) (φ ga) := by
  simp only [S3, map_sub, map_mul, map_add, map_pow, map_one, AlgHom.commutes]

theorem S4_map (X : R) (x w dPhi : ℝ) (p m mx b c u v vx vt be ga : R) :
    φ (S4 X x w dPhi p m mx b c u v vx vt be ga) =
      S4 (φ X) x w dPhi (φ p) (φ m) (φ mx) (φ b) (φ c) (φ u) (φ v) (φ vx) (φ vt) (φ be) (φ ga) := by
  simp only [S4, map_sub, map_mul, map_add, map_pow, map_one, AlgHom.commutes]

end maps

/-- The series of a truncation: for polynomials in h the series S3 is a polynomial, and at every h ≠ 0 its value is
h²e^(nΦ)δE3 at n = 1/h². -/
theorem S3_trunc (x w dPhi : ℝ) (p px m b c u ux ut v be ga : Polynomial ℝ) (pt mx mt vx vt : ℝ) :
    S3 (X : ℝ⟦X⟧) x w dPhi p px m b c u ux ut v be ga =
      ((S3 (R := Polynomial ℝ) Polynomial.X x w dPhi p px m b c u ux ut v be ga : Polynomial ℝ) : ℝ⟦X⟧) ∧
    ∀ h : ℝ, h ≠ 0 → (S3 (R := Polynomial ℝ) Polynomial.X x w dPhi p px m b c u ux ut v be ga).eval h =
      h ^ 2 * lin3 (1 / h ^ 2) x w ⟨p.eval h, px.eval h, pt, m.eval h, mx, mt, b.eval h, c.eval h⟩
        (pert34 h dPhi (u.eval h) (ux.eval h) (ut.eval h) (v.eval h) vx vt (be.eval h) (ga.eval h)) := by
  constructor
  · have := S3_map (Polynomial.coeToPowerSeries.algHom ℝ) Polynomial.X x w dPhi p px m b c u ux ut v be ga
    simpa [Polynomial.coeToPowerSeries.algHom_apply] using this.symm
  · intro h hh
    have := S3_map (Polynomial.aeval h) Polynomial.X x w dPhi p px m b c u ux ut v be ga
    simp only [Polynomial.coe_aeval_eq_eval, Polynomial.eval_X] at this
    rw [this]
    exact S3_link h x w dPhi _ _ pt _ mx mt _ _ _ _ _ _ vx vt _ _ hh

/-! ## 3. The coefficients of the series -/

theorem S3_shift (X : ℝ⟦X⟧) (j : ℕ) (x w dPhi : ℝ) (p px m b c u ux ut v be ga : ℝ⟦X⟧) :
    S3 X x w dPhi p px m b c (X ^ j * u) (X ^ j * ux) (X ^ j * ut) (X ^ j * v) (X ^ j * be) (X ^ j * ga) =
      X ^ j * S3 X x w dPhi p px m b c u ux ut v be ga := by
  simp only [S3]; ring

theorem S4_shift (X : ℝ⟦X⟧) (j : ℕ) (x w dPhi : ℝ) (p m mx b c u v vx vt be ga : ℝ⟦X⟧) :
    S4 X x w dPhi p m mx b c (X ^ j * u) (X ^ j * v) (X ^ j * vx) (X ^ j * vt) (X ^ j * be) (X ^ j * ga) =
      X ^ j * S4 X x w dPhi p m mx b c u v vx vt be ga := by
  simp only [S4]; ring

/-- Order k of δE1 once β and γ start at order k: −xΦ′γ_k − β_k. -/
theorem coeffS1 {k : ℕ} (x dPhi : ℝ) (b c be ga gax : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1) (hc0 : coeff 0 c = 1)
    (hbe : X ^ k ∣ be) (hga : X ^ k ∣ ga) (hgax : X ^ k ∣ gax) :
    coeff k (S1 X x dPhi b c be ga gax) = -x * dPhi * coeff k ga - coeff k be := by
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

/-- Order k of δE2 once β starts at order k, p and m at order 1 and u, v at order j > k − 3: (1 − xΦ′)β_k. -/
theorem coeffS2 {k j : ℕ} (hk : k < j + 3) (x dPhi : ℝ) (p m b u v be bex : ℝ⟦X⟧) (hp : X ∣ p) (hm : X ∣ m)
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

/-- S3 with p, m at order 1, b − 1 at order 3 and β, γ at order 3, split into its terms of orders below 3. -/
theorem S3_expand (x w dPhi : ℝ) (p' px m' b' c u ux ut v be' ga' : ℝ⟦X⟧) :
    S3 X x w dPhi (X * p') px (X * m') (1 + X ^ 3 * b') c u ux ut v (X ^ 3 * be') (X ^ 3 * ga') =
      algebraMap ℝ ℝ⟦X⟧ x * (algebraMap ℝ ℝ⟦X⟧ x - c) * (X ^ 2 * ux - algebraMap ℝ ℝ⟦X⟧ dPhi * u)
        + X ^ 2 * algebraMap ℝ ℝ⟦X⟧ (w * x) * ut + X ^ 2 * (c * u) - algebraMap ℝ ℝ⟦X⟧ (1 / 2) * c * (u + v)
        + X ^ 3 * (-(X ^ 2 * algebraMap ℝ ℝ⟦X⟧ x * ga' * px)
          - (1 - X ^ 2) * (ga' * X ^ 3 * b' + c * be') * X * p' - (1 - X ^ 2) * c * b' * u
          + X ^ 2 * ga' * X * p' - algebraMap ℝ ℝ⟦X⟧ (1 / 2) * ga' * (X * p' + X * m')) := by
  simp only [S3]; ring

/-- S4 split as S3 is. -/
theorem S4_expand (x w dPhi : ℝ) (p' m' mx b' c u v vx vt be' ga' : ℝ⟦X⟧) :
    S4 X x w dPhi (X * p') (X * m') mx (1 + X ^ 3 * b') c u v vx vt (X ^ 3 * be') (X ^ 3 * ga') =
      algebraMap ℝ ℝ⟦X⟧ x * (algebraMap ℝ ℝ⟦X⟧ x + c) * (X ^ 2 * vx - algebraMap ℝ ℝ⟦X⟧ dPhi * v)
        + X ^ 2 * algebraMap ℝ ℝ⟦X⟧ (w * x) * vt - X ^ 2 * (c * v) + algebraMap ℝ ℝ⟦X⟧ (1 / 2) * c * (u + v)
        + X ^ 3 * (X ^ 2 * algebraMap ℝ ℝ⟦X⟧ x * ga' * mx
          + (1 - X ^ 2) * (ga' * X ^ 3 * b' + c * be') * X * m' + (1 - X ^ 2) * c * b' * v
          - X ^ 2 * ga' * X * m' + algebraMap ℝ ℝ⟦X⟧ (1 / 2) * ga' * (X * p' + X * m')) := by
  simp only [S4]; ring

theorem coeff0S3 (x w dPhi : ℝ) (p px m b c u ux ut v be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1) (hc0 : coeff 0 c = 1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 0 (S3 X x w dPhi p px m b c u ux ut v be ga) =
      -x * (x - 1) * dPhi * coeff 0 u - (coeff 0 u + coeff 0 v) / 2 := by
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

theorem coeff2S3 (x w dPhi G1 : ℝ) (p px m b c u ux ut v be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 2 (S3 X x w dPhi p px m b c u ux ut v be ga) =
      -x * (x - 1) * dPhi * coeff 2 u - (coeff 2 u + coeff 2 v) / 2 - x * G1 * dPhi * coeff 0 u
        + x * (x - 1) * coeff 0 ux + w * x * coeff 0 ut + coeff 0 u + G1 * (coeff 0 u + coeff 0 v) / 2 := by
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

theorem coeff0S4 (x w dPhi : ℝ) (p m mx b c u v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1) (hc0 : coeff 0 c = 1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 0 (S4 X x w dPhi p m mx b c u v vx vt be ga) =
      -x * (x + 1) * dPhi * coeff 0 v + (coeff 0 u + coeff 0 v) / 2 := by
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

theorem coeff2S4 (x w dPhi G1 : ℝ) (p m mx b c u v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1)
    (hp : X ∣ p) (hm : X ∣ m) (hbe : X ^ 3 ∣ be) (hga : X ^ 3 ∣ ga) :
    coeff 2 (S4 X x w dPhi p m mx b c u v vx vt be ga) =
      -x * (x + 1) * dPhi * coeff 2 v + (coeff 2 u + coeff 2 v) / 2 + x * G1 * dPhi * coeff 0 v
        + x * (x + 1) * coeff 0 vx + w * x * coeff 0 vt - coeff 0 v - G1 * (coeff 0 u + coeff 0 v) / 2 := by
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

/-- The jet of `Proposition3.lean` with the given amplitudes; the background and the other corrections are 0, which
T30–T41 do not read. -/
def pj (x w dPhi G1 A Ax At B Bx Bt a1 b1 : ℝ) : FastJet :=
  ⟨x, w, dPhi, 0, 0, 0, 0, 0, 0, 0, G1, 0, A, Ax, At, B, Bx, Bt, a1, 0, 0, b1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0⟩

/-- The jet of orders j and j + 2 of the series u, v and their derivatives. -/
def pjc (x w dPhi G1 : ℝ) (j : ℕ) (u ux ut v vx vt : ℝ⟦X⟧) : FastJet :=
  pj x w dPhi G1 (coeff j u) (coeff j ux) (coeff j ut) (coeff j v) (coeff j vx) (coeff j vt)
    (coeff (j + 2) u) (coeff (j + 2) v)

/-- Orders j and j + 2 of δE3 once u, v start at order j and β, γ at order j + 3: T30 and T31 of the jet. -/
theorem coeffS3 {j : ℕ} (x w dPhi G1 : ℝ) (p px m b c u ux ut v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1) (hp : X ∣ p) (hm : X ∣ m)
    (hu : X ^ j ∣ u) (hux : X ^ j ∣ ux) (hut : X ^ j ∣ ut) (hv : X ^ j ∣ v)
    (hbe : X ^ (j + 3) ∣ be) (hga : X ^ (j + 3) ∣ ga) :
    coeff j (S3 X x w dPhi p px m b c u ux ut v be ga) = T30 (pjc x w dPhi G1 j u ux ut v vx vt) ∧
      coeff (j + 2) (S3 X x w dPhi p px m b c u ux ut v be ga) = T31 (pjc x w dPhi G1 j u ux ut v vx vt) := by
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

/-- Orders j and j + 2 of δE4, as `coeffS3`: T40 and T41 of the jet. -/
theorem coeffS4 {j : ℕ} (x w dPhi G1 : ℝ) (p m mx b c u ux ut v vx vt be ga : ℝ⟦X⟧) (hb : X ^ 3 ∣ b - 1)
    (hc0 : coeff 0 c = 1) (hc1 : coeff 1 c = 0) (hc2 : coeff 2 c = -G1) (hp : X ∣ p) (hm : X ∣ m)
    (hu : X ^ j ∣ u) (hv : X ^ j ∣ v) (hvx : X ^ j ∣ vx) (hvt : X ^ j ∣ vt)
    (hbe : X ^ (j + 3) ∣ be) (hga : X ^ (j + 3) ∣ ga) :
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

/-! ## 4. Every order on the strip 0 < x < 1 -/

/-- The strip 0 < x < 1 of the (x, θ) plane. -/
def strip : Set (ℝ × ℝ) := Ioo (0 : ℝ) 1 ×ˢ univ

theorem isOpen_strip : IsOpen strip := isOpen_Ioo.prod isOpen_univ

theorem mem_strip {x : ℝ} (θ : ℝ) (hx : x ∈ Ioo (0 : ℝ) 1) : (x, θ) ∈ strip := mk_mem_prod hx (mem_univ θ)

/-- The series Σⱼ hʲfⱼ(q). -/
def ser (f : ℕ → ℝ × ℝ → ℝ) (q : ℝ × ℝ) : ℝ⟦X⟧ := mk fun j => f j q

/-- The series Σⱼ hʲ∂ₓfⱼ(q). -/
def serx (f : ℕ → ℝ × ℝ → ℝ) (q : ℝ × ℝ) : ℝ⟦X⟧ := mk fun j => dx (f j) q

/-- The series Σⱼ hʲ∂_θfⱼ(q). -/
def sert (f : ℕ → ℝ × ℝ → ℝ) (q : ℝ × ℝ) : ℝ⟦X⟧ := mk fun j => dθ (f j) q

/-- Φ′(x) = 1/(x(1 − x²)) for Φ of eq:Phi (`hasDerivAt_Phi`). -/
def dP (x : ℝ) : ℝ := 1 / (x * (1 - x ^ 2))

/-- The background as series in h on the strip: p and m without an h⁰ term, b = 1 + O(h³) and
c = 1 − h²F(θ)²(1 − x²) + O(h³). Proposition 1's background has this form. -/
structure Background (F : ℝ → ℝ) (p m b c : ℝ × ℝ → ℝ⟦X⟧) : Prop where
  p : ∀ q ∈ strip, X ∣ p q
  m : ∀ q ∈ strip, X ∣ m q
  b : ∀ q ∈ strip, X ^ 3 ∣ b q - 1
  c0 : ∀ q ∈ strip, coeff 0 (c q) = 1
  c1 : ∀ q ∈ strip, coeff 1 (c q) = 0
  c2 : ∀ q ∈ strip, coeff 2 (c q) = -(F q.2 ^ 2 * (1 - q.1 ^ 2))

/-- δp = e^(−nΦ)Σⱼ hʲUⱼ, and δm, δb, δc with Vⱼ, Bⱼ, Cⱼ, solve the linearized eq:E12, eq:E3 and eq:E4 at every
order of h on the strip: the four series h²e^(nΦ)δEᵢ vanish. `px` and `mx` are the series of ∂ₓp and ∂ₓm. -/
def Solves (w : ℝ) (p px m mx b c : ℝ × ℝ → ℝ⟦X⟧) (U V B C : ℕ → ℝ × ℝ → ℝ) : Prop :=
  ∀ q ∈ strip,
    S1 X q.1 (dP q.1) (b q) (c q) (ser B q) (ser C q) (serx C q) = 0 ∧
      S2 X q.1 (dP q.1) (p q) (m q) (b q) (ser U q) (ser V q) (ser B q) (serx B q) = 0 ∧
      S3 X q.1 w (dP q.1) (p q) (px q) (m q) (b q) (c q) (ser U q) (serx U q) (sert U q) (ser V q) (ser B q)
        (ser C q) = 0 ∧
      S4 X q.1 w (dP q.1) (p q) (m q) (mx q) (b q) (c q) (ser U q) (ser V q) (serx V q) (sert V q) (ser B q)
        (ser C q) = 0

theorem dvd_mk {f : ℕ → ℝ} {k : ℕ} (h : ∀ i < k, f i = 0) : (X : ℝ⟦X⟧) ^ k ∣ mk f :=
  X_pow_dvd_iff.2 fun i hi => by rw [coeff_mk]; exact h i hi

/-- A function that vanishes on the strip has zero derivatives there. -/
theorem dxt_zero {f : ℝ × ℝ → ℝ} (hf : ∀ q ∈ strip, f q = 0) {q : ℝ × ℝ} (hq : q ∈ strip) :
    dx f q = 0 ∧ dθ f q = 0 := by
  have e : f =ᶠ[𝓝 q] fun _ => (0 : ℝ) := Filter.eventually_of_mem (isOpen_strip.mem_nhds hq) hf
  simp [dx, dθ, e.fderiv_eq]

/-- Terms that vanish on the strip below order k give series that start at order k. -/
theorem dvd_ser {f : ℕ → ℝ × ℝ → ℝ} {k : ℕ} (h : ∀ i < k, ∀ q ∈ strip, f i q = 0) {q : ℝ × ℝ}
    (hq : q ∈ strip) : X ^ k ∣ ser f q ∧ X ^ k ∣ serx f q ∧ X ^ k ∣ sert f q :=
  ⟨dvd_mk fun i hi => h i hi q hq, dvd_mk fun i hi => (dxt_zero (h i hi) hq).1,
    dvd_mk fun i hi => (dxt_zero (h i hi) hq).2⟩

theorem xdP {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : x * dP x = 1 / (1 - x ^ 2) := by
  have h1 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have h2 : x ≠ 0 := hx.1.ne'
  unfold dP
  field_simp

theorem xdP_ne {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : x * dP x ≠ 0 := by
  have h1 : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
  rw [xdP hx]
  exact (one_div_pos.2 h1).ne'

/-- The coefficient of β in δE2's order: 1 − xΦ′ = −x²/(1 − x²) ≠ 0. -/
theorem one_sub_xdP {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : 1 - x * dP x ≠ 0 := by
  have h1 : 0 < 1 - x ^ 2 := by nlinarith [hx.1, hx.2]
  have h2 : 1 < 1 / (1 - x ^ 2) := by
    rw [lt_div_iff₀ h1]
    nlinarith [hx.1]
  rw [xdP hx]
  exact ne_of_lt (by linarith)

theorem dP_mul {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) : x * (1 - x ^ 2) * dP x = 1 := by
  have h1 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  exact mul_one_div_cancel (mul_ne_zero hx.1.ne' h1)

/-- **δb and δc start three orders after δp and δm.** If Uⱼ and Vⱼ vanish on the strip for j < j₀, then Bₖ and Cₖ
vanish there for k ≤ j₀ + 2. -/
theorem bc_vanish {F : ℝ → ℝ} {w : ℝ} {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C) {j₀ : ℕ}
    (h0 : ∀ i < j₀, ∀ q ∈ strip, U i q = 0 ∧ V i q = 0) :
    ∀ k ≤ j₀ + 2, ∀ q ∈ strip, B k q = 0 ∧ C k q = 0 := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro hk q hq
    obtain ⟨hbe, hbex, -⟩ := dvd_ser (fun i hi q hq => (ih i hi (by omega) q hq).1) hq
    obtain ⟨hga, hgax, -⟩ := dvd_ser (fun i hi q hq => (ih i hi (by omega) q hq).2) hq
    obtain ⟨hu, -, -⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).1) hq
    obtain ⟨hv, -, -⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).2) hq
    obtain ⟨e1, e2, -, -⟩ := hS q hq
    have hx : q.1 ∈ Ioo (0 : ℝ) 1 := hq.1
    have c2 := coeffS2 (by omega : k < j₀ + 3) q.1 (dP q.1) _ _ _ _ _ _ _ (hB.p q hq) (hB.m q hq) (hB.b q hq) hu hv
      hbe hbex
    have c1 := coeffS1 q.1 (dP q.1) _ _ _ _ _ (hB.b q hq) (hB.c0 q hq) hbe hga hgax
    rw [e2, map_zero] at c2
    rw [e1, map_zero] at c1
    simp only [ser, coeff_mk] at c1 c2
    have hb0 : B k q = 0 := (mul_eq_zero.1 c2.symm).resolve_left (one_sub_xdP hx)
    refine ⟨hb0, ?_⟩
    have : q.1 * dP q.1 * C k q = 0 := by rw [hb0] at c1; linarith
    exact (mul_eq_zero.1 this).resolve_left (xdP_ne hx)

/-- The jet of `Proposition3.lean` at q of the orders j₀ and j₀ + 2, with G₁ = F(θ)²(1 − x²). -/
def jetq (F : ℝ → ℝ) (w : ℝ) (j₀ : ℕ) (U V : ℕ → ℝ × ℝ → ℝ) (q : ℝ × ℝ) : FastJet :=
  pjc q.1 w (dP q.1) (F q.2 ^ 2 * (1 - q.1 ^ 2)) j₀ (ser U q) (serx U q) (sert U q) (ser V q) (serx V q) (sert V q)

/-- At the lowest order j₀ the orders j₀ and j₀ + 2 of δE3 and δE4 are T30, T31, T40 and T41 of `jetq`, and vanish. -/
theorem orders_vanish {F : ℝ → ℝ} {w : ℝ} {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C) {j₀ : ℕ}
    (h0 : ∀ i < j₀, ∀ q ∈ strip, U i q = 0 ∧ V i q = 0) {q : ℝ × ℝ} (hq : q ∈ strip) :
    T30 (jetq F w j₀ U V q) = 0 ∧ T31 (jetq F w j₀ U V q) = 0 ∧ T40 (jetq F w j₀ U V q) = 0 ∧
      T41 (jetq F w j₀ U V q) = 0 := by
  have hBC := bc_vanish hB hS h0
  obtain ⟨hu, hux, hut⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).1) hq
  obtain ⟨hv, hvx, hvt⟩ := dvd_ser (fun i hi q hq => (h0 i hi q hq).2) hq
  obtain ⟨hbe, -, -⟩ := dvd_ser (k := j₀ + 3) (fun i hi q hq => (hBC i (by omega) q hq).1) hq
  obtain ⟨hga, -, -⟩ := dvd_ser (k := j₀ + 3) (fun i hi q hq => (hBC i (by omega) q hq).2) hq
  obtain ⟨-, -, e3, e4⟩ := hS q hq
  have s3 := coeffS3 q.1 w (dP q.1) (F q.2 ^ 2 * (1 - q.1 ^ 2)) (p q) (px q) (m q) (b q) (c q) (ser U q) (serx U q)
    (sert U q) (ser V q) (serx V q) (sert V q) (ser B q) (ser C q) (hB.b q hq) (hB.c0 q hq) (hB.c1 q hq) (hB.c2 q hq)
    (hB.p q hq) (hB.m q hq) hu hux hut hv hbe hga
  have s4 := coeffS4 q.1 w (dP q.1) (F q.2 ^ 2 * (1 - q.1 ^ 2)) (p q) (m q) (mx q) (b q) (c q) (ser U q) (serx U q)
    (sert U q) (ser V q) (serx V q) (sert V q) (ser B q) (ser C q) (hB.b q hq) (hB.c0 q hq) (hB.c1 q hq) (hB.c2 q hq)
    (hB.p q hq) (hB.m q hq) hu hv hvx hvt hbe hga
  rw [e3] at s3
  rw [e4] at s4
  simp only [map_zero] at s3 s4
  exact ⟨s3.1.symm, s3.2.symm, s4.1.symm, s4.2.symm⟩

/-- **The lowest order.** If Uⱼ and Vⱼ vanish on the strip for j < j₀ and U_{j₀} is differentiable there, then
V_{j₀} = U_{j₀}(1 − x)/(1 + x), U_{j₀} solves eq:transport, and Bₖ = Cₖ = 0 for k ≤ j₀ + 2. -/
theorem lowest {F : ℝ → ℝ} {w : ℝ} {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C) {j₀ : ℕ}
    (h0 : ∀ i < j₀, ∀ q ∈ strip, U i q = 0 ∧ V i q = 0)
    (hA : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (U j₀) (x, θ)) :
    (∀ q ∈ strip, V j₀ q = Bof (U j₀) q) ∧ TransportEq F w (U j₀) ∧
      ∀ k ≤ j₀ + 2, ∀ q ∈ strip, B k q = 0 ∧ C k q = 0 := by
  have hV : ∀ q ∈ strip, V j₀ q = Bof (U j₀) q := by
    intro q hq
    obtain ⟨h30, -, h40, -⟩ := orders_vanish hB hS h0 hq
    simp only [jetq, pjc, pj, T30, T40, ser, coeff_mk] at h30 h40
    exact (leading_B hq.1.1 (dP_mul hq.1)).1 ⟨h30, h40⟩
  refine ⟨hV, fun x hx θ => ?_, bc_vanish hB hS h0⟩
  have hq := mem_strip θ hx
  obtain ⟨-, h31, -, h41⟩ := orders_vanish hB hS h0 hq
  have hfj := fast_jet (F := F) (w := w) (T := pj 0 0 0 0 0 0 0 0 0 0 0 0) hx (hA x hx θ)
  have eV : V j₀ =ᶠ[𝓝 (x, θ)] Bof (U j₀) := Filter.eventually_of_mem (isOpen_strip.mem_nhds hq) hV
  have hFast : Fast (jetq F w j₀ U V (x, θ)) := by
    refine ⟨hx.1, hx.2, rfl, ?_, ?_, ?_⟩
    · simp only [jetq, pjc, pj, ser, coeff_mk]
      exact hV _ hq
    · have h := hfj.Bx
      simp only [jet] at h
      simp only [jetq, pjc, pj, ser, serx, coeff_mk]
      rw [show dx (V j₀) (x, θ) = dx (Bof (U j₀)) (x, θ) by simp only [dx, eV.fderiv_eq]]
      exact h
    · have h := hfj.Bt
      simp only [jet] at h
      simp only [jetq, pjc, pj, sert, coeff_mk]
      rw [show dθ (V j₀) (x, θ) = dθ (Bof (U j₀)) (x, θ) by simp only [dθ, eV.fderiv_eq]]
      exact h
  have hs := solv_identity hFast
  rw [h31, h41, show (jetq F w j₀ U V (x, θ)).x = x from rfl] at hs
  have e1 : (2 : ℝ) / (1 + x) ≠ 0 := div_ne_zero two_ne_zero (by linarith [hx.1])
  have hd : defect (jetq F w j₀ U V (x, θ)) = 0 := by
    have : -(2 / (1 + x)) * defect (jetq F w j₀ U V (x, θ)) = 0 := by rw [← hs]; ring
    exact (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 e1)
  have ht := (transport_F (J := jetq F w j₀ U V (x, θ)) (F := F θ) hx.1 hx.2 rfl).1
    ((transport_iff_defect _).2 hd)
  simp only [jetq, pjc, pj, ser, serx, sert, coeff_mk] at ht
  exact ht

/-- **No fast mode at any order.** Let F be continuous and n > 2. If at every order j the coefficient e^(−nΦ)(Uⱼ − Vⱼ)
of hʲ in δp − δm is bounded near x = 0 on every characteristic, then Uⱼ, Vⱼ, Bⱼ and Cⱼ vanish on 0 < x < 1 for every
j. -/
theorem no_fast_mode {F : ℝ → ℝ} (hF : Continuous F) (w : ℝ) {n : ℝ} (hn : 2 < n)
    {p px m mx b c : ℝ × ℝ → ℝ⟦X⟧} {U V B C : ℕ → ℝ × ℝ → ℝ}
    (hB : Background F p m b c) (hS : Solves w p px m mx b c U V B C)
    (hA : ∀ j, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (U j) (x, θ))
    (hb : ∀ j θ0, ∃ K δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ,
      |Real.exp (-n * Phi x) * (U j (x, chr w θ0 x) - V j (x, chr w θ0 x))| ≤ K) :
    ∀ j, ∀ q ∈ strip, U j q = 0 ∧ V j q = 0 ∧ B j q = 0 ∧ C j q = 0 := by
  have hUV : ∀ j, ∀ q ∈ strip, U j q = 0 ∧ V j q = 0 := by
    intro j
    induction j using Nat.strong_induction_on with
    | _ j ih =>
      obtain ⟨hV, hT, -⟩ := lowest hB hS ih (hA j)
      have hU0 : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, U j (x, θ) = 0 := by
        refine consequence_iii hF w hn (hA j) hT fun θ0 => ?_
        obtain ⟨K, δ, hδ, hK⟩ := hb j θ0
        refine ⟨K, min δ 1, lt_min hδ one_pos, fun x hx => ?_⟩
        have hx1 : x ∈ Ioo (0 : ℝ) 1 := ⟨hx.1, lt_of_lt_of_le hx.2 (min_le_right _ _)⟩
        have h := hK x ⟨hx.1, lt_of_lt_of_le hx.2 (min_le_left _ _)⟩
        rw [hV _ (mem_strip _ hx1)] at h
        exact h
      intro q hq
      have hu : U j q = 0 := hU0 q.1 hq.1 q.2
      refine ⟨hu, ?_⟩
      rw [hV q hq, Bof, hu, zero_mul, zero_div]
  intro j q hq
  obtain ⟨hu, hv⟩ := hUV j q hq
  exact ⟨hu, hv, bc_vanish hB hS (j₀ := j) (fun i _ q hq => hUV i q hq) j (by omega) q hq⟩

/-! ## 5. Controls -/

/-- The amplitude x/(1 − x) of δp in the free wave (F = 0, ω = 0). -/
def fU (q : ℝ × ℝ) : ℝ := q.1 / (1 - q.1)

/-- The amplitude x/(1 + x) of δm in the free wave. -/
def fV (q : ℝ × ℝ) : ℝ := q.1 / (1 + q.1)

/-- The term f at order k₀ and 0 at every other order. -/
def wave (k0 : ℕ) (f : ℝ × ℝ → ℝ) (j : ℕ) : ℝ × ℝ → ℝ := if j = k0 then f else 0

theorem wave_off {k0 j : ℕ} (h : j ≠ k0) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : wave k0 f j q = 0 := by
  simp [wave, h]

theorem mono_eq (k : ℕ) (a : ℝ) : monomial k a = X ^ k * C a := by
  rw [X_pow_eq, ← monomial_zero_eq_C_apply, monomial_mul_monomial, add_zero, one_mul]

theorem ser_wave (k0 : ℕ) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : ser (wave k0 f) q = monomial k0 (f q) := by
  ext j
  simp only [ser, wave, coeff_mk, coeff_monomial]
  split_ifs <;> rfl

theorem serx_wave (k0 : ℕ) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : serx (wave k0 f) q = monomial k0 (dx f q) := by
  ext j
  simp only [serx, wave, coeff_mk, coeff_monomial]
  split_ifs
  · rfl
  · simp [dx]

theorem sert_wave (k0 : ℕ) (f : ℝ × ℝ → ℝ) (q : ℝ × ℝ) : sert (wave k0 f) q = monomial k0 (dθ f q) := by
  ext j
  simp only [sert, wave, coeff_mk, coeff_monomial]
  split_ifs
  · rfl
  · simp [dθ]

theorem ser_zero (q : ℝ × ℝ) : ser (fun _ _ => (0 : ℝ)) q = 0 ∧ serx (fun _ _ => (0 : ℝ)) q = 0 := by
  constructor <;> ext j <;> simp [ser, serx, dx]

theorem fU_diff : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ fU (x, θ) := fun x hx θ => by
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  unfold fU
  fun_prop (disch := exact h1)

theorem dx_fU {q : ℝ × ℝ} (hq : q.1 ∈ Ioo (0 : ℝ) 1) : dx fU q = 1 / (1 - q.1) ^ 2 := by
  obtain ⟨x, θ⟩ := q
  have hx : x ∈ Ioo (0 : ℝ) 1 := hq
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h := (hasDerivAt_id x).div ((hasDerivAt_const x (1 : ℝ)).sub (hasDerivAt_id x)) h1
  rw [(hasDerivAt_dx (fU_diff x hx θ)).unique h]
  show (1 * (1 - x) - x * (0 - 1)) / (1 - x) ^ 2 = 1 / (1 - x) ^ 2
  congr 1
  ring

theorem dx_fV {q : ℝ × ℝ} (hq : q.1 ∈ Ioo (0 : ℝ) 1) : dx fV q = 1 / (1 + q.1) ^ 2 := by
  obtain ⟨x, θ⟩ := q
  have hx : x ∈ Ioo (0 : ℝ) 1 := hq
  have h1 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have hd : DifferentiableAt ℝ fV (x, θ) := by
    unfold fV
    fun_prop (disch := exact h1)
  have h := (hasDerivAt_id x).div ((hasDerivAt_const x (1 : ℝ)).add (hasDerivAt_id x)) h1
  rw [(hasDerivAt_dx hd).unique h]
  show (1 * (1 + x) - x * (0 + 1)) / (1 + x) ^ 2 = 1 / (1 + x) ^ 2
  congr 1
  ring

/-- The free wave solves the order of δE3 at each order k₀: its orders k₀ and k₀ + 2 are T30 = 0 and
x(x − 1)U₀′ + U₀ = 0. -/
theorem wave_S3 {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) (k0 : ℕ) (at' : ℝ) :
    S3 X x 0 (dP x) 0 0 0 1 1 (monomial k0 (x / (1 - x))) (monomial k0 (1 / (1 - x) ^ 2)) (monomial k0 at')
      (monomial k0 (x / (1 + x))) 0 0 = 0 := by
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h2 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have h3 : x ≠ 0 := hx.1.ne'
  have h4 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have T0 : -x * (x - 1) * dP x * (x / (1 - x)) - 1 / 2 * (x / (1 - x) + x / (1 + x)) = 0 := by
    unfold dP
    field_simp
    ring
  have T2 : x * (x - 1) * (1 / (1 - x) ^ 2) + x / (1 - x) = 0 := by
    field_simp
    ring
  have sh := S3_shift X k0 x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (1 / (1 - x) ^ 2)) (C at') (C (x / (1 + x))) 0 0
  simp only [mul_zero] at sh
  simp only [mono_eq, sh]
  have key : S3 X x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (1 / (1 - x) ^ 2)) (C at') (C (x / (1 + x))) 0 0 =
      C (-x * (x - 1) * dP x * (x / (1 - x)) - 1 / 2 * (x / (1 - x) + x / (1 + x)))
        + X ^ 2 * C (x * (x - 1) * (1 / (1 - x) ^ 2) + x / (1 - x)) := by
    simp only [S3, algebraMap_eq, map_add, map_sub, map_mul, map_neg, map_one, map_zero, zero_mul]
    ring
  rw [key, T0, T2, map_zero, mul_zero, add_zero, mul_zero]

/-- The free wave solves the order of δE4 at each order k₀: T40 = 0 and x(x + 1)V₀′ − V₀ = 0. -/
theorem wave_S4 {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) (k0 : ℕ) (vt' : ℝ) :
    S4 X x 0 (dP x) 0 0 0 1 1 (monomial k0 (x / (1 - x))) (monomial k0 (x / (1 + x)))
      (monomial k0 (1 / (1 + x) ^ 2)) (monomial k0 vt') 0 0 = 0 := by
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h2 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have h3 : x ≠ 0 := hx.1.ne'
  have h4 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  have T0 : -x * (x + 1) * dP x * (x / (1 + x)) + 1 / 2 * (x / (1 - x) + x / (1 + x)) = 0 := by
    unfold dP
    field_simp
    ring
  have T2 : x * (x + 1) * (1 / (1 + x) ^ 2) - x / (1 + x) = 0 := by
    field_simp
    ring
  have sh := S4_shift X k0 x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (x / (1 + x))) (C (1 / (1 + x) ^ 2)) (C vt') 0 0
  simp only [mul_zero] at sh
  simp only [mono_eq, sh]
  have key : S4 X x 0 (dP x) 0 0 0 1 1 (C (x / (1 - x))) (C (x / (1 + x))) (C (1 / (1 + x) ^ 2)) (C vt') 0 0 =
      C (-x * (x + 1) * dP x * (x / (1 + x)) + 1 / 2 * (x / (1 - x) + x / (1 + x)))
        + X ^ 2 * C (x * (x + 1) * (1 / (1 + x) ^ 2) - x / (1 + x)) := by
    simp only [S4, algebraMap_eq, map_add, map_sub, map_mul, map_neg, map_one, map_zero, zero_mul]
    ring
  rw [key, T0, T2, map_zero, mul_zero, add_zero, mul_zero]

/-- The free wave at order k₀ solves every order: F = 0, ω = 0, p = m = 0, b = c = 1, U_{k₀} = x/(1 − x),
V_{k₀} = x/(1 + x), every other term 0. -/
theorem wave_solves (k0 : ℕ) :
    Solves 0 0 0 0 0 1 1 (wave k0 fU) (wave k0 fV) (fun _ _ => 0) (fun _ _ => 0) := by
  intro q hq
  have hx : q.1 ∈ Ioo (0 : ℝ) 1 := hq.1
  simp only [ser_wave, serx_wave, sert_wave, (ser_zero q).1, (ser_zero q).2, dx_fU hx, dx_fV hx]
  refine ⟨by simp [S1], by simp [S2], wave_S3 hx k0 _, wave_S4 hx k0 _⟩

theorem bg0 : Background (fun _ => 0) 0 0 1 1 :=
  ⟨fun _ _ => dvd_zero _, fun _ _ => dvd_zero _, fun _ _ => by simp, fun _ _ => by simp, fun _ _ => by simp,
    fun _ _ => by simp⟩

theorem wave_diff (k0 : ℕ) {f : ℝ × ℝ → ℝ} (hf : ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ f (x, θ)) :
    ∀ j, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (wave k0 f j) (x, θ) := by
  intro j x hx θ
  unfold wave
  split_ifs
  · exact hf x hx θ
  · exact differentiableAt_const 0

/-- The fast mode of the free wave at n = 2: e^(−2Φ)(x/(1 − x) − x/(1 + x)) = 2. -/
theorem free_fast {x : ℝ} (hx : x ∈ Ioo (0 : ℝ) 1) (θ : ℝ) :
    Real.exp (-2 * Phi x) * (fU (x, θ) - fV (x, θ)) = 2 := by
  have h0 := hx.1
  have h1 : (1 : ℝ) - x ≠ 0 := by linarith [hx.2]
  have h2 : (1 : ℝ) + x ≠ 0 := by linarith [hx.1]
  have h4 : (1 : ℝ) - x ^ 2 ≠ 0 := by nlinarith [hx.1, hx.2]
  rw [exp_nPhi h0 hx.2, show (2 : ℝ) / 2 = 1 by norm_num, Real.rpow_one, Real.rpow_neg h0.le, Real.rpow_two]
  simp only [fU, fV]
  field_simp
  ring

/-- **Control.** `no_fast_mode` fails at n = 2: the free wave at order 0 solves every order, its fast mode
e^(−2Φ)(U₀ − V₀) = 2 is bounded, and U₀(1/2, 0) = 1. -/
theorem control_n2 : ¬ ∀ (F : ℝ → ℝ) (w : ℝ) (p px m mx b c : ℝ × ℝ → ℝ⟦X⟧) (U V B C : ℕ → ℝ × ℝ → ℝ),
    Continuous F → Background F p m b c → Solves w p px m mx b c U V B C →
    (∀ j, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (U j) (x, θ)) →
    (∀ j θ0, ∃ K δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ,
      |Real.exp (-2 * Phi x) * (U j (x, chr w θ0 x) - V j (x, chr w θ0 x))| ≤ K) →
    ∀ j, ∀ q ∈ strip, U j q = 0 ∧ V j q = 0 ∧ B j q = 0 ∧ C j q = 0 := by
  intro H
  have hb : ∀ j θ0, ∃ K δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ,
      |Real.exp (-2 * Phi x) * (wave 0 fU j (x, chr 0 θ0 x) - wave 0 fV j (x, chr 0 θ0 x))| ≤ K := by
    intro j θ0
    refine ⟨2, 1, one_pos, fun x hx => ?_⟩
    rcases eq_or_ne j 0 with rfl | hj
    · rw [show wave 0 fU 0 = fU by simp [wave], show wave 0 fV 0 = fV by simp [wave], free_fast hx]
      norm_num
    · rw [wave_off hj, wave_off hj]
      norm_num
  have h := (H (fun _ => 0) 0 0 0 0 0 1 1 (wave 0 fU) (wave 0 fV) (fun _ _ => 0) (fun _ _ => 0) continuous_const
    bg0 (wave_solves 0) (wave_diff 0 fU_diff) hb 0 (1 / 2, 0)
    (mem_strip 0 ⟨by norm_num, by norm_num⟩)).1
  norm_num [wave, fU] at h

/-- **Control.** `no_fast_mode` with boundedness at order 0 only is false, at n = 3: the free wave moved to order 1
solves every order, its order 0 is 0, and U₁(1/2, 0) = 1. -/
theorem control_order0 : ¬ ∀ (F : ℝ → ℝ) (w : ℝ) (p px m mx b c : ℝ × ℝ → ℝ⟦X⟧) (U V B C : ℕ → ℝ × ℝ → ℝ),
    Continuous F → Background F p m b c → Solves w p px m mx b c U V B C →
    (∀ j, ∀ x ∈ Ioo (0 : ℝ) 1, ∀ θ, DifferentiableAt ℝ (U j) (x, θ)) →
    (∀ θ0, ∃ K δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ,
      |Real.exp (-3 * Phi x) * (U 0 (x, chr w θ0 x) - V 0 (x, chr w θ0 x))| ≤ K) →
    ∀ j, ∀ q ∈ strip, U j q = 0 ∧ V j q = 0 ∧ B j q = 0 ∧ C j q = 0 := by
  intro H
  have hb : ∀ θ0, ∃ K δ : ℝ, 0 < δ ∧ ∀ x ∈ Ioo (0 : ℝ) δ,
      |Real.exp (-3 * Phi x) * (wave 1 fU 0 (x, chr 0 θ0 x) - wave 1 fV 0 (x, chr 0 θ0 x))| ≤ K := fun θ0 =>
    ⟨0, 1, one_pos, fun x _ => by rw [wave_off zero_ne_one, wave_off zero_ne_one]; norm_num⟩
  have h := (H (fun _ => 0) 0 0 0 0 0 1 1 (wave 1 fU) (wave 1 fV) (fun _ _ => 0) (fun _ _ => 0) continuous_const
    bg0 (wave_solves 1) (wave_diff 1 fU_diff) hb 1 (1 / 2, 0) (mem_strip 0 ⟨by norm_num, by norm_num⟩)).1
  norm_num [wave, fU] at h

/-- **Control.** The order-(j₀ + 2) identity of δE3 (`coeff2S3`) is false with b = 1 + O(h²) in place of
b = 1 + O(h³): at b = 1 + h², u = c = 1 and every other input 0, order 2 of S3 is 0 and T31 is 1. -/
theorem control_b2 : ¬ ∀ (x w dPhi G1 : ℝ) (p px m b c u ux ut v be ga : ℝ⟦X⟧), X ^ 2 ∣ b - 1 →
    coeff 0 c = 1 → coeff 1 c = 0 → coeff 2 c = -G1 → X ∣ p → X ∣ m → X ^ 3 ∣ be → X ^ 3 ∣ ga →
    coeff 2 (S3 X x w dPhi p px m b c u ux ut v be ga) =
      -x * (x - 1) * dPhi * coeff 2 u - (coeff 2 u + coeff 2 v) / 2 - x * G1 * dPhi * coeff 0 u
        + x * (x - 1) * coeff 0 ux + w * x * coeff 0 ut + coeff 0 u + G1 * (coeff 0 u + coeff 0 v) / 2 := by
  intro H
  have h := H (1 / 2) 0 0 0 0 0 0 (1 + X ^ 2) 1 1 0 0 0 0 0 (by simp) (by simp) (by simp) (by simp) (dvd_zero _)
    (dvd_zero _) (dvd_zero _) (dvd_zero _)
  have e : S3 X (1 / 2 : ℝ) 0 0 (0 : ℝ⟦X⟧) 0 0 (1 + X ^ 2) 1 1 0 0 0 0 0 = X ^ 4 - C (1 / 2) := by
    simp only [S3, algebraMap_eq, map_zero, zero_mul, mul_zero]
    ring
  rw [e] at h
  norm_num [coeff_X_pow, coeff_C] at h

/-- **Control.** The order-k identity of δE2 (`coeffS2`) is false without p = O(h): at p = u = b = 1, every other
input 0, k = 2 and j = 0, order 2 of S2 is −2, so B₂ = 2p₀U₀/(1 − xΦ′) ≠ 0 in a solution. -/
theorem control_p0 : ¬ ∀ (k j : ℕ), k < j + 3 → ∀ (x dPhi : ℝ) (p m b u v be bex : ℝ⟦X⟧), X ∣ m →
    X ^ 3 ∣ b - 1 → X ^ j ∣ u → X ^ j ∣ v → X ^ k ∣ be → X ^ k ∣ bex →
    coeff k (S2 X x dPhi p m b u v be bex) = (1 - x * dPhi) * coeff k be := by
  intro H
  have h := H 2 0 (by norm_num) 0 0 1 0 1 1 0 0 0 (dvd_zero _) (by simp) (by simp) (by simp) (dvd_zero _)
    (dvd_zero _)
  have e : S2 X (0 : ℝ) 0 (1 : ℝ⟦X⟧) 0 1 1 0 0 0 = -2 * X ^ 2 := by
    simp only [S2, algebraMap_eq, map_zero, zero_mul, mul_zero]
    ring
  rw [e] at h
  norm_num [coeff_X_pow] at h

end

end DSS.Proposition3Orders
