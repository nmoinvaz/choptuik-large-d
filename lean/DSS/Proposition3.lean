import Mathlib

/-!
# Proposition 3 of the math paper (#1135)

The fast WKB mode of paper/math, section "What gravity does to the non-analytic piece". The equations eq:E3 and eq:E4
are linearized about a background p = ε^(1/2)P, m = ε^(1/2)M, b = 1 + O(ε²), c = 1 − εG₁ + O(ε²), in the direction
δp = e^(−nΦ)(A + εa₁ + ε²a₂), δm = e^(−nΦ)(B + εb₁ + ε²b₂), δb = ε^(3/2)e^(−nΦ)β, δc = ε^(3/2)e^(−nΦ)γ, with ε = 1/n.
This file proves:

1. `lin3`, `lin4` are the derivatives of E3, E4 along a line (`hasDerivAt_E3`, `hasDerivAt_E4`), and the factor
   e^(−nΦ) of the perturbation comes out of them (`lin3_smul`, `hasDerivAt_fast`);
2. with h = ε^(1/2), h²·e^(nΦ)δE3 = T30 + h²T31 + h⁴Q3 exactly, a polynomial in h with no odd orders, and the same
   for E4 (`expand3`, `expand4`); the background p, m, the O(ε²) parts of b and c, the second corrections a₂, b₂ and
   the perturbations β, γ of b and c enter only Q3, Q4;
3. e^(nΦ)δE3 → 0 as n → ∞ exactly when its order-n part T30 and order-1 part T31 vanish (`res3_tendsto_iff`);
4. the order-n part: for Φ′ ≠ 0 a non-zero (A, B) exists exactly when x(1 − x²)Φ′ = 1 (`leading_iff`), which fixes Φ
   up to a constant (`Phi_unique`, `hasDerivAt_Phi`), and then B = A(1 − x)/(1 + x) (`leading_B`);
5. the order-1 part: the left null vector (1 + x, −(1 − x)) takes it to the defect of eq:transport
   (`solv_identity`), so (a₁, b₁) exist exactly when eq:transport holds (`solvable_iff`), with G₁ = F²(1 − x²) giving
   the paper's form (`transport_F`);
6. Proposition 3, the expansion: a₁, b₁ can be chosen so that e^(nΦ)δE3 and e^(nΦ)δE4 tend to 0 exactly when A satisfies
   eq:transport at the point (`proposition3`).

The statements of items 2–6 are pointwise: the fields and their x- and θ-derivatives at one point (x, θ) are the
fields of a `FastJet`.
-/

namespace DSS.Proposition3

open Filter Topology Set

noncomputable section

/-! ## 1. The equations at a point and their linearization -/

/-- The values at one point of p, ∂ₓp, ∂_θp, m, ∂ₓm, ∂_θm, b and c. -/
structure Pt where
  p : ℝ
  px : ℝ
  pt : ℝ
  m : ℝ
  mx : ℝ
  mt : ℝ
  b : ℝ
  c : ℝ

/-- eq:E3 with every term on the left: x(x − c)pₓ + ωx p_θ − Gp + cp − (n/2)c(p + m), G = (n − 1)c(b − 1). -/
def E3 (n x w : ℝ) (u : Pt) : ℝ :=
  x * (x - u.c) * u.px + w * x * u.pt - (n - 1) * u.c * (u.b - 1) * u.p + u.c * u.p - n / 2 * u.c * (u.p + u.m)

/-- eq:E4 with every term on the left: x(x + c)mₓ + ωx m_θ + Gm − cm + (n/2)c(p + m). -/
def E4 (n x w : ℝ) (u : Pt) : ℝ :=
  x * (x + u.c) * u.mx + w * x * u.mt + (n - 1) * u.c * (u.b - 1) * u.m - u.c * u.m + n / 2 * u.c * (u.p + u.m)

/-- The point u + t·δ. -/
def line (u d : Pt) (t : ℝ) : Pt :=
  ⟨u.p + t * d.p, u.px + t * d.px, u.pt + t * d.pt, u.m + t * d.m, u.mx + t * d.mx, u.mt + t * d.mt,
    u.b + t * d.b, u.c + t * d.c⟩

/-- The point E·δ. -/
def smul (E : ℝ) (d : Pt) : Pt :=
  ⟨E * d.p, E * d.px, E * d.pt, E * d.m, E * d.mx, E * d.mt, E * d.b, E * d.c⟩

/-- E3 linearized about u in the direction δ. -/
def lin3 (n x w : ℝ) (u d : Pt) : ℝ :=
  x * (x - u.c) * d.px - x * d.c * u.px + w * x * d.pt - (n - 1) * (d.c * (u.b - 1) + u.c * d.b) * u.p
    - (n - 1) * u.c * (u.b - 1) * d.p + d.c * u.p + u.c * d.p - n / 2 * d.c * (u.p + u.m) - n / 2 * u.c * (d.p + d.m)

/-- E4 linearized about u in the direction δ. -/
def lin4 (n x w : ℝ) (u d : Pt) : ℝ :=
  x * (x + u.c) * d.mx + x * d.c * u.mx + w * x * d.mt + (n - 1) * (d.c * (u.b - 1) + u.c * d.b) * u.m
    + (n - 1) * u.c * (u.b - 1) * d.m - d.c * u.m - u.c * d.m + n / 2 * d.c * (u.p + u.m) + n / 2 * u.c * (d.p + d.m)

theorem hasDerivAt_line (a b : ℝ) : HasDerivAt (fun t : ℝ => a + t * b) b 0 := by
  simpa using ((hasDerivAt_id (0 : ℝ)).mul_const b).const_add a

/-- `lin3` is the derivative of E3 along u + tδ at t = 0. -/
theorem hasDerivAt_E3 (n x w : ℝ) (u d : Pt) :
    HasDerivAt (fun t => E3 n x w (line u d t)) (lin3 n x w u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (((L u.c d.c).const_sub x).const_mul x).mul (L u.px d.px)
  have h2 := (L u.pt d.pt).const_mul (w * x)
  have h3 := (((L u.c d.c).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)).mul (L u.p d.p)
  have h4 := (L u.c d.c).mul (L u.p d.p)
  have h5 := ((L u.c d.c).const_mul (n / 2)).mul ((L u.p d.p).add (L u.m d.m))
  convert (((h1.add h2).sub h3).add h4).sub h5 using 1
  · funext t; simp only [E3, line, Pi.mul_apply, Pi.add_apply, Pi.sub_apply]
  · simp only [lin3, Pi.mul_apply, Pi.add_apply]; ring

/-- `lin4` is the derivative of E4 along u + tδ at t = 0. -/
theorem hasDerivAt_E4 (n x w : ℝ) (u d : Pt) :
    HasDerivAt (fun t => E4 n x w (line u d t)) (lin4 n x w u d) 0 := by
  have L := hasDerivAt_line
  have h1 := (((L u.c d.c).const_add x).const_mul x).mul (L u.mx d.mx)
  have h2 := (L u.mt d.mt).const_mul (w * x)
  have h3 := (((L u.c d.c).const_mul (n - 1)).mul ((L u.b d.b).sub_const 1)).mul (L u.m d.m)
  have h4 := (L u.c d.c).mul (L u.m d.m)
  have h5 := ((L u.c d.c).const_mul (n / 2)).mul ((L u.p d.p).add (L u.m d.m))
  convert (((h1.add h2).add h3).sub h4).add h5 using 1
  · funext t; simp only [E4, line, Pi.mul_apply, Pi.add_apply, Pi.sub_apply]
  · simp only [lin4, Pi.mul_apply, Pi.add_apply]; ring

/-- The factor e^(−nΦ) comes out of the linearized equations. -/
theorem lin3_smul (n x w E : ℝ) (u d : Pt) : lin3 n x w u (smul E d) = E * lin3 n x w u d := by
  simp only [lin3, smul]; ring

theorem lin4_smul (n x w E : ℝ) (u d : Pt) : lin4 n x w u (smul E d) = E * lin4 n x w u d := by
  simp only [lin4, smul]; ring

/-! ## 2. The fast mode -/

/-- Φ(x) = ln x − ½ ln(1 − x²), eq:Phi. -/
def Phi (x : ℝ) : ℝ := Real.log x - Real.log (1 - x ^ 2) / 2

/-- Φ′ = 1/(x(1 − x²)) on 0 < x < 1. -/
theorem hasDerivAt_Phi {x : ℝ} (h0 : 0 < x) (h1 : x < 1) : HasDerivAt Phi (1 / (x * (1 - x ^ 2))) x := by
  have hq : 1 - x ^ 2 ≠ 0 := by nlinarith
  have := (Real.hasDerivAt_log h0.ne').sub ((((hasDerivAt_pow 2 x).const_sub 1).log hq).div_const 2)
  convert this using 1
  · funext y; simp only [Phi, Pi.sub_apply]
  · norm_num
    field_simp
    ring

/-- The x-derivative of e^(−nΦ)u is e^(−nΦ)(−nΦ′u + u′): the factor is common to the fields and their derivatives. -/
theorem hasDerivAt_fast {Φ u : ℝ → ℝ} {Φ' u' n x : ℝ} (hΦ : HasDerivAt Φ Φ' x) (hu : HasDerivAt u u' x) :
    HasDerivAt (fun y => Real.exp (-(n * Φ y)) * u y) (Real.exp (-(n * Φ x)) * (-(n * Φ') * u x + u')) x := by
  have := ((hΦ.const_mul n).neg.exp).mul hu
  convert this using 1
  simp only [Pi.neg_apply]
  ring

/-- The amplitude of δm, A(1 − x)/(1 + x), and its x-derivative. -/
theorem hasDerivAt_B {A : ℝ → ℝ} {Ax x : ℝ} (hA : HasDerivAt A Ax x) (hx : 0 < x) :
    HasDerivAt (fun y => A y * (1 - y) / (1 + y)) (Ax * (1 - x) / (1 + x) - 2 * A x / (1 + x) ^ 2) x := by
  have h1 : (1 : ℝ) + x ≠ 0 := by linarith
  have := (hA.mul ((hasDerivAt_id x).const_sub 1)).div ((hasDerivAt_id x).const_add 1) h1
  convert this using 1
  · funext y; simp only [Pi.mul_apply, Pi.div_apply, id]
  · simp only [Pi.mul_apply, id]
    field_simp
    ring

/-- The point values of the background and of the fast perturbation, with the perturbation divided by e^(−nΦ):
`w` is ω, `dPhi` is Φ′(x); the background is p = h·Pb, m = h·Mb (and their derivatives Pbx, Pbt, Mbx, Mbt),
b = 1 + h⁴·Bb, c = 1 − h²·G1 + h⁴·Cb; the perturbation is δp = A + h²a1 + h⁴a2, δm = B + h²b1 + h⁴b2,
δb = h³·be, δc = h³·ga, with ∂ₓ and ∂_θ of each amplitude. Here h = ε^(1/2) = n^(−1/2). -/
structure FastJet where
  x : ℝ
  w : ℝ
  dPhi : ℝ
  Pb : ℝ
  Pbx : ℝ
  Pbt : ℝ
  Mb : ℝ
  Mbx : ℝ
  Mbt : ℝ
  Bb : ℝ
  G1 : ℝ
  Cb : ℝ
  A : ℝ
  Ax : ℝ
  At : ℝ
  B : ℝ
  Bx : ℝ
  Bt : ℝ
  a1 : ℝ
  a1x : ℝ
  a1t : ℝ
  b1 : ℝ
  b1x : ℝ
  b1t : ℝ
  a2 : ℝ
  a2x : ℝ
  a2t : ℝ
  b2 : ℝ
  b2x : ℝ
  b2t : ℝ
  be : ℝ
  ga : ℝ

/-- The background at the point, for h = n^(−1/2). -/
def bg (J : FastJet) (h : ℝ) : Pt :=
  ⟨h * J.Pb, h * J.Pbx, h * J.Pbt, h * J.Mb, h * J.Mbx, h * J.Mbt, 1 + h ^ 4 * J.Bb, 1 - h ^ 2 * J.G1 + h ^ 4 * J.Cb⟩

/-- The fast perturbation at the point, divided by e^(−nΦ), for n = 1/h². -/
def pert (J : FastJet) (h : ℝ) : Pt :=
  ⟨J.A + h ^ 2 * J.a1 + h ^ 4 * J.a2,
    -(1 / h ^ 2 * J.dPhi) * (J.A + h ^ 2 * J.a1 + h ^ 4 * J.a2) + (J.Ax + h ^ 2 * J.a1x + h ^ 4 * J.a2x),
    J.At + h ^ 2 * J.a1t + h ^ 4 * J.a2t,
    J.B + h ^ 2 * J.b1 + h ^ 4 * J.b2,
    -(1 / h ^ 2 * J.dPhi) * (J.B + h ^ 2 * J.b1 + h ^ 4 * J.b2) + (J.Bx + h ^ 2 * J.b1x + h ^ 4 * J.b2x),
    J.Bt + h ^ 2 * J.b1t + h ^ 4 * J.b2t, h ^ 3 * J.be, h ^ 3 * J.ga⟩

/-- e^(nΦ)·δE3, the linearized E3 with the factor e^(−nΦ) taken out, at n = 1/h². -/
def res3 (J : FastJet) (h : ℝ) : ℝ := lin3 (1 / h ^ 2) J.x J.w (bg J h) (pert J h)

/-- e^(nΦ)·δE4 at n = 1/h². -/
def res4 (J : FastJet) (h : ℝ) : ℝ := lin4 (1 / h ^ 2) J.x J.w (bg J h) (pert J h)

/-- The order-n part of e^(nΦ)·δE3. -/
def T30 (J : FastJet) : ℝ := -J.x * (J.x - 1) * J.dPhi * J.A - (J.A + J.B) / 2

/-- The order-n part of e^(nΦ)·δE4. -/
def T40 (J : FastJet) : ℝ := -J.x * (J.x + 1) * J.dPhi * J.B + (J.A + J.B) / 2

/-- The order-1 part of e^(nΦ)·δE3. -/
def T31 (J : FastJet) : ℝ :=
  -J.x * (J.x - 1) * J.dPhi * J.a1 - (J.a1 + J.b1) / 2 - J.x * J.G1 * J.dPhi * J.A + J.x * (J.x - 1) * J.Ax
    + J.w * J.x * J.At + J.A + J.G1 * (J.A + J.B) / 2

/-- The order-1 part of e^(nΦ)·δE4. -/
def T41 (J : FastJet) : ℝ :=
  -J.x * (J.x + 1) * J.dPhi * J.b1 + (J.a1 + J.b1) / 2 + J.x * J.G1 * J.dPhi * J.B + J.x * (J.x + 1) * J.Bx
    + J.w * J.x * J.Bt - J.B - J.G1 * (J.A + J.B) / 2

/-- The remainder of `E3`: h²·lin3 = T30 + h²·T31 + h⁴·Q3. Generated by gen.py (raw I1135-mac/row7). -/
def Q3 (J : FastJet) (h : ℝ) : ℝ :=
    -J.x ^ 2 * J.dPhi * J.a2 + J.x ^ 2 * J.a1x + J.x * J.w * J.a1t - J.x * J.dPhi * J.G1 * J.a1
    + J.x * J.dPhi * J.Cb * J.A + J.x * J.dPhi * J.a2 + J.x * J.G1 * J.Ax - J.x * J.a1x - J.Pb * J.be
    - (1 / 2) * J.Pb * J.ga - (1 / 2) * J.Mb * J.ga - J.Bb * J.A - J.G1 * J.A + (1 / 2) * J.G1 * J.a1
    + (1 / 2) * J.G1 * J.b1 - (1 / 2) * J.Cb * J.A - (1 / 2) * J.Cb * J.B + J.a1 - (1 / 2) * J.a2 - (1 / 2) * J.b2
    + h ^ 2 * (J.x ^ 2 * J.a2x + J.x * J.w * J.a2t - J.x * J.dPhi * J.G1 * J.a2 + J.x * J.dPhi * J.Cb * J.a1
    - J.x * J.Pbx * J.ga + J.x * J.G1 * J.a1x - J.x * J.Cb * J.Ax - J.x * J.a2x + J.Pb * J.G1 * J.be + J.Pb * J.be
    + J.Pb * J.ga + J.Bb * J.G1 * J.A + J.Bb * J.A - J.Bb * J.a1 - J.G1 * J.a1 + (1 / 2) * J.G1 * J.a2
    + (1 / 2) * J.G1 * J.b2 + J.Cb * J.A - (1 / 2) * J.Cb * J.a1 - (1 / 2) * J.Cb * J.b1 + J.a2)
    + h ^ 4 * (J.x * J.dPhi * J.Cb * J.a2 + J.x * J.G1 * J.a2x - J.x * J.Cb * J.a1x - J.Pb * J.Bb * J.ga
    - J.Pb * J.G1 * J.be - J.Pb * J.Cb * J.be - J.Bb * J.G1 * J.A + J.Bb * J.G1 * J.a1 - J.Bb * J.Cb * J.A + J.Bb * J.a1
    - J.Bb * J.a2 - J.G1 * J.a2 + J.Cb * J.a1 - (1 / 2) * J.Cb * J.a2 - (1 / 2) * J.Cb * J.b2)
    + h ^ 6 * (-J.x * J.Cb * J.a2x + J.Pb * J.Bb * J.ga + J.Pb * J.Cb * J.be - J.Bb * J.G1 * J.a1 + J.Bb * J.G1 * J.a2
    + J.Bb * J.Cb * J.A - J.Bb * J.Cb * J.a1 + J.Bb * J.a2 + J.Cb * J.a2)
    + h ^ 8 * (-J.Bb * J.G1 * J.a2 + J.Bb * J.Cb * J.a1 - J.Bb * J.Cb * J.a2)
    + h ^ 10 * (J.Bb * J.Cb * J.a2)

/-- The remainder of `E4`: h²·lin4 = T40 + h²·T41 + h⁴·Q4. Generated by gen.py (raw I1135-mac/row7). -/
def Q4 (J : FastJet) (h : ℝ) : ℝ :=
    -J.x ^ 2 * J.dPhi * J.b2 + J.x ^ 2 * J.b1x + J.x * J.w * J.b1t + J.x * J.dPhi * J.G1 * J.b1
    - J.x * J.dPhi * J.Cb * J.B - J.x * J.dPhi * J.b2 - J.x * J.G1 * J.Bx + J.x * J.b1x + (1 / 2) * J.Pb * J.ga
    + J.Mb * J.be + (1 / 2) * J.Mb * J.ga + J.Bb * J.B + J.G1 * J.B - (1 / 2) * J.G1 * J.a1 - (1 / 2) * J.G1 * J.b1
    + (1 / 2) * J.Cb * J.A + (1 / 2) * J.Cb * J.B - J.b1 + (1 / 2) * J.a2 + (1 / 2) * J.b2
    + h ^ 2 * (J.x ^ 2 * J.b2x + J.x * J.w * J.b2t + J.x * J.dPhi * J.G1 * J.b2 - J.x * J.dPhi * J.Cb * J.b1
    + J.x * J.Mbx * J.ga - J.x * J.G1 * J.b1x + J.x * J.Cb * J.Bx + J.x * J.b2x - J.Mb * J.G1 * J.be - J.Mb * J.be
    - J.Mb * J.ga - J.Bb * J.G1 * J.B - J.Bb * J.B + J.Bb * J.b1 + J.G1 * J.b1 - (1 / 2) * J.G1 * J.a2
    - (1 / 2) * J.G1 * J.b2 - J.Cb * J.B + (1 / 2) * J.Cb * J.a1 + (1 / 2) * J.Cb * J.b1 - J.b2)
    + h ^ 4 * (-J.x * J.dPhi * J.Cb * J.b2 - J.x * J.G1 * J.b2x + J.x * J.Cb * J.b1x + J.Mb * J.Bb * J.ga
    + J.Mb * J.G1 * J.be + J.Mb * J.Cb * J.be + J.Bb * J.G1 * J.B - J.Bb * J.G1 * J.b1 + J.Bb * J.Cb * J.B - J.Bb * J.b1
    + J.Bb * J.b2 + J.G1 * J.b2 - J.Cb * J.b1 + (1 / 2) * J.Cb * J.a2 + (1 / 2) * J.Cb * J.b2)
    + h ^ 6 * (J.x * J.Cb * J.b2x - J.Mb * J.Bb * J.ga - J.Mb * J.Cb * J.be + J.Bb * J.G1 * J.b1 - J.Bb * J.G1 * J.b2
    - J.Bb * J.Cb * J.B + J.Bb * J.Cb * J.b1 - J.Bb * J.b2 - J.Cb * J.b2)
    + h ^ 8 * (J.Bb * J.G1 * J.b2 - J.Bb * J.Cb * J.b1 + J.Bb * J.Cb * J.b2)
    + h ^ 10 * (-J.Bb * J.Cb * J.b2)

/-- The expansion of e^(nΦ)·δE3 in h = n^(−1/2): no odd orders, and Bb, Cb, the background p and m, the second
corrections a2, b2, the derivatives of a1, b1 and the perturbations be, ga of b and c all wait until h⁴·Q3. -/
theorem expand3 (J : FastJet) {h : ℝ} (hh : h ≠ 0) : h ^ 2 * res3 J h = T30 J + h ^ 2 * T31 J + h ^ 4 * Q3 J h := by
  simp only [res3, lin3, bg, pert, T30, T31, Q3]
  field_simp
  ring

/-- The expansion of e^(nΦ)·δE4 in h = n^(−1/2). -/
theorem expand4 (J : FastJet) {h : ℝ} (hh : h ≠ 0) : h ^ 2 * res4 J h = T40 J + h ^ 2 * T41 J + h ^ 4 * Q4 J h := by
  simp only [res4, lin4, bg, pert, T40, T41, Q4]
  field_simp
  ring

/-! ## 3. The orders of the expansion -/

/-- If h²f(h) = T0 + h²T1 + h⁴Q(h) with Q continuous, then f → 0 along any approach of h to 0 from above exactly when
T0 and T1 vanish: the order-n and order-1 parts of f are T0 and T1. -/
theorem orders_vanish {f Q : ℝ → ℝ} {T0 T1 : ℝ} (hQ : Continuous Q)
    (hf : ∀ h, h ≠ 0 → h ^ 2 * f h = T0 + h ^ 2 * T1 + h ^ 4 * Q h)
    {α : Type*} {l : Filter α} [l.NeBot] {g : α → ℝ} (hg : Tendsto g l (𝓝[>] 0)) :
    Tendsto (f ∘ g) l (𝓝 0) ↔ T0 = 0 ∧ T1 = 0 := by
  have g0 : Tendsto g l (𝓝 0) := tendsto_nhdsWithin_iff.1 hg |>.1
  have gne : ∀ᶠ a in l, g a ≠ 0 :=
    (tendsto_nhdsWithin_iff.1 hg).2.mono fun a ha => (Set.mem_Ioi.1 ha).ne'
  have hc : ∀ c : ℝ, Tendsto (fun a => c + g a ^ 2 * Q (g a)) l (𝓝 c) := fun c => by
    have hcont : Continuous fun h : ℝ => c + h ^ 2 * Q h := by fun_prop
    have := (hcont.tendsto 0).comp g0
    rw [show c + (0 : ℝ) ^ 2 * Q 0 = c by ring] at this
    exact this
  have hT1 : T0 = 0 → ∀ h, h ≠ 0 → f h = T1 + h ^ 2 * Q h := fun h0 h hh =>
    mul_left_cancel₀ (pow_ne_zero 2 hh) (by rw [hf h hh, h0]; ring)
  constructor
  · intro H
    have e1 : Tendsto (fun a => g a ^ 2 * f (g a)) l (𝓝 0) := by simpa using (g0.pow 2).mul H
    have e2 : Tendsto (fun a => g a ^ 2 * f (g a)) l (𝓝 T0) := by
      have hcont : Continuous fun h : ℝ => T0 + h ^ 2 * T1 + h ^ 4 * Q h := by fun_prop
      have := (hcont.tendsto 0).comp g0
      rw [show T0 + (0 : ℝ) ^ 2 * T1 + 0 ^ 4 * Q 0 = T0 by ring] at this
      refine this.congr' ?_
      filter_upwards [gne] with a ha
      simp [hf _ ha]
    have h0 : T0 = 0 := tendsto_nhds_unique e2 e1
    refine ⟨h0, tendsto_nhds_unique ((hc T1).congr' ?_) H⟩
    filter_upwards [gne] with a ha
    simp [hT1 h0 _ ha]
  · rintro ⟨h0, h1⟩
    have := hc T1
    rw [h1] at this
    refine this.congr' ?_
    filter_upwards [gne] with a ha
    simp [hT1 h0 _ ha, h1]

theorem continuous_Q3 (J : FastJet) : Continuous (Q3 J) := by unfold Q3; fun_prop

theorem continuous_Q4 (J : FastJet) : Continuous (Q4 J) := by unfold Q4; fun_prop

/-- e^(nΦ)·δE3 → 0 exactly when its order-n part T30 and its order-1 part T31 vanish. -/
theorem res3_tendsto_iff (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Tendsto (res3 J ∘ g) l (𝓝 0) ↔ T30 J = 0 ∧ T31 J = 0 :=
  orders_vanish (continuous_Q3 J) (fun _ hh => expand3 J hh) hg

theorem res4_tendsto_iff (J : FastJet) {α : Type*} {l : Filter α} [l.NeBot] {g : α → ℝ}
    (hg : Tendsto g l (𝓝[>] 0)) : Tendsto (res4 J ∘ g) l (𝓝 0) ↔ T40 J = 0 ∧ T41 J = 0 :=
  orders_vanish (continuous_Q4 J) (fun _ hh => expand4 J hh) hg

/-- h = n^(−1/2) tends to 0 from above as n → ∞. -/
theorem tendsto_h : Tendsto (fun n : ℝ => (√n)⁻¹) atTop (𝓝[>] 0) :=
  tendsto_inv_atTop_nhdsGT_zero.comp Real.tendsto_sqrt_atTop

/-- At h = n^(−1/2), `res3` is the linearized E3 at that n. -/
theorem res3_sqrt (J : FastJet) {n : ℝ} (hn : 0 < n) :
    res3 J (√n)⁻¹ = lin3 n J.x J.w (bg J (√n)⁻¹) (pert J (√n)⁻¹) := by
  rw [res3, inv_pow, Real.sq_sqrt hn.le, one_div, inv_inv]

theorem res4_sqrt (J : FastJet) {n : ℝ} (hn : 0 < n) :
    res4 J (√n)⁻¹ = lin4 n J.x J.w (bg J (√n)⁻¹) (pert J (√n)⁻¹) := by
  rw [res4, inv_pow, Real.sq_sqrt hn.le, one_div, inv_inv]

/-! ## 4. The order-n part -/

/-- A nonzero (A, B) solves the order-n equations of a fast mode (Φ′ ≠ 0) exactly when x(1 − x²)Φ′ = 1. -/
theorem leading_iff {x d : ℝ} (h0 : 0 < x) (h1 : x < 1) (hd : d ≠ 0) :
    (∃ A B : ℝ, (A ≠ 0 ∨ B ≠ 0) ∧ -x * (x - 1) * d * A - (A + B) / 2 = 0 ∧
      -x * (x + 1) * d * B + (A + B) / 2 = 0) ↔ x * (1 - x ^ 2) * d = 1 := by
  constructor
  · rintro ⟨A, B, hAB, e1, e2⟩
    have dA : x * d * (1 - x * (1 - x ^ 2) * d) * A = 0 := by
      linear_combination (-x * (x + 1) * d + 1 / 2) * e1 + (1 / 2) * e2
    have dB : x * d * (1 - x * (1 - x ^ 2) * d) * B = 0 := by
      linear_combination (-x * (x - 1) * d - 1 / 2) * e2 - (1 / 2) * e1
    have det : x * d * (1 - x * (1 - x ^ 2) * d) = 0 := by
      rcases hAB with hA | hB
      · exact (mul_eq_zero.1 dA).resolve_right hA
      · exact (mul_eq_zero.1 dB).resolve_right hB
    have hxd : x * d ≠ 0 := mul_ne_zero h0.ne' hd
    linarith [(mul_eq_zero.1 det).resolve_left hxd]
  · intro hd1
    refine ⟨1 + x, 1 - x, Or.inl (by linarith), ?_, ?_⟩
    · linear_combination hd1
    · linear_combination -hd1

/-- With x(1 − x²)Φ′ = 1 the order-n equations hold exactly when B = A(1 − x)/(1 + x). -/
theorem leading_B {x d A B : ℝ} (h0 : 0 < x) (hd : x * (1 - x ^ 2) * d = 1) :
    (-x * (x - 1) * d * A - (A + B) / 2 = 0 ∧ -x * (x + 1) * d * B + (A + B) / 2 = 0) ↔
      B = A * (1 - x) / (1 + x) := by
  have hx : (1 : ℝ) + x ≠ 0 := by linarith
  constructor
  · rintro ⟨e1, -⟩
    rw [eq_div_iff hx]
    linear_combination (-2 * (1 + x)) * e1 + (2 * A) * hd
  · intro hB
    have hB' : B * (1 + x) = A * (1 - x) := by rw [hB]; field_simp
    have hx1 : (1 : ℝ) - x ≠ 0 := fun h => by
      rw [show x = 1 by linarith] at hd
      norm_num at hd
    constructor
    · have e : (1 + x) * (-x * (x - 1) * d * A - (A + B) / 2) = 0 := by
        linear_combination A * hd - (1 / 2 : ℝ) * hB'
      exact (mul_eq_zero.1 e).resolve_left hx
    · have e : (1 - x) * (-x * (x + 1) * d * B + (A + B) / 2) = 0 := by
        linear_combination -B * hd - (1 / 2 : ℝ) * hB'
      exact (mul_eq_zero.1 e).resolve_left hx1

/-- The order-n part fixes Φ up to a constant: Φ′ = 1/(x(1 − x²)) on 0 < x < 1 gives eq:Phi plus a constant, which
goes into the amplitude A. -/
theorem Phi_unique {Ψ : ℝ → ℝ} (hΨ : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt Ψ (1 / (x * (1 - x ^ 2))) x) :
    ∃ k, ∀ x ∈ Ioo (0 : ℝ) 1, Ψ x = Phi x + k := by
  have hd : ∀ x ∈ Ioo (0 : ℝ) 1, HasDerivAt (Ψ - Phi) 0 x := fun x hx => by
    have := (hΨ x hx).sub (hasDerivAt_Phi hx.1 hx.2)
    rwa [sub_self] at this
  obtain ⟨a, ha⟩ := isOpen_Ioo.exists_is_const_of_deriv_eq_zero isPreconnected_Ioo
    (fun x hx => (hd x hx).differentiableAt.differentiableWithinAt) (fun x hx => (hd x hx).deriv)
  refine ⟨a, fun x hx => ?_⟩
  have := ha x hx
  rw [Pi.sub_apply] at this
  linarith

/-! ## 5. The order-1 part and solvability -/

/-- The data of a fast mode at a point once the order-n part holds: 0 < x < 1, Φ′ = 1/(x(1 − x²)),
B = A(1 − x)/(1 + x), and Bₓ, B_θ the derivatives of that B (`hasDerivAt_B`). -/
structure Fast (J : FastJet) : Prop where
  x0 : 0 < J.x
  x1 : J.x < 1
  dPhi : J.dPhi = 1 / (J.x * (1 - J.x ^ 2))
  B : J.B = J.A * (1 - J.x) / (1 + J.x)
  Bx : J.Bx = J.Ax * (1 - J.x) / (1 + J.x) - 2 * J.A / (1 + J.x) ^ 2
  Bt : J.Bt = J.At * (1 - J.x) / (1 + J.x)

theorem Fast.dPhi_mul {J : FastJet} (hF : Fast J) : J.x * (1 - J.x ^ 2) * J.dPhi = 1 := by
  have h0 := hF.x0
  have e3 : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith [hF.x1]
  have e4 : J.x ≠ 0 := h0.ne'
  rw [hF.dPhi]
  field_simp

/-- The fast-mode data do not involve the corrections a1, b1. -/
theorem Fast.with {J : FastJet} (hF : Fast J) (a1 b1 : ℝ) : Fast { J with a1 := a1, b1 := b1 } :=
  ⟨hF.x0, hF.x1, hF.dPhi, hF.B, hF.Bx, hF.Bt⟩

/-- eq:transport at the point, with the gravity coefficient G₁ of c = 1 − εG₁ + O(ε²) kept general:
x(1 − x²)Aₓ − 2ωx²A_θ = (1 + x − 2x²G₁/(1 − x²))A. -/
def Transport (J : FastJet) : Prop :=
  J.x * (1 - J.x ^ 2) * J.Ax - 2 * J.w * J.x ^ 2 * J.At = (1 + J.x - 2 * J.x ^ 2 * J.G1 / (1 - J.x ^ 2)) * J.A

/-- The defect of eq:transport. -/
def defect (J : FastJet) : ℝ :=
  J.x * (1 - J.x ^ 2) * J.Ax - 2 * J.w * J.x ^ 2 * J.At - (1 + J.x - 2 * J.x ^ 2 * J.G1 / (1 - J.x ^ 2)) * J.A

theorem transport_iff_defect (J : FastJet) : Transport J ↔ defect J = 0 := sub_eq_zero.symm

/-- With G₁ = F²(1 − x²), as in Proposition 1, the gravity terms add up to −2x²F²A. -/
theorem transport_F {J : FastJet} {F : ℝ} (h0 : 0 < J.x) (h1 : J.x < 1) (hG : J.G1 = F ^ 2 * (1 - J.x ^ 2)) :
    Transport J ↔
      J.x * (1 - J.x ^ 2) * J.Ax - 2 * J.w * J.x ^ 2 * J.At = (1 + J.x - 2 * J.x ^ 2 * F ^ 2) * J.A := by
  have e : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith
  have : 2 * J.x ^ 2 * (F ^ 2 * (1 - J.x ^ 2)) / (1 - J.x ^ 2) = 2 * J.x ^ 2 * F ^ 2 := by field_simp
  rw [Transport, hG, this]

/-- The solvability identity: the left null vector (1 + x, −(1 − x)) of the order-1 system takes (T31, T41) to
−2/(1 + x) times the defect of eq:transport, whatever a1 and b1 are. -/
theorem solv_identity {J : FastJet} (hF : Fast J) :
    (1 + J.x) * T31 J - (1 - J.x) * T41 J = -(2 / (1 + J.x)) * defect J := by
  have h0 := hF.x0
  have h1 := hF.x1
  have e1 : (1 : ℝ) + J.x ≠ 0 := by linarith
  have e2 : (1 : ℝ) - J.x ≠ 0 := by linarith
  have e3 : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith
  have e4 : J.x ≠ 0 := h0.ne'
  simp only [T31, T41, defect, hF.dPhi, hF.B, hF.Bx, hF.Bt]
  field_simp
  ring

/-- The order-1 system can be solved for (a1, b1) exactly when A satisfies eq:transport at the point. -/
theorem solvable_iff {J : FastJet} (hF : Fast J) :
    (∃ a1 b1 : ℝ, T31 { J with a1 := a1, b1 := b1 } = 0 ∧ T41 { J with a1 := a1, b1 := b1 } = 0) ↔ Transport J := by
  have h0 := hF.x0
  have h1 := hF.x1
  have e1 : (1 : ℝ) + J.x ≠ 0 := by linarith
  have e2 : (1 : ℝ) - J.x ≠ 0 := by linarith
  rw [transport_iff_defect]
  constructor
  · rintro ⟨a1, b1, t3, t4⟩
    have := solv_identity (hF.with a1 b1)
    rw [t3, t4] at this
    change (1 + J.x) * 0 - (1 - J.x) * 0 = -(2 / (1 + J.x)) * defect J at this
    have hm : -(2 / (1 + J.x)) * defect J = 0 := by linear_combination -this
    exact (mul_eq_zero.1 hm).resolve_left (neg_ne_zero.2 (div_ne_zero two_ne_zero e1))
  · intro hT
    have hc : -J.x * (J.x - 1) * J.dPhi - 1 / 2 = (1 - J.x) / (2 * (1 + J.x)) := by
      have e3 : (1 : ℝ) - J.x ^ 2 ≠ 0 := by nlinarith
      have e4 : J.x ≠ 0 := h0.ne'
      rw [hF.dPhi]
      field_simp
      ring
    have hc0 : -J.x * (J.x - 1) * J.dPhi - 1 / 2 ≠ 0 := by
      rw [hc]
      exact div_ne_zero e2 (mul_ne_zero two_ne_zero e1)
    have aff : ∀ a, T31 { J with a1 := a, b1 := 0 } =
        T31 { J with a1 := 0, b1 := 0 } + (-J.x * (J.x - 1) * J.dPhi - 1 / 2) * a := by
      intro a
      simp only [T31]
      ring
    obtain ⟨a, ha⟩ : ∃ a, a = -T31 { J with a1 := 0, b1 := 0 } / (-J.x * (J.x - 1) * J.dPhi - 1 / 2) := ⟨_, rfl⟩
    have h3 : T31 { J with a1 := a, b1 := 0 } = 0 := by
      have key : ∀ r c : ℝ, c ≠ 0 → r + c * (-r / c) = 0 := fun r c hc => by
        field_simp
        try ring
      rw [aff, ha]
      exact key _ _ hc0
    refine ⟨a, 0, h3, ?_⟩
    have := solv_identity (hF.with a 0)
    rw [h3] at this
    change _ = -(2 / (1 + J.x)) * defect J at this
    rw [hT] at this
    have hm : (1 - J.x) * T41 { J with a1 := a, b1 := 0 } = 0 := by linear_combination -this
    exact (mul_eq_zero.1 hm).resolve_left e2

/-- **Proposition 3, the expansion.** For a fast mode (0 < x < 1, Φ′ = 1/(x(1 − x²)), B = A(1 − x)/(1 + x)) the
corrections a1, b1 of δp, δm can be chosen so that e^(nΦ)·δE3 and e^(nΦ)·δE4 tend to 0 as n → ∞ exactly when A
satisfies eq:transport at the point. The background is general to the orders stated in `FastJet`. -/
theorem proposition3 {J : FastJet} (hF : Fast J) :
    (∃ a1 b1 : ℝ,
      Tendsto (fun n => lin3 n J.x J.w (bg J (√n)⁻¹) (pert { J with a1 := a1, b1 := b1 } (√n)⁻¹)) atTop (𝓝 0) ∧
      Tendsto (fun n => lin4 n J.x J.w (bg J (√n)⁻¹) (pert { J with a1 := a1, b1 := b1 } (√n)⁻¹)) atTop (𝓝 0))
      ↔ Transport J := by
  have key3 : ∀ J' : FastJet, Tendsto (fun n => lin3 n J'.x J'.w (bg J' (√n)⁻¹) (pert J' (√n)⁻¹)) atTop (𝓝 0) ↔
      T30 J' = 0 ∧ T31 J' = 0 := fun J' => by
    rw [← res3_tendsto_iff J' tendsto_h]
    refine tendsto_congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    rw [Function.comp_apply, res3_sqrt J' hn]
  have key4 : ∀ J' : FastJet, Tendsto (fun n => lin4 n J'.x J'.w (bg J' (√n)⁻¹) (pert J' (√n)⁻¹)) atTop (𝓝 0) ↔
      T40 J' = 0 ∧ T41 J' = 0 := fun J' => by
    rw [← res4_tendsto_iff J' tendsto_h]
    refine tendsto_congr' ?_
    filter_upwards [eventually_gt_atTop 0] with n hn
    rw [Function.comp_apply, res4_sqrt J' hn]
  have lead := (leading_B (A := J.A) (B := J.B) hF.x0 hF.dPhi_mul).2 hF.B
  rw [← solvable_iff hF]
  refine exists_congr fun a1 => exists_congr fun b1 => ?_
  refine (and_congr (key3 { J with a1 := a1, b1 := b1 }) (key4 { J with a1 := a1, b1 := b1 })).trans ?_
  constructor
  · rintro ⟨⟨-, h3⟩, -, h4⟩
    exact ⟨h3, h4⟩
  · rintro ⟨h3, h4⟩
    exact ⟨⟨lead.1, h3⟩, lead.2, h4⟩

end

end DSS.Proposition3
