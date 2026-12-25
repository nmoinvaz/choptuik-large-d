import Mathlib

/-!
# The Gundlach form, fast mode factored out: phase matrix, bands, centre exponents (notes/FACTORED_FORM_S.md; #1130)

The Gundlach form's p and m rows (`hp/src/form_s.rs`, `solver/factored_s/derive_s.py`), with n = D − 2 and ω = 2π/Δ:

  E3 = x (x − c) p_x + ω x p_θ − G p + c p − (n/2) c (p + m),
  E4 = x (x + c) m_x + ω x m_θ + G m − c m + (n/2) c (p + m).

Each identity is stated in jet variables: every partial derivative at the point is an independent real number. G is
a given coefficient here, as in `derive_s.py` check 2 (it is O(1/n) on the states), so the coefficient of n below is
the O(n) part of the rows.

Each identity has a control: a mutated statement shown false at one rational point.
-/

namespace DSS.FactoredGundlach

open Matrix

noncomputable section

/-- The Gundlach form's p row E3 in jets. -/
def rowP (n x ω c G p m px pθ : ℝ) : ℝ :=
  x * (x - c) * px + ω * x * pθ - G * p + c * p - n / 2 * c * (p + m)

/-- The Gundlach form's m row E4 in jets. -/
def rowM (n x ω c G p m mx mθ : ℝ) : ℝ :=
  x * (x + c) * mx + ω * x * mθ + G * m - c * m + n / 2 * c * (p + m)

/-- The phase matrix N(S) = [[s_p − c/2, −c/2], [c/2, s_m + c/2]], s_∓ = x (x ∓ c) S_x + ω x S_θ. -/
def phaseN (x ω c Sx Sθ : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![x * (x - c) * Sx + ω * x * Sθ - c / 2, -(c / 2); c / 2, x * (x + c) * Sx + ω * x * Sθ + c / 2]

/-! ## 4. The phase matrix: leading balance, determinant, roots and vectors -/

/-- **Leading balance.** With (p, m) = E (P, M) and the jets of E = e^{nS}, p_x = E (P_x + n S_x P) and
p_θ = E (P_θ + n S_θ P) (`hasDerivAt_factor`), the rows are E times n N(S)(P, M) plus a part free of n:
the O(n) part of e^{−nS}(E3, E4) is N(S)(P, M) for any n, c, G, ω. Replaces `derive_s.py` check 2's first part. -/
theorem leading_balance (n x ω c G Sx Sθ E P M Px Pθ Mx Mθ : ℝ) :
    rowP n x ω c G (E * P) (E * M) (E * (Px + n * Sx * P)) (E * (Pθ + n * Sθ * P))
        = E * (n * (phaseN x ω c Sx Sθ *ᵥ ![P, M]) 0
          + (x * (x - c) * Px + ω * x * Pθ - G * P + c * P)) ∧
      rowM n x ω c G (E * P) (E * M) (E * (Mx + n * Sx * M)) (E * (Mθ + n * Sθ * M))
        = E * (n * (phaseN x ω c Sx Sθ *ᵥ ![P, M]) 1
          + (x * (x + c) * Mx + ω * x * Mθ + G * M - c * M)) := by
  constructor <;> simp [rowP, rowM, phaseN, mulVec, dotProduct, Fin.sum_univ_two] <;> ring

/-- The jets assumed by `leading_balance`: e^{nS} P has x-derivative e^{nS}(P_x + n S_x P) (likewise in θ). -/
theorem hasDerivAt_factor {S P : ℝ → ℝ} {n x Sx Px : ℝ} (hS : HasDerivAt S Sx x) (hP : HasDerivAt P Px x) :
    HasDerivAt (fun y => Real.exp (n * S y) * P y) (Real.exp (n * S x) * (Px + n * Sx * P x)) x := by
  have h := ((hS.const_mul n).exp).fun_mul hP
  convert h using 1
  ring

/-- **det N** = (x² S_x + ω x S_θ)² − x c S_x (x c S_x + c). Replaces `derive_s.py` check 2's determinant. -/
theorem phaseN_det (x ω c Sx Sθ : ℝ) :
    (phaseN x ω c Sx Sθ).det = (x ^ 2 * Sx + ω * x * Sθ) ^ 2 - x * c * Sx * (x * c * Sx + c) := by
  rw [phaseN, det_fin_two_of]
  ring

/-- **det N for S = S(x)** (S_θ = 0): det N = x S_x (x (x² − c²) S_x − c²). Replaces `derive_s.py` check 3's
factorization. -/
theorem phaseN_det_real (x ω c Sx : ℝ) :
    (phaseN x ω c Sx 0).det = x * Sx * (x * (x ^ 2 - c ^ 2) * Sx - c ^ 2) := by
  rw [phaseN_det]
  ring

/-- **The two roots.** For x ≠ 0 and x² ≠ c², det N(S_x, 0) = 0 exactly when S_x = 0 (slow) or
S_x = c²/(x (x² − c²)) (fast). Replaces `derive_s.py` check 3's roots. -/
theorem phaseN_roots (x ω c Sx : ℝ) (hx : x ≠ 0) (hxc : x ^ 2 ≠ c ^ 2) :
    (phaseN x ω c Sx 0).det = 0 ↔ Sx = 0 ∨ Sx = c ^ 2 / (x * (x ^ 2 - c ^ 2)) := by
  have hd : x * (x ^ 2 - c ^ 2) ≠ 0 := mul_ne_zero hx (sub_ne_zero.mpr hxc)
  rw [phaseN_det_real]
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h1 | h1
    · rcases mul_eq_zero.mp h1 with h2 | h2
      · exact absurd h2 hx
      · exact Or.inl h2
    · right
      rw [eq_div_iff hd]
      linear_combination h1
  · rintro (h | h)
    · rw [h]
      ring
    · rw [h]
      field_simp
      ring

/-- **The slow vector.** At S_x = 0 (and S_θ = 0), for c ≠ 0, N (P, M) = 0 exactly when M = −P (U = p + m = 0). -/
theorem phaseN_slow_null (x ω c P M : ℝ) (hc : c ≠ 0) :
    phaseN x ω c 0 0 *ᵥ ![P, M] = 0 ↔ M = -P := by
  constructor
  · intro h
    have h0 := congrFun h 0
    simp [phaseN, mulVec, dotProduct, Fin.sum_univ_two] at h0
    have : c * (P + M) = 0 := by linear_combination -2 * h0
    rcases mul_eq_zero.mp this with h' | h'
    · exact absurd h' hc
    · linarith
  · intro h
    subst h
    ext i
    fin_cases i <;> simp [phaseN, mulVec, dotProduct, Fin.sum_univ_two]

/-- **The fast vector.** At the fast root S_x = c²/(x (x² − c²)) (and S_θ = 0), for x ≠ 0, x² ≠ c², c ≠ 0,
N (P, M) = 0 exactly when M = (c − x)/(c + x) P (U = c V). Replaces `derive_s.py` check 3's vectors. -/
theorem phaseN_fast_null (x ω c P M : ℝ) (hx : x ≠ 0) (hxc : x ^ 2 ≠ c ^ 2) (hc : c ≠ 0) :
    phaseN x ω c (c ^ 2 / (x * (x ^ 2 - c ^ 2))) 0 *ᵥ ![P, M] = 0 ↔ M = (c - x) / (c + x) * P := by
  have hm : x - c ≠ 0 := fun h => hxc (by rw [sub_eq_zero.mp h])
  have hp : c + x ≠ 0 := fun h => hxc (by rw [eq_neg_of_add_eq_zero_right h]; ring)
  have hp' : x + c ≠ 0 := by rwa [add_comm]
  have hd : x ^ 2 - c ^ 2 ≠ 0 := sub_ne_zero.mpr hxc
  have row0 : (phaseN x ω c (c ^ 2 / (x * (x ^ 2 - c ^ 2))) 0 *ᵥ ![P, M]) 0
      = c / 2 * ((c - x) / (c + x) * P - M) := by
    simp [phaseN, mulVec, dotProduct, Fin.sum_univ_two]
    field_simp
    ring
  constructor
  · intro h
    have h0 := congrFun h 0
    rw [row0] at h0
    rcases mul_eq_zero.mp h0 with h' | h'
    · exact absurd (by linarith : c = 0) hc
    · linarith
  · intro h
    subst h
    ext i
    fin_cases i
    · simp only [Fin.zero_eta]
      rw [row0]
      simp
    · simp [phaseN, mulVec, dotProduct, Fin.sum_univ_two]
      field_simp
      ring

/-! ## 5. The bands at c = 1: det N(j S0') = j (j − 1)/(x² − 1) -/

/-- S0' = 1/(x (x² − 1)), the fast root at c = 1 (`DSS.MobiusForm.hasDerivAt_S0` proves it is S0's derivative). -/
def S0d (x : ℝ) : ℝ := 1 / (x * (x ^ 2 - 1))

/-- **Band determinants.** At c = 1, S_θ = 0 and S_x = j S0', det N = j (j − 1)/(x² − 1) for any real j. Applied
to the order-j term E^j F_j of the trans-series (E^j = e^{n j S0}, so `leading_balance` with S_x = j S0'), this is
the O(n) block of (p_j, m_j). Replaces `derive_s.py` check 8's determinant. -/
theorem band_det (x ω j : ℝ) (hx : x ≠ 0) (hx1 : x ^ 2 ≠ 1) :
    (phaseN x ω 1 (j * S0d x) 0).det = j * (j - 1) / (x ^ 2 - 1) := by
  have hd : x ^ 2 - 1 ≠ 0 := sub_ne_zero.mpr hx1
  rw [phaseN_det_real, S0d]
  field_simp

/-- The band determinant vanishes only for j = 0 (slow) and j = 1 (fast), so F_j, j ≥ 2, are slaved
algebraically. -/
theorem band_singular (x ω j : ℝ) (hx : x ≠ 0) (hx1 : x ^ 2 ≠ 1) :
    (phaseN x ω 1 (j * S0d x) 0).det = 0 ↔ j = 0 ∨ j = 1 := by
  have hd : x ^ 2 - 1 ≠ 0 := sub_ne_zero.mpr hx1
  rw [band_det x ω j hx hx1, div_eq_zero_iff, or_iff_left hd, mul_eq_zero, sub_eq_zero]

/-- At j = 1 the band's null vector is the fast vector (1, (1 − x)/(1 + x)). Replaces `derive_s.py` check 8's
vector. -/
theorem band_fast_null (x ω : ℝ) (hx : x ≠ 0) (hx1 : x ^ 2 ≠ 1) :
    phaseN x ω 1 (1 * S0d x) 0 *ᵥ ![1, (1 - x) / (1 + x)] = 0 := by
  have h := (phaseN_fast_null x ω 1 1 ((1 - x) / (1 + x)) hx (by rwa [one_pow]) one_ne_zero).mpr
    (by ring)
  rw [one_mul, S0d]
  simpa using h

/-! ## 6. The centre in the G frame: exponents 1 and 1 + n -/

/-- G0 = (n − 1) c0 (1/B0 − 1). -/
def g0 (n c0 B0 : ℝ) : ℝ := (n - 1) * c0 * (1 / B0 - 1)

/-- The linearization of G: dG = (n − 1)(c1 (1/B0 − 1) − c0 B1/B0²) (checked inside `hasDerivAt_rowGp`). -/
def dg (n c0 B0 c1 B1 : ℝ) : ℝ := (n - 1) * (c1 * (1 / B0 - 1) - c0 * B1 / B0 ^ 2)

/-- The G-frame p row of F1 (`derive_s.py` G13, λ = n/(x (x² − 1))); `hasDerivAt_rowGp` proves it is the Gundlach
form's p row linearized. -/
def rowGp (n x ω c0 B0 p0 m0 p0x c1 B1 p1 m1 p1x p1θ : ℝ) : ℝ :=
  x * (x - c0) * (p1x + n / (x * (x ^ 2 - 1)) * p1) - x * c1 * p0x + ω * x * p1θ - dg n c0 B0 c1 B1 * p0
    - g0 n c0 B0 * p1 + c1 * p0 + c0 * p1 - n / 2 * (c1 * (p0 + m0) + c0 * (p1 + m1))

/-- The G-frame m row of F1 (`derive_s.py` G13); `hasDerivAt_rowGm` proves it is the Gundlach form's m row linearized.
-/
def rowGm (n x ω c0 B0 p0 m0 m0x c1 B1 p1 m1 m1x m1θ : ℝ) : ℝ :=
  x * (x + c0) * (m1x + n / (x * (x ^ 2 - 1)) * m1) + x * c1 * m0x + ω * x * m1θ + dg n c0 B0 c1 B1 * m0
    + g0 n c0 B0 * m1 - c1 * m0 - c0 * m1 + n / 2 * (c1 * (p0 + m0) + c0 * (p1 + m1))

/-- The indicial matrix μ(s) = c_z [[1 − s + n/2, −n/2], [n/2, s − 1 − n/2]]. -/
def muC (cz n s : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![cz * (1 - s + n / 2), -(cz * (n / 2)); cz * (n / 2), cz * (s - 1 - n / 2)]

/-- **Centre rows.** At the centre background F0 = (p, m, c, B) = (p_z x, −p_z x, c_z, 1) (so G0 = 0), with
F1 = X (P, M, C, B̃) and X = x^s, so that x p1_x = s X P, x m1_x = s X M, p1_θ = X P_θ, m1_θ = X M_θ, the G-frame
rows are X times μ(s)(P, M) plus x times a remainder that is finite at x = 0 (its only denominator is x² − 1):
C drops out, and B̃ enters only at order x. So μ(s) is the indicial matrix. Replaces `derive_s.py` check 14's
limit x → 0 of the rows over x^s (there with P_θ = M_θ = 0). -/
theorem centre_rows (n x ω cz pz s X P M C Bt Pθ Mθ p1x m1x : ℝ) (hx : x ≠ 0) (hx1 : x ^ 2 ≠ 1)
    (hpx : x * p1x = s * X * P) (hmx : x * m1x = s * X * M) :
    rowGp n x ω cz 1 (pz * x) (-(pz * x)) pz (X * C) (X * Bt) (X * P) (X * M) p1x (X * Pθ)
        = X * ((muC cz n s *ᵥ ![P, M]) 0 + x * ((s + n / (x ^ 2 - 1)) * P - cz * n * x * P / (x ^ 2 - 1)
          + ω * Pθ + (n - 1) * cz * pz * Bt)) ∧
      rowGm n x ω cz 1 (pz * x) (-(pz * x)) (-pz) (X * C) (X * Bt) (X * P) (X * M) m1x (X * Mθ)
        = X * ((muC cz n s *ᵥ ![P, M]) 1 + x * ((s + n / (x ^ 2 - 1)) * M + cz * n * x * M / (x ^ 2 - 1)
          + ω * Mθ + (n - 1) * cz * pz * Bt)) := by
  have hd : x ^ 2 - 1 ≠ 0 := sub_ne_zero.mpr hx1
  have ep : p1x = s * X * P / x := by rw [eq_div_iff hx, mul_comm]; exact hpx
  have em : m1x = s * X * M / x := by rw [eq_div_iff hx, mul_comm]; exact hmx
  subst ep em
  constructor <;> simp [rowGp, rowGm, dg, g0, muC, mulVec, dotProduct, Fin.sum_univ_two] <;> field_simp <;> ring

/-- **The G frame is the Gundlach form linearized.** Along F0 + ε E F1, where the fast factor E has x-derivative E λ
with λ = n S0' (`DSS.MobiusForm.hasDerivAt_E`), and G = g0(c, B), the ε-derivative at 0 of the Gundlach form's p row
is E times `rowGp`. The perturbation of p_x is (E p1)_x = E_x p1 + E p1_x; B0 ≠ 0. Replaces the p row of `derive_s.py`
check 13. -/
theorem hasDerivAt_rowGp (n x ω c0 B0 p0 m0 p0x p0θ c1 B1 p1 m1 p1x p1θ E Ex : ℝ) (hB : B0 ≠ 0)
    (hEx : Ex = E * (n * S0d x)) :
    HasDerivAt (fun ε => rowP n x ω (c0 + ε * (E * c1)) (g0 n (c0 + ε * (E * c1)) (B0 + ε * (E * B1)))
        (p0 + ε * (E * p1)) (m0 + ε * (E * m1)) (p0x + ε * (Ex * p1 + E * p1x)) (p0θ + ε * (E * p1θ)))
      (E * rowGp n x ω c0 B0 p0 m0 p0x c1 B1 p1 m1 p1x p1θ) 0 := by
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

/-- **The G frame, m row**: as `hasDerivAt_rowGp`, the ε-derivative at 0 of the Gundlach form's m row is E times
`rowGm`. Replaces the m row of `derive_s.py` check 13. -/
theorem hasDerivAt_rowGm (n x ω c0 B0 p0 m0 m0x m0θ c1 B1 p1 m1 m1x m1θ E Ex : ℝ) (hB : B0 ≠ 0)
    (hEx : Ex = E * (n * S0d x)) :
    HasDerivAt (fun ε => rowM n x ω (c0 + ε * (E * c1)) (g0 n (c0 + ε * (E * c1)) (B0 + ε * (E * B1)))
        (p0 + ε * (E * p1)) (m0 + ε * (E * m1)) (m0x + ε * (Ex * m1 + E * m1x)) (m0θ + ε * (E * m1θ)))
      (E * rowGm n x ω c0 B0 p0 m0 m0x c1 B1 p1 m1 m1x m1θ) 0 := by
  have lin : ∀ u v : ℝ, HasDerivAt (fun ε : ℝ => u + ε * v) v 0 := fun u v => by
    simpa using ((hasDerivAt_id' (0 : ℝ)).mul_const v).const_add u
  have hc := lin c0 (E * c1)
  have hm := lin m0 (E * m1)
  have hinv := (hasDerivAt_const (0 : ℝ) (1 : ℝ)).fun_div (lin B0 (E * B1)) (by simpa using hB)
  have hg := (hc.const_mul (n - 1)).fun_mul (hinv.sub_const 1)
  have h := (((((hc.const_add x).const_mul x).fun_mul (lin m0x (Ex * m1 + E * m1x))).fun_add
    ((lin m0θ (E * m1θ)).const_mul (ω * x))).fun_add (hg.fun_mul hm)).fun_sub (hc.fun_mul hm) |>.fun_add
    ((hc.const_mul (n / 2)).fun_mul ((lin p0 (E * p1)).fun_add hm))
  convert h using 1
  · rfl
  subst hEx
  have hl : n / (x * (x ^ 2 - 1)) = n * S0d x := by unfold S0d; ring
  unfold rowGm dg g0
  rw [hl]
  simp only [zero_mul, add_zero]
  field_simp
  ring

/-- The jets assumed by `centre_rows`: for x > 0, p1 = x^s P (P constant) has p1_x = s x^s P/x, so
x p1_x = s X P with X = x^s. -/
theorem centre_jet {x : ℝ} (hx : 0 < x) (s P : ℝ) :
    HasDerivAt (fun y => y ^ s * P) (s * x ^ s * P / x) x := by
  have h := (Real.hasDerivAt_rpow_const (p := s) (Or.inl hx.ne')).mul_const P
  convert h using 1
  rw [Real.rpow_sub_one hx.ne']
  ring

/-- det μ(s) = −c_z² (s − 1)(s − 1 − n). -/
theorem muC_det (cz n s : ℝ) : (muC cz n s).det = -cz ^ 2 * (s - 1) * (s - 1 - n) := by
  rw [muC, det_fin_two_of]
  ring

/-- **Centre exponents.** For c_z ≠ 0 the indicial matrix is singular exactly at s = 1 and s = 1 + n. Replaces
`derive_s.py` check 14's exponent set. -/
theorem centre_exponents (cz n s : ℝ) (hc : cz ≠ 0) : (muC cz n s).det = 0 ↔ s = 1 ∨ s = 1 + n := by
  rw [muC_det]
  have hc2 : -cz ^ 2 ≠ 0 := neg_ne_zero.mpr (pow_ne_zero 2 hc)
  constructor
  · intro h
    rcases mul_eq_zero.mp h with h1 | h1
    · rcases mul_eq_zero.mp h1 with h2 | h2
      · exact absurd h2 hc2
      · left; linarith
    · right; linarith
  · rintro (h | h) <;> rw [h] <;> ring

/-- **Exponent 1 has the vector (1, 1)** (the fast mode, Y ~ x^{1−n}): for c_z ≠ 0, n ≠ 0, μ(1)(P, M) = 0 exactly
when M = P. -/
theorem centre_vector_one (cz n P M : ℝ) (hc : cz ≠ 0) (hn : n ≠ 0) : muC cz n 1 *ᵥ ![P, M] = 0 ↔ M = P := by
  constructor
  · intro h
    have h0 := congrFun h 0
    simp [muC, mulVec, dotProduct, Fin.sum_univ_two] at h0
    have : cz * n * (P - M) = 0 := by linear_combination 2 * h0
    rcases mul_eq_zero.mp this with h' | h'
    · rcases mul_eq_zero.mp h' with h'' | h''
      · exact absurd h'' hc
      · exact absurd h'' hn
    · linarith
  · intro h
    subst h
    ext i
    fin_cases i <;> simp [muC, mulVec, dotProduct, Fin.sum_univ_two]

/-- **Exponent 1 + n has the vector (1, −1)** (the slow regular mode, Y ~ x): for c_z ≠ 0, n ≠ 0,
μ(1 + n)(P, M) = 0 exactly when M = −P. -/
theorem centre_vector_two (cz n P M : ℝ) (hc : cz ≠ 0) (hn : n ≠ 0) :
    muC cz n (1 + n) *ᵥ ![P, M] = 0 ↔ M = -P := by
  constructor
  · intro h
    have h0 := congrFun h 0
    simp [muC, mulVec, dotProduct, Fin.sum_univ_two] at h0
    have : cz * n * (P + M) = 0 := by linear_combination -2 * h0
    rcases mul_eq_zero.mp this with h' | h'
    · rcases mul_eq_zero.mp h' with h'' | h''
      · exact absurd h'' hc
      · exact absurd h'' hn
    · linarith
  · intro h
    subst h
    ext i
    fin_cases i <;> simp [muC, mulVec, dotProduct, Fin.sum_univ_two] <;> ring

/-! ## Controls: each mutated statement is false at one rational point -/

/-- Control of `leading_balance` (`derive_s.py --mutate=2`, the half dropped): with c in place of c/2 in N's first
row the balance fails (E3 = 1/2, mutated right-hand side 0, at n = x = c = E = P = 1). -/
theorem leading_balance_control :
    ¬ ∀ n x ω c G Sx Sθ E P M Px Pθ : ℝ,
      rowP n x ω c G (E * P) (E * M) (E * (Px + n * Sx * P)) (E * (Pθ + n * Sθ * P))
        = E * (n * ((x * (x - c) * Sx + ω * x * Sθ - c) * P - c * M)
          + (x * (x - c) * Px + ω * x * Pθ - G * P + c * P)) := by
  intro h
  have := h 1 1 0 1 0 0 0 1 1 0 0 0
  norm_num [rowP] at this

/-- Control of `phaseN_det`: with the sign of the cross term flipped the formula fails (det N = −1, mutated formula 3,
at x = c = S_x = 1, ω = S_θ = 0). -/
theorem phaseN_det_control :
    ¬ ∀ x ω c Sx Sθ : ℝ,
      (phaseN x ω c Sx Sθ).det = (x ^ 2 * Sx + ω * x * Sθ) ^ 2 + x * c * Sx * (x * c * Sx + c) := by
  intro h
  have := h 1 0 1 1 0
  rw [phaseN_det] at this
  norm_num at this

/-- Control of `phaseN_roots` (`derive_s.py --mutate=3`): the mutated fast root c²/(x (x² + c²)) is not a root
(det N = −1/50 at x = 1, c = 1/2). -/
theorem phaseN_roots_control :
    ¬ ∀ x ω c : ℝ, x ≠ 0 → x ^ 2 ≠ c ^ 2 → (phaseN x ω c (c ^ 2 / (x * (x ^ 2 + c ^ 2))) 0).det = 0 := by
  intro h
  have := h 1 0 (1 / 2) (by norm_num) (by norm_num)
  rw [phaseN_det_real] at this
  norm_num at this

/-- Control of `phaseN_fast_null`: the mutated vector (1, (c + x)/(c − x)) is not annihilated (first component 2/3
at x = 1, c = 1/2). -/
theorem phaseN_fast_null_control :
    ¬ ∀ x ω c : ℝ, x ≠ 0 → x ^ 2 ≠ c ^ 2 → c ≠ 0 →
      phaseN x ω c (c ^ 2 / (x * (x ^ 2 - c ^ 2))) 0 *ᵥ ![1, (c + x) / (c - x)] = 0 := by
  intro h
  have := congrFun (h 1 0 (1 / 2) (by norm_num) (by norm_num) (by norm_num)) 0
  norm_num [phaseN, mulVec, dotProduct, Fin.sum_univ_two] at this

/-- Control of `band_det` (`derive_s.py --mutate=8`): with S0' = 1/(x (x² + 1)) the determinant at j = 1 is
−2/25, not 0 (x = 2). -/
theorem band_det_control :
    ¬ ∀ x ω j : ℝ, x ≠ 0 → x ^ 2 ≠ 1 →
      (phaseN x ω 1 (j * (1 / (x * (x ^ 2 + 1)))) 0).det = j * (j - 1) / (x ^ 2 - 1) := by
  intro h
  have := h 2 0 1 (by norm_num) (by norm_num)
  rw [phaseN_det_real] at this
  norm_num at this

/-- Control of `centre_rows` (`derive_s.py --mutate=14`): with x p1_x = (s + 1) X P the p row is 5/6, not 4/3
(n = 2, x = 1/2, ω = c_z = X = P = 1, all else 0). -/
theorem centre_rows_control :
    ¬ ∀ n x ω cz pz s X P M C Bt Pθ p1x : ℝ, x ≠ 0 → x ^ 2 ≠ 1 → x * p1x = (s + 1) * X * P →
      rowGp n x ω cz 1 (pz * x) (-(pz * x)) pz (X * C) (X * Bt) (X * P) (X * M) p1x (X * Pθ)
        = X * ((muC cz n s *ᵥ ![P, M]) 0 + x * ((s + n / (x ^ 2 - 1)) * P - cz * n * x * P / (x ^ 2 - 1)
          + ω * Pθ + (n - 1) * cz * pz * Bt)) := by
  intro h
  have := h 2 (1 / 2) 1 1 0 0 1 1 0 0 0 0 2 (by norm_num) (by norm_num) (by norm_num)
  norm_num [rowGp, dg, g0, muC, mulVec, dotProduct, Fin.sum_univ_two] at this

/-- Control of `centre_exponents`: the exponent set {1, 1 − n} (the unfactored frame's) is wrong in the G frame
(at c_z = n = 1, s = 0 = 1 − n, det μ = −2). -/
theorem centre_exponents_control :
    ¬ ∀ cz n s : ℝ, cz ≠ 0 → ((muC cz n s).det = 0 ↔ s = 1 ∨ s = 1 - n) := by
  intro h
  have := h 1 1 0 one_ne_zero
  rw [muC_det] at this
  norm_num at this

/-- Control of `centre_vector_one`: the vector (1, −1) is not annihilated by μ(1) (c_z = n = 1). -/
theorem centre_vector_one_control :
    ¬ ∀ cz n : ℝ, cz ≠ 0 → n ≠ 0 → muC cz n 1 *ᵥ ![1, -1] = 0 := by
  intro h
  have := congrFun (h 1 1 one_ne_zero one_ne_zero) 0
  norm_num [muC, mulVec, dotProduct, Fin.sum_univ_two] at this

/-- Control of `hasDerivAt_factor`: without the factor n the jet is wrong for S(y) = y, P = 1, n = 2 at x = 0
(1 against 2). -/
theorem hasDerivAt_factor_control :
    ¬ ∀ (S P : ℝ → ℝ) (n x Sx Px : ℝ), HasDerivAt S Sx x → HasDerivAt P Px x →
      HasDerivAt (fun y => Real.exp (n * S y) * P y) (Real.exp (n * S x) * (Px + Sx * P x)) x := by
  intro h
  have := (h (fun y => y) (fun _ => 1) 2 0 1 0 (hasDerivAt_id' _) (hasDerivAt_const _ _)).unique
    (hasDerivAt_factor (S := fun y => y) (P := fun _ => 1) (n := 2) (hasDerivAt_id' (0 : ℝ))
      (hasDerivAt_const (0 : ℝ) (1 : ℝ)))
  norm_num at this

/-- Control of `hasDerivAt_rowGp` (`derive_s.py --mutate=13`): with −λ in place of λ the derivative is wrong at
n = 1, x = 2, c0 = 0, B0 = 1, p1 = E = 1, all else 0 (the two differ by 2 x² λ = 4/3). -/
theorem hasDerivAt_rowGp_control :
    ¬ ∀ n x ω c0 B0 p0 m0 p0x p0θ c1 B1 p1 m1 p1x p1θ E Ex : ℝ, B0 ≠ 0 → Ex = E * (n * S0d x) →
      HasDerivAt (fun ε => rowP n x ω (c0 + ε * (E * c1)) (g0 n (c0 + ε * (E * c1)) (B0 + ε * (E * B1)))
          (p0 + ε * (E * p1)) (m0 + ε * (E * m1)) (p0x + ε * (Ex * p1 + E * p1x)) (p0θ + ε * (E * p1θ)))
        (E * (rowGp n x ω c0 B0 p0 m0 p0x c1 B1 p1 m1 p1x p1θ
          - 2 * x * (x - c0) * (n / (x * (x ^ 2 - 1))) * p1)) 0 := by
  intro h
  have hE : (1 / 6 : ℝ) = 1 * (1 * S0d 2) := by norm_num [S0d]
  have h1 := h 1 2 0 0 1 0 0 0 0 0 0 1 0 0 0 1 (1 / 6) one_ne_zero hE
  have := h1.unique (hasDerivAt_rowGp 1 2 0 0 1 0 0 0 0 0 0 1 0 0 0 1 (1 / 6) one_ne_zero hE)
  norm_num at this

/-- Control of `hasDerivAt_rowGm` (`derive_s.py --mutate=13`): with −λ in place of λ the derivative is wrong at
n = 1, x = 2, c0 = 0, B0 = 1, m1 = E = 1, all else 0. -/
theorem hasDerivAt_rowGm_control :
    ¬ ∀ n x ω c0 B0 p0 m0 m0x m0θ c1 B1 p1 m1 m1x m1θ E Ex : ℝ, B0 ≠ 0 → Ex = E * (n * S0d x) →
      HasDerivAt (fun ε => rowM n x ω (c0 + ε * (E * c1)) (g0 n (c0 + ε * (E * c1)) (B0 + ε * (E * B1)))
          (p0 + ε * (E * p1)) (m0 + ε * (E * m1)) (m0x + ε * (Ex * m1 + E * m1x)) (m0θ + ε * (E * m1θ)))
        (E * (rowGm n x ω c0 B0 p0 m0 m0x c1 B1 p1 m1 m1x m1θ
          - 2 * x * (x + c0) * (n / (x * (x ^ 2 - 1))) * m1)) 0 := by
  intro h
  have hE : (1 / 6 : ℝ) = 1 * (1 * S0d 2) := by norm_num [S0d]
  have h1 := h 1 2 0 0 1 0 0 0 0 0 0 0 1 0 0 1 (1 / 6) one_ne_zero hE
  have := h1.unique (hasDerivAt_rowGm 1 2 0 0 1 0 0 0 0 0 0 0 1 0 0 1 (1 / 6) one_ne_zero hE)
  norm_num at this

/-- Control of `centre_jet`: (s + 1) x^s P/x is not the derivative of x^s P (x = s = P = 1: 2 against 1). -/
theorem centre_jet_control :
    ¬ ∀ x s P : ℝ, 0 < x → HasDerivAt (fun y => y ^ s * P) ((s + 1) * x ^ s * P / x) x := by
  intro h
  have := (h 1 1 1 one_pos).unique (centre_jet one_pos 1 1)
  norm_num at this

end

end DSS.FactoredGundlach
