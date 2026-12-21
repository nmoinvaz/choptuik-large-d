import Mathlib
import DSS.CentreSeries

/-!
# The formal centre solution exists and is unique given the datum a (proof/B3_borel.md §2.3, Lemma B3.3; notes/NEG_N.md
§1; proof/FORMAL.md row 43; #1316)

E1–E4 are `DSS.CentreSeries.Sol` (formal power series over a field K of characteristic 0). `CentreSeries.lean` proves that
a solution with b₀ = c₀ = 1 has coefficients in the ℚ-algebra `S n a j`; here the solution is built.

For n with n + k ≠ 0 for every k ≥ 1 and any a ∈ K, `bS n a`, `cS n a`, `pS n a`, `mS n a` are the series whose
coefficients are given by the recursion of the note: orders 0 and 1 are b₀ = c₀ = 1, b₁ = c₁ = 0, p₀ = m₀ = 0, p₁ = a,
m₁ = −a, and at order k + 2 the coefficient of E2 gives (n + (k + 1)) b = Zb, the coefficient of E1 gives (k + 2) c =
(n − 1)(b + ...), and E3, E4 give the 2 × 2 system of `CentreGauge.centreMat n (k + 2)`, solved by the formula of
`solve2` with the determinant −(k + 1)(n + k + 1). The right-hand sides use only coefficients below order k + 2
(`bval_congr` and the other `*_congr`), so the recursion is a definition by stages (`st`: the polynomial truncations).

* `sol_coeff_iff`: at order k + 2 the four coefficient equations of E1–E4 hold exactly when the four coefficients equal
  `bval`, `cval`, `pval`, `mval`. This is `step`'s computation as an equivalence.
* `centre_sol`: the built series solve E1–E4 (`Sol`), with b₀ = c₀ = 1 and p₁ = a. It needs only n + k ≠ 0, k ≥ 1.
* `centre_unique`: for n ≠ 0, 1 every solution with b₀ = c₀ = 1 and p₁ = a is the built one.
* `centre_coeff_mem`: the built series' coefficients of order j lie in `S n a j`, with no solution assumed.

Each theorem that is not a control has a mutation in `review/MustFail1316.lean`.
-/

open PowerSeries Finset
open scoped PowerSeries

namespace DSS.CentreSeries

noncomputable section

variable {K : Type*} [Field K] [CharZero K]

/-! ### Agreement below an order -/

/-- The coefficients of f and g agree below order j. -/
def Agree (j : ℕ) (f g : K⟦X⟧) : Prop := ∀ i < j, coeff i f = coeff i g

omit [CharZero K] in
theorem Agree.refl {j : ℕ} (f : K⟦X⟧) : Agree j f f := fun _ _ => rfl

omit [CharZero K] in
theorem Agree.add {j : ℕ} {f f' g g' : K⟦X⟧} (hf : Agree j f f') (hg : Agree j g g') : Agree j (f + g) (f' + g') :=
  fun i hi => by rw [map_add, map_add, hf i hi, hg i hi]

omit [CharZero K] in
theorem Agree.sub {j : ℕ} {f f' g g' : K⟦X⟧} (hf : Agree j f f') (hg : Agree j g g') : Agree j (f - g) (f' - g') :=
  fun i hi => by rw [map_sub, map_sub, hf i hi, hg i hi]

omit [CharZero K] in
theorem Agree.mul {j : ℕ} {f f' g g' : K⟦X⟧} (hf : Agree j f f') (hg : Agree j g g') : Agree j (f * g) (f' * g') := by
  intro i hi
  rw [coeff_mul, coeff_mul]
  refine sum_congr rfl fun q hq => ?_
  have := mem_antidiagonal.mp hq
  rw [hf _ (by omega), hg _ (by omega)]

omit [CharZero K] in
theorem Agree.C_mul {j : ℕ} (x : K) {f f' : K⟦X⟧} (hf : Agree j f f') : Agree j (C x * f) (C x * f') :=
  fun i hi => by rw [coeff_C_mul, coeff_C_mul, hf i hi]

omit [CharZero K] in
theorem Agree.sq {j : ℕ} {f f' : K⟦X⟧} (hf : Agree j f f') : Agree j (f ^ 2) (f' ^ 2) := by
  rw [pow_two, pow_two]; exact hf.mul hf

omit [CharZero K] in
theorem mid_congr {k : ℕ} {f f' g g' : K⟦X⟧} (hf : Agree (k + 2) f f') (hg : Agree (k + 2) g g') :
    mid k f g = mid k f' g' := by
  refine sum_congr rfl fun q hq => ?_
  have := mem_antidiagonal.mp hq
  rw [hf _ (by omega), hg _ (by omega)]

omit [CharZero K] in
theorem sumd_congr {k : ℕ} {c c' f f' : K⟦X⟧} (hc : Agree (k + 2) c c') (hf : Agree (k + 2) f f') :
    sumd k c f = sumd k c' f' := by
  refine sum_congr rfl fun q hq => ?_
  have := mem_antidiagonal.mp hq
  rw [hc _ (by omega), hf _ (by omega)]

/-! ### The coefficient formulas at order k + 2 -/

/-- The right-hand side of the coefficient of E2 at order k + 2: (n + (k + 1)) b_{k+2} = Zb. -/
def Zb (n : K) (k : ℕ) (b p m : K⟦X⟧) : K :=
  mid k p p + mid k m m + mid k b (p ^ 2 + m ^ 2) - (n - 1) * mid k b (b - 1)

/-- b at order k + 2. -/
def bval (n : K) (k : ℕ) (b p m : K⟦X⟧) : K := (n + ((k : K) + 1))⁻¹ * Zb n k b p m

/-- c at order k + 2. -/
def cval (n : K) (k : ℕ) (b c p m : K⟦X⟧) : K :=
  ((k : K) + 2)⁻¹ * ((n - 1) * (bval n k b p m + mid k c (b - 1)))

/-- The right-hand side of the coefficient of E3 at order k + 2. -/
def R3 (n : K) (k : ℕ) (b c p m : K⟦X⟧) : K :=
  mid k (Gs n b c) p - mid k c p + n / 2 * mid k c (p + m) - coeff (k + 1) p * ((k : K) + 1) + sumd k c p

/-- The right-hand side of the coefficient of E4 at order k + 2. -/
def R4 (n : K) (k : ℕ) (b c p m : K⟦X⟧) : K :=
  -mid k (Gs n b c) m + mid k c m - n / 2 * mid k c (p + m) - coeff (k + 1) m * ((k : K) + 1) - sumd k c m

/-- The entries of the 2 × 2 matrix of `CentreGauge.centreMat n (k + 2)`. -/
def mA (n : K) (k : ℕ) : K := 1 - ((k : K) + 2) - n / 2
def mB (n : K) : K := -(n / 2)
def mC (n : K) : K := n / 2
def mD (n : K) (k : ℕ) : K := ((k : K) + 2) - 1 + n / 2

/-- Its determinant, −(j − 1)(j − 1 + n) at j = k + 2. -/
def dt (n : K) (k : ℕ) : K := mA n k * mD n k - mB n * mC n

theorem dt_eq (n : K) (k : ℕ) : dt n k = -(((k : K) + 1) * (n + ((k : K) + 1))) := by
  unfold dt mA mB mC mD; ring

theorem dt_ne {n : K} {k : ℕ} (hk : n + ((k : K) + 1) ≠ 0) : dt n k ≠ 0 := by
  have h1 : ((k : K) + 1) ≠ 0 := by
    have : ((k + 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    simpa using this
  rw [dt_eq]; exact neg_ne_zero.mpr (mul_ne_zero h1 hk)

/-- p at order k + 2. -/
def pval (n : K) (k : ℕ) (b c p m : K⟦X⟧) : K :=
  (mD n k * R3 n k b c p m - mB n * R4 n k b c p m) * (dt n k)⁻¹

/-- m at order k + 2. -/
def mval (n : K) (k : ℕ) (b c p m : K⟦X⟧) : K :=
  (mA n k * R4 n k b c p m - mC n * R3 n k b c p m) * (dt n k)⁻¹

omit [CharZero K] in
theorem Gs_congr {j : ℕ} (n : K) {b b' c c' : K⟦X⟧} (hb : Agree j b b') (hc : Agree j c c') :
    Agree j (Gs n b c) (Gs n b' c') :=
  Agree.C_mul _ (hc.mul (hb.sub (Agree.refl 1)))

omit [CharZero K] in
theorem Zb_congr {k : ℕ} (n : K) {b b' p p' m m' : K⟦X⟧} (hb : Agree (k + 2) b b') (hp : Agree (k + 2) p p')
    (hm : Agree (k + 2) m m') : Zb n k b p m = Zb n k b' p' m' := by
  have h1 : Agree (k + 2) (p ^ 2 + m ^ 2) (p' ^ 2 + m' ^ 2) := hp.sq.add hm.sq
  have h2 : Agree (k + 2) (b - 1) (b' - 1) := hb.sub (Agree.refl 1)
  unfold Zb
  rw [mid_congr hp hp, mid_congr hm hm, mid_congr hb h1, mid_congr hb h2]

omit [CharZero K] in
theorem bval_congr {k : ℕ} (n : K) {b b' p p' m m' : K⟦X⟧} (hb : Agree (k + 2) b b') (hp : Agree (k + 2) p p')
    (hm : Agree (k + 2) m m') : bval n k b p m = bval n k b' p' m' := by
  unfold bval; rw [Zb_congr n hb hp hm]

omit [CharZero K] in
theorem cval_congr {k : ℕ} (n : K) {b b' c c' p p' m m' : K⟦X⟧} (hb : Agree (k + 2) b b')
    (hc : Agree (k + 2) c c') (hp : Agree (k + 2) p p') (hm : Agree (k + 2) m m') :
    cval n k b c p m = cval n k b' c' p' m' := by
  unfold cval
  rw [bval_congr n hb hp hm, mid_congr hc (hb.sub (Agree.refl 1))]

omit [CharZero K] in
theorem R3_congr {k : ℕ} (n : K) {b b' c c' p p' m m' : K⟦X⟧} (hb : Agree (k + 2) b b')
    (hc : Agree (k + 2) c c') (hp : Agree (k + 2) p p') (hm : Agree (k + 2) m m') :
    R3 n k b c p m = R3 n k b' c' p' m' := by
  unfold R3
  rw [mid_congr (Gs_congr n hb hc) hp, mid_congr hc hp, mid_congr hc (hp.add hm), hp (k + 1) (by omega),
    sumd_congr hc hp]

omit [CharZero K] in
theorem R4_congr {k : ℕ} (n : K) {b b' c c' p p' m m' : K⟦X⟧} (hb : Agree (k + 2) b b')
    (hc : Agree (k + 2) c c') (hp : Agree (k + 2) p p') (hm : Agree (k + 2) m m') :
    R4 n k b c p m = R4 n k b' c' p' m' := by
  unfold R4
  rw [mid_congr (Gs_congr n hb hc) hm, mid_congr hc hm, mid_congr hc (hp.add hm), hm (k + 1) (by omega),
    sumd_congr hc hm]

omit [CharZero K] in
theorem pval_congr {k : ℕ} (n : K) {b b' c c' p p' m m' : K⟦X⟧} (hb : Agree (k + 2) b b')
    (hc : Agree (k + 2) c c') (hp : Agree (k + 2) p p') (hm : Agree (k + 2) m m') :
    pval n k b c p m = pval n k b' c' p' m' := by
  unfold pval; rw [R3_congr n hb hc hp hm, R4_congr n hb hc hp hm]

omit [CharZero K] in
theorem mval_congr {k : ℕ} (n : K) {b b' c c' p p' m m' : K⟦X⟧} (hb : Agree (k + 2) b b')
    (hc : Agree (k + 2) c c') (hp : Agree (k + 2) p p') (hm : Agree (k + 2) m m') :
    mval n k b c p m = mval n k b' c' p' m' := by
  unfold mval; rw [R3_congr n hb hc hp hm, R4_congr n hb hc hp hm]

/-! ### The coefficient equations of E1–E4 at order k + 2 -/

section Coef

variable {n : K} {k : ℕ} {b c p m : K⟦X⟧}

theorem hk1_ne (k : ℕ) : ((k : K) + 1) ≠ 0 := by
  have : ((k + 1 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  simpa using this

theorem hk2_ne (k : ℕ) : ((k : K) + 2) ≠ 0 := by
  have : ((k + 2 : ℕ) : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  simpa using this

omit [CharZero K] in
/-- E2 at order k + 2 (for b₀ = 1, p₀ = m₀ = 0). -/
theorem coef_e2 (hb0 : coeff 0 b = 1) (hp0 : coeff 0 p = 0) (hm0 : coeff 0 m = 0) :
    coeff (k + 2) (X * d⁄dX b) = coeff (k + 2) (b * (p ^ 2 + m ^ 2) - C (n - 1) * (b * (b - 1))) ↔
      (n + ((k : K) + 1)) * coeff (k + 2) b = Zb n k b p m := by
  have hbb0 : coeff 0 (b - 1) = 0 := by rw [map_sub, hb0, coeff_one]; simp
  have hbbj : coeff (k + 2) (b - 1) = coeff (k + 2) b := by simp [coeff_one]
  have hs0 : coeff 0 (p ^ 2 + m ^ 2) = 0 := by
    rw [map_add, pow_two, pow_two, coeff_zero_mul', coeff_zero_mul', hp0, hm0]; ring
  have hsj : coeff (k + 2) (p ^ 2 + m ^ 2) = mid k p p + mid k m m := by
    rw [map_add, pow_two, pow_two, coeff_mul_split, coeff_mul_split]; simp [hp0, hm0]
  rw [coeff_X_d, map_sub, coeff_C_mul, coeff_mul_split b (p ^ 2 + m ^ 2) k, coeff_mul_split b (b - 1) k, hsj, hs0,
    hbb0, hbbj, hb0, Zb]
  constructor <;> intro h <;> linear_combination h

omit [CharZero K] in
/-- E1 at order k + 2 (for b₀ = c₀ = 1). -/
theorem coef_e1 (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) :
    coeff (k + 2) (X * d⁄dX c) = coeff (k + 2) (Gs n b c) ↔
      ((k : K) + 2) * coeff (k + 2) c = (n - 1) * (coeff (k + 2) b + mid k c (b - 1)) := by
  have hbb0 : coeff 0 (b - 1) = 0 := by rw [map_sub, hb0, coeff_one]; simp
  have hbbj : coeff (k + 2) (b - 1) = coeff (k + 2) b := by simp [coeff_one]
  rw [coeff_X_d, Gs, coeff_C_mul, coeff_mul_split c (b - 1) k, hc0, hbbj, hbb0]
  constructor <;> intro h <;> linear_combination h

omit [CharZero K] in
theorem coeff_zero_Gs (hb0 : coeff 0 b = 1) : coeff 0 (Gs n b c) = 0 := by
  have hbb0 : coeff 0 (b - 1) = 0 := by rw [map_sub, hb0, coeff_one]; simp
  rw [Gs, coeff_C_mul, coeff_zero_mul', hbb0, mul_zero, mul_zero]

/-- E3 at order k + 2 (for b₀ = c₀ = 1, p₀ = m₀ = 0). -/
theorem coef_e3 (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) (hp0 : coeff 0 p = 0) (hm0 : coeff 0 m = 0) :
    coeff (k + 2) (X * (X - c) * d⁄dX p) =
        coeff (k + 2) (Gs n b c * p - c * p + C (n / 2) * (c * (p + m))) ↔
      mA n k * coeff (k + 2) p + mB n * coeff (k + 2) m = R3 n k b c p m := by
  have hG0 := coeff_zero_Gs (n := n) (c := c) hb0
  have hL3 : X * (X - c) * d⁄dX p = X * (X * d⁄dX p) - X * (c * d⁄dX p) := by ring
  rw [hL3]
  simp only [map_add, map_sub, coeff_C_mul]
  rw [coeff_XX_d, coeff_X_c_d, coeff_mul_split (Gs n b c) p k, coeff_mul_split c p k,
    coeff_mul_split c (p + m) k]
  simp only [map_add, hc0, hG0, hp0, hm0]
  rw [R3, mA, mB]
  constructor <;> intro h <;> linear_combination h

/-- E4 at order k + 2 (for b₀ = c₀ = 1, p₀ = m₀ = 0). -/
theorem coef_e4 (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) (hp0 : coeff 0 p = 0) (hm0 : coeff 0 m = 0) :
    coeff (k + 2) (X * (X + c) * d⁄dX m) =
        coeff (k + 2) (-(Gs n b c * m) + c * m - C (n / 2) * (c * (p + m))) ↔
      mC n * coeff (k + 2) p + mD n k * coeff (k + 2) m = R4 n k b c p m := by
  have hG0 := coeff_zero_Gs (n := n) (c := c) hb0
  have hL4 : X * (X + c) * d⁄dX m = X * (X * d⁄dX m) + X * (c * d⁄dX m) := by ring
  rw [hL4]
  simp only [map_add, map_sub, map_neg, coeff_C_mul]
  rw [coeff_XX_d, coeff_X_c_d, coeff_mul_split (Gs n b c) m k, coeff_mul_split c m k,
    coeff_mul_split c (p + m) k]
  simp only [map_add, hc0, hG0, hp0, hm0]
  rw [R4, mC, mD]
  constructor <;> intro h <;> linear_combination h

omit [CharZero K] in
/-- The conclusion of `solve2` read backwards: the pair given by its formulas solves the two equations. -/
theorem solve2_conv {A B C' D R3 R4 x y : K} (hd : A * D - B * C' ≠ 0)
    (hx : x = (D * R3 - B * R4) * (A * D - B * C')⁻¹) (hy : y = (A * R4 - C' * R3) * (A * D - B * C')⁻¹) :
    A * x + B * y = R3 ∧ C' * x + D * y = R4 := by
  subst hx hy
  constructor
  · have : A * ((D * R3 - B * R4) * (A * D - B * C')⁻¹) + B * ((A * R4 - C' * R3) * (A * D - B * C')⁻¹) =
        R3 * ((A * D - B * C') * (A * D - B * C')⁻¹) := by ring
    rw [this, mul_inv_cancel₀ hd, mul_one]
  · have : C' * ((D * R3 - B * R4) * (A * D - B * C')⁻¹) + D * ((A * R4 - C' * R3) * (A * D - B * C')⁻¹) =
        R4 * ((A * D - B * C') * (A * D - B * C')⁻¹) := by ring
    rw [this, mul_inv_cancel₀ hd, mul_one]

/-- A solution has at order k + 2 the coefficients given by the formulas (the lower ones fix them). -/
theorem sol_coeff_vals (h : Sol n b c p m) (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) (hp0 : coeff 0 p = 0)
    (hm0 : coeff 0 m = 0) (hk : n + ((k : K) + 1) ≠ 0) :
    coeff (k + 2) b = bval n k b p m ∧ coeff (k + 2) c = cval n k b c p m ∧
      coeff (k + 2) p = pval n k b c p m ∧ coeff (k + 2) m = mval n k b c p m := by
  have E2 := (coef_e2 (n := n) (k := k) hb0 hp0 hm0).1 (congrArg (coeff (k + 2)) h.e2)
  have E1 := (coef_e1 (n := n) (k := k) hb0 hc0).1 (congrArg (coeff (k + 2)) h.e1)
  have E3 := (coef_e3 (n := n) (k := k) hb0 hc0 hp0 hm0).1 (congrArg (coeff (k + 2)) h.e3)
  have E4 := (coef_e4 (n := n) (k := k) hb0 hc0 hp0 hm0).1 (congrArg (coeff (k + 2)) h.e4)
  have hbj : coeff (k + 2) b = bval n k b p m := by
    rw [bval, eq_inv_mul_iff_mul_eq₀ hk]; exact E2
  refine ⟨hbj, ?_, ?_⟩
  · rw [cval, ← hbj, eq_inv_mul_iff_mul_eq₀ (hk2_ne k)]; exact E1
  · obtain ⟨hp, hm⟩ := solve2 E3 E4 (dt_ne hk)
    exact ⟨hp, hm⟩

/-- The converse: the four coefficient equations hold when the coefficients are the formulas. -/
theorem vals_coeff_eqs (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1) (hp0 : coeff 0 p = 0) (hm0 : coeff 0 m = 0)
    (hk : n + ((k : K) + 1) ≠ 0) (hb : coeff (k + 2) b = bval n k b p m)
    (hc : coeff (k + 2) c = cval n k b c p m) (hp : coeff (k + 2) p = pval n k b c p m)
    (hm : coeff (k + 2) m = mval n k b c p m) :
    coeff (k + 2) (X * d⁄dX c) = coeff (k + 2) (Gs n b c) ∧
    coeff (k + 2) (X * d⁄dX b) = coeff (k + 2) (b * (p ^ 2 + m ^ 2) - C (n - 1) * (b * (b - 1))) ∧
    coeff (k + 2) (X * (X - c) * d⁄dX p) =
      coeff (k + 2) (Gs n b c * p - c * p + C (n / 2) * (c * (p + m))) ∧
    coeff (k + 2) (X * (X + c) * d⁄dX m) =
      coeff (k + 2) (-(Gs n b c * m) + c * m - C (n / 2) * (c * (p + m))) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [coef_e1 hb0 hc0, hc, cval, ← hb, mul_inv_cancel_left₀ (hk2_ne k)]
  · rw [coef_e2 hb0 hp0 hm0, hb, bval, mul_inv_cancel_left₀ hk]
  · rw [coef_e3 hb0 hc0 hp0 hm0]
    exact (solve2_conv (dt_ne hk) hp hm).1
  · rw [coef_e4 hb0 hc0 hp0 hm0]
    exact (solve2_conv (dt_ne hk) hp hm).2

end Coef

/-! ### The stages -/

/-- Four series. -/
abbrev Q4 (K : Type*) [Field K] := K⟦X⟧ × K⟦X⟧ × K⟦X⟧ × K⟦X⟧

/-- Adds the order k + 2 coefficients, from the formulas on the lower ones, to a stage s. -/
def stepSt (n : K) (k : ℕ) (s : Q4 K) : Q4 K :=
  (s.1 + C (bval n k s.1 s.2.2.1 s.2.2.2) * X ^ (k + 2),
   s.2.1 + C (cval n k s.1 s.2.1 s.2.2.1 s.2.2.2) * X ^ (k + 2),
   s.2.2.1 + C (pval n k s.1 s.2.1 s.2.2.1 s.2.2.2) * X ^ (k + 2),
   s.2.2.2 + C (mval n k s.1 s.2.1 s.2.2.1 s.2.2.2) * X ^ (k + 2))

/-- The stage j: the four series cut below order j (zero from order j on). Orders 0 and 1 are the centre data. -/
def st (n a : K) : ℕ → Q4 K
  | 0 => (0, 0, 0, 0)
  | 1 => (1, 1, 0, 0)
  | 2 => (1, 1, C a * X, -(C a * X))
  | k + 3 => stepSt n k (st n a (k + 2))

omit [CharZero K] in
theorem stepSt_coeff {n : K} {k i : ℕ} (s : Q4 K) (hi : i ≠ k + 2) :
    coeff i (stepSt n k s).1 = coeff i s.1 ∧ coeff i (stepSt n k s).2.1 = coeff i s.2.1 ∧
      coeff i (stepSt n k s).2.2.1 = coeff i s.2.2.1 ∧ coeff i (stepSt n k s).2.2.2 = coeff i s.2.2.2 := by
  simp [stepSt, coeff_X_pow, hi]

omit [CharZero K] in
theorem stepSt_top {n : K} {k : ℕ} (s : Q4 K) :
    coeff (k + 2) (stepSt n k s).1 = coeff (k + 2) s.1 + bval n k s.1 s.2.2.1 s.2.2.2 ∧
    coeff (k + 2) (stepSt n k s).2.1 = coeff (k + 2) s.2.1 + cval n k s.1 s.2.1 s.2.2.1 s.2.2.2 ∧
    coeff (k + 2) (stepSt n k s).2.2.1 = coeff (k + 2) s.2.2.1 + pval n k s.1 s.2.1 s.2.2.1 s.2.2.2 ∧
    coeff (k + 2) (stepSt n k s).2.2.2 = coeff (k + 2) s.2.2.2 + mval n k s.1 s.2.1 s.2.2.1 s.2.2.2 := by
  simp [stepSt, coeff_X_pow]

section Stages

variable (n a : K)

omit [CharZero K] in
/-- The stage j has zero coefficients from order j on. -/
theorem st_zero : ∀ j i : ℕ, j ≤ i →
    coeff i (st n a j).1 = 0 ∧ coeff i (st n a j).2.1 = 0 ∧ coeff i (st n a j).2.2.1 = 0 ∧
      coeff i (st n a j).2.2.2 = 0 := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    intro i hij
    match j, ih, hij with
    | 0, _, _ => simp [st]
    | 1, _, _ =>
      have : i ≠ 0 := by omega
      simp [st, coeff_one, this]
    | 2, _, _ =>
      have h1 : i ≠ 0 := by omega
      have h2 : i ≠ 1 := by omega
      simp [st, coeff_one, coeff_X, h1, h2]
    | k + 3, ih, hij =>
      have hne : i ≠ k + 2 := by omega
      have := ih (k + 2) (by omega) i (by omega)
      have e := stepSt_coeff (n := n) (k := k) (st n a (k + 2)) hne
      show coeff i (stepSt n k (st n a (k + 2))).1 = 0 ∧ coeff i (stepSt n k (st n a (k + 2))).2.1 = 0 ∧
        coeff i (stepSt n k (st n a (k + 2))).2.2.1 = 0 ∧ coeff i (stepSt n k (st n a (k + 2))).2.2.2 = 0
      rw [e.1, e.2.1, e.2.2.1, e.2.2.2]
      exact this

omit [CharZero K] in
/-- The coefficients below j do not change from stage j to stage j + 1. -/
theorem st_stable : ∀ j i : ℕ, i < j →
    coeff i (st n a (j + 1)).1 = coeff i (st n a j).1 ∧ coeff i (st n a (j + 1)).2.1 = coeff i (st n a j).2.1 ∧
      coeff i (st n a (j + 1)).2.2.1 = coeff i (st n a j).2.2.1 ∧
      coeff i (st n a (j + 1)).2.2.2 = coeff i (st n a j).2.2.2 := by
  intro j i hij
  match j, hij with
  | 0, h => omega
  | 1, h =>
    have : i = 0 := by omega
    subst this
    simp [st]
  | 2, h =>
    have : i = 0 ∨ i = 1 := by omega
    rcases this with rfl | rfl <;> simp [st, stepSt, coeff_X_pow, coeff_X]
  | k + 3, h =>
    exact stepSt_coeff (n := n) (k := k + 1) (st n a (k + 3)) (by omega)

/-- The built series: the coefficient of order i is the one in stage i + 1. -/
def bS : K⟦X⟧ := PowerSeries.mk fun i => coeff i (st n a (i + 1)).1
def cS : K⟦X⟧ := PowerSeries.mk fun i => coeff i (st n a (i + 1)).2.1
def pS : K⟦X⟧ := PowerSeries.mk fun i => coeff i (st n a (i + 1)).2.2.1
def mS : K⟦X⟧ := PowerSeries.mk fun i => coeff i (st n a (i + 1)).2.2.2

omit [CharZero K] in
theorem agree_st (j : ℕ) :
    Agree j (st n a j).1 (bS n a) ∧ Agree j (st n a j).2.1 (cS n a) ∧ Agree j (st n a j).2.2.1 (pS n a) ∧
      Agree j (st n a j).2.2.2 (mS n a) := by
  have key : ∀ i j : ℕ, i < j →
      coeff i (st n a j).1 = coeff i (st n a (i + 1)).1 ∧ coeff i (st n a j).2.1 = coeff i (st n a (i + 1)).2.1 ∧
      coeff i (st n a j).2.2.1 = coeff i (st n a (i + 1)).2.2.1 ∧
      coeff i (st n a j).2.2.2 = coeff i (st n a (i + 1)).2.2.2 := by
    intro i j hij
    induction j, hij using Nat.le_induction with
    | base => exact ⟨rfl, rfl, rfl, rfl⟩
    | succ j hj ih =>
      have s := st_stable n a j i hj
      rw [s.1, s.2.1, s.2.2.1, s.2.2.2]
      exact ih
  refine ⟨fun i hi => ?_, fun i hi => ?_, fun i hi => ?_, fun i hi => ?_⟩
  · rw [bS, coeff_mk]; exact (key i j hi).1
  · rw [cS, coeff_mk]; exact (key i j hi).2.1
  · rw [pS, coeff_mk]; exact (key i j hi).2.2.1
  · rw [mS, coeff_mk]; exact (key i j hi).2.2.2

omit [CharZero K] in
/-- At order k + 2 the built series have the formulas' coefficients. -/
theorem built_vals (k : ℕ) :
    coeff (k + 2) (bS n a) = bval n k (bS n a) (pS n a) (mS n a) ∧
    coeff (k + 2) (cS n a) = cval n k (bS n a) (cS n a) (pS n a) (mS n a) ∧
    coeff (k + 2) (pS n a) = pval n k (bS n a) (cS n a) (pS n a) (mS n a) ∧
    coeff (k + 2) (mS n a) = mval n k (bS n a) (cS n a) (pS n a) (mS n a) := by
  obtain ⟨ab, ac, ap, am⟩ := agree_st n a (k + 2)
  obtain ⟨z1, z2, z3, z4⟩ := st_zero n a (k + 2) (k + 2) le_rfl
  have top := stepSt_top (n := n) (k := k) (st n a (k + 2))
  refine ⟨?_, ?_, ?_, ?_⟩
  · have e : coeff (k + 2) (bS n a) = coeff (k + 2) (stepSt n k (st n a (k + 2))).1 := coeff_mk (k + 2) _
    rw [e, top.1, z1, zero_add]; exact bval_congr n ab ap am
  · have e : coeff (k + 2) (cS n a) = coeff (k + 2) (stepSt n k (st n a (k + 2))).2.1 := coeff_mk (k + 2) _
    rw [e, top.2.1, z2, zero_add]; exact cval_congr n ab ac ap am
  · have e : coeff (k + 2) (pS n a) = coeff (k + 2) (stepSt n k (st n a (k + 2))).2.2.1 := coeff_mk (k + 2) _
    rw [e, top.2.2.1, z3, zero_add]; exact pval_congr n ab ac ap am
  · have e : coeff (k + 2) (mS n a) = coeff (k + 2) (stepSt n k (st n a (k + 2))).2.2.2 := coeff_mk (k + 2) _
    rw [e, top.2.2.2, z4, zero_add]; exact mval_congr n ab ac ap am

omit [CharZero K] in
theorem coeff_zero_built :
    coeff 0 (bS n a) = 1 ∧ coeff 0 (cS n a) = 1 ∧ coeff 0 (pS n a) = 0 ∧ coeff 0 (mS n a) = 0 := by
  simp [bS, cS, pS, mS, st]

omit [CharZero K] in
theorem coeff_one_built :
    coeff 1 (bS n a) = 0 ∧ coeff 1 (cS n a) = 0 ∧ coeff 1 (pS n a) = a ∧ coeff 1 (mS n a) = -a := by
  simp [bS, cS, pS, mS, st, coeff_one]

end Stages

section Main

variable {n a : K}

/-- E1–E4 at orders 0 and 1 for the centre data b₀ = c₀ = 1, b₁ = c₁ = 0, p₀ = m₀ = 0, p₁ = a, m₁ = −a. -/
theorem sol_low {b c p m : K⟦X⟧} (hb0 : coeff 0 b = 1) (hb1 : coeff 1 b = 0) (hc0 : coeff 0 c = 1)
    (hc1 : coeff 1 c = 0) (hp0 : coeff 0 p = 0) (hp1 : coeff 1 p = a) (hm0 : coeff 0 m = 0)
    (hm1 : coeff 1 m = -a) :
    (∀ j < 2, coeff j (X * d⁄dX c) = coeff j (Gs n b c)) ∧
    (∀ j < 2, coeff j (X * d⁄dX b) = coeff j (b * (p ^ 2 + m ^ 2) - C (n - 1) * (b * (b - 1)))) ∧
    (∀ j < 2, coeff j (X * (X - c) * d⁄dX p) =
      coeff j (Gs n b c * p - c * p + C (n / 2) * (c * (p + m)))) ∧
    (∀ j < 2, coeff j (X * (X + c) * d⁄dX m) =
      coeff j (-(Gs n b c * m) + c * m - C (n / 2) * (c * (p + m)))) := by
  have hbb0 : coeff 0 (b - 1) = 0 := by rw [map_sub, hb0, coeff_one]; simp
  have hbb1 : coeff 1 (b - 1) = coeff 1 b := by rw [map_sub, coeff_one]; simp
  have hG0 := coeff_zero_Gs (n := n) (c := c) hb0
  have hG1 : coeff 1 (Gs n b c) = 0 := by
    rw [Gs, coeff_C_mul, coeff_one_mul, hbb0, hbb1, hb1, hc1]; ring
  have hs0 : coeff 0 (p ^ 2 + m ^ 2) = 0 := by
    rw [map_add, pow_two, pow_two, coeff_zero_mul', coeff_zero_mul', hp0, hm0]; ring
  have hs1 : coeff 1 (p ^ 2 + m ^ 2) = 0 := by
    rw [map_add, pow_two, pow_two, coeff_one_mul, coeff_one_mul, hp0, hm0]; ring
  have hL3 : X * (X - c) * d⁄dX p = X * (X * d⁄dX p) - X * (c * d⁄dX p) := by ring
  have hL4 : X * (X + c) * d⁄dX m = X * (X * d⁄dX m) + X * (c * d⁄dX m) := by ring
  refine ⟨?_, ?_, ?_, ?_⟩ <;> intro j hj <;> interval_cases j
  · rw [coeff_zero_X_mul, hG0]
  · rw [coeff_X_d1, hG1, hc1]
  · rw [coeff_zero_X_mul, map_sub, coeff_zero_mul', coeff_C_mul, coeff_zero_mul', hs0, hbb0]; ring
  · rw [coeff_X_d1, map_sub, coeff_C_mul, coeff_one_mul b, coeff_one_mul b (b - 1), hs0, hs1, hbb0, hbb1, hb0,
      hb1]
    ring
  · rw [mul_assoc, coeff_zero_X_mul]
    simp only [map_add, map_sub, coeff_C_mul, coeff_zero_mul', hc0, hG0, hp0, hm0]; ring
  · rw [hL3]
    simp only [map_add, map_sub, coeff_C_mul]
    rw [coeff_X_X_d1, coeff_X_c_d1, coeff_one_mul (Gs n b c) p, coeff_one_mul c p, coeff_one_mul c (p + m)]
    simp only [map_add, hc0, hG0, hG1, hp0, hm0, hc1, hp1, hm1]; ring
  · rw [mul_assoc, coeff_zero_X_mul]
    simp only [map_add, map_sub, map_neg, coeff_C_mul, coeff_zero_mul', hc0, hG0, hp0, hm0]; ring
  · rw [hL4]
    simp only [map_add, map_sub, map_neg, coeff_C_mul]
    rw [coeff_X_X_d1, coeff_X_c_d1, coeff_one_mul (Gs n b c) m, coeff_one_mul c m, coeff_one_mul c (p + m)]
    simp only [map_add, hc0, hG0, hG1, hp0, hm0, hc1, hp1, hm1]; ring

/-- Existence (Lemma B3.3's recursion): for n + k ≠ 0, k ≥ 1, and any a, the built series solve E1–E4. -/
theorem centre_sol (n a : K) (hne : ∀ k : ℕ, n + ((k : K) + 1) ≠ 0) :
    Sol n (bS n a) (cS n a) (pS n a) (mS n a) := by
  obtain ⟨hb0, hc0, hp0, hm0⟩ := coeff_zero_built n a
  obtain ⟨hb1, hc1, hp1, hm1⟩ := coeff_one_built n a
  obtain ⟨l1, l2, l3, l4⟩ := sol_low (n := n) hb0 hb1 hc0 hc1 hp0 hp1 hm0 hm1
  have key : ∀ j : ℕ,
      coeff j (X * d⁄dX (cS n a)) = coeff j (Gs n (bS n a) (cS n a)) ∧
      coeff j (X * d⁄dX (bS n a)) = coeff j (bS n a * (pS n a ^ 2 + mS n a ^ 2) -
        C (n - 1) * (bS n a * (bS n a - 1))) ∧
      coeff j (X * (X - cS n a) * d⁄dX (pS n a)) = coeff j (Gs n (bS n a) (cS n a) * pS n a -
        cS n a * pS n a + C (n / 2) * (cS n a * (pS n a + mS n a))) ∧
      coeff j (X * (X + cS n a) * d⁄dX (mS n a)) = coeff j (-(Gs n (bS n a) (cS n a) * mS n a) +
        cS n a * mS n a - C (n / 2) * (cS n a * (pS n a + mS n a))) := by
    intro j
    match j with
    | 0 => exact ⟨l1 0 (by omega), l2 0 (by omega), l3 0 (by omega), l4 0 (by omega)⟩
    | 1 => exact ⟨l1 1 (by omega), l2 1 (by omega), l3 1 (by omega), l4 1 (by omega)⟩
    | k + 2 =>
      have v := built_vals n a k
      exact vals_coeff_eqs hb0 hc0 hp0 hm0 (hne k) v.1 v.2.1 v.2.2.1 v.2.2.2
  exact ⟨PowerSeries.ext fun j => (key j).1, PowerSeries.ext fun j => (key j).2.1,
    PowerSeries.ext fun j => (key j).2.2.1, PowerSeries.ext fun j => (key j).2.2.2⟩

/-- Uniqueness given the datum a: for n ≠ 0, 1 every solution with b₀ = c₀ = 1 and p₁ = a is the built one. -/
theorem centre_unique (hn0 : n ≠ 0) (hn1 : n ≠ 1) (hne : ∀ k : ℕ, n + ((k : K) + 1) ≠ 0)
    {b c p m : K⟦X⟧} (h : Sol n b c p m) (hb0 : coeff 0 b = 1) (hc0 : coeff 0 c = 1)
    (hp1 : coeff 1 p = a) : b = bS n a ∧ c = cS n a ∧ p = pS n a ∧ m = mS n a := by
  obtain ⟨hp0, hm0, hb1, hc1, hm1⟩ := data_of_sol hn0 hn1 h hb0 hc0
  obtain ⟨gb0, gc0, gp0, gm0⟩ := coeff_zero_built n a
  obtain ⟨gb1, gc1, gp1, gm1⟩ := coeff_one_built n a
  have key : ∀ j : ℕ, coeff j b = coeff j (bS n a) ∧ coeff j c = coeff j (cS n a) ∧
      coeff j p = coeff j (pS n a) ∧ coeff j m = coeff j (mS n a) := by
    intro j
    induction j using Nat.strong_induction_on with
    | _ j ih =>
      match j, ih with
      | 0, _ => exact ⟨hb0.trans gb0.symm, hc0.trans gc0.symm, hp0.trans gp0.symm, hm0.trans gm0.symm⟩
      | 1, _ =>
        exact ⟨hb1.trans gb1.symm, hc1.trans gc1.symm, hp1.trans gp1.symm,
          (hm1.trans (congrArg Neg.neg hp1)).trans gm1.symm⟩
      | k + 2, ih =>
        have ab : Agree (k + 2) b (bS n a) := fun i hi => (ih i (by omega)).1
        have ac : Agree (k + 2) c (cS n a) := fun i hi => (ih i (by omega)).2.1
        have ap : Agree (k + 2) p (pS n a) := fun i hi => (ih i (by omega)).2.2.1
        have am : Agree (k + 2) m (mS n a) := fun i hi => (ih i (by omega)).2.2.2
        obtain ⟨v1, v2, v3, v4⟩ := sol_coeff_vals h hb0 hc0 hp0 hm0 (hne k)
        obtain ⟨w1, w2, w3, w4⟩ := built_vals n a k
        refine ⟨?_, ?_, ?_, ?_⟩
        · rw [v1, w1]; exact bval_congr n ab ap am
        · rw [v2, w2]; exact cval_congr n ab ac ap am
        · rw [v3, w3]; exact pval_congr n ab ac ap am
        · rw [v4, w4]; exact mval_congr n ab ac ap am
  exact ⟨PowerSeries.ext fun j => (key j).1, PowerSeries.ext fun j => (key j).2.1,
    PowerSeries.ext fun j => (key j).2.2.1, PowerSeries.ext fun j => (key j).2.2.2⟩

/-- Row 43 without an assumed solution: for n ≠ 0, 1 with n + k ≠ 0 for k ≥ 1 and any a, the formal centre solution
exists, is unique given b₀ = c₀ = 1 and p₁ = a, and its order-j coefficients lie in the ℚ-algebra generated by n, a and
the inverses (n + k)⁻¹, k < j (Lemma B3.3). -/
theorem centre_exists_unique (hn0 : n ≠ 0) (hn1 : n ≠ 1) (hne : ∀ k : ℕ, n + ((k : K) + 1) ≠ 0) :
    ∃! s : Q4 K, Sol n s.1 s.2.1 s.2.2.1 s.2.2.2 ∧ coeff 0 s.1 = 1 ∧ coeff 0 s.2.1 = 1 ∧ coeff 1 s.2.2.1 = a := by
  obtain ⟨gb0, gc0, -, -⟩ := coeff_zero_built n a
  obtain ⟨-, -, gp1, -⟩ := coeff_one_built n a
  refine ⟨(bS n a, cS n a, pS n a, mS n a), ⟨centre_sol n a hne, gb0, gc0, gp1⟩, ?_⟩
  rintro ⟨b, c, p, m⟩ ⟨h, hb0, hc0, hp1⟩
  obtain ⟨e1, e2, e3, e4⟩ := centre_unique hn0 hn1 hne h hb0 hc0 hp1
  exact Prod.ext e1 (Prod.ext e2 (Prod.ext e3 e4))

/-- Lemma B3.3 for the built solution: the order-j coefficients lie in `S n a j` for every j. -/
theorem centre_coeff_mem (hn0 : n ≠ 0) (hne : ∀ k : ℕ, n + ((k : K) + 1) ≠ 0) (j : ℕ) :
    coeff j (bS n a) ∈ S n a j ∧ coeff j (cS n a) ∈ S n a j ∧ coeff j (pS n a) ∈ S n a j ∧
      coeff j (mS n a) ∈ S n a j := by
  obtain ⟨hb0, hc0, hp0, hm0⟩ := coeff_zero_built n a
  obtain ⟨hb1, hc1, hp1, hm1⟩ := coeff_one_built n a
  refine coeff_mem (centre_sol n a hne) hb0 hb1 hc0 hc1 hp0 hp1 hm0 hm1 j (fun k hk => ?_) j le_rfl
  rcases k with _ | k
  · simpa using hn0
  · have := hne k
    push_cast
    exact this

/-- `coeff_mem_gauge` for the solution so built, with nothing assumed: for n ≠ 0, 1 and n + k ≠ 0 for k ≥ 1, and
every a, there is a solution with b₀ = c₀ = 1 and p₁ = a, it is unique, and its order-j coefficients lie in `S n a j`. -/
theorem centre_gauge_exists (hn0 : n ≠ 0) (hn1 : n ≠ 1) (hne : ∀ k : ℕ, n + ((k : K) + 1) ≠ 0) :
    ∃ b c p m : K⟦X⟧, Sol n b c p m ∧ coeff 0 b = 1 ∧ coeff 0 c = 1 ∧ coeff 1 p = a ∧
      (∀ b' c' p' m' : K⟦X⟧, Sol n b' c' p' m' → coeff 0 b' = 1 → coeff 0 c' = 1 → coeff 1 p' = a →
        b' = b ∧ c' = c ∧ p' = p ∧ m' = m) ∧
      ∀ j, coeff j b ∈ S n a j ∧ coeff j c ∈ S n a j ∧ coeff j p ∈ S n a j ∧ coeff j m ∈ S n a j := by
  obtain ⟨gb0, gc0, -, -⟩ := coeff_zero_built n a
  obtain ⟨-, -, gp1, -⟩ := coeff_one_built n a
  exact ⟨bS n a, cS n a, pS n a, mS n a, centre_sol n a hne, gb0, gc0, gp1,
    fun b' c' p' m' h hb hc hp => centre_unique hn0 hn1 hne h hb hc hp, centre_coeff_mem hn0 hne⟩

end Main

/-! ### Controls -/

/-- Control: without the datum p₁ = a the solution is not unique (a = 0 and a = 1 give different p). -/
theorem control_unique_no_datum : ¬ ∀ a a' : ℚ, pS (2 : ℚ) a = pS 2 a' := by
  intro h
  have := congrArg (coeff 1) (h 0 1)
  rw [(coeff_one_built (2 : ℚ) 0).2.2.1, (coeff_one_built (2 : ℚ) 1).2.2.1] at this
  norm_num at this

/-- Control: the determinant with the opposite sign is false (n = 0, k = 0: −1 ≠ 1). -/
theorem control_dt_pos : ¬ ∀ (n : ℚ) (k : ℕ), dt n k = ((k : ℚ) + 1) * (n + ((k : ℚ) + 1)) := by
  intro h
  have := h 0 0
  rw [dt_eq] at this
  norm_num at this

end

end DSS.CentreSeries
