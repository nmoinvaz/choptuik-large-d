import DSS.ModeShiftSurj6

/-!
# Agreement of series, and fixed points of a contraction (#1329, piece 6)

`Cg n x y` says that x and y agree in the coefficients below n (X^n ∣ x − y). The operations of the finite-e
background equations (products, ∂_s, ∂_τ − 2 X ∂_X, multiplication by s = e^{2τ} X, and the division of coefficient n by
a number) keep or shift this agreement, so a map built from them that raises it by one has exactly one fixed
point (`fix_existsUnique`), the limit of the iterates.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

def Cg (n : ℕ) (x y : R⟦X⟧) : Prop := (X : R⟦X⟧) ^ n ∣ x - y

/-- Multiplies the coefficient n by f n. -/
def sc (f : ℕ → R) (y : R⟦X⟧) : R⟦X⟧ := PowerSeries.mk fun n => f n * coeff n y

/-- Moves the coefficient n to n + 1 and multiplies it by f n. -/
def sh (f : ℕ → R) (y : R⟦X⟧) : R⟦X⟧ := X * sc f y

theorem cg_add {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Cg n x x') (hy : Cg n y y') : Cg n (x + y) (x' + y') := by
  have := dvd_add hx hy
  rwa [show x - x' + (y - y') = x + y - (x' + y') by ring] at this

theorem cg_sub {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Cg n x x') (hy : Cg n y y') : Cg n (x - y) (x' - y') := by
  have := dvd_sub hx hy
  rwa [show x - x' - (y - y') = x - y - (x' - y') by ring] at this

theorem cg_mul {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Cg n x x') (hy : Cg n y y') : Cg n (x * y) (x' * y') := by
  have := dvd_add (Dvd.dvd.mul_right hx y) (Dvd.dvd.mul_left hy x')
  rwa [show (x - x') * y + x' * (y - y') = x * y - x' * y' by ring] at this

theorem cg_ds (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg (n + 1) x x') : Cg n (ds B x) (ds B x') := by
  unfold Cg at *
  rw [← map_sub, X_pow_dvd_iff]
  intro j hj
  rw [coeff_ds, (X_pow_dvd_iff.1 hx) (j + 1) (by omega), zero_mul, mul_zero]

theorem cg_Tz (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg n (Tz B x) (Tz B x') := by
  unfold Cg at *
  rw [← map_sub, X_pow_dvd_iff]
  intro j hj
  rw [coeff_Tz, (X_pow_dvd_iff.1 hx) j hj, zero_mul, map_zero, mul_zero, sub_self]

theorem cg_sEl (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg (n + 1) (sEl B * x) (sEl B * x') := by
  unfold Cg at *
  have : sEl B * x - sEl B * x' = (C (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R)) * (X * (x - x')) := by
    rw [sEl]; ring
  rw [this, pow_succ']
  exact Dvd.dvd.mul_left (mul_dvd_mul (dvd_refl X) hx) _

theorem cg_sc (f : ℕ → R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg n (sc f x) (sc f x') := by
  unfold Cg at *
  have : sc f x - sc f x' = sc f (x - x') := by
    ext j; simp [sc, mul_sub]
  rw [this, sc, X_pow_dvd_iff]
  intro j hj
  rw [coeff_mk, (X_pow_dvd_iff.1 hx) j hj, mul_zero]

theorem cg_sh (f : ℕ → R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg (n + 1) (sh f x) (sh f x') := by
  have h := cg_sc f hx
  unfold Cg at *
  rw [pow_succ', sh, sh, ← mul_sub]
  exact mul_dvd_mul (dvd_refl X) h

theorem cg_trans {n : ℕ} {x y z : R⟦X⟧} (h1 : Cg n x y) (h2 : Cg n y z) : Cg n x z := by
  have := dvd_add h1 h2
  rwa [show x - y + (y - z) = x - z by ring] at this

theorem cg_coeff {n : ℕ} {x y : R⟦X⟧} (h : Cg n x y) {j : ℕ} (hj : j < n) : coeff j x = coeff j y := by
  have := (X_pow_dvd_iff.1 h) j hj
  rwa [map_sub, sub_eq_zero] at this

/-- Agreement of triples of series. -/
def Cg3 (n : ℕ) (p q : R⟦X⟧ × R⟦X⟧ × R⟦X⟧) : Prop := Cg n p.1 q.1 ∧ Cg n p.2.1 q.2.1 ∧ Cg n p.2.2 q.2.2

theorem fix_existsUnique (Φ : R⟦X⟧ × R⟦X⟧ × R⟦X⟧ → R⟦X⟧ × R⟦X⟧ × R⟦X⟧)
    (hΦ : ∀ n p q, Cg3 n p q → Cg3 (n + 1) (Φ p) (Φ q)) : ∃! p, Φ p = p := by
  have refl : ∀ n (p : R⟦X⟧ × R⟦X⟧ × R⟦X⟧), Cg3 n p p := fun n p => by simp [Cg3, Cg]
  have symm : ∀ n (p q : R⟦X⟧ × R⟦X⟧ × R⟦X⟧), Cg3 n p q → Cg3 n q p := fun n p q h => by
    obtain ⟨h1, h2, h3⟩ := h
    refine ⟨?_, ?_, ?_⟩ <;> unfold Cg at * <;> [rw [← neg_sub]; rw [← neg_sub]; rw [← neg_sub]] <;>
      exact (dvd_neg).2 ‹_›
  have trans : ∀ n (p q r : R⟦X⟧ × R⟦X⟧ × R⟦X⟧), Cg3 n p q → Cg3 n q r → Cg3 n p r := fun n p q r h h' =>
    ⟨cg_trans h.1 h'.1, cg_trans h.2.1 h'.2.1, cg_trans h.2.2 h'.2.2⟩
  have zero : ∀ p q : R⟦X⟧ × R⟦X⟧ × R⟦X⟧, Cg3 0 p q := fun p q => by simp [Cg3, Cg]
  have step : ∀ n, Cg3 n (Φ^[n] 0) (Φ^[n + 1] 0) := by
    intro n
    induction n with
    | zero => exact zero _ _
    | succ k ih =>
      rw [Function.iterate_succ_apply', Function.iterate_succ_apply' Φ (k + 1)]
      exact hΦ k _ _ ih
  have weak : ∀ n m (p q : R⟦X⟧ × R⟦X⟧ × R⟦X⟧), n ≤ m → Cg3 m p q → Cg3 n p q := fun n m p q hm h =>
    ⟨(pow_dvd_pow _ hm).trans h.1, (pow_dvd_pow _ hm).trans h.2.1, (pow_dvd_pow _ hm).trans h.2.2⟩
  have stab : ∀ n m, n ≤ m → Cg3 n (Φ^[n] 0) (Φ^[m] 0) := by
    intro n m hm
    induction m, hm using Nat.le_induction with
    | base => exact refl _ _
    | succ m hm ih => exact trans _ _ _ _ ih (weak n m _ _ hm (step m))
  let p : R⟦X⟧ × R⟦X⟧ × R⟦X⟧ := (PowerSeries.mk fun n => coeff n (Φ^[n + 1] 0).1,
    PowerSeries.mk fun n => coeff n (Φ^[n + 1] 0).2.1, PowerSeries.mk fun n => coeff n (Φ^[n + 1] 0).2.2)
  have near : ∀ n, Cg3 n p (Φ^[n] 0) := by
    intro n
    have key : ∀ j, j < n → Cg3 (j + 1) (Φ^[j + 1] 0) (Φ^[n] 0) := fun j hj => stab (j + 1) n hj
    refine ⟨?_, ?_, ?_⟩ <;> unfold Cg <;> rw [X_pow_dvd_iff] <;> intro j hj <;> rw [map_sub, sub_eq_zero]
    · simpa [p] using cg_coeff (key j hj).1 (Nat.lt_succ_self j)
    · simpa [p] using cg_coeff (key j hj).2.1 (Nat.lt_succ_self j)
    · simpa [p] using cg_coeff (key j hj).2.2 (Nat.lt_succ_self j)
  have fixp : Φ p = p := by
    have h : ∀ n, Cg3 (n + 1) (Φ p) p := fun n => by
      have h1 := hΦ n _ _ (near n)
      rw [← Function.iterate_succ_apply' Φ n] at h1
      exact trans _ _ _ _ h1 (symm _ _ _ (near (n + 1)))
    refine Prod.ext (PowerSeries.ext fun j => ?_) (Prod.ext (PowerSeries.ext fun j => ?_) (PowerSeries.ext fun j => ?_))
    · exact cg_coeff (h j).1 (Nat.lt_succ_self j)
    · exact cg_coeff (h j).2.1 (Nat.lt_succ_self j)
    · exact cg_coeff (h j).2.2 (Nat.lt_succ_self j)
  refine ⟨p, fixp, fun q hq => ?_⟩
  have h : ∀ n, Cg3 n q p := by
    intro n
    induction n with
    | zero => exact zero _ _
    | succ k ih =>
      have := hΦ k _ _ ih
      rwa [hq, fixp] at this
  refine Prod.ext (PowerSeries.ext fun j => ?_) (Prod.ext (PowerSeries.ext fun j => ?_) (PowerSeries.ext fun j => ?_))
  · exact cg_coeff (h (j + 1)).1 (Nat.lt_succ_self j)
  · exact cg_coeff (h (j + 1)).2.1 (Nat.lt_succ_self j)
  · exact cg_coeff (h (j + 1)).2.2 (Nat.lt_succ_self j)

end

end DSS.ModeShift.Series
