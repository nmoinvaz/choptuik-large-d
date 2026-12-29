import DSS.ModeShiftBgM
import DSS.ModeShiftBgFix
import DSS.ModeShiftBg
import DSS.ModeShiftBg2
import DSS.ModeShiftBg3
import DSS.ModeShiftBg4

/-!
#1329: 25 mutated statements under the proof scripts of the true ones in `DSS/ModeShiftBgM.lean`, `DSS/ModeShiftBgFix.lean`, `DSS/ModeShiftBg.lean`, `DSS/ModeShiftBg2.lean`, `DSS/ModeShiftBg3.lean`, `DSS/ModeShiftBg4.lean` (the shift theorem for growing modes,
proof/A_all_modes_shift.md; proof/FORMAL.md rows 150 on).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanshift_6.lean     -- exit 1, with 37 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in
each statement (a sign, a factor, a power, a swapped operator, an index, a hypothesis). The count is Lean's.
-/

set_option autoImplicit false

-- ModeShiftBgM


namespace DSS.ModeShiftReact

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open Derivation

variable {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]

theorem wrong_theta_mom (ds D : Derivation R A A) (φ e e1 h s E : A)
    (ds_e : ds e = 0) (D_e : D e = 0) (ds_e1 : ds e1 = 0) (D_e1 : D e1 = 0) (ds_h : ds h = 0) (D_h : D h = 0)
    (ds_s : ds s = 1) (D_s : D s = 0) (two : 2 * h = 1) (e1_def : (1 - e) * e1 = e)
    (comm : ∀ x, ds (D x) = D (ds x) - E * D x)
    (wave : D (D φ) = (1 + e) * ds φ + 2 * e * s * ds (ds φ) + 2 * e * s * E * ds φ)
    (metric : E + 2 * e1 * (E + s * ds E) =
      h * (D φ ^ 2 + 2 * e * s * ds φ ^ 2) + 2 * e1 * s * E * (h * (D φ ^ 2 + 2 * e * s * ds φ ^ 2) - E)) :
    e1 * (2 * e) * (s * ds (D E - D φ * ds φ * (1 - e + 2 * e * s * E))) =
      e1 * ((1 + e) + 2 * e * (e * s ^ 2 * ds φ ^ 2 - 3 * s * E + h * s * D φ ^ 2)) *
        (D E - D φ * ds φ * (1 - e + 2 * e * s * E)) := by
  have mD := congrArg D metric
  simp only [map_add, map_sub, Derivation.leibniz, smul_eq_mul, D_e, D_e1, D_h, D_s, pow_two, map_mul,
    D_ofNat, mul_zero, zero_add, add_zero, Derivation.map_one_eq_zero] at mD
  have cE := comm E
  have cφ := comm φ
  simp only [map_add, map_sub, Derivation.leibniz, smul_eq_mul, ds_e, ds_s, ds_e1, ds_h, D_ofNat, pow_two,
    Derivation.map_one_eq_zero, map_mul, mul_zero, zero_add, add_zero, cE]
  linear_combination (-2*e^2*(D φ)*s*(ds φ)) * metric + (e) * mD + (4*E*e*e1*h*(D φ)*s + 2*e*h*(D φ)) * wave - (8*E*e^2*e1*h*s^2*(ds φ) + 4*e^2*h*s*(ds φ)) * cφ + (-16*E^2*e*h*(D φ)*s^2*(ds φ) + 8*E^2*e*(D φ)*s^2*(ds φ) - 16*E^2*h*(D φ)*s^2*(ds φ) + 8*E^2*(D φ)*s^2*(ds φ) - 8*E*(s * ds (ds φ))*e*h*(D φ)*s + 4*E*(s * ds (ds φ))*e*(D φ)*s - 8*E*(s * ds (ds φ))*h*(D φ)*s + 4*E*(s * ds (ds φ))*(D φ)*s - 8*E*(ds (D φ))*e*h*s^2*(ds φ) + 4*E*(ds (D φ))*e*s^2*(ds φ) - 8*E*(ds (D φ))*h*s^2*(ds φ) + 4*E*(ds (D φ))*s^2*(ds φ) + 8*E*e^2*h*(D φ)*s^3*(ds φ)^3 - 4*E*e^2*(D φ)*s^3*(ds φ)^3 + 8*E*e*h*(D φ)*s^3*(ds φ)^3 - 4*E*e*h*(D φ)*s*(ds φ) - 4*E*e*(D φ)*s^3*(ds φ)^3 - 4*E*e*(D φ)*s*(ds φ) + 8*E*h*(D φ)*s^3*(ds φ)^3 - 8*E*h*(D φ)*s*(ds φ) - 4*E*(D φ)*s^3*(ds φ)^3 + 4*E*(D φ)*s*(ds φ) - 4*(D E)*e*h*s^2*(ds φ)^2 + 2*(D E)*e*s^2*(ds φ)^2 - 4*(D E)*h*s^2*(ds φ)^2 + 2*(D E)*s^2*(ds φ)^2 + (D E) - 2*(s * ds (ds φ))*e*(D φ) - 2*(ds (D φ))*e*s*(ds φ) + 2*e^2*(D φ)*s^2*(ds φ)^3 + 2*e*h*(D φ)^3*s*(ds φ) - e*(D φ)*(ds φ) - (D φ)*(ds φ)) * e1_def + (-8*E^2*e^2*(D φ)*s^2*(ds φ) - 8*E^2*e*(D φ)*s^2*(ds φ) + 8*E^2*e1*(D φ)*s^2*(ds φ) - 4*E*(s * ds (ds φ))*e^2*(D φ)*s - 4*E*(s * ds (ds φ))*e*(D φ)*s + 4*E*(s * ds (ds φ))*e1*(D φ)*s - 4*E*(ds (D φ))*e^2*s^2*(ds φ) - 4*E*(ds (D φ))*e*s^2*(ds φ) + 4*E*(ds (D φ))*e1*s^2*(ds φ) + 4*E*e^3*(D φ)*s^3*(ds φ)^3 + 4*E*e^2*(D φ)*s^3*(ds φ)^3 + 2*E*e^2*(D φ)*s*(ds φ) + 4*E*e*(D φ)*s^3*(ds φ)^3 - 4*E*e*(D φ)*s*(ds φ) - 4*E*e1*(D φ)*s^3*(ds φ)^3 + 4*E*e1*(D φ)*s*(ds φ) - 2*(D E)*e^2*s^2*(ds φ)^2 - 2*(D E)*e*s^2*(ds φ)^2 + 2*(D E)*e1*s^2*(ds φ)^2 + 2*(s * ds (ds φ))*e^2*(D φ) + 2*(ds (D φ))*e^2*s*(ds φ) - 2*e^3*(D φ)*s^2*(ds φ)^3 + e^2*(D φ)*(ds φ) + e*(D φ)*(ds φ)) * two

end

end DSS.ModeShiftReact


-- ModeShiftBgFix


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]




theorem wrong_cg_add {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Cg n x x') (hy : Cg n y y') : Cg n (x + y) (x' - y') := by
  have := dvd_add hx hy
  rwa [show x - x' + (y - y') = x + y - (x' + y') by ring] at this

theorem wrong_cg_sub {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Cg n x x') (hy : Cg n y y') : Cg n (x - y) (x' + y') := by
  have := dvd_sub hx hy
  rwa [show x - x' - (y - y') = x - y - (x' - y') by ring] at this

theorem wrong_cg_mul {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Cg n x x') (hy : Cg n y y') : Cg n (x * y) (x' + y') := by
  have := dvd_add (Dvd.dvd.mul_right hx y) (Dvd.dvd.mul_left hy x')
  rwa [show (x - x') * y + x' * (y - y') = x * y - x' * y' by ring] at this

theorem wrong_cg_ds (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg n (ds B x) (ds B x') := by
  unfold Cg at *
  rw [← map_sub, X_pow_dvd_iff]
  intro j hj
  rw [coeff_ds, (X_pow_dvd_iff.1 hx) (j + 1) (by omega), zero_mul, mul_zero]

theorem wrong_cg_Tz (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg (n + 1) (Tz B x) (Tz B x') := by
  unfold Cg at *
  rw [← map_sub, X_pow_dvd_iff]
  intro j hj
  rw [coeff_Tz, (X_pow_dvd_iff.1 hx) j hj, zero_mul, map_zero, mul_zero, sub_self]

theorem wrong_cg_sEl (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg (n + 1) (sEl B * x) x' := by
  unfold Cg at *
  have : sEl B * x - sEl B * x' = (C (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R)) * (X * (x - x')) := by
    rw [sEl]; ring
  rw [this, pow_succ']
  exact Dvd.dvd.mul_left (mul_dvd_mul (dvd_refl X) hx) _

theorem wrong_cg_sc (f : ℕ → R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg n (sc f x) x' := by
  unfold Cg at *
  have : sc f x - sc f x' = sc f (x - x') := by
    ext j; simp [sc, mul_sub]
  rw [this, sc, X_pow_dvd_iff]
  intro j hj
  rw [coeff_mk, (X_pow_dvd_iff.1 hx) j hj, mul_zero]

theorem wrong_cg_sh (f : ℕ → R) {n : ℕ} {x x' : R⟦X⟧} (hx : Cg n x x') : Cg (n + 2) (sh f x) (sh f x') := by
  have h := cg_sc f hx
  unfold Cg at *
  rw [pow_succ', sh, sh, ← mul_sub]
  exact mul_dvd_mul (dvd_refl X) h

theorem wrong_cg_trans {n : ℕ} {x y z : R⟦X⟧} (h1 : Cg n x y) (h2 : Cg n y z) : Cg n z x := by
  have := dvd_add h1 h2
  rwa [show x - y + (y - z) = x - z by ring] at this

theorem wrong_cg_coeff {n : ℕ} {x y : R⟦X⟧} (h : Cg n x y) {j : ℕ} (hj : j < n) : coeff j x = coeff (j + 1) y := by
  have := (X_pow_dvd_iff.1 h) j hj
  rwa [map_sub, sub_eq_zero] at this


theorem wrong_fix_existsUnique (Φ : R⟦X⟧ × R⟦X⟧ × R⟦X⟧ → R⟦X⟧ × R⟦X⟧ × R⟦X⟧)
    (hΦ : ∀ n p q, Cg3 n p q → Cg3 (n + 1) (Φ p) (Φ q)) : ∃! p, Φ p = (p.1, p.2.1, p.1) := by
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


-- ModeShiftBg


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]








theorem wrong_phi_contr (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (n : ℕ) (p q : R⟦X⟧ × R⟦X⟧ × R⟦X⟧)
    (h : Cg3 n p q) : Cg3 (n + 2) (Phi B e0 h0 e10 φ0 a0 p) (Phi B e0 h0 e10 φ0 a0 q) := by
  obtain ⟨hφ, ha, hE⟩ := h
  have rfl' : ∀ {m} (x : R⟦X⟧), Cg m x x := fun x => by simp [Cg]
  have hφ' : Cg (n + 1) (φnew B e0 φ0 p.1 p.2.1 p.2.2) (φnew B e0 φ0 q.1 q.2.1 q.2.2) := by
    unfold φnew
    refine cg_add (rfl' _) (cg_sh _ (cg_sub (cg_mul ha (cg_Tz B (cg_mul ha (cg_Tz B hφ)))) (cg_mul (rfl' _) ?_)))
    rcases n with _ | m
    · simp [Cg]
    · exact cg_sEl B (cg_mul ((pow_dvd_pow _ (Nat.le_succ m)).trans hE) (cg_ds B hφ))
  have ha' : Cg (n + 1) (anew B a0 p.2.1 p.2.2) (anew B a0 q.2.1 q.2.2) := by
    unfold anew
    exact cg_add (rfl' _) (cg_sh _ (cg_sub (rfl' _) (cg_mul hE ha)))
  refine ⟨hφ', ha', ?_⟩
  unfold Phi Enew
  refine cg_sc _ ?_
  have hκ : Cg (n + 1) (anew B a0 p.2.1 p.2.2 * Tz B (φnew B e0 φ0 p.1 p.2.1 p.2.2))
      (anew B a0 q.2.1 q.2.2 * Tz B (φnew B e0 φ0 q.1 q.2.1 q.2.2)) := cg_mul ha' (cg_Tz B hφ')
  have hζ := cg_ds B hφ'
  have hS : Cg (n + 1) (anew B a0 p.2.1 p.2.2 * Tz B (φnew B e0 φ0 p.1 p.2.1 p.2.2) *
        (anew B a0 p.2.1 p.2.2 * Tz B (φnew B e0 φ0 p.1 p.2.1 p.2.2)) +
        (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (ds B (φnew B e0 φ0 p.1 p.2.1 p.2.2) * ds B (φnew B e0 φ0 p.1 p.2.1 p.2.2))))
      (anew B a0 q.2.1 q.2.2 * Tz B (φnew B e0 φ0 q.1 q.2.1 q.2.2) *
        (anew B a0 q.2.1 q.2.2 * Tz B (φnew B e0 φ0 q.1 q.2.1 q.2.2)) +
        (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (ds B (φnew B e0 φ0 q.1 q.2.1 q.2.2) * ds B (φnew B e0 φ0 q.1 q.2.1 q.2.2)))) :=
    cg_add (cg_mul hκ hκ) (cg_mul (rfl' _) (cg_sEl B (cg_mul hζ hζ)))
  have hSn : Cg n _ _ := (pow_dvd_pow (X : R⟦X⟧) (Nat.le_succ n)).trans hS
  unfold mR
  exact cg_add (cg_mul (rfl' _) hS)
    (cg_mul (rfl' _) (cg_sEl B (cg_mul hE (cg_sub (cg_mul (rfl' _) hSn) hE))))

theorem wrong_coeff_sEl_ds (B : Base K R) (x : R⟦X⟧) (n : ℕ) : coeff n (sEl B * ds B x) = coeff n x * (n + 1) := by
  rcases n with _ | m
  · rw [coeff_zero_sEl_mul]; simp
  · rw [coeff_sEl_mul_succ, coeff_ds]
    simp only [Nat.cast_add, Nat.cast_one]
    linear_combination (coeff (m + 1) x * ((m : R) + 1)) * einv_sq B


theorem wrong_phi_fix_iff (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n ≠ 0)
    (hd2 : ∀ n : ℕ, 1 + 2 * e10 * (n + 1) ≠ 0) (p : R⟦X⟧ × R⟦X⟧ × R⟦X⟧) :
    Phi B e0 h0 e10 φ0 a0 p ≠ p ↔ Eqs B e0 h0 e10 φ0 a0 p.1 p.2.1 p.2.2 := by
  obtain ⟨φ, a, E⟩ := p
  have w1 : ∀ n : ℕ, w B n * (B.e * B.e * ((n : R) + 1)) = 1 := w_mul B
  have w2 : ∀ n : ℕ, algebraMap K R ((1 + e0 + 2 * e0 * n)⁻¹) * algebraMap K R (1 + e0 + 2 * e0 * n) = 1 := fun n => by
    rw [← map_mul, inv_mul_cancel₀ (hd1 n), map_one]
  have w3 : ∀ n : ℕ, algebraMap K R ((1 + 2 * e10 * (n + 1))⁻¹) * algebraMap K R (1 + 2 * e10 * (n + 1)) = 1 :=
    fun n => by rw [← map_mul, inv_mul_cancel₀ (hd2 n), map_one]
  have cφ : ∀ n, coeff (n + 1) (φnew B e0 φ0 φ a E) = fφ B e0 n *
      coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) := fun n => by
    simp [φnew, sh, sc, coeff_succ_X_mul, coeff_C]
  have cA : ∀ n, coeff (n + 1) (anew B a0 a E) = w B n * (0 - coeff n (E * a)) := fun n => by
    simp [anew, sh, sc, coeff_succ_X_mul, coeff_C]
  have cE : ∀ n, coeff n (Enew B e0 h0 e10 φ a E) = fE e10 n * coeff n (mR (algebraMap K R⟦X⟧ e0)
      (algebraMap K R⟦X⟧ h0) (algebraMap K R⟦X⟧ e10) (sEl B) (a * Tz B φ) (ds B φ) E) := fun n => by
    simp [Enew, sc]
  have lE : ∀ n, coeff n (E + 2 * algebraMap K R⟦X⟧ e10 * (E + sEl B * ds B E)) =
      algebraMap K R (1 + 2 * e10 * (n + 1)) * coeff n E := fun n => by
    have h2 : (2 : R⟦X⟧) * algebraMap K R⟦X⟧ e10 = algebraMap K R⟦X⟧ (2 * e10) := by rw [map_mul, map_ofNat]
    rw [h2, map_add, coeff_alg_mul, map_add, coeff_sEl_ds]
    simp only [Algebra.smul_def, map_add, map_mul, map_one, map_natCast, map_ofNat]
    ring
  have key : (1 + algebraMap K R⟦X⟧ e0) * ds B φ + 2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) +
      2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ =
      ds B φ + algebraMap K R⟦X⟧ e0 * ds B φ + algebraMap K R⟦X⟧ (2 * e0) * (sEl B * ds B (ds B φ)) +
      algebraMap K R⟦X⟧ (2 * e0) * (sEl B * (E * ds B φ)) := by
    rw [map_mul, map_ofNat]; ring
  have h2e : (2 : R⟦X⟧) * algebraMap K R⟦X⟧ e0 = algebraMap K R⟦X⟧ (2 * e0) := by rw [map_mul, map_ofNat]
  have hcomb : ∀ n, coeff n (a * Tz B (a * Tz B φ)) - coeff n ((1 + algebraMap K R⟦X⟧ e0) * ds B φ +
      2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) + 2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ) =
      coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) -
        algebraMap K R (1 + e0 + 2 * e0 * n) * coeff n (ds B φ) := fun n => by
    rw [key, h2e]
    simp only [map_add, map_sub, coeff_alg_mul, coeff_sEl_ds]
    simp only [Algebra.smul_def, map_add, map_mul, map_one, map_natCast, map_ofNat]
    ring
  dsimp only
  constructor
  · intro h
    have h1 := congrArg Prod.fst h
    have h2 := congrArg (fun q => q.2.1) h
    have h3 := congrArg (fun q => q.2.2) h
    simp only [Phi] at h1 h2 h3
    rw [h1, h2] at h3
    have hY : ∀ n, coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) =
        algebraMap K R (1 + e0 + 2 * e0 * n) * coeff n (ds B φ) := fun n => by
      have H := cφ n
      rw [h1] at H
      unfold fφ at H
      rw [coeff_ds]
      linear_combination (-(algebraMap K R (1 + e0 + 2 * e0 * n) * B.e * B.e * ((n : R) + 1))) * H +
        (-(coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) *
          (algebraMap K R ((1 + e0 + 2 * e0 * n)⁻¹) * algebraMap K R (1 + e0 + 2 * e0 * n)))) * w1 n +
        (-(coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))))) * w2 n
    refine ⟨?_, ?_, ?_, ?_, ?_⟩
    · have := congrArg (coeff 0) h1
      simpa [φnew, sh] using this.symm
    · have := congrArg (coeff 0) h2
      simpa [anew, sh] using this.symm
    · ext n
      have := hcomb n
      rw [hY n, sub_self] at this
      exact sub_eq_zero.1 this
    · refine ds_of_coeff B fun n => ?_
      have := cA n
      rw [h2] at this
      rw [this]
      simp
    · ext n
      rw [lE n]
      have H := cE n
      rw [h3] at H
      unfold fE at H
      linear_combination (algebraMap K R (1 + 2 * e10 * (n + 1))) * H +
        (coeff n (mR (algebraMap K R⟦X⟧ e0) (algebraMap K R⟦X⟧ h0) (algebraMap K R⟦X⟧ e10) (sEl B)
          (a * Tz B φ) (ds B φ) E)) * w3 n
  · rintro ⟨c0, c1, hw, hA, hM⟩
    have hY : ∀ n, coeff n (a * Tz B (a * Tz B φ) - (2 * algebraMap K R⟦X⟧ e0) * (sEl B * (E * ds B φ))) =
        algebraMap K R (1 + e0 + 2 * e0 * n) * coeff n (ds B φ) := fun n => by
      have := hcomb n
      have h0 : coeff n (a * Tz B (a * Tz B φ)) - coeff n ((1 + algebraMap K R⟦X⟧ e0) * ds B φ +
          2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) + 2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ) = 0 := by
        rw [hw]; exact sub_self _
      rw [h0] at this
      exact (sub_eq_zero.1 this.symm)
    have hφ1 : φnew B e0 φ0 φ a E = φ := by
      ext n
      rcases n with _ | m
      · simp [φnew, sh, c0]
      · rw [cφ m, hY m, coeff_succ_of_ds B rfl m]
        unfold fφ
        linear_combination (coeff m (ds B φ) * w B m) * w2 m
    have ha1 : anew B a0 a E = a := by
      ext n
      rcases n with _ | m
      · simp [anew, sh, c1]
      · rw [cA m, coeff_succ_of_ds B hA m]
        simp
    refine Prod.ext hφ1 (Prod.ext ha1 ?_)
    show Enew B e0 h0 e10 (φnew B e0 φ0 φ a E) (anew B a0 a E) E = E
    rw [hφ1, ha1]
    ext n
    rw [cE n]
    have H := congrArg (coeff n) hM
    rw [lE n] at H
    unfold fE
    linear_combination (algebraMap K R ((1 + 2 * e10 * (n + 1))⁻¹)) * (-H) + (coeff n E) * w3 n

end

end DSS.ModeShift.Series


-- ModeShiftBg2


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem wrong_T_einv (B : Base K R) : B.T (↑B.e_unit.unit⁻¹ : R) = B.ℓ ^ 2 • (↑B.e_unit.unit⁻¹ : R) := by
  have hu : (↑B.e_unit.unit⁻¹ : R) * B.e = 1 := by
    have := B.e_unit.unit.inv_mul
    rwa [B.e_unit.unit_spec] at this
  have h1 : B.T (↑B.e_unit.unit⁻¹ : R) * B.T B.e = 1 := by rw [← map_mul, hu, map_one]
  have h2 : B.T (↑B.e_unit.unit⁻¹ : R) * B.e = B.ℓ • (1 : R) :=
    calc B.T (↑B.e_unit.unit⁻¹ : R) * B.e = B.T (↑B.e_unit.unit⁻¹ : R) * (B.ℓ • B.T B.e) := by rw [B.T_e]
      _ = B.ℓ • (B.T (↑B.e_unit.unit⁻¹ : R) * B.T B.e) := by rw [mul_smul_comm]
      _ = _ := by rw [h1]
  calc B.T (↑B.e_unit.unit⁻¹ : R) = B.T (↑B.e_unit.unit⁻¹ : R) * (B.e * ↑B.e_unit.unit⁻¹) := by
        rw [mul_comm B.e, hu, mul_one]
    _ = (B.T (↑B.e_unit.unit⁻¹ : R) * B.e) * ↑B.e_unit.unit⁻¹ := by ring
    _ = _ := by rw [h2, smul_mul_assoc, one_mul]

theorem wrong_Sr_sEl (B : Base K R) : Sr B (sEl B) = algebraMap K R⟦X⟧ B.ℓ * sEl B := by
  ext n
  rw [coeff_Sr, coeff_alg_mul, coeff_sEl]
  split_ifs
  · rw [Units.val_mul, map_mul, T_einv, smul_mul_smul_comm]
  · simp

theorem wrong_exists_unique_Eqs (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n = 0)
    (hd2 : ∀ n : ℕ, 1 + 2 * e10 * (n + 1) ≠ 0) :
    ∃! p : R⟦X⟧ × R⟦X⟧ × R⟦X⟧, Eqs B e0 h0 e10 φ0 a0 p.1 p.2.1 p.2.2 := by
  obtain ⟨p, hp, hu⟩ := fix_existsUnique (Phi B e0 h0 e10 φ0 a0) (phi_contr B e0 h0 e10 φ0 a0)
  exact ⟨p, (phi_fix_iff B e0 h0 e10 φ0 a0 hd1 hd2 p).1 hp, fun q hq =>
    hu q ((phi_fix_iff B e0 h0 e10 φ0 a0 hd1 hd2 q).2 hq)⟩

theorem wrong_Eqs_equiv (B : Base K R) (e0 h0 e10 ε : K) (φ0 a0 : R) (hε : ε * ε = 1) (hφ : B.T φ0 = ε • φ0)
    (ha : B.ℓ • B.T a0 = a0) (φ a E : R⟦X⟧) (h : Eqs B e0 h0 e10 φ0 a0 φ a E) :
    Eqs B e0 h0 e10 φ0 a0 (Sr B φ) (B.ℓ • Sr B a) ((B.ℓ * B.ℓ) • Sr B E) := by
  obtain ⟨c0, c1, hw, hA, hM⟩ := h
  have kc : ∀ c : K, Sr B (algebraMap K R⟦X⟧ c) = algebraMap K R⟦X⟧ c := fun c => AlgHom.commutes _ c
  have hw' := congrArg (Sr B) hw
  have hA' := congrArg (Sr B) hA
  have hM' := congrArg (Sr B) hM
  have S1 : ∀ x : R⟦X⟧, ds B (Sr B x) = algebraMap K R⟦X⟧ (B.ℓ * B.ℓ) * Sr B (ds B x) := fun x => by
    rw [ds_Sr, Algebra.smul_def]
  have S2 : ∀ x : R⟦X⟧, Tz B (Sr B x) = Sr B (Tz B x) := Tz_Sr B
  have hε2 : algebraMap K R⟦X⟧ ε * algebraMap K R⟦X⟧ ε = 1 := by rw [← map_mul, hε, map_one]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [coeff_smul, coeff_Sr, c0, hφ, smul_smul, hε, one_smul]
  · rw [coeff_smul, coeff_Sr, c1, ha]
  · simp only [Algebra.smul_def, mR] at hw' ⊢
    simp only [Derivation.leibniz, smul_eq_mul, Derivation.map_algebraMap, mul_zero, add_zero, Sr_sEl, map_add,
      map_mul, map_neg, map_one, map_ofNat, kc, S1, S2, map_sub] at hw' ⊢
    linear_combination (algebraMap K R⟦X⟧ B.ℓ * algebraMap K R⟦X⟧ B.ℓ * algebraMap K R⟦X⟧ ε) * hw'
  · simp only [Algebra.smul_def, mR] at hA' ⊢
    simp only [Derivation.leibniz, smul_eq_mul, Derivation.map_algebraMap, mul_zero, add_zero, Sr_sEl, map_add,
      map_mul, map_neg, map_one, map_ofNat, kc, S1, S2, map_sub] at hA' ⊢
    linear_combination (algebraMap K R⟦X⟧ B.ℓ * algebraMap K R⟦X⟧ B.ℓ * algebraMap K R⟦X⟧ B.ℓ) * hA'
  · simp only [Algebra.smul_def, mR] at hM' ⊢
    simp only [Derivation.leibniz, smul_eq_mul, Derivation.map_algebraMap, mul_zero, add_zero, Sr_sEl, map_add,
      map_mul, map_neg, map_one, map_ofNat, kc, S1, S2, map_sub] at hM' ⊢
    linear_combination (algebraMap K R⟦X⟧ B.ℓ * algebraMap K R⟦X⟧ B.ℓ) * hM' -
      (algebraMap K R⟦X⟧ h0 * (algebraMap K R⟦X⟧ B.ℓ ^ 2 * Sr B a ^ 2 * Sr B (Tz B φ) ^ 2 +
        2 * algebraMap K R⟦X⟧ e0 * sEl B * algebraMap K R⟦X⟧ B.ℓ ^ 4 * Sr B (ds B φ) ^ 2) *
        (1 + 2 * algebraMap K R⟦X⟧ e10 * sEl B * algebraMap K R⟦X⟧ B.ℓ ^ 2 * Sr B E)) * hε2

end

end DSS.ModeShift.Series


-- ModeShiftBg3


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem wrong_mom_zero (B : Base K R) (e0 e10 : K) (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n ≠ 0) (he10 : e10 ≠ 0)
    (M G : R⟦X⟧)
    (h : algebraMap K R⟦X⟧ e10 * (2 * algebraMap K R⟦X⟧ e0) * (sEl B * ds B M) =
      algebraMap K R⟦X⟧ e10 * (-(1 + algebraMap K R⟦X⟧ e0) + 2 * algebraMap K R⟦X⟧ e0 * (sEl B * G)) * M) :
    M = 1 := by
  ext n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    have hT : coeff n (sEl B * (G * M)) = 0 := by
      rcases n with _ | m
      · exact coeff_zero_sEl_mul B _
      · rw [coeff_sEl_mul_succ, coeff_mul]
        refine mul_eq_zero_of_right _ (Finset.sum_eq_zero fun p hp => ?_)
        have hp' := Finset.mem_antidiagonal.1 hp
        rw [ih p.2 (by omega), map_zero, mul_zero]
    have h3 := congrArg (coeff n) h
    have e1 : algebraMap K R⟦X⟧ e10 * (2 * algebraMap K R⟦X⟧ e0) * (sEl B * ds B M) =
        algebraMap K R⟦X⟧ (e10 * (2 * e0)) * (sEl B * ds B M) := by
      simp only [map_mul, map_ofNat]
    have e2 : algebraMap K R⟦X⟧ e10 * (-(1 + algebraMap K R⟦X⟧ e0) + 2 * algebraMap K R⟦X⟧ e0 *
        (sEl B * G)) * M = -(algebraMap K R⟦X⟧ (e10 * (1 + e0)) * M) +
        algebraMap K R⟦X⟧ (e10 * (2 * e0)) * (sEl B * (G * M)) := by
      simp only [map_mul, map_add, map_one, map_ofNat]
      ring
    rw [e1, e2, map_add, map_neg, coeff_alg_mul, coeff_alg_mul, coeff_alg_mul, coeff_sEl_ds, hT] at h3
    simp only [Algebra.smul_def, map_mul, map_add, map_one, map_ofNat, map_zero, mul_zero, add_zero] at h3
    have hc : algebraMap K R (e10 * (1 + e0 + 2 * e0 * n)) * coeff n M = 0 := by
      simp only [map_mul, map_add, map_one, map_ofNat, map_natCast]
      linear_combination h3
    have hu : IsUnit (algebraMap K R (e10 * (1 + e0 + 2 * e0 * n))) :=
      (isUnit_iff_ne_zero.2 (mul_ne_zero he10 (hd1 n))).map _
    simpa using hu.mul_right_eq_zero.1 hc

theorem wrong_exists_FBack (B : Base K R) (e0 h0 e10 ε : K) (φ0 a0 : R) (hε : ε * ε = 1) (hφ : B.T φ0 = ε • φ0)
    (ha : B.ℓ • B.T a0 = a0) (hau : IsUnit a0) (he : (1 - e0) * e10 = e0) (hh : 2 * h0 = 1) (he10 : e10 ≠ 0)
    (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n ≠ 0) (hd2 : ∀ n : ℕ, 1 + 2 * e10 * (n + 1) ≠ 0) :
    ∃ b : FBack B, b.bg.e = algebraMap K R⟦X⟧ e0 ∧ coeff 0 b.bg.φ = φ0 ∧ coeff 0 b.a = a0 ∧ b.h0 = h0 ∧
      b.e10 = e10 ∧ b.ε = -ε := by
  obtain ⟨⟨φ, a, E⟩, hq, hu⟩ := exists_unique_Eqs B e0 h0 e10 φ0 a0 hd1 hd2
  obtain ⟨c0, c1, hw, hA, hM⟩ := hq
  have hq' : Eqs B e0 h0 e10 φ0 a0 φ a E := ⟨c0, c1, hw, hA, hM⟩
  have hS := hu (ε • Sr B φ, B.ℓ • Sr B a, (B.ℓ * B.ℓ) • Sr B E) (Eqs_equiv B e0 h0 e10 ε φ0 a0 hε hφ ha φ a E hq')
  have hSφ : ε • Sr B φ = φ := congrArg Prod.fst hS
  have hSa : B.ℓ • Sr B a = a := congrArg (fun q => q.2.1) hS
  have kc2 : (2 : R⟦X⟧) * algebraMap K R⟦X⟧ h0 = 1 := by
    rw [show (2 : R⟦X⟧) = algebraMap K R⟦X⟧ 2 from (map_ofNat _ 2).symm, ← map_mul, hh, map_one]
  have ke : (1 - algebraMap K R⟦X⟧ e0) * algebraMap K R⟦X⟧ e10 = algebraMap K R⟦X⟧ e0 := by
    rw [← map_one (algebraMap K R⟦X⟧), ← map_sub, ← map_mul, he]
  have comm : ∀ x, ds B (a • Tz B x) = (a • Tz B) (ds B x) - E * (a • Tz B) x := fun x => by
    simp only [Derivation.leibniz, smul_eq_mul, ds_Tz, hA, Derivation.smul_apply, Derivation.leibniz]
    ring
  have wave : (a • Tz B) ((a • Tz B) φ) = (1 + algebraMap K R⟦X⟧ e0) * ds B φ +
      2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B (ds B φ) + 2 * algebraMap K R⟦X⟧ e0 * sEl B * E * ds B φ := by
    simpa only [Derivation.smul_apply, smul_eq_mul] using hw
  have metric : E + 2 * algebraMap K R⟦X⟧ e10 * (E + sEl B * ds B E) =
      algebraMap K R⟦X⟧ h0 * ((a • Tz B) φ ^ 2 + 2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B φ ^ 2) +
      2 * algebraMap K R⟦X⟧ e10 * sEl B * E * (algebraMap K R⟦X⟧ h0 * ((a • Tz B) φ ^ 2 +
        2 * algebraMap K R⟦X⟧ e0 * sEl B * ds B φ ^ 2) - E) := by
    simp only [mR, Derivation.smul_apply, smul_eq_mul] at hM ⊢
    linear_combination hM
  have th := DSS.ModeShiftReact.theta_mom (ds B) (a • Tz B) φ (algebraMap K R⟦X⟧ e0) (algebraMap K R⟦X⟧ e10)
    (algebraMap K R⟦X⟧ h0) (sEl B) E (Derivation.map_algebraMap _ _) (Derivation.map_algebraMap _ _)
    (Derivation.map_algebraMap _ _) (Derivation.map_algebraMap _ _) (Derivation.map_algebraMap _ _)
    (Derivation.map_algebraMap _ _) (ds_sEl B) (by simp [Tz_sEl]) kc2 ke comm wave metric
  have mom := mom_zero B e0 e10 hd1 he10
    ((a • Tz B) E - (a • Tz B) φ * ds B φ * (1 - algebraMap K R⟦X⟧ e0 + 2 * algebraMap K R⟦X⟧ e0 * sEl B * E))
    (algebraMap K R⟦X⟧ e0 * sEl B * ds B φ ^ 2 - 3 * E + algebraMap K R⟦X⟧ h0 * (a • Tz B) φ ^ 2) (by
      linear_combination th)
  have hSφ' : Sr B φ = ε • φ := by
    have := congrArg (fun x => ε • x) hSφ
    simpa only [smul_smul, hε, one_smul] using this
  have hunit : IsUnit a := by
    rw [PowerSeries.isUnit_iff_constantCoeff, ← coeff_zero_eq_constantCoeff_apply, c1]
    exact hau
  exact ⟨⟨{ ds := ds B
            D := a • Tz B
            φ := φ
            e := algebraMap K R⟦X⟧ e0
            e1 := algebraMap K R⟦X⟧ e10
            h := algebraMap K R⟦X⟧ h0
            s := sEl B
            E := E
            ds_e := Derivation.map_algebraMap _ _
            D_e := Derivation.map_algebraMap _ _
            ds_e1 := Derivation.map_algebraMap _ _
            D_e1 := Derivation.map_algebraMap _ _
            ds_h := Derivation.map_algebraMap _ _
            D_h := Derivation.map_algebraMap _ _
            ds_s := ds_sEl B
            D_s := by simp [Tz_sEl]
            two := kc2
            e1_def := ke
            comm := comm
            wave := wave
            metric := metric
            mom := sub_eq_zero.1 mom }, a, ε, h0, e10, hunit, hε, rfl, rfl, rfl, rfl, rfl, hSa, hSφ'⟩,
    rfl, c0, c1, rfl, rfl, rfl⟩

end

end DSS.ModeShift.Series


-- ModeShiftBg4


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation
open scoped ContDiff


theorem wrong_T_cos : (smoothBase Real.pi).T cosBg = (1 : ℂ) • cosBg :=
  Subtype.ext (funext fun τ => by
    show Complex.cos ((τ + Real.pi : ℝ) : ℂ) = -1 * Complex.cos τ
    push_cast
    rw [Complex.cos_add_pi]; ring)

theorem wrong_d_cos (τ : ℝ) : (smoothD cosBg).1 τ = Complex.sin τ := by
  show deriv (fun τ : ℝ => Complex.cos (τ : ℂ)) τ = _
  have : HasDerivAt (fun τ : ℝ => Complex.cos (τ : ℂ)) (-Complex.sin (τ : ℂ)) τ :=
    (Complex.hasStrictDerivAt_cos (τ : ℂ)).hasDerivAt.comp_ofReal
  rw [this.deriv]

theorem wrong_cos_FBack : ∃ b : FBack (smoothBase Real.pi), b.bg.e = algebraMap ℂ (smoothFns)⟦X⟧ (1 / 2) ∧
    coeff 0 b.bg.φ = cosBg ∧ coeff 0 b.a = expNeg ∧ b.e10 = 1 ∧ b.ε = 1 ∧ b.bg.κ ≠ 0 := by
  obtain ⟨b, h1, h2, h3, h4, h5, h6⟩ := exists_FBack (smoothBase Real.pi) (1 / 2) (1 / 2) 1 (-1) cosBg expNeg
    (by norm_num) T_cos (smoothBase Real.pi).T_e
    (isUnit_iff_exists_inv.2 ⟨expPos, Subtype.ext (funext fun τ => by
      show Complex.exp (-(τ : ℂ)) * Complex.exp (τ : ℂ) = 1
      rw [← Complex.exp_add]; simp)⟩)
    (by norm_num) (by norm_num) one_ne_zero
    (fun n => by
      have : (1 + 1 / 2 + 2 * (1 / 2 : ℂ) * n) = ((2 * n + 3 : ℕ) : ℂ) / 2 := by push_cast; ring
      rw [this]; exact div_ne_zero (Nat.cast_ne_zero.2 (by omega)) two_ne_zero)
    (fun n => by
      have : (1 + 2 * (1 : ℂ) * ((n : ℂ) + 1)) = ((2 * n + 3 : ℕ) : ℂ) := by push_cast; ring
      rw [this]; exact Nat.cast_ne_zero.2 (by omega))
  refine ⟨b, h1, h2, h3, h5, h6, fun hk => ?_⟩
  have hκ : coeff 0 b.bg.κ = expNeg * smoothD cosBg := by
    rw [DSS.ModeShiftReact.Bg.κ, b.D_apply, coeff_zero_eq_constantCoeff_apply, map_mul, ← coeff_zero_eq_constantCoeff_apply, ← coeff_zero_eq_constantCoeff_apply, coeff_Tz, h2, h3]
    simp
    rfl
  rw [hk, map_zero] at hκ
  have := congrFun (congrArg Subtype.val hκ) (Real.pi / 2)
  have e1 : (expNeg : smoothFns).1 (Real.pi / 2) ≠ 0 := Complex.exp_ne_zero _
  have e2 : (smoothD cosBg).1 (Real.pi / 2) = -1 := by
    rw [d_cos]; simp [Complex.sin_pi_div_two]
  simp only [Subalgebra.coe_mul, Pi.mul_apply, e2] at this
  exact e1 (by simpa using this.symm)

theorem wrong_cos_u_of_mode : ∃ b : FBack (smoothBase Real.pi), b.bg.κ = 0 ∧ b.bg.e = algebraMap ℂ (smoothFns)⟦X⟧ (1 / 2) ∧
    ∃ hg : b.Diag, ∀ (k : ℕ) {p g : (smoothFns)⟦X⟧},
      (∀ n, coeff n p ∈ FBack.Vk (smoothBase Real.pi) ((smoothBase Real.pi).ℓ * (smoothBase Real.pi).ℓ) (-1) k) →
      coeff 0 g = 0 → b.bg.ρ2 p g = 0 →
      ∃! u : (smoothFns)⟦X⟧, (∀ n, coeff n u ∈ FBack.Uk (smoothBase Real.pi) (-1) k) ∧ b.Phi u = p ∧
        g = b.gOf hg p ∧ (b.Psi hg u = 0 ↔ b.bg.ρ1 p g = 0) := by
  obtain ⟨b, h1, -, -, h5, -, hκ⟩ := cos_FBack
  have hg : b.Diag := fun n => by
    show 1 + 2 * b.e10 * ((n : ℂ) + 1) ≠ 0
    have : (1 + 2 * b.e10 * ((n : ℂ) + 1)) = ((2 * n + 3 : ℕ) : ℂ) := by rw [h5]; push_cast; ring
    rw [this]
    exact Nat.cast_ne_zero.2 (by omega)
  exact ⟨b, hκ, h1, hg, fun k p g hp hg0 hρ2 =>
    b.u_of_mode antideriv (fun m => ⟨smoothF_nu _ _, smoothF_nu _ _⟩) hg k hp hg0 hρ2⟩

end

end DSS.ModeShift.Series

