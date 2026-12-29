import DSS.ModeShiftBg2
import Mathlib.RingTheory.PowerSeries.Inverse

/-!
# The momentum constraint holds on the series solution (#1329, piece 6)

`theta_mom` gives e₁ 2 e s ∂_s M = e₁ (−(1 + e) + 2 e s G) M for the defect M of the momentum relation. Its
coefficient n is e₁ (1 + e + 2 e n) M_n = 2 e₁ e (s G M)_n, and (s G M)_n involves only M_{<n}, so M = 0 by strong
induction (needs e₁ ≠ 0 and 1 + e + 2 e n ≠ 0).
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem mom_zero (B : Base K R) (e0 e10 : K) (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n ≠ 0) (he10 : e10 ≠ 0)
    (M G : R⟦X⟧)
    (h : algebraMap K R⟦X⟧ e10 * (2 * algebraMap K R⟦X⟧ e0) * (sEl B * ds B M) =
      algebraMap K R⟦X⟧ e10 * (-(1 + algebraMap K R⟦X⟧ e0) + 2 * algebraMap K R⟦X⟧ e0 * (sEl B * G)) * M) :
    M = 0 := by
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

theorem exists_FBack (B : Base K R) (e0 h0 e10 ε : K) (φ0 a0 : R) (hε : ε * ε = 1) (hφ : B.T φ0 = ε • φ0)
    (ha : B.ℓ • B.T a0 = a0) (hau : IsUnit a0) (he : (1 - e0) * e10 = e0) (hh : 2 * h0 = 1) (he10 : e10 ≠ 0)
    (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n ≠ 0) (hd2 : ∀ n : ℕ, 1 + 2 * e10 * (n + 1) ≠ 0) :
    ∃ b : FBack B, b.bg.e = algebraMap K R⟦X⟧ e0 ∧ coeff 0 b.bg.φ = φ0 ∧ coeff 0 b.a = a0 ∧ b.h0 = h0 ∧
      b.e10 = e10 ∧ b.ε = ε := by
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
