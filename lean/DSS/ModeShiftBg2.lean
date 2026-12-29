import DSS.ModeShiftBg

/-!
# Equivariance and uniqueness of the finite-e background (#1329, piece 6)

The change of scale S (the shift T of τ on every coefficient) carries a solution (φ, a, E) of the relations to
(ε S φ, ℓ S a, ℓ² S E), a solution with the same data at s = 0 when T φ₀ = ε φ₀ and ℓ T a₀ = a₀ (ε² = 1). The
solution is unique (`ModeShiftBg`), so S φ = ε φ, ℓ S a = a and ℓ² S E = E: the periodicity of the background that
`FBack` asks for is a consequence of the periodicity of the data.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem T_einv (B : Base K R) : B.T (↑B.e_unit.unit⁻¹ : R) = B.ℓ • (↑B.e_unit.unit⁻¹ : R) := by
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

theorem Sr_sEl (B : Base K R) : Sr B (sEl B) = algebraMap K R⟦X⟧ (B.ℓ * B.ℓ) * sEl B := by
  ext n
  rw [coeff_Sr, coeff_alg_mul, coeff_sEl]
  split_ifs
  · rw [Units.val_mul, map_mul, T_einv, smul_mul_smul_comm]
  · simp

theorem exists_unique_Eqs (B : Base K R) (e0 h0 e10 : K) (φ0 a0 : R) (hd1 : ∀ n : ℕ, 1 + e0 + 2 * e0 * n ≠ 0)
    (hd2 : ∀ n : ℕ, 1 + 2 * e10 * (n + 1) ≠ 0) :
    ∃! p : R⟦X⟧ × R⟦X⟧ × R⟦X⟧, Eqs B e0 h0 e10 φ0 a0 p.1 p.2.1 p.2.2 := by
  obtain ⟨p, hp, hu⟩ := fix_existsUnique (Phi B e0 h0 e10 φ0 a0) (phi_contr B e0 h0 e10 φ0 a0)
  exact ⟨p, (phi_fix_iff B e0 h0 e10 φ0 a0 hd1 hd2 p).1 hp, fun q hq =>
    hu q ((phi_fix_iff B e0 h0 e10 φ0 a0 hd1 hd2 q).2 hq)⟩

theorem Eqs_equiv (B : Base K R) (e0 h0 e10 ε : K) (φ0 a0 : R) (hε : ε * ε = 1) (hφ : B.T φ0 = ε • φ0)
    (ha : B.ℓ • B.T a0 = a0) (φ a E : R⟦X⟧) (h : Eqs B e0 h0 e10 φ0 a0 φ a E) :
    Eqs B e0 h0 e10 φ0 a0 (ε • Sr B φ) (B.ℓ • Sr B a) ((B.ℓ * B.ℓ) • Sr B E) := by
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
