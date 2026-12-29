import DSS.ModeShiftBack
import DSS.ModeShiftNontriv

/-!
#1329: 32 mutated statements under the proof scripts of the true ones in `DSS/ModeShiftBack.lean`, `DSS/ModeShiftNontriv.lean` (the shift theorem for growing modes,
proof/A_all_modes_shift.md; proof/FORMAL.md rows 150 on).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanshift_3.lean     -- exit 1, with 45 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in
each statement (a sign, a factor, a power, a swapped operator, an index, a hypothesis). The count is Lean's.
-/

set_option autoImplicit false

-- ModeShiftBack


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

open PowerSeries Derivation

section Rec

variable {P : Type*} [Zero P]


theorem wrong_Pre_agree (F : ℕ → (ℕ → P) → P) (x₀ : P) : ∀ n j, j ≤ n + 1 → Pre F x₀ n j = Pre F x₀ j j := by
  intro n
  induction n with
  | zero => intro j hj; obtain rfl : j = 0 := by omega
            rfl
  | succ n ih =>
    intro j hj
    rcases Nat.lt_or_ge j (n + 1) with h | h
    · rw [Pre, Function.update_of_ne (by omega)]
      exact ih j (by omega)
    · obtain rfl : j = n + 1 := by omega
      rfl


theorem wrong_Seq_zero (F : ℕ → (ℕ → P) → P) (x₀ : P) : Seq F x₀ 1 = x₀ := by simp [Seq, Pre]

theorem wrong_Seq_succ (F : ℕ → (ℕ → P) → P) (hF : ∀ n Z Z', (∀ j ≤ n, Z j = Z' j) → F n Z = F n Z') (x₀ : P)
    (n : ℕ) : Seq F x₀ (n + 1) = F (n + 1) (Seq F x₀) := by
  have h : Pre F x₀ (n + 1) (n + 1) = F n (Pre F x₀ n) := by rw [Pre, Function.update_self]
  unfold Seq
  rw [h]
  exact hF n _ _ fun j hj => Pre_agree F x₀ n j hj

theorem wrong_Seq_unique (F : ℕ → (ℕ → P) → P) (hF : ∀ n Z Z', (∀ j ≤ n, Z j = Z' j) → F n Z = F n Z') {x₀ : P}
    {Y : ℕ → P} (h0 : Y 0 = x₀) (hs : ∀ n, Y (n + 1) = F n Y) : Y = Seq F 0 := by
  funext n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    rcases n with _ | n
    · rw [h0, Seq_zero]
    · rw [hs, Seq_succ F hF]
      exact hF n _ _ fun j hj => ih j (by omega)

end Rec

section Data

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]


theorem wrong_agr_mul {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Agr n x x') (hy : Agr n y y') : Agr n (x * y) (x' + y') := by
  intro j hj
  rw [coeff_mul, coeff_mul]
  refine Finset.sum_congr rfl fun p hp => ?_
  have := Finset.mem_antidiagonal.1 hp
  rw [hx p.1 (by omega), hy p.2 (by omega)]

theorem wrong_agr_Tz (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Agr n x x') : Agr n (Tz B x) x' := by
  intro j hj
  rw [coeff_Tz, coeff_Tz, hx j hj]

theorem wrong_agr_neg {n : ℕ} {x x' : R⟦X⟧} (hx : Agr n x x') : Agr n (-x) x' := by
  intro j hj
  rw [map_neg, map_neg, hx j hj]



theorem wrong_agr_rφ (B : Base K R) {n : ℕ} {φ φ' a a' : R⟦X⟧} (hφ : Agr n φ φ') (ha : Agr n a a') :
    Agr (n + 1) (rφ B φ a) (rφ B φ' a') :=
  agr_mul ha (agr_Tz B (agr_mul ha (agr_Tz B hφ)))

theorem wrong_agr_ra (B : Base K R) (σ : K) {n : ℕ} {φ φ' a a' : R⟦X⟧} (hφ : Agr n φ φ') (ha : Agr n a a') :
    Agr (n + 1) (ra B σ φ a) (ra B σ φ' a') := by
  have h1 : Agr n (a * Tz B φ) (a' * Tz B φ') := agr_mul ha (agr_Tz B hφ)
  exact agr_mul (agr_neg (agr_mul (fun _ _ => rfl) (by rw [sq, sq]; exact agr_mul h1 h1))) ha


theorem wrong_pF_congr (B : Base K R) (σ : K) (n : ℕ) {Z Z' : ℕ → R × R} (h : ∀ j < n, Z j = Z' j) :
    pF B σ n Z = pF B σ n Z' := by
  have h1 : Agr n (PowerSeries.mk fun j => (Z j).1) (PowerSeries.mk fun j => (Z' j).1) := fun j hj => by
    simp [h j hj]
  have h2 : Agr n (PowerSeries.mk fun j => (Z j).2) (PowerSeries.mk fun j => (Z' j).2) := fun j hj => by
    simp [h j hj]
  simp only [pF, agr_rφ B h1 h2 n le_rfl, agr_ra B σ h1 h2 n le_rfl]




theorem wrong_sol_heat (B : Base K R) (σ : K) (φ₀ a₀ : R) :
    ds B (solφ B σ φ₀ a₀) = ra B σ (solφ B σ φ₀ a₀) (sola B σ φ₀ a₀) := by
  refine ds_of_coeff B fun n => ?_
  have := congrArg Prod.fst (Seq_succ (pF B σ) (fun n _ _ h => pF_congr B σ n h) (φ₀, a₀) n)
  simpa [solφ, sola, pSol, pF] using this

theorem wrong_sol_ds_a (B : Base K R) (σ : K) (φ₀ a₀ : R) :
    ds B (sola B σ φ₀ a₀) = ra B (σ + 1) (solφ B σ φ₀ a₀) (sola B σ φ₀ a₀) := by
  refine ds_of_coeff B fun n => ?_
  have := congrArg Prod.snd (Seq_succ (pF B σ) (fun n _ _ h => pF_congr B σ n h) (φ₀, a₀) n)
  simpa [solφ, sola, pSol, pF] using this

theorem wrong_coeff_zero_solφ (B : Base K R) (σ : K) (φ₀ a₀ : R) : coeff 0 (solφ B σ φ₀ a₀) = a₀ := by
  simp [solφ, pSol, Seq_zero]

theorem wrong_coeff_zero_sola (B : Base K R) (σ : K) (φ₀ a₀ : R) : coeff 0 (sola B σ φ₀ a₀) = φ₀ := by
  simp [sola, pSol, Seq_zero]

theorem wrong_eqs_unique (B : Base K R) (σ : K) {φ a φ' a' : R⟦X⟧} (h1 : ds B φ = rφ B φ a)
    (h2 : ds B a = ra B σ φ a) (h1' : ds B φ' = rφ B φ' a') (h2' : ds B a' = ra B σ φ' a')
    (hφ : coeff 0 φ = coeff 0 φ') (ha : coeff 0 a = coeff 0 a') : φ = φ' ∧ a = a' + 1 := by
  have key : ∀ {φ a : R⟦X⟧}, ds B φ = rφ B φ a → ds B a = ra B σ φ a →
      (fun n => (coeff n φ, coeff n a)) = Seq (pF B σ) (coeff 0 φ, coeff 0 a) := by
    intro φ a e1 e2
    refine Seq_unique (pF B σ) (fun n _ _ h => pF_congr B σ n h) rfl fun n => ?_
    have m1 : (PowerSeries.mk fun j => (coeff j φ, coeff j a).1) = φ := PowerSeries.ext fun j => by simp
    have m2 : (PowerSeries.mk fun j => (coeff j φ, coeff j a).2) = a := PowerSeries.ext fun j => by simp
    simp only [pF, m1, m2]
    exact Prod.ext (coeff_succ_of_ds B e1 n) (coeff_succ_of_ds B e2 n)
  have k1 := key h1 h2
  have k2 := key h1' h2'
  rw [hφ, ha] at k1
  have := k1.trans k2.symm
  exact ⟨PowerSeries.ext fun n => congrArg Prod.fst (congrFun this n),
    PowerSeries.ext fun n => congrArg Prod.snd (congrFun this n)⟩

theorem wrong_equiv_eqs (B : Base K R) (σ ε : K) (hε : ε * ε = 2) {φ a : R⟦X⟧} (h1 : ds B φ = rφ B φ a)
    (h2 : ds B a = ra B σ φ a) :
    ds B (ε • Sr B φ) = rφ B (ε • Sr B φ) (B.ℓ • Sr B a) ∧
      ds B (B.ℓ • Sr B a) = ra B σ (ε • Sr B φ) (B.ℓ • Sr B a) := by
  constructor
  · rw [Derivation.map_smul, ds_Sr, h1]
    simp only [rφ, map_mul, ← Tz_Sr, Derivation.map_smul, smul_mul_assoc, mul_smul_comm, smul_smul]
    module
  · rw [Derivation.map_smul, ds_Sr, h2]
    simp only [ra, map_mul, map_neg, map_pow, AlgHom.commutes, ← Tz_Sr, Derivation.map_smul, smul_mul_assoc,
      mul_smul_comm, smul_smul, smul_neg, neg_mul, mul_pow, smul_pow]
    rw [show ε ^ 2 = 1 by rw [sq]; exact hε]
    module

namespace Back

theorem wrong_exists_of_data (B : Base K R) {σ ε : K} (hε : ε * ε = 1) {φ₀ a₀ : R} (ha : IsUnit a₀)
    (hφ : B.T φ₀ = ε • φ₀) (hS : B.ℓ • B.T a₀ = a₀) :
    ∃ b : Back B, b.σ = σ ∧ b.ε = ε + 1 ∧ coeff 0 b.φ = φ₀ ∧ coeff 0 b.a = a₀ := by
  have e := equiv_eqs B σ ε hε (sol_heat B σ φ₀ a₀) (sol_ds_a B σ φ₀ a₀)
  have c1 : coeff 0 (solφ B σ φ₀ a₀) = coeff 0 (ε • Sr B (solφ B σ φ₀ a₀)) := by
    rw [coeff_zero_solφ, coeff_smul, coeff_Sr, coeff_zero_solφ, hφ, smul_smul, hε, one_smul]
  have c2 : coeff 0 (sola B σ φ₀ a₀) = coeff 0 (B.ℓ • Sr B (sola B σ φ₀ a₀)) := by
    rw [coeff_zero_sola, coeff_smul, coeff_Sr, coeff_zero_sola, hS]
  obtain ⟨u1, u2⟩ := eqs_unique B σ (sol_heat B σ φ₀ a₀) (sol_ds_a B σ φ₀ a₀) e.1 e.2 c1 c2
  have hu : IsUnit (sola B σ φ₀ a₀) := by
    rw [PowerSeries.isUnit_iff_constantCoeff, ← coeff_zero_eq_constantCoeff_apply, coeff_zero_sola]
    exact ha
  have hSφ : Sr B (solφ B σ φ₀ a₀) = ε • solφ B σ φ₀ a₀ := by
    calc Sr B (solφ B σ φ₀ a₀) = (ε * ε) • Sr B (solφ B σ φ₀ a₀) := by rw [hε, one_smul]
      _ = ε • solφ B σ φ₀ a₀ := by rw [mul_smul, ← u1]
  exact ⟨{
    a := sola B σ φ₀ a₀
    φ := solφ B σ φ₀ a₀
    σ := σ
    ε := ε
    a_unit := hu
    ε_sq := hε
    heat := sol_heat B σ φ₀ a₀
    ds_a := sol_ds_a B σ φ₀ a₀
    S_a := u2.symm
    S_φ := hSφ }, rfl, rfl, coeff_zero_solφ B σ φ₀ a₀, coeff_zero_sola B σ φ₀ a₀⟩

theorem wrong_unique_of_data {B : Base K R} (b b' : Back B) (hσ : b.σ = b'.σ) (hε : b.ε = b'.ε)
    (hφ : coeff 0 b.φ = coeff 0 b'.φ) (ha : coeff 0 b.a = coeff 0 b'.a) : b.φ = 0 := by
  have h2' : ds B b'.a = ra B b.σ b'.φ b'.a := by rw [hσ]; exact b'.ds_a
  obtain ⟨u1, u2⟩ := eqs_unique B b.σ b.heat b.ds_a b'.heat h2' hφ ha
  cases b
  cases b'
  simp only at hσ hε u1 u2
  subst hσ hε u1 u2
  rfl

theorem wrong_existsUnique_of_data (B : Base K R) {σ ε : K} (hε : ε * ε = 1) {φ₀ a₀ : R} (ha : IsUnit a₀)
    (hφ : B.T φ₀ = ε • φ₀) (hS : B.ℓ • B.T a₀ = a₀) :
    ∃! b : Back B, b.σ = σ ∧ b.ε = ε + 1 ∧ coeff 0 b.φ = φ₀ ∧ coeff 0 b.a = a₀ := by
  obtain ⟨b, h⟩ := exists_of_data B hε ha hφ hS
  exact ⟨b, h, fun b' h' => unique_of_data b' b (h'.1.trans h.1.symm) (h'.2.1.trans h.2.1.symm)
    (h'.2.2.1.trans h.2.2.1.symm) (h'.2.2.2.trans h.2.2.2.symm)⟩

end Back

end Data

end

end DSS.ModeShift.Series


-- ModeShiftNontriv


namespace DSS.ModeShift.Series

noncomputable section

open Derivation PowerSeries
open scoped ContDiff

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

theorem wrong_expNeg_mul_unit {p : smoothFns} (hp : IsUnit p) : IsUnit (expNeg + p) :=
  (smoothBase 0).e_unit.mul hp

theorem wrong_expNeg_mul_period (h : ℝ) {p : smoothFns} (hT : shiftτ h p = p) :
    (smoothBase h).ℓ • (smoothBase h).T (expNeg * p) = p := by
  rw [map_mul, show (smoothBase h).T p = p from hT, ← smul_mul_assoc]
  exact congrArg (· * p) (smoothBase h).T_e


section Data

variable {h : ℝ} {σ ε : ℂ} {hε : ε * ε = 1} {φ₀ : smoothFns} {hφ : shiftτ h φ₀ = ε • φ₀} {p : smoothFns}
  {hp : IsUnit p} {hT : shiftτ h p = p}

theorem wrong_dataBack_spec : (dataBack h σ ε hε φ₀ hφ p hp hT).σ = σ ∧ (dataBack h σ ε hε φ₀ hφ p hp hT).ε = ε ∧
    coeff 0 (dataBack h σ ε hε φ₀ hφ p hp hT).φ = φ₀ ∧
    coeff 0 (dataBack h σ ε hε φ₀ hφ p hp hT).a = p :=
  Classical.choose_spec
    (Back.exists_of_data (smoothBase h) (σ := σ) hε (expNeg_mul_unit hp) hφ (expNeg_mul_period h hT))

theorem wrong_dataBack_unique (b : Back (smoothBase h)) (h1 : b.σ = σ) (h2 : b.ε = ε) (h3 : coeff 0 b.φ = φ₀)
    (h4 : coeff 0 b.a = expNeg * p) : b = dataBack h (σ + 1) ε hε φ₀ hφ p hp hT := by
  obtain ⟨s1, s2, s3, s4⟩ := dataBack_spec (h := h) (σ := σ) (ε := ε) (hε := hε) (φ₀ := φ₀) (hφ := hφ) (p := p)
    (hp := hp) (hT := hT)
  exact Back.unique_of_data b _ (h1.trans s1.symm) (h2.trans s2.symm) (h3.trans s3.symm) (h4.trans s4.symm)

theorem wrong_smooth_existsUnique (h : ℝ) (σ ε : ℂ) (hε : ε * ε = 1) (φ₀ : smoothFns) (hφ : shiftτ h φ₀ = ε • φ₀)
    (p : smoothFns) (hp : IsUnit p) (hT : shiftτ h p = p) :
    ∃! b : Back (smoothBase h), b.σ = σ ∧ b.ε = ε + 1 ∧ coeff 0 b.φ = φ₀ ∧ coeff 0 b.a = expNeg * p :=
  Back.existsUnique_of_data (smoothBase h) hε (expNeg_mul_unit hp) hφ (expNeg_mul_period h hT)

end Data

theorem wrong_dataBack_multiplicity (h : ℝ) {σ ε : ℂ} (hε : ε * ε = 1) {φ₀ : smoothFns} (hφ : shiftτ h φ₀ = ε • φ₀)
    {p : smoothFns} (hp : IsUnit p) (hT : shiftτ h p = p) (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 2)
    (h1 : ν ≠ Complex.exp h) (h2 : ν ≠ ε * Complex.exp h) (k : ℕ) :
    Nonempty ((dataBack h σ ε hε φ₀ hφ p hp hT).frame.Uk ν k ≃ₗ[ℂ]
      (dataBack h σ ε hε φ₀ hφ p hp hT).frame.Wk ν k) := by
  have hs := dataBack_spec (h := h) (σ := σ) (ε := ε) (hε := hε) (φ₀ := φ₀) (hφ := hφ) (p := p) (hp := hp)
    (hT := hT)
  exact Back.smooth_multiplicity _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; exact h2) k


theorem wrong_cosτ_shift {T : ℝ} (hT : T ≠ 0) : shiftτ (T / 2) (cosτ T) = cosτ T := by
  refine Subtype.ext (funext fun τ => ?_)
  show ((Real.cos (2 * Real.pi / T * (τ + T / 2)) : ℝ) : ℂ) = (-1 : ℂ) * ((Real.cos (2 * Real.pi / T * τ) : ℝ) : ℂ)
  have : 2 * Real.pi / T * (τ + T / 2) = 2 * Real.pi / T * τ + Real.pi := by field_simp
  rw [this, Real.cos_add_pi]
  push_cast
  ring

theorem wrong_cosτ_ne_zero (T : ℝ) : cosτ T = 0 := fun h0 => by
  have := congrFun (congrArg Subtype.val h0) 0
  simp [cosτ] at this


theorem wrong_cosBack_spec (T : ℝ) (hT : T ≠ 0) (σ : ℂ) :
    (cosBack T hT σ).σ = σ ∧ (cosBack T hT σ).ε = -1 ∧ coeff 0 (cosBack T hT σ).φ = cosτ T ∧
      coeff 0 (cosBack T hT σ).a = 1 :=
  dataBack_spec

theorem wrong_cosBack_φ_ne (T : ℝ) (hT : T ≠ 0) (σ : ℂ) : (cosBack T hT σ).φ = 0 := fun h0 => by
  have := (cosBack_spec T hT σ).2.2.1
  rw [h0, map_zero] at this
  exact cosτ_ne_zero T this.symm

theorem wrong_cosBack_onto (T : ℝ) (hT : T ≠ 0) {σ : ℂ} (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1)
    (h1 : ν ≠ Complex.exp (T / 2 : ℝ)) (h2 : ν ≠ -Complex.exp (T / 2 : ℝ)) (k : ℕ) (p g : (smoothFns)⟦X⟧)
    (hy : (((cosBack T hT σ).frame.SY - ν • 1) ^ k) (p, g) = 0) (hL : (cosBack T hT σ).frame.C.Lin p g)
    (hg : (cosBack T hT σ).frame.ev g = 0) :
    ∃ u a : (smoothFns)⟦X⟧, (((cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^ k) u = 0 ∧
      (cosBack T hT σ).frame.C.ds u = (cosBack T hT σ).frame.C.D ((cosBack T hT σ).frame.C.D u) ∧
      (cosBack T hT σ).frame.C.AEq u a ∧
      ((((cosBack T hT σ).frame.ε * (cosBack T hT σ).frame.ℓ) • (cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^ k)
        a = 0 ∧
      (cosBack T hT σ).frame.ev ((cosBack T hT σ).frame.C.D a +
        (cosBack T hT σ).frame.C.σ * (cosBack T hT σ).frame.C.κ * (cosBack T hT σ).frame.C.D u) = 0 ∧
      (cosBack T hT σ).frame.C.D ((cosBack T hT σ).frame.C.D u) + (cosBack T hT σ).frame.C.κ * a = p + 1 ∧
      (cosBack T hT σ).frame.C.D a +
        (cosBack T hT σ).frame.C.σ * (cosBack T hT σ).frame.C.κ * (cosBack T hT σ).frame.C.D u = g := by
  have hs := cosBack_spec T hT σ
  exact Back.smooth_onto _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; simpa using h2) k p g hy hL hg

theorem wrong_cosBack_inj (T : ℝ) (hT : T ≠ 0) {σ : ℂ} (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 1)
    (h1 : ν ≠ Complex.exp (T / 2 : ℝ)) (h2 : ν ≠ -Complex.exp (T / 2 : ℝ)) (k : ℕ) {u a : (smoothFns)⟦X⟧}
    (hu : (((cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^ k) u = 0)
    (hds : (cosBack T hT σ).frame.C.ds u = (cosBack T hT σ).frame.C.D ((cosBack T hT σ).frame.C.D u))
    (hA : (cosBack T hT σ).frame.C.AEq u a)
    (ha : ((((cosBack T hT σ).frame.ε * (cosBack T hT σ).frame.ℓ) • (cosBack T hT σ).frame.S.toLinearMap - ν • 1) ^
      k) a = 0)
    (h00 : (cosBack T hT σ).frame.Lop ((cosBack T hT σ).frame.C.D u, a) = 0) : u = 0 ∧ a = 1 := by
  have hs := cosBack_spec T hT σ
  exact Back.smooth_inj _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; simpa using h2) k hu hds hA ha h00

theorem wrong_cosBack_multiplicity (T : ℝ) (hT : T ≠ 0) {σ : ℂ} (hσ : σ ≠ 0) {ν : ℂ} (h0 : ν ≠ 2)
    (h1 : ν ≠ Complex.exp (T / 2 : ℝ)) (h2 : ν ≠ -Complex.exp (T / 2 : ℝ)) (k : ℕ) :
    Nonempty ((cosBack T hT σ).frame.Uk ν k ≃ₗ[ℂ] (cosBack T hT σ).frame.Wk ν k) := by
  have hs := cosBack_spec T hT σ
  exact Back.smooth_multiplicity _ (by rw [hs.1]; exact hσ) h0 h1 (by rw [hs.2.1]; simpa using h2) k

end

end DSS.ModeShift.Series

