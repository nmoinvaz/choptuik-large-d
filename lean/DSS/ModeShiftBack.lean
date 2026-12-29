import DSS.ModeShiftSeries
import Mathlib.RingTheory.PowerSeries.Inverse

/-!
# A background from its data at s = 0 (#1329, third piece, item 1)

On formal series in z the two equations of the note,

  φ_s = D² φ   and   a_s = −σ (a ∂φ)² a   (the commutator [∂_s, D] = −σ κ² D, κ = a (∂_τ − 2 z ∂_z) φ),

give the coefficient n + 1 of φ and of a from the coefficients up to n (∂_s = e² ∂_z). So the data at s = 0, the
functions φ₀(τ) and a₀(τ), fix every coefficient. `Back.exists_of_data` builds the background from them, and
`Back.unique_of_data` says there is only one. The data must repeat under the half echo, `T φ₀ = ε φ₀` and
`ℓ T a₀ = a₀`, and a₀ must be a unit (a₀ is the free choice of c at s = 0, a₀ = −e^{−τ}/c(0, τ)); the periodicity of
every coefficient follows from the uniqueness. The frame of `ModeShiftSeries.lean` needs no change.

What this does not give: convergence in z. The series are formal, and for arbitrary data at s = 0 they may
diverge (the data of a real solution are special). Regularity at the center is not used: the data φ₀, a₀ are free
apart from the periodicity, and nothing here says that they come from a solution that is smooth at r = 0.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false

open PowerSeries Derivation

section Rec

variable {P : Type*} [Zero P]

/-- The prefixes of the sequence with x₀ at 0 and the value `F n Z` at n + 1 (`Z` the earlier values). -/
def Pre (F : ℕ → (ℕ → P) → P) (x₀ : P) : ℕ → ℕ → P
  | 0 => fun j => if j = 0 then x₀ else 0
  | n + 1 => Function.update (Pre F x₀ n) (n + 1) (F n (Pre F x₀ n))

theorem Pre_agree (F : ℕ → (ℕ → P) → P) (x₀ : P) : ∀ n j, j ≤ n → Pre F x₀ n j = Pre F x₀ j j := by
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

/-- The sequence. -/
def Seq (F : ℕ → (ℕ → P) → P) (x₀ : P) (n : ℕ) : P := Pre F x₀ n n

theorem Seq_zero (F : ℕ → (ℕ → P) → P) (x₀ : P) : Seq F x₀ 0 = x₀ := by simp [Seq, Pre]

theorem Seq_succ (F : ℕ → (ℕ → P) → P) (hF : ∀ n Z Z', (∀ j ≤ n, Z j = Z' j) → F n Z = F n Z') (x₀ : P)
    (n : ℕ) : Seq F x₀ (n + 1) = F n (Seq F x₀) := by
  have h : Pre F x₀ (n + 1) (n + 1) = F n (Pre F x₀ n) := by rw [Pre, Function.update_self]
  unfold Seq
  rw [h]
  exact hF n _ _ fun j hj => Pre_agree F x₀ n j hj

/-- A recursion that reads only earlier values has one solution. -/
theorem Seq_unique (F : ℕ → (ℕ → P) → P) (hF : ∀ n Z Z', (∀ j ≤ n, Z j = Z' j) → F n Z = F n Z') {x₀ : P}
    {Y : ℕ → P} (h0 : Y 0 = x₀) (hs : ∀ n, Y (n + 1) = F n Y) : Y = Seq F x₀ := by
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

/-- Two series agree in the coefficients up to n. -/
def Agr (n : ℕ) (x y : R⟦X⟧) : Prop := ∀ j ≤ n, coeff j x = coeff j y

theorem agr_mul {n : ℕ} {x x' y y' : R⟦X⟧} (hx : Agr n x x') (hy : Agr n y y') : Agr n (x * y) (x' * y') := by
  intro j hj
  rw [coeff_mul, coeff_mul]
  refine Finset.sum_congr rfl fun p hp => ?_
  have := Finset.mem_antidiagonal.1 hp
  rw [hx p.1 (by omega), hy p.2 (by omega)]

theorem agr_Tz (B : Base K R) {n : ℕ} {x x' : R⟦X⟧} (hx : Agr n x x') : Agr n (Tz B x) (Tz B x') := by
  intro j hj
  rw [coeff_Tz, coeff_Tz, hx j hj]

theorem agr_neg {n : ℕ} {x x' : R⟦X⟧} (hx : Agr n x x') : Agr n (-x) (-x') := by
  intro j hj
  rw [map_neg, map_neg, hx j hj]

/-- The right side of φ_s = D² φ, D = a (∂_τ − 2 z ∂_z). -/
def rφ (B : Base K R) (φ a : R⟦X⟧) : R⟦X⟧ := a * Tz B (a * Tz B φ)

/-- The right side of a_s = −σ (a ∂φ)² a. -/
def ra (B : Base K R) (σ : K) (φ a : R⟦X⟧) : R⟦X⟧ := -(algebraMap K R⟦X⟧ σ * (a * Tz B φ) ^ 2) * a

theorem agr_rφ (B : Base K R) {n : ℕ} {φ φ' a a' : R⟦X⟧} (hφ : Agr n φ φ') (ha : Agr n a a') :
    Agr n (rφ B φ a) (rφ B φ' a') :=
  agr_mul ha (agr_Tz B (agr_mul ha (agr_Tz B hφ)))

theorem agr_ra (B : Base K R) (σ : K) {n : ℕ} {φ φ' a a' : R⟦X⟧} (hφ : Agr n φ φ') (ha : Agr n a a') :
    Agr n (ra B σ φ a) (ra B σ φ' a') := by
  have h1 : Agr n (a * Tz B φ) (a' * Tz B φ') := agr_mul ha (agr_Tz B hφ)
  exact agr_mul (agr_neg (agr_mul (fun _ _ => rfl) (by rw [sq, sq]; exact agr_mul h1 h1))) ha

/-- The pair (φ_{n+1}, a_{n+1}) from the pairs up to n. -/
def pF (B : Base K R) (σ : K) (n : ℕ) (Z : ℕ → R × R) : R × R :=
  (w B n * coeff n (rφ B (PowerSeries.mk fun j => (Z j).1) (PowerSeries.mk fun j => (Z j).2)),
   w B n * coeff n (ra B σ (PowerSeries.mk fun j => (Z j).1) (PowerSeries.mk fun j => (Z j).2)))

theorem pF_congr (B : Base K R) (σ : K) (n : ℕ) {Z Z' : ℕ → R × R} (h : ∀ j ≤ n, Z j = Z' j) :
    pF B σ n Z = pF B σ n Z' := by
  have h1 : Agr n (PowerSeries.mk fun j => (Z j).1) (PowerSeries.mk fun j => (Z' j).1) := fun j hj => by
    simp [h j hj]
  have h2 : Agr n (PowerSeries.mk fun j => (Z j).2) (PowerSeries.mk fun j => (Z' j).2) := fun j hj => by
    simp [h j hj]
  simp only [pF, agr_rφ B h1 h2 n le_rfl, agr_ra B σ h1 h2 n le_rfl]

/-- The solution of the two equations from the data (φ₀, a₀), as pairs of coefficients. -/
def pSol (B : Base K R) (σ : K) (φ₀ a₀ : R) : ℕ → R × R := Seq (pF B σ) (φ₀, a₀)

/-- φ. -/
def solφ (B : Base K R) (σ : K) (φ₀ a₀ : R) : R⟦X⟧ := PowerSeries.mk fun n => (pSol B σ φ₀ a₀ n).1

/-- a. -/
def sola (B : Base K R) (σ : K) (φ₀ a₀ : R) : R⟦X⟧ := PowerSeries.mk fun n => (pSol B σ φ₀ a₀ n).2

theorem sol_heat (B : Base K R) (σ : K) (φ₀ a₀ : R) :
    ds B (solφ B σ φ₀ a₀) = rφ B (solφ B σ φ₀ a₀) (sola B σ φ₀ a₀) := by
  refine ds_of_coeff B fun n => ?_
  have := congrArg Prod.fst (Seq_succ (pF B σ) (fun n _ _ h => pF_congr B σ n h) (φ₀, a₀) n)
  simpa [solφ, sola, pSol, pF] using this

theorem sol_ds_a (B : Base K R) (σ : K) (φ₀ a₀ : R) :
    ds B (sola B σ φ₀ a₀) = ra B σ (solφ B σ φ₀ a₀) (sola B σ φ₀ a₀) := by
  refine ds_of_coeff B fun n => ?_
  have := congrArg Prod.snd (Seq_succ (pF B σ) (fun n _ _ h => pF_congr B σ n h) (φ₀, a₀) n)
  simpa [solφ, sola, pSol, pF] using this

theorem coeff_zero_solφ (B : Base K R) (σ : K) (φ₀ a₀ : R) : coeff 0 (solφ B σ φ₀ a₀) = φ₀ := by
  simp [solφ, pSol, Seq_zero]

theorem coeff_zero_sola (B : Base K R) (σ : K) (φ₀ a₀ : R) : coeff 0 (sola B σ φ₀ a₀) = a₀ := by
  simp [sola, pSol, Seq_zero]

/-- The two equations and the values at z = 0 fix the pair of series. -/
theorem eqs_unique (B : Base K R) (σ : K) {φ a φ' a' : R⟦X⟧} (h1 : ds B φ = rφ B φ a)
    (h2 : ds B a = ra B σ φ a) (h1' : ds B φ' = rφ B φ' a') (h2' : ds B a' = ra B σ φ' a')
    (hφ : coeff 0 φ = coeff 0 φ') (ha : coeff 0 a = coeff 0 a') : φ = φ' ∧ a = a' := by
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

/-- The change of scale carries a solution to a solution: ε S φ and ℓ S a solve the same two equations (ε² = 1). -/
theorem equiv_eqs (B : Base K R) (σ ε : K) (hε : ε * ε = 1) {φ a : R⟦X⟧} (h1 : ds B φ = rφ B φ a)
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

/-- **Existence.** For φ₀ with T φ₀ = ε φ₀ and a unit a₀ with ℓ T a₀ = a₀ there is a background with φ = φ₀ and
a = a₀ at z = 0, for each σ. -/
theorem exists_of_data (B : Base K R) {σ ε : K} (hε : ε * ε = 1) {φ₀ a₀ : R} (ha : IsUnit a₀)
    (hφ : B.T φ₀ = ε • φ₀) (hS : B.ℓ • B.T a₀ = a₀) :
    ∃ b : Back B, b.σ = σ ∧ b.ε = ε ∧ coeff 0 b.φ = φ₀ ∧ coeff 0 b.a = a₀ := by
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

/-- **Uniqueness.** Two backgrounds with the same σ, ε, φ(0, τ) and a(0, τ) are equal. -/
theorem unique_of_data {B : Base K R} (b b' : Back B) (hσ : b.σ = b'.σ) (hε : b.ε = b'.ε)
    (hφ : coeff 0 b.φ = coeff 0 b'.φ) (ha : coeff 0 b.a = coeff 0 b'.a) : b = b' := by
  have h2' : ds B b'.a = ra B b.σ b'.φ b'.a := by rw [hσ]; exact b'.ds_a
  obtain ⟨u1, u2⟩ := eqs_unique B b.σ b.heat b.ds_a b'.heat h2' hφ ha
  cases b
  cases b'
  simp only at hσ hε u1 u2
  subst hσ hε u1 u2
  rfl

/-- **Existence and uniqueness** of the background with the given data at s = 0. -/
theorem existsUnique_of_data (B : Base K R) {σ ε : K} (hε : ε * ε = 1) {φ₀ a₀ : R} (ha : IsUnit a₀)
    (hφ : B.T φ₀ = ε • φ₀) (hS : B.ℓ • B.T a₀ = a₀) :
    ∃! b : Back B, b.σ = σ ∧ b.ε = ε ∧ coeff 0 b.φ = φ₀ ∧ coeff 0 b.a = a₀ := by
  obtain ⟨b, h⟩ := exists_of_data B hε ha hφ hS
  exact ⟨b, h, fun b' h' => unique_of_data b' b (h'.1.trans h.1.symm) (h'.2.1.trans h.2.1.symm)
    (h'.2.2.1.trans h.2.2.1.symm) (h'.2.2.2.trans h.2.2.2.symm)⟩

end Back

end Data

end

end DSS.ModeShift.Series
