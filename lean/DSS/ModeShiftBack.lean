import DSS.ModeShiftSeries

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

end Data

end

end DSS.ModeShift.Series
