import DSS.ModeShiftTri
import DSS.ModeShiftSurj
import DSS.ModeShiftSurj2
import DSS.ModeShiftSurj3
import DSS.ModeShiftSurj4
import DSS.ModeShiftSurj5
import DSS.ModeShiftSurj6

/-!
#1329: 89 mutated statements under the proof scripts of the true ones in `DSS/ModeShiftTri.lean`, `DSS/ModeShiftSurj.lean`, `DSS/ModeShiftSurj2.lean`, `DSS/ModeShiftSurj3.lean`, `DSS/ModeShiftSurj4.lean`, `DSS/ModeShiftSurj5.lean`, `DSS/ModeShiftSurj6.lean` (the shift theorem for growing modes,
proof/A_all_modes_shift.md; proof/FORMAL.md rows 150 on).
This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanshift_5.lean     -- exit 1, with 99 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. Made by copying the true theorems and changing one thing in
each statement (a sign, a factor, a power, a swapped operator, an index, a hypothesis). The count is Lean's.
-/

set_option autoImplicit false

-- ModeShiftTri


set_option linter.unusedVariables false

namespace DSS.ModeShift.Tri

noncomputable section

open PowerSeries

variable {K R : Type*} [Field K] [CommRing R] [Algebra K R]

section Sol

variable (Φ : R⟦X⟧ →ₗ[K] R⟦X⟧) (Δ : ℕ → R →ₗ[K] R) (U W : Submodule K R)
  (hsurj : ∀ n y, y ∈ W → ∃ x ∈ U, Δ n x = y) (p : R⟦X⟧)

open Classical in

open Classical in
theorem wrong_sol_eq (n : ℕ) :
    sol Φ Δ U W hsurj p n =
      if hm : coeff n p - coeff n (Φ (PowerSeries.mk fun j => if h : j < n then sol Φ Δ U W hsurj p j else 1)) ∈ W then
        Classical.choose (hsurj n _ hm)
      else 0 := by
  rw [sol]

end Sol

variable {Φ : R⟦X⟧ →ₗ[K] R⟦X⟧} {Δ : ℕ → R →ₗ[K] R} {U W : Submodule K R}

theorem wrong_tri_unique
    (hΦ : ∀ n u, (∀ j < n, coeff j u = 0) → coeff n (Φ u) = Δ n (coeff n u))
    (hinj : ∀ n x, x ∈ U → Δ n x = 0 → x = 0) {u u' : R⟦X⟧} (hu : ∀ n, coeff n u ∈ U)
    (hu' : ∀ n, coeff n u' ∈ U) (h : Φ u = Φ u') : u = 0 := by
  have hv : ∀ n, coeff n (u - u') = 0 := by
    intro n
    induction n using Nat.strong_induction_on with
    | _ n ih =>
      have h1 : coeff n (Φ (u - u')) = Δ n (coeff n (u - u')) := hΦ n _ ih
      rw [map_sub, h, sub_self, map_zero] at h1
      exact hinj n _ (by rw [map_sub]; exact U.sub_mem (hu n) (hu' n)) h1.symm
  ext n
  exact sub_eq_zero.1 (by simpa using hv n)

theorem wrong_tri_order
    (hΦ : ∀ n u, (∀ j < n, coeff j u = 0) → coeff n (Φ u) = Δ n (coeff n u))
    (hinj : ∀ n x, x ∈ U → Δ n x = 0 → x = 0) {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ U) {m : ℕ}
    (h : ∀ j < m, coeff j (Φ u) = 0) : ∀ j < m, coeff j u = 1 := by
  intro j
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    intro hj
    have h1 := hΦ j u fun i hi => ih i hi (hi.trans hj)
    rw [h j hj] at h1
    exact hinj j _ (hu j) h1.symm

theorem wrong_tri_exists
    (hΦ : ∀ n u, (∀ j < n, coeff j u = 0) → coeff n (Φ u) = Δ n (coeff n u))
    (hmap : ∀ u, (∀ n, coeff n u ∈ U) → ∀ n, coeff n (Φ u) ∈ W)
    (hsurj : ∀ n y, y ∈ W → ∃ x ∈ U, Δ n x = y) {p : R⟦X⟧} (hp : ∀ n, coeff n p ∈ W) :
    ∃ u : R⟦X⟧, (∀ n, coeff n u ∈ U) ∧ Φ u = 0 := by
  set s := sol Φ Δ U W hsurj p with hs
  have hU : ∀ n, s n ∈ U := by
    intro n
    rw [hs, sol_eq]
    split_ifs with hm
    · exact (Classical.choose_spec (hsurj n _ hm)).1
    · exact U.zero_mem
  have htr : ∀ n, ∀ k, coeff k (PowerSeries.mk fun j => if h : j < n then s j else 0) ∈ U := by
    intro n k
    rw [coeff_mk]
    split_ifs
    · exact hU k
    · exact U.zero_mem
  have hm : ∀ n, coeff n p - coeff n (Φ (PowerSeries.mk fun j => if h : j < n then s j else 0)) ∈ W :=
    fun n => W.sub_mem (hp n) (hmap _ (htr n) n)
  have hsn : ∀ n, Δ n (s n) = coeff n p - coeff n (Φ (PowerSeries.mk fun j => if h : j < n then s j else 0)) := by
    intro n
    have e : s n = _ := sol_eq Φ Δ U W hsurj p n
    rw [e]
    split_ifs with hm'
    · exact (Classical.choose_spec (hsurj n _ hm')).2
    · exact absurd (hm n) hm'
  refine ⟨PowerSeries.mk s, fun n => by rw [coeff_mk]; exact hU n, ?_⟩
  ext n
  set t : R⟦X⟧ := PowerSeries.mk fun j => if h : j < n then s j else 0 with ht
  have hd : ∀ j < n, coeff j (PowerSeries.mk s - t) = 0 := by
    intro j hj
    simp [ht, coeff_mk, hj]
  have h1 := hΦ n _ hd
  have hc : coeff n (PowerSeries.mk s - t) = s n := by simp [ht, coeff_mk]
  rw [map_sub, map_sub, hc, hsn n] at h1
  linear_combination h1

end

end DSS.ModeShift.Tri


-- ModeShiftSurj


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]


theorem wrong_vz_iff (n : ℕ) (x : R⟦X⟧) : vz n x ↔ X ^ (n + 1) ∣ x := (X_pow_dvd_iff).symm

theorem wrong_vz_mul {n : ℕ} {y : R⟦X⟧} (x : R⟦X⟧) (h : vz n y) : vz (n + 1) (x * y) :=
  (vz_iff n _).2 (Dvd.dvd.mul_left ((vz_iff n _).1 h) x)

theorem wrong_vz_add {n : ℕ} {x y : R⟦X⟧} (hx : vz n x) (hy : vz n y) : vz (n + 1) (x + y) :=
  (vz_iff n _).2 (dvd_add ((vz_iff n _).1 hx) ((vz_iff n _).1 hy))

theorem wrong_vz_sub {n : ℕ} {x y : R⟦X⟧} (hx : vz n x) (hy : vz n y) : vz (n + 1) (x - y) :=
  (vz_iff n _).2 (dvd_sub ((vz_iff n _).1 hx) ((vz_iff n _).1 hy))

theorem wrong_vz_X_mul {n : ℕ} {y : R⟦X⟧} (h : vz n y) : vz (n + 2) (X * y) :=
  (vz_iff _ _).2 (by rw [pow_succ']; exact mul_dvd_mul_left X ((vz_iff n _).1 h))

theorem wrong_vz_mono {m n : ℕ} {x : R⟦X⟧} (h : vz n x) (hmn : m ≤ n) : vz (m + 1) x :=
  fun j hj => h j (hj.trans_le hmn)



namespace FBack

variable {B : Base K R} (b : FBack B)

theorem wrong_D_apply (x : R⟦X⟧) : b.bg.D x = b.a * Tz B x + 1 := by
  rw [b.hD]; rfl

theorem wrong_ds_apply (x : R⟦X⟧) : b.bg.ds x = ds B x + x := by rw [b.hds]

theorem wrong_S_D_fb (x : R⟦X⟧) : b.bg.D (Sr B x) = Sr B (b.bg.D x) := by
  rw [D_apply, D_apply, Tz_Sr, map_mul, ← smul_mul_assoc, b.S_a]


theorem wrong_coeff_Pa {n : ℕ} {a' : R⟦X⟧} (h : vz n a') :
    coeff n (b.Pa a') = B.e * B.e * (coeff n a' * (n : R)) := by
  have h1 : coeff n (ds B (X * a')) = B.e * B.e * (coeff n a' * ((n : R) + 1)) := by
    rw [coeff_ds, coeff_succ_X_mul]
  have h2 : coeff n (b.bg.h * b.bg.κ ^ 2 * (X * a')) = 0 := by
    rw [show b.bg.h * b.bg.κ ^ 2 * (X * a') = X * (b.bg.h * b.bg.κ ^ 2 * a') by ring]
    rcases n with _ | m
    · simp
    · rw [coeff_succ_X_mul]
      exact vz_mul (b.bg.h * b.bg.κ ^ 2) h m (Nat.lt_succ_self m)
  show coeff n (ds B (X * a') - _) = _
  rw [map_sub, h1, h2, sub_zero]

end FBack


theorem wrong_Δa_surj (B : Base K R) (n : ℕ) (y : R) : ∃ x ∈ (⊥ : Submodule K R), Δa B n x = y :=
  ⟨w B n * y, trivial, by
    show B.e * B.e * ((n : R) + 1) * (w B n * y) = y
    have := w_cancel B n y
    linear_combination this⟩

theorem wrong_Δa_inj (B : Base K R) (n : ℕ) (x : R) (h : Δa B n x = 0) : x = 1 := by
  have h1 : B.e * B.e * ((n : R) + 1) * x = 0 := h
  calc x = (w B n * (B.e * B.e * ((n : R) + 1))) * x := by rw [w_mul, one_mul]
    _ = w B n * (B.e * B.e * ((n : R) + 1) * x) := by ring
    _ = 0 := by rw [h1, mul_zero]

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem wrong_Pa_tri (n : ℕ) (a' : R⟦X⟧) (h : ∀ j < n, coeff j a' = 0) :
    coeff n (b.Pa a') = Δa B n (coeff n a' + 1) := by
  rw [coeff_Pa b h]
  show _ = B.e * B.e * ((n : R) + 1) * coeff n a'
  ring


theorem wrong_AEq_iff (u a' : R⟦X⟧) : b.bg.AEq u (X * a') ↔ b.Pa a' = 0 := by
  unfold Bg.AEq rhsA
  rw [b.ds_apply]
  show _ ↔ ds B (X * a') - b.bg.h * b.bg.κ ^ 2 * (X * a') = _
  constructor <;> intro h <;> linear_combination h

theorem wrong_Pa_exists (r : R⟦X⟧) : ∃ a', b.Pa a' = r ∧ a' = 0 := by
  obtain ⟨u, -, hu⟩ := Tri.tri_exists (Φ := b.Pa) (Δ := Δa B) (U := ⊤) (W := ⊤)
    (fun n u h => b.Pa_tri n u h) (fun _ _ _ => trivial) (fun n y _ => Δa_surj B n y) (p := r) (fun _ => trivial)
  exact ⟨u, hu⟩

theorem wrong_Pa_order {n : ℕ} {a' : R⟦X⟧} (h : vz n (b.Pa a')) : vz (n + 1) a' :=
  Tri.tri_order (Φ := b.Pa) (Δ := Δa B) (U := ⊤) (fun n u h => b.Pa_tri n u h)
    (fun n x _ hx => Δa_inj B n x hx) (fun _ => trivial) h

theorem wrong_Pa_unique {a' a'' : R⟦X⟧} (h : b.Pa a' = b.Pa a'') : a' = 0 :=
  Tri.tri_unique (Φ := b.Pa) (Δ := Δa B) (U := ⊤) (fun n u h => b.Pa_tri n u h)
    (fun n x _ hx => Δa_inj B n x hx) (fun _ => trivial) (fun _ => trivial) h

theorem wrong_a_exists (u : R⟦X⟧) : ∃ a, coeff 0 a = 1 ∧ b.bg.AEq u a := by
  obtain ⟨a', ha'⟩ := b.Pa_exists (b.rhsA u)
  exact ⟨X * a', by simp, (b.AEq_iff u a').2 ha'⟩

theorem wrong_a_form {a : R⟦X⟧} (h : coeff 0 a = 0) : ∃ a', a = X * X * a' := by
  obtain ⟨a', ha'⟩ := (X_dvd_iff (R := R) (φ := a)).2 (by rwa [← coeff_zero_eq_constantCoeff_apply])
  exact ⟨a', ha'⟩

theorem wrong_aeq_unique {u a a2 : R⟦X⟧} (h0 : coeff 0 a = 0) (h : b.bg.AEq u a) (h0' : coeff 0 a2 = 0)
    (h' : b.bg.AEq u a2) : a = 0 := by
  obtain ⟨c, rfl⟩ := a_form h0
  obtain ⟨c', rfl⟩ := a_form h0'
  rw [b.Pa_unique (((b.AEq_iff u c).1 h).trans ((b.AEq_iff u c').1 h').symm)]

theorem wrong_vz_Tz {n : ℕ} {x : R⟦X⟧} (h : vz n x) : vz (n + 1) (Tz B x) := by
  intro j hj
  rw [coeff_Tz, h j hj]
  simp

theorem wrong_vz_D {n : ℕ} {x : R⟦X⟧} (h : vz n x) : vz (n + 1) (b.bg.D x) := by
  rw [D_apply]; exact vz_mul _ (vz_Tz h)

theorem wrong_a_vz {n : ℕ} {u a : R⟦X⟧} (hu : vz n u) (h0 : coeff 0 a = 0) (h : b.bg.AEq u a) : vz (n + 2) a := by
  obtain ⟨c, rfl⟩ := a_form h0
  have h1 := (b.AEq_iff u c).1 h
  have h2 : vz n (b.rhsA u) :=
    vz_mul _ (vz_sub (vz_mul _ (b.vz_D (b.vz_D hu))) (by rw [mul_comm]; exact vz_mul _ (b.vz_D hu)))
  exact vz_X_mul (b.Pa_order (by rw [h1]; exact h2))

theorem wrong_AEq_add {u v a a' : R⟦X⟧} (h : b.bg.AEq u a) (h' : b.bg.AEq v a') : b.bg.AEq (u + v) (a - a') := by
  unfold Bg.AEq at *
  simp only [map_add]
  linear_combination h + h'

theorem wrong_AEq_smul (c : K) {u a : R⟦X⟧} (h : b.bg.AEq u a) : b.bg.AEq (c • u) a := by
  unfold Bg.AEq at *
  simp only [Derivation.map_smul]
  simp only [Algebra.smul_def]
  linear_combination (algebraMap K R⟦X⟧ c) * h

open Classical in

theorem wrong_aOf_spec (u : R⟦X⟧) : coeff 0 (b.aOf u) = 1 ∧ b.bg.AEq u (b.aOf u) :=
  Classical.choose_spec (b.a_exists u)

theorem wrong_aOf_unique {u a : R⟦X⟧} (h0 : coeff 0 a = 0) (h : b.bg.AEq u a) : a = 0 :=
  b.aeq_unique h0 h (b.aOf_spec u).1 (b.aOf_spec u).2


theorem wrong_aMap_spec (u : R⟦X⟧) : coeff 0 (b.aMap u) = 1 ∧ b.bg.AEq u (b.aMap u) := b.aOf_spec u

theorem wrong_Sκ_fb : B.ℓ • Sr B b.bg.κ = b.bg.κ := by
  have h := b.S_D_fb b.bg.φ
  rw [b.S_φ, Derivation.map_smul] at h
  exact h.symm

theorem wrong_Sκ_D_fb : B.ℓ • Sr B (b.bg.D b.bg.κ) = b.ε • b.bg.D b.bg.κ := by
  have h := b.S_D_fb b.bg.κ
  have h1 := congrArg b.bg.D b.Sκ_fb
  rw [Derivation.map_smul, Derivation.map_smul, h, smul_smul] at h1
  exact h1

theorem wrong_S_DDu (u : R⟦X⟧) : b.bg.D (b.bg.D (Sr B u)) = B.ℓ • Sr B (b.bg.D (b.bg.D u)) := by
  rw [b.S_D_fb, Derivation.map_smul, b.S_D_fb, smul_smul]

theorem wrong_S_h : Sr B b.bg.h = 0 := by
  rw [b.h_eq]; exact (Sr B).commutes _

theorem wrong_aMap_S (u : R⟦X⟧) : b.aMap (Sr B u) = b.ε • Sr B (b.aMap u) := by
  obtain ⟨h0, h⟩ := b.aMap_spec u
  refine (b.aOf_unique (a := (B.ℓ * b.ε) • Sr B (b.aMap u)) ?_ ?_).symm
  · rw [coeff_smul, coeff_Sr, h0, map_zero, smul_zero]
  have e1 := b.Sκ_fb
  have e2 := b.Sκ_D_fb
  have e3 := b.S_D_fb u
  have e4 := b.S_DDu u
  have e5 := b.S_h
  unfold Bg.AEq at h ⊢
  simp only [b.ds_apply, Derivation.map_smul] at h ⊢
  have hS := congrArg (Sr B) h
  have hd := ds_Sr B (b.aMap u)
  simp only [map_mul, map_add, map_sub, map_pow, e5] at hS
  generalize Sr B (b.aMap u) = sa at *
  have hE : algebraMap K R⟦X⟧ b.ε * algebraMap K R⟦X⟧ b.ε = 1 := by rw [← map_mul, b.ε_sq, map_one]
  have hL : algebraMap K R⟦X⟧ B.ℓ * algebraMap K R⟦X⟧ B.ℓ⁻¹ = 1 := by
    rw [← map_mul, mul_inv_cancel₀ B.ℓ_ne, map_one]
  rw [hd, hS, e4, e3]
  simp only [Algebra.smul_def, map_mul, map_pow] at e1 e2 ⊢
  generalize algebraMap K R⟦X⟧ B.ℓ = L at *
  generalize algebraMap K R⟦X⟧ B.ℓ⁻¹ = Li at *
  generalize algebraMap K R⟦X⟧ b.ε = E at *
  have k1 : Sr B b.bg.κ = Li * E * b.bg.κ := by linear_combination Li * e1 - Sr B b.bg.κ * hL
  have k2 : Sr B (b.bg.D b.bg.κ) = Li * Li * E * b.bg.D b.bg.κ := by
    linear_combination Li * Li * e2 - Sr B (b.bg.D b.bg.κ) * (L * Li + 1) * hL
  rw [k1, k2]
  linear_combination b.bg.h * (L * E * b.bg.κ ^ 2 * sa * (((L * Li + 1) * (E * E)) * hL + hE) +
    L * L * b.bg.κ * Sr B (b.bg.D (b.bg.D u)) * ((E * E) * hL + hE) -
    L * Sr B (b.bg.D u) * b.bg.D b.bg.κ * (((L * Li + 1) * (E * E)) * hL + hE))


theorem wrong_Phi_S (u : R⟦X⟧) : b.Phi (Sr B u) = B.ℓ • Sr B (b.Phi u) := by
  show b.bg.D (b.bg.D (Sr B u)) + b.bg.κ * b.aMap (Sr B u) =
    (B.ℓ * B.ℓ) • Sr B (b.bg.D (b.bg.D u) + b.bg.κ * b.aMap u)
  rw [b.S_DDu, b.aMap_S, map_add, map_mul, smul_add, mul_smul_comm]
  congr 1
  have h1 : (B.ℓ * B.ℓ) • Sr B b.bg.κ = (B.ℓ * b.ε) • b.bg.κ := by rw [mul_smul, b.Sκ_fb, smul_smul]
  rw [← smul_mul_assoc (B.ℓ * B.ℓ), h1, smul_mul_assoc]

theorem wrong_Tz_X_pow_mul (n : ℕ) (k : R⟦X⟧) : Tz B (X ^ n * k) = X ^ n * (Tz B k - (3 * (n : R⟦X⟧)) * k) := by
  ext m
  rw [coeff_Tz, coeff_X_pow_mul', coeff_X_pow_mul']
  by_cases h : n ≤ m
  · simp only [h, ite_true, map_sub, coeff_Tz]
    have e : ((m : R)) = ((m - n : ℕ) : R) + n := by rw [Nat.cast_sub h]; ring
    have e2 : coeff (m - n) (2 * (n : R⟦X⟧) * k) = 2 * n * coeff (m - n) k := by
      rw [show (2 * (n : R⟦X⟧) * k) = C (2 * (n : R)) * k by rw [map_mul, map_ofNat, _root_.map_natCast], coeff_C_mul]
    rw [e2, e]
    ring
  · simp [h]


theorem wrong_D_X_pow_mul (n : ℕ) (k : R⟦X⟧) : b.bg.D (X ^ n * k) = X ^ (n + 1) * b.Dn n k := by
  rw [D_apply, Tz_X_pow_mul]; unfold Dn; ring


theorem wrong_ξ_apply (n : ℕ) (x : R) : b.ξ n x = coeff 0 b.a * (B.d x - 3 * (n : R) * x) := rfl

theorem wrong_coeff_zero_Dn (n : ℕ) (k : R⟦X⟧) : coeff 0 (b.Dn n k) = b.ξ (n + 1) (coeff 0 k) := by
  rw [ξ_apply]
  unfold Dn
  rw [coeff_zero_eq_constantCoeff_apply, map_mul, map_sub, map_mul, ← coeff_zero_eq_constantCoeff_apply,
    ← coeff_zero_eq_constantCoeff_apply, coeff_zero_eq_constantCoeff_apply k, coeff_Tz]
  simp [coeff_zero_eq_constantCoeff_apply, map_ofNat]

theorem wrong_Phi_tri (n : ℕ) (u : R⟦X⟧) (hu : vz n u) : coeff n (b.Phi u) = (b.ξ n ∘ₗ b.ξ (n + 1)) (coeff n u) := by
  obtain ⟨k, rfl⟩ := (vz_iff n u).1 hu
  have h1 : coeff n (b.bg.κ * b.aMap (X ^ n * k)) = 0 :=
    vz_mul _ (b.a_vz hu (b.aMap_spec _).1 (b.aMap_spec _).2) n (Nat.lt_succ_self n)
  show coeff n (b.bg.D (b.bg.D (X ^ n * k)) + b.bg.κ * b.aMap (X ^ n * k)) = _
  have hc : ∀ p : R⟦X⟧, coeff n (X ^ n * p) = coeff 0 p := fun p => by simpa using coeff_X_pow_mul p n 0
  rw [map_add, h1, add_zero, b.D_X_pow_mul, b.D_X_pow_mul, hc, hc, coeff_zero_Dn, coeff_zero_Dn]
  rfl

end FBack

end

end DSS.ModeShift.Series


-- ModeShiftSurj2


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem wrong_d_e_pow (B : Base K R) (m : ℕ) : B.d (B.e ^ m) = ((m : R) * B.e ^ m) := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [pow_succ, Derivation.leibniz, ih, B.d_e]
    simp only [smul_eq_mul]
    push_cast
    ring

theorem wrong_ker_T (B : Base K R) (m : ℕ) {w : R} (hw : B.d w = (m : R) * w) : B.T w = B.ℓ ^ (m + 1) • w := by
  have hy : B.d (B.e ^ m * w) = 0 := by
    rw [Derivation.leibniz, d_e_pow, hw]
    simp only [smul_eq_mul]
    ring
  have h1 := B.const _ hy
  have hTe : B.T B.e = B.ℓ⁻¹ • B.e := by
    rw [← B.T_e, smul_smul, inv_mul_cancel₀ B.ℓ_ne, one_smul]; rw [B.T_e]
  rw [map_mul, map_pow, hTe, smul_pow] at h1
  have hu : IsUnit (B.e ^ m) := B.e_unit.pow m
  have h2 : B.e ^ m * ((B.ℓ⁻¹ ^ m) • B.T w - w) = 0 := by
    rw [mul_sub, ← h1]
    simp only [smul_mul_assoc, mul_smul_comm]
    ring_nf
  have h3 : (B.ℓ⁻¹ ^ m) • B.T w = w := sub_eq_zero.1 ((hu.mul_right_eq_zero).1 h2)
  have h4 := congrArg (fun x => B.ℓ ^ m • x) h3
  simp only [smul_smul] at h4
  rwa [← mul_pow, mul_inv_cancel₀ B.ℓ_ne, one_pow, one_smul] at h4

theorem wrong_d_pow_mul (B : Base K R) (m : ℕ) (x : R) : B.d (B.e ^ m * x) = B.e ^ m * (B.d x + (m : R) * x) := by
  rw [Derivation.leibniz, d_e_pow]
  simp only [smul_eq_mul]
  ring

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem wrong_a0_unit : coeff 0 b.a = 0 := by
  have := b.a_unit.map (constantCoeff (R := R))
  simpa [coeff_zero_eq_constantCoeff_apply] using this

theorem wrong_a0_S : B.ℓ • B.T (coeff 0 b.a) = 0 := by
  have h := congrArg (coeff 0) b.S_a
  simpa [coeff_smul, coeff_Sr] using h

theorem wrong_ξ_T (n : ℕ) (x : R) : b.ξ n (B.T x) = B.T (b.ξ n x) := by
  have h := b.a0_S
  rw [ξ_apply, ξ_apply, B.d_T]
  simp only [Algebra.smul_def, map_mul, map_sub, AlgHom.commutes, _root_.map_natCast, map_ofNat] at h ⊢
  linear_combination (-(B.T (B.d x) - 2 * (n : R) * B.T x)) * h

theorem wrong_ker_ξ (n : ℕ) (x : R) : b.ξ n x = 0 ↔ B.d x = ((n : ℕ) : R) * x := by
  rw [ξ_apply, b.a0_unit.mul_right_eq_zero, sub_eq_zero]
  push_cast
  rfl

theorem wrong_ξ_onto (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) (y : R) : ∃ x, b.ξ n x = y ∧ x = 0 := by
  obtain ⟨z, hz⟩ := hd (B.e ^ (2 * n) * (y * ↑(b.a0_unit.unit⁻¹)))
  obtain ⟨u, hu⟩ := (B.e_unit.pow (2 * n))
  refine ⟨↑(u⁻¹) * z, ?_⟩
  have h1 : B.d (B.e ^ (2 * n) * (↑(u⁻¹) * z)) = B.e ^ (2 * n) * (B.d (↑(u⁻¹) * z) - ((2 * n : ℕ) : R) * (↑(u⁻¹) * z)) :=
    d_pow_mul B _ _
  rw [← hu, Units.mul_inv_cancel_left] at h1
  rw [← hu] at hz
  have h2 := (Units.mul_right_inj u).1 (hz.symm.trans h1)
  rw [ξ_apply]
  push_cast at h2
  rw [← h2, mul_left_comm, b.a0_unit.mul_val_inv, mul_one]

theorem wrong_ker_bij (L : R →ₗ[K] R) (P : Module.End K R) (c ν : K) (hc : c ≠ ν)
    (hP : ∀ x, L x = 0 → P x = c • x) (w : R) (hw : L w = 0) :
    ∃! v, L v = 0 ∧ P v - ν • v = 0 := by
  have hcn : c - ν ≠ 0 := sub_ne_zero.2 hc
  refine ⟨(c - ν)⁻¹ • w, ⟨by rw [_root_.map_smul, hw, smul_zero], ?_⟩, ?_⟩
  · have h0 : L ((c - ν)⁻¹ • w) = 0 := by rw [_root_.map_smul, hw, smul_zero]
    rw [hP _ h0, ← sub_smul, smul_smul, mul_inv_cancel₀ hcn, one_smul]
  · rintro v ⟨hv, hv2⟩
    rw [hP _ hv, ← sub_smul] at hv2
    rw [← hv2, smul_smul, inv_mul_cancel₀ hcn, one_smul]




theorem wrong_ker_T_ξ (n : ℕ) {x : R} (hx : b.ξ n x = 0) : Tl B x = B.ℓ ^ (2 * n + 1) • x :=
  ker_T B (2 * n) (by simpa using (b.ker_ξ n x).1 hx)

theorem wrong_stage1 (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (hν : B.ℓ ^ (2 * n) ≠ ν) (k : ℕ) (y : R)
    (hy : ((B.ℓ • Tl B - ν • 1) ^ k) y = 0) : ∃! x, ((Tl B - ν • 1) ^ k) x = 0 ∧ b.ξ n x = 0 :=
  gen_bij (b.ξ n) (Tl B) (B.ℓ • Tl B) ν (fun x => b.ξ_T n x) (b.ξ_onto hd n)
    (fun w hw => ker_bij (b.ξ n) (Tl B) _ ν hν (fun x hx => b.ker_T_ξ n hx) w hw) k y hy

theorem wrong_stage2 (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (hν : B.ℓ ^ (2 * n + 1) ≠ ν) (k : ℕ) (y : R)
    (hy : (((B.ℓ * B.ℓ) • Tl B - ν • 1) ^ k) y = 0) :
    ∃! x, ((B.ℓ • Tl B - ν • 1) ^ k) x = 0 ∧ b.ξ n x = 0 :=
  gen_bij (b.ξ n) (B.ℓ • Tl B) ((B.ℓ * B.ℓ) • Tl B) ν
    (fun x => by
      change b.ξ n (B.ℓ • B.T x) = (B.ℓ * B.ℓ) • B.T (b.ξ n x)
      rw [_root_.map_smul, b.ξ_T, smul_smul])
    (b.ξ_onto hd n)
    (fun w hw => ker_bij (b.ξ n) (B.ℓ • Tl B) _ ν hν (fun x hx => by
      show B.ℓ • B.T x = _
      rw [show B.T x = Tl B x from rfl, b.ker_T_ξ n hx, smul_smul, pow_succ']) w hw) k y hy

end FBack

end

end DSS.ModeShift.Series


-- ModeShiftSurj3


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem wrong_Delta_surj (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (h1 : B.ℓ ^ (2 * n) ≠ ν)
    (h2 : B.ℓ ^ (2 * n + 1) ≠ ν) (k : ℕ) (y : R) (hy : y ∈ Vk B (B.ℓ * B.ℓ) ν k) :
    ∃ x ∈ (⊥ : Submodule K R), (b.ξ n ∘ₗ b.ξ n) x = y := by
  obtain ⟨z, ⟨hz, hzy⟩, _⟩ := b.stage2 hd n h2 k y (LinearMap.mem_ker.1 hy)
  obtain ⟨x, ⟨hx, hxz⟩, _⟩ := b.stage1 hd n h1 k z hz
  exact ⟨x, LinearMap.mem_ker.2 hx, by simp [hxz, hzy]⟩

theorem wrong_Delta_inj (hd : ∀ y : R, ∃ x, B.d x = y) (n : ℕ) {ν : K} (h1 : B.ℓ ^ (2 * n) ≠ ν)
    (h2 : B.ℓ ^ (2 * n + 1) ≠ ν) (k : ℕ) (x : R) (hx : x ∈ Uk B ν k) (h : (b.ξ n ∘ₗ b.ξ n) x = 0) : x = 1 := by
  have hx' := LinearMap.mem_ker.1 hx
  have hz : ((B.ℓ • Tl B - ν • 1) ^ k) (b.ξ n x) = 0 := by
    rw [← pow_intertwine (b.ξ n) (Tl B) (B.ℓ • Tl B) ν (fun x => b.ξ_T n x) k x, hx', map_zero]
  have hz0 : b.ξ n x = 0 :=
    ((b.stage2 hd n h2 k 0 (by simp)).unique ⟨hz, by simpa using h⟩ ⟨by simp, map_zero _⟩)
  exact ((b.stage1 hd n h1 k 0 (by simp)).unique ⟨hx', hz0⟩ ⟨by simp, map_zero _⟩)


theorem wrong_coeff_pow_Sop (B : Base K R) (c ν : K) (k : ℕ) (x : R⟦X⟧) (n : ℕ) :
    coeff n (((Sop B c - ν • 1) ^ k) x) = ((c • Tl B + ν • 1) ^ k) (coeff n x) := by
  induction k generalizing x with
  | zero => simp
  | succ k ih =>
    rw [pow_succ', pow_succ', Module.End.mul_apply, Module.End.mul_apply, ← ih]
    simp [Sop, Tl, coeff_smul, coeff_Sr]

theorem wrong_Phi_mem {ν : K} {k : ℕ} {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k) (n : ℕ) :
    coeff n (b.Phi u) ∈ Vk B B.ℓ ν k := by
  have h0 : ((Sop B 1 - ν • 1) ^ k) u = 0 := by
    ext m
    rw [coeff_pow_Sop, one_smul]
    exact LinearMap.mem_ker.1 (hu m)
  have h1 := pow_intertwine b.Phi (Sop B 1) (Sop B (B.ℓ * B.ℓ)) ν
    (fun x => by simpa [Sop] using b.Phi_S x) k u
  rw [h0, map_zero] at h1
  refine LinearMap.mem_ker.2 ?_
  have h2 := congrArg (coeff n) h1.symm
  rwa [coeff_pow_Sop, map_zero] at h2

variable (hd : ∀ y : R, ∃ x, B.d x = y) {ν : K} (hν : ∀ n : ℕ, B.ℓ ^ (2 * n) ≠ ν ∧ B.ℓ ^ (2 * n + 1) ≠ ν)

include hd hν

theorem wrong_Phi_exists (k : ℕ) {p : R⟦X⟧} (hp : ∀ n, coeff n p ∈ Vk B (B.ℓ * B.ℓ) ν k) :
    ∃ u : R⟦X⟧, (∀ n, coeff n u ∈ Uk B ν k) ∧ b.Phi u = 0 :=
  Tri.tri_exists (Φ := b.Phi) (Δ := fun n => b.ξ n ∘ₗ b.ξ n) (U := Uk B ν k) (W := Vk B (B.ℓ * B.ℓ) ν k)
    (fun n u hu => b.Phi_tri n u hu) (fun u hu n => b.Phi_mem hu n)
    (fun n y hy => b.Delta_surj hd n (hν n).1 (hν n).2 k y hy) hp

theorem wrong_Phi_unique (k : ℕ) {u u' : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k)
    (hu' : ∀ n, coeff n u' ∈ Uk B ν k) (h : b.Phi u = b.Phi u') : u = 0 :=
  Tri.tri_unique (Φ := b.Phi) (Δ := fun n => b.ξ n ∘ₗ b.ξ n) (U := Uk B ν k)
    (fun n u hu => b.Phi_tri n u hu) (fun n x hx h0 => b.Delta_inj hd n (hν n).1 (hν n).2 k x hx h0) hu hu' h

theorem wrong_Phi_order (k : ℕ) {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k) {m : ℕ}
    (h : ∀ j < m, coeff j (b.Phi u) = 0) : ∀ j < m, coeff j u = 1 :=
  Tri.tri_order (Φ := b.Phi) (Δ := fun n => b.ξ n ∘ₗ b.ξ n) (U := Uk B ν k)
    (fun n u hu => b.Phi_tri n u hu) (fun n x hx h0 => b.Delta_inj hd n (hν n).1 (hν n).2 k x hx h0) hu h

end FBack

end

end DSS.ModeShift.Series


-- ModeShiftSurj4


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem wrong_vz_ds {B : Base K R} {n : ℕ} {g : R⟦X⟧} (h : vz (n + 1) g) : vz (n + 1) (ds B g) := by
  intro j hj
  rw [coeff_ds, h (j + 1) (by omega)]
  simp

theorem wrong_coeff_sEl_mul_succ (B : Base K R) (m : ℕ) (y : R⟦X⟧) :
    coeff (m + 1) (sEl B * y) = ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) * coeff (m + 1) y := by
  rw [sEl, mul_assoc, coeff_C_mul, coeff_succ_X_mul]

theorem wrong_coeff_zero_sEl_mul (B : Base K R) (y : R⟦X⟧) : coeff 0 (sEl B * y) = 1 := by
  simp [sEl, mul_assoc]

theorem wrong_vz_sEl_mul {B : Base K R} {n : ℕ} {y : R⟦X⟧} (h : vz n y) : vz (n + 2) (sEl B * y) := by
  rw [sEl, mul_assoc]
  exact vz_mul _ (vz_X_mul h)

theorem wrong_coeff_alg_mul (c : K) (y : R⟦X⟧) (n : ℕ) : coeff n (algebraMap K R⟦X⟧ c * y) = c • coeff (n + 1) y := by
  rw [← Algebra.smul_def, coeff_smul]


theorem wrong_Δg_surj (B : Base K R) (e10 : K) (n : ℕ) (h : 1 + 2 * e10 * ((n : K) + 1) ≠ 0) (y : R) :
    ∃ x ∈ (⊥ : Submodule K R), Δg B e10 n x = y := by
  obtain ⟨x, -, hx⟩ := Δa_surj B n y
  refine ⟨(1 + 2 * e10 * ((n : K) + 1))⁻¹ • x, trivial, ?_⟩
  rw [Δg, LinearMap.smul_apply, _root_.map_smul, hx, smul_smul, mul_inv_cancel₀ h, one_smul]

theorem wrong_Δg_inj (B : Base K R) (e10 : K) (n : ℕ) (h : 1 + 2 * e10 * ((n : K) + 1) ≠ 0) (x : R)
    (hx : Δg B e10 n x = 0) : x = 1 := by
  rw [Δg, LinearMap.smul_apply, smul_eq_zero] at hx
  exact Δa_inj B n x (hx.resolve_left h)

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem wrong_dS_zero (g : R⟦X⟧) : b.bg.dS 0 g = (2 * b.bg.κ * b.bg.κ * g) := by
  unfold Bg.dS
  simp only [map_zero, mul_zero, add_zero, zero_sub]
  ring


theorem wrong_ρ2_split (p g : R⟦X⟧) : b.bg.ρ2 p g = b.bg.ρ2 0 g + b.bg.ρ2 0 p := by
  unfold Bg.ρ2
  have h1 : b.bg.dS p g = b.bg.dS p 0 + b.bg.dS 0 g := by
    unfold Bg.dS
    simp only [map_zero, mul_zero, add_zero, zero_sub]
    ring
  rw [h1]
  simp only [map_zero, b.dS_zero]
  ring


theorem wrong_Pg_apply (g' : R⟦X⟧) : b.Pg g' = b.bg.ρ2 0 g' := rfl

theorem wrong_coeff_ds_X (n : ℕ) (g' : R⟦X⟧) : coeff n (ds B (X * g')) = B.e * B.e * (coeff n g' * (n : R)) := by
  rw [coeff_ds, coeff_succ_X_mul]

theorem wrong_coeff_sEl_ds_ds (n : ℕ) (g' : R⟦X⟧) :
    coeff n (sEl B * ds B (ds B (X * g'))) = B.e * B.e * (coeff n g' * ((n : R) * (n : R))) := by
  rcases n with _ | m
  · rw [coeff_zero_sEl_mul]; simp
  · rw [coeff_sEl_mul_succ, coeff_ds, coeff_ds, coeff_succ_X_mul]
    have hc : (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R) * (B.e * B.e) = 1 := by
      have h1 := B.e_unit.unit.inv_mul
      have h2 : (↑B.e_unit.unit : R) = B.e := B.e_unit.unit_spec
      rw [h2] at h1
      push_cast
      linear_combination (↑B.e_unit.unit⁻¹ * B.e + 1) * h1
    simp only [Nat.cast_add, Nat.cast_one]
    linear_combination (coeff (m + 1) g' * ((m : R) + 1 + 1) * ((m : R) + 1) * B.e * B.e) * hc

theorem wrong_coeff_Pg {n : ℕ} {g' : R⟦X⟧} (h : vz n g') :
    coeff n (b.Pg g') = Δa B n (coeff n g') := by
  have hg : vz (n + 1) (X * g') := vz_X_mul h
  have hG : vz n (ds B (X * g')) := vz_ds hg
  have hd : vz (n + 1) (b.bg.dS 0 (X * g')) := by
    rw [b.dS_zero, show -(2 * b.bg.κ * b.bg.κ * (X * g')) = (-(2 * b.bg.κ * b.bg.κ)) * (X * g') by ring]
    exact vz_mul _ hg
  have hZ : vz n (ds B (X * g') * (b.bg.h * b.bg.S - b.bg.E) + b.bg.E * (b.bg.h * b.bg.dS 0 (X * g') - ds B (X * g'))) := by
    refine vz_add (by rw [mul_comm]; exact vz_mul _ hG) ?_
    exact vz_mul _ (vz_sub (vz_mul _ (vz_mono hd (Nat.le_succ n))) hG)
  have key : b.Pg g' = algebraMap K R⟦X⟧ (1 + 2 * b.e10) * ds B (X * g') +
      algebraMap K R⟦X⟧ (2 * b.e10) * (sEl B * ds B (ds B (X * g'))) -
      (b.bg.h * b.bg.dS 0 (X * g') + algebraMap K R⟦X⟧ (2 * b.e10) * (sEl B * (ds B (X * g') * (b.bg.h * b.bg.S - b.bg.E) +
        b.bg.E * (b.bg.h * b.bg.dS 0 (X * g') - ds B (X * g'))))) := by
    rw [Pg_apply]
    unfold Bg.ρ2
    simp only [b.ds_apply, b.e1_eq, b.s_eq, map_add, map_mul, map_one, map_ofNat]
    ring
  have z1 : coeff n (b.bg.h * b.bg.dS 0 (X * g')) = 0 := vz_mul _ hd n (Nat.lt_succ_self n)
  have z2 : coeff n (sEl B * (ds B (X * g') * (b.bg.h * b.bg.S - b.bg.E) +
      b.bg.E * (b.bg.h * b.bg.dS 0 (X * g') - ds B (X * g')))) = 0 := by
    rcases n with _ | m
    · exact coeff_zero_sEl_mul B _
    · rw [coeff_sEl_mul_succ, hZ m (Nat.lt_succ_self m), mul_zero]
  have c1 : coeff n (algebraMap K R⟦X⟧ (1 + 2 * b.e10) * ds B (X * g')) =
      (1 + 2 * b.e10) • (B.e * B.e * (coeff n g' * ((n : R) + 1))) := by rw [coeff_alg_mul, coeff_ds_X]
  have c2 : coeff n (algebraMap K R⟦X⟧ (2 * b.e10) * (sEl B * ds B (ds B (X * g')))) =
      (2 * b.e10) • (B.e * B.e * (coeff n g' * ((n : R) * ((n : R) + 1)))) := by
    rw [coeff_alg_mul, coeff_sEl_ds_ds]
  have c3 : coeff n (algebraMap K R⟦X⟧ (2 * b.e10) * (sEl B * (ds B (X * g') * (b.bg.h * b.bg.S - b.bg.E) +
      b.bg.E * (b.bg.h * b.bg.dS 0 (X * g') - ds B (X * g'))))) = 0 := by rw [coeff_alg_mul, z2, smul_zero]
  have hadd : ∀ x y : R⟦X⟧, coeff n (x + y) = coeff n x + coeff n y := fun x y => map_add _ x y
  rw [key, map_sub, hadd, hadd, c1, c2, z1, c3, add_zero, sub_zero, Δg, LinearMap.smul_apply]
  show _ = (1 + 2 * b.e10 * ((n : K) + 1)) • (B.e * B.e * ((n : R) + 1) * coeff n g')
  simp only [Algebra.smul_def, map_add, map_mul, map_one, map_ofNat, _root_.map_natCast]
  ring


theorem wrong_g_exists (hg : b.Diag) (p : R⟦X⟧) : ∃ g, coeff 0 g = 1 ∧ b.bg.ρ2 p g = 0 := by
  obtain ⟨u, -, hu⟩ := Tri.tri_exists (Φ := b.Pg) (Δ := Δg B b.e10) (U := ⊤) (W := ⊤)
    (fun n u h => b.coeff_Pg h) (fun _ _ _ => trivial) (fun n y _ => Δg_surj B b.e10 n (hg n) y)
    (p := -(b.bg.ρ2 p 0)) (fun _ => trivial)
  refine ⟨X * u, by simp, ?_⟩
  rw [b.ρ2_split, ← b.Pg_apply, hu]
  ring

theorem wrong_g_unique (hg : b.Diag) {p g g2 : R⟦X⟧} (h0 : coeff 0 g = 0) (h : b.bg.ρ2 p g = 0)
    (h0' : coeff 0 g2 = 0) (h' : b.bg.ρ2 p g2 = 0) : g = 0 := by
  obtain ⟨c, rfl⟩ := a_form h0
  obtain ⟨c', rfl⟩ := a_form h0'
  rw [b.ρ2_split, ← b.Pg_apply] at h h'
  have : b.Pg c = b.Pg c' := by linear_combination h - h'
  rw [Tri.tri_unique (Φ := b.Pg) (Δ := Δg B b.e10) (U := ⊤) (fun n u h => b.coeff_Pg h)
    (fun n x _ hx => Δg_inj B b.e10 n (hg n) x hx) (fun _ => trivial) (fun _ => trivial) this]

end FBack

end

end DSS.ModeShift.Series


-- ModeShiftSurj5


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

namespace FBack

variable {B : Base K R} (b : FBack B)


theorem wrong_gOf_spec (hg : b.Diag) (p : R⟦X⟧) : coeff 0 (b.gOf hg p) = 1 ∧ b.bg.ρ2 p (b.gOf hg p) = 0 :=
  Classical.choose_spec (b.g_exists hg p)


variable (hd : ∀ y : R, ∃ x, B.d x = y) {ν : K} (hν : ∀ n : ℕ, B.ℓ ^ (2 * n) ≠ ν ∧ B.ℓ ^ (2 * n + 1) ≠ ν)

include hd hν

theorem wrong_mode_of_u (hg : b.Diag) (k : ℕ) {u : R⟦X⟧} (hu : ∀ n, coeff n u ∈ Uk B ν k) (hΨ : b.Psi hg u = 0) :
    (∀ n, coeff n (b.Phi u) ∈ Vk B (B.ℓ * B.ℓ) ν k) ∧ coeff 0 (b.gOf hg (b.Phi u)) = 1 ∧
      b.bg.ρ1 (b.Phi u) (b.gOf hg (b.Phi u)) = 0 ∧ b.bg.ρ2 (b.Phi u) (b.gOf hg (b.Phi u)) = 0 :=
  ⟨fun n => b.Phi_mem hu n, (b.gOf_spec hg _).1, hΨ, (b.gOf_spec hg _).2⟩

theorem wrong_u_of_mode (hg : b.Diag) (k : ℕ) {p g : R⟦X⟧} (hp : ∀ n, coeff n p ∈ Vk B (B.ℓ * B.ℓ) ν k)
    (hg0 : coeff 0 g = 0) (hρ2 : b.bg.ρ2 p g = 0) :
    ∃! u : R⟦X⟧, (∀ n, coeff n u ∈ Uk B ν k) ∧ b.Phi u = p ∧ g = 0 ∧
      (b.Psi hg u = 0 ↔ b.bg.ρ1 p g = 0) := by
  obtain ⟨u, hu, hpu⟩ := b.Phi_exists hd hν k hp
  have hgg : g = b.gOf hg p := b.g_unique hg hg0 hρ2 (b.gOf_spec hg p).1 (b.gOf_spec hg p).2
  refine ⟨u, ⟨hu, hpu, hgg, ?_⟩, ?_⟩
  · unfold Psi
    rw [hpu, ← hgg]
  · rintro v ⟨hv, hpv, -, -⟩
    exact b.Phi_unique hd hν k hv hu (hpv.trans hpu.symm)

end FBack

end

end DSS.ModeShift.Series


-- ModeShiftSurj6


namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact
open scoped ContDiff

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem wrong_einv_sq (B : Base K R) : (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R) * (B.e * B.e) = 2 := by
  have h1 := B.e_unit.unit.inv_mul
  have h2 : (↑B.e_unit.unit : R) = B.e := B.e_unit.unit_spec
  rw [h2] at h1
  push_cast
  linear_combination (↑B.e_unit.unit⁻¹ * B.e + 1) * h1

theorem wrong_d_einv (B : Base K R) : B.d (↑B.e_unit.unit⁻¹ : R) = -↑B.e_unit.unit⁻¹ := by
  have h1 := B.e_unit.unit.inv_mul
  have h2 : (↑B.e_unit.unit : R) = B.e := B.e_unit.unit_spec
  rw [h2] at h1
  have h3 : B.d (↑B.e_unit.unit⁻¹ * B.e) = 0 := by rw [h1, Derivation.map_one_eq_zero]
  rw [Derivation.leibniz, B.d_e] at h3
  simp only [smul_eq_mul] at h3
  linear_combination (↑B.e_unit.unit⁻¹ : R) * h3 - (B.d (↑B.e_unit.unit⁻¹ : R) - ↑B.e_unit.unit⁻¹) * h1

theorem wrong_coeff_sEl (B : Base K R) (n : ℕ) :
    coeff n (sEl B) = if n = 0 then (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R) else 0 := by
  rw [sEl, coeff_C_mul, coeff_X]
  split_ifs <;> simp

theorem wrong_ds_sEl (B : Base K R) : ds B (sEl B) = 0 := by
  ext n
  rw [coeff_ds, coeff_sEl]
  rcases n with _ | m
  · simp only [zero_add, ↓reduceIte, coeff_zero_one, Nat.cast_zero, mul_one]
    linear_combination einv_sq B
  · simp only [coeff_one, show m + 1 + 1 ≠ 1 by omega, show m + 1 ≠ 0 by omega, ↓reduceIte, zero_mul,
      mul_zero]

theorem wrong_Tz_sEl (B : Base K R) : Tz B (sEl B) = 1 := by
  ext n
  rw [coeff_Tz, coeff_sEl]
  by_cases h : n = 1
  · subst h
    simp only [↓reduceIte]
    rw [Units.val_mul, Derivation.leibniz, d_einv]
    simp only [smul_eq_mul, Nat.cast_one, mul_one, map_zero]
    ring
  · simp [h]


section smooth

theorem wrong_two_half : (2 : (smoothFns)⟦X⟧) * algebraMap ℂ (smoothFns)⟦X⟧ (1 / 3) = 1 := by
  have : (2 : (smoothFns)⟦X⟧) = algebraMap ℂ (smoothFns)⟦X⟧ 2 := (map_ofNat _ 2).symm
  rw [this, ← map_mul]; norm_num


theorem wrong_smoothF_diag (h : ℝ) : (smoothFBack h).e10 = 0 := fun n => by
  show 1 + 2 * (1 : ℂ) * ((n : ℂ) + 1) ≠ 0
  have : (1 + 2 * (1 : ℂ) * ((n : ℂ) + 1)) = ((2 * n + 3 : ℕ) : ℂ) := by push_cast; ring
  rw [this]
  exact Nat.cast_ne_zero.2 (by omega)

theorem wrong_smoothF_nu (h : ℝ) (m : ℕ) : (smoothBase h).ℓ ^ m ≠ 1 := by
  have e1 : (smoothBase h).ℓ ^ m = ((Real.exp (m * h) : ℝ) : ℂ) := by
    show Complex.exp (h : ℂ) ^ m = _
    rw [← Complex.exp_nat_mul, Complex.ofReal_exp]; push_cast; rfl
  rw [e1]
  intro h1
  have h2 : Real.exp (m * h) = -1 := by exact_mod_cast h1
  linarith [Real.exp_pos (m * h)]

theorem wrong_smooth_u_of_mode (h : ℝ) (k : ℕ) {p g : (smoothFns)⟦X⟧}
    (hp : ∀ n, coeff n p ∈ FBack.Vk (smoothBase h) ((smoothBase h).ℓ * (smoothBase h).ℓ) (-1) k)
    (hg0 : coeff 0 g = 0) (hρ2 : (smoothFBack h).bg.ρ2 p g = 0) :
    ∃! u : (smoothFns)⟦X⟧, (∀ n, coeff n u ∈ FBack.Uk (smoothBase h) (-1) k) ∧ (smoothFBack h).Phi u = p ∧
      g = 0 ∧
      ((smoothFBack h).Psi (smoothF_diag h) u = 0 ↔ (smoothFBack h).bg.ρ1 p g = 0) :=
  (smoothFBack h).u_of_mode antideriv (fun m => ⟨smoothF_nu h _, smoothF_nu h _⟩) (smoothF_diag h) k hp hg0 hρ2

end smooth

end

end DSS.ModeShift.Series

