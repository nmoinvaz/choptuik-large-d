import DSS.ModeShiftTri
import DSS.ModeShiftSeries
import DSS.ModeShiftModes
import DSS.ModeShiftReact

/-!
# A background at finite D on formal series, and the operator u ↦ D²u + κ a (#1329, piece 5)

`FBack B` is a `Bg` (piece 4's background, with the hypotheses `wave`, `metric`, `mom`, `comm`) over the series
`R⟦X⟧` of the series frame, with `∂_s = ds B`, `D = a (∂_τ − 2 X ∂_X)`, s = e^{2τ} X, the constants h and e₁ of
K, and the invariance under the change of scale by half an echo (`S_a`, `S_φ`). The relations are hypotheses: no
solution is exhibited here (but see `ModeShiftSurjSmooth.lean`, the trivial background φ = 0).
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

/-- The coefficients of x below n vanish. -/
def vz (n : ℕ) (x : R⟦X⟧) : Prop := ∀ j < n, coeff j x = 0

theorem vz_iff (n : ℕ) (x : R⟦X⟧) : vz n x ↔ X ^ n ∣ x := (X_pow_dvd_iff).symm

theorem vz_mul {n : ℕ} {y : R⟦X⟧} (x : R⟦X⟧) (h : vz n y) : vz n (x * y) :=
  (vz_iff n _).2 (Dvd.dvd.mul_left ((vz_iff n _).1 h) x)

theorem vz_add {n : ℕ} {x y : R⟦X⟧} (hx : vz n x) (hy : vz n y) : vz n (x + y) :=
  (vz_iff n _).2 (dvd_add ((vz_iff n _).1 hx) ((vz_iff n _).1 hy))

theorem vz_sub {n : ℕ} {x y : R⟦X⟧} (hx : vz n x) (hy : vz n y) : vz n (x - y) :=
  (vz_iff n _).2 (dvd_sub ((vz_iff n _).1 hx) ((vz_iff n _).1 hy))

theorem vz_X_mul {n : ℕ} {y : R⟦X⟧} (h : vz n y) : vz (n + 1) (X * y) :=
  (vz_iff _ _).2 (by rw [pow_succ']; exact mul_dvd_mul_left X ((vz_iff n _).1 h))

theorem vz_mono {m n : ℕ} {x : R⟦X⟧} (h : vz n x) (hmn : m ≤ n) : vz m x :=
  fun j hj => h j (hj.trans_le hmn)

/-- s = e^{2τ} X, the series with ∂_s s = 1 and D s = 0. -/
def sEl (B : Base K R) : R⟦X⟧ := C ((↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R)) * X

structure FBack (B : Base K R) where
  bg : Bg K R⟦X⟧
  a : R⟦X⟧
  ε : K
  h0 : K
  e10 : K
  a_unit : IsUnit a
  ε_sq : ε * ε = 1
  hds : bg.ds = ds B
  hD : bg.D = a • Tz B
  h_eq : bg.h = algebraMap K R⟦X⟧ h0
  e1_eq : bg.e1 = algebraMap K R⟦X⟧ e10
  s_eq : bg.s = sEl B
  S_a : B.ℓ • Sr B a = a
  S_φ : Sr B bg.φ = ε • bg.φ

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem D_apply (x : R⟦X⟧) : b.bg.D x = b.a * Tz B x := by
  rw [b.hD]; rfl

theorem ds_apply (x : R⟦X⟧) : b.bg.ds x = ds B x := by rw [b.hds]

theorem S_D_fb (x : R⟦X⟧) : b.bg.D (Sr B x) = B.ℓ • Sr B (b.bg.D x) := by
  rw [D_apply, D_apply, Tz_Sr, map_mul, ← smul_mul_assoc, b.S_a]

/-- ∂_s of X a' minus h κ² X a', whose lowest coefficient is e² (n + 1) a'_n. -/
def Pa : R⟦X⟧ →ₗ[K] R⟦X⟧ where
  toFun a' := ds B (X * a') - b.bg.h * b.bg.κ ^ 2 * (X * a')
  map_add' x y := by simp only [mul_add, map_add]; ring
  map_smul' c x := by
    simp only [mul_smul_comm, Derivation.map_smul, RingHom.id_apply, smul_sub]

theorem coeff_Pa {n : ℕ} {a' : R⟦X⟧} (h : vz n a') :
    coeff n (b.Pa a') = B.e * B.e * (coeff n a' * ((n : R) + 1)) := by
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

/-- The map x ↦ e² (n + 1) x of the coefficient ring: the lowest coefficient of ∂_s. -/
def Δa (B : Base K R) (n : ℕ) : R →ₗ[K] R := LinearMap.mulLeft K (B.e * B.e * ((n : R) + 1))

theorem Δa_surj (B : Base K R) (n : ℕ) (y : R) : ∃ x ∈ (⊤ : Submodule K R), Δa B n x = y :=
  ⟨w B n * y, trivial, by
    show B.e * B.e * ((n : R) + 1) * (w B n * y) = y
    have := w_cancel B n y
    linear_combination this⟩

theorem Δa_inj (B : Base K R) (n : ℕ) (x : R) (h : Δa B n x = 0) : x = 0 := by
  have h1 : B.e * B.e * ((n : R) + 1) * x = 0 := h
  calc x = (w B n * (B.e * B.e * ((n : R) + 1))) * x := by rw [w_mul, one_mul]
    _ = w B n * (B.e * B.e * ((n : R) + 1) * x) := by ring
    _ = 0 := by rw [h1, mul_zero]

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem Pa_tri (n : ℕ) (a' : R⟦X⟧) (h : ∀ j < n, coeff j a' = 0) :
    coeff n (b.Pa a') = Δa B n (coeff n a') := by
  rw [coeff_Pa b h]
  show _ = B.e * B.e * ((n : R) + 1) * coeff n a'
  ring

/-- The right side of the equation for a. -/
def rhsA (u : R⟦X⟧) : R⟦X⟧ := b.bg.h * (b.bg.κ * b.bg.D (b.bg.D u) - b.bg.D u * b.bg.D b.bg.κ)

theorem AEq_iff (u a' : R⟦X⟧) : b.bg.AEq u (X * a') ↔ b.Pa a' = b.rhsA u := by
  unfold Bg.AEq rhsA
  rw [b.ds_apply]
  show _ ↔ ds B (X * a') - b.bg.h * b.bg.κ ^ 2 * (X * a') = _
  constructor <;> intro h <;> linear_combination h

theorem Pa_exists (r : R⟦X⟧) : ∃ a', b.Pa a' = r := by
  obtain ⟨u, -, hu⟩ := Tri.tri_exists (Φ := b.Pa) (Δ := Δa B) (U := ⊤) (W := ⊤)
    (fun n u h => b.Pa_tri n u h) (fun _ _ _ => trivial) (fun n y _ => Δa_surj B n y) (p := r) (fun _ => trivial)
  exact ⟨u, hu⟩

theorem Pa_order {n : ℕ} {a' : R⟦X⟧} (h : vz n (b.Pa a')) : vz n a' :=
  Tri.tri_order (Φ := b.Pa) (Δ := Δa B) (U := ⊤) (fun n u h => b.Pa_tri n u h)
    (fun n x _ hx => Δa_inj B n x hx) (fun _ => trivial) h

theorem Pa_unique {a' a'' : R⟦X⟧} (h : b.Pa a' = b.Pa a'') : a' = a'' :=
  Tri.tri_unique (Φ := b.Pa) (Δ := Δa B) (U := ⊤) (fun n u h => b.Pa_tri n u h)
    (fun n x _ hx => Δa_inj B n x hx) (fun _ => trivial) (fun _ => trivial) h

theorem a_exists (u : R⟦X⟧) : ∃ a, coeff 0 a = 0 ∧ b.bg.AEq u a := by
  obtain ⟨a', ha'⟩ := b.Pa_exists (b.rhsA u)
  exact ⟨X * a', by simp, (b.AEq_iff u a').2 ha'⟩

theorem a_form {a : R⟦X⟧} (h : coeff 0 a = 0) : ∃ a', a = X * a' := by
  obtain ⟨a', ha'⟩ := (X_dvd_iff (R := R) (φ := a)).2 (by rwa [← coeff_zero_eq_constantCoeff_apply])
  exact ⟨a', ha'⟩

/-- **The solution of the amplitude equation with a(0) = 0 is unique.** -/
theorem aeq_unique {u a a2 : R⟦X⟧} (h0 : coeff 0 a = 0) (h : b.bg.AEq u a) (h0' : coeff 0 a2 = 0)
    (h' : b.bg.AEq u a2) : a = a2 := by
  obtain ⟨c, rfl⟩ := a_form h0
  obtain ⟨c', rfl⟩ := a_form h0'
  rw [b.Pa_unique (((b.AEq_iff u c).1 h).trans ((b.AEq_iff u c').1 h').symm)]

theorem vz_Tz {n : ℕ} {x : R⟦X⟧} (h : vz n x) : vz n (Tz B x) := by
  intro j hj
  rw [coeff_Tz, h j hj]
  simp

theorem vz_D {n : ℕ} {x : R⟦X⟧} (h : vz n x) : vz n (b.bg.D x) := by
  rw [D_apply]; exact vz_mul _ (vz_Tz h)

/-- a vanishes to one order more than u. -/
theorem a_vz {n : ℕ} {u a : R⟦X⟧} (hu : vz n u) (h0 : coeff 0 a = 0) (h : b.bg.AEq u a) : vz (n + 1) a := by
  obtain ⟨c, rfl⟩ := a_form h0
  have h1 := (b.AEq_iff u c).1 h
  have h2 : vz n (b.rhsA u) :=
    vz_mul _ (vz_sub (vz_mul _ (b.vz_D (b.vz_D hu))) (by rw [mul_comm]; exact vz_mul _ (b.vz_D hu)))
  exact vz_X_mul (b.Pa_order (by rw [h1]; exact h2))

theorem AEq_add {u v a a' : R⟦X⟧} (h : b.bg.AEq u a) (h' : b.bg.AEq v a') : b.bg.AEq (u + v) (a + a') := by
  unfold Bg.AEq at *
  simp only [map_add]
  linear_combination h + h'

theorem AEq_smul (c : K) {u a : R⟦X⟧} (h : b.bg.AEq u a) : b.bg.AEq (c • u) (c • a) := by
  unfold Bg.AEq at *
  simp only [Derivation.map_smul]
  simp only [Algebra.smul_def]
  linear_combination (algebraMap K R⟦X⟧ c) * h

open Classical in
/-- The amplitude a(u) with a(0) = 0. -/
def aOf (u : R⟦X⟧) : R⟦X⟧ := Classical.choose (b.a_exists u)

theorem aOf_spec (u : R⟦X⟧) : coeff 0 (b.aOf u) = 0 ∧ b.bg.AEq u (b.aOf u) :=
  Classical.choose_spec (b.a_exists u)

theorem aOf_unique {u a : R⟦X⟧} (h0 : coeff 0 a = 0) (h : b.bg.AEq u a) : a = b.aOf u :=
  b.aeq_unique h0 h (b.aOf_spec u).1 (b.aOf_spec u).2

/-- u ↦ a(u) is K-linear. -/
def aMap : R⟦X⟧ →ₗ[K] R⟦X⟧ where
  toFun := b.aOf
  map_add' u v := (b.aOf_unique (by rw [map_add, (b.aOf_spec u).1, (b.aOf_spec v).1, add_zero])
    (b.AEq_add (b.aOf_spec u).2 (b.aOf_spec v).2)).symm
  map_smul' c u := (b.aOf_unique (by rw [coeff_smul, (b.aOf_spec u).1, smul_zero])
    (b.AEq_smul c (b.aOf_spec u).2)).symm

theorem aMap_spec (u : R⟦X⟧) : coeff 0 (b.aMap u) = 0 ∧ b.bg.AEq u (b.aMap u) := b.aOf_spec u

theorem Sκ_fb : B.ℓ • Sr B b.bg.κ = b.ε • b.bg.κ := by
  have h := b.S_D_fb b.bg.φ
  rw [b.S_φ, Derivation.map_smul] at h
  exact h.symm

theorem Sκ_D_fb : (B.ℓ * B.ℓ) • Sr B (b.bg.D b.bg.κ) = b.ε • b.bg.D b.bg.κ := by
  have h := b.S_D_fb b.bg.κ
  have h1 := congrArg b.bg.D b.Sκ_fb
  rw [Derivation.map_smul, Derivation.map_smul, h, smul_smul] at h1
  exact h1

theorem S_DDu (u : R⟦X⟧) : b.bg.D (b.bg.D (Sr B u)) = (B.ℓ * B.ℓ) • Sr B (b.bg.D (b.bg.D u)) := by
  rw [b.S_D_fb, Derivation.map_smul, b.S_D_fb, smul_smul]

theorem S_h : Sr B b.bg.h = b.bg.h := by
  rw [b.h_eq]; exact (Sr B).commutes _

theorem aMap_S (u : R⟦X⟧) : b.aMap (Sr B u) = (B.ℓ * b.ε) • Sr B (b.aMap u) := by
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

/-- u ↦ D²u + κ a(u): the momentum p of the mode generated by u. -/
def Phi : R⟦X⟧ →ₗ[K] R⟦X⟧ where
  toFun u := b.bg.D (b.bg.D u) + b.bg.κ * b.aMap u
  map_add' u v := by simp only [map_add, mul_add]; ring
  map_smul' c u := by
    simp only [Derivation.map_smul, LinearMap.map_smul, RingHom.id_apply, smul_add, mul_smul_comm]

theorem Phi_S (u : R⟦X⟧) : b.Phi (Sr B u) = (B.ℓ * B.ℓ) • Sr B (b.Phi u) := by
  show b.bg.D (b.bg.D (Sr B u)) + b.bg.κ * b.aMap (Sr B u) =
    (B.ℓ * B.ℓ) • Sr B (b.bg.D (b.bg.D u) + b.bg.κ * b.aMap u)
  rw [b.S_DDu, b.aMap_S, map_add, map_mul, smul_add, mul_smul_comm]
  congr 1
  have h1 : (B.ℓ * B.ℓ) • Sr B b.bg.κ = (B.ℓ * b.ε) • b.bg.κ := by rw [mul_smul, b.Sκ_fb, smul_smul]
  rw [← smul_mul_assoc (B.ℓ * B.ℓ), h1, smul_mul_assoc]

theorem Tz_X_pow_mul (n : ℕ) (k : R⟦X⟧) : Tz B (X ^ n * k) = X ^ n * (Tz B k - (2 * (n : R⟦X⟧)) * k) := by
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

/-- D on X^n k is X^n times D_n k. -/
def Dn (n : ℕ) (k : R⟦X⟧) : R⟦X⟧ := b.a * (Tz B k - (2 * (n : R⟦X⟧)) * k)

theorem D_X_pow_mul (n : ℕ) (k : R⟦X⟧) : b.bg.D (X ^ n * k) = X ^ n * b.Dn n k := by
  rw [D_apply, Tz_X_pow_mul]; unfold Dn; ring

/-- ξ_n x = a₀ (d x − 2 n x): D on the lowest coefficient of a series that vanishes below n. -/
def ξ (n : ℕ) : R →ₗ[K] R :=
  LinearMap.mulLeft K (coeff 0 b.a) ∘ₗ ((B.d : R →ₗ[K] R) - LinearMap.mulLeft K (2 * (n : R)))

theorem ξ_apply (n : ℕ) (x : R) : b.ξ n x = coeff 0 b.a * (B.d x - 2 * (n : R) * x) := rfl

theorem coeff_zero_Dn (n : ℕ) (k : R⟦X⟧) : coeff 0 (b.Dn n k) = b.ξ n (coeff 0 k) := by
  rw [ξ_apply]
  unfold Dn
  rw [coeff_zero_eq_constantCoeff_apply, map_mul, map_sub, map_mul, ← coeff_zero_eq_constantCoeff_apply,
    ← coeff_zero_eq_constantCoeff_apply, coeff_zero_eq_constantCoeff_apply k, coeff_Tz]
  simp [coeff_zero_eq_constantCoeff_apply, map_ofNat]

/-- **The lowest coefficient of Φ.** -/
theorem Phi_tri (n : ℕ) (u : R⟦X⟧) (hu : vz n u) : coeff n (b.Phi u) = (b.ξ n ∘ₗ b.ξ n) (coeff n u) := by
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
