import DSS.ModeShiftSurj3

/-!
# The equation for g is triangular with nonzero diagonal (#1329, piece 5)

ρ₂(p, g) is affine in g. Write g = X g′. Its linear part has lowest coefficient
e² (n + 1) (1 + 2 e₁ (n + 1)) g′_n at level n, which is invertible when 1 + 2 e₁ (n + 1) ≠ 0. So for every p there is
exactly one g with g(0) = 0 and ρ₂(p, g) = 0, at any D with that factor nonzero.
-/

namespace DSS.ModeShift.Series

noncomputable section

set_option linter.unusedSimpArgs false
set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

open PowerSeries Derivation DSS.ModeShiftReact

variable {K R : Type*} [Field K] [CharZero K] [CommRing R] [Algebra K R]

theorem vz_ds {B : Base K R} {n : ℕ} {g : R⟦X⟧} (h : vz (n + 1) g) : vz n (ds B g) := by
  intro j hj
  rw [coeff_ds, h (j + 1) (by omega)]
  simp

theorem coeff_sEl_mul_succ (B : Base K R) (m : ℕ) (y : R⟦X⟧) :
    coeff (m + 1) (sEl B * y) = ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) * coeff m y := by
  rw [sEl, mul_assoc, coeff_C_mul, coeff_succ_X_mul]

theorem coeff_zero_sEl_mul (B : Base K R) (y : R⟦X⟧) : coeff 0 (sEl B * y) = 0 := by
  simp [sEl, mul_assoc]

theorem vz_sEl_mul {B : Base K R} {n : ℕ} {y : R⟦X⟧} (h : vz n y) : vz (n + 1) (sEl B * y) := by
  rw [sEl, mul_assoc]
  exact vz_mul _ (vz_X_mul h)

theorem coeff_alg_mul (c : K) (y : R⟦X⟧) (n : ℕ) : coeff n (algebraMap K R⟦X⟧ c * y) = c • coeff n y := by
  rw [← Algebra.smul_def, coeff_smul]

/-- The lowest coefficient of Pg at level n: e² (n + 1) (1 + 2 e₁ (n + 1)). -/
def Δg (B : Base K R) (e10 : K) (n : ℕ) : R →ₗ[K] R := (1 + 2 * e10 * ((n : K) + 1)) • Δa B n

theorem Δg_surj (B : Base K R) (e10 : K) (n : ℕ) (h : 1 + 2 * e10 * ((n : K) + 1) ≠ 0) (y : R) :
    ∃ x ∈ (⊤ : Submodule K R), Δg B e10 n x = y := by
  obtain ⟨x, -, hx⟩ := Δa_surj B n y
  refine ⟨(1 + 2 * e10 * ((n : K) + 1))⁻¹ • x, trivial, ?_⟩
  rw [Δg, LinearMap.smul_apply, _root_.map_smul, hx, smul_smul, mul_inv_cancel₀ h, one_smul]

theorem Δg_inj (B : Base K R) (e10 : K) (n : ℕ) (h : 1 + 2 * e10 * ((n : K) + 1) ≠ 0) (x : R)
    (hx : Δg B e10 n x = 0) : x = 0 := by
  rw [Δg, LinearMap.smul_apply, smul_eq_zero] at hx
  exact Δa_inj B n x (hx.resolve_left h)

namespace FBack

variable {B : Base K R} (b : FBack B)

theorem dS_zero (g : R⟦X⟧) : b.bg.dS 0 g = -(2 * b.bg.κ * b.bg.κ * g) := by
  unfold Bg.dS
  simp only [map_zero, mul_zero, add_zero, zero_sub]
  ring

/-- ρ₂(0, g), the part of ρ₂ linear in g. -/
def Lg : R⟦X⟧ →ₗ[K] R⟦X⟧ where
  toFun g := b.bg.ρ2 0 g
  map_add' x y := by
    unfold Bg.ρ2
    simp only [b.dS_zero, map_add]
    ring
  map_smul' c x := by
    unfold Bg.ρ2
    simp only [b.dS_zero, Derivation.map_smul, RingHom.id_apply, smul_eq_mul]
    simp only [Algebra.smul_def]
    ring

theorem ρ2_split (p g : R⟦X⟧) : b.bg.ρ2 p g = b.bg.ρ2 0 g + b.bg.ρ2 p 0 := by
  unfold Bg.ρ2
  have h1 : b.bg.dS p g = b.bg.dS p 0 + b.bg.dS 0 g := by
    unfold Bg.dS
    simp only [map_zero, mul_zero, add_zero, zero_sub]
    ring
  rw [h1]
  simp only [map_zero, b.dS_zero]
  ring

/-- g = X g′: the linear part of ρ₂. -/
def Pg : R⟦X⟧ →ₗ[K] R⟦X⟧ := b.Lg ∘ₗ LinearMap.mulLeft K X

theorem Pg_apply (g' : R⟦X⟧) : b.Pg g' = b.bg.ρ2 0 (X * g') := rfl

theorem coeff_ds_X (n : ℕ) (g' : R⟦X⟧) : coeff n (ds B (X * g')) = B.e * B.e * (coeff n g' * ((n : R) + 1)) := by
  rw [coeff_ds, coeff_succ_X_mul]

theorem coeff_sEl_ds_ds (n : ℕ) (g' : R⟦X⟧) :
    coeff n (sEl B * ds B (ds B (X * g'))) = B.e * B.e * (coeff n g' * ((n : R) * ((n : R) + 1))) := by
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

theorem coeff_Pg {n : ℕ} {g' : R⟦X⟧} (h : vz n g') :
    coeff n (b.Pg g') = Δg B b.e10 n (coeff n g') := by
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

/-- The hypothesis that the diagonal 1 + 2 e₁ (n + 1) never vanishes (true for every D > 2). -/
def Diag (b : FBack B) : Prop := ∀ n : ℕ, 1 + 2 * b.e10 * ((n : K) + 1) ≠ 0

theorem g_exists (hg : b.Diag) (p : R⟦X⟧) : ∃ g, coeff 0 g = 0 ∧ b.bg.ρ2 p g = 0 := by
  obtain ⟨u, -, hu⟩ := Tri.tri_exists (Φ := b.Pg) (Δ := Δg B b.e10) (U := ⊤) (W := ⊤)
    (fun n u h => b.coeff_Pg h) (fun _ _ _ => trivial) (fun n y _ => Δg_surj B b.e10 n (hg n) y)
    (p := -(b.bg.ρ2 p 0)) (fun _ => trivial)
  refine ⟨X * u, by simp, ?_⟩
  rw [b.ρ2_split, ← b.Pg_apply, hu]
  ring

/-- **The solution g with g(0) = 0 is unique.** -/
theorem g_unique (hg : b.Diag) {p g g2 : R⟦X⟧} (h0 : coeff 0 g = 0) (h : b.bg.ρ2 p g = 0)
    (h0' : coeff 0 g2 = 0) (h' : b.bg.ρ2 p g2 = 0) : g = g2 := by
  obtain ⟨c, rfl⟩ := a_form h0
  obtain ⟨c', rfl⟩ := a_form h0'
  rw [b.ρ2_split, ← b.Pg_apply] at h h'
  have : b.Pg c = b.Pg c' := by linear_combination h - h'
  rw [Tri.tri_unique (Φ := b.Pg) (Δ := Δg B b.e10) (U := ⊤) (fun n u h => b.coeff_Pg h)
    (fun n x _ hx => Δg_inj B b.e10 n (hg n) x hx) (fun _ => trivial) (fun _ => trivial) this]

end FBack

end

end DSS.ModeShift.Series
