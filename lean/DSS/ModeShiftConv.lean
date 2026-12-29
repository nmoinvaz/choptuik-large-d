import DSS.ModeShiftSeries
import DSS.ModeShiftSmooth
import Mathlib.Topology.ContinuousMap.Compact
import Mathlib.Analysis.Normed.Module.Basic
import Mathlib.Analysis.Normed.Module.Seminorm.Basic
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Normed.Field.Basic
import Mathlib.Analysis.SpecificLimits.Basic

/-!
# Convergence in z of the series solution (#1329, second piece, item 3)

`Series.volterra` gives the series solution (x, y) of the 2 × 2 system `ds x = M x + r` for formal power series.
Here a seminorm `N` on the algebra of coefficients (submultiplicative, homogeneous over ℂ) turns geometric bounds on
the coefficients of M and r into a geometric bound on those of x and y: the radius in z is positive. The seminorm is
what the base needs: on smooth functions of τ the sup norm over one period is one, for periodic coefficients.
-/

namespace DSS.ModeShift.Series

noncomputable section

open PowerSeries

variable {R : Type*} [CommRing R] [Algebra ℂ R]

/-- N (w n) = N (e⁻²) / (n + 1). -/
theorem N_w (B : Base ℂ R) (N : Seminorm ℂ R) (n : ℕ) :
    N (w B n) = N ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) / (n + 1) := by
  have : w B n = ((n + 1 : ℂ)⁻¹) • (↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) : R) := by
    rw [w, mul_comm, Algebra.smul_def]
  rw [this, map_smul_eq_mul]
  simp [norm_inv, div_eq_inv_mul]
  left
  rw [show (n : ℂ) + 1 = ((n + 1 : ℕ) : ℂ) by push_cast; ring, Complex.norm_natCast]
  push_cast; ring

/-- A product term of the recursion: coefficient i of a series bounded by A qⁱ times an earlier value bounded by K Qʲ. -/
theorem term_bound (N : Seminorm ℂ R) (hN : ∀ x y : R, N (x * y) ≤ N x * N y) {A q K Q : ℝ} (hA : 0 ≤ A) (hq : 0 ≤ q)
    (hK : 0 ≤ K) (hqQ : q ≤ Q) {n i j : ℕ} (hij : i + j = n) {x y : R} (hx : N x ≤ A * q ^ i) (hy : N y ≤ K * Q ^ j) :
    N (x * y) ≤ A * K * Q ^ n := by
  have hQ0 : 0 ≤ Q := hq.trans hqQ
  have e1 : q ^ i * Q ^ j ≤ Q ^ n := by
    rw [← hij, pow_add]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hq hqQ _) (pow_nonneg hQ0 _)
  have h1 : N x * N y ≤ (A * q ^ i) * (K * Q ^ j) :=
    mul_le_mul hx hy (apply_nonneg _ _) (by positivity)
  have h2 : (A * q ^ i) * (K * Q ^ j) = A * K * (q ^ i * Q ^ j) := by ring
  have h3 : A * K * (q ^ i * Q ^ j) ≤ A * K * Q ^ n := mul_le_mul_of_nonneg_left e1 (by positivity)
  exact (hN _ _).trans (h1.trans (h2 ▸ h3))

/-- One coefficient of the recursion, bounded from the bounds of the earlier ones. -/
theorem step_bound (B : Base ℂ R) (N : Seminorm ℂ R) (hN : ∀ x y : R, N (x * y) ≤ N x * N y) {A q K Q c₀ : ℝ}
    (hA : 0 ≤ A) (hq : 0 ≤ q) (hK : 0 ≤ K) (hqQ : q ≤ Q) (hQ : 1 ≤ Q)
    (hc : N ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) ≤ c₀) (u v t : R⟦X⟧) (hu : ∀ i, N (coeff i u) ≤ A * q ^ i)
    (hv : ∀ i, N (coeff i v) ≤ A * q ^ i) (ht : ∀ i, N (coeff i t) ≤ A * q ^ i) (X Y : ℕ → R) (n : ℕ)
    (hX : ∀ j ≤ n, N (X j) ≤ K * Q ^ j) (hY : ∀ j ≤ n, N (Y j) ≤ K * Q ^ j) :
    N (w B n * (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) + coeff n t)) ≤
      c₀ * (A * (2 * K + 1)) * Q ^ n := by
  have hQ0 : 0 ≤ Q := by linarith
  have hp : ∀ p ∈ Finset.antidiagonal n,
      N (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) ≤ 2 * (A * K * Q ^ n) := by
    intro p hp
    have hpn : p.1 + p.2 = n := Finset.mem_antidiagonal.1 hp
    have f1 := term_bound N hN hA hq hK hqQ hpn (hu p.1) (hX p.2 (by omega))
    have f2 := term_bound N hN hA hq hK hqQ hpn (hv p.1) (hY p.2 (by omega))
    have := map_add_le_add N (coeff p.1 u * X p.2) (coeff p.1 v * Y p.2)
    linarith
  have hsum : N (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2)) ≤
      (n + 1) * (2 * (A * K * Q ^ n)) := by
    refine (Finset.le_sum_of_subadditive N (map_zero N).le (map_add_le_add N) _ _).trans ?_
    refine (Finset.sum_le_sum hp).trans ?_
    rw [Finset.sum_const, Finset.Nat.card_antidiagonal, nsmul_eq_mul]
    push_cast; exact le_rfl
  have hQn : 1 ≤ Q ^ n := one_le_pow₀ hQ
  have ht' : N (coeff n t) ≤ A * Q ^ n := (ht n).trans (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ hq hqQ _) hA)
  have hinner : N (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) + coeff n t) ≤
      (n + 1) * (A * (2 * K + 1) * Q ^ n) := by
    refine (map_add_le_add N _ _).trans ?_
    have : (n + 1 : ℝ) * (A * (2 * K + 1) * Q ^ n) = (n + 1) * (2 * (A * K * Q ^ n)) + (n + 1) * (A * Q ^ n) := by
      ring
    rw [this]
    have h1 : A * Q ^ n ≤ (n + 1) * (A * Q ^ n) := by
      have : (1 : ℝ) ≤ n + 1 := by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]
      nlinarith [mul_nonneg hA (pow_nonneg hQ0 n)]
    linarith
  have hw : N (w B n) ≤ c₀ / (n + 1) := by
    rw [N_w]; exact div_le_div_of_nonneg_right hc (by positivity)
  calc _ ≤ N (w B n) * N (∑ p ∈ Finset.antidiagonal n, (coeff p.1 u * X p.2 + coeff p.1 v * Y p.2) + coeff n t) :=
        hN _ _
    _ ≤ (c₀ / (n + 1)) * ((n + 1) * (A * (2 * K + 1) * Q ^ n)) :=
        mul_le_mul hw hinner (apply_nonneg _ _) (by
          have : 0 ≤ c₀ := (apply_nonneg N _).trans hc
          positivity)
    _ = _ := by field_simp

/-- **Geometric bounds on the series solution** (item 3 of the second piece of #1329). Let `N` be a seminorm on the
coefficient algebra with `N (x y) ≤ N x N y`, and let the six series of the system `ds x = m₁₁ x + m₁₂ y + r₁`,
`ds y = m₂₁ x + m₂₂ y + r₂` have coefficients bounded by `A qⁱ`. Let `N (e⁻² as an element) ≤ c₀` and let the constant
terms of `x` and `y` be bounded by `K ≥ 1`. Then every coefficient of `x` and `y` is bounded by `K Qⁿ`, with
`Q = max 1 (max q (3 c₀ A))`: the series have a positive radius of convergence in `N`. -/
theorem coeff_bound (B : Base ℂ R) (N : Seminorm ℂ R) (hN : ∀ x y : R, N (x * y) ≤ N x * N y) {A q K c₀ : ℝ}
    (hA : 0 ≤ A) (hq : 0 ≤ q) (hK : 1 ≤ K) (hc : N ↑(B.e_unit.unit⁻¹ * B.e_unit.unit⁻¹) ≤ c₀)
    {m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x y : R⟦X⟧} (h₁₁ : ∀ i, N (coeff i m₁₁) ≤ A * q ^ i)
    (h₁₂ : ∀ i, N (coeff i m₁₂) ≤ A * q ^ i) (h₂₁ : ∀ i, N (coeff i m₂₁) ≤ A * q ^ i)
    (h₂₂ : ∀ i, N (coeff i m₂₂) ≤ A * q ^ i) (g₁ : ∀ i, N (coeff i r₁) ≤ A * q ^ i)
    (g₂ : ∀ i, N (coeff i r₂) ≤ A * q ^ i) (hx : ds B x = m₁₁ * x + m₁₂ * y + r₁)
    (hy : ds B y = m₂₁ * x + m₂₂ * y + r₂) (hx₀ : N (coeff 0 x) ≤ K) (hy₀ : N (coeff 0 y) ≤ K) (n : ℕ) :
    N (coeff n x) ≤ K * (max 1 (max q (3 * c₀ * A))) ^ n ∧ N (coeff n y) ≤ K * (max 1 (max q (3 * c₀ * A))) ^ n := by
  set Q := max 1 (max q (3 * c₀ * A)) with hQdef
  have hQ : 1 ≤ Q := le_max_left _ _
  have hqQ : q ≤ Q := (le_max_left _ _).trans (le_max_right _ _)
  have hcQ : 3 * c₀ * A ≤ Q := (le_max_right _ _).trans (le_max_right _ _)
  have hK0 : 0 ≤ K := by linarith
  have hc0 : 0 ≤ c₀ := (apply_nonneg N _).trans hc
  induction n using Nat.strong_induction_on with
  | _ n ih =>
    cases n with
    | zero => exact ⟨by simpa using hx₀, by simpa using hy₀⟩
    | succ n =>
      have ihx : ∀ j ≤ n, N (coeff j x) ≤ K * Q ^ j := fun j hj => (ih j (by omega)).1
      have ihy : ∀ j ≤ n, N (coeff j y) ≤ K * Q ^ j := fun j hj => (ih j (by omega)).2
      have key : c₀ * (A * (2 * K + 1)) * Q ^ n ≤ K * Q ^ (n + 1) := by
        have : c₀ * (A * (2 * K + 1)) ≤ K * Q := by
          have h3 : c₀ * (A * (2 * K + 1)) ≤ 3 * c₀ * A * K := by
            have : 0 ≤ c₀ * A := mul_nonneg hc0 hA
            nlinarith
          exact h3.trans (by nlinarith)
        calc _ ≤ (K * Q) * Q ^ n := mul_le_mul_of_nonneg_right this (by positivity)
          _ = _ := by ring
      have s1 := step_bound B N hN hA hq hK0 hqQ hQ hc m₁₁ m₁₂ r₁ h₁₁ h₁₂ g₁ (fun j => coeff j x) (fun j => coeff j y)
        n ihx ihy
      have s2 := step_bound B N hN hA hq hK0 hqQ hQ hc m₂₁ m₂₂ r₂ h₂₁ h₂₂ g₂ (fun j => coeff j x) (fun j => coeff j y)
        n ihx ihy
      rw [coeff_succ_of_ds B hx, coeff_rhs]
      rw [coeff_succ_of_ds B hy, coeff_rhs]
      exact ⟨s1.trans key, s2.trans key⟩

/-- With the bound of `coeff_bound`, `∑ N (xₙ) rⁿ` converges for `Q r < 1` and is at most `K / (1 - Q r)`: the series
converges absolutely in `N` for `|z| < 1 / Q`. -/
theorem summable_radius (N : Seminorm ℂ R) {x : R⟦X⟧} {K Q : ℝ} (hQ : 0 ≤ Q)
    (hb : ∀ n, N (coeff n x) ≤ K * Q ^ n) {r : ℝ} (hr : 0 ≤ r) (hQr : Q * r < 1) :
    Summable (fun n => N (coeff n x) * r ^ n) ∧ ∑' n, N (coeff n x) * r ^ n ≤ K / (1 - Q * r) := by
  have hg : Summable (fun n : ℕ => K * (Q * r) ^ n) :=
    (summable_geometric_of_lt_one (by positivity) hQr).mul_left K
  have hle : ∀ n, N (coeff n x) * r ^ n ≤ K * (Q * r) ^ n := fun n => by
    rw [mul_pow, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right (hb n) (pow_nonneg hr n)
  have hs := Summable.of_nonneg_of_le (fun n => mul_nonneg (apply_nonneg N _) (pow_nonneg hr n)) hle hg
  refine ⟨hs, (hs.tsum_le_tsum hle hg).trans ?_⟩
  rw [tsum_mul_left, tsum_geometric_of_lt_one (by positivity) hQr, div_eq_mul_inv]

/-- Restriction of a smooth function to `[a, b]`. -/
def restrictIcc (a b : ℝ) : smoothFns →ₗ[ℂ] C(Set.Icc a b, ℂ) where
  toFun f := ⟨fun x => f.1 x, (sm f).continuous.comp continuous_subtype_val⟩
  map_add' _ _ := rfl
  map_smul' _ _ := rfl

/-- The sup of `‖f‖` over `[a, b]`, a seminorm on the smooth functions. -/
def supN (a b : ℝ) : Seminorm ℂ smoothFns := (normSeminorm ℂ C(Set.Icc a b, ℂ)).comp (restrictIcc a b)

theorem supN_mul (a b : ℝ) (f g : smoothFns) : supN a b (f * g) ≤ supN a b f * supN a b g := by
  have : restrictIcc a b (f * g) = restrictIcc a b f * restrictIcc a b g := rfl
  simp only [supN, Seminorm.comp_apply, coe_normSeminorm, this]
  exact norm_mul_le _ _

/-- `coeff_bound` over the smooth functions with the seminorm `supN a b` (sup over `[a, b]`): the constant `c₀` is the
value of the seminorm at `e⁻²`, so only the bounds on the coefficients of the system and the constant terms are
hypotheses. The series then converge absolutely in `supN a b` for `|z| < 1 / Q` (`summable_radius`), where the
`Q = max 1 (max q (3 c₀ A))` of `coeff_bound` depends on those bounds only. -/
theorem smooth_coeff_bound (h a b : ℝ) {A q K : ℝ} (hA : 0 ≤ A) (hq : 0 ≤ q) (hK : 1 ≤ K)
    {m₁₁ m₁₂ m₂₁ m₂₂ r₁ r₂ x y : smoothFns⟦X⟧} (h₁₁ : ∀ i, supN a b (coeff i m₁₁) ≤ A * q ^ i)
    (h₁₂ : ∀ i, supN a b (coeff i m₁₂) ≤ A * q ^ i) (h₂₁ : ∀ i, supN a b (coeff i m₂₁) ≤ A * q ^ i)
    (h₂₂ : ∀ i, supN a b (coeff i m₂₂) ≤ A * q ^ i) (g₁ : ∀ i, supN a b (coeff i r₁) ≤ A * q ^ i)
    (g₂ : ∀ i, supN a b (coeff i r₂) ≤ A * q ^ i) (hx : ds (smoothBase h) x = m₁₁ * x + m₁₂ * y + r₁)
    (hy : ds (smoothBase h) y = m₂₁ * x + m₂₂ * y + r₂) (hx₀ : supN a b (coeff 0 x) ≤ K)
    (hy₀ : supN a b (coeff 0 y) ≤ K) (n : ℕ) :
    supN a b (coeff n x) ≤ K * (max 1 (max q (3 * supN a b ↑((smoothBase h).e_unit.unit⁻¹ *
      (smoothBase h).e_unit.unit⁻¹) * A))) ^ n ∧
    supN a b (coeff n y) ≤ K * (max 1 (max q (3 * supN a b ↑((smoothBase h).e_unit.unit⁻¹ *
      (smoothBase h).e_unit.unit⁻¹) * A))) ^ n :=
  coeff_bound (smoothBase h) (supN a b) (supN_mul a b) hA hq hK le_rfl h₁₁ h₁₂ h₂₁ h₂₂ g₁ g₂ hx hy hx₀ hy₀ n

end

end DSS.ModeShift.Series
