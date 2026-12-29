import Mathlib.Analysis.Calculus.SmoothSeries
import Mathlib.Analysis.Normed.Module.Multilinear.Basic
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Normed.Lp.PiLp
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.Normed.Module.Multilinear.Curry
import Mathlib.Analysis.Normed.Ring.InfiniteSum
import Mathlib.Analysis.Normed.Algebra.Exponential
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Topology.Algebra.InfiniteSum.ENNReal
import Mathlib.Algebra.Order.Antidiag.Prod

/-!
# The sharper bound of the second derivative (`nk_point.py` `curvature`, `grow`, `slope`; #1329, leancurv2, proof/FORMAL.md rows 118 to 122)

`NKHypCurv.lean` (row 102) bounds the second derivative by Cauchy's estimate, `C = 4M/(r₂ − r)²`. The program takes instead a majorant `S(t) = Σ sₖ tᵏ`, `sₖ ≥ 0`, of the map `X′K(x₀ + h)`
and `C = 2 (S(t) − S(0) − t S′(0))/(t − r)²` (proof/A_all.md section 6, "Second derivative"). This file proves the arguments of that paragraph.

* **Item 1.** `curv_scalar`: `Σ k(k−1) sₖ r^(k−2) ≤ 2 (S(t) − s₀ − t s₁)/(t − r)²` for `sₖ ≥ 0`, `0 ≤ r < t`, `Σ sₖ tᵏ` summable (from `k(k−1) r^(k−2)(t−r)² ≤ 2 tᵏ`, `term_le`, the binomial theorem).
  `curv_scalar_bound`: with an upper bound for `S(t)`, lower bounds for `s₀`, `s₁` and any `C` at least the right side, as the program does. `curv_scalar_factor_sharp`: the `2` cannot be `1`.
* **Item 2.** `second_diff_series`: `V`, `W` normed spaces over `ℂ`, `W` complete, `f (x₀ + h) = Σ pₖ (h, …, h)` for `‖h‖ < t` with `pₖ` a continuous `k`-linear map, **not assumed symmetric**, and
  **`‖pₖ‖ ≤ sₖ` for the `k`-linear map** (`FormalMultilinearSeries`): `‖Df(x)u − Df(x₀)u‖ ≤ (Σ k(k−1) sₖ r^(k−2)) ‖x − x₀‖ ‖u‖` for `‖x − x₀‖ ≤ r < t`. `second_diff_C`: with the program's `C`.
  `second_diff_power_series`: the same from Mathlib's `HasFPowerSeriesOnBall`. The proof differentiates the series term by term (`hasSum_fderiv_series`, `hasFDerivAt_tsum_of_isPreconnected`); the term `h ↦ pₖ(h, …, h)` has the
  derivative `u ↦ Σᵢ pₖ(h, …, u, …, h)` (`diagDeriv`), and `pₖ(0, …, u, …, 0)` vanishes for `k ≠ 1`. The center `x₀` is used: the bound compares `Df(x)` with `Df(x₀)` (as `hcurv` does), so it does not need the
  two-point form `‖Df(x) − Df(y)‖ ≤ S″(r) ‖x − y‖`.
  `one_direction_not_enough`: a bound on the homogeneous part `h ↦ pₖ(h, …, h)` along one direction does NOT give the bound: on `ℓ¹` of dimension two `f(h) = h₀ h₁` has `|f(h)| ≤ ¼ ‖h‖²` (so `s₂ = ¼`,
  `S″ = ½`), but `Df(e₀) e₁ − Df(0) e₁ = 1` (the polarization constant of `ℓ¹` at `k = 2` is `2`).
* **Item 3.** `HasMaj f x₀ t s` (`f (x₀ + h) = Σ pₖ (h, …, h)` on `‖h‖ < t`, `‖pₖ‖ ≤ sₖ`) in a complete normed commutative algebra `A` over `ℂ` (`‖1‖ = 1` for powers and exp): sums (`hasMaj_add`), constants (`hasMaj_const`), scalar multiples
  (`hasMaj_smul`), larger coefficients (`hasMaj_mono`), products with the Cauchy product `cauchy s s'` (`hasMaj_mul`; the product of two `k`-linear maps is built with `ContinuousMultilinearMap.uncurrySum`, `mulTerm`),
  powers (`hasMaj_pow`, `cpow`), convergent sums of majorized functions (`hasMaj_tsum`), the exponential with the constant part included (`hasMaj_exp`, `expMaj`, whose sum at `t` is `exp (Σ sₖ tᵏ)`,
  `hasSum_expMaj`), the factor `1/(D₀ + c δ(x − x₀))` with `δ` a linear form of norm at most one (`hasMaj_inv_affine`: majorant `‖D₀‖⁻¹ θᵏ` for `‖c‖ ≤ ‖D₀‖ θ`, sum `‖D₀‖⁻¹/(1 − θ t)`; for `D₀ = a + iμω₀`,
  `c = iμ`, `θ = 1/ω₀` it is `1/(1 − t/ω₀)` times the norm), a scalar function inside the algebra (`hasMaj_algebraMap`). `second_diff_maj` chains `HasMaj` with item 2.
* **Item 4.** `implicit_series`: `φᵢⱼ ∈ [0, ∞]`, `Φ(t, d) = Σ φᵢⱼ tⁱ dʲ`; if `Φ(t, D) ≤ D` (`grow`'s test `step(d) ≤ d`) the least power series solution of `E = Φ(X, E)` (the limit of the iterates from
  `0`, a fixed point, below every other one: `TE φ e = e`, `e ≤ e'` when `TE φ e' ≤ e'`) has `Σ Eₖ tᵏ ≤ D`. Coefficients and sums are in `[0, ∞]`, so no summability is assumed. What it does not do: it does not
  show that the coefficients of the field `E` of the certificate are bounded by those of this series, nor that `grow`'s `step` is of this form with `φᵢⱼ ≥ 0` (the expansion of `maj`, `exp`, `Z(d)` in `d`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKMajorant

open Finset

theorem two_mul_choose_two (m : ℕ) : (2 : ℝ) * ((m + 2).choose 2 : ℕ) = (m + 2) * (m + 1) := by
  have h : ((m + 2).choose 2) * 2 = (m + 2) * (m + 1) := by
    rw [Nat.choose_two_right]
    exact Nat.div_mul_cancel (by simpa [Nat.add_assoc] using (Nat.even_mul_succ_self (m + 1)).two_dvd.trans (by simp [Nat.mul_comm]))
  exact_mod_cast (by omega : 2 * ((m + 2).choose 2) = (m + 2) * (m + 1)) |>.trans (by simp)

theorem term_le {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t) (k : ℕ) :
    (k : ℝ) * ((k : ℝ) - 1) * r ^ (k - 2) * (t - r) ^ 2 ≤ 2 * t ^ k := by
  have ht : 0 ≤ t := hr.trans hrt.le
  rcases k with _ | _ | m
  · simp
  · simp; positivity
  · have hb := add_pow (t - r) r (m + 2)
    have hsub : t - r + r = t := by ring
    rw [hsub] at hb
    have h2 : (t - r) ^ 2 * r ^ (m + 2 - 2) * ((m + 2).choose 2 : ℕ) ≤ t ^ (m + 2) := by
      rw [hb]
      refine Finset.single_le_sum (f := fun j => (t - r) ^ j * r ^ (m + 2 - j) * (((m + 2).choose j : ℕ) : ℝ)) (fun j _ => ?_) (Finset.mem_range.2 (by omega))
      have : 0 ≤ t - r := by linarith
      positivity
    have h3 := two_mul_choose_two m
    have e : m + 2 - 2 = m := by omega
    rw [e] at h2
    show ((m + 2 : ℕ) : ℝ) * (((m + 2 : ℕ) : ℝ) - 1) * r ^ (m + 2 - 2) * (t - r) ^ 2 ≤ 2 * t ^ (m + 2)
    rw [e]
    push_cast
    have h4 : (↑m + 2) * (↑m + 2 - 1) * r ^ m * (t - r) ^ 2 = 2 * (((t - r) ^ 2 * r ^ m * ((m + 2).choose 2 : ℕ))) := by
      have : ((m : ℝ) + 2 - 1) = m + 1 := by ring
      rw [this]; linear_combination (-(r ^ m * (t - r) ^ 2)) * h3
    rw [h4]; linarith


theorem sec_summable {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t)
    (hsum : Summable (fun k => s k * t ^ k)) :
    Summable (fun k : ℕ => (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2)) := by
  have hd : 0 < (t - r) ^ 2 := by have : 0 < t - r := by linarith
                                  positivity
  refine Summable.of_nonneg_of_le (fun k => ?_) (fun k => ?_) ((hsum.mul_left (2 / (t - r) ^ 2)))
  · rcases k with _ | _ | m
    · simp
    · simp
    · have : (0 : ℝ) ≤ (m + 1 + 1 : ℕ) * (((m + 1 + 1 : ℕ) : ℝ) - 1) := by push_cast; nlinarith
      exact mul_nonneg (mul_nonneg this (hs _)) (pow_nonneg hr _)
  · have h1 := term_le hr hrt k
    have h2 := hs k
    rw [show 2 / (t - r) ^ 2 * (s k * t ^ k) = (2 * t ^ k) * s k / (t - r) ^ 2 by ring, le_div_iff₀ hd]
    nlinarith [mul_le_mul_of_nonneg_left h1 h2]

theorem curv_scalar {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t)
    (hsum : Summable (fun k => s k * t ^ k)) :
    ∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) ≤
      2 * ((∑' k : ℕ, s k * t ^ k) - s 0 - t * s 1) / (t - r) ^ 2 := by
  have hd : 0 < (t - r) ^ 2 := by have : 0 < t - r := by linarith
                                  positivity
  have hsa := sec_summable hs hr hrt hsum
  set a : ℕ → ℝ := fun k => (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) with ha
  have h1 : ∑' k, a k = ∑' k, a (k + 2) := by
    have := hsa.sum_add_tsum_nat_add 2
    rw [← this]; simp [ha, Finset.sum_range_succ]
  have h2 : ∑' k, s k * t ^ k = s 0 + t * s 1 + ∑' k, s (k + 2) * t ^ (k + 2) := by
    have := hsum.sum_add_tsum_nat_add 2
    rw [← this]; simp [Finset.sum_range_succ]; ring
  have hsh : Summable (fun k => s (k + 2) * t ^ (k + 2)) := (summable_nat_add_iff 2).2 hsum
  have h3 : ∑' k, a (k + 2) ≤ ∑' k, (2 / (t - r) ^ 2) * (s (k + 2) * t ^ (k + 2)) := by
    refine Summable.tsum_le_tsum (fun k => ?_) ((summable_nat_add_iff 2).2 hsa) (hsh.mul_left _)
    have h1 := term_le hr hrt (k + 2)
    have h2 := hs (k + 2)
    simp only [ha]
    rw [show 2 / (t - r) ^ 2 * (s (k + 2) * t ^ (k + 2)) = (2 * t ^ (k + 2)) * s (k + 2) / (t - r) ^ 2 by ring, le_div_iff₀ hd]
    nlinarith [mul_le_mul_of_nonneg_left h1 h2]
  rw [h1, tsum_mul_left] at *
  rw [h2]
  calc ∑' k, a (k + 2) ≤ 2 / (t - r) ^ 2 * ∑' k, s (k + 2) * t ^ (k + 2) := h3
    _ = _ := by ring


theorem curv_scalar_bound {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {r t : ℝ} (hr : 0 ≤ r) (hrt : r < t)
    (hsum : Summable (fun k => s k * t ^ k)) {Sup s0 s1 C : ℝ} (hS : ∑' k : ℕ, s k * t ^ k ≤ Sup) (h0 : s0 ≤ s 0)
    (h1 : s1 ≤ s 1) (hC : 2 * (Sup - s0 - t * s1) / (t - r) ^ 2 ≤ C) :
    ∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) ≤ C := by
  have ht : 0 ≤ t := hr.trans hrt.le
  have hd : 0 < (t - r) ^ 2 := by have : 0 < t - r := by linarith
                                  positivity
  refine (curv_scalar hs hr hrt hsum).trans (le_trans ?_ hC)
  refine div_le_div_of_nonneg_right ?_ hd.le
  nlinarith [mul_le_mul_of_nonneg_left h1 ht]


section Series

variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W] [NormedSpace ℂ W]

/-- The derivative at `h` of the term `h ↦ g (h, …, h)` of a power series: `u ↦ Σᵢ g (h, …, u, …, h)` (`u` in slot `i`). `g` need not be symmetric. -/
noncomputable def diagDeriv {k : ℕ} (g : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) W) (h : V) : V →L[ℂ] W :=
  (g.linearDeriv (fun _ => h)).comp (ContinuousLinearMap.pi (fun _ => ContinuousLinearMap.id ℂ V))

theorem diagDeriv_apply {k : ℕ} (g : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) W) (h u : V) :
    diagDeriv g h u = ∑ i : Fin k, g (Function.update (fun _ => h) i u) := by
  simp [diagDeriv, ContinuousMultilinearMap.linearDeriv_apply]

theorem hasFDerivAt_diag {k : ℕ} (g : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) W) (x₀ y : V) :
    HasFDerivAt (fun y : V => g (fun _ => y - x₀)) (diagDeriv g (y - x₀)) y := by
  have h1 : HasFDerivAt (fun y : V => fun _ : Fin k => y - x₀) (ContinuousLinearMap.pi (fun _ => ContinuousLinearMap.id ℂ V)) y :=
    hasFDerivAt_pi.2 (fun _ => (hasFDerivAt_id y).sub_const x₀)
  exact (g.hasFDerivAt (fun _ : Fin k => y - x₀)).comp y h1

theorem norm_diagDeriv_apply_le {k : ℕ} (g : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) W) (h u : V) :
    ‖diagDeriv g h u‖ ≤ k * ‖g‖ * ‖h‖ ^ (k - 1) * ‖u‖ := by
  rw [diagDeriv_apply]
  refine (norm_sum_le _ _).trans ?_
  have hi : ∀ i : Fin k, ‖g (Function.update (fun _ => h) i u)‖ ≤ ‖g‖ * (‖h‖ ^ (k - 1) * ‖u‖) := fun i => by
    refine (g.le_opNorm _).trans (le_of_eq ?_)
    have e : (fun j => ‖Function.update (fun _ : Fin k => h) i u j‖) = Function.update (fun _ => ‖h‖) i ‖u‖ := by
      funext j; exact Function.apply_update (fun _ (x : V) => ‖x‖) (fun _ => h) i u j
    rw [e, Finset.prod_update_of_mem (Finset.mem_univ i)]
    have hc : (Finset.univ \ {i}).card = k - 1 := by
      rw [Finset.sdiff_singleton_eq_erase, Finset.card_erase_of_mem (Finset.mem_univ i)]; simp
    rw [Finset.prod_const, hc]; ring
  refine (Finset.sum_le_sum fun i _ => hi i).trans (le_of_eq ?_)
  simp; ring


theorem diagDeriv_zero_apply {k : ℕ} (hk : k ≠ 1) (g : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) W) (u : V) :
    diagDeriv g 0 u = 0 := by
  rw [diagDeriv_apply]
  refine Finset.sum_eq_zero fun i _ => ?_
  have : ∃ j : Fin k, j ≠ i := by
    by_contra hcon
    push Not at hcon
    have h1 : Fintype.card (Fin k) ≤ 1 := Fintype.card_le_one_iff.2 fun a b => (hcon a).trans (hcon b).symm
    simp at h1
    rcases k with _ | _ | m
    · exact i.elim0
    · exact hk rfl
    · omega
  obtain ⟨j, hj⟩ := this
  exact g.map_coord_zero j (by simp [Function.update_of_ne hj])

theorem diagDeriv_sub_zero_le {k : ℕ} (g : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) W) {ρ : ℝ} (h u : V)
    (hh : ‖h‖ ≤ ρ) :
    ‖diagDeriv g h u - diagDeriv g 0 u‖ ≤ k * ((k : ℝ) - 1) * ‖g‖ * ρ ^ (k - 2) * ‖h‖ * ‖u‖ := by
  have hρ : 0 ≤ ρ := (norm_nonneg _).trans hh
  rcases k with _ | _ | m
  · simp [diagDeriv_apply]
  · have e : ∀ x : V, diagDeriv g x u = g (fun _ => u) := fun x => by
      rw [diagDeriv_apply]; simp
      congr 1; funext j; simp [Subsingleton.elim j 0]
    simp [e]
  · rw [diagDeriv_zero_apply (by omega) g u, sub_zero]
    refine (norm_diagDeriv_apply_le g h u).trans ?_
    have e : m + 2 - 1 = m + 1 := by omega
    have e2 : m + 2 - 2 = m := by omega
    rw [e, e2]
    have h1 : ‖h‖ ^ (m + 1) ≤ ρ ^ m * ‖h‖ := by
      have := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg h) hh m) (norm_nonneg h)
      calc ‖h‖ ^ (m + 1) = ‖h‖ * ‖h‖ ^ m := by ring
        _ ≤ ‖h‖ * ρ ^ m := this
        _ = ρ ^ m * ‖h‖ := by ring
    have hg : 0 ≤ ‖g‖ := norm_nonneg _
    have hu : 0 ≤ ‖u‖ := norm_nonneg _
    push_cast
    have hm : (0 : ℝ) ≤ m := Nat.cast_nonneg m
    have h2 : ((m : ℝ) + 2) * ‖g‖ * ‖h‖ ^ (m + 1) * ‖u‖ ≤ ((m : ℝ) + 2) * ‖g‖ * (ρ ^ m * ‖h‖) * ‖u‖ := by gcongr
    have h3 : ((m : ℝ) + 2) * ‖g‖ * (ρ ^ m * ‖h‖) * ‖u‖ ≤ ((m : ℝ) + 2) * ((m : ℝ) + 2 - 1) * ‖g‖ * ρ ^ m * ‖h‖ * ‖u‖ := by
      have : 0 ≤ ((m : ℝ) + 2) * ‖g‖ * (ρ ^ m * ‖h‖) * ‖u‖ := by positivity
      nlinarith [mul_nonneg this hm]
    linarith


theorem summable_deriv_majorant {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {t ρ : ℝ} (hρ : 0 < ρ) (hρt : ρ < t)
    (hsum : Summable (fun k => s k * t ^ k)) :
    Summable (fun k : ℕ => (k : ℝ) * s k * ρ ^ (k - 1)) := by
  have ht : 0 < t := hρ.trans hρt
  set B := ∑' k, s k * t ^ k with hB
  have hbd : ∀ k, s k * t ^ k ≤ B := fun k => hsum.le_tsum k (fun j _ => mul_nonneg (hs j) (pow_nonneg ht.le j))
  have ha : ‖ρ / t‖ < 1 := by
    rw [Real.norm_eq_abs, abs_of_pos (div_pos hρ ht), div_lt_one ht]; exact hρt
  have hgeo := (summable_pow_mul_geometric_of_norm_lt_one 1 ha).mul_left (B / ρ)
  refine Summable.of_nonneg_of_le (fun k => ?_) (fun k => ?_) hgeo
  · exact mul_nonneg (mul_nonneg (Nat.cast_nonneg k) (hs k)) (pow_nonneg hρ.le _)
  · rcases k with _ | m
    · simp
    · have hρm : ρ ^ m = ρ ^ (m + 1) / ρ := by rw [pow_succ]; field_simp
      have h1 : s (m + 1) * ρ ^ (m + 1) = (s (m + 1) * t ^ (m + 1)) * (ρ / t) ^ (m + 1) := by
        rw [div_pow]; field_simp
      have h2 : ((m + 1 : ℕ) : ℝ) * s (m + 1) * ρ ^ (m + 1 - 1) = ((m + 1 : ℕ) : ℝ) * (s (m + 1) * t ^ (m + 1)) * (ρ / t) ^ (m + 1) / ρ := by
        rw [Nat.add_sub_cancel, hρm]
        calc ((m + 1 : ℕ) : ℝ) * s (m + 1) * (ρ ^ (m + 1) / ρ) = ((m + 1 : ℕ) : ℝ) * (s (m + 1) * ρ ^ (m + 1)) / ρ := by ring
          _ = _ := by rw [h1]; ring
      rw [h2]
      have h3 := hbd (m + 1)
      have h4 : 0 ≤ (ρ / t) ^ (m + 1) := pow_nonneg (div_pos hρ ht).le _
      calc ((m + 1 : ℕ) : ℝ) * (s (m + 1) * t ^ (m + 1)) * (ρ / t) ^ (m + 1) / ρ
          ≤ ((m + 1 : ℕ) : ℝ) * B * (ρ / t) ^ (m + 1) / ρ := by gcongr
        _ = B / ρ * (((m + 1 : ℕ) : ℝ) ^ 1 * (ρ / t) ^ (m + 1)) := by ring


variable [CompleteSpace W]

/-- **The derivative of the series is the series of the derivatives.** `p k` is a continuous `k`-linear map (not necessarily symmetric) with `‖p k‖ ≤ s k`,
`Σ s k tᵏ` converges, and `f (x₀ + h) = Σ p k (h, …, h)` for `‖h‖ < t`: then on `‖y − x₀‖ < ρ < t`, `Df(y) = Σ diagDeriv (p k) (y − x₀)`. -/
theorem hasSum_fderiv_series {p : FormalMultilinearSeries ℂ V W} {s : ℕ → ℝ} (hps : ∀ k, ‖p k‖ ≤ s k) {t : ℝ}
    (hsum : Summable (fun k => s k * t ^ k)) {f : V → W} {x₀ : V}
    (hf : ∀ h : V, ‖h‖ < t → HasSum (fun k => p k (fun _ => h)) (f (x₀ + h))) {ρ : ℝ} (hρt : ρ < t) {y : V}
    (hy : ‖y - x₀‖ < ρ) : HasSum (fun k => diagDeriv (p k) (y - x₀)) (fderiv ℂ f y) := by
  have hs : ∀ k, 0 ≤ s k := fun k => (norm_nonneg _).trans (hps k)
  have hρ : 0 < ρ := (norm_nonneg _).trans_lt hy
  have hu := summable_deriv_majorant hs hρ hρt hsum
  have hbd : ∀ (k : ℕ) (z : V), z ∈ Metric.ball x₀ ρ → ‖diagDeriv (p k) (z - x₀)‖ ≤ (k : ℝ) * s k * ρ ^ (k - 1) := by
    intro k z hz
    have hz' : ‖z - x₀‖ ≤ ρ := (mem_ball_iff_norm.1 hz).le
    refine ContinuousLinearMap.opNorm_le_bound _ (mul_nonneg (mul_nonneg (Nat.cast_nonneg k) (hs k)) (pow_nonneg hρ.le _)) (fun u => ?_)
    refine (norm_diagDeriv_apply_le (p k) (z - x₀) u).trans ?_
    have h1 : ‖z - x₀‖ ^ (k - 1) ≤ ρ ^ (k - 1) := pow_le_pow_left₀ (norm_nonneg _) hz' _
    have h2 : ‖p k‖ ≤ s k := hps k
    have h3 : 0 ≤ ‖p k‖ := norm_nonneg _
    have h4 : 0 ≤ ‖z - x₀‖ ^ (k - 1) := by positivity
    have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
    have h5 : 0 ≤ (k : ℝ) * s k := mul_nonneg hk (hs k)
    calc (k : ℝ) * ‖p k‖ * ‖z - x₀‖ ^ (k - 1) * ‖u‖ ≤ (k : ℝ) * s k * ρ ^ (k - 1) * ‖u‖ := by gcongr
      _ = _ := by ring
  have hder : ∀ z ∈ Metric.ball x₀ ρ, HasFDerivAt (fun y : V => ∑' k, p k (fun _ => y - x₀)) (∑' k, diagDeriv (p k) (z - x₀)) z := by
    intro z hz
    refine hasFDerivAt_tsum_of_isPreconnected (f := fun k y => p k (fun _ => y - x₀)) (f' := fun k y => diagDeriv (p k) (y - x₀)) hu
      Metric.isOpen_ball (convex_ball x₀ ρ).isPreconnected (fun k z _ => hasFDerivAt_diag (p k) x₀ z) hbd (Metric.mem_ball_self hρ) ?_ hz
    have := (hf 0 (by rw [norm_zero]; exact hρ.trans hρt)).summable
    simpa using this
  have hfd : HasFDerivAt f (∑' k, diagDeriv (p k) (y - x₀)) y := by
    refine (hder y (mem_ball_iff_norm.2 hy)).congr_of_eventuallyEq ?_
    filter_upwards [Metric.isOpen_ball.mem_nhds (mem_ball_iff_norm.2 hy)] with z hz
    have := (hf (z - x₀) ((mem_ball_iff_norm.1 hz).trans hρt)).tsum_eq
    simpa using this.symm
  rw [hfd.fderiv]
  exact (Summable.of_norm_bounded hu (fun k => hbd k y (mem_ball_iff_norm.2 hy))).hasSum


/-- **Item 2.** The hypothesis is on the `k`-linear maps themselves, `‖p k‖ ≤ s k` (the operator norm of `p k` on `V × ⋯ × V`), not on the homogeneous parts `h ↦ p k (h, …, h)`
along one direction (see `one_direction_not_enough`): `‖Df(x)u − Df(x₀)u‖ ≤ (Σ k(k−1) sₖ r^(k−2)) ‖x − x₀‖ ‖u‖` for `‖x − x₀‖ ≤ r < t`. No symmetry of `p k` is used. -/
theorem second_diff_series {p : FormalMultilinearSeries ℂ V W} {s : ℕ → ℝ} (hps : ∀ k, ‖p k‖ ≤ s k) {t : ℝ}
    (hsum : Summable (fun k => s k * t ^ k)) {f : V → W} {x₀ : V}
    (hf : ∀ h : V, ‖h‖ < t → HasSum (fun k => p k (fun _ => h)) (f (x₀ + h))) {r : ℝ} (hrt : r < t) {x : V}
    (hx : ‖x - x₀‖ ≤ r) (u : V) :
    ‖fderiv ℂ f x u - fderiv ℂ f x₀ u‖ ≤ (∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2)) * ‖x - x₀‖ * ‖u‖ := by
  have hs : ∀ k, 0 ≤ s k := fun k => (norm_nonneg _).trans (hps k)
  have hr : 0 ≤ r := (norm_nonneg _).trans hx
  have hρ : (r + t) / 2 < t := by linarith
  have h1 := hasSum_fderiv_series hps hsum hf hρ (y := x) (by linarith : ‖x - x₀‖ < (r + t) / 2)
  have h0 := hasSum_fderiv_series hps hsum hf hρ (y := x₀) (by rw [sub_self, norm_zero]; linarith)
  have hA := h1.mapL (ContinuousLinearMap.apply ℂ W u)
  have hB := h0.mapL (ContinuousLinearMap.apply ℂ W u)
  have hC := hA.sub hB
  have hsec := (sec_summable hs hr hrt hsum).hasSum.mul_right (‖x - x₀‖ * ‖u‖)
  refine hC.norm_le_of_bounded (g := fun k : ℕ => (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) * (‖x - x₀‖ * ‖u‖)) ?_ ?_
  · convert hsec using 1; ring
  · intro k
    simp only [ContinuousLinearMap.apply_apply, sub_self]
    have h1 := diagDeriv_sub_zero_le (p k) (ρ := r) (x - x₀) u hx
    have hkk : 0 ≤ (k : ℝ) * ((k : ℝ) - 1) := by
      rcases k with _ | m
      · simp
      · push_cast; have : (0 : ℝ) ≤ m := Nat.cast_nonneg m; nlinarith
    have hq : 0 ≤ (k : ℝ) * ((k : ℝ) - 1) * r ^ (k - 2) * ‖x - x₀‖ * ‖u‖ := by positivity
    calc _ ≤ _ := h1
      _ ≤ (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) * (‖x - x₀‖ * ‖u‖) := by
        have := mul_le_mul_of_nonneg_right (hps k) hq
        nlinarith [this]


/-- **Items 1 and 2 together, with the program's arithmetic**: `S(t)` replaced by an upper bound `Sup`, `S(0)` and `S′(0) = s₁` by lower bounds, `C` at least `2 (Sup − s₀ − t s₁)/(t − r)²`. -/
theorem second_diff_C {p : FormalMultilinearSeries ℂ V W} {s : ℕ → ℝ} (hps : ∀ k, ‖p k‖ ≤ s k) {t : ℝ}
    (hsum : Summable (fun k => s k * t ^ k)) {f : V → W} {x₀ : V}
    (hf : ∀ h : V, ‖h‖ < t → HasSum (fun k => p k (fun _ => h)) (f (x₀ + h))) {r : ℝ} (hrt : r < t) {x : V}
    (hx : ‖x - x₀‖ ≤ r) (u : V) {Sup s0 s1 C : ℝ} (hS : ∑' k : ℕ, s k * t ^ k ≤ Sup) (h0 : s0 ≤ s 0) (h1 : s1 ≤ s 1)
    (hC : 2 * (Sup - s0 - t * s1) / (t - r) ^ 2 ≤ C) :
    ‖fderiv ℂ f x u - fderiv ℂ f x₀ u‖ ≤ C * ‖x - x₀‖ * ‖u‖ := by
  have hs : ∀ k, 0 ≤ s k := fun k => (norm_nonneg _).trans (hps k)
  have hr : 0 ≤ r := (norm_nonneg _).trans hx
  refine (second_diff_series hps hsum hf hrt hx u).trans ?_
  have := curv_scalar_bound hs hr hrt hsum hS h0 h1 hC
  have h2 : 0 ≤ ‖x - x₀‖ * ‖u‖ := by positivity
  nlinarith [mul_le_mul_of_nonneg_right this h2]

/-- The same for Mathlib's `HasFPowerSeriesOnBall` of radius `t`. -/
theorem second_diff_power_series {p : FormalMultilinearSeries ℂ V W} {s : ℕ → ℝ} (hps : ∀ k, ‖p k‖ ≤ s k) {t : ℝ}
    (hsum : Summable (fun k => s k * t ^ k)) {f : V → W} {x₀ : V} (hf : HasFPowerSeriesOnBall f p x₀ (ENNReal.ofReal t))
    {r : ℝ} (hrt : r < t) {x : V} (hx : ‖x - x₀‖ ≤ r) (u : V) :
    ‖fderiv ℂ f x u - fderiv ℂ f x₀ u‖ ≤ (∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2)) * ‖x - x₀‖ * ‖u‖ :=
  second_diff_series hps hsum (fun h hh => hf.hasSum (by rw [Metric.mem_eball, edist_dist, dist_zero_right]; exact (ENNReal.ofReal_lt_ofReal_iff ((norm_nonneg h).trans_lt hh)).2 hh)) hrt hx u

end Series

/-- **The factor `2` of `curv_scalar` cannot be replaced by `1`**: `s₂ = 1`, all other `sₖ = 0`, `r = 0`, `t = 1` gives `Σ k(k−1) sₖ r^(k−2) = 2` against `S(t) − s₀ − t s₁ = 1`. -/
theorem curv_scalar_factor_sharp :
    ∃ (s : ℕ → ℝ) (r t : ℝ), (∀ k, 0 ≤ s k) ∧ 0 ≤ r ∧ r < t ∧ Summable (fun k => s k * t ^ k) ∧
      ((∑' k : ℕ, s k * t ^ k) - s 0 - t * s 1) / (t - r) ^ 2 < ∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * s k * r ^ (k - 2) := by
  refine ⟨fun k => if k = 2 then 1 else 0, 0, 1, fun k => by dsimp only; split_ifs <;> norm_num, le_rfl, one_pos, ?_, ?_⟩
  · exact summable_of_ne_finset_zero (s := {2}) fun k hk => by simp at hk; simp [hk]
  · rw [tsum_eq_single 2 (fun k hk => by simp [hk]), tsum_eq_single 2 (fun k hk => by simp [hk])]
    norm_num

section Polarization

/-- `ℂ²` with the `ℓ¹` norm `‖h‖ = |h₀| + |h₁|`, where the polarization constant of the quadratic form `h₀ h₁` is `2`. -/
abbrev L1 : Type := PiLp 1 (fun _ : Fin 2 => ℂ)

/-- The coordinate maps of `L1`. -/
noncomputable abbrev pj (i : Fin 2) : L1 →L[ℂ] ℂ := PiLp.proj (𝕜 := ℂ) 1 (fun _ : Fin 2 => ℂ) i

/-- The first unit vector. -/
noncomputable def e0 : L1 := WithLp.toLp 1 (fun i : Fin 2 => if i = 0 then (1 : ℂ) else 0)

/-- The second unit vector. -/
noncomputable def e1 : L1 := WithLp.toLp 1 (fun i : Fin 2 => if i = 1 then (1 : ℂ) else 0)

/-- **The one-direction form of the hypothesis is not enough.** On `ℓ¹` of dimension two, `f(h) = h₀ h₁` satisfies `|f(h)| ≤ ¼ ‖h‖²` for every `h`, so a bound on the
homogeneous part along one direction holds with `s₂ = ¼` and all other `sₖ = 0`, whose `S″ = Σ k(k−1) sₖ r^(k−2) = 2 s₂ = ½`. But `Df(e₀) e₁ − Df(0) e₁ = 1`, twice `S″ ‖e₀‖ ‖e₁‖`:
the bilinear form `(h, k) ↦ (h₀k₁ + h₁k₀)/2` has norm `½`, not `¼`. `second_diff_series` needs `‖p k‖ ≤ sₖ` for the `k`-linear maps. -/
theorem one_direction_not_enough :
    (∀ h : L1, ‖h.ofLp 0 * h.ofLp 1‖ ≤ 1 / 4 * ‖h‖ ^ 2) ∧
    (∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * (if k = 2 then 1 / 4 else 0) * (1 : ℝ) ^ (k - 2)) * ‖e0 - 0‖ * ‖e1‖ <
      ‖fderiv ℂ (fun h : L1 => h.ofLp 0 * h.ofLp 1) e0 e1 - fderiv ℂ (fun h : L1 => h.ofLp 0 * h.ofLp 1) 0 e1‖ := by
  refine ⟨fun h => ?_, ?_⟩
  · rw [PiLp.norm_eq_of_L1, Fin.sum_univ_two, norm_mul]
    nlinarith [sq_nonneg (‖h.ofLp 0‖ - ‖h.ofLp 1‖)]
  · have hn0 : ‖e0‖ = 1 := by simp [PiLp.norm_eq_of_L1, Fin.sum_univ_two, e0]
    have hn1 : ‖e1‖ = 1 := by simp [PiLp.norm_eq_of_L1, Fin.sum_univ_two, e1]
    have hs : (∑' k : ℕ, (k : ℝ) * ((k : ℝ) - 1) * (if k = 2 then 1 / 4 else 0) * (1 : ℝ) ^ (k - 2)) = 1 / 2 := by
      rw [tsum_eq_single 2]
      · norm_num
      · intro k hk; simp [hk]
    have hd : ∀ x : L1, HasFDerivAt (fun h : L1 => h.ofLp 0 * h.ofLp 1) (x.ofLp 0 • pj 1 + x.ofLp 1 • pj 0) x := fun x =>
      (pj 0).hasFDerivAt.fun_mul (pj 1).hasFDerivAt
    rw [(hd e0).fderiv, (hd 0).fderiv, hs, sub_zero, hn0, hn1]
    simp [e0, e1, pj]
    norm_num

end Polarization

section Prod

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A]

/-- the CLM `a ↦ (x ↦ a * q x)` -/
noncomputable def mulMap {j : ℕ} (q : ContinuousMultilinearMap ℂ (fun _ : Fin j => V) A) :
    A →L[ℂ] ContinuousMultilinearMap ℂ (fun _ : Fin j => V) A :=
  ((ContinuousLinearMap.compContinuousMultilinearMapL ℂ (fun _ : Fin j => V) A A).comp (ContinuousLinearMap.mul ℂ A)).flip q

theorem mulMap_apply {j : ℕ} (q : ContinuousMultilinearMap ℂ (fun _ : Fin j => V) A) (a : A) (m : Fin j → V) :
    mulMap q a m = a * q m := by
  simp [mulMap]

theorem norm_mulMap_le {j : ℕ} (q : ContinuousMultilinearMap ℂ (fun _ : Fin j => V) A) : ‖mulMap q‖ ≤ ‖q‖ := by
  refine ContinuousLinearMap.opNorm_le_bound _ (norm_nonneg q) (fun a => ?_)
  refine ContinuousMultilinearMap.opNorm_le_bound (by positivity) (fun m => ?_)
  rw [mulMap_apply]
  calc ‖a * q m‖ ≤ ‖a‖ * ‖q m‖ := norm_mul_le _ _
    _ ≤ ‖a‖ * (‖q‖ * ∏ i, ‖m i‖) := by gcongr; exact q.le_opNorm m
    _ = _ := by ring

/-- The `(i, j)` term of the Cauchy product, a continuous `k`-linear map for `i + j = k`: `(m) ↦ p (m₀..m_{i-1}) * q (m_i..m_{k-1})`. -/
noncomputable def mulTerm {i j k : ℕ} (hk : i + j = k) (p : ContinuousMultilinearMap ℂ (fun _ : Fin i => V) A)
    (q : ContinuousMultilinearMap ℂ (fun _ : Fin j => V) A) : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) A :=
  ContinuousMultilinearMap.domDomCongr (finSumFinEquiv.trans (finCongr hk)) ((((mulMap q).compContinuousMultilinearMap p)).uncurrySum)

theorem mulTerm_diag {i j k : ℕ} (hk : i + j = k) (p : ContinuousMultilinearMap ℂ (fun _ : Fin i => V) A)
    (q : ContinuousMultilinearMap ℂ (fun _ : Fin j => V) A) (h : V) :
    mulTerm hk p q (fun _ => h) = p (fun _ => h) * q (fun _ => h) := by
  simp [mulTerm, ContinuousMultilinearMap.domDomCongr_apply, ContinuousMultilinearMap.uncurrySum_apply, mulMap_apply]
  rfl


theorem norm_mulTerm_le {i j k : ℕ} (hk : i + j = k) (p : ContinuousMultilinearMap ℂ (fun _ : Fin i => V) A)
    (q : ContinuousMultilinearMap ℂ (fun _ : Fin j => V) A) : ‖mulTerm hk p q‖ ≤ ‖p‖ * ‖q‖ := by
  unfold mulTerm
  rw [ContinuousMultilinearMap.norm_domDomCongr]
  have h1 : ‖(((mulMap q).compContinuousMultilinearMap p)).uncurrySum‖ = ‖(mulMap q).compContinuousMultilinearMap p‖ :=
    (ContinuousMultilinearMap.currySumEquiv ℂ (Fin i) (Fin j) V A).symm.norm_map _
  rw [h1]
  calc _ ≤ ‖mulMap q‖ * ‖p‖ := ContinuousLinearMap.norm_compContinuousMultilinearMap_le _ _
    _ ≤ ‖q‖ * ‖p‖ := by gcongr; exact norm_mulMap_le q
    _ = _ := by ring

/-- The Cauchy product of two formal multilinear series, by multiplication in `A`. -/
noncomputable def mulSeries (p q : FormalMultilinearSeries ℂ V A) : FormalMultilinearSeries ℂ V A := fun k =>
  ∑ x : antidiagonal k, mulTerm (mem_antidiagonal.1 x.2) (p x.1.1) (q x.1.2)

theorem mulSeries_diag (p q : FormalMultilinearSeries ℂ V A) (k : ℕ) (h : V) :
    mulSeries p q k (fun _ => h) = ∑ x ∈ antidiagonal k, p x.1 (fun _ => h) * q x.2 (fun _ => h) := by
  unfold mulSeries
  rw [_root_.sum_apply]
  simp only [mulTerm_diag]
  exact Finset.sum_coe_sort (antidiagonal k) (fun x => p x.1 (fun _ => h) * q x.2 (fun _ => h))

theorem norm_mulSeries_le (p q : FormalMultilinearSeries ℂ V A) (k : ℕ) :
    ‖mulSeries p q k‖ ≤ ∑ x ∈ antidiagonal k, ‖p x.1‖ * ‖q x.2‖ := by
  unfold mulSeries
  refine (norm_sum_le _ _).trans ?_
  rw [← Finset.sum_coe_sort (antidiagonal k) (fun x => ‖p x.1‖ * ‖q x.2‖)]
  exact Finset.sum_le_sum fun x _ => norm_mulTerm_le _ _ _

end Prod

section Maj

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A]

/-- **`f` has the majorant `Σ sₖ tᵏ` at `x₀` on the ball of radius `t`**: `f (x₀ + h) = Σ p k (h, …, h)` for `‖h‖ < t`, with `p k` a continuous `k`-linear map (not
symmetrized) of norm at most `sₖ`. -/
def HasMaj (f : V → A) (x₀ : V) (t : ℝ) (s : ℕ → ℝ) : Prop :=
  ∃ p : FormalMultilinearSeries ℂ V A, (∀ k, ‖p k‖ ≤ s k) ∧ ∀ h : V, ‖h‖ < t → HasSum (fun k => p k (fun _ => h)) (f (x₀ + h))

/-- The Cauchy product of two coefficient sequences. -/
def cauchy (s s' : ℕ → ℝ) (k : ℕ) : ℝ := ∑ x ∈ antidiagonal k, s x.1 * s' x.2

theorem norm_diag_le {k : ℕ} (q : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) A) (h : V) : ‖q (fun _ => h)‖ ≤ ‖q‖ * ‖h‖ ^ k := by
  refine (q.le_opNorm _).trans (le_of_eq ?_)
  simp

/-- **Sums.** -/
theorem hasMaj_add {f g : V → A} {x₀ : V} {t : ℝ} {s s' : ℕ → ℝ} (hf : HasMaj f x₀ t s) (hg : HasMaj g x₀ t s') :
    HasMaj (fun x => f x + g x) x₀ t (fun k => s k + s' k) := by
  obtain ⟨p, hp, hpf⟩ := hf
  obtain ⟨q, hq, hqg⟩ := hg
  refine ⟨p + q, fun k => ?_, fun h hh => ?_⟩
  · exact (norm_add_le _ _).trans (add_le_add (hp k) (hq k))
  · exact (hpf h hh).add (hqg h hh)

/-- **Constants.** -/
theorem hasMaj_const (c : A) (x₀ : V) (t : ℝ) : HasMaj (fun _ => c) x₀ t (fun k => if k = 0 then ‖c‖ else 0) := by
  refine ⟨constFormalMultilinearSeries ℂ V c, fun k => ?_, fun h _ => ?_⟩
  · rcases k with _ | k
    · simp [constFormalMultilinearSeries]
    · simp [constFormalMultilinearSeries]
  · have := hasSum_single (f := fun k => constFormalMultilinearSeries ℂ V c k (fun _ => h)) 0
      (fun k hk => by obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hk; simp [constFormalMultilinearSeries])
    simpa [constFormalMultilinearSeries] using this


theorem cauchy_nonneg {s s' : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) (hs' : ∀ k, 0 ≤ s' k) (k : ℕ) : 0 ≤ cauchy s s' k :=
  Finset.sum_nonneg fun _ _ => mul_nonneg (hs _) (hs' _)

theorem cauchy_mul_pow (s s' : ℕ → ℝ) (t : ℝ) (k : ℕ) :
    cauchy s s' k * t ^ k = ∑ x ∈ antidiagonal k, (s x.1 * t ^ x.1) * (s' x.2 * t ^ x.2) := by
  unfold cauchy
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun x hx => ?_
  have := mem_antidiagonal.1 hx
  rw [← this, pow_add]; ring

/-- The Cauchy product of two convergent majorants converges at `t` to the product of the values. -/
theorem hasSum_cauchy {s s' : ℕ → ℝ} {t : ℝ}
    (h1 : Summable (fun k => s k * t ^ k)) (h2 : Summable (fun k => s' k * t ^ k)) :
    HasSum (fun k => cauchy s s' k * t ^ k) ((∑' k, s k * t ^ k) * ∑' k, s' k * t ^ k) := by
  have n1 : Summable (fun k => ‖s k * t ^ k‖) := by
    simpa only [Real.norm_eq_abs] using h1.abs
  have n2 : Summable (fun k => ‖s' k * t ^ k‖) := by
    simpa only [Real.norm_eq_abs] using h2.abs
  have := tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm n1 n2
  have hsm := summable_norm_sum_mul_antidiagonal_of_summable_norm n1 n2
  simp_rw [← cauchy_mul_pow] at this hsm
  rw [this]
  refine Summable.hasSum ?_
  exact hsm.of_norm

/-- **Products.** `f g` have the majorants `Σ sₖ tᵏ`, `Σ s'ₖ tᵏ` (convergent at `t`): `f * g` has the Cauchy product. -/
theorem hasMaj_mul {f g : V → A} {x₀ : V} {t : ℝ} {s s' : ℕ → ℝ} (hf : HasMaj f x₀ t s) (hg : HasMaj g x₀ t s')
    (h1 : Summable (fun k => s k * t ^ k)) (h2 : Summable (fun k => s' k * t ^ k)) :
    HasMaj (fun x => f x * g x) x₀ t (cauchy s s') := by
  obtain ⟨p, hp, hpf⟩ := hf
  obtain ⟨q, hq, hqg⟩ := hg
  have hs : ∀ k, 0 ≤ s k := fun k => (norm_nonneg _).trans (hp k)
  have hs' : ∀ k, 0 ≤ s' k := fun k => (norm_nonneg _).trans (hq k)
  refine ⟨mulSeries p q, fun k => ?_, fun h hh => ?_⟩
  · refine (norm_mulSeries_le p q k).trans (Finset.sum_le_sum fun _ _ => ?_)
    exact mul_le_mul (hp _) (hq _) (norm_nonneg _) (hs _)
  · have ht : 0 ≤ ‖h‖ := norm_nonneg _
    have hle : ‖h‖ ≤ t := hh.le
    have a1 : Summable (fun k => s k * ‖h‖ ^ k) :=
      h1.of_nonneg_of_le (fun k => mul_nonneg (hs k) (pow_nonneg ht _)) (fun k => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ht hle k) (hs k))
    have a2 : Summable (fun k => s' k * ‖h‖ ^ k) :=
      h2.of_nonneg_of_le (fun k => mul_nonneg (hs' k) (pow_nonneg ht _)) (fun k => mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ht hle k) (hs' k))
    have n1 : Summable (fun k => ‖p k (fun _ => h)‖) :=
      a1.of_nonneg_of_le (fun _ => norm_nonneg _) (fun k => (norm_diag_le (p k) h).trans (mul_le_mul_of_nonneg_right (hp k) (pow_nonneg ht _)))
    have n2 : Summable (fun k => ‖q k (fun _ => h)‖) :=
      a2.of_nonneg_of_le (fun _ => norm_nonneg _) (fun k => (norm_diag_le (q k) h).trans (mul_le_mul_of_nonneg_right (hq k) (pow_nonneg ht _)))
    have e := tsum_mul_tsum_eq_tsum_sum_antidiagonal_of_summable_norm n1 n2
    have hsm := summable_norm_sum_mul_antidiagonal_of_summable_norm n1 n2
    rw [(hpf h hh).tsum_eq, (hqg h hh).tsum_eq] at e
    simp_rw [← mulSeries_diag] at e hsm
    have h3 : HasSum (fun k => mulSeries p q k (fun _ => h)) (∑' n, mulSeries p q n (fun _ => h)) := hsm.of_norm.hasSum
    exact Eq.subst (motive := fun a => HasSum (fun k => mulSeries p q k (fun _ => h)) a) e.symm h3


/-- **Convergent sums of majorized functions.** `f n` has the majorant `s n`, `0 < t`, and `Σₙ Σₖ s n k tᵏ` converges as a double series: `Σₙ f n` has the majorant `Σₙ s n k`. -/
theorem hasMaj_tsum {f : ℕ → V → A} {x₀ : V} {t : ℝ} (ht : 0 < t) {s : ℕ → ℕ → ℝ} (hf : ∀ n, HasMaj (f n) x₀ t (s n))
    (hsum : Summable (fun nk : ℕ × ℕ => s nk.1 nk.2 * t ^ nk.2)) :
    HasMaj (fun x => ∑' n, f n x) x₀ t (fun k => ∑' n, s n k) := by
  choose p hp hpf using hf
  have hs : ∀ n k, 0 ≤ s n k := fun n k => (norm_nonneg _).trans (hp n k)
  have hsw : Summable (fun kn : ℕ × ℕ => s kn.2 kn.1 * t ^ kn.1) := (Equiv.prodComm ℕ ℕ).summable_iff.2 hsum
  have hcol : ∀ k, Summable (fun n => s n k) := fun k => by
    have h2 := (hsw.prod_factor k).mul_right ((t ^ k)⁻¹)
    refine h2.congr fun n => ?_
    field_simp
  have hq : ∀ k, Summable (fun n => p n k) := fun k => Summable.of_norm_bounded (hcol k) (fun n => hp n k)
  refine ⟨fun k => ∑' n, p n k, fun k => ?_, fun h hh => ?_⟩
  · exact tsum_of_norm_bounded (hcol k).hasSum (fun n => hp n k)
  · have ht0 : 0 ≤ ‖h‖ := norm_nonneg _
    have hle : ‖h‖ ≤ t := hh.le
    have hb : ∀ nk : ℕ × ℕ, ‖p nk.1 nk.2 (fun _ => h)‖ ≤ s nk.1 nk.2 * t ^ nk.2 := fun nk =>
      (norm_diag_le _ h).trans (mul_le_mul (hp _ _) (pow_le_pow_left₀ ht0 hle _) (pow_nonneg ht0 _) (hs _ _))
    have hsa : Summable (fun nk : ℕ × ℕ => p nk.1 nk.2 (fun _ => h)) := Summable.of_norm_bounded hsum hb
    have hrow : ∀ n, HasSum (fun k => p n k (fun _ => h)) (f n (x₀ + h)) := fun n => hpf n h hh
    have hev : ∀ k, (∑' n, p n k) (fun _ => h) = ∑' n, p n k (fun _ => h) := fun k => by
      have := (ContinuousMultilinearMap.apply ℂ (fun _ : Fin k => V) A (fun _ => h)).map_tsum (hq k)
      simpa using this
    have hswap : Summable (fun kn : ℕ × ℕ => p kn.2 kn.1 (fun _ => h)) := (Equiv.prodComm ℕ ℕ).summable_iff.2 hsa
    have hT : ∑' kn : ℕ × ℕ, p kn.2 kn.1 (fun _ => h) = ∑' nk : ℕ × ℕ, p nk.1 nk.2 (fun _ => h) :=
      (Equiv.prodComm ℕ ℕ).tsum_eq (fun nk : ℕ × ℕ => p nk.1 nk.2 (fun _ => h))
    have h1 : HasSum (fun k => ∑' n, p n k (fun _ => h)) (∑' nk : ℕ × ℕ, p nk.1 nk.2 (fun _ => h)) := by
      rw [← hT]
      exact hswap.hasSum.prod_fiberwise (fun k => (hswap.prod_factor k).hasSum)
    have h2 : HasSum (fun n => f n (x₀ + h)) (∑' nk : ℕ × ℕ, p nk.1 nk.2 (fun _ => h)) :=
      hsa.hasSum.prod_fiberwise (fun n => hrow n)
    simp_rw [hev]
    rw [h2.tsum_eq]
    exact h1


/-- **Scalar multiples.** -/
theorem hasMaj_smul {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (c : ℂ) (hf : HasMaj f x₀ t s) :
    HasMaj (fun x => c • f x) x₀ t (fun k => ‖c‖ * s k) := by
  obtain ⟨p, hp, hpf⟩ := hf
  refine ⟨c • p, fun k => ?_, fun h hh => ?_⟩
  · calc ‖(c • p) k‖ = ‖c • p k‖ := rfl
      _ = ‖c‖ * ‖p k‖ := norm_smul c (p k)
      _ ≤ ‖c‖ * s k := mul_le_mul_of_nonneg_left (hp k) (norm_nonneg _)
  · exact (hpf h hh).const_smul c

/-- **Larger coefficients.** -/
theorem hasMaj_mono {f : V → A} {x₀ : V} {t : ℝ} {s s' : ℕ → ℝ} (hf : HasMaj f x₀ t s) (hss : ∀ k, s k ≤ s' k) :
    HasMaj f x₀ t s' := by
  obtain ⟨p, hp, hpf⟩ := hf
  exact ⟨p, fun k => (hp k).trans (hss k), hpf⟩

/-- The `n`-fold Cauchy power of a coefficient sequence, `δ` for `n = 0`. -/
def cpow (s : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0 => fun k => if k = 0 then 1 else 0
  | n + 1 => cauchy s (cpow s n)

theorem cpow_nonneg {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) (n k : ℕ) : 0 ≤ cpow s n k := by
  induction n generalizing k with
  | zero => simp only [cpow]; split_ifs <;> norm_num
  | succ n ih => exact cauchy_nonneg hs ih k

/-- `Σₖ (s^{*n})ₖ tᵏ = (Σₖ sₖ tᵏ)ⁿ`. -/
theorem hasSum_cpow {s : ℕ → ℝ} {t : ℝ} (h1 : Summable (fun k => s k * t ^ k)) (n : ℕ) :
    HasSum (fun k => cpow s n k * t ^ k) ((∑' k, s k * t ^ k) ^ n) := by
  induction n with
  | zero =>
    have := hasSum_single (f := fun k => cpow s 0 k * t ^ k) 0 (fun k hk => by simp [cpow, hk])
    simpa [cpow] using this
  | succ n ih =>
    have := hasSum_cauchy h1 ih.summable
    rw [ih.tsum_eq] at this
    rw [pow_succ']
    exact this

/-- **Powers.** `f ^ n` has the majorant `s^{*n}` (`‖1‖ ≤ 1`). -/
theorem hasMaj_pow [NormOneClass A] {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (hf : HasMaj f x₀ t s)
    (h1 : Summable (fun k => s k * t ^ k)) (n : ℕ) : HasMaj (fun x => f x ^ n) x₀ t (cpow s n) := by
  induction n with
  | zero =>
    simp only [pow_zero]
    refine hasMaj_mono (hasMaj_const (1 : A) x₀ t) fun k => ?_
    simp only [cpow, norm_one]; exact le_rfl
  | succ n ih =>
    have := hasMaj_mul hf ih h1 (hasSum_cpow h1 n).summable
    simp only [pow_succ']
    exact this


/-- The coefficients of `exp F` for `F = Σ sₖ tᵏ`: `Σₙ (s^{*n})ₖ / n!`. -/
noncomputable def expMaj (s : ℕ → ℝ) (k : ℕ) : ℝ := ∑' n : ℕ, ((n.factorial : ℝ))⁻¹ * cpow s n k

theorem expMaj_summable {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {t : ℝ} (ht : 0 ≤ t) (h1 : Summable (fun k => s k * t ^ k)) :
    Summable (fun nk : ℕ × ℕ => ((nk.1.factorial : ℝ))⁻¹ * cpow s nk.1 nk.2 * t ^ nk.2) := by
  have hrow : ∀ n : ℕ, HasSum (fun k => ((n.factorial : ℝ))⁻¹ * cpow s n k * t ^ k) (((n.factorial : ℝ))⁻¹ * (∑' k, s k * t ^ k) ^ n) := by
    intro n
    have := (hasSum_cpow h1 n).mul_left (((n.factorial : ℝ))⁻¹)
    simpa only [mul_assoc] using this
  have hnn : ∀ nk : ℕ × ℕ, 0 ≤ ((nk.1.factorial : ℝ))⁻¹ * cpow s nk.1 nk.2 * t ^ nk.2 := fun nk =>
    mul_nonneg (mul_nonneg (by positivity) (cpow_nonneg hs _ _)) (pow_nonneg ht _)
  refine (summable_prod_of_nonneg hnn).2 ⟨fun n => (hrow n).summable, ?_⟩
  have := Real.summable_pow_div_factorial (∑' k, s k * t ^ k)
  refine this.congr fun n => ?_
  rw [(hrow n).tsum_eq]; ring

/-- `Σₖ (expMaj s)ₖ tᵏ = exp (Σₖ sₖ tᵏ)`. -/
theorem hasSum_expMaj {s : ℕ → ℝ} (hs : ∀ k, 0 ≤ s k) {t : ℝ} (ht : 0 ≤ t) (h1 : Summable (fun k => s k * t ^ k)) :
    HasSum (fun k => expMaj s k * t ^ k) (Real.exp (∑' k, s k * t ^ k)) := by
  have hsa := expMaj_summable hs ht h1
  have hrow : ∀ n : ℕ, HasSum (fun k => ((n.factorial : ℝ))⁻¹ * cpow s n k * t ^ k) (((n.factorial : ℝ))⁻¹ * (∑' k, s k * t ^ k) ^ n) := by
    intro n
    have := (hasSum_cpow h1 n).mul_left (((n.factorial : ℝ))⁻¹)
    simpa only [mul_assoc] using this
  have hswap : Summable (fun kn : ℕ × ℕ => ((kn.2.factorial : ℝ))⁻¹ * cpow s kn.2 kn.1 * t ^ kn.1) := (Equiv.prodComm ℕ ℕ).summable_iff.2 hsa
  have hT : ∑' kn : ℕ × ℕ, ((kn.2.factorial : ℝ))⁻¹ * cpow s kn.2 kn.1 * t ^ kn.1 = ∑' nk : ℕ × ℕ, ((nk.1.factorial : ℝ))⁻¹ * cpow s nk.1 nk.2 * t ^ nk.2 :=
    (Equiv.prodComm ℕ ℕ).tsum_eq (fun nk : ℕ × ℕ => ((nk.1.factorial : ℝ))⁻¹ * cpow s nk.1 nk.2 * t ^ nk.2)
  have h1' : HasSum (fun k => ∑' n, ((n.factorial : ℝ))⁻¹ * cpow s n k * t ^ k) (∑' nk : ℕ × ℕ, ((nk.1.factorial : ℝ))⁻¹ * cpow s nk.1 nk.2 * t ^ nk.2) := by
    rw [← hT]
    exact hswap.hasSum.prod_fiberwise (fun k => (hswap.prod_factor k).hasSum)
  have h2 : HasSum (fun n => ((n.factorial : ℝ))⁻¹ * (∑' k, s k * t ^ k) ^ n) (∑' nk : ℕ × ℕ, ((nk.1.factorial : ℝ))⁻¹ * cpow s nk.1 nk.2 * t ^ nk.2) :=
    hsa.hasSum.prod_fiberwise (fun n => hrow n)
  have h3 : HasSum (fun n => (∑' k, s k * t ^ k) ^ n / (n.factorial : ℝ)) (Real.exp (∑' k, s k * t ^ k)) := by
    rw [Real.exp_eq_exp_ℝ]; exact NormedSpace.expSeries_div_hasSum_exp (∑' k, s k * t ^ k)
  have h4 : Real.exp (∑' k, s k * t ^ k) = ∑' nk : ℕ × ℕ, ((nk.1.factorial : ℝ))⁻¹ * cpow s nk.1 nk.2 * t ^ nk.2 := by
    rw [← h3.tsum_eq, ← h2.tsum_eq]
    exact tsum_congr fun n => by ring
  rw [h4]
  convert h1' using 1
  funext k
  unfold expMaj
  rw [← tsum_mul_right]


/-- **The exponential** (the constant part of `f` is part of `s₀`): `exp f` has the majorant `expMaj s`, whose sum at `t` is `exp (Σ sₖ tᵏ)`. -/
theorem hasMaj_exp [NormOneClass A] {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (hf : HasMaj f x₀ t s) (ht : 0 < t)
    (h1 : Summable (fun k => s k * t ^ k)) : HasMaj (fun x => NormedSpace.exp (f x)) x₀ t (expMaj s) := by
  have hs : ∀ k, 0 ≤ s k := by
    obtain ⟨p, hp, -⟩ := hf
    exact fun k => (norm_nonneg _).trans (hp k)
  have hn : ∀ n : ℕ, ‖(((n.factorial : ℕ) : ℂ))⁻¹‖ = ((n.factorial : ℝ))⁻¹ := fun n => by
    rw [norm_inv, Complex.norm_natCast]
  have hterm : ∀ n : ℕ, HasMaj (fun x => (((n.factorial : ℕ) : ℂ))⁻¹ • f x ^ n) x₀ t (fun k => ((n.factorial : ℝ))⁻¹ * cpow s n k) := fun n => by
    have := hasMaj_smul (((n.factorial : ℕ) : ℂ))⁻¹ (hasMaj_pow hf h1 n)
    simpa only [hn] using this
  have hsum := hasMaj_tsum ht hterm (by simpa [mul_assoc] using expMaj_summable hs ht.le h1)
  have hfun : (fun x => ∑' n : ℕ, (((n.factorial : ℕ) : ℂ))⁻¹ • f x ^ n) = fun x => NormedSpace.exp (f x) := by
    funext x
    rw [NormedSpace.exp_eq_tsum ℂ]
  rw [hfun] at hsum
  exact hsum

/-- **The chain**: a function with a majorant `Σ sₖ tᵏ` (`HasMaj`) has `‖Df(x)u − Df(x₀)u‖ ≤ C ‖x − x₀‖ ‖u‖` for `‖x − x₀‖ ≤ r < t` with the program's `C`. -/
theorem second_diff_maj {f : V → A} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (hf : HasMaj f x₀ t s) (hsum : Summable (fun k => s k * t ^ k)) {r : ℝ}
    (hrt : r < t) {x : V} (hx : ‖x - x₀‖ ≤ r) (u : V) {Sup s0 s1 C : ℝ} (hS : ∑' k : ℕ, s k * t ^ k ≤ Sup) (h0 : s0 ≤ s 0) (h1 : s1 ≤ s 1)
    (hC : 2 * (Sup - s0 - t * s1) / (t - r) ^ 2 ≤ C) : ‖fderiv ℂ f x u - fderiv ℂ f x₀ u‖ ≤ C * ‖x - x₀‖ * ‖u‖ := by
  obtain ⟨p, hp, hpf⟩ := hf
  exact second_diff_C hp hsum hpf hrt hx u hS h0 h1 hC

end Maj

section Inv

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V]

/-- The `k`-th term of the geometric series of `1/(D₀ + c δ(h))`: `(−c)ᵏ/D₀^(k+1)` times `δ(h₁) ⋯ δ(h_k)`. -/
noncomputable def geomTerm (δ : V →L[ℂ] ℂ) (D₀ c : ℂ) (k : ℕ) : ContinuousMultilinearMap ℂ (fun _ : Fin k => V) ℂ :=
  ((-c) ^ k / D₀ ^ (k + 1)) • (ContinuousMultilinearMap.mkPiAlgebra ℂ (Fin k) ℂ).compContinuousLinearMap (fun _ => δ)

/-- **The factor `1/(a + iμ w)`** for `w` moved by `δ h` with `‖δ‖ ≤ 1` (`D₀ = a + iμ w₀`, `c = iμ`, `θ = 1/w₀` with `‖c‖ ≤ ‖D₀‖ θ`, as in `norm_den_ge`): the function
`x ↦ 1/(D₀ + c δ(x − x₀))` has the majorant `‖D₀‖⁻¹ θᵏ`, whose sum at `t` is `‖D₀‖⁻¹/(1 − θ t)`: `1/(1 − t/w₀)` times the norm of the factor at the center. -/
theorem hasMaj_inv_affine (δ : V →L[ℂ] ℂ) (hδ : ‖δ‖ ≤ 1) {D₀ c : ℂ} (hD : D₀ ≠ 0) {θ t : ℝ} (hθ : ‖c‖ ≤ ‖D₀‖ * θ) (x₀ : V)
    (ht : θ * t < 1) :
    HasMaj (A := ℂ) (fun x => (D₀ + c * δ (x - x₀))⁻¹) x₀ t (fun k => ‖D₀‖⁻¹ * θ ^ k) := by
  have hDpos : 0 < ‖D₀‖ := norm_pos_iff.2 hD
  have hθ0 : 0 ≤ θ := by
    by_contra hneg
    push Not at hneg
    nlinarith [norm_nonneg c, mul_pos hDpos (neg_pos.2 hneg)]
  refine ⟨fun k => geomTerm δ D₀ c k, fun k => ?_, fun h hh => ?_⟩
  · unfold geomTerm
    refine (norm_smul _ _).le.trans ?_
    have h1 : ‖(ContinuousMultilinearMap.mkPiAlgebra ℂ (Fin k) ℂ).compContinuousLinearMap (fun _ : Fin k => δ)‖ ≤ 1 := by
      refine (ContinuousMultilinearMap.norm_compContinuousLinearMap_le _ _).trans ?_
      rw [ContinuousMultilinearMap.norm_mkPiAlgebra, one_mul, Finset.prod_const, Finset.card_univ, Fintype.card_fin]
      exact pow_le_one₀ (norm_nonneg _) hδ
    have h2 : ‖(-c) ^ k / D₀ ^ (k + 1)‖ ≤ ‖D₀‖⁻¹ * θ ^ k := by
      rw [norm_div, norm_pow, norm_pow, norm_neg, pow_succ]
      rw [div_le_iff₀ (by positivity)]
      calc ‖c‖ ^ k ≤ (‖D₀‖ * θ) ^ k := pow_le_pow_left₀ (norm_nonneg _) hθ k
        _ = ‖D₀‖⁻¹ * θ ^ k * (‖D₀‖ ^ k * ‖D₀‖) := by rw [mul_pow]; field_simp
    calc _ ≤ ‖(-c) ^ k / D₀ ^ (k + 1)‖ * 1 := mul_le_mul_of_nonneg_left h1 (norm_nonneg _)
      _ ≤ _ := by rw [mul_one]; exact h2
  · have hz : ‖c * δ h / D₀‖ < 1 := by
      rw [norm_div, div_lt_one hDpos, norm_mul]
      have h3 : ‖δ h‖ ≤ ‖h‖ := by simpa using (δ.le_opNorm h).trans (mul_le_mul_of_nonneg_right hδ (norm_nonneg _))
      calc ‖c‖ * ‖δ h‖ ≤ (‖D₀‖ * θ) * ‖h‖ := mul_le_mul hθ h3 (norm_nonneg _) (by positivity)
        _ = ‖D₀‖ * (θ * ‖h‖) := by ring
        _ < ‖D₀‖ * 1 := by
          apply mul_lt_mul_of_pos_left _ hDpos
          calc θ * ‖h‖ ≤ θ * t := mul_le_mul_of_nonneg_left hh.le hθ0
            _ < 1 := ht
        _ = ‖D₀‖ := mul_one _
    have hg := (hasSum_geometric_of_norm_lt_one (norm_neg (c * δ h / D₀) ▸ hz : ‖-(c * δ h / D₀)‖ < 1)).mul_left D₀⁻¹
    have hne : D₀ + c * δ h ≠ 0 := by
      intro h0
      have : c * δ h / D₀ = -1 := by
        field_simp; linear_combination h0
      rw [this] at hz; simp at hz
    have hterm : ∀ k, geomTerm δ D₀ c k (fun _ => h) = D₀⁻¹ * (-(c * δ h / D₀)) ^ k := fun k => by
      have e : -(c * δ h / D₀) = (-c * δ h) / D₀ := by ring
      simp only [geomTerm, _root_.smul_apply, ContinuousMultilinearMap.compContinuousLinearMap_apply,
        ContinuousMultilinearMap.mkPiAlgebra_apply, Finset.prod_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul]
      rw [e, div_pow, mul_pow, pow_succ]
      field_simp
    simp only [hterm, add_sub_cancel_left]
    convert hg using 1
    have : 1 - -(c * δ h / D₀) = (D₀ + c * δ h) / D₀ := by field_simp; ring
    rw [this, inv_div]
    field_simp

end Inv

section Lift

variable {V A : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedCommRing A] [NormedAlgebra ℂ A] [CompleteSpace A] [NormOneClass A]

/-- **A scalar function in the algebra**: `algebraMap ℂ A (φ x)` has the majorant of `φ`. With `hasMaj_mul` the factor `1/(a + i μ w)` times a field has the Cauchy product. -/
theorem hasMaj_algebraMap {φ : V → ℂ} {x₀ : V} {t : ℝ} {s : ℕ → ℝ} (hφ : HasMaj (A := ℂ) φ x₀ t s) :
    HasMaj (A := A) (fun x => algebraMap ℂ A (φ x)) x₀ t s := by
  obtain ⟨p, hp, hpf⟩ := hφ
  let L : ℂ →L[ℂ] A := algebraMapCLM ℂ A
  refine ⟨fun k => L.compContinuousMultilinearMap (p k), fun k => ?_, fun h hh => ?_⟩
  · refine (L.norm_compContinuousMultilinearMap_le (p k)).trans ?_
    have : ‖L‖ ≤ 1 := ContinuousLinearMap.opNorm_le_bound _ zero_le_one fun z => by
      simp [L, norm_algebraMap']
    exact (mul_le_mul_of_nonneg_right this (norm_nonneg _)).trans (by rw [one_mul]; exact hp k)
  · exact (hpf h hh).mapL L

end Lift


section Implicit

open scoped ENNReal

/-- Coefficient sequences with values in `[0, ∞]`. -/
abbrev Sq := ℕ → ℝ≥0∞

/-- The Cauchy product. -/
noncomputable def cE (a b : Sq) : Sq := fun k => ∑ x ∈ antidiagonal k, a x.1 * b x.2
noncomputable def oneS : Sq := fun k => if k = 0 then 1 else 0
noncomputable def cpE (e : Sq) : ℕ → Sq
  | 0 => oneS
  | n + 1 => cE e (cpE e n)
noncomputable def shE (i : ℕ) (a : Sq) : Sq := fun k => if i ≤ k then a (k - i) else 0
noncomputable def wE (t : ℝ≥0∞) (a : Sq) : ℝ≥0∞ := ∑' k, a k * t ^ k

theorem wE_sh (t : ℝ≥0∞) (i : ℕ) (a : Sq) : wE t (shE i a) = t ^ i * wE t a := by
  unfold wE
  have h := (ENNReal.summable (f := fun n => shE i a (n + i) * t ^ (n + i))).sum_add_tsum_nat_add' (f := fun k => shE i a k * t ^ k) (k := i)
  have h0 : ∑ k ∈ range i, shE i a k * t ^ k = 0 := Finset.sum_eq_zero fun k hk => by
    simp [shE, Nat.not_le.2 (Finset.mem_range.1 hk)]
  rw [h0, zero_add] at h
  have h2 : ∑' k, shE i a k * t ^ k = ∑' m, shE i a (m + i) * t ^ (m + i) := h.symm
  rw [h2, ← ENNReal.tsum_mul_left]
  refine tsum_congr fun m => ?_
  simp only [shE, Nat.le_add_left, ite_true, Nat.add_sub_cancel, pow_add]
  ring

theorem wE_one (t : ℝ≥0∞) : wE t oneS = 1 := by
  unfold wE oneS
  rw [tsum_eq_single 0 (fun k hk => by simp [hk])]
  simp

theorem wE_cE (t : ℝ≥0∞) (a b : Sq) : wE t (cE a b) = wE t a * wE t b := by
  have e1 : ∀ k, cE a b k * t ^ k = ∑' x : antidiagonal k, (a x.1.1 * t ^ x.1.1) * (b x.1.2 * t ^ x.1.2) := fun k => by
    rw [Finset.tsum_subtype (antidiagonal k) (fun x : ℕ × ℕ => (a x.1 * t ^ x.1) * (b x.2 * t ^ x.2))]
    unfold cE
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun x hx => ?_
    have := mem_antidiagonal.1 hx
    rw [← this, pow_add]; ring
  unfold wE
  simp_rw [e1]
  rw [← ENNReal.tsum_sigma' (f := fun p : (Σ k : ℕ, antidiagonal k) => (a p.2.1.1 * t ^ p.2.1.1) * (b p.2.1.2 * t ^ p.2.1.2))]
  refine ((Finset.HasAntidiagonal.sigmaAntidiagonalEquivProd).tsum_eq (fun x : ℕ × ℕ => (a x.1 * t ^ x.1) * (b x.2 * t ^ x.2))).trans ?_
  rw [ENNReal.tsum_prod' (f := fun x : ℕ × ℕ => (a x.1 * t ^ x.1) * (b x.2 * t ^ x.2))]
  simp_rw [ENNReal.tsum_mul_left, ENNReal.tsum_mul_right]


theorem wE_cp (t : ℝ≥0∞) (e : Sq) (j : ℕ) : wE t (cpE e j) = wE t e ^ j := by
  induction j with
  | zero => simpa [cpE] using wE_one t
  | succ j ih => rw [cpE, wE_cE, ih, pow_succ']

noncomputable def TE (φ : ℕ × ℕ → ℝ≥0∞) (e : Sq) : Sq := fun k => ∑' ij : ℕ × ℕ, φ ij * shE ij.1 (cpE e ij.2) k

theorem wE_TE (φ : ℕ × ℕ → ℝ≥0∞) (t : ℝ≥0∞) (e : Sq) :
    wE t (TE φ e) = ∑' ij : ℕ × ℕ, φ ij * (t ^ ij.1 * wE t e ^ ij.2) := by
  unfold wE TE
  simp_rw [← ENNReal.tsum_mul_right]
  rw [ENNReal.tsum_comm]
  refine tsum_congr fun ij => ?_
  have h := wE_sh t ij.1 (cpE e ij.2)
  rw [wE_cp] at h
  unfold wE at h
  rw [← h, ← ENNReal.tsum_mul_left]
  refine tsum_congr fun k => ?_
  ring

theorem cE_mono {a a' b b' : Sq} (ha : a ≤ a') (hb : b ≤ b') : cE a b ≤ cE a' b' := fun _ =>
  Finset.sum_le_sum fun _ _ => mul_le_mul' (ha _) (hb _)

theorem cpE_mono {e e' : Sq} (h : e ≤ e') (j : ℕ) : cpE e j ≤ cpE e' j := by
  induction j with
  | zero => exact le_rfl
  | succ j ih => exact cE_mono h ih

theorem shE_mono (i : ℕ) {a a' : Sq} (h : a ≤ a') : shE i a ≤ shE i a' := fun k => by
  unfold shE; split_ifs
  · exact h _
  · exact le_rfl

theorem TE_mono (φ : ℕ × ℕ → ℝ≥0∞) {e e' : Sq} (h : e ≤ e') : TE φ e ≤ TE φ e' := fun k =>
  ENNReal.tsum_le_tsum fun _ => mul_le_mul' le_rfl (shE_mono _ (cpE_mono h _) k)


/-- The pointwise supremum of a sequence of sequences. -/
noncomputable def supS (e : ℕ → Sq) : Sq := fun k => ⨆ n, e n k

theorem iSup_mul_iSup_mono {f g : ℕ → ℝ≥0∞} (hf : Monotone f) (hg : Monotone g) : (⨆ n, f n) * (⨆ n, g n) = ⨆ n, f n * g n := by
  rw [ENNReal.iSup_mul]
  simp_rw [ENNReal.mul_iSup]
  refine le_antisymm (iSup_le fun n => iSup_le fun m => ?_) (iSup_le fun n => (le_iSup_of_le n (le_iSup_of_le n le_rfl)))
  exact le_iSup_of_le (max n m) (mul_le_mul' (hf (le_max_left _ _)) (hg (le_max_right _ _)))

theorem tsum_iSup_mono {α : Type*} {f : ℕ → α → ℝ≥0∞} (hf : ∀ a, Monotone (fun n => f n a)) :
    ∑' a, ⨆ n, f n a = ⨆ n, ∑' a, f n a := by
  refine le_antisymm ?_ (iSup_le fun n => ENNReal.tsum_le_tsum fun a => le_iSup (fun n => f n a) n)
  rw [ENNReal.tsum_eq_iSup_sum]
  refine iSup_le fun s => ?_
  rw [ENNReal.finsetSum_iSup (fun i j => ⟨max i j, fun a => ⟨hf a (le_max_left _ _), hf a (le_max_right _ _)⟩⟩)]
  exact iSup_le fun n => (ENNReal.sum_le_tsum s).trans (le_iSup (fun n => ∑' a, f n a) n)

theorem cE_supS {e g : ℕ → Sq} (he : Monotone e) (hg : Monotone g) : cE (supS e) (supS g) = supS (fun n => cE (e n) (g n)) := by
  funext k
  show ∑ x ∈ antidiagonal k, (⨆ n, e n x.1) * (⨆ n, g n x.2) = ⨆ n, ∑ x ∈ antidiagonal k, e n x.1 * g n x.2
  calc ∑ x ∈ antidiagonal k, (⨆ n, e n x.1) * (⨆ n, g n x.2) = ∑ x ∈ antidiagonal k, ⨆ n, e n x.1 * g n x.2 :=
        Finset.sum_congr rfl fun x _ => iSup_mul_iSup_mono (fun n m h => he h _) (fun n m h => hg h _)
    _ = _ := ENNReal.finsetSum_iSup (fun i j => ⟨max i j, fun x => ⟨mul_le_mul' (he (le_max_left _ _) _) (hg (le_max_left _ _) _),
        mul_le_mul' (he (le_max_right _ _) _) (hg (le_max_right _ _) _)⟩⟩)

theorem cpE_supS {e : ℕ → Sq} (he : Monotone e) (j : ℕ) : cpE (supS e) j = supS (fun n => cpE (e n) j) := by
  induction j with
  | zero => funext k; simp [cpE, supS]
  | succ j ih =>
    rw [cpE, ih, cE_supS he (fun n m h => cpE_mono (he h) j)]
    rfl

theorem TE_supS (φ : ℕ × ℕ → ℝ≥0∞) {e : ℕ → Sq} (he : Monotone e) : TE φ (supS e) = supS (fun n => TE φ (e n)) := by
  funext k
  show ∑' ij : ℕ × ℕ, φ ij * shE ij.1 (cpE (supS e) ij.2) k = ⨆ n, ∑' ij : ℕ × ℕ, φ ij * shE ij.1 (cpE (e n) ij.2) k
  rw [← tsum_iSup_mono]
  · refine tsum_congr fun ij => ?_
    rw [cpE_supS he, ← ENNReal.mul_iSup]
    congr 1
    show shE ij.1 (supS fun n => cpE (e n) ij.2) k = ⨆ n, shE ij.1 (cpE (e n) ij.2) k
    unfold shE supS
    split_ifs
    · rfl
    · simp
  · intro ij n m h
    exact mul_le_mul' le_rfl (shE_mono _ (cpE_mono (he h) _) k)


/-- The iterates `0, T 0, T (T 0), …` of `E = Φ(X, E)`. -/
noncomputable def iterE (φ : ℕ × ℕ → ℝ≥0∞) : ℕ → Sq
  | 0 => fun _ => 0
  | n + 1 => TE φ (iterE φ n)

theorem iterE_mono (φ : ℕ × ℕ → ℝ≥0∞) : Monotone (iterE φ) := by
  refine monotone_nat_of_le_succ fun n => ?_
  induction n with
  | zero => exact fun k => zero_le
  | succ n ih => exact TE_mono φ ih

theorem wE_zero (t : ℝ≥0∞) : wE t (fun _ => 0) = 0 := by simp [wE]

theorem wE_supS_le (t D : ℝ≥0∞) {e : ℕ → Sq} (he : Monotone e) (h : ∀ n, wE t (e n) ≤ D) : wE t (supS e) ≤ D := by
  unfold wE
  have : ∀ k, supS e k * t ^ k = ⨆ n, e n k * t ^ k := fun k => by
    show (⨆ n, e n k) * t ^ k = _
    rw [ENNReal.iSup_mul]
  simp_rw [this]
  rw [tsum_iSup_mono (f := fun n k => e n k * t ^ k) (fun k n m hnm => mul_le_mul' (he hnm k) le_rfl)]
  exact iSup_le h

/-- **Item 4.** If `Φ(t, D) = Σᵢⱼ φᵢⱼ tⁱ Dʲ ≤ D` (the test of `grow`: `step(d) ≤ d`), the least power series solution `E` of `E = Φ(X, E)` (coefficients in `[0, ∞]`) satisfies
`Σ Eₖ tᵏ ≤ D`. -/
theorem implicit_series (φ : ℕ × ℕ → ℝ≥0∞) {t D : ℝ≥0∞} (hstep : ∑' ij : ℕ × ℕ, φ ij * (t ^ ij.1 * D ^ ij.2) ≤ D) :
    ∃ e : Sq, TE φ e = e ∧ (∀ e' : Sq, TE φ e' ≤ e' → e ≤ e') ∧ ∑' k, e k * t ^ k ≤ D := by
  have hbound : ∀ n, wE t (iterE φ n) ≤ D := by
    intro n
    induction n with
    | zero => simp [iterE, wE_zero]
    | succ n ih =>
      rw [iterE, wE_TE]
      refine le_trans (ENNReal.tsum_le_tsum fun ij => mul_le_mul' le_rfl (mul_le_mul' le_rfl (pow_le_pow_left' ih _))) hstep
  refine ⟨supS (iterE φ), ?_, ?_, wE_supS_le t D (iterE_mono φ) hbound⟩
  · rw [TE_supS φ (iterE_mono φ)]
    refine le_antisymm ?_ ?_
    · refine fun k => iSup_le fun n => ?_
      exact le_iSup (fun n => iterE φ n k) (n + 1)
    · refine fun k => iSup_le fun n => ?_
      exact (iterE_mono φ (Nat.le_succ n) k).trans (le_iSup (fun m => iterE φ (m + 1) k) n)
  · intro e' he'
    refine fun k => iSup_le fun n => ?_
    have : iterE φ n ≤ e' := by
      induction n with
      | zero => exact fun _ => zero_le
      | succ n ih => exact (TE_mono φ ih).trans he'
    exact this k


end Implicit

end DSS.NKMajorant
