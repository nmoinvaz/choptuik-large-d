import DSS.NKOps
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Asymptotics.Lemmas
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Analysis.Normed.Group.Uniform

/-!
# The multipliers `a/(a + iμω)` of `A(ω)` and `B(ω)` as bounded sequences, and their derivative in `ω`
(proof/A_all.md §2; proof/FORMAL.md row 61; #1329)

`A(ω)` multiplies `f_{j,μ}` by `1/(2j+1+iμω)` and `B(ω)` by `2j/(2j+iμω)`: both are `ν_p · a_p/(a_p + iμω)` with a
bounded `ν` and `a = 2j + 1` or `a = 2j` (and `a = 0` where `B` has no coefficient). `rr a ω` is the sequence
`a_p / (a_p + iμ ω)` as an element of `Bdd` (the bounded functions on the index set, a Banach algebra).

* `norm_rr_le`: for `a ≥ 0` and `Re ω ≠ 0`, `|a/(a+iμω)| ≤ 2 + 2|Im ω|/|Re ω|`, uniformly in `p`. This is the bound that
  makes `A(ω)` and `B(ω)` bounded operators for complex `ω` with `Re ω ≠ 0`; for real `ω` the bound is `1`.
* `hasDerivAt_rr`: `ω ↦ rr a ω` has the derivative `−iμ a/(a+iμω)² ` in the sup norm (as `-(gg * rr)`), with a remainder
  `|h|² ‖g‖² K`, so `A(ω)` and `B(ω)` are differentiable in the operator norm, which is what `F` needs.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex Filter Topology Asymptotics
open scoped Classical

/-- `a_p / (a_p + iμω)`. -/
noncomputable def rrf (a : Idx → ℝ) (ω : ℂ) (p : Idx) : ℂ := (a p : ℂ) / ((a p : ℂ) + I * (p.2 : ℂ) * ω)

/-- `iμ / (a_p + iμω)`, the derivative's factor. -/
noncomputable def ggf (a : Idx → ℝ) (ω : ℂ) (p : Idx) : ℂ := I * (p.2 : ℂ) / ((a p : ℂ) + I * (p.2 : ℂ) * ω)

/-- The constant of `norm_rr_le`. -/
noncomputable def Kc (ω : ℂ) : ℝ := 2 + 2 * |ω.im| / |ω.re|

theorem Kc_ge_two (ω : ℂ) : 2 ≤ Kc ω := by
  unfold Kc; have : 0 ≤ 2 * |ω.im| / |ω.re| := by positivity
  linarith

theorem den_re (a : ℝ) (μ : ℤ) (ω : ℂ) : ((a : ℂ) + I * (μ : ℂ) * ω).re = a - μ * ω.im := by
  simp [Complex.mul_re, Complex.mul_im, sub_eq_add_neg]

theorem den_re_dummy : True := trivial

theorem den_im (a : ℝ) (μ : ℤ) (ω : ℂ) : ((a : ℂ) + I * (μ : ℂ) * ω).im = μ * ω.re := by
  simp [Complex.mul_re, Complex.mul_im]

theorem abs_mu_re_le (a : ℝ) (μ : ℤ) (ω : ℂ) : |(μ : ℝ)| * |ω.re| ≤ ‖(a : ℂ) + I * (μ : ℂ) * ω‖ := by
  have := Complex.abs_im_le_norm ((a : ℂ) + I * (μ : ℂ) * ω)
  rwa [den_im, abs_mul] at this

/-- `a ≤ K |a + iμω|` for `a ≥ 0`, `Re ω ≠ 0`. -/
theorem le_Kc_mul_norm (a : ℝ) (ha : 0 ≤ a) (μ : ℤ) (ω : ℂ) (hω : ω.re ≠ 0) :
    a ≤ Kc ω * ‖(a : ℂ) + I * (μ : ℂ) * ω‖ := by
  have hre := Complex.abs_re_le_norm ((a : ℂ) + I * (μ : ℂ) * ω)
  rw [den_re] at hre
  have him := abs_mu_re_le a μ ω
  have hα : 0 < |ω.re| := abs_pos.2 hω
  have hK := Kc_ge_two ω
  set N := ‖(a : ℂ) + I * (μ : ℂ) * ω‖ with hN
  have hN0 : 0 ≤ N := norm_nonneg _
  by_cases h : |(μ : ℝ)| * |ω.im| ≤ a / 2
  · have : a / 2 ≤ |a - μ * ω.im| := by
      have h1 : a - μ * ω.im ≥ a / 2 := by
        have := neg_abs_le ((μ : ℝ) * ω.im)
        rw [abs_mul] at this
        linarith [abs_mul (μ : ℝ) ω.im, le_abs_self ((μ : ℝ) * ω.im), neg_abs_le ((μ : ℝ) * ω.im)]
      rw [abs_of_nonneg (by linarith)]; exact h1
    nlinarith
  · push Not at h
    have hβ : 0 < |ω.im| := by
      by_contra hb
      have : |ω.im| = 0 := le_antisymm (not_lt.1 hb) (abs_nonneg _)
      rw [this, mul_zero] at h
      linarith
    have h2 : a / 2 < |(μ : ℝ)| * |ω.im| := h
    have h3 : a * |ω.re| ≤ 2 * |ω.im| * N := by
      have : |ω.im| * (|(μ : ℝ)| * |ω.re|) ≤ |ω.im| * N := mul_le_mul_of_nonneg_left him (abs_nonneg _)
      nlinarith [mul_pos hα hβ]
    have h4 : 2 * |ω.im| / |ω.re| * N ≥ a := by
      rw [div_mul_eq_mul_div, ge_iff_le, le_div_iff₀ hα]
      linarith
    unfold Kc
    nlinarith [mul_nonneg (abs_nonneg ω.im) hN0]

theorem norm_rrf_le (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) :
    ‖rrf a ω p‖ ≤ Kc ω := by
  unfold rrf
  set d := (a p : ℂ) + I * (p.2 : ℂ) * ω with hd
  by_cases h0 : d = 0
  · rw [h0]; simp; linarith [Kc_ge_two ω]
  · rw [norm_div, div_le_iff₀ (norm_pos_iff.2 h0), Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (ha p)]
    exact le_Kc_mul_norm (a p) (ha p) p.2 ω hω

theorem norm_ggf_le (a : Idx → ℝ) (_ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) :
    ‖ggf a ω p‖ ≤ 1 / |ω.re| := by
  unfold ggf
  have hα : 0 < |ω.re| := abs_pos.2 hω
  set d := (a p : ℂ) + I * (p.2 : ℂ) * ω with hd
  by_cases h0 : d = 0
  · rw [h0]; simp
  · have hm := abs_mu_re_le (a p) p.2 ω
    rw [norm_div, div_le_div_iff₀ (norm_pos_iff.2 h0) hα]
    simp only [norm_mul, Complex.norm_I, one_mul, norm_intCast] at *
    nlinarith [abs_nonneg (p.2 : ℝ)]

/-- The sequence `a/(a + iμω)` as a bounded function (`0` where it is not bounded: `Re ω = 0`). -/
noncomputable def rr (a : Idx → ℝ) (ω : ℂ) : Bdd :=
  if h : (∀ p, 0 ≤ a p) ∧ ω.re ≠ 0 then
    BoundedContinuousFunction.ofNormedAddCommGroupDiscrete (rrf a ω) (Kc ω) (norm_rrf_le a h.1 ω h.2)
  else 0

theorem rr_apply (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) : rr a ω p = rrf a ω p := by
  simp [rr, ha, hω]

/-- `iμ/(a + iμω)` as a bounded function. -/
noncomputable def gg (a : Idx → ℝ) (ω : ℂ) : Bdd :=
  if h : (∀ p, 0 ≤ a p) ∧ ω.re ≠ 0 then
    BoundedContinuousFunction.ofNormedAddCommGroupDiscrete (ggf a ω) (1 / |ω.re|) (norm_ggf_le a h.1 ω h.2)
  else 0

theorem gg_apply (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) : gg a ω p = ggf a ω p := by
  simp [gg, ha, hω]

theorem norm_rr_le (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) : ‖rr a ω‖ ≤ Kc ω := by
  refine (BoundedContinuousFunction.norm_le (by linarith [Kc_ge_two ω])).2 fun p => ?_
  rw [rr_apply a ha ω hω]; exact norm_rrf_le a ha ω hω p

theorem norm_gg_le (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) : ‖gg a ω‖ ≤ 1 / |ω.re| := by
  refine (BoundedContinuousFunction.norm_le (by positivity)).2 fun p => ?_
  rw [gg_apply a ha ω hω]; exact norm_ggf_le a ha ω hω p

/-- `a + iμω = 0` only when `a = 0` and `μ = 0` (for `Re ω ≠ 0`, `a ≥ 0`). -/
theorem den_eq_zero_iff (a : ℝ) (ha : 0 ≤ a) (μ : ℤ) (ω : ℂ) (hω : ω.re ≠ 0) :
    (a : ℂ) + I * (μ : ℂ) * ω = 0 ↔ a = 0 ∧ μ = 0 := by
  constructor
  · intro h
    have h1 := congrArg Complex.im h
    have h2 := congrArg Complex.re h
    rw [den_im] at h1
    rw [den_re] at h2
    simp only [Complex.zero_im, Complex.zero_re] at h1 h2
    have : (μ : ℝ) = 0 := by
      rcases mul_eq_zero.1 h1 with h | h
      · exact h
      · exact absurd h hω
    refine ⟨?_, by exact_mod_cast this⟩
    rw [this] at h2; linarith
  · rintro ⟨rfl, rfl⟩; simp

/-- The exact difference quotient: `r_ω − r_ω₀ = −(ω − ω₀) g_ω₀ r_ω`, pointwise. -/
theorem rrf_sub (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω₀ ω : ℂ) (h₀ : ω₀.re ≠ 0) (h : ω.re ≠ 0) (p : Idx) :
    rrf a ω p - rrf a ω₀ p = -((ω - ω₀) * ggf a ω₀ p * rrf a ω p) := by
  unfold rrf ggf
  by_cases hz : (a p = 0 ∧ p.2 = 0)
  · obtain ⟨h1, h2⟩ := hz
    simp [h1, h2]
  · have hd₀ : (a p : ℂ) + I * (p.2 : ℂ) * ω₀ ≠ 0 := fun hh => hz ((den_eq_zero_iff _ (ha p) _ _ h₀).1 hh)
    have hd : (a p : ℂ) + I * (p.2 : ℂ) * ω ≠ 0 := fun hh => hz ((den_eq_zero_iff _ (ha p) _ _ h).1 hh)
    field_simp
    ring

theorem continuousAt_Kc (ω₀ : ℂ) (h : ω₀.re ≠ 0) : ContinuousAt Kc ω₀ := by
  unfold Kc
  have : |ω₀.re| ≠ 0 := abs_ne_zero.2 h
  fun_prop (disch := assumption)

/-- **`ω ↦ a/(a+iμω)` is differentiable in the sup norm**, with derivative `−(g r)`
(that is, `−iμ a/(a+iμω)²` at each index). -/
theorem hasDerivAt_rr (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω₀ : ℂ) (h₀ : ω₀.re ≠ 0) :
    HasDerivAt (fun ω => rr a ω) (-(gg a ω₀ * rr a ω₀)) ω₀ := by
  rw [hasDerivAt_iff_isLittleO, isLittleO_iff]
  intro c hc
  set C : ℝ := ‖gg a ω₀‖ ^ 2 * (Kc ω₀ + 1) with hC
  have hC0 : 0 ≤ C := mul_nonneg (sq_nonneg _) (by linarith [Kc_ge_two ω₀])
  have hre : ∀ᶠ ω in 𝓝 ω₀, ω.re ≠ 0 :=
    (continuous_re.continuousAt.eventually_ne h₀)
  have hK : ∀ᶠ ω in 𝓝 ω₀, Kc ω < Kc ω₀ + 1 :=
    (continuousAt_Kc ω₀ h₀).eventually (gt_mem_nhds (by linarith))
  have hb : ∀ᶠ ω in 𝓝 ω₀, ‖ω - ω₀‖ < c / (C + 1) := by
    have : ∀ᶠ ω in 𝓝 ω₀, dist ω ω₀ < c / (C + 1) := Metric.ball_mem_nhds _ (by positivity)
    simpa [dist_eq_norm] using this
  filter_upwards [hre, hK, hb] with ω hω hKω hbω
  have hrem : ‖rr a ω - rr a ω₀ - (ω - ω₀) • (-(gg a ω₀ * rr a ω₀))‖ ≤ C * ‖ω - ω₀‖ ^ 2 := by
    refine (BoundedContinuousFunction.norm_le (by positivity)).2 fun p => ?_
    have e1 := rrf_sub a ha ω₀ ω h₀ hω p
    have e2 := rrf_sub a ha ω₀ ω h₀ hω p
    simp only [BoundedContinuousFunction.coe_sub, BoundedContinuousFunction.coe_smul,
      BoundedContinuousFunction.coe_neg, BoundedContinuousFunction.coe_mul, Pi.sub_apply,
      Pi.neg_apply, Pi.mul_apply, smul_eq_mul, rr_apply a ha ω hω, rr_apply a ha ω₀ h₀, gg_apply a ha ω₀ h₀]
    have key : rrf a ω p - rrf a ω₀ p - (ω - ω₀) * -(ggf a ω₀ p * rrf a ω₀ p)
        = (ω - ω₀) ^ 2 * ggf a ω₀ p ^ 2 * rrf a ω p := by
      have : rrf a ω p - rrf a ω₀ p = -((ω - ω₀) * ggf a ω₀ p * rrf a ω p) := e1
      have h3 : rrf a ω₀ p = rrf a ω p + (ω - ω₀) * ggf a ω₀ p * rrf a ω p := by linear_combination -this
      rw [h3]; ring
    rw [key, norm_mul, norm_mul, norm_pow, norm_pow]
    have h1 : ‖ggf a ω₀ p‖ ≤ ‖gg a ω₀‖ := by
      have := BoundedContinuousFunction.norm_coe_le_norm (gg a ω₀) p
      rwa [gg_apply a ha ω₀ h₀] at this
    have h2 : ‖rrf a ω p‖ ≤ Kc ω₀ + 1 := (norm_rrf_le a ha ω hω p).trans hKω.le
    calc ‖ω - ω₀‖ ^ 2 * ‖ggf a ω₀ p‖ ^ 2 * ‖rrf a ω p‖
        ≤ ‖ω - ω₀‖ ^ 2 * ‖gg a ω₀‖ ^ 2 * (Kc ω₀ + 1) := by gcongr
      _ = C * ‖ω - ω₀‖ ^ 2 := by rw [hC]; ring
  calc ‖rr a ω - rr a ω₀ - (ω - ω₀) • (-(gg a ω₀ * rr a ω₀))‖ ≤ C * ‖ω - ω₀‖ ^ 2 := hrem
    _ ≤ c * ‖ω - ω₀‖ := by
      have h5 : C * ‖ω - ω₀‖ ≤ c := by
        have := mul_le_mul_of_nonneg_left hbω.le hC0
        have h6 : C * (c / (C + 1)) ≤ c := by
          rw [mul_div_assoc', div_le_iff₀ (by positivity)]; nlinarith
        linarith
      calc C * ‖ω - ω₀‖ ^ 2 = (C * ‖ω - ω₀‖) * ‖ω - ω₀‖ := by ring
        _ ≤ c * ‖ω - ω₀‖ := mul_le_mul_of_nonneg_right h5 (norm_nonneg _)

end DSS.NKAlgebra
