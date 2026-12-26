import DSS.NKHypParity
import Mathlib.Analysis.Complex.Liouville
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.DiffContOnCl

/-!
# `hcurv` from the numbers at the nodes (`nk_point.py:360` `curvature`; #1329, leancurv, row 102)

`box_certificate` asks for a second-derivative bound `‖X′(e) (F′(x) − F′(x₀))‖ ≤ C ‖x − x₀‖` on the ball of radius `r` about the center at every real `e`. The program gets `C`
from Cauchy's estimate: `F = lin − (K, 0)`, `K(y) = A_ω(G(y))`; `X′K` is bounded by `M = XA k G` on the ball of radius `r₂` (`k = 1/(1 − r₂/w₀)`, `G` from `grow` at the reach `r₂`),
and Cauchy in `t` and in `s` on circles of radius `ρ₁ = (r₂ − r)/2` gives `‖X′(K′(x) − K′(x₀))‖ ≤ M/ρ₁² ‖x − x₀‖`, `C = 4M/(r₂ − r)²`.

* `second_diff_cauchy`: the estimate for any differentiable `f` on a normed space, bounded by `M` on the closed ball of radius `r₂`: `‖Df(x) k − Df(x₀) k‖ ≤ M/ρ₁² ‖x − x₀‖ ‖k‖`
  for `‖x − x₀‖ ≤ r`. Only the differentiability of `f` along complex lines is used (Cauchy for `t ↦ f(x + t k)` and `s ↦ f(x₀ + s u + t k)`, then the mean value inequality in `s`):
  no theorem "complex differentiable implies analytic" in a Banach space is needed.
* `hXA_odd_c`: `‖X̂ P (A_e(ω′) f, 0)‖ ≤ XA/(1 − s) ‖f‖` for a complex `ω′` within `s|ω|` of the real `ω`.
* `hcurv_of_nodes`: `hcurv` from the numbers at the nodes, the column sums `hXAcol`, a free radius `r₂` with `r < r₂ < R′`, `r₂ < wlow`, and the arithmetic
  `4 XA k Gn/(r₂ − r)² ≤ C` (`Gn = n.fld.Gn` bounds `G` over the whole reach of the nodes, `R′` ball included, so it is at least the program's `G` at the reach `r₂`).
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 1600000

namespace DSS.NKHypCurv

open Metric Set

variable {V W : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [NormedAddCommGroup W] [NormedSpace ℂ W]

theorem unit_smul {u : V} {a : ℝ} (ha : 0 < a) (hu : ‖u‖ = a) : ‖((a : ℂ)⁻¹) • u‖ = 1 := by
  rw [norm_smul, norm_inv, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ha, hu]
  exact inv_mul_cancel₀ ha.ne'

/-- **Cauchy's estimate for the difference of two derivatives**: if `f` is differentiable on the closed ball of radius `r₂` about `x₀` and bounded by `M` there,
then `‖Df(x) k − Df(x₀) k‖ ≤ M/ρ₁² ‖x − x₀‖ ‖k‖` for `‖x − x₀‖ ≤ r`, with `ρ₁ = (r₂ − r)/2` (Cauchy in `t` and in `s` on circles of radius `ρ₁` for `f(x₀ + s u + t k)`). -/
theorem second_diff_cauchy {f : V → W} {x₀ x : V} {r r₂ M : ℝ} (hr : r < r₂) (hdiff : ∀ y, ‖y - x₀‖ ≤ r₂ → DifferentiableAt ℂ f y)
    (hM : ∀ y, ‖y - x₀‖ ≤ r₂ → ‖f y‖ ≤ M) (hx : ‖x - x₀‖ ≤ r) (k : V) :
    ‖fderiv ℂ f x k - fderiv ℂ f x₀ k‖ ≤ M / ((r₂ - r) / 2) ^ 2 * ‖x - x₀‖ * ‖k‖ := by
  set ρ₁ := (r₂ - r) / 2 with hρ₁
  have hρ : 0 < ρ₁ := by rw [hρ₁]; linarith
  have hr0 : 0 ≤ r := (norm_nonneg _).trans hx
  rcases eq_or_ne k 0 with hk0 | hk0
  · simp [hk0]
  rcases eq_or_ne x x₀ with hxx | hxx
  · simp [hxx]
  have ha : 0 < ‖x - x₀‖ := norm_pos_iff.2 (sub_ne_zero.2 hxx)
  have hkn : 0 < ‖k‖ := norm_pos_iff.2 hk0
  set a := ‖x - x₀‖ with hadef
  set uh : V := ((a : ℂ)⁻¹) • (x - x₀) with huh
  set kh : V := ((‖k‖ : ℂ)⁻¹) • k with hkh
  have huh1 : ‖uh‖ = 1 := unit_smul ha rfl
  have hkh1 : ‖kh‖ = 1 := unit_smul hkn rfl
  have hxuh : x = x₀ + (a : ℂ) • uh := by
    rw [huh, smul_smul, mul_inv_cancel₀ (by exact_mod_cast ha.ne'), one_smul]; abel
  have hkk : k = (‖k‖ : ℂ) • kh := by
    rw [hkh, smul_smul, mul_inv_cancel₀ (by exact_mod_cast hkn.ne'), one_smul]
  have hnorm : ∀ s t : ℂ, ‖x₀ + s • uh + t • kh - x₀‖ ≤ ‖s‖ + ‖t‖ := fun s t => by
    have : x₀ + s • uh + t • kh - x₀ = s • uh + t • kh := by abel
    rw [this]
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · rw [norm_smul, huh1, mul_one]
    · rw [norm_smul, hkh1, mul_one]
  have hP : ∀ (t : ℂ) (z : ℂ), DifferentiableAt ℂ (fun s : ℂ => x₀ + s • uh + t • kh) z := fun t z => by fun_prop
  -- Cauchy in s, for ‖t‖ = ρ₁
  have hs_diff : ∀ t : ℂ, ‖t‖ ≤ ρ₁ → ∀ s : ℂ, ‖s‖ ≤ r + ρ₁ → DifferentiableAt ℂ (fun s : ℂ => f (x₀ + s • uh + t • kh)) s := by
    intro t ht s hs
    refine DifferentiableAt.comp s (hdiff _ ?_) (hP t s)
    refine (hnorm s t).trans ?_
    rw [hρ₁] at ht hs; linarith
  have hs_deriv : ∀ t : ℂ, ‖t‖ = ρ₁ → ∀ s₀ : ℂ, ‖s₀‖ ≤ r → ‖deriv (fun s : ℂ => f (x₀ + s • uh + t • kh)) s₀‖ ≤ M / ρ₁ := by
    intro t ht s₀ hs₀
    refine Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hρ ?_ ?_
    · refine DifferentiableOn.diffContOnCl ?_
      rw [closure_ball _ hρ.ne']
      intro z hz
      refine (hs_diff t ht.le z ?_).differentiableWithinAt
      have : ‖z‖ ≤ ‖s₀‖ + ρ₁ := by
        have := mem_closedBall_iff_norm.1 hz  -- ‖z - s₀‖ ≤ ρ₁
        calc ‖z‖ = ‖(z - s₀) + s₀‖ := by ring_nf
          _ ≤ ‖z - s₀‖ + ‖s₀‖ := norm_add_le _ _
          _ ≤ ρ₁ + ‖s₀‖ := by linarith
          _ = ‖s₀‖ + ρ₁ := by ring
      linarith
    · intro z hz
      refine hM _ ((hnorm z t).trans ?_)
      have : ‖z‖ ≤ ‖s₀‖ + ρ₁ := by
        have := mem_sphere_iff_norm.1 hz
        calc ‖z‖ = ‖(z - s₀) + s₀‖ := by ring_nf
          _ ≤ ‖z - s₀‖ + ‖s₀‖ := norm_add_le _ _
          _ ≤ ρ₁ + ‖s₀‖ := by linarith
          _ = ‖s₀‖ + ρ₁ := by ring
      rw [ht]; rw [hρ₁] at this ⊢; linarith
  -- the mean value step
  have hs_mv : ∀ t : ℂ, ‖t‖ = ρ₁ → ‖f (x + t • kh) - f (x₀ + t • kh)‖ ≤ M / ρ₁ * a := by
    intro t ht
    have h := (convex_closedBall (0 : ℂ) r).norm_image_sub_le_of_norm_deriv_le (f := fun s : ℂ => f (x₀ + s • uh + t • kh)) (C := M / ρ₁)
      (fun s hs => hs_diff t ht.le s (by have := mem_closedBall_zero_iff.1 hs; linarith))
      (fun s hs => hs_deriv t ht s (mem_closedBall_zero_iff.1 hs)) (x := 0) (y := (a : ℂ)) (by simp [hr0])
      (by simp [Complex.norm_real, abs_of_pos ha]; exact hx)
    simp only [zero_smul, add_zero, sub_zero, Complex.norm_real, Real.norm_eq_abs, abs_of_pos ha] at h
    rw [← hxuh] at h
    exact h
  -- Cauchy in t
  set g : ℂ → W := fun t => f (x + t • kh) - f (x₀ + t • kh) with hg
  have hxd : ∀ y : V, ‖y - x₀‖ ≤ r₂ → DifferentiableAt ℂ f y := hdiff
  have hdt : ∀ (y : V), ‖y - x₀‖ + ρ₁ ≤ r₂ → ∀ t : ℂ, ‖t‖ ≤ ρ₁ → DifferentiableAt ℂ (fun t : ℂ => f (y + t • kh)) t := by
    intro y hy t ht
    refine DifferentiableAt.comp t (hdiff _ ?_) (by fun_prop : DifferentiableAt ℂ (fun t : ℂ => y + t • kh) t)
    have : y + t • kh - x₀ = (y - x₀) + t • kh := by abel
    rw [this]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, hkh1, mul_one]; linarith
  have hg_diff : ∀ t : ℂ, ‖t‖ ≤ ρ₁ → DifferentiableAt ℂ g t := fun t ht => by
    refine (hdt x ?_ t ht).sub (hdt x₀ ?_ t ht)
    · rw [hρ₁]; rw [hρ₁] at *; linarith
    · simp; rw [hρ₁]; linarith
  have hg_deriv : ‖deriv g 0‖ ≤ (M / ρ₁ * a) / ρ₁ := by
    refine Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hρ ?_ ?_
    · refine DifferentiableOn.diffContOnCl ?_
      rw [closure_ball _ hρ.ne']
      intro t ht
      exact (hg_diff t (by simpa using mem_closedBall_zero_iff.1 ht)).differentiableWithinAt
    · intro t ht
      exact hs_mv t (by simpa using mem_sphere_zero_iff_norm.1 ht)
  have hD1 : HasDerivAt (fun t : ℂ => f (x + t • kh)) (fderiv ℂ f x kh) 0 := by
    have h1 : HasFDerivAt f (fderiv ℂ f x) (x + (0 : ℂ) • kh) := by
      simp only [zero_smul, add_zero]; exact (hdiff x (by rw [hρ₁] at *; linarith)).hasFDerivAt
    have h2 : HasDerivAt (fun t : ℂ => x + t • kh) kh 0 := by
      simpa using ((hasDerivAt_id (0 : ℂ)).smul_const kh).const_add x
    have := h1.comp_hasDerivAt (0 : ℂ) h2
    exact this
  have hD0 : HasDerivAt (fun t : ℂ => f (x₀ + t • kh)) (fderiv ℂ f x₀ kh) 0 := by
    have h1 : HasFDerivAt f (fderiv ℂ f x₀) (x₀ + (0 : ℂ) • kh) := by
      simp only [zero_smul, add_zero]; exact (hdiff x₀ (by simp; rw [hρ₁] at *; linarith)).hasFDerivAt
    have h2 : HasDerivAt (fun t : ℂ => x₀ + t • kh) kh 0 := by
      simpa using ((hasDerivAt_id (0 : ℂ)).smul_const kh).const_add x₀
    have := h1.comp_hasDerivAt (0 : ℂ) h2
    exact this
  have hdg : deriv g 0 = fderiv ℂ f x kh - fderiv ℂ f x₀ kh := (hD1.sub hD0).deriv
  rw [hdg] at hg_deriv
  have hfin : ‖fderiv ℂ f x k - fderiv ℂ f x₀ k‖ = ‖k‖ * ‖fderiv ℂ f x kh - fderiv ℂ f x₀ kh‖ := by
    have e1 : fderiv ℂ f x k = (‖k‖ : ℂ) • fderiv ℂ f x kh := by rw [← map_smul, ← hkk]
    have e2 : fderiv ℂ f x₀ k = (‖k‖ : ℂ) • fderiv ℂ f x₀ kh := by rw [← map_smul, ← hkk]
    rw [e1, e2, ← smul_sub, norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hkn]
  rw [hfin]
  calc ‖k‖ * ‖fderiv ℂ f x kh - fderiv ℂ f x₀ kh‖ ≤ ‖k‖ * ((M / ρ₁ * a) / ρ₁) := mul_le_mul_of_nonneg_left hg_deriv hkn.le
    _ = M / ρ₁ ^ 2 * a * ‖k‖ := by field_simp


section Odd

open DSS.NKWideBound DSS.NKBindBox DSS.NKWideContr DSS.NKColumnProg DSS.NKContrNumbers DSS.NKBindForm DSS.NKWideOm DSS.NKLipT DSS.NKComplexCol DSS.NKCenterData DSS.NKConcrete DSS.NKColumnBound DSS.NKBoxLocal DSS.NKBoxCover DSS.NKCenters DSS.NKCheb DSS.NKReal DSS.NKBoxArith DSS.NKBindCol DSS.NKBindNums DSS.NKAlgebra DSS.NKWide DSS.NKWideColumn DSS.NKWideTau DSS.NKWideB DSS.NKWideDelta DSS.NKComplexE DSS.NKFieldWF DSS.NKBindNorm DSS.NKHypGrow DSS.NKHypParity DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKCertificate DSS.NKFinalReal DSS.NKFinalSmooth DSS.NKBindOne DSS.NKNodes DSS.NKWideTau5 DSS.NKBindContr DSS.NKBindRes Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`|a_p(e, ω′)| ≤ |a_p(e, ω)|/(1 − s)`** for a complex `ω′` within `s|ω|` of the real `ω` (`norm_a_cell` with `de = 0`, complex `ω′`). -/
theorem norm_a_near_c {e : ℝ} {ω : ℝ} {ω' : ℂ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) (hω : ‖ω' - (ω : ℂ)‖ ≤ s * |ω|) (j : ℕ) (μ : ℤ) :
    ‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * μ * ω')‖ ≤
      1 / (1 - s) * ‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * μ * (ω : ℂ))‖ := by
  have hs1 : 0 < 1 - s := by linarith
  have hj : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
  set D := (2 * j + 1 : ℂ) + Complex.I * μ * ω' with hD
  set D₀ := (2 * j + 1 : ℂ) + Complex.I * μ * (ω : ℂ) with hD₀
  have hD0n : 2 * (j : ℝ) + 1 ≤ ‖D₀‖ := by
    have := Complex.abs_re_le_norm D₀
    have hre : D₀.re = 2 * (j : ℝ) + 1 := by simp [hD₀]
    rw [hre, abs_of_pos hj] at this; exact this
  have h1 : ‖D - D₀‖ ≤ s * ‖D₀‖ := by
    have : D - D₀ = Complex.I * (μ : ℂ) * (ω' - (ω : ℂ)) := by rw [hD, hD₀]; ring
    rw [this, norm_mul, norm_mul, Complex.norm_I, one_mul, Complex.norm_intCast]
    calc |(μ : ℝ)| * ‖ω' - (ω : ℂ)‖ ≤ |(μ : ℝ)| * (s * |ω|) := mul_le_mul_of_nonneg_left hω (abs_nonneg _)
      _ = s * (|(μ : ℝ)| * |ω|) := by ring
      _ ≤ s * ‖D₀‖ := by
        have h5 := DSS.NKAlgebra.norm_den_ge (2 * (j : ℝ) + 1) μ ω
        have h6 : (((2 * (j : ℝ) + 1 : ℝ)) : ℂ) = 2 * (j : ℂ) + 1 := by push_cast; ring
        rw [h6] at h5
        exact mul_le_mul_of_nonneg_left h5 hs0
  have h3 : (1 - s) * ‖D₀‖ ≤ ‖D‖ := by
    have := norm_sub_norm_le D₀ D
    rw [norm_sub_rev] at this
    linarith
  have hD0pos : 0 < ‖D₀‖ := lt_of_lt_of_le hj hD0n
  rw [norm_div, norm_div]
  by_cases hDz : ‖D‖ = 0
  · rw [hDz, div_zero]; positivity
  have hDpos : 0 < ‖D‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hDz)
  rw [div_le_iff₀ hDpos]
  have hk : 1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * j + 1))‖ / ‖D₀‖) * ‖D‖ ≥
      1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * j + 1))‖ / ‖D₀‖) * ((1 - s) * ‖D₀‖) :=
    mul_le_mul_of_nonneg_left h3 (by positivity)
  have hk2 : 1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * j + 1))‖ / ‖D₀‖) * ((1 - s) * ‖D₀‖) = ‖(1 + (e : ℂ) * (2 * j + 1))‖ := by field_simp
  linarith

/-- **`hXA` on the odd part for a complex `ω′` near the real `ω`**: `‖X̂ P (A_e(ω′) f, 0)‖ ≤ XA/(1 − s) ‖f‖` (the program's `XA · k`, `k = 1/(1 − r₂/w₀)`). -/
theorem hXA_odd_c {K : ℕ} (hK : 0 < K) {T : Finset Co} (hT : ∀ i ∈ T, OddCo i) (M : ℕ → Co → Co → ℂ) (w : ℂ) {e : ℝ} (he : 0 ≤ e)
    {ω : ℝ} (hω : ω ≠ 0) {ω' : ℂ} {s : ℝ} (hs0 : 0 ≤ s) (hs : s < 1) (hω' : ‖ω' - (ω : ℂ)‖ ≤ s * |ω|) {wlow XA : ℝ} (hw : 0 < wlow)
    (hwω : wlow ≤ |ω|) (hAf : 1 / Real.sqrt (1 + wlow ^ 2) + e ≤ XA)
    (hin : ∀ p : Idx, some p ∈ T → ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
      ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ ≤ XA) (f : S ρ) :
    ‖XhP K T M w ((thetaX ρ).symm (Aop ρ 0 e ω' f, 0))‖ ≤ 1 / (1 - s) * XA * ‖f‖ := by
  have hXA0 : 0 ≤ XA := le_trans (by positivity) hAf
  have hs1 : 0 < 1 - s := by linarith
  have hk0 : 0 ≤ 1 / (1 - s) := by positivity
  have hre : ω'.re ≠ 0 := by
    have := abs_re_ge_near hω'
    have h2 : 0 < (1 - s) * |ω| := mul_pos hs1 (abs_pos.2 hω)
    intro h0; rw [h0, abs_zero] at this; linarith
  unfold XhP
  simp only [ContinuousLinearMap.comp_apply, Ppi_symm]
  have hD := XhPoly_diag_le hK hT M w ((Podd ρ).comp (Aop ρ 0 e ω'))
    (fun p => ((1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * ω')) * ((1 - (-1 : ℂ) ^ p.2) / 2))
    (fun f p => ?_) (XD := 1 / (1 - s) * XA) (fun p _ => ?_) (fun p hp => ?_) (mul_nonneg hk0 hXA0) f
  · exact hD
  · rw [ContinuousLinearMap.comp_apply, coef_Podd]
    have := coef_Aop (ρ := ρ) 0 e ω' hre f p.1 p.2
    rw [this]; ring
  · rcases Int.even_or_odd p.2 with h | h
    · rw [q_even h]; simpa using mul_nonneg hk0 hXA0
    · rw [q_odd (Int.not_even_iff_odd.2 h), mul_one]
      calc _ ≤ 1 / (1 - s) * ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ := norm_a_near_c hs0 hs hω' p.1 p.2
        _ ≤ 1 / (1 - s) * XA := mul_le_mul_of_nonneg_left ((norm_a_le_odd he hw hwω p.1 (Int.not_even_iff_odd.2 h)).trans hAf) hk0
  · have hodd : ¬ Even p.2 := hT _ hp
    rw [q_odd hodd, mul_one]
    calc _ ≤ 1 / (1 - s) * ‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖ :=
          mul_le_mul_of_nonneg_right (norm_a_near_c hs0 hs hω' p.1 p.2) (Finset.sum_nonneg fun _ _ => norm_nonneg _)
      _ = 1 / (1 - s) * (‖(1 + (e : ℂ) * (2 * p.1 + 1)) / ((2 * p.1 + 1 : ℂ) + Complex.I * p.2 * (ω : ℂ))‖ *
          ∑ i ∈ T, ‖∑ k ∈ Finset.range K, (Polynomial.Chebyshev.T ℂ (k : ℤ)).eval w * M k i (some p)‖) := by ring
      _ ≤ 1 / (1 - s) * XA := mul_le_mul_of_nonneg_left (hin p hp) hk0

end Odd

end DSS.NKHypCurv
