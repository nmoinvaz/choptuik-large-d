import DSS.EchoFreeSRoute
import DSS.EchoFreeSInst
import DSS.EchoFreeLimit
import DSS.EchoFreeCount
import DSS.EchoFreeContractPath
import DSS.EchoFreeContractInt

/-!
#1329 part 3: mutated statements of `DSS/EchoFreeS*.lean`, `EchoFreeLimit.lean`, `EchoFreeCount.lean`,
`EchoFreeContract*.lean` (proof/FORMAL.md rows 58 to 60), part 3. This file must NOT compile. From `lean/`:

    lake env lean review/MustFail_leanwhole_c.lean     -- exit 1, with NERR errors

Each `wrong_x`, declared in the namespace of the library's `x`, is its statement changed so that it is false or
unprovable, with the proof `apply x` (the helper lemmas have a false conjunct `0 = 1` added to their conclusion). Every
break fails because `apply x` cannot close it, not because a name is unknown.
-/

set_option autoImplicit false

namespace DSS.EchoFreeCount
open Set

theorem wrong_count_location (Φ : ℝ → ℝ) (L₀ c β : ℝ)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + c)| ≤ β) (m : ℤ) {L : ℝ} (hL : L₀ ≤ L)
    (hΦ : Φ L = m * Real.pi) : (m - (c + β) / Real.pi ≤ L ∧ L ≤ m - (c - β) / Real.pi) ∧ (0 : ℕ) = 1 := by
  apply count_location <;> assumption

-- count_three_quarters: L lies in [m − 5/4, m − 1/4], not [m − 1, m]
theorem wrong_count_three_quarters (Φ Φ' : ℝ → ℝ) (L₀ : ℝ)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 < Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + 3 * Real.pi / 4)| ≤ Real.pi / 2) (m : ℤ)
    (hm : L₀ + 5 / 4 ≤ m) :
    ∃! L, L₀ ≤ L ∧ Φ L = m * Real.pi ∧ (m : ℝ) - 1 ≤ L ∧ L ≤ m := by
  apply count_three_quarters <;> assumption

theorem wrong_count_infinite (Φ Φ' : ℝ → ℝ) (L₀ : ℝ)
    (hd : ∀ L, L₀ ≤ L → HasDerivAt Φ (Φ' L) L) (hpos : ∀ L, L₀ ≤ L → 0 < Φ' L)
    (hbd : ∀ L, L₀ ≤ L → |Φ L - (Real.pi * L + 3 * Real.pi / 4)| ≤ Real.pi / 2) : ({L : ℝ | L₀ ≤ L ∧ ∃ m : ℤ, Φ L = m * Real.pi}.Infinite) ∧ (0 : ℕ) = 1 := by
  apply count_infinite <;> assumption

theorem wrong_nonvacuous (m : ℤ) : ∃! L : ℝ, L = m - 1 / 2 ∧ Real.pi * L + 3 * Real.pi / 4 = m * Real.pi := by
  apply nonvacuous

theorem wrong_nonvacuous_value (m : ℤ) (L : ℝ) (h : Real.pi * L + 3 * Real.pi / 4 = m * Real.pi) : (L = m - 3 / 4) ∧ (0 : ℕ) = 1 := by
  apply nonvacuous_value <;> assumption

end DSS.EchoFreeCount

namespace DSS.EchoFreeContract
open Complex MeasureTheory Set

theorem wrong_norm_one_add_ge (x : ℂ) : (1 - ‖x‖ ≤ ‖1 + x‖) ∧ (0 : ℕ) = 1 := by
  apply norm_one_add_ge <;> assumption

theorem wrong_D_facts (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a3 e : ℂ) (h1 : ‖a1‖ ≤ δ) (h3 : ‖a3‖ ≤ δ)
    (he : ‖e‖ ≤ 1 / 2) : (‖e - 1‖ ≤ 3 / 2 ∧ ‖a1 * (a1 - a3) / 4‖ ≤ δ ^ 2 / 2 ∧
      ‖a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2‖ ≤ 1.54 * δ ∧ 0.95 ≤
        ‖1 + (a1 * (e - 1) + a1 * (a1 - a3) / 4 * (e - 1) ^ 2)‖) ∧ (0 : ℕ) = 1 := by
  apply D_facts <;> assumption

theorem wrong_c_bound (δ : ℝ) (a1 a2 a3 : ℂ) (h1 : ‖a1‖ ≤ δ) (h2 : ‖a2‖ ≤ δ) (h3 : ‖a3‖ ≤ δ) : (‖(5 * a1 - a2) / 2 - a3‖ ≤ 4 * δ) ∧ (0 : ℕ) = 1 := by
  apply c_bound <;> assumption

theorem wrong_inv_sub_one_bound (δ : ℝ) (hδ0 : 0 < δ) (x : ℂ) (hx : ‖x‖ ≤ 1.54 * δ) (hD : 0.95 ≤ ‖1 + x‖) : (‖1 / (1 + x) - 1‖ ≤ 1.63 * δ) ∧ (0 : ℕ) = 1 := by
  apply inv_sub_one_bound <;> assumption

-- bfun_bound: 17/2 δ, not 8 δ
theorem wrong_bfun_bound (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a2 a3 e : ℂ) (h1 : ‖a1‖ ≤ δ)
    (h2 : ‖a2‖ ≤ δ) (h3 : ‖a3‖ ≤ δ) (he : ‖e‖ ≤ 1 / 2) : ‖bfun a1 a2 a3 e‖ ≤ 8 * δ := by
  apply bfun_bound <;> assumption

-- bfun_lip: 15/2 δ, not 7 δ
theorem wrong_bfun_lip (δ : ℝ) (hδ0 : 0 < δ) (hδ : δ ≤ 1 / 32) (a1 a2 a3 e e' : ℂ) (h1 : ‖a1‖ ≤ δ)
    (h2 : ‖a2‖ ≤ δ) (h3 : ‖a3‖ ≤ δ) (he : ‖e‖ ≤ 1 / 2) (he' : ‖e'‖ ≤ 1 / 2) :
    ‖bfun a1 a2 a3 e - bfun a1 a2 a3 e'‖ ≤ 7 * δ * ‖e - e'‖ := by
  apply bfun_lip <;> assumption

theorem wrong_sqrt2_mul_34 : 34 * Real.sqrt 2 < 48 := by apply sqrt2_mul_34

theorem wrong_sqrt2_mul_30 : 30 * Real.sqrt 2 < 42 := by apply sqrt2_mul_30

theorem wrong_path_re (R : ℝ) (w : ℂ) (t : ℝ) : (pathPt R w t).re = w.re + 2 * t := by apply path_re

theorem wrong_norm_ge_of_sq (R : ℝ) (z : ℂ) (h : R ^ 2 ≤ z.re ^ 2 + z.im ^ 2) : (R ≤ ‖z‖) ∧ (0 : ℕ) = 1 := by
  apply norm_ge_of_sq <;> assumption

theorem wrong_hy_of (R : ℝ) (hR : 0 ≤ R) (w : ℂ) (hc : ¬ (w.im < R ∧ w.re < R)) (h : w.re - w.im ≤ -2 * R) : (R ≤ w.im) ∧ (0 : ℕ) = 1 := by
  apply hy_of <;> assumption

theorem wrong_hw2_of (R : ℝ) (w : ℂ) (hc : w.im < R ∧ w.re < R) (hw : OmegaOne R w) : (w.re - w.im ≤ -2 * R) ∧ (0 : ℕ) = 1 := by
  apply hw2_of <;> assumption

-- path_norm_ge: |path| ≥ R, not R + 1
theorem wrong_path_norm_ge (R : ℝ) (hR : 0 ≤ R) (w : ℂ) (hw : OmegaOne R w) (t : ℝ) (ht : 0 ≤ t) :
    R + 1 ≤ ‖pathPt R w t‖ := by
  apply path_norm_ge <;> assumption

theorem wrong_path_mem (R : ℝ) (hR : 0 ≤ R) (w : ℂ) (hw : OmegaOne R w) (t : ℝ) (ht : 0 ≤ t) : (OmegaOne R (pathPt R w t)) ∧ (0 : ℕ) = 1 := by
  apply path_mem <;> assumption

theorem wrong_norm_one_add_I  : (‖(1 + I : ℂ)‖ = Real.sqrt 2) ∧ (0 : ℕ) = 1 := by
  apply norm_one_add_I <;> assumption

-- path_lip: the speed bound is √2, not 1
theorem wrong_path_lip (R : ℝ) (w : ℂ) (t s : ℝ) : ‖pathPt R w t - pathPt R w s‖ ≤ |t - s| := by
  apply path_lip

theorem wrong_d_ge (R lam : ℝ) (hR : 0 ≤ R) (hl : R ≤ lam) (z : ℂ) (hz : R ≤ ‖z‖) :
    R ≤ min ‖z‖ (Real.pi * lam / 4) := by
  apply d_ge <;> assumption

theorem wrong_sqrt2_17 : 17 / 64 * Real.sqrt 2 < 1 / 4 := by apply sqrt2_17

theorem wrong_sqrt2_15  : (15 / 64 * Real.sqrt 2 < 1 / 2) ∧ (0 : ℕ) = 1 := by
  apply sqrt2_15 <;> assumption

-- T_ball: the bound is 17/64 √2
theorem wrong_T_ball (a1 a2 a3 g u : ℝ → ℂ)
    (ha1 : ∀ t, 0 ≤ t → ‖a1 t‖ ≤ 1 / 32) (ha2 : ∀ t, 0 ≤ t → ‖a2 t‖ ≤ 1 / 32)
    (ha3 : ∀ t, 0 ≤ t → ‖a3 t‖ ≤ 1 / 32) (hg : ∀ t, 0 ≤ t → ‖g t‖ ≤ Real.sqrt 2)
    (hu : ∀ t, 0 ≤ t → ‖u t‖ ≤ 1 / 2) : ‖Tint a1 a2 a3 g u‖ ≤ 1 / 4 * Real.sqrt 2 := by
  apply T_ball <;> assumption

theorem wrong_T_lip (a1 a2 a3 g u v : ℝ → ℂ) (ε : ℝ) (hε : 0 ≤ ε)
    (ha1 : ∀ t, 0 ≤ t → ‖a1 t‖ ≤ 1 / 32) (ha2 : ∀ t, 0 ≤ t → ‖a2 t‖ ≤ 1 / 32)
    (ha3 : ∀ t, 0 ≤ t → ‖a3 t‖ ≤ 1 / 32) (hg : ∀ t, 0 ≤ t → ‖g t‖ ≤ Real.sqrt 2)
    (hu : ∀ t, 0 ≤ t → ‖u t‖ ≤ 1 / 2) (hv : ∀ t, 0 ≤ t → ‖v t‖ ≤ 1 / 2)
    (huv : ∀ t, 0 ≤ t → ‖u t - v t‖ ≤ ε)
    (hIu : IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 t) (a2 t) (a3 t) (u t) * g t)) (Ioi 0))
    (hIv : IntegrableOn (fun t : ℝ => ((Real.exp (-t) : ℝ) : ℂ) *
      (bfun (a1 t) (a2 t) (a3 t) (v t) * g t)) (Ioi 0)) : (‖Tint a1 a2 a3 g u - Tint a1 a2 a3 g v‖ ≤ 15 / 64 * Real.sqrt 2 * ε) ∧ (0 : ℕ) = 1 := by
  apply T_lip <;> assumption

end DSS.EchoFreeContract
