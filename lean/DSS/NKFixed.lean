import Mathlib.Analysis.Calculus.FDeriv.Prod
import Mathlib.Analysis.Calculus.FDeriv.Comp
import Mathlib.Analysis.Calculus.FDeriv.Add
import Mathlib.Analysis.Calculus.FDeriv.Equiv
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Normed.Operator.NormedSpace
import Mathlib.Analysis.Normed.Ring.Units
import Mathlib.Analysis.Asymptotics.Lemmas
import Mathlib.Analysis.Complex.Basic

/-!
# A fixed point that depends differentiably on a parameter (proof/A_all.md §6, "The derivative of F"; row 62; #1329)

`Φ : E × P → E` is differentiable at `(E₀, x₀)` with `Φ(E₀, x₀) = E₀`, and for `y` near `x₀` the map `Φ(·, y)` is a
`q`-contraction (`q < 1`) of a closed ball about `E₀` into itself, with fixed point `Ef y` in the ball. Then `Ef` is
differentiable at `x₀`, and its derivative `L` solves `L h = Φ_E (L h) + Φ_P h`, that is `L = (1 − Φ_E)⁻¹ Φ_P`: the
equation `d = H(Y₁ h + Z₁ δZ + R₁ d)` of the note.

The proof is the usual one: `‖Ef y − E₀‖ ≤ ‖Φ(E₀, y) − Φ(E₀, x₀)‖/(1 − q) = O(‖y − x₀‖)`, so the remainder of the
differentiability of `Φ` along `y ↦ (Ef y, y)` is `o(‖y − x₀‖)`, and `(1 − Φ_E)` is invertible (`‖Φ_E‖ ≤ q`).
-/

namespace DSS.NKFixed

open Filter Topology Metric Asymptotics

variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℂ P]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]

theorem hasFDerivAt_fixedPoint {Φ : E × P → E} {D : E × P →L[ℂ] E} {E₀ : E} {x₀ : P} {Ef : P → E} {q : NNReal}
    {ε : ℝ} (hΦ : HasFDerivAt Φ D (E₀, x₀)) (hq : (q : ℝ) < 1) (hε : 0 < ε) (hx₀ : Ef x₀ = E₀)
    (hfix : ∀ᶠ y in 𝓝 x₀, Ef y = Φ (Ef y, y))
    (hlip : ∀ᶠ y in 𝓝 x₀, LipschitzOnWith q (fun e => Φ (e, y)) (closedBall E₀ ε))
    (hin : ∀ᶠ y in 𝓝 x₀, Ef y ∈ closedBall E₀ ε) :
    ∃ L : P →L[ℂ] E, HasFDerivAt Ef L x₀ ∧
      ∀ h, L h - D (L h, 0) = D (0, h) := by
  set A : E →L[ℂ] E := D.comp (ContinuousLinearMap.inl ℂ E P) with hA
  set B : P →L[ℂ] E := D.comp (ContinuousLinearMap.inr ℂ E P) with hB
  have hΦ₀ : Φ (E₀, x₀) = E₀ := by rw [← hx₀]; exact (hfix.self_of_nhds).symm
  -- the partial derivative in `E` is a contraction
  have hAE : HasFDerivAt (fun e => Φ (e, x₀)) A E₀ := by
    have h1 : HasFDerivAt (fun e : E => (e, x₀)) (ContinuousLinearMap.inl ℂ E P) E₀ :=
      (hasFDerivAt_id E₀).prodMk (hasFDerivAt_const x₀ E₀)
    exact HasFDerivAt.comp (g := Φ) E₀ hΦ h1
  have hAq : ‖A‖ ≤ q := by
    have hl := hlip.self_of_nhds
    exact hAE.le_of_lipschitzOn (closedBall_mem_nhds E₀ hε) hl
  have hA1 : ‖A‖ < 1 := lt_of_le_of_lt hAq hq
  set u : (E →L[ℂ] E)ˣ := Units.oneSub A hA1 with hu
  have hu1 : (u : E →L[ℂ] E) = 1 - A := Units.val_oneSub A hA1
  set L : P →L[ℂ] E := ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E).comp B with hL
  have hLeq : ∀ h, L h - A (L h) = B h := by
    intro h
    have h1 := congrArg (fun T : E →L[ℂ] E => T (B h)) (u.mul_inv)
    rw [hu1] at h1
    simpa [hL, sub_eq_add_neg] using h1
  have hDsplit : ∀ a b, D (a, b) = A a + B b := by
    intro a b
    have : (a, b) = (a, (0 : P)) + ((0 : E), b) := by simp
    rw [this, map_add]; simp [hA, hB]
  refine ⟨L, ?_, fun h => ?_⟩
  swap
  · rw [show D (L h, 0) = A (L h) by simp [hA], show D (0, h) = B h by simp [hB]]; exact hLeq h
  rw [hasFDerivAt_iff_isLittleO_nhds_zero]
  have hnear : Tendsto (fun h : P => x₀ + h) (𝓝 0) (𝓝 x₀) := by
    simpa using (tendsto_const_nhds (x := x₀)).add (tendsto_id : Tendsto (fun h : P => h) (𝓝 0) (𝓝 0))
  have h1 := hnear.eventually hfix
  have h2 := hnear.eventually hlip
  have h3 := hnear.eventually hin
  -- the bound ‖Ef(x₀+h) − E₀‖ = O(‖h‖)
  have hΦy : HasFDerivAt (fun y => Φ (E₀, y)) B x₀ := by
    have h1' : HasFDerivAt (fun y : P => (E₀, y)) (ContinuousLinearMap.inr ℂ E P) x₀ :=
      (hasFDerivAt_const E₀ x₀).prodMk (hasFDerivAt_id x₀)
    exact HasFDerivAt.comp (g := Φ) x₀ (by simpa using hΦ) h1'
  have hΦy' := (hasFDerivAt_iff_isLittleO_nhds_zero.1 hΦy)
  have h4 : ∀ᶠ h in 𝓝 (0 : P), ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀) - B h‖ ≤ 1 * ‖h‖ := hΦy'.def one_pos
  have h5 : ∀ᶠ h in 𝓝 (0 : P), ‖Ef (x₀ + h) - E₀‖ ≤ ((‖B‖ + 1) / (1 - q)) * ‖h‖ := by
    filter_upwards [h1, h2, h3, h4] with h hf hl hi hb
    have hq0 : 0 < 1 - (q : ℝ) := by linarith
    have hE0 : E₀ ∈ closedBall E₀ ε := mem_closedBall_self hε.le
    have := hl.dist_le_mul (Ef (x₀ + h)) hi E₀ hE0
    rw [dist_eq_norm, dist_eq_norm] at this
    have e1 : Ef (x₀ + h) - E₀ = (Φ (Ef (x₀ + h), x₀ + h) - Φ (E₀, x₀ + h)) + (Φ (E₀, x₀ + h) - Φ (E₀, x₀)) := by
      rw [sub_add_sub_cancel, ← hf, hΦ₀]
    have e2 : ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀)‖ ≤ (‖B‖ + 1) * ‖h‖ := by
      have : Φ (E₀, x₀ + h) - Φ (E₀, x₀) = (Φ (E₀, x₀ + h) - Φ (E₀, x₀) - B h) + B h := by abel
      rw [this]
      calc _ ≤ ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀) - B h‖ + ‖B h‖ := norm_add_le _ _
        _ ≤ 1 * ‖h‖ + ‖B‖ * ‖h‖ := add_le_add hb (B.le_opNorm h)
        _ = _ := by ring
    have e3 : ‖Ef (x₀ + h) - E₀‖ ≤ q * ‖Ef (x₀ + h) - E₀‖ + (‖B‖ + 1) * ‖h‖ := by
      calc ‖Ef (x₀ + h) - E₀‖ ≤ ‖Φ (Ef (x₀ + h), x₀ + h) - Φ (E₀, x₀ + h)‖ + ‖Φ (E₀, x₀ + h) - Φ (E₀, x₀)‖ := by
            rw [e1]; exact norm_add_le _ _
        _ ≤ q * ‖Ef (x₀ + h) - E₀‖ + (‖B‖ + 1) * ‖h‖ := add_le_add (by simpa using this) e2
    rw [div_mul_eq_mul_div, le_div_iff₀ hq0]
    nlinarith
  have hKB : Tendsto (fun h : P => ((‖B‖ + 1) / (1 - q)) * ‖h‖) (𝓝 0) (𝓝 0) := by
    simpa using (continuous_norm.tendsto (0 : P)).const_mul ((‖B‖ + 1) / (1 - q))
  have hΔ : Tendsto (fun h : P => Ef (x₀ + h) - E₀) (𝓝 0) (𝓝 0) :=
    squeeze_zero_norm' (h5.mono fun h hh => hh) hKB
  have hk : Tendsto (fun h : P => (Ef (x₀ + h) - E₀, h)) (𝓝 0) (𝓝 0) := by
    rw [← Prod.mk_zero_zero]
    exact hΔ.prodMk_nhds (tendsto_id : Tendsto (fun h : P => h) (𝓝 0) (𝓝 0))
  have hΦ' := hasFDerivAt_iff_isLittleO_nhds_zero.1 hΦ
  have hbig : (fun h : P => (Ef (x₀ + h) - E₀, h)) =O[𝓝 0] fun h => h := by
    refine IsBigO.of_bound ((‖B‖ + 1) / (1 - q) + 1) (h5.mono fun h hh => ?_)
    rw [Prod.norm_def]
    refine max_le ?_ ?_ <;> nlinarith [norm_nonneg h, div_nonneg (add_nonneg (norm_nonneg B) zero_le_one)
      (sub_nonneg.2 hq.le)]
  have hr := (hΦ'.comp_tendsto hk).trans_isBigO hbig
  have hre : ∀ᶠ h in 𝓝 (0 : P), Ef (x₀ + h) - Ef x₀ - L h =
      ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E)
        ((Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h))) := by
    filter_upwards [h1] with h hf
    have hz : (E₀, x₀) + (Ef (x₀ + h) - E₀, h) = (Ef (x₀ + h), x₀ + h) := by
      ext <;> simp
    have hr : Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h) =
        (Ef (x₀ + h) - E₀) - A (Ef (x₀ + h) - E₀) - B h := by
      rw [hz, ← hf, hΦ₀, hDsplit]; abel
    rw [hr, hx₀]
    have h6 := hLeq h
    have h7 : (E →L[ℂ] E) = (E →L[ℂ] E) := rfl
    have h8 : ((u : E →L[ℂ] E)) (Ef (x₀ + h) - E₀ - L h) = (Ef (x₀ + h) - E₀) - A (Ef (x₀ + h) - E₀) - B h := by
      rw [hu1]; simp only [sub_apply, one_apply_eq_self, map_sub]
      rw [← h6]; abel
    rw [← h8]
    have h9 : ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E) ((u : E →L[ℂ] E) (Ef (x₀ + h) - E₀ - L h)) =
        Ef (x₀ + h) - E₀ - L h := by
      have h10 : (((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E) * (u : E →L[ℂ] E)) (Ef (x₀ + h) - E₀ - L h) =
          Ef (x₀ + h) - E₀ - L h := by rw [u.inv_mul]; rfl
      exact h10
    exact h9.symm
  have hbo : (fun h : P => ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E)
      (Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h))) =O[𝓝 0]
      fun h => Φ ((E₀, x₀) + (Ef (x₀ + h) - E₀, h)) - Φ (E₀, x₀) - D (Ef (x₀ + h) - E₀, h) :=
    IsBigO.of_bound ‖((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E)‖
      (Eventually.of_forall fun h => ((u⁻¹ : (E →L[ℂ] E)ˣ) : E →L[ℂ] E).le_opNorm _)
  exact (hbo.trans_isLittleO hr).congr' (hre.mono fun h hh => hh.symm) EventuallyEq.rfl

end DSS.NKFixed
