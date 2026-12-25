import DSS.NKMult
import Mathlib.Analysis.Calculus.FDeriv.CompCLM
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.SpecialFunctions.Exponential

/-!
# The map `F` of proof/A_all.md §2, §3 and §6 (proof/FORMAL.md row 62; #1329)

Fix `ρ > 0`. `Sp ρ k` is the algebra of §2 with the weight `ρ^j (1+|μ|)^k`, `Sp ρ 0` the space of the note.

**Operators** (the monomial operators of `NKOps.lean`):

* `integ`: `∫₀^u`, `u^j e^{iμθ} ↦ u^{j+1}/(j+1) e^{iμθ}`, `‖integ‖ ≤ ρ`;
* `shiftDown`: `u^j ↦ u^{j−1}` and `u⁰ ↦ 0`, `‖shiftDown‖ ≤ 1/ρ`;
* `Aop e ω`: the coefficient `(j, μ)` times `(1 + e(2j+1))/(2j+1+iμω)`; `e = 0` is `A(ω)` of §2;
* `Bop ω = shiftDown ∘ (2j/(2j+iμω))`: `u^{j+1}e^{iμθ} ↦ 2(j+1)/(2j+2+iμω) u^j e^{iμθ}`, `u⁰ ↦ 0`;
* `Hop e`: the power `j` times `1/(1 + e₁(2j+2))`, `e₁ = e/(1−e)`.

For real `ω` (and `0 ≤ e`): `‖Aop e ω‖ ≤ 1 + e`, `‖Bop ω‖ ≤ 1/ρ`, `‖Hop e‖ ≤ 1`. For complex `ω` with `Re ω ≠ 0` they are
bounded with the constant `Kc ω` of `NKMult.lean`, and differentiable in the operator norm (`hasDerivAt_Aop`,
`hasDerivAt_Bop`). `Aop` and `Bop` are `0` when `Re ω = 0` (a junk value outside the domain of the note).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex Filter Topology Asymptotics

section Ops

variable (ρ : ℝ) (k : ℕ) [Fact (0 < ρ)]

/-- The space of §2 with the weight `ρ^j (1+|μ|)^k` (`k = 0`: the note's space). -/
abbrev Sp : Type := Alg (wt ρ k)

theorem wt_succ (j : ℕ) (μ : ℤ) : wt ρ k (j + 1, μ) = ρ * wt ρ k (j, μ) := by
  simp only [wt_apply, pow_succ]; ring

theorem wt_pred (j : ℕ) (μ : ℤ) : wt ρ k (j, μ) = ρ * wt ρ k (j - 1, μ) ∨ j = 0 := by
  rcases j with _ | j
  · right; rfl
  · left; simp [wt_succ]

/-- The coefficient of `∫`. -/
noncomputable def tI : Idx → ℂ := fun p => 1 / ((p.1 : ℂ) + 1)

/-- The coefficient of `shiftDown`. -/
noncomputable def tS : Idx → ℂ := fun p => if p.1 = 0 then 0 else 1

theorem tI_bound : ∀ p, ‖tI p‖ * wt ρ k ((fun p : Idx => (p.1 + 1, p.2)) p) ≤ ρ * wt ρ k p := fun p => by
  have hρ := Fact.out (p := 0 < ρ)
  have hp := Weight.pos (w := wt ρ k) p
  have h1 : ‖tI p‖ ≤ 1 := by
    have : ((p.1 : ℝ) + 1) ≥ 1 := by linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    unfold tI
    rw [norm_div, norm_one, one_div]
    have e : ‖(p.1 : ℂ) + 1‖ = (p.1 : ℝ) + 1 := by
      have : ((p.1 : ℂ) + 1) = (((p.1 : ℝ) + 1 : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
    rw [e]; exact inv_le_one_of_one_le₀ this
  show ‖tI p‖ * wt ρ k (p.1 + 1, p.2) ≤ ρ * wt ρ k p
  rw [wt_succ]
  nlinarith [mul_le_mul_of_nonneg_right h1 (mul_pos hρ hp).le]

theorem tS_bound : ∀ p, ‖tS p‖ * wt ρ k ((fun p : Idx => (p.1 - 1, p.2)) p) ≤ 1 / ρ * wt ρ k p := fun p => by
  have hρ := Fact.out (p := 0 < ρ)
  have hp := Weight.pos (w := wt ρ k) p
  show ‖tS p‖ * wt ρ k (p.1 - 1, p.2) ≤ 1 / ρ * wt ρ k p
  by_cases h0 : p.1 = 0
  · simp only [tS, h0, ite_true, norm_zero, zero_mul]; positivity
  · have h := (wt_pred ρ k p.1 p.2).resolve_right h0
    simp only [tS, h0, ite_false, norm_one, one_mul]
    have : wt ρ k p = ρ * wt ρ k (p.1 - 1, p.2) := h
    rw [this, one_div, inv_mul_cancel_left₀ hρ.ne']

/-- `∫₀^u`. -/
noncomputable def integ : Sp ρ k →L[ℂ] Sp ρ k :=
  Alg.opA (fun p => (p.1 + 1, p.2)) tI (C := ρ) (tI_bound ρ k)

/-- `u^j ↦ u^{j−1}`, `u⁰ ↦ 0`. -/
noncomputable def shiftDown : Sp ρ k →L[ℂ] Sp ρ k :=
  Alg.opA (fun p => (p.1 - 1, p.2)) tS (C := 1 / ρ) (tS_bound ρ k)

theorem coef_integ (f : Sp ρ k) (j : ℕ) (μ : ℤ) :
    Alg.coef (j + 1, μ) (integ ρ k f) = 1 / ((j : ℂ) + 1) * Alg.coef (j, μ) f :=
  Alg.coef_opA_of_unique (fun p => (p.1 + 1, p.2)) tI _ (j, μ)
    (fun p' h _ => by simpa [Prod.ext_iff] using h) f

theorem coef_integ_zero (f : Sp ρ k) (μ : ℤ) : Alg.coef (0, μ) (integ ρ k f) = 0 :=
  Alg.coef_opA_of_zero (fun p => (p.1 + 1, p.2)) tI _ (0, μ)
    (fun p h => by simp [Prod.ext_iff] at h) f

theorem coef_shiftDown (f : Sp ρ k) (j : ℕ) (μ : ℤ) :
    Alg.coef (j, μ) (shiftDown ρ k f) = Alg.coef (j + 1, μ) f := by
  have := Alg.coef_opA_of_unique (fun p : Idx => (p.1 - 1, p.2)) tS (tS_bound ρ k) (j + 1, μ)
    (fun p' h hne => by
      simp only [Prod.ext_iff] at h ⊢
      refine ⟨?_, h.2⟩
      by_cases h0 : p'.1 = 0
      · exact absurd (by simp [tS, h0]) hne
      · omega) f
  unfold shiftDown
  simpa [tS] using this

/-- The level `2j+1` of `A`, and `2j` of `B`. -/
def aA : Idx → ℝ := fun p => 2 * (p.1 : ℝ) + 1

def aB : Idx → ℝ := fun p => 2 * (p.1 : ℝ)

theorem aA_nonneg : ∀ p, 0 ≤ aA p := fun p => by unfold aA; positivity

theorem aB_nonneg : ∀ p, 0 ≤ aB p := fun p => by unfold aB; positivity

/-- The sequence `1/(2j+1) + e`, so that `ν_e · (a/(a+iμω)) = (1 + e a)/(a + iμω)` with `a = 2j+1`. -/
noncomputable def nuB (e : ℝ) : Bdd :=
  BoundedContinuousFunction.ofNormedAddCommGroupDiscrete (fun p : Idx => (((1 / (2 * (p.1 : ℝ) + 1) + e : ℝ)) : ℂ))
    (1 + |e|) (fun p => by
      rw [Complex.norm_real, Real.norm_eq_abs]
      have h1 : 0 < 2 * (p.1 : ℝ) + 1 := by positivity
      have h2 : 1 / (2 * (p.1 : ℝ) + 1) ≤ 1 := by
        rw [div_le_one h1]; linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
      have h3 : 0 ≤ 1 / (2 * (p.1 : ℝ) + 1) := by positivity
      calc |1 / (2 * (p.1 : ℝ) + 1) + e| ≤ |1 / (2 * (p.1 : ℝ) + 1)| + |e| := abs_add_le _ _
        _ ≤ 1 + |e| := by rw [abs_of_nonneg h3]; linarith)

theorem nuB_apply (e : ℝ) (p : Idx) : nuB e p = (((1 / (2 * (p.1 : ℝ) + 1) + e : ℝ)) : ℂ) := rfl

/-- `A_e(ω)`: the coefficient `(j, μ)` is multiplied by `(1 + e(2j+1))/(2j+1+iμω)`. -/
noncomputable def Aop (e : ℝ) (ω : ℂ) : Sp ρ k →L[ℂ] Sp ρ k := diagA (nuB e * rr aA ω)

/-- `B(ω)`: `u^{j+1} e^{iμθ} ↦ 2(j+1)/(2j+2+iμω) u^j e^{iμθ}` and `u⁰ ↦ 0`. -/
noncomputable def Bop (ω : ℂ) : Sp ρ k →L[ℂ] Sp ρ k := (shiftDown ρ k).comp (diagA (rr aB ω))

theorem coef_Aop (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) (f : Sp ρ k) (j : ℕ) (μ : ℤ) :
    Alg.coef (j, μ) (Aop ρ k e ω f) =
      (1 + e * (2 * j + 1)) / ((2 * j + 1 : ℂ) + I * μ * ω) * Alg.coef (j, μ) f := by
  unfold Aop
  rw [coef_diagA]
  congr 1
  rw [BoundedContinuousFunction.coe_mul, Pi.mul_apply, nuB_apply, rr_apply aA aA_nonneg ω hω]
  unfold rrf aA
  have hj : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
  push_cast
  have hj' : (2 * (j : ℂ) + 1) ≠ 0 := by exact_mod_cast hj.ne'
  by_cases hd : (2 * (j : ℂ) + 1 + I * (μ : ℂ) * ω) = 0
  · simp [hd]
  · field_simp

theorem coef_Bop (ω : ℂ) (hω : ω.re ≠ 0) (f : Sp ρ k) (j : ℕ) (μ : ℤ) :
    Alg.coef (j, μ) (Bop ρ k ω f) =
      (2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + I * μ * ω) * Alg.coef (j + 1, μ) f := by
  unfold Bop
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA, rr_apply aB aB_nonneg ω hω]
  unfold rrf aB
  push_cast
  ring_nf

/-- `e₁ = e/(1−e)`. -/
noncomputable def e1 (e : ℝ) : ℝ := e / (1 - e)

/-- The multiplier `1/(1 + e₁(2j+2))` of `H_e`, for `0 ≤ e < 1`. -/
noncomputable def hBdd (e : ℝ) : Bdd :=
  if h : 0 ≤ e ∧ e < 1 then
    BoundedContinuousFunction.ofNormedAddCommGroupDiscrete
      (fun p : Idx => ((1 / (1 + e1 e * (2 * (p.1 : ℝ) + 2)) : ℝ) : ℂ)) 1 (fun p => by
        have h1 : 0 ≤ e1 e := div_nonneg h.1 (by linarith [h.2])
        have h2 : 1 ≤ 1 + e1 e * (2 * (p.1 : ℝ) + 2) := by nlinarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
        rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity), div_le_one (by linarith)]
        exact h2)
  else 1

/-- `H_e`: the power `j` is multiplied by `1/(1 + e₁(2j+2))`. -/
noncomputable def Hop (e : ℝ) : Sp ρ k →L[ℂ] Sp ρ k := diagA (hBdd e)

theorem coef_Hop (e : ℝ) (he : 0 ≤ e ∧ e < 1) (f : Sp ρ k) (j : ℕ) (μ : ℤ) :
    Alg.coef (j, μ) (Hop ρ k e f) = (1 / (1 + (e1 e : ℂ) * (2 * j + 2))) * Alg.coef (j, μ) f := by
  unfold Hop
  rw [coef_diagA]
  congr 1
  simp only [hBdd, he, and_self, dite_true, BoundedContinuousFunction.coe_ofNormedAddCommGroupDiscrete]
  push_cast; rfl

theorem norm_Hop_le (e : ℝ) : ‖Hop ρ k e‖ ≤ 1 := by
  have : ‖hBdd e‖ ≤ 1 := by
    unfold hBdd
    split_ifs with h
    · exact BoundedContinuousFunction.norm_ofNormedAddCommGroup_le _ zero_le_one _
    · simp
  exact (norm_diagA_le _).trans this

theorem hasDerivAt_Aop (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) :
    HasDerivAt (fun ω => Aop ρ k e ω) (diagA (nuB e * (-(gg aA ω * rr aA ω)))) ω := by
  have h1 := HasDerivAt.const_mul (nuB e) (hasDerivAt_rr aA aA_nonneg ω hω)
  exact HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ k))) (f := fun ω => nuB e * rr aA ω)
    (diagCLM (w := wt ρ k)).hasFDerivAt h1

theorem hasDerivAt_Bop (ω : ℂ) (hω : ω.re ≠ 0) :
    HasDerivAt (fun ω => Bop ρ k ω) ((shiftDown ρ k).comp (diagA (-(gg aB ω * rr aB ω)))) ω := by
  have h1 := hasDerivAt_rr aB aB_nonneg ω hω
  have h2 := HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ k))) (f := fun ω => rr aB ω)
    (diagCLM (w := wt ρ k)).hasFDerivAt h1
  exact HasFDerivAt.comp_hasDerivAt ω (f := fun ω => (diagCLM (w := wt ρ k)) (rr aB ω))
    ((ContinuousLinearMap.compL ℂ (Sp ρ k) (Sp ρ k) (Sp ρ k)) (shiftDown ρ k)).hasFDerivAt h2

end Ops

end DSS.NKAlgebra
