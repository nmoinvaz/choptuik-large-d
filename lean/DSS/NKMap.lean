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

theorem norm_integ_le : ‖integ ρ k‖ ≤ ρ := Alg.opNorm_opA_le _ _ _

theorem norm_shiftDown_le : ‖shiftDown ρ k‖ ≤ 1 / ρ := Alg.opNorm_opA_le _ _ _

/-- For real `ω`, `|a/(a+iμω)| ≤ 1` (`a ≥ 0`). -/
theorem norm_rrf_le_one {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) (ω : ℝ) (p : Idx) : ‖rrf a ω p‖ ≤ 1 := by
  unfold rrf
  by_cases h0 : (a p : ℂ) + I * (p.2 : ℂ) * (ω : ℂ) = 0
  · rw [h0]; simp
  · rw [norm_div, div_le_one (norm_pos_iff.2 h0), Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (ha p)]
    have := Complex.abs_re_le_norm ((a p : ℂ) + I * (p.2 : ℂ) * (ω : ℂ))
    rw [den_re] at this
    simpa [abs_of_nonneg (ha p)] using this

theorem norm_rr_le_one {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω : ℝ} (hω : ω ≠ 0) : ‖rr a (ω : ℂ)‖ ≤ 1 := by
  refine (BoundedContinuousFunction.norm_le zero_le_one).2 fun p => ?_
  rw [rr_apply a ha (ω : ℂ) (by simpa using hω)]
  exact norm_rrf_le_one ha ω p

theorem norm_nuB_le (e : ℝ) : ‖nuB e‖ ≤ 1 + |e| :=
  (BoundedContinuousFunction.norm_le (by positivity)).2 fun p => by
    rw [nuB_apply, Complex.norm_real, Real.norm_eq_abs]
    have h1 : 0 < 2 * (p.1 : ℝ) + 1 := by positivity
    have h2 : 1 / (2 * (p.1 : ℝ) + 1) ≤ 1 := by
      rw [div_le_one h1]; linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    have h3 : 0 ≤ 1 / (2 * (p.1 : ℝ) + 1) := by positivity
    calc |1 / (2 * (p.1 : ℝ) + 1) + e| ≤ |1 / (2 * (p.1 : ℝ) + 1)| + |e| := abs_add_le _ _
      _ ≤ 1 + |e| := by rw [abs_of_nonneg h3]; linarith

/-- **`‖A_e(ω)‖ ≤ 1 + e`** for real `ω ≠ 0`, `e ≥ 0` (the note's `‖A‖ ≤ 1` at `e = 0`). -/
theorem norm_Aop_real_le {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) : ‖Aop ρ 0 e (ω : ℂ)‖ ≤ 1 + e := by
  unfold Aop
  refine (norm_diagA_le _).trans ?_
  calc ‖nuB e * rr aA (ω : ℂ)‖ ≤ ‖nuB e‖ * ‖rr aA (ω : ℂ)‖ := norm_mul_le _ _
    _ ≤ (1 + |e|) * 1 := by
        exact mul_le_mul (norm_nuB_le e) (norm_rr_le_one aA_nonneg hω) (norm_nonneg _) (by positivity)
    _ = 1 + e := by rw [abs_of_nonneg he]; ring

/-- **`‖B(ω)‖ ≤ 1/ρ`** for real `ω ≠ 0`. -/
theorem norm_Bop_real_le {ω : ℝ} (hω : ω ≠ 0) : ‖Bop ρ k (ω : ℂ)‖ ≤ 1 / ρ := by
  have hρ := Fact.out (p := 0 < ρ)
  unfold Bop
  calc ‖(shiftDown ρ k).comp (diagA (rr aB (ω : ℂ)))‖ ≤ ‖shiftDown ρ k‖ * ‖diagA (rr aB (ω : ℂ))‖ :=
        ContinuousLinearMap.opNorm_comp_le _ _
    _ ≤ 1 / ρ * 1 := mul_le_mul (norm_shiftDown_le ρ k) ((norm_diagA_le _).trans (norm_rr_le_one aB_nonneg hω))
        (norm_nonneg _) (by positivity)
    _ = 1 / ρ := mul_one _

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


section Field

variable (ρ : ℝ) [Fact (0 < ρ)]

/-- The note's space, `k = 0`. -/
abbrev S : Type := Sp ρ 0

/-- The element `u` of the algebra. -/
noncomputable def uEl : S ρ := ((Fin1.single ((1 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) : Alg (wt ρ 0))

/-- `c = exp(I E)` with `I = ½∫₀^u` (§1: `c = exp(½∫E)`; at `e = 0`, `E = Y²/2`). -/
noncomputable def cOf (E : S ρ) : S ρ := NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 E)

/-- `W = cY`. -/
noncomputable def Wof (Y E : S ρ) : S ρ := cOf ρ E * Y

/-- `Z = B(ω) W`. -/
noncomputable def Zof (ω : ℂ) (Y E : S ρ) : S ρ := Bop ρ 0 ω (Wof ρ Y E)

/-- `cZ`. -/
noncomputable def Gof (ω : ℂ) (Y E : S ρ) : S ρ := cOf ρ E * Zof ρ ω Y E

/-- `P = ½(Y² + e u Z²)`. -/
noncomputable def Pof (e : ℝ) (ω : ℂ) (Y E : S ρ) : S ρ :=
  (1 / 2 : ℂ) • (Y * Y + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E)))

/-- `Φ(E) = H (P + e₁ u E (P − E))`. -/
noncomputable def Phi (e : ℝ) (ω : ℂ) (Y E : S ρ) : S ρ :=
  Hop ρ 0 e (Pof ρ e ω Y E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E))))

/-- `E` is the fixed point of `Φ` (§6), when there is exactly one in the algebra. -/
noncomputable def Efix (e : ℝ) (ω : ℂ) (Y : S ρ) : S ρ :=
  open scoped Classical in
  if h : ∃! E, E = Phi ρ e ω Y E then h.choose else 0

theorem Efix_eq_choose (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) :
    Efix ρ e ω Y = h.choose := by
  simp only [Efix, h, ↓reduceDIte]

theorem Efix_spec (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) :
    Efix ρ e ω Y = Phi ρ e ω Y (Efix ρ e ω Y) := by
  rw [Efix_eq_choose ρ e ω Y h]
  exact h.choose_spec.1

theorem Efix_eq (e : ℝ) (ω : ℂ) (Y E : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) (hE : E = Phi ρ e ω Y E) :
    Efix ρ e ω Y = E := by
  rw [Efix_eq_choose ρ e ω Y h]
  exact (h.choose_spec.2 E hE).symm

theorem Hop_zero (k : ℕ) : Hop ρ k 0 = 1 := by
  refine ContinuousLinearMap.ext fun f => Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_Hop ρ k 0 ⟨le_rfl, zero_lt_one⟩]
  simp [e1]

theorem Phi_zero (ω : ℂ) (Y E : S ρ) : Phi ρ 0 ω Y E = (1 / 2 : ℂ) • (Y * Y) := by
  simp [Phi, Pof, Hop_zero, e1]

theorem existsUnique_zero (ω : ℂ) (Y : S ρ) : ∃! E, E = Phi ρ 0 ω Y E :=
  ⟨(1 / 2 : ℂ) • (Y * Y), (Phi_zero ρ ω Y _).symm, fun E hE => hE.trans (Phi_zero ρ ω Y E)⟩

/-- At `e = 0` (D = ∞) the field is `E = Y²/2`, and `c = exp(¼ ∫ Y²)`. -/
theorem Efix_zero (ω : ℂ) (Y : S ρ) : Efix ρ 0 ω Y = (1 / 2 : ℂ) • (Y * Y) :=
  Efix_eq ρ 0 ω Y _ (existsUnique_zero ρ ω Y) (Phi_zero ρ ω Y _).symm

/-- `∂_ω` of `A_e(ω)`: the multiplier `−iμ(1+ea)/(a+iμω)²`. -/
noncomputable def Ader (e : ℝ) (ω : ℂ) : S ρ →L[ℂ] S ρ := diagA (nuB e * (-(gg aA ω * rr aA ω)))

/-- `∂_ω` of `B(ω)`. -/
noncomputable def Bder (ω : ℂ) : S ρ →L[ℂ] S ρ := (shiftDown ρ 0).comp (diagA (-(gg aB ω * rr aB ω)))

/-- The map of §2/§6 for a given field `E(Y, ω)`: `(Y − A_e(ω)(cZ), Y_{0,1} + Y_{0,−1})`. -/
noncomputable def Fgen (e : ℝ) (E : S ρ × ℂ → S ρ) (y : S ρ × ℂ) : S ρ × ℂ :=
  (y.1 - Aop ρ 0 e y.2 (Gof ρ y.2 y.1 (E y)),
    Alg.coef ((0 : ℕ), (1 : ℤ)) y.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) y.1)

/-- **The map `F` of the note**, for the field `E = Efix` (the fixed point of `Φ`). -/
noncomputable def Fmap (e : ℝ) : S ρ × ℂ → S ρ × ℂ := Fgen ρ e (fun y => Efix ρ e y.2 y.1)

/-- The note's derivative of `F`, in terms of the derivative `dE` of the field: for `h = (h₁, h₂)`,
`δc = c · I(dE h)`, `δW = δc Y + c h₁`, `δZ = B δW + h₂ ∂_ωB W`, `δG = δc Z + c δZ` and
`F′h = (h₁ − A δG − h₂ ∂_ωA G, h₁_{0,1} + h₁_{0,−1})`. -/
noncomputable def dFgen (e : ℝ) (x : S ρ × ℂ) (Ê : S ρ) (dE : S ρ × ℂ →L[ℂ] S ρ) (h : S ρ × ℂ) : S ρ × ℂ :=
  let c := cOf ρ Ê
  let δc := c * ((1 / 2 : ℂ) • integ ρ 0 (dE h))
  let δW := δc * x.1 + c * h.1
  let δZ := Bop ρ 0 x.2 δW + h.2 • Bder ρ x.2 (Wof ρ x.1 Ê)
  let δG := δc * Zof ρ x.2 x.1 Ê + c * δZ
  (h.1 - (Aop ρ 0 e x.2 δG + h.2 • Ader ρ e x.2 (Gof ρ x.2 x.1 Ê)),
    Alg.coef ((0 : ℕ), (1 : ℤ)) h.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) h.1)

theorem hasFDerivAt_Fgen (e : ℝ) (x : S ρ × ℂ) (hω : x.2.re ≠ 0) (E : S ρ × ℂ → S ρ)
    (dE : S ρ × ℂ →L[ℂ] S ρ) (hE : HasFDerivAt E dE x) :
    ∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fgen ρ e E) L x ∧ ∀ h, L h = dFgen ρ e x (E x) dE h := by
  have hfst : HasFDerivAt (fun y : S ρ × ℂ => y.1) (ContinuousLinearMap.fst ℂ (S ρ) ℂ) x := hasFDerivAt_fst
  have hsnd : HasFDerivAt (fun y : S ρ × ℂ => y.2) (ContinuousLinearMap.snd ℂ (S ρ) ℂ) x := hasFDerivAt_snd
  have h1 := ((((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ)).hasFDerivAt (x := E x)).comp x hE
  have h2 := (hasFDerivAt_exp (𝕂 := ℂ) (x := ((1 / 2 : ℂ) • integ ρ 0 : S ρ →L[ℂ] S ρ) (E x))).comp x h1
  have hB := HasFDerivAt.comp (𝕜 := ℂ) (g := fun ω => Bop ρ 0 ω) x (hasDerivAt_Bop ρ 0 x.2 hω).hasFDerivAt hsnd
  have hA := HasFDerivAt.comp (𝕜 := ℂ) (g := fun ω => Aop ρ 0 e ω) x (hasDerivAt_Aop ρ 0 e x.2 hω).hasFDerivAt hsnd
  have hW := h2.mul hfst
  have hZ := hB.clm_apply hW
  have hG := h2.mul hZ
  have hAG := hA.clm_apply hG
  have hc1 := (Alg.coef (w := wt ρ 0) ((0 : ℕ), (1 : ℤ))).hasFDerivAt (x := x.1) |>.comp x hfst
  have hc2 := (Alg.coef (w := wt ρ 0) ((0 : ℕ), (-1 : ℤ))).hasFDerivAt (x := x.1) |>.comp x hfst
  have hF := (hfst.sub hAG).prodMk (hc1.add hc2)
  refine ⟨_, hF, fun h => ?_⟩
  simp only [dFgen, cOf, Wof, Zof, Gof, Bder, Ader]
  simp
  set c := NormedSpace.exp ((2⁻¹ : ℂ) • (integ ρ 0) (E x)) with hc
  rw [show x.1 * (c * integ ρ 0 (dE h)) = c * integ ρ 0 (dE h) * x.1 by ring,
    show Bop ρ 0 x.2 (c * x.1) * (c * integ ρ 0 (dE h)) = c * integ ρ 0 (dE h) * Bop ρ 0 x.2 (c * x.1) by ring]
  simp only [mul_add, mul_smul_comm, map_add, map_smul]
  module

/-- The derivative of the field `E = Y²/2` at `e = 0`: `h ↦ Y h₁`. -/
noncomputable def dEzero (x : S ρ × ℂ) : S ρ × ℂ →L[ℂ] S ρ :=
  (ContinuousLinearMap.mul ℂ (S ρ) x.1).comp (ContinuousLinearMap.fst ℂ (S ρ) ℂ)

theorem Fmap_zero : Fmap ρ 0 = Fgen ρ 0 (fun y => (1 / 2 : ℂ) • (y.1 * y.1)) := by
  funext y
  simp [Fmap, Efix_zero]

theorem hasFDerivAt_Fmap_zero (x : S ρ × ℂ) (hω : x.2.re ≠ 0) :
    ∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fmap ρ 0) L x ∧
      ∀ h, L h = dFgen ρ 0 x ((1 / 2 : ℂ) • (x.1 * x.1)) (dEzero ρ x) h := by
  have hfst : HasFDerivAt (fun y : S ρ × ℂ => y.1) (ContinuousLinearMap.fst ℂ (S ρ) ℂ) x := hasFDerivAt_fst
  have hE : HasFDerivAt (fun y : S ρ × ℂ => (1 / 2 : ℂ) • (y.1 * y.1)) (dEzero ρ x) x := by
    have := (hfst.mul hfst).const_smul (1 / 2 : ℂ)
    refine this.congr_fderiv (ContinuousLinearMap.ext fun h => ?_)
    simp [dEzero]
    module
  rw [Fmap_zero]
  exact hasFDerivAt_Fgen ρ 0 x hω _ _ hE

end Field

end DSS.NKAlgebra
