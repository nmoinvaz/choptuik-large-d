import DSS.NKAlgebra
import Mathlib.Topology.Algebra.UniformRing
import Mathlib.Analysis.Normed.Operator.Bilinear
import Mathlib.Topology.ContinuousMap.Bounded.Normed
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.FDeriv.Analytic
import Mathlib.Analysis.Normed.Ring.Units

/-!
# The operators of proof/A_all.md §2 and §6 on the weighted ℓ¹ algebra (proof/FORMAL.md row 61; #1329)

On `Alg w` (`NKAlgebra.lean`) a *monomial operator* `opA φ t` sends the coefficient `f_p` to the coefficient `t p * f_p`
at the index `φ p`. Its norm is at most `C` when `‖t p‖ * w (φ p) ≤ C * w p` for every `p` (`norm_opA_le`). It is built on
the finitely supported families (`Fin1.opL`) and extended to the completion. The operators of the note are of this form:

* the diagonal ones (`φ = id`): `A_e(ω)` multiplies `f_{j,μ}` by `(1 + e(2j+1))/(2j+1+iμω)`, `H_e` by
  `1/(1 + e₁(2j+2))`, and `σ` by `(−1)^μ` (`Alg.sigma`, the reflection `θ → θ + π`: `σ` is an algebra automorphism, so
  the odd harmonics `𝒜₁` are `{σ f = −f}` and multiply as parity does);
* the integral `∫₀^u`: `u^j e^{iμθ} ↦ u^{j+1}/(j+1) e^{iμθ}`, `‖∫ f‖ ≤ ρ ‖f‖` (`integ_norm_le`);
* `B(ω)`: `u^{j+1}e^{iμθ} ↦ 2(j+1)/(2j+2+iμω) u^j e^{iμθ}` and `u⁰ ↦ 0` (`‖B f‖ ≤ ‖f‖/ρ` for real `ω`, `Bop_norm_le`).

The coefficient formulas are `coef_opA_of_unique` and `coef_opA_of_zero`. The evaluation of a series at a point
`(u, e^{iθ})`, `Alg.ev`, is a continuous ring homomorphism (`ev_mul`): the series of a product is the product of the
series, which is how Lemma 1 turns coefficient identities into the equations of the note.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open UniformSpace

variable {w : Idx → ℝ}

namespace Fin1

theorem single_zero' (p : Idx) : (single p 0 : Fin1 w) = 0 := AddMonoidAlgebra.single_zero p

theorem smul_single' (c : ℂ) (p : Idx) (a : ℂ) : c • (single p a : Fin1 w) = single p (c * a) :=
  AddMonoidAlgebra.smul_single' c p a

/-- The monomial operator `single p a ↦ single (φ p) (t p * a)`. -/
noncomputable def opL (φ : Idx → Idx) (t : Idx → ℂ) : Fin1 w →ₗ[ℂ] Fin1 w where
  toFun f := f.cf.sum fun p a => (single (φ p) (t p * a) : Fin1 w)
  map_add' f g := by
    rw [cf_add]
    refine Finsupp.sum_add_index' (fun p => ?_) (fun p a b => ?_)
    · simp [single_zero']
    · rw [mul_add, single_add_index]
  map_smul' c f := by
    simp only [RingHom.id_apply, cf_smul]
    rw [Finsupp.sum_smul_index' (fun p => by simp [single_zero']), Finsupp.smul_sum]
    refine Finsupp.sum_congr fun p _ => ?_
    simp only [smul_eq_mul, smul_single']
    rw [mul_left_comm]

theorem opL_apply (φ : Idx → Idx) (t : Idx → ℂ) (f : Fin1 w) :
    opL φ t f = f.cf.sum fun p a => (single (φ p) (t p * a) : Fin1 w) := rfl

theorem opL_single (φ : Idx → Idx) (t : Idx → ℂ) (p : Idx) (a : ℂ) :
    opL φ t (single p a : Fin1 w) = single (φ p) (t p * a) := by
  rw [opL_apply, cf_single, Finsupp.sum_single_index]
  simp [single_zero']

theorem cf_opL (φ : Idx → Idx) (t : Idx → ℂ) (f : Fin1 w) (q : Idx) :
    (opL φ t f).cf q = ∑ p ∈ f.cf.support, if φ p = q then t p * f.cf p else 0 := by
  classical
  rw [opL_apply, Finsupp.sum, cf_sum, Finsupp.finsetSum_apply]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [cf_single, Finsupp.single_apply]

variable [Weight w]

theorem norm_opL_le (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) (f : Fin1 w) :
    ‖opL φ t f‖ ≤ C * ‖f‖ := by
  rw [opL_apply, Finsupp.sum]
  refine (norm_sum_le _ _).trans ?_
  rw [norm_eq f, Finsupp.sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun p _ => ?_
  rw [norm_single, norm_mul]
  calc ‖t p‖ * ‖f.cf p‖ * w (φ p) = ‖f.cf p‖ * (‖t p‖ * w (φ p)) := by ring
    _ ≤ ‖f.cf p‖ * (C * w p) := mul_le_mul_of_nonneg_left (hC p) (norm_nonneg _)
    _ = _ := by ring

/-- The monomial operator as a bounded operator. -/
noncomputable def opCLM (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) :
    Fin1 w →L[ℂ] Fin1 w :=
  LinearMap.mkContinuous (opL φ t) C (norm_opL_le φ t hC)

end Fin1

namespace Alg

variable [Weight w]

/-- The monomial operator on the algebra. -/
noncomputable def opA (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) :
    Alg w →L[ℂ] Alg w :=
  (Fin1.opCLM φ t hC).completion

theorem opA_coe (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) (f : Fin1 w) :
    opA φ t hC (f : Alg w) = ((Fin1.opL φ t f : Fin1 w) : Alg w) := by
  simp [opA, ContinuousLinearMap.completion_apply_coe, Fin1.opCLM]

theorem norm_opA_le (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) (f : Alg w) :
    ‖opA φ t hC f‖ ≤ C * ‖f‖ := by
  refine induction_on (motive := fun f => ‖opA φ t hC f‖ ≤ C * ‖f‖) ?_ f fun g => ?_
  · exact isClosed_le (by fun_prop) (by fun_prop)
  · rw [opA_coe, norm_ofFin, norm_ofFin]
    exact Fin1.norm_opL_le φ t hC g

theorem opNorm_opA_le (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) :
    ‖opA φ t hC‖ ≤ C := by
  have h0 : 0 ≤ C := by
    by_contra h
    push Not at h
    have := hC (0, 0)
    have h1 := Weight.pos (w := w) (0, 0)
    have h2 := Weight.pos (w := w) (φ (0, 0))
    nlinarith [norm_nonneg (t (0, 0)), mul_nonneg (norm_nonneg (t (0, 0))) h2.le]
  exact ContinuousLinearMap.opNorm_le_bound _ h0 (norm_opA_le φ t hC)

/-- The coefficient at `φ p` when no other index with `t ≠ 0` goes there. -/
theorem coef_opA_of_unique (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p)
    (p : Idx) (hp : ∀ p', φ p' = φ p → t p' ≠ 0 → p' = p) (f : Alg w) :
    coef (φ p) (opA φ t hC f) = t p * coef p f := by
  refine induction_on (motive := fun f => coef (φ p) (opA φ t hC f) = t p * coef p f) ?_ f fun g => ?_
  · exact isClosed_eq (by fun_prop) (by fun_prop)
  · classical
    rw [opA_coe, coef_coe, coef_coe, Fin1.cf_opL]
    by_cases hg : p ∈ g.cf.support
    · rw [Finset.sum_eq_single p]
      · simp
      · intro p' _ hne
        split_ifs with h
        · have : t p' = 0 := by
            by_contra ht
            exact hne (hp p' h ht)
          simp [this]
        · rfl
      · intro h; exact absurd hg h
    · have h0 : g.cf p = 0 := by simpa using hg
      rw [h0, mul_zero]
      refine Finset.sum_eq_zero fun p' hp' => ?_
      split_ifs with h
      · by_cases ht : t p' = 0
        · simp [ht]
        · exact absurd (hp p' h ht ▸ hp') hg
      · rfl

theorem coef_opA_of_zero (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p)
    (q : Idx) (hq : ∀ p, φ p = q → t p = 0) (f : Alg w) : coef q (opA φ t hC f) = 0 := by
  refine induction_on (motive := fun f => coef q (opA φ t hC f) = 0) ?_ f fun g => ?_
  · exact isClosed_eq (by fun_prop) (by fun_prop)
  · classical
    rw [opA_coe, coef_coe, Fin1.cf_opL]
    refine Finset.sum_eq_zero fun p _ => ?_
    split_ifs with h
    · simp [hq p h]
    · rfl

theorem opA_add_t (φ : Idx → Idx) (t₁ t₂ : Idx → ℂ) {C₁ C₂ C₃ : ℝ} (h₁ : ∀ p, ‖t₁ p‖ * w (φ p) ≤ C₁ * w p)
    (h₂ : ∀ p, ‖t₂ p‖ * w (φ p) ≤ C₂ * w p) (h₃ : ∀ p, ‖(t₁ + t₂) p‖ * w (φ p) ≤ C₃ * w p) :
    opA φ (t₁ + t₂) h₃ = opA φ t₁ h₁ + opA φ t₂ h₂ := by
  refine ContinuousLinearMap.ext fun f => ?_
  refine induction_on (motive := fun f => opA φ (t₁ + t₂) h₃ f = (opA φ t₁ h₁ + opA φ t₂ h₂) f) ?_ f fun g => ?_
  · exact isClosed_eq (opA φ (t₁ + t₂) h₃).continuous (opA φ t₁ h₁ + opA φ t₂ h₂).continuous
  · simp only [add_apply, opA_coe, ← Completion.coe_add]
    congr 1
    ext q
    simp only [Fin1.cf_opL, Fin1.cf_add, Finsupp.add_apply]
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun p _ => ?_
    split_ifs <;> simp [add_mul]

theorem opA_smul_t (φ : Idx → Idx) (c : ℂ) (t : Idx → ℂ) {C₁ C₂ : ℝ} (h₁ : ∀ p, ‖t p‖ * w (φ p) ≤ C₁ * w p)
    (h₂ : ∀ p, ‖(c • t) p‖ * w (φ p) ≤ C₂ * w p) :
    opA φ (c • t) h₂ = c • opA φ t h₁ := by
  refine ContinuousLinearMap.ext fun f => ?_
  refine induction_on (motive := fun f => opA φ (c • t) h₂ f = (c • opA φ t h₁) f) ?_ f fun g => ?_
  · exact isClosed_eq (opA φ (c • t) h₂).continuous (c • opA φ t h₁).continuous
  · simp only [smul_apply, opA_coe, ← Completion.coe_smul]
    congr 1
    ext q
    simp only [Fin1.cf_opL, Fin1.cf_smul, Finsupp.smul_apply, Finset.smul_sum]
    refine Finset.sum_congr rfl fun p _ => ?_
    split_ifs <;> simp [mul_assoc]

end Alg

/-- Bounded multipliers (the sup norm). `Idx` is discrete, so every function is continuous. -/
abbrev Bdd : Type := BoundedContinuousFunction Idx ℂ

section Diag

variable [Weight w]

/-- The diagonal operator of a bounded multiplier `m`: the coefficient `p` is multiplied by `m p`. -/
noncomputable def diagA (m : Bdd) : Alg w →L[ℂ] Alg w :=
  Alg.opA id (fun p => m p) (C := ‖m‖) (fun p => by
    have := BoundedContinuousFunction.norm_coe_le_norm m p
    simpa using mul_le_mul_of_nonneg_right this (Weight.pos (w := w) p).le)

theorem coef_diagA (m : Bdd) (f : Alg w) (p : Idx) : Alg.coef p (diagA m f) = m p * Alg.coef p f :=
  Alg.coef_opA_of_unique id (fun p => m p) _ p (fun _ h _ => h) f

theorem norm_diagA_le (m : Bdd) : ‖(diagA m : Alg w →L[ℂ] Alg w)‖ ≤ ‖m‖ :=
  Alg.opNorm_opA_le _ _ _

theorem diagA_add (m₁ m₂ : Bdd) : (diagA (m₁ + m₂) : Alg w →L[ℂ] Alg w) = diagA m₁ + diagA m₂ :=
  Alg.opA_add_t id _ _ _ _ _

theorem diagA_smul (c : ℂ) (m : Bdd) : (diagA (c • m) : Alg w →L[ℂ] Alg w) = c • diagA m :=
  Alg.opA_smul_t id c _ _ _

/-- The multipliers as a bounded linear map into the operators (the isometry `ℓ^∞ → B(ℓ¹)`, norm at most `1`). -/
noncomputable def diagCLM : (Bdd) →L[ℂ] (Alg w →L[ℂ] Alg w) :=
  LinearMap.mkContinuous
    { toFun := diagA
      map_add' := diagA_add
      map_smul' := fun c m => diagA_smul c m } 1 (fun m => by simpa using norm_diagA_le m)

theorem diagCLM_apply (m : Bdd) : (diagCLM : (Bdd) →L[ℂ] (Alg w →L[ℂ] Alg w)) m = diagA m := rfl

end Diag

end DSS.NKAlgebra
