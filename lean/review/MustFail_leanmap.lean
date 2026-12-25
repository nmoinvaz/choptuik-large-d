import DSS.NKFinal
import DSS.NKCertLocal
import DSS.NKLemma1

/-!
#1329 (leanmap, proof/FORMAL.md rows 61 to 63): for every theorem of `DSS/NKAlgebra.lean`, `NKOps.lean`,
`NKMult.lean`, `NKMap.lean`, `NKVolterra.lean`, `NKFixed.lean`, `NKField.lean`, `NKSpace.lean`,
`NKCertLocal.lean`, `NKConcrete.lean`, `NKParity.lean`, `NKFinal.lean`, `NKEval.lean` and `NKLemma1.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean -DmaxErrors=3000 review/MustFail_leanmap.lean     -- exit 1, with 312 errors

Made by `review/make_mustfail_leanmap.py` from the sources.
-/

-- NKAlgebra
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open AddMonoidAlgebra UniformSpace
namespace Fin1
variable {w : Idx → ℝ}
theorem wrong_cf_mk (f : Idx →₀ ℂ) : ¬ ((mk f : Fin1 w).cf = f) := rfl
theorem wrong_mk_cf (f : Fin1 w) : ¬ (mk f.cf = f) := rfl
theorem wrong_cf_single (p : Idx) (a : ℂ) : ¬ ((single p a : Fin1 w).cf = Finsupp.single p a) := rfl
theorem wrong_cf_injective : ¬ (Function.Injective (cf : Fin1 w → Idx →₀ ℂ)) := fun _ _ h => AddMonoidAlgebra.coeff_injective h
theorem wrong_ext {f g : Fin1 w} (h : ∀ p, f.cf p = g.cf p) : ¬ (f = g) := cf_injective (Finsupp.ext h)
theorem wrong_cf_zero : ¬ ((0 : Fin1 w).cf = 0) := rfl
theorem wrong_cf_add (f g : Fin1 w) : ¬ ((f + g).cf = f.cf + g.cf) := rfl
theorem wrong_cf_neg (f : Fin1 w) : ¬ ((-f).cf = -f.cf) := rfl
theorem wrong_cf_sub (f g : Fin1 w) : ¬ ((f - g).cf = f.cf - g.cf) := rfl
theorem wrong_cf_smul (a : ℂ) (f : Fin1 w) : ¬ ((a • f).cf = a • f.cf) := rfl
theorem wrong_single_mul_single (p q : Idx) (a b : ℂ) : ¬ ((single p a * single q b : Fin1 w) = single (p + q) (a * b)) :=
  AddMonoidAlgebra.single_mul_single p q a b
theorem wrong_one_eq : ¬ ((1 : Fin1 w) = single 0 1) := rfl
theorem wrong_cf_sum {ι : Type*} (S : Finset ι) (g : ι → Fin1 w) : ¬ ((∑ i ∈ S, g i).cf = ∑ i ∈ S, (g i).cf) :=
  AddMonoidAlgebra.coeff_sum S (fun i => show AddMonoidAlgebra ℂ Idx from g i)
theorem wrong_cf_mul (f g : Fin1 w) : ¬ ((f * g).cf = f.cf.sum fun p a => g.cf.sum fun q b => Finsupp.single (p + q) (a * b)) := by
  have := AddMonoidAlgebra.mul_def (show AddMonoidAlgebra ℂ Idx from f) (show AddMonoidAlgebra ℂ Idx from g)
  exact congrArg AddMonoidAlgebra.coeff this |>.trans (by
    simp only [Finsupp.sum, AddMonoidAlgebra.coeff_sum, AddMonoidAlgebra.coeff_single]
    rfl)
theorem wrong_single_add_index (p : Idx) (a b : ℂ) : ¬ ((single p (a + b) : Fin1 w) = single p a + single p b) :=
  AddMonoidAlgebra.single_add p a b
theorem wrong_induction_linear {motive : Fin1 w → Prop} (x : Fin1 w) (zero : motive 0)
    (add : ∀ x y : Fin1 w, motive x → motive y → motive (x + y)) (single : ∀ p a, motive (single p a)) : ¬ (motive x) :=
  AddMonoidAlgebra.induction_linear (motive := motive) x zero add single
variable [Weight w]
omit [Weight w] in
theorem wrong_norm_def (f : Fin1 w) : ¬ (‖f‖ = f.cf.sum fun p a => ‖a‖ * w p) := rfl
theorem wrong_norm_eq_sum (f : Fin1 w) (S : Finset Idx) (h : f.cf.support ⊆ S) : ¬ (‖f‖ = ∑ p ∈ S, ‖f.cf p‖ * w p) := by
  rw [norm_def, Finsupp.sum_of_support_subset f.cf h]
  intro p _; simp
theorem wrong_norm_nonneg' (f : Fin1 w) : ¬ (0 ≤ ‖f‖) :=
  Finset.sum_nonneg fun p _ => mul_nonneg (norm_nonneg _) (Weight.pos p).le
theorem wrong_norm_single (p : Idx) (a : ℂ) : ¬ (‖(single p a : Fin1 w)‖ = ‖a‖ * w p) := by
  rw [norm_def]; simp [Finsupp.sum_single_index]
theorem wrong_norm_add_le' (f g : Fin1 w) : ¬ (‖f + g‖ ≤ ‖f‖ + ‖g‖) := by
  classical
  have hs : (f + g).cf.support ⊆ f.cf.support ∪ g.cf.support := Finsupp.support_add
  rw [norm_eq_sum (f + g) _ hs, norm_eq_sum f (f.cf.support ∪ g.cf.support) Finset.subset_union_left,
    norm_eq_sum g (f.cf.support ∪ g.cf.support) Finset.subset_union_right, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun p _ => ?_
  rw [← add_mul]
  exact mul_le_mul_of_nonneg_right (by simpa using norm_add_le (f.cf p) (g.cf p)) (Weight.pos p).le
theorem wrong_norm_neg' (f : Fin1 w) : ¬ (‖-f‖ = ‖f‖) := by
  rw [norm_def, norm_def]; simp [Finsupp.sum, Finsupp.support_neg]
theorem wrong_eq_zero_of_norm (f : Fin1 w) (h : ‖f‖ = 0) : ¬ (f = 0) := by
  rw [norm_def, Finsupp.sum] at h
  have := (Finset.sum_eq_zero_iff_of_nonneg fun p _ => mul_nonneg (norm_nonneg _) (Weight.pos p).le).1 h
  ext p
  by_cases hp : p ∈ f.cf.support
  · have := this p hp
    rcases mul_eq_zero.1 this with h1 | h1
    · simpa using h1
    · exact absurd h1 (Weight.pos p).ne'
  · simpa using hp
omit [Weight w] in
theorem wrong_norm_eq (f : Fin1 w) : ¬ (‖f‖ = f.cf.sum fun p a => ‖a‖ * w p) := rfl
theorem wrong_norm_smul' (a : ℂ) (f : Fin1 w) : ¬ (‖a • f‖ = ‖a‖ * ‖f‖) := by
  classical
  have hs : (a • f).cf.support ⊆ f.cf.support := by
    intro p hp; simp [Finsupp.mem_support_iff] at hp ⊢; exact hp.2
  rw [norm_eq_sum (a • f) _ hs, norm_eq f, Finsupp.sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  simp; ring
theorem wrong_norm_mul_le' (f g : Fin1 w) : ¬ (‖f * g‖ ≤ ‖f‖ * ‖g‖) := by
  classical
  have : f * g = f.cf.sum fun p a => g.cf.sum fun q b => (single (p + q) (a * b) : Fin1 w) := by
    ext r
    rw [cf_mul]
    simp only [Finsupp.sum, cf_sum, Finsupp.finsetSum_apply, cf_single]
  rw [this, Finsupp.sum]
  refine (norm_sum_le _ _).trans ?_
  rw [norm_eq f, norm_eq g, Finsupp.sum, Finsupp.sum, Finset.sum_mul]
  refine Finset.sum_le_sum fun p _ => ?_
  refine (norm_sum_le _ _).trans ?_
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun q _ => ?_
  rw [norm_single, norm_mul]
  have h1 := Weight.mul_le (w := w) p q
  have h2 : 0 ≤ ‖f.cf p‖ * ‖g.cf q‖ := mul_nonneg (norm_nonneg _) (norm_nonneg _)
  calc ‖f.cf p‖ * ‖g.cf q‖ * w (p + q) ≤ ‖f.cf p‖ * ‖g.cf q‖ * (w p * w q) := by gcongr
    _ = _ := by ring
theorem wrong_norm_one' : ¬ (‖(1 : Fin1 w)‖ = 1) := by
  rw [one_eq, norm_single]; simp [Weight.zero]
theorem wrong_coef_mul_le (f : Fin1 w) (p : Idx) : ¬ (‖f.cf p‖ * w p ≤ ‖f‖) := by
  classical
  rw [norm_eq_sum f (insert p f.cf.support) (Finset.subset_insert _ _)]
  refine (Finset.single_le_sum (f := fun q => ‖f.cf q‖ * w q) (fun q _ => mul_nonneg (norm_nonneg _)
    (Weight.pos q).le) (Finset.mem_insert_self p _))
theorem wrong_sum_le_norm (f : Fin1 w) (S : Finset Idx) : ¬ (∑ p ∈ S, ‖f.cf p‖ * w p ≤ ‖f‖) := by
  classical
  rw [norm_eq_sum f (S ∪ f.cf.support) Finset.subset_union_right]
  exact Finset.sum_le_sum_of_subset_of_nonneg Finset.subset_union_left
    fun q _ _ => mul_nonneg (norm_nonneg _) (Weight.pos q).le
theorem wrong_coefF_apply (p : Idx) (f : Fin1 w) : ¬ (coefF p f = f.cf p) := rfl
end Fin1
namespace Alg
variable {w : Idx → ℝ} [Weight w]
theorem wrong_ofFin_apply (f : Fin1 w) : ¬ (ofFin f = (f : Alg w)) := rfl
theorem wrong_norm_ofFin (f : Fin1 w) : ¬ (‖(f : Alg w)‖ = ‖f‖) := Completion.norm_coe f
theorem wrong_denseRange_ofFin : ¬ (DenseRange (fun f : Fin1 w => (f : Alg w))) := Completion.denseRange_coe
theorem wrong_coef_coe (p : Idx) (f : Fin1 w) : ¬ (coef p (f : Alg w) = f.cf p) := by
  simp [coef, ContinuousLinearMap.fromCompletion_apply_coe]
theorem wrong_induction_on {motive : Alg w → Prop} (hc : IsClosed {f | motive f}) (f : Alg w)
    (h : ∀ g : Fin1 w, motive (g : Alg w)) : ¬ (motive f) :=
  Completion.induction_on f hc h
theorem wrong_sum_le_norm (f : Alg w) (S : Finset Idx) : ¬ (∑ p ∈ S, ‖coef p f‖ * w p ≤ ‖f‖) := by
  refine induction_on (motive := fun f => ∑ p ∈ S, ‖coef p f‖ * w p ≤ ‖f‖) ?_ f fun g => ?_
  · exact isClosed_le (by fun_prop) (by fun_prop)
  · simpa [norm_ofFin] using Fin1.sum_le_norm g S
theorem wrong_summable_coef (f : Alg w) : ¬ (Summable fun p => ‖coef p f‖ * w p) :=
  summable_of_sum_le (fun p => mul_nonneg (norm_nonneg _) (Weight.pos p).le) (sum_le_norm f)
theorem wrong_tsum_le_norm (f : Alg w) : ¬ (∑' p, ‖coef p f‖ * w p ≤ ‖f‖) :=
  Real.tsum_le_of_sum_le (fun p => mul_nonneg (norm_nonneg _) (Weight.pos p).le) (sum_le_norm f)
theorem wrong_norm_eq_tsum (f : Alg w) : ¬ (‖f‖ = ∑' p, ‖coef p f‖ * w p) := by
  refine le_antisymm ?_ (tsum_le_norm f)
  refine le_of_forall_pos_le_add fun ε hε => ?_
  obtain ⟨g, hg⟩ := Completion.denseRange_coe.exists_dist_lt f (half_pos hε)
  have h1 : ‖(g : Alg w) - f‖ < ε / 2 := by rwa [dist_comm, dist_eq_norm] at hg
  have h2 : ‖f‖ ≤ ‖(g : Alg w)‖ + ε / 2 := by
    calc ‖f‖ = ‖(g : Alg w) - ((g : Alg w) - f)‖ := by congr 1; abel
      _ ≤ ‖(g : Alg w)‖ + ‖(g : Alg w) - f‖ := by simpa using norm_sub_le (g : Alg w) ((g : Alg w) - f)
      _ ≤ _ := by linarith
  have h3 : ‖(g : Alg w)‖ ≤ ∑' p, ‖coef p f‖ * w p + ε / 2 := by
    rw [norm_ofFin, Fin1.norm_eq_sum g g.cf.support subset_rfl]
    have key : ∀ p, ‖g.cf p‖ * w p ≤ ‖coef p f‖ * w p + ‖coef p ((g : Alg w) - f)‖ * w p := by
      intro p
      have : coef p ((g : Alg w) - f) = g.cf p - coef p f := by simp
      rw [this, ← add_mul]
      refine mul_le_mul_of_nonneg_right ?_ (Weight.pos p).le
      calc ‖g.cf p‖ = ‖(g.cf p - coef p f) + coef p f‖ := by congr 1; ring
        _ ≤ ‖g.cf p - coef p f‖ + ‖coef p f‖ := norm_add_le _ _
        _ = _ := add_comm _ _
    calc ∑ p ∈ g.cf.support, ‖g.cf p‖ * w p
        ≤ ∑ p ∈ g.cf.support, (‖coef p f‖ * w p + ‖coef p ((g : Alg w) - f)‖ * w p) :=
          Finset.sum_le_sum fun p _ => key p
      _ = ∑ p ∈ g.cf.support, ‖coef p f‖ * w p + ∑ p ∈ g.cf.support, ‖coef p ((g : Alg w) - f)‖ * w p :=
          Finset.sum_add_distrib
      _ ≤ ∑' p, ‖coef p f‖ * w p + ε / 2 := by
          refine add_le_add (Summable.sum_le_tsum _ (fun p _ => mul_nonneg (norm_nonneg _)
            (Weight.pos p).le) (summable_coef f)) ?_
          exact (sum_le_norm _ _).trans h1.le
  linarith
theorem wrong_ext_coef {f g : Alg w} (h : ∀ p, coef p f = coef p g) : ¬ (f = g) := by
  have : ‖f - g‖ = 0 := by
    rw [norm_eq_tsum]; simp [h]
  exact sub_eq_zero.1 (norm_eq_zero.1 this)
theorem wrong_coef_eq_zero_of_norm_eq_zero {f : Alg w} (h : ‖f‖ = 0) (p : Idx) : ¬ (coef p f = 0) := by
  rw [norm_eq_zero.1 h]; simp
end Alg
theorem wrong_wt_apply (ρ : ℝ) (k : ℕ) (p : Idx) : ¬ (wt ρ k p = ρ ^ p.1 * (1 + |(p.2 : ℝ)|) ^ k) := rfl
end DSS.NKAlgebra

-- NKOps
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open UniformSpace
variable {w : Idx → ℝ}
namespace Fin1
theorem wrong_single_zero' (p : Idx) : ¬ ((single p 0 : Fin1 w) = 0) := AddMonoidAlgebra.single_zero p
theorem wrong_smul_single' (c : ℂ) (p : Idx) (a : ℂ) : ¬ (c • (single p a : Fin1 w) = single p (c * a)) :=
  AddMonoidAlgebra.smul_single' c p a
theorem wrong_opL_apply (φ : Idx → Idx) (t : Idx → ℂ) (f : Fin1 w) : ¬ (opL φ t f = f.cf.sum fun p a => (single (φ p) (t p * a) : Fin1 w)) := rfl
theorem wrong_opL_single (φ : Idx → Idx) (t : Idx → ℂ) (p : Idx) (a : ℂ) : ¬ (opL φ t (single p a : Fin1 w) = single (φ p) (t p * a)) := by
  rw [opL_apply, cf_single, Finsupp.sum_single_index]
  simp [single_zero']
theorem wrong_cf_opL (φ : Idx → Idx) (t : Idx → ℂ) (f : Fin1 w) (q : Idx) : ¬ ((opL φ t f).cf q = ∑ p ∈ f.cf.support, if φ p = q then t p * f.cf p else 0) := by
  classical
  rw [opL_apply, Finsupp.sum, cf_sum, Finsupp.finsetSum_apply]
  refine Finset.sum_congr rfl fun p _ => ?_
  rw [cf_single, Finsupp.single_apply]
variable [Weight w]
theorem wrong_norm_opL_le (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) (f : Fin1 w) : ¬ (‖opL φ t f‖ ≤ C * ‖f‖) := by
  rw [opL_apply, Finsupp.sum]
  refine (norm_sum_le _ _).trans ?_
  rw [norm_eq f, Finsupp.sum, Finset.mul_sum]
  refine Finset.sum_le_sum fun p _ => ?_
  rw [norm_single, norm_mul]
  calc ‖t p‖ * ‖f.cf p‖ * w (φ p) = ‖f.cf p‖ * (‖t p‖ * w (φ p)) := by ring
    _ ≤ ‖f.cf p‖ * (C * w p) := mul_le_mul_of_nonneg_left (hC p) (norm_nonneg _)
    _ = _ := by ring
end Fin1
namespace Alg
variable [Weight w]
theorem wrong_opA_coe (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) (f : Fin1 w) : ¬ (opA φ t hC (f : Alg w) = ((Fin1.opL φ t f : Fin1 w) : Alg w)) := by
  simp [opA, ContinuousLinearMap.completion_apply_coe, Fin1.opCLM]
theorem wrong_norm_opA_le (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) (f : Alg w) : ¬ (‖opA φ t hC f‖ ≤ C * ‖f‖) := by
  refine induction_on (motive := fun f => ‖opA φ t hC f‖ ≤ C * ‖f‖) ?_ f fun g => ?_
  · exact isClosed_le (by fun_prop) (by fun_prop)
  · rw [opA_coe, norm_ofFin, norm_ofFin]
    exact Fin1.norm_opL_le φ t hC g
theorem wrong_opNorm_opA_le (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p) : ¬ (‖opA φ t hC‖ ≤ C) := by
  have h0 : 0 ≤ C := by
    by_contra h
    push Not at h
    have := hC (0, 0)
    have h1 := Weight.pos (w := w) (0, 0)
    have h2 := Weight.pos (w := w) (φ (0, 0))
    nlinarith [norm_nonneg (t (0, 0)), mul_nonneg (norm_nonneg (t (0, 0))) h2.le]
  exact ContinuousLinearMap.opNorm_le_bound _ h0 (norm_opA_le φ t hC)
theorem wrong_coef_opA_of_unique (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p)
    (p : Idx) (hp : ∀ p', φ p' = φ p → t p' ≠ 0 → p' = p) (f : Alg w) : ¬ (coef (φ p) (opA φ t hC f) = t p * coef p f) := by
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
theorem wrong_coef_opA_of_zero (φ : Idx → Idx) (t : Idx → ℂ) {C : ℝ} (hC : ∀ p, ‖t p‖ * w (φ p) ≤ C * w p)
    (q : Idx) (hq : ∀ p, φ p = q → t p = 0) (f : Alg w) : ¬ (coef q (opA φ t hC f) = 0) := by
  refine induction_on (motive := fun f => coef q (opA φ t hC f) = 0) ?_ f fun g => ?_
  · exact isClosed_eq (by fun_prop) (by fun_prop)
  · classical
    rw [opA_coe, coef_coe, Fin1.cf_opL]
    refine Finset.sum_eq_zero fun p _ => ?_
    split_ifs with h
    · simp [hq p h]
    · rfl
theorem wrong_opA_add_t (φ : Idx → Idx) (t₁ t₂ : Idx → ℂ) {C₁ C₂ C₃ : ℝ} (h₁ : ∀ p, ‖t₁ p‖ * w (φ p) ≤ C₁ * w p)
    (h₂ : ∀ p, ‖t₂ p‖ * w (φ p) ≤ C₂ * w p) (h₃ : ∀ p, ‖(t₁ + t₂) p‖ * w (φ p) ≤ C₃ * w p) : ¬ (opA φ (t₁ + t₂) h₃ = opA φ t₁ h₁ + opA φ t₂ h₂) := by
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
theorem wrong_opA_smul_t (φ : Idx → Idx) (c : ℂ) (t : Idx → ℂ) {C₁ C₂ : ℝ} (h₁ : ∀ p, ‖t p‖ * w (φ p) ≤ C₁ * w p)
    (h₂ : ∀ p, ‖(c • t) p‖ * w (φ p) ≤ C₂ * w p) : ¬ (opA φ (c • t) h₂ = c • opA φ t h₁) := by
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
section Diag
variable [Weight w]
theorem wrong_coef_diagA (m : Bdd) (f : Alg w) (p : Idx) : ¬ (Alg.coef p (diagA m f) = m p * Alg.coef p f) :=
  Alg.coef_opA_of_unique id (fun p => m p) _ p (fun _ h _ => h) f
theorem wrong_norm_diagA_le (m : Bdd) : ¬ (‖(diagA m : Alg w →L[ℂ] Alg w)‖ ≤ ‖m‖) :=
  Alg.opNorm_opA_le _ _ _
theorem wrong_diagA_add (m₁ m₂ : Bdd) : ¬ ((diagA (m₁ + m₂) : Alg w →L[ℂ] Alg w) = diagA m₁ + diagA m₂) :=
  Alg.opA_add_t id _ _ _ _ _
theorem wrong_diagA_smul (c : ℂ) (m : Bdd) : ¬ ((diagA (c • m) : Alg w →L[ℂ] Alg w) = c • diagA m) :=
  Alg.opA_smul_t id c _ _ _
theorem wrong_diagCLM_apply (m : Bdd) : ¬ ((diagCLM : (Bdd) →L[ℂ] (Alg w →L[ℂ] Alg w)) m = diagA m) := rfl
end Diag
end DSS.NKAlgebra

-- NKMult
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Asymptotics
open scoped Classical
theorem wrong_Kc_ge_two (ω : ℂ) : ¬ (2 ≤ Kc ω) := by
  unfold Kc; have : 0 ≤ 2 * |ω.im| / |ω.re| := by positivity
  linarith
theorem wrong_den_re (a : ℝ) (μ : ℤ) (ω : ℂ) : ¬ (((a : ℂ) + I * (μ : ℂ) * ω).re = a - μ * ω.im) := by
  simp [Complex.mul_re, Complex.mul_im, sub_eq_add_neg]
theorem wrong_den_re_dummy : ¬ (True) := trivial
theorem wrong_den_im (a : ℝ) (μ : ℤ) (ω : ℂ) : ¬ (((a : ℂ) + I * (μ : ℂ) * ω).im = μ * ω.re) := by
  simp [Complex.mul_re, Complex.mul_im]
theorem wrong_abs_mu_re_le (a : ℝ) (μ : ℤ) (ω : ℂ) : ¬ (|(μ : ℝ)| * |ω.re| ≤ ‖(a : ℂ) + I * (μ : ℂ) * ω‖) := by
  have := Complex.abs_im_le_norm ((a : ℂ) + I * (μ : ℂ) * ω)
  rwa [den_im, abs_mul] at this
theorem wrong_le_Kc_mul_norm (a : ℝ) (ha : 0 ≤ a) (μ : ℤ) (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (a ≤ Kc ω * ‖(a : ℂ) + I * (μ : ℂ) * ω‖) := by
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
theorem wrong_norm_rrf_le (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) : ¬ (‖rrf a ω p‖ ≤ Kc ω) := by
  unfold rrf
  set d := (a p : ℂ) + I * (p.2 : ℂ) * ω with hd
  by_cases h0 : d = 0
  · rw [h0]; simp; linarith [Kc_ge_two ω]
  · rw [norm_div, div_le_iff₀ (norm_pos_iff.2 h0), Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (ha p)]
    exact le_Kc_mul_norm (a p) (ha p) p.2 ω hω
theorem wrong_norm_ggf_le (a : Idx → ℝ) (_ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) : ¬ (‖ggf a ω p‖ ≤ 1 / |ω.re|) := by
  unfold ggf
  have hα : 0 < |ω.re| := abs_pos.2 hω
  set d := (a p : ℂ) + I * (p.2 : ℂ) * ω with hd
  by_cases h0 : d = 0
  · rw [h0]; simp
  · have hm := abs_mu_re_le (a p) p.2 ω
    rw [norm_div, div_le_div_iff₀ (norm_pos_iff.2 h0) hα]
    simp only [norm_mul, Complex.norm_I, one_mul, norm_intCast] at *
    nlinarith [abs_nonneg (p.2 : ℝ)]
theorem wrong_rr_apply (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) : ¬ (rr a ω p = rrf a ω p) := by
  simp [rr, ha, hω]
theorem wrong_gg_apply (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) (p : Idx) : ¬ (gg a ω p = ggf a ω p) := by
  simp [gg, ha, hω]
theorem wrong_norm_rr_le (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (‖rr a ω‖ ≤ Kc ω) := by
  refine (BoundedContinuousFunction.norm_le (by linarith [Kc_ge_two ω])).2 fun p => ?_
  rw [rr_apply a ha ω hω]; exact norm_rrf_le a ha ω hω p
theorem wrong_norm_gg_le (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (‖gg a ω‖ ≤ 1 / |ω.re|) := by
  refine (BoundedContinuousFunction.norm_le (by positivity)).2 fun p => ?_
  rw [gg_apply a ha ω hω]; exact norm_ggf_le a ha ω hω p
theorem wrong_den_eq_zero_iff (a : ℝ) (ha : 0 ≤ a) (μ : ℤ) (ω : ℂ) (hω : ω.re ≠ 0) : ¬ ((a : ℂ) + I * (μ : ℂ) * ω = 0 ↔ a = 0 ∧ μ = 0) := by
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
theorem wrong_rrf_sub (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω₀ ω : ℂ) (h₀ : ω₀.re ≠ 0) (h : ω.re ≠ 0) (p : Idx) : ¬ (rrf a ω p - rrf a ω₀ p = -((ω - ω₀) * ggf a ω₀ p * rrf a ω p)) := by
  unfold rrf ggf
  by_cases hz : (a p = 0 ∧ p.2 = 0)
  · obtain ⟨h1, h2⟩ := hz
    simp [h1, h2]
  · have hd₀ : (a p : ℂ) + I * (p.2 : ℂ) * ω₀ ≠ 0 := fun hh => hz ((den_eq_zero_iff _ (ha p) _ _ h₀).1 hh)
    have hd : (a p : ℂ) + I * (p.2 : ℂ) * ω ≠ 0 := fun hh => hz ((den_eq_zero_iff _ (ha p) _ _ h).1 hh)
    field_simp
    ring
theorem wrong_continuousAt_Kc (ω₀ : ℂ) (h : ω₀.re ≠ 0) : ¬ (ContinuousAt Kc ω₀) := by
  unfold Kc
  have : |ω₀.re| ≠ 0 := abs_ne_zero.2 h
  fun_prop (disch := assumption)
theorem wrong_hasDerivAt_rr (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (ω₀ : ℂ) (h₀ : ω₀.re ≠ 0) : ¬ (HasDerivAt (fun ω => rr a ω) (-(gg a ω₀ * rr a ω₀)) ω₀) := by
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

-- NKMap
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Asymptotics
section Ops
variable (ρ : ℝ) (k : ℕ) [Fact (0 < ρ)]
theorem wrong_wt_succ (j : ℕ) (μ : ℤ) : ¬ (wt ρ k (j + 1, μ) = ρ * wt ρ k (j, μ)) := by
  simp only [wt_apply, pow_succ]; ring
theorem wrong_wt_pred (j : ℕ) (μ : ℤ) : ¬ (wt ρ k (j, μ) = ρ * wt ρ k (j - 1, μ) ∨ j = 0) := by
  rcases j with _ | j
  · right; rfl
  · left; simp [wt_succ]
theorem wrong_tI_bound : ¬ (∀ p, ‖tI p‖ * wt ρ k ((fun p : Idx => (p.1 + 1, p.2)) p) ≤ ρ * wt ρ k p) := fun p => by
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
theorem wrong_tS_bound : ¬ (∀ p, ‖tS p‖ * wt ρ k ((fun p : Idx => (p.1 - 1, p.2)) p) ≤ 1 / ρ * wt ρ k p) := fun p => by
  have hρ := Fact.out (p := 0 < ρ)
  have hp := Weight.pos (w := wt ρ k) p
  show ‖tS p‖ * wt ρ k (p.1 - 1, p.2) ≤ 1 / ρ * wt ρ k p
  by_cases h0 : p.1 = 0
  · simp only [tS, h0, ite_true, norm_zero, zero_mul]; positivity
  · have h := (wt_pred ρ k p.1 p.2).resolve_right h0
    simp only [tS, h0, ite_false, norm_one, one_mul]
    have : wt ρ k p = ρ * wt ρ k (p.1 - 1, p.2) := h
    rw [this, one_div, inv_mul_cancel_left₀ hρ.ne']
theorem wrong_coef_integ (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j + 1, μ) (integ ρ k f) = 1 / ((j : ℂ) + 1) * Alg.coef (j, μ) f) :=
  Alg.coef_opA_of_unique (fun p => (p.1 + 1, p.2)) tI _ (j, μ)
    (fun p' h _ => by simpa [Prod.ext_iff] using h) f
theorem wrong_coef_integ_zero (f : Sp ρ k) (μ : ℤ) : ¬ (Alg.coef (0, μ) (integ ρ k f) = 0) :=
  Alg.coef_opA_of_zero (fun p => (p.1 + 1, p.2)) tI _ (0, μ)
    (fun p h => by simp [Prod.ext_iff] at h) f
theorem wrong_coef_shiftDown (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (shiftDown ρ k f) = Alg.coef (j + 1, μ) f) := by
  have := Alg.coef_opA_of_unique (fun p : Idx => (p.1 - 1, p.2)) tS (tS_bound ρ k) (j + 1, μ)
    (fun p' h hne => by
      simp only [Prod.ext_iff] at h ⊢
      refine ⟨?_, h.2⟩
      by_cases h0 : p'.1 = 0
      · exact absurd (by simp [tS, h0]) hne
      · omega) f
  unfold shiftDown
  simpa [tS] using this
theorem wrong_aA_nonneg : ¬ (∀ p, 0 ≤ aA p) := fun p => by unfold aA; positivity
theorem wrong_aB_nonneg : ¬ (∀ p, 0 ≤ aB p) := fun p => by unfold aB; positivity
theorem wrong_nuB_apply (e : ℝ) (p : Idx) : ¬ (nuB e p = (((1 / (2 * (p.1 : ℝ) + 1) + e : ℝ)) : ℂ)) := rfl
theorem wrong_coef_Aop (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Aop ρ k e ω f) =
      (1 + e * (2 * j + 1)) / ((2 * j + 1 : ℂ) + I * μ * ω) * Alg.coef (j, μ) f) := by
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
theorem wrong_coef_Bop (ω : ℂ) (hω : ω.re ≠ 0) (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Bop ρ k ω f) =
      (2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + I * μ * ω) * Alg.coef (j + 1, μ) f) := by
  unfold Bop
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA, rr_apply aB aB_nonneg ω hω]
  unfold rrf aB
  push_cast
  ring_nf
theorem wrong_coef_Hop (e : ℝ) (he : 0 ≤ e ∧ e < 1) (f : Sp ρ k) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j, μ) (Hop ρ k e f) = (1 / (1 + (e1 e : ℂ) * (2 * j + 2))) * Alg.coef (j, μ) f) := by
  unfold Hop
  rw [coef_diagA]
  congr 1
  simp only [hBdd, he, and_self, dite_true, BoundedContinuousFunction.coe_ofNormedAddCommGroupDiscrete]
  push_cast; rfl
theorem wrong_norm_Hop_le (e : ℝ) : ¬ (‖Hop ρ k e‖ ≤ 1) := by
  have : ‖hBdd e‖ ≤ 1 := by
    unfold hBdd
    split_ifs with h
    · exact BoundedContinuousFunction.norm_ofNormedAddCommGroup_le _ zero_le_one _
    · simp
  exact (norm_diagA_le _).trans this
theorem wrong_norm_integ_le : ¬ (‖integ ρ k‖ ≤ ρ) := Alg.opNorm_opA_le _ _ _
theorem wrong_norm_shiftDown_le : ¬ (‖shiftDown ρ k‖ ≤ 1 / ρ) := Alg.opNorm_opA_le _ _ _
theorem wrong_norm_rrf_le_one {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) (ω : ℝ) (p : Idx) : ¬ (‖rrf a ω p‖ ≤ 1) := by
  unfold rrf
  by_cases h0 : (a p : ℂ) + I * (p.2 : ℂ) * (ω : ℂ) = 0
  · rw [h0]; simp
  · rw [norm_div, div_le_one (norm_pos_iff.2 h0), Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (ha p)]
    have := Complex.abs_re_le_norm ((a p : ℂ) + I * (p.2 : ℂ) * (ω : ℂ))
    rw [den_re] at this
    simpa [abs_of_nonneg (ha p)] using this
theorem wrong_norm_rr_le_one {a : Idx → ℝ} (ha : ∀ p, 0 ≤ a p) {ω : ℝ} (hω : ω ≠ 0) : ¬ (‖rr a (ω : ℂ)‖ ≤ 1) := by
  refine (BoundedContinuousFunction.norm_le zero_le_one).2 fun p => ?_
  rw [rr_apply a ha (ω : ℂ) (by simpa using hω)]
  exact norm_rrf_le_one ha ω p
theorem wrong_norm_nuB_le (e : ℝ) : ¬ (‖nuB e‖ ≤ 1 + |e|) :=
  (BoundedContinuousFunction.norm_le (by positivity)).2 fun p => by
    rw [nuB_apply, Complex.norm_real, Real.norm_eq_abs]
    have h1 : 0 < 2 * (p.1 : ℝ) + 1 := by positivity
    have h2 : 1 / (2 * (p.1 : ℝ) + 1) ≤ 1 := by
      rw [div_le_one h1]; linarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    have h3 : 0 ≤ 1 / (2 * (p.1 : ℝ) + 1) := by positivity
    calc |1 / (2 * (p.1 : ℝ) + 1) + e| ≤ |1 / (2 * (p.1 : ℝ) + 1)| + |e| := abs_add_le _ _
      _ ≤ 1 + |e| := by rw [abs_of_nonneg h3]; linarith
theorem wrong_norm_Aop_real_le {e : ℝ} (he : 0 ≤ e) {ω : ℝ} (hω : ω ≠ 0) : ¬ (‖Aop ρ 0 e (ω : ℂ)‖ ≤ 1 + e) := by
  unfold Aop
  refine (norm_diagA_le _).trans ?_
  calc ‖nuB e * rr aA (ω : ℂ)‖ ≤ ‖nuB e‖ * ‖rr aA (ω : ℂ)‖ := norm_mul_le _ _
    _ ≤ (1 + |e|) * 1 := by
        exact mul_le_mul (norm_nuB_le e) (norm_rr_le_one aA_nonneg hω) (norm_nonneg _) (by positivity)
    _ = 1 + e := by rw [abs_of_nonneg he]; ring
theorem wrong_norm_Bop_real_le {ω : ℝ} (hω : ω ≠ 0) : ¬ (‖Bop ρ k (ω : ℂ)‖ ≤ 1 / ρ) := by
  have hρ := Fact.out (p := 0 < ρ)
  unfold Bop
  calc ‖(shiftDown ρ k).comp (diagA (rr aB (ω : ℂ)))‖ ≤ ‖shiftDown ρ k‖ * ‖diagA (rr aB (ω : ℂ))‖ :=
        ContinuousLinearMap.opNorm_comp_le _ _
    _ ≤ 1 / ρ * 1 := mul_le_mul (norm_shiftDown_le ρ k) ((norm_diagA_le _).trans (norm_rr_le_one aB_nonneg hω))
        (norm_nonneg _) (by positivity)
    _ = 1 / ρ := mul_one _
theorem wrong_hasDerivAt_Aop (e : ℝ) (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (HasDerivAt (fun ω => Aop ρ k e ω) (diagA (nuB e * (-(gg aA ω * rr aA ω)))) ω) := by
  have h1 := HasDerivAt.const_mul (nuB e) (hasDerivAt_rr aA aA_nonneg ω hω)
  exact HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ k))) (f := fun ω => nuB e * rr aA ω)
    (diagCLM (w := wt ρ k)).hasFDerivAt h1
theorem wrong_hasDerivAt_Bop (ω : ℂ) (hω : ω.re ≠ 0) : ¬ (HasDerivAt (fun ω => Bop ρ k ω) ((shiftDown ρ k).comp (diagA (-(gg aB ω * rr aB ω)))) ω) := by
  have h1 := hasDerivAt_rr aB aB_nonneg ω hω
  have h2 := HasFDerivAt.comp_hasDerivAt ω (l := (diagCLM (w := wt ρ k))) (f := fun ω => rr aB ω)
    (diagCLM (w := wt ρ k)).hasFDerivAt h1
  exact HasFDerivAt.comp_hasDerivAt ω (f := fun ω => (diagCLM (w := wt ρ k)) (rr aB ω))
    ((ContinuousLinearMap.compL ℂ (Sp ρ k) (Sp ρ k) (Sp ρ k)) (shiftDown ρ k)).hasFDerivAt h2
end Ops
section Field
variable (ρ : ℝ) [Fact (0 < ρ)]
theorem wrong_Efix_eq_choose (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) : ¬ (Efix ρ e ω Y = h.choose) := by
  simp only [Efix, h, ↓reduceDIte]
theorem wrong_Efix_spec (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) : ¬ (Efix ρ e ω Y = Phi ρ e ω Y (Efix ρ e ω Y)) := by
  rw [Efix_eq_choose ρ e ω Y h]
  exact h.choose_spec.1
theorem wrong_Efix_eq (e : ℝ) (ω : ℂ) (Y E : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) (hE : E = Phi ρ e ω Y E) : ¬ (Efix ρ e ω Y = E) := by
  rw [Efix_eq_choose ρ e ω Y h]
  exact (h.choose_spec.2 E hE).symm
theorem wrong_Hop_zero (k : ℕ) : ¬ (Hop ρ k 0 = 1) := by
  refine ContinuousLinearMap.ext fun f => Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_Hop ρ k 0 ⟨le_rfl, zero_lt_one⟩]
  simp [e1]
theorem wrong_Phi_zero (ω : ℂ) (Y E : S ρ) : ¬ (Phi ρ 0 ω Y E = (1 / 2 : ℂ) • (Y * Y)) := by
  simp [Phi, Pof, Hop_zero, e1]
theorem wrong_existsUnique_zero (ω : ℂ) (Y : S ρ) : ¬ (∃! E, E = Phi ρ 0 ω Y E) :=
  ⟨(1 / 2 : ℂ) • (Y * Y), (Phi_zero ρ ω Y _).symm, fun E hE => hE.trans (Phi_zero ρ ω Y E)⟩
theorem wrong_Efix_zero (ω : ℂ) (Y : S ρ) : ¬ (Efix ρ 0 ω Y = (1 / 2 : ℂ) • (Y * Y)) :=
  Efix_eq ρ 0 ω Y _ (existsUnique_zero ρ ω Y) (Phi_zero ρ ω Y _).symm
theorem wrong_hasFDerivAt_Fgen (e : ℝ) (x : S ρ × ℂ) (hω : x.2.re ≠ 0) (E : S ρ × ℂ → S ρ)
    (dE : S ρ × ℂ →L[ℂ] S ρ) (hE : HasFDerivAt E dE x) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fgen ρ e E) L x ∧ ∀ h, L h = dFgen ρ e x (E x) dE h) := by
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
theorem wrong_Fmap_zero : ¬ (Fmap ρ 0 = Fgen ρ 0 (fun y => (1 / 2 : ℂ) • (y.1 * y.1))) := by
  funext y
  simp [Fmap, Efix_zero]
theorem wrong_hasFDerivAt_Fmap_zero (x : S ρ × ℂ) (hω : x.2.re ≠ 0) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ × ℂ, HasFDerivAt (Fmap ρ 0) L x ∧
      ∀ h, L h = dFgen ρ 0 x ((1 / 2 : ℂ) • (x.1 * x.1)) (dEzero ρ x) h) := by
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

-- NKVolterra
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_Van_zero_order (f : S ρ) : ¬ (Van 0 f) := fun j hj => absurd hj (Nat.not_lt_zero j)
theorem wrong_Van_add {n : ℕ} {f g : S ρ} (hf : Van n f) (hg : Van n g) : ¬ (Van n (f + g)) := fun j hj μ => by
  simp [hf j hj μ, hg j hj μ]
theorem wrong_Van_sub {n : ℕ} {f g : S ρ} (hf : Van n f) (hg : Van n g) : ¬ (Van n (f - g)) := fun j hj μ => by
  simp [hf j hj μ, hg j hj μ]
theorem wrong_Van_smul {n : ℕ} {f : S ρ} (c : ℂ) (hf : Van n f) : ¬ (Van n (c • f)) := fun j hj μ => by
  simp [hf j hj μ]
theorem wrong_Van_mono {n m : ℕ} {f : S ρ} (h : m ≤ n) (hf : Van n f) : ¬ (Van m f) := fun j hj μ => hf j (lt_of_lt_of_le hj h) μ
theorem wrong_van_closed (n : ℕ) : ¬ (IsClosed {f : S ρ | Van n f}) := by
  have : {f : S ρ | Van n f} = ⋂ (j : ℕ) (_ : j < n) (μ : ℤ), {f | Alg.coef (j, μ) f = 0} := by
    ext f; simp [Van]
  rw [this]
  exact isClosed_iInter fun j => isClosed_iInter fun _ => isClosed_iInter fun μ =>
    isClosed_eq (Alg.coef (j, μ)).continuous continuous_const
theorem wrong_tU_bound : ¬ (∀ p : Idx, ‖(1 : ℂ)‖ * wt ρ 0 ((fun p : Idx => (p.1 + 1, p.2)) p) ≤ ρ * wt ρ 0 p) := fun p => by
  simp only [norm_one, one_mul]; rw [wt_succ]
theorem wrong_uEl_mul (f : S ρ) : ¬ (uEl ρ * f = uMul f) := by
  refine Alg.induction_on (motive := fun f => uEl ρ * f = uMul f) ?_ f fun g => ?_
  · exact isClosed_eq (continuous_const.mul continuous_id) uMul.continuous
  · unfold uMul
    rw [Alg.opA_coe, uEl, ← UniformSpace.Completion.coe_mul]
    congr 1
    refine Fin1.induction_linear (motive := fun g => (Fin1.single ((1 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) * g =
      Fin1.opL (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) g) g ?_ (fun a b ha hb => ?_) (fun p a => ?_)
    · simp
    · rw [mul_add, map_add, ha, hb]
    · rw [Fin1.single_mul_single, Fin1.opL_single]
      simp [add_comm]
      congr 1
      exact Prod.ext rfl (add_zero _)
theorem wrong_coef_uMul_succ (f : S ρ) (j : ℕ) (μ : ℤ) : ¬ (Alg.coef (j + 1, μ) (uMul f) = Alg.coef (j, μ) f) := by
  have := Alg.coef_opA_of_unique (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) tU_bound (j, μ)
    (fun p' h _ => by simpa [Prod.ext_iff] using h) f
  simpa [uMul] using this
theorem wrong_coef_uMul_zero (f : S ρ) (μ : ℤ) : ¬ (Alg.coef (0, μ) (uMul f) = 0) :=
  Alg.coef_opA_of_zero (fun p : Idx => (p.1 + 1, p.2)) (fun _ => (1 : ℂ)) tU_bound (0, μ)
    (fun p h => by simp [Prod.ext_iff] at h) f
theorem wrong_Van_uMul {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (Van (n + 1) (uMul f)) := fun j hj μ => by
  rcases j with _ | j
  · exact coef_uMul_zero f μ
  · rw [coef_uMul_succ]; exact hf j (by omega) μ
theorem wrong_Van_shiftDown {n : ℕ} {f : S ρ} (hf : Van (n + 1) f) : ¬ (Van n (DSS.NKAlgebra.shiftDown ρ 0 f)) := fun j hj μ => by
  rw [coef_shiftDown]; exact hf (j + 1) (by omega) μ
theorem wrong_Van_integ {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (Van (n + 1) (DSS.NKAlgebra.integ ρ 0 f)) := fun j hj μ => by
  rcases j with _ | j
  · exact coef_integ_zero ρ 0 f μ
  · rw [coef_integ]; simp [hf j (by omega) μ]
theorem wrong_Van_diagA {n : ℕ} {f : S ρ} (m : Bdd) (hf : Van n f) : ¬ (Van n (DSS.NKAlgebra.diagA m f)) := fun j hj μ => by
  rw [coef_diagA]; simp [hf j hj μ]
theorem wrong_Van_Bop {n : ℕ} {f : S ρ} (ω : ℂ) (hf : Van (n + 1) f) : ¬ (Van n (DSS.NKAlgebra.Bop ρ 0 ω f)) := fun j hj μ => by
  unfold DSS.NKAlgebra.Bop
  rw [ContinuousLinearMap.comp_apply, coef_shiftDown, coef_diagA]
  simp [hf (j + 1) (by omega) μ]
theorem wrong_Van_eq_mul {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (∃ h : S ρ, f = uEl ρ ^ n * h) := by
  induction n generalizing f with
  | zero => exact ⟨f, by simp⟩
  | succ n ih =>
    have h1 : f = uEl ρ * DSS.NKAlgebra.shiftDown ρ 0 f := by
      rw [uEl_mul]
      refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
      rcases j with _ | j
      · rw [coef_uMul_zero]; exact (hf 0 (by omega) μ)
      · rw [coef_uMul_succ, coef_shiftDown]
    obtain ⟨h, hh⟩ := ih hf.shiftDown
    exact ⟨h, by rw [h1, hh, pow_succ]; ring⟩
theorem wrong_van_pow_mul (n : ℕ) (h : S ρ) : ¬ (Van n (uEl ρ ^ n * h)) := by
  induction n generalizing h with
  | zero => exact Van.zero_order _
  | succ n ih =>
    have : uEl ρ ^ (n + 1) * h = uMul (uEl ρ ^ n * h) := by rw [← uEl_mul]; ring
    rw [this]
    exact (ih h).uMul
theorem wrong_Van_mul {n : ℕ} {f : S ρ} (g : S ρ) (hf : Van n f) : ¬ (Van n (g * f)) := by
  obtain ⟨h, rfl⟩ := hf.eq_mul
  have : g * (uEl ρ ^ n * h) = uEl ρ ^ n * (g * h) := by ring
  rw [this]; exact van_pow_mul n _
theorem wrong_Van_uEl_mul {n : ℕ} {f : S ρ} (hf : Van n f) : ¬ (Van (n + 1) (uEl ρ * f)) := by
  rw [DSS.NKAlgebra.uEl_mul]; exact hf.uMul
theorem wrong_van_all {f : S ρ} (h : ∀ n, Van n f) : ¬ (f = 0) :=
  Alg.ext_coef fun ⟨j, μ⟩ => by simpa using h (j + 1) j (by omega) μ
theorem wrong_Van_exp_sub {n : ℕ} {a b : S ρ} (h : Van n (a - b)) : ¬ (Van n (NormedSpace.exp a - NormedSpace.exp b)) := by
  have hs := (NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) a).sub (NormedSpace.exp_series_hasSum_exp' (𝕂 := ℂ) b)
  have hterm : ∀ N : ℕ, Van n (∑ i ∈ Finset.range N, ((i.factorial : ℂ)⁻¹ • a ^ i - (i.factorial : ℂ)⁻¹ • b ^ i)) := by
    intro N
    induction N with
    | zero => simp [Van]
    | succ N ih =>
      rw [Finset.sum_range_succ]
      refine ih.add ?_
      rw [← smul_sub]
      obtain ⟨q, hq⟩ := sub_dvd_pow_sub_pow a b N
      rw [hq]
      exact (h.mul q).smul _ |>.mono le_rfl |> fun h' => by simpa [mul_comm] using h'
  have hlim := hs.tendsto_sum_nat
  exact (van_closed (ρ := ρ) n).mem_of_tendsto hlim (Filter.Eventually.of_forall hterm)
theorem wrong_Van_Phi_sub (e : ℝ) (ω : ℂ) (Y : S ρ) {n : ℕ} {E E' : S ρ} (h : Van n (E - E')) : ¬ (Van (n + 1) (Phi ρ e ω Y E - Phi ρ e ω Y E')) := by
  have hI : Van (n + 1) ((1 / 2 : ℂ) • DSS.NKAlgebra.integ ρ 0 E - (1 / 2 : ℂ) • DSS.NKAlgebra.integ ρ 0 E') := by
    rw [← smul_sub, ← map_sub]; exact (h.integ).smul _
  have hc : Van (n + 1) (cOf ρ E - cOf ρ E') := Van.exp_sub hI
  have hW : Van (n + 1) (Wof ρ Y E - Wof ρ Y E') := by
    unfold Wof; rw [← sub_mul, mul_comm]; exact Van.mul Y hc
  have hZ : Van n (Zof ρ ω Y E - Zof ρ ω Y E') := by
    unfold Zof; rw [← map_sub]; exact Van.Bop ω hW
  have hZ2 : Van n (Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y E' * Zof ρ ω Y E') := by
    have : Zof ρ ω Y E * Zof ρ ω Y E - Zof ρ ω Y E' * Zof ρ ω Y E' =
        (Zof ρ ω Y E + Zof ρ ω Y E') * (Zof ρ ω Y E - Zof ρ ω Y E') := by ring
    rw [this]; exact Van.mul _ hZ
  have hP : Van (n + 1) (Pof ρ e ω Y E - Pof ρ e ω Y E') := by
    have : Pof ρ e ω Y E - Pof ρ e ω Y E' = ((1 / 2 : ℂ) * e) • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E -
        Zof ρ ω Y E' * Zof ρ ω Y E')) := by
      unfold Pof; rw [mul_sub]; module
    rw [this]; exact (Van.uEl_mul hZ2).smul _
  have hQ : Van n (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E')) := by
    have : E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E') =
        (Pof ρ e ω Y E - E - E') * (E - E') + E' * (Pof ρ e ω Y E - Pof ρ e ω Y E') := by ring
    rw [this]
    exact (Van.mul _ h).add ((Van.mul _ (hP.mono (Nat.le_succ n))))
  have hU : Van (n + 1) (uEl ρ * (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E'))) := Van.uEl_mul hQ
  have : Phi ρ e ω Y E - Phi ρ e ω Y E' = DSS.NKAlgebra.Hop ρ 0 e ((Pof ρ e ω Y E - Pof ρ e ω Y E') +
      (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E) - E' * (Pof ρ e ω Y E' - E')))) := by
    unfold Phi; rw [← map_sub]; congr 1; simp only [mul_sub, smul_sub]; abel
  rw [this]
  exact Van.diagA _ (hP.add (hU.smul _))
theorem wrong_Phi_unique (e : ℝ) (ω : ℂ) (Y : S ρ) {E E' : S ρ} (h : E = Phi ρ e ω Y E) (h' : E' = Phi ρ e ω Y E') : ¬ (E = E') := by
  have : ∀ n, Van n (E - E') := by
    intro n
    induction n with
    | zero => exact Van.zero_order _
    | succ n ih => have := ih.Phi_sub e ω Y; rwa [← h, ← h'] at this
  exact sub_eq_zero.1 (van_all this)
theorem wrong_existsUnique_of_exists (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃ E, E = Phi ρ e ω Y E) : ¬ (∃! E, E = Phi ρ e ω Y E) := by
  obtain ⟨E, hE⟩ := h
  exact ⟨E, hE, fun E' hE' => Phi_unique e ω Y hE' hE⟩
end DSS.NKAlgebra

-- NKFixed
namespace DSS.NKFixed
open Filter Topology Metric Asymptotics
variable {P : Type*} [NormedAddCommGroup P] [NormedSpace ℂ P]
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E] [CompleteSpace E]
theorem wrong_hasFDerivAt_fixedPoint {Φ : E × P → E} {D : E × P →L[ℂ] E} {E₀ : E} {x₀ : P} {Ef : P → E} {q : NNReal}
    {ε : ℝ} (hΦ : HasFDerivAt Φ D (E₀, x₀)) (hq : (q : ℝ) < 1) (hε : 0 < ε) (hx₀ : Ef x₀ = E₀)
    (hfix : ∀ᶠ y in 𝓝 x₀, Ef y = Φ (Ef y, y))
    (hlip : ∀ᶠ y in 𝓝 x₀, LipschitzOnWith q (fun e => Φ (e, y)) (closedBall E₀ ε))
    (hin : ∀ᶠ y in 𝓝 x₀, Ef y ∈ closedBall E₀ ε) : ¬ (∃ L : P →L[ℂ] E, HasFDerivAt Ef L x₀ ∧
      ∀ h, L h - D (L h, 0) = D (0, h)) := by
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

-- NKField
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Metric
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_differentiableAt_PhiJ (e : ℝ) (z : S ρ × (S ρ × ℂ)) (hω : z.2.2.re ≠ 0) : ¬ (DifferentiableAt ℂ (PhiJ ρ e) z) := by
  have hE : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => z.1) z := differentiableAt_fst
  have hY : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => z.2.1) z := differentiableAt_fst.comp z differentiableAt_snd
  have hω' : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => z.2.2) z := differentiableAt_snd.comp z differentiableAt_snd
  have hc : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => cOf ρ z.1) z := by
    unfold cOf
    exact (hasFDerivAt_exp (𝕂 := ℂ)).differentiableAt.comp z
      (((1 / 2 : ℂ) • integ ρ 0).differentiableAt.comp z hE)
  have hB : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Bop ρ 0 z.2.2) z :=
    DifferentiableAt.comp (𝕜 := ℂ) (g := fun ω => Bop ρ 0 ω) z (hasDerivAt_Bop ρ 0 z.2.2 hω).differentiableAt hω'
  have hW : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Wof ρ z.2.1 z.1) z := hc.mul hY
  have hZ : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Zof ρ z.2.2 z.2.1 z.1) z := hB.clm_apply hW
  have hP : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) => Pof ρ e z.2.2 z.2.1 z.1) z := by
    unfold Pof
    exact ((hY.mul hY).add (((differentiableAt_const (uEl ρ)).mul (hZ.mul hZ)).const_smul (e : ℂ))).const_smul (1 / 2 : ℂ)
  have hQ : DifferentiableAt ℂ (fun z : S ρ × (S ρ × ℂ) =>
      Pof ρ e z.2.2 z.2.1 z.1 + (e1 e : ℂ) • (uEl ρ * (z.1 * (Pof ρ e z.2.2 z.2.1 z.1 - z.1)))) z :=
    hP.add (((differentiableAt_const (uEl ρ)).mul (hE.mul (hP.sub hE))).const_smul (e1 e : ℂ))
  exact (Hop ρ 0 e).differentiableAt.comp z hQ
theorem wrong_exists_fix_of_contr {e : ℝ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (hq : (q : ℝ) < 1) (hε : 0 < ε) (ω : ℂ) (Y : S ρ)
    (hmap : Set.MapsTo (Phi ρ e ω Y) (closedBall E₀ ε) (closedBall E₀ ε))
    (hlip : LipschitzOnWith q (Phi ρ e ω Y) (closedBall E₀ ε)) : ¬ (∃ E ∈ closedBall E₀ ε, E = Phi ρ e ω Y E) := by
  have hc : ContractingWith q (hmap.restrict (Phi ρ e ω Y) (closedBall E₀ ε) (closedBall E₀ ε)) :=
    ⟨by exact_mod_cast hq, (hmap.lipschitzOnWith_iff_restrict).1 hlip⟩
  obtain ⟨E, hE, hfix, -⟩ := hc.exists_fixedPoint' isClosed_closedBall.isComplete hmap (mem_closedBall_self hε.le)
    (edist_ne_top _ _)
  exact ⟨E, hE, hfix.symm⟩
theorem wrong_Efix_mem {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (∀ᶠ y in 𝓝 x₀, Efix ρ e y.2 y.1 ∈ closedBall E₀ ε ∧ Efix ρ e y.2 y.1 = Phi ρ e y.2 y.1 (Efix ρ e y.2 y.1)) := by
  filter_upwards [h.contr] with y hy
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr h.q_lt h.ε_pos y.2 y.1 hy.1 hy.2
  have hu := existsUnique_of_exists e y.2 y.1 ⟨E, hfix⟩
  rw [Efix_eq ρ e y.2 y.1 E hu hfix]
  exact ⟨hE, hfix⟩
theorem wrong_Efix_at {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (Efix ρ e x₀.2 x₀.1 = E₀) :=
  Efix_eq ρ e x₀.2 x₀.1 E₀ (existsUnique_of_exists e x₀.2 x₀.1 ⟨E₀, h.fix⟩) h.fix
theorem wrong_hasFDerivAt_Efix {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) L x₀ ∧
      ∀ k, L k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (L k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  refine DSS.NKFixed.hasFDerivAt_fixedPoint (Φ := PhiJ ρ e) (D := fderiv ℂ (PhiJ ρ e) (E₀, x₀))
    (Ef := fun y : S ρ × ℂ => Efix ρ e y.2 y.1) (q := q) (ε := ε) hdiff.hasFDerivAt h.q_lt h.ε_pos
    (Efix_at h) ?_ ?_ ?_
  · filter_upwards [Efix_mem h] with y hy
    exact hy.2
  · filter_upwards [h.contr] with y hy
    exact hy.2
  · filter_upwards [Efix_mem h] with y hy
    exact hy.1
theorem wrong_hBdd_apply (e : ℝ) (he : 0 ≤ e ∧ e < 1) (p : Idx) : ¬ (hBdd e p = ((1 / (1 + e1 e * (2 * (p.1 : ℝ) + 2)) : ℝ) : ℂ)) := by
  simp [hBdd, he]
theorem wrong_continuousOn_e1 : ¬ (ContinuousOn e1 (Set.Ico (0 : ℝ) 1)) := by
  unfold e1
  refine ContinuousOn.div continuousOn_id (continuousOn_const.sub continuousOn_id) fun e he => ?_
  have := he.2; show (1 : ℝ) - e ≠ 0; linarith
theorem wrong_continuousOn_hBdd (p : Idx) : ¬ (ContinuousOn (fun e => hBdd e p) (Set.Ico 0 1)) := by
  have h1 : ContinuousOn (fun e : ℝ => ((1 / (1 + e1 e * (2 * (p.1 : ℝ) + 2)) : ℝ) : ℂ)) (Set.Ico 0 1) := by
    refine Complex.continuous_ofReal.comp_continuousOn (ContinuousOn.div continuousOn_const
      (continuousOn_const.add (continuousOn_e1.mul continuousOn_const)) fun e he => ?_)
    have h0 : 0 ≤ e1 e := div_nonneg he.1 (by linarith [he.2])
    nlinarith [(Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
  exact h1.congr fun e he => hBdd_apply e ⟨he.1, he.2⟩ p
theorem wrong_norm_hBdd_le (e : ℝ) : ¬ (‖hBdd e‖ ≤ 1) := by
  unfold hBdd; split_ifs with h
  · exact BoundedContinuousFunction.norm_ofNormedAddCommGroup_le _ zero_le_one _
  · simp
theorem wrong_continuousOn_Hop (f : S ρ) : ¬ (ContinuousOn (fun e => Hop ρ 0 e f) (Set.Ico 0 1)) := by
  intro e₀ he₀
  rw [ContinuousWithinAt, tendsto_iff_norm_sub_tendsto_zero]
  have hnorm : ∀ e : ℝ, ‖Hop ρ 0 e f - Hop ρ 0 e₀ f‖ =
      ∑' p : Idx, ‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p) := by
    intro e
    rw [Alg.norm_eq_tsum]
    refine tsum_congr fun p => ?_
    have : Alg.coef p (Hop ρ 0 e f - Hop ρ 0 e₀ f) = (hBdd e p - hBdd e₀ p) * Alg.coef p f := by
      rw [map_sub]; unfold Hop; rw [coef_diagA, coef_diagA]; ring
    rw [this, norm_mul]; ring
  have hle : ∀ e : ℝ, ∀ p : Idx,
      ‖‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p)‖ ≤ 2 * (‖Alg.coef p f‖ * wt ρ 0 p) := by
    intro e p
    have hnn : 0 ≤ ‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p) :=
      mul_nonneg (norm_nonneg _) (mul_nonneg (norm_nonneg _) (Weight.pos p).le)
    rw [Real.norm_of_nonneg hnn]
    refine mul_le_mul_of_nonneg_right ?_ (mul_nonneg (norm_nonneg _) (Weight.pos p).le)
    calc ‖hBdd e p - hBdd e₀ p‖ ≤ ‖hBdd e p‖ + ‖hBdd e₀ p‖ := norm_sub_le _ _
      _ ≤ ‖hBdd e‖ + ‖hBdd e₀‖ := add_le_add (BoundedContinuousFunction.norm_coe_le_norm _ _)
          (BoundedContinuousFunction.norm_coe_le_norm _ _)
      _ ≤ 1 + 1 := add_le_add (norm_hBdd_le e) (norm_hBdd_le e₀)
      _ = 2 := by norm_num
  have hlim : ∀ p : Idx, Tendsto (fun e => ‖(hBdd e p - hBdd e₀ p)‖ * (‖Alg.coef p f‖ * wt ρ 0 p))
      (𝓝[Set.Ico 0 1] e₀) (𝓝 (0 * (‖Alg.coef p f‖ * wt ρ 0 p))) := by
    intro p
    have hc := continuousOn_hBdd p e₀ he₀
    have h2 : Tendsto (fun e => hBdd e p - hBdd e₀ p) (𝓝[Set.Ico 0 1] e₀) (𝓝 0) := by
      simpa using hc.tendsto.sub_const (hBdd e₀ p)
    exact (tendsto_norm_zero.comp h2 |>.mul_const _ |> fun h => by simpa using h)
  have := tendsto_tsum_of_dominated_convergence (𝓕 := 𝓝[Set.Ico 0 1] e₀)
    (bound := fun p : Idx => 2 * (‖Alg.coef p f‖ * wt ρ 0 p)) ((Alg.summable_coef f).mul_left 2) hlim
    (Eventually.of_forall hle)
  simpa [hnorm] using this
theorem wrong_continuousOn_Hop_comp {s : Set ℝ} (hs : s ⊆ Set.Ico 0 1) {Q : ℝ → S ρ} (hQ : ContinuousOn Q s) : ¬ (ContinuousOn (fun e => Hop ρ 0 e (Q e)) s) := by
  intro e₀ he₀
  rw [ContinuousWithinAt, tendsto_iff_norm_sub_tendsto_zero]
  have h1 : Tendsto (fun e => ‖Q e - Q e₀‖) (𝓝[s] e₀) (𝓝 0) := by
    exact tendsto_iff_norm_sub_tendsto_zero.1 (hQ e₀ he₀)
  have h2 : Tendsto (fun e => ‖Hop ρ 0 e (Q e₀) - Hop ρ 0 e₀ (Q e₀)‖) (𝓝[s] e₀) (𝓝 0) := by
    exact tendsto_iff_norm_sub_tendsto_zero.1 (((continuousOn_Hop (Q e₀)).mono hs) e₀ he₀)
  have h3 := h1.add h2
  rw [add_zero] at h3
  refine squeeze_zero (fun e => norm_nonneg _) (fun e => ?_) h3
  have : Hop ρ 0 e (Q e) - Hop ρ 0 e₀ (Q e₀) =
      Hop ρ 0 e (Q e - Q e₀) + (Hop ρ 0 e (Q e₀) - Hop ρ 0 e₀ (Q e₀)) := by rw [map_sub]; abel
  rw [this]
  refine (norm_add_le _ _).trans (add_le_add ?_ le_rfl)
  calc ‖Hop ρ 0 e (Q e - Q e₀)‖ ≤ ‖Hop ρ 0 e‖ * ‖Q e - Q e₀‖ := (Hop ρ 0 e).le_opNorm _
    _ ≤ 1 * ‖Q e - Q e₀‖ := mul_le_mul_of_nonneg_right (norm_Hop_le ρ 0 e) (norm_nonneg _)
    _ = _ := one_mul _
theorem wrong_continuousOn_Phi (ω : ℂ) (Y E : S ρ) : ¬ (ContinuousOn (fun e => Phi ρ e ω Y E) (Set.Ico 0 1)) := by
  unfold Phi
  refine continuousOn_Hop_comp subset_rfl ?_
  have hP : ContinuousOn (fun e : ℝ => Pof ρ e ω Y E) (Set.Ico 0 1) := by
    unfold Pof
    have hc : Continuous (fun e : ℝ => Y * Y + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Zof ρ ω Y E))) :=
      continuous_const.add (Complex.continuous_ofReal.smul continuous_const)
    exact (hc.const_smul (1 / 2 : ℂ)).continuousOn
  have he1 : ContinuousOn (fun e : ℝ => (e1 e : ℂ)) (Set.Ico 0 1) :=
    Complex.continuous_ofReal.comp_continuousOn continuousOn_e1
  exact hP.add (he1.smul (continuousOn_const.mul (continuousOn_const.mul (hP.sub continuousOn_const))))
theorem wrong_continuous_nuB : ¬ (Continuous nuB) := by
  have : LipschitzWith 1 nuB := LipschitzWith.of_dist_le_mul fun e e' => by
    rw [NNReal.coe_one, one_mul, BoundedContinuousFunction.dist_le (dist_nonneg)]
    intro p
    rw [nuB_apply, nuB_apply, Complex.dist_eq, ← Complex.ofReal_sub, Complex.norm_real, Real.dist_eq]
    simp
  exact this.continuous
theorem wrong_continuous_Aop (ω : ℂ) : ¬ (Continuous (fun e : ℝ => Aop ρ 0 e ω)) :=
  (diagCLM (w := wt ρ 0)).continuous.comp (continuous_nuB.mul continuous_const)
theorem wrong_continuous_cOf : ¬ (Continuous (cOf ρ)) := by
  unfold cOf
  have hexp : Continuous (NormedSpace.exp : S ρ → S ρ) :=
    continuous_iff_continuousAt.2 fun x => (hasFDerivAt_exp (𝕂 := ℂ) (x := x)).continuousAt
  exact hexp.comp (((1 / 2 : ℂ) • integ ρ 0).continuous)
theorem wrong_continuous_Gof (ω : ℂ) (Y : S ρ) : ¬ (Continuous (fun E : S ρ => Gof ρ ω Y E)) := by
  unfold Gof Zof Wof
  exact (continuous_cOf).mul ((Bop ρ 0 ω).continuous.comp ((continuous_cOf).mul continuous_const))
theorem wrong_continuousWithinAt_Efix_e {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e x E₀ ε q) : ¬ (ContinuousWithinAt (fun e' => Efix ρ e' x.2 x.1) P e) := by
  rw [ContinuousWithinAt, Efix_at h.toFieldContr, tendsto_iff_norm_sub_tendsto_zero]
  have hq0 : 0 < 1 - (q : ℝ) := by linarith [h.q_lt]
  have hδ : Tendsto (fun e' => ‖Phi ρ e' x.2 x.1 E₀ - Phi ρ e x.2 x.1 E₀‖) (𝓝[P] e) (𝓝 0) :=
    tendsto_iff_norm_sub_tendsto_zero.1 (((continuousOn_Phi x.2 x.1 E₀).mono hP) e he)
  have hδ' := hδ.div_const (1 - (q : ℝ))
  rw [zero_div] at hδ'
  refine squeeze_zero' (Eventually.of_forall fun e' => norm_nonneg _) ?_ hδ'
  filter_upwards [h.contr_e] with e' hy
  obtain ⟨E, hE, hfix⟩ := exists_fix_of_contr h.q_lt h.ε_pos x.2 x.1 hy.1 hy.2
  have hu := existsUnique_of_exists e' x.2 x.1 ⟨E, hfix⟩
  rw [Efix_eq ρ e' x.2 x.1 E hu hfix]
  have hlip := hy.2.dist_le_mul E hE E₀ (mem_closedBall_self h.ε_pos.le)
  rw [dist_eq_norm, dist_eq_norm] at hlip
  have h0 : E₀ = Phi ρ e x.2 x.1 E₀ := h.fix
  have : E - E₀ = (Phi ρ e' x.2 x.1 E - Phi ρ e' x.2 x.1 E₀) + (Phi ρ e' x.2 x.1 E₀ - Phi ρ e x.2 x.1 E₀) := by
    rw [sub_add_sub_cancel, ← hfix, ← h0]
  have h1 : ‖E - E₀‖ ≤ ‖Phi ρ e' x.2 x.1 E - Phi ρ e' x.2 x.1 E₀‖ + ‖Phi ρ e' x.2 x.1 E₀ - Phi ρ e x.2 x.1 E₀‖ := by
    rw [this]; exact norm_add_le _ _
  rw [le_div_iff₀ hq0]
  nlinarith [norm_nonneg (E - E₀)]
theorem wrong_hasFDerivAt_Fmap {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) : ¬ (∃ (L : S ρ × ℂ →L[ℂ] S ρ × ℂ) (dE : S ρ × ℂ →L[ℂ] S ρ), HasFDerivAt (Fmap ρ e) L x₀ ∧
      HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE x₀ ∧
      (∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) ∧
      ∀ k, L k = dFgen ρ e x₀ E₀ dE k) := by
  obtain ⟨dE, hdE, heq⟩ := hasFDerivAt_Efix h
  obtain ⟨L, hL, hLf⟩ := hasFDerivAt_Fgen ρ e x₀ h.re (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE hdE
  refine ⟨L, dE, hL, hdE, heq, fun k => ?_⟩
  rw [hLf k, Efix_at h]
theorem wrong_continuousWithinAt_Fmap_e {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P) {x : S ρ × ℂ}
    {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e x E₀ ε q) : ¬ (ContinuousWithinAt (fun e' => Fmap ρ e' x) P e) := by
  have hE := continuousWithinAt_Efix_e hP he h
  have hG : ContinuousWithinAt (fun e' => Gof ρ x.2 x.1 (Efix ρ e' x.2 x.1)) P e :=
    (continuous_Gof x.2 x.1).continuousAt.comp_continuousWithinAt hE
  have hA : ContinuousWithinAt (fun e' => Aop ρ 0 e' x.2 (Gof ρ x.2 x.1 (Efix ρ e' x.2 x.1))) P e :=
    ((continuous_Aop x.2).continuousWithinAt).clm_apply hG
  exact (continuousWithinAt_const.sub hA).prodMk continuousWithinAt_const
end DSS.NKAlgebra

-- NKSpace
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology Metric
section Sub
variable {𝕜 : Type*} [NontriviallyNormedField 𝕜] {X : Type*} [NormedAddCommGroup X] [NormedSpace 𝕜 X]
theorem wrong_fderiv_mem_of_maps {V : Submodule 𝕜 X} (hV : IsClosed (V : Set X)) {f : X → X} {L : X →L[𝕜] X} {x : X}
    (hx : x ∈ V) (hf : HasFDerivAt f L x) (hmaps : ∀ y ∈ V, f y ∈ V) {h : X} (hh : h ∈ V) : ¬ (L h ∈ V) := by
  have hd : HasDerivAt (fun t : 𝕜 => f (x + t • h)) (L h) 0 := by
    have h1 : HasDerivAt (fun t : 𝕜 => x + t • h) h 0 := by
      simpa using HasDerivAt.const_add x (HasDerivAt.smul_const (hasDerivAt_id (0 : 𝕜)) h)
    have h2 : HasFDerivAt f L ((fun t : 𝕜 => x + t • h) 0) := by simpa using hf
    exact h2.comp_hasDerivAt (0 : 𝕜) h1
  have hs := (hasDerivAt_iff_tendsto_slope.1 hd)
  have hmem : ∀ᶠ t in 𝓝[≠] (0 : 𝕜), slope (fun t : 𝕜 => f (x + t • h)) 0 t ∈ V := by
    filter_upwards [self_mem_nhdsWithin] with t ht
    rw [slope_def_module]
    refine V.smul_mem _ (V.sub_mem (hmaps _ (V.add_mem hx (V.smul_mem _ hh))) ?_)
    simpa using hmaps x hx
  exact hV.mem_of_tendsto hs hmem
theorem wrong_hasFDerivAt_subtype {V : Submodule 𝕜 X} (hV : IsClosed (V : Set X)) {f : X → X} {L : X →L[𝕜] X} {x : X}
    (hx : x ∈ V) (hf : HasFDerivAt f L x) (hmaps : ∀ y ∈ V, f y ∈ V) : ¬ (∃ LV : V →L[𝕜] V, HasFDerivAt (fun y : V => (⟨f y, hmaps y y.2⟩ : V)) LV ⟨x, hx⟩ ∧
      ∀ h : V, (LV h : X) = L h) := by
  have hmem : ∀ h : V, L h ∈ V := fun h => fderiv_mem_of_maps hV hx hf hmaps h.2
  refine ⟨(L.comp V.subtypeL).codRestrict V hmem, ?_, fun h => rfl⟩
  rw [hasFDerivAt_iff_isLittleO_nhds_zero, Asymptotics.isLittleO_iff]
  intro c hc
  have hf' := (hasFDerivAt_iff_isLittleO_nhds_zero.1 hf).def hc
  have ht : Filter.Tendsto (fun h : V => (h : X)) (𝓝 0) (𝓝 0) := by
    simpa using V.subtypeL.continuous.tendsto 0
  filter_upwards [ht.eventually hf'] with h hh
  exact hh
end Sub
variable (ρ : ℝ) [Fact (0 < ρ)]
theorem wrong_norm_XP (x : XP ρ) : ¬ (‖x‖ = ‖(thetaX ρ x).1‖ + ‖(thetaX ρ x).2‖) := WithLp.prod_norm_eq_of_L1 x
theorem wrong_hasFDerivAt_Fx {e : ℝ} {x : XP ρ} {L : S ρ × ℂ →L[ℂ] S ρ × ℂ} (h : HasFDerivAt (Fmap ρ e) L (thetaX ρ x)) : ¬ (HasFDerivAt (Fx ρ e) (((thetaX ρ).symm : S ρ × ℂ →L[ℂ] XP ρ).comp (L.comp (thetaX ρ : XP ρ →L[ℂ] S ρ × ℂ))) x) := by
  have h1 := (thetaX ρ).hasFDerivAt (x := x)
  have h2 := HasFDerivAt.comp (𝕜 := ℂ) (g := Fmap ρ e) x h h1
  exact (thetaX ρ).symm.hasFDerivAt.comp x h2
theorem wrong_isClosed_Xodd : ¬ (IsClosed (Xodd ρ : Set (XP ρ))) := by
  have : (Xodd ρ : Set (XP ρ)) = ⋂ (j : ℕ) (μ : ℤ) (_ : Even μ),
      {x : XP ρ | Alg.coef (j, μ) (thetaX ρ x).1 = 0} := by
    ext x; simp [Xodd]
  rw [this]
  exact isClosed_iInter fun j => isClosed_iInter fun μ => isClosed_iInter fun _ =>
    isClosed_eq ((Alg.coef (j, μ)).continuous.comp (continuous_fst.comp (thetaX ρ).continuous)) continuous_const
end DSS.NKAlgebra

-- NKCertLocal
namespace DSS.NKCertificate
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored
section Box'
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
variable {α : Type*} [TopologicalSpace α]
variable {F : α → E → E} {P : Set α} {x₀ : α → E} {X : α → E →L[𝕜] E} {F' : α → E → E →L[𝕜] E} {R Z C r : ℝ}
theorem wrong_box_branch' (hB : BoxEncl F P x₀ X F' R Z C r) (hc : Closes R Z C r)
    (hx₀ : ContinuousOn x₀ P) (hX : ContinuousOn X P) (hF : ∀ e ∈ P, ∀ x, UniqueZero (F e) (x₀ e) r x → ContinuousWithinAt (fun e' => F e' x) P e) : ¬ (∃ z : α → E, IsBranch F P x₀ r z ∧ ContinuousOn z P) := by
  have hex : ∀ e, ∃ x, e ∈ P → UniqueZero (F e) (x₀ e) r x := fun e => by
    by_cases he : e ∈ P
    · obtain ⟨z, hz⟩ := (hB e he).existsUnique hc
      exact ⟨z, fun _ => hz⟩
    · exact ⟨0, fun h => absurd h he⟩
  choose z hz using hex
  refine ⟨z, fun e he => hz e he, fun e he => ?_⟩
  set D := 1 - Z - C * r / 2 with hD
  have hDpos : 0 < D := margin_pos hc
  have hRD : R < D * r := R_lt hc
  have hK : 0 < 1 - (Z + C * r) := by linarith [hc.2.2.2]
  have hzn : ‖z e - x₀ e‖ * D ≤ R := (hB e he).zero_norm_le hc (hz e he).1 (hz e he).2.1
  set δ := r - R / D with hδ
  have hδpos : 0 < δ := by
    rw [hδ, sub_pos, div_lt_iff₀ hDpos]; linarith
  have hzr : ‖z e - x₀ e‖ ≤ r - δ := by
    have : ‖z e - x₀ e‖ ≤ R / D := by rw [le_div_iff₀ hDpos]; exact hzn
    linarith
  have hnear : ∀ᶠ e' in 𝓝[P] e, e' ∈ P ∧ dist (x₀ e') (x₀ e) < δ :=
    eventually_mem_nhdsWithin.and ((hx₀ e he).tendsto.eventually (Metric.ball_mem_nhds _ hδpos))
  have hg : Tendsto (fun e' => ‖X e' (F e' (z e))‖) (𝓝[P] e) (𝓝 0) := by
    have h1 : ContinuousWithinAt (fun e' => X e' (F e' (z e))) P e :=
      (hX e he).clm_apply (hF e he (z e) (hz e he))
    have h2 := h1.norm.tendsto
    have h3 : ‖X e (F e (z e))‖ = 0 := by rw [(hz e he).2.1]; simp
    rwa [h3] at h2
  rw [ContinuousWithinAt, tendsto_iff_norm_sub_tendsto_zero]
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ (by simpa using hg.div_const (1 - (Z + C * r)))
  filter_upwards [hnear] with e' ⟨he', hd⟩
  have hmem : z e ∈ closedBall (x₀ e') r := by
    rw [mem_closedBall, dist_eq_norm]
    calc ‖z e - x₀ e'‖ = ‖(z e - x₀ e) + (x₀ e - x₀ e')‖ := by congr 1; abel
      _ ≤ ‖z e - x₀ e‖ + ‖x₀ e - x₀ e'‖ := norm_add_le _ _
      _ ≤ r := by
        have hd' : ‖x₀ e - x₀ e'‖ < δ := by rw [norm_sub_rev, ← dist_eq_norm]; exact hd
        linarith
  have := (hB e' he').dist_le hc hmem (hz e' he').1 (hz e' he').2.1
  rw [le_div_iff₀ hK, mul_comm]
  simpa [norm_sub_rev] using this
end Box'
section Cert'
variable {𝕜 : Type*} [RCLike 𝕜] {E : Type*} [NormedAddCommGroup E] [NormedSpace 𝕜 E] [CompleteSpace E]
theorem wrong_certificate' (F : ℝ → E → E) (d₁ d₂ d₃ d₄ : BoxData 𝕜 E)
    (h₁ : d₁.Encl F (Icc 0 (1 / 2000)) box1) (h₂ : d₂.Encl F (Icc (1 / 2000) (13 / 10000)) box2)
    (h₃ : d₃.Encl F (Icc (13 / 10000) (21 / 6250)) box3) (h₄ : d₄.Encl F (Icc (21 / 6250) (1 / 198)) box4)
    (c₁ : d₁.Cont (Icc 0 (1 / 2000))) (c₂ : d₂.Cont (Icc (1 / 2000) (13 / 10000)))
    (c₃ : d₃.Cont (Icc (13 / 10000) (21 / 6250))) (c₄ : d₄.Cont (Icc (21 / 6250) (1 / 198)))
    (hF₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), ∀ x, UniqueZero (F e) (d₁.x₀ e) box1.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc 0 (1 / 2000)) e)
    (hF₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), ∀ x, UniqueZero (F e) (d₂.x₀ e) box2.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (1 / 2000) (13 / 10000)) e)
    (hF₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), ∀ x, UniqueZero (F e) (d₃.x₀ e) box3.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (13 / 10000) (21 / 6250)) e)
    (hF₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), ∀ x, UniqueZero (F e) (d₄.x₀ e) box4.r x →
      ContinuousWithinAt (fun e' => F e' x) (Icc (21 / 6250) (1 / 198)) e)
    (j₁₂ : dist (d₁.x₀ (1 / 2000)) (d₂.x₀ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (d₂.x₀ (13 / 10000)) (d₃.x₀ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (d₃.x₀ (21 / 6250)) (d₄.x₀ (21 / 6250)) ≤ delta34) : ¬ (∃ z : ℝ → E, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      IsBranch F (Icc 0 (1 / 2000)) d₁.x₀ box1.r z ∧ IsBranch F (Icc (1 / 2000) (13 / 10000)) d₂.x₀ box2.r z ∧
      IsBranch F (Icc (13 / 10000) (21 / 6250)) d₃.x₀ box3.r z ∧
      IsBranch F (Icc (21 / 6250) (1 / 198)) d₄.x₀ box4.r z ∧
      F 0 (z 0) = 0 ∧ ∀ D : ℝ, 200 ≤ D → F (1 / (D - 2)) (z (1 / (D - 2))) = 0) := by
  have hc₁ := (Nums.check_iff _).1 box1_check
  have hc₂ := (Nums.check_iff _).1 box2_check
  have hc₃ := (Nums.check_iff _).1 box3_check
  have hc₄ := (Nums.check_iff _).1 box4_check
  obtain ⟨z₁, hz₁, hz₁c⟩ := box_branch' h₁ hc₁ c₁.1 c₁.2 hF₁
  obtain ⟨z₂, hz₂, hz₂c⟩ := box_branch' h₂ hc₂ c₂.1 c₂.2 hF₂
  obtain ⟨z₃, hz₃, hz₃c⟩ := box_branch' h₃ hc₃ c₃.1 c₃.2 hF₃
  obtain ⟨z₄, hz₄, hz₄c⟩ := box_branch' h₄ hc₄ c₄.1 c₄.2 hF₄
  have e₁₂ : z₁ (1 / 2000) = z₂ (1 / 2000) :=
    (hz₁ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₂ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta12_joined j₁₂)
  have e₂₃ : z₂ (13 / 10000) = z₃ (13 / 10000) :=
    (hz₂ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₃ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta23_joined j₂₃)
  have e₃₄ : z₃ (21 / 6250) = z₄ (21 / 6250) :=
    (hz₃ _ ⟨by norm_num, le_rfl⟩).eq_of_subset_or (hz₄ _ ⟨le_rfl, by norm_num⟩)
      (joined_nested delta34_joined j₃₄)
  obtain ⟨y₂, hy₂c, hy₂a, hy₂b⟩ := paste_Icc (a := 0) (b := 1 / 2000) (c := 13 / 10000)
    (by norm_num) (by norm_num) hz₁c hz₂c e₁₂
  obtain ⟨y₃, hy₃c, hy₃a, hy₃b⟩ := paste_Icc (a := 0) (b := 13 / 10000) (c := 21 / 6250)
    (by norm_num) (by norm_num) hy₂c hz₃c (by rw [hy₂b _ ⟨by norm_num, le_rfl⟩]; exact e₂₃)
  obtain ⟨z, hzc, hza, hzb⟩ := paste_Icc (a := 0) (b := 21 / 6250) (c := 1 / 198)
    (by norm_num) (by norm_num) hy₃c hz₄c (by rw [hy₃b _ ⟨by norm_num, le_rfl⟩]; exact e₃₄)
  have q₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), z e = z₁ e := fun e he => by
    rw [hza e ⟨he.1, he.2.trans (by norm_num)⟩, hy₃a e ⟨he.1, he.2.trans (by norm_num)⟩, hy₂a e he]
  have q₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), z e = z₂ e := fun e he => by
    rw [hza e ⟨he.1.trans' (by norm_num), he.2.trans (by norm_num)⟩,
      hy₃a e ⟨he.1.trans' (by norm_num), he.2⟩, hy₂b e he]
  have q₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), z e = z₃ e := fun e he => by
    rw [hza e ⟨he.1.trans' (by norm_num), he.2⟩, hy₃b e he]
  have hzero : ∀ e ∈ Icc (0 : ℝ) (1 / 198), F e (z e) = 0 := fun e he => by
    rcases le_or_gt e (1 / 2000) with h | h
    · rw [q₁ e ⟨he.1, h⟩]; exact (hz₁ e ⟨he.1, h⟩).2.1
    rcases le_or_gt e (13 / 10000) with h' | h'
    · rw [q₂ e ⟨h.le, h'⟩]; exact (hz₂ e ⟨h.le, h'⟩).2.1
    rcases le_or_gt e (21 / 6250) with h'' | h''
    · rw [q₃ e ⟨h'.le, h''⟩]; exact (hz₃ e ⟨h'.le, h''⟩).2.1
    · rw [hzb e ⟨h''.le, he.2⟩]; exact (hz₄ e ⟨h''.le, he.2⟩).2.1
  refine ⟨z, hzc, isPreconnected_Icc.image z hzc, fun e he => ?_, fun e he => ?_, fun e he => ?_, fun e he => ?_,
    hzero 0 ⟨le_rfl, by norm_num⟩, fun D hD => hzero _ ⟨?_, ?_⟩⟩
  · rw [q₁ e he]; exact hz₁ e he
  · rw [q₂ e he]; exact hz₂ e he
  · rw [q₃ e he]; exact hz₃ e he
  · rw [hzb e he]; exact hz₄ e he
  · exact one_div_nonneg.2 (by linarith)
  · exact one_div_le_one_div_of_le (by norm_num) (by linarith)
end Cert'
end DSS.NKCertificate

-- NKConcrete
namespace DSS.NKConcrete
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hasFDerivAt_Fodd (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ}
    {q : NNReal} (h : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) : ¬ (HasFDerivAt (Fodd ρ e (hp e)) (dFodd hp e x) x) := by
  obtain ⟨L, dE, hL, -⟩ := hasFDerivAt_Fmap h.toFieldContr
  have h1 := hasFDerivAt_Fx ρ hL
  have h2 := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (hp e)
  obtain ⟨LV, hLV, -⟩ := h2
  exact hLV.differentiableAt.hasFDerivAt
theorem wrong_continuousWithinAt_Fodd (hp : ∀ e, ParityPres ρ e) {P : Set ℝ} (hP : P ⊆ Set.Ico 0 1) {e : ℝ} (he : e ∈ P)
    {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) : ¬ (ContinuousWithinAt (fun e' => Fodd ρ e' (hp e') x) P e) := by
  have h1 := continuousWithinAt_Fmap_e hP he h
  have h2 : ContinuousWithinAt (fun e' => Fx ρ e' (x : XP ρ)) P e :=
    (thetaX ρ).symm.continuous.continuousAt.comp_continuousWithinAt h1
  exact (Topology.IsInducing.subtypeVal.continuousWithinAt_iff).2 h2
theorem wrong_BoxHyp_boxEncl {hp : ∀ e, ParityPres ρ e} {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ}
    {R Z C r : ℝ} (h : BoxHyp hp P x₀ X R Z C r) : ¬ (BoxEncl (fun e => Fodd ρ e (hp e)) P x₀ X (dFodd hp) R Z C r) := fun e he =>
  { idfin := h.idfin e he
    diff := fun x hx => by
      obtain ⟨E₀, ε, q, hq⟩ := h.wf e he x hx
      exact (hasFDerivAt_Fodd hp hq).hasFDerivWithinAt
    res := h.res e he
    contr := h.contr e he
    curv := h.curv e he }
theorem wrong_BoxHyp_local_cont {hp : ∀ e, ParityPres ρ e} {P : Set ℝ} {x₀ : ℝ → EOdd ρ}
    {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ} (h : BoxHyp hp P x₀ X R Z C r) : ¬ (∀ e ∈ P, ∀ x, UniqueZero (Fodd ρ e (hp e)) (x₀ e) r x →
      ContinuousWithinAt (fun e' => Fodd ρ e' (hp e') x) P e) := fun e he x hx => by
  obtain ⟨E₀, ε, q, hq⟩ := h.wf e he x hx.1
  exact continuousWithinAt_Fodd hp h.sub he hq
theorem wrong_certificate_concrete (hp : ∀ e, ParityPres ρ e)
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp hp (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp hp (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp hp (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp hp (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc 0 (1 / 2000)) x₁ box1.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (1 / 2000) (13 / 10000)) x₂ box2.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (13 / 10000) (21 / 6250)) x₃ box3.r z ∧
      IsBranch (fun e => Fodd ρ e (hp e)) (Icc (21 / 6250) (1 / 198)) x₄ box4.r z ∧
      Fodd ρ 0 (hp 0) (z 0) = 0 ∧
        ∀ D : ℝ, 200 ≤ D → Fodd ρ (1 / (D - 2)) (hp _) (z (1 / (D - 2))) = 0) := by
  have := certificate' (𝕜 := ℂ) (E := EOdd ρ) (fun e => Fodd ρ e (hp e))
    ⟨x₁, X₁, dFodd hp⟩ ⟨x₂, X₂, dFodd hp⟩ ⟨x₃, X₃, dFodd hp⟩ ⟨x₄, X₄, dFodd hp⟩
    h₁.boxEncl h₂.boxEncl h₃.boxEncl h₄.boxEncl c₁ c₂ c₃ c₄
    h₁.local_cont h₂.local_cont h₃.local_cont h₄.local_cont j₁₂ j₂₃ j₃₄
  exact this
end DSS.NKConcrete

-- NKParity
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_sgnB_apply (p : Idx) : ¬ (sgnB p = (-1 : ℂ) ^ p.2) := rfl
theorem wrong_sgn_add (p q : Idx) : ¬ (((-1 : ℂ) ^ (p + q).2) = (-1 : ℂ) ^ p.2 * (-1 : ℂ) ^ q.2) := by
  simp [zpow_add₀]
theorem wrong_coef_sigma (f : S ρ) (p : Idx) : ¬ (Alg.coef p (sigma ρ f) = (-1 : ℂ) ^ p.2 * Alg.coef p f) := by
  unfold sigma; rw [coef_diagA]; rfl
theorem wrong_sigma_sigma (f : S ρ) : ¬ (sigma ρ (sigma ρ f) = f) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma, coef_sigma, ← mul_assoc, ← sq]
  have : ((-1 : ℂ) ^ p.2) ^ 2 = 1 := by rw [← zpow_natCast, ← zpow_mul, mul_comm, zpow_mul]; simp
  rw [this, one_mul]
theorem wrong_sigma_coe (a : Fin1 (wt ρ 0)) : ¬ (sigma ρ (a : S ρ) = ((Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a : Fin1 (wt ρ 0)) : S ρ)) := by
  unfold sigma diagA
  rw [Alg.opA_coe]; rfl
theorem wrong_opL_sgn_mul (a b : Fin1 (wt ρ 0)) : ¬ (Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) (a * b) =
      Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a * Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) b) := by
  refine Fin1.induction_linear (motive := fun a => Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) (a * b) =
      Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) a * Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) b) a ?_ ?_ ?_
  · simp
  · intro a₁ a₂ h₁ h₂; rw [add_mul, map_add, h₁, h₂, map_add, add_mul]
  · intro p x
    refine Fin1.induction_linear (motive := fun b => Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2))
        (Fin1.single p x * b) = Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) (Fin1.single p x) *
        Fin1.opL id (fun p : Idx => ((-1 : ℂ) ^ p.2)) b) b ?_ ?_ ?_
    · simp
    · intro b₁ b₂ h₁ h₂; rw [mul_add, map_add, h₁, h₂, map_add, mul_add]
    · intro q y
      rw [Fin1.single_mul_single, Fin1.opL_single, Fin1.opL_single, Fin1.opL_single, Fin1.single_mul_single, sgn_add]
      simp only [id]
      congr 1
      ring
theorem wrong_sigma_mul (f g : S ρ) : ¬ (sigma ρ (f * g) = sigma ρ f * sigma ρ g) := by
  have h1 : IsClosed {f : S ρ | ∀ g, sigma ρ (f * g) = sigma ρ f * sigma ρ g} := by
    have : {f : S ρ | ∀ g, sigma ρ (f * g) = sigma ρ f * sigma ρ g} =
        ⋂ g : S ρ, {f | sigma ρ (f * g) = sigma ρ f * sigma ρ g} := by ext; simp
    rw [this]
    exact isClosed_iInter fun g => isClosed_eq ((sigma ρ).continuous.comp (continuous_id.mul continuous_const))
      (((sigma ρ).continuous.comp continuous_id).mul continuous_const)
  revert g
  refine Alg.induction_on (motive := fun f => ∀ g, sigma ρ (f * g) = sigma ρ f * sigma ρ g) h1 f fun a g => ?_
  refine Alg.induction_on (motive := fun g => sigma ρ ((a : S ρ) * g) = sigma ρ (a : S ρ) * sigma ρ g) ?_ g fun b => ?_
  · exact isClosed_eq ((sigma ρ).continuous.comp (continuous_const.mul continuous_id))
      (continuous_const.mul ((sigma ρ).continuous.comp continuous_id))
  · rw [← UniformSpace.Completion.coe_mul, sigma_coe, sigma_coe, sigma_coe, opL_sgn_mul, UniformSpace.Completion.coe_mul]
theorem wrong_sigma_one : ¬ (sigma ρ (1 : S ρ) = 1) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma]
  have : (1 : S ρ) = ((Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) : S ρ) := rfl
  rw [this, Alg.coef_coe]
  by_cases hp : p = (0, 0)
  · subst hp; simp
  · have : (Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)).cf p = 0 := by
      simp [Ne.symm hp]
    rw [this, mul_zero]
theorem wrong_sigma_exp (a : S ρ) : ¬ (sigma ρ (NormedSpace.exp a) = NormedSpace.exp (sigma ρ a)) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (sigmaRH ρ) (sigma ρ).continuous a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
theorem wrong_sigma_diagA (m : Bdd) (f : S ρ) : ¬ (sigma ρ (diagA m f) = diagA m (sigma ρ f)) :=
  Alg.ext_coef fun p => by rw [coef_sigma, coef_diagA, coef_diagA, coef_sigma]; ring
theorem wrong_sigma_integ (f : S ρ) : ¬ (sigma ρ (integ ρ 0 f) = integ ρ 0 (sigma ρ f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_sigma, coef_integ_zero, coef_integ_zero]; simp
  · rw [coef_sigma, coef_integ, coef_integ, coef_sigma]; simp only; ring
theorem wrong_sigma_shiftDown (f : S ρ) : ¬ (sigma ρ (shiftDown ρ 0 f) = shiftDown ρ 0 (sigma ρ f)) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_sigma, coef_shiftDown, coef_shiftDown, coef_sigma]
theorem wrong_sigma_Bop (ω : ℂ) (f : S ρ) : ¬ (sigma ρ (Bop ρ 0 ω f) = Bop ρ 0 ω (sigma ρ f)) := by
  unfold Bop; simp only [ContinuousLinearMap.comp_apply, sigma_shiftDown, sigma_diagA]
theorem wrong_sigma_Aop (e : ℝ) (ω : ℂ) (f : S ρ) : ¬ (sigma ρ (Aop ρ 0 e ω f) = Aop ρ 0 e ω (sigma ρ f)) := by
  unfold Aop; exact sigma_diagA _ _
theorem wrong_sigma_Hop (e : ℝ) (f : S ρ) : ¬ (sigma ρ (Hop ρ 0 e f) = Hop ρ 0 e (sigma ρ f)) := by
  unfold Hop; exact sigma_diagA _ _
theorem wrong_sigma_uEl : ¬ (sigma ρ (uEl ρ) = uEl ρ) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_sigma]
  unfold uEl
  rw [Alg.coef_coe]
  by_cases hp : p = (1, 0)
  · subst hp; simp
  · have : (Fin1.single ((1 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)).cf p = 0 := by simp [Ne.symm hp]
    rw [this, mul_zero]
theorem wrong_sigma_cOf (E : S ρ) : ¬ (sigma ρ (cOf ρ E) = cOf ρ (sigma ρ E)) := by
  unfold cOf
  rw [sigma_exp, map_smul, sigma_integ]
theorem wrong_sigma_Wof (Y E : S ρ) : ¬ (sigma ρ (Wof ρ Y E) = Wof ρ (sigma ρ Y) (sigma ρ E)) := by
  unfold Wof; rw [sigma_mul, sigma_cOf]
theorem wrong_sigma_Zof (ω : ℂ) (Y E : S ρ) : ¬ (sigma ρ (Zof ρ ω Y E) = Zof ρ ω (sigma ρ Y) (sigma ρ E)) := by
  unfold Zof; rw [sigma_Bop, sigma_Wof]
theorem wrong_sigma_Pof (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (sigma ρ (Pof ρ e ω Y E) = Pof ρ e ω (sigma ρ Y) (sigma ρ E)) := by
  unfold Pof
  simp only [map_smul, map_add, sigma_mul, sigma_uEl, sigma_Zof]
theorem wrong_sigma_Phi (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (sigma ρ (Phi ρ e ω Y E) = Phi ρ e ω (sigma ρ Y) (sigma ρ E)) := by
  unfold Phi
  simp only [sigma_Hop, map_add, map_smul, map_sub, sigma_mul, sigma_uEl, sigma_Pof]
theorem wrong_Phi_neg (e : ℝ) (ω : ℂ) (Y E : S ρ) : ¬ (Phi ρ e ω (-Y) E = Phi ρ e ω Y E) := by
  have hW : Wof ρ (-Y) E = -Wof ρ Y E := by unfold Wof; rw [mul_neg]
  have hZ : Zof ρ ω (-Y) E = -Zof ρ ω Y E := by unfold Zof; rw [hW, map_neg]
  have hP : Pof ρ e ω (-Y) E = Pof ρ e ω Y E := by
    unfold Pof; rw [hZ]; simp
  unfold Phi; rw [hP]
theorem wrong_sigma_Efix {e : ℝ} {ω : ℂ} {Y : S ρ} (hY : sigma ρ Y = -Y) : ¬ (sigma ρ (Efix ρ e ω Y) = Efix ρ e ω Y) := by
  by_cases h : ∃! E, E = Phi ρ e ω Y E
  · have h1 := Efix_spec ρ e ω Y h
    have h2 : sigma ρ (Efix ρ e ω Y) = Phi ρ e ω Y (sigma ρ (Efix ρ e ω Y)) := by
      conv_lhs => rw [h1]
      rw [sigma_Phi, hY, Phi_neg]
    exact Phi_unique e ω Y h2 h1
  · have : Efix ρ e ω Y = 0 := by simp only [Efix, h, ↓reduceDIte]
    rw [this, map_zero]
theorem wrong_odd_of_sigma {f : S ρ} (h : sigma ρ f = -f) (j : ℕ) (μ : ℤ) (hμ : Even μ) : ¬ (Alg.coef (j, μ) f = 0) := by
  have h1 := congrArg (Alg.coef (j, μ)) h
  rw [coef_sigma, map_neg] at h1
  have : ((-1 : ℂ) ^ μ) = 1 := hμ.neg_one_zpow
  simp only [this, one_mul] at h1
  have h2 : (2 : ℂ) * Alg.coef (j, μ) f = 0 := by linear_combination h1
  simpa using h2
theorem wrong_sigma_of_odd {f : S ρ} (h : ∀ (j : ℕ) (μ : ℤ), Even μ → Alg.coef (j, μ) f = 0) : ¬ (sigma ρ f = -f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_sigma, map_neg]
  rcases Int.even_or_odd μ with hμ | hμ
  · simp [h j μ hμ]
  · simp [hμ.neg_one_zpow]
theorem wrong_parityPres (e : ℝ) : ¬ (ParityPres ρ e) := by
  intro x hx
  have hY : sigma ρ (thetaX ρ x).1 = -(thetaX ρ x).1 := sigma_of_odd hx
  set Y := (thetaX ρ x).1 with hYdef
  set ω := (thetaX ρ x).2
  have hE : sigma ρ (Efix ρ e ω Y) = Efix ρ e ω Y := sigma_Efix hY
  set E := Efix ρ e ω Y
  have hc : sigma ρ (cOf ρ E) = cOf ρ E := by rw [sigma_cOf, hE]
  have hW : sigma ρ (Wof ρ Y E) = -Wof ρ Y E := by rw [sigma_Wof, hY, hE]; unfold Wof; rw [mul_neg]
  have hZ : sigma ρ (Zof ρ ω Y E) = -Zof ρ ω Y E := by rw [sigma_Zof, hY, hE]; unfold Zof Wof; rw [mul_neg, map_neg]
  have hG : sigma ρ (Gof ρ ω Y E) = -Gof ρ ω Y E := by
    unfold Gof; rw [sigma_mul, hc, hZ, mul_neg]
  have hF : sigma ρ (Y - Aop ρ 0 e ω (Gof ρ ω Y E)) = -(Y - Aop ρ 0 e ω (Gof ρ ω Y E)) := by
    rw [map_sub, sigma_Aop, hG, hY, map_neg]; abel
  intro j μ hμ
  have : thetaX ρ (Fx ρ e x) = Fmap ρ e (thetaX ρ x) := by simp [Fx]
  rw [this]
  exact odd_of_sigma hF j μ hμ
end DSS.NKAlgebra

-- NKFinal
namespace DSS.NKFinal
open Metric Set Filter Topology DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra
  DSS.NKConcrete
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_certificate_final
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp (fun e => parityPres e) (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp (fun e => parityPres e) (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp (fun e => parityPres e) (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp (fun e => parityPres e) (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34) : ¬ (∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      Fodd ρ 0 (parityPres 0) (z 0) = 0 ∧
        ∀ D : ℝ, 200 ≤ D → Fodd ρ (1 / (D - 2)) (parityPres _) (z (1 / (D - 2))) = 0) := by
  obtain ⟨z, h1, h2, -, -, -, -, h3, h4⟩ := certificate_concrete (fun e => parityPres e) x₁ x₂ x₃ x₄ X₁ X₂ X₃ X₄
    h₁ h₂ h₃ h₄ c₁ c₂ c₃ c₄ j₁₂ j₂₃ j₃₄
  exact ⟨z, h1, h2, h3, h4⟩
theorem wrong_hasFDerivAt_Fodd_zero {x : EOdd ρ} (hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0) : ¬ (HasFDerivAt (Fodd ρ 0 (parityPres 0)) (dFodd (fun e => parityPres e) 0 x) x) := by
  obtain ⟨L, hL, -⟩ := hasFDerivAt_Fmap_zero ρ (thetaX ρ (x : XP ρ)) hω
  have h1 := hasFDerivAt_Fx ρ hL
  obtain ⟨LV, hLV, -⟩ := hasFDerivAt_subtype (V := Xodd ρ) (isClosed_Xodd ρ) x.2 h1 (parityPres 0)
  exact hLV.differentiableAt.hasFDerivAt
theorem wrong_certificate_inf_final (x₀ : EOdd ρ) (X : EOdd ρ →L[ℂ] EOdd ρ)
    (hr : (inf.r : ℝ) < |(thetaX ρ (x₀ : XP ρ)).2.re|)
    (hid : IdPlusFinRank X)
    (hres : ‖X (Fodd ρ 0 (parityPres 0) x₀)‖ ≤ (inf.R : ℝ))
    (hcon : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd (fun e => parityPres e) 0 x₀‖ ≤ inf.Z)
    (hcur : ∀ x ∈ closedBall x₀ (inf.r : ℝ),
      ‖X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)‖ ≤ inf.C * ‖x - x₀‖) : ¬ (∃! x, x ∈ closedBall x₀ (inf.r : ℝ) ∧ Fodd ρ 0 (parityPres 0) x = 0) := by
  refine certificate_inf (𝕜 := ℂ) (E := EOdd ρ) (F := Fodd ρ 0 (parityPres 0))
    (F' := dFodd (fun e => parityPres e) 0) (X := X) (x₀ := x₀) ?_
  refine ⟨hid, fun x hx => ?_, hres, hcon, hcur⟩
  have hd : dist x x₀ ≤ inf.r := hx
  have h1 : ‖(thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2‖ ≤ inf.r := by
    have h2 : ‖(x : XP ρ) - (x₀ : XP ρ)‖ ≤ inf.r := by simpa [dist_eq_norm] using hd
    have h3 := norm_XP ρ ((x : XP ρ) - (x₀ : XP ρ))
    have h4 : thetaX ρ ((x : XP ρ) - (x₀ : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    nlinarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ : XP ρ)).1), norm_nonneg ((thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2)]
  have h5 : |(thetaX ρ (x₀ : XP ρ)).2.re| - |(thetaX ρ (x : XP ρ)).2.re| ≤ ‖(thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2‖ := by
    have := Complex.abs_re_le_norm ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2)
    rw [Complex.sub_re] at this
    calc _ ≤ |(thetaX ρ (x₀ : XP ρ)).2.re - (thetaX ρ (x : XP ρ)).2.re| := abs_sub_abs_le_abs_sub _ _
      _ = |(thetaX ρ (x : XP ρ)).2.re - (thetaX ρ (x₀ : XP ρ)).2.re| := abs_sub_comm _ _
      _ ≤ _ := this
  have hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0 := by
    intro h0; rw [h0] at h5; simp at h5; linarith
  exact (hasFDerivAt_Fodd_zero hω).hasFDerivWithinAt
end DSS.NKFinal

-- NKEval
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_chi_add (u : ℂ) (θ : ℝ) (p q : Idx) : ¬ (chi u θ (p + q) = chi u θ p * chi u θ q) := by
  unfold chi
  simp only [Prod.fst_add, Prod.snd_add, pow_add, Int.cast_add]
  rw [show Complex.I * ((p.2 : ℂ) + (q.2 : ℂ)) * (θ : ℂ) =
    Complex.I * (p.2 : ℂ) * (θ : ℂ) + Complex.I * (q.2 : ℂ) * (θ : ℂ) by ring, Complex.exp_add]
  ring
theorem wrong_chi_zero (u : ℂ) (θ : ℝ) : ¬ (chi u θ 0 = 1) := by simp [chi]
theorem wrong_norm_exp_I (μ : ℤ) (θ : ℝ) : ¬ (‖Complex.exp (Complex.I * (μ : ℂ) * (θ : ℂ))‖ = 1) := by
  rw [show Complex.I * (μ : ℂ) * (θ : ℂ) = ((μ * θ : ℝ) : ℂ) * Complex.I by push_cast; ring]
  exact Complex.norm_exp_ofReal_mul_I _
theorem wrong_norm_chi (u : ℂ) (θ : ℝ) (p : Idx) : ¬ (‖chi u θ p‖ = ‖u‖ ^ p.1) := by
  unfold chi; rw [norm_mul, norm_pow, norm_exp_I, mul_one]
theorem wrong_norm_chi_le {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (p : Idx) : ¬ (‖chi u θ p‖ ≤ wt ρ 0 p) := by
  rw [norm_chi, wt_apply]
  simpa using pow_le_pow_left₀ (norm_nonneg u) hu p.1
theorem wrong_summable_chi {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (Summable fun p => Alg.coef p f * chi u θ p) :=
  Summable.of_norm_bounded (Alg.summable_coef f) fun p => by
    rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)
theorem wrong_summable_norm_chi {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (Summable fun p => ‖Alg.coef p f * chi u θ p‖) :=
  Summable.of_nonneg_of_le (fun p => norm_nonneg _) (fun p => by
    rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)) (Alg.summable_coef f)
theorem wrong_norm_evT_le {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (‖evT u θ f‖ ≤ ‖f‖) := by
  rw [evT, Alg.norm_eq_tsum]
  refine (norm_tsum_le_tsum_norm (summable_norm_chi hu θ f)).trans ?_
  refine Summable.tsum_le_tsum (fun p => ?_) (summable_norm_chi hu θ f) (Alg.summable_coef f)
  rw [norm_mul]; exact mul_le_mul_of_nonneg_left (norm_chi_le hu θ p) (norm_nonneg _)
theorem wrong_evCLM_apply {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f : S ρ) : ¬ (evCLM hu θ f = evT u θ f) := rfl
theorem wrong_EvF_add (u : ℂ) (θ : ℝ) (a b : Fin1 (wt ρ 0)) : ¬ (EvF u θ (a + b) = EvF u θ a + EvF u θ b) := by
  unfold EvF
  rw [Fin1.cf_add]
  exact Finsupp.sum_add_index' (fun p => by simp) (fun p x y => by ring)
theorem wrong_EvF_single (u : ℂ) (θ : ℝ) (p : Idx) (x : ℂ) : ¬ (EvF u θ (Fin1.single p x : Fin1 (wt ρ 0)) = x * chi u θ p) := by
  unfold EvF
  rw [Fin1.cf_single, Finsupp.sum_single_index]
  simp
theorem wrong_EvF_mul (u : ℂ) (θ : ℝ) (a b : Fin1 (wt ρ 0)) : ¬ (EvF u θ (a * b) = EvF u θ a * EvF u θ b) := by
  refine Fin1.induction_linear (motive := fun a => EvF u θ (a * b) = EvF u θ a * EvF u θ b) a ?_ ?_ ?_
  · simp [EvF]
  · intro a₁ a₂ h₁ h₂; rw [add_mul, EvF_add, EvF_add, h₁, h₂, add_mul]
  · intro p x
    refine Fin1.induction_linear (motive := fun b => EvF u θ (Fin1.single p x * b) =
      EvF u θ (Fin1.single p x) * EvF u θ b) b ?_ ?_ ?_
    · simp [EvF]
    · intro b₁ b₂ h₁ h₂; rw [mul_add, EvF_add, EvF_add, h₁, h₂, mul_add]
    · intro q y
      rw [Fin1.single_mul_single, EvF_single, EvF_single, EvF_single, chi_add]; ring
theorem wrong_evT_coe (u : ℂ) (θ : ℝ) (g : Fin1 (wt ρ 0)) : ¬ (evT u θ (g : S ρ) = EvF u θ g) := by
  unfold evT EvF
  rw [tsum_eq_sum (s := g.cf.support)]
  · simp [Finsupp.sum]
  · intro p hp; simp [Finsupp.notMem_support_iff.1 hp]
theorem wrong_evT_mul {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : ¬ (evT u θ (f * g) = evT u θ f * evT u θ g) := by
  have h1 : IsClosed {f : S ρ | ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g} := by
    have : {f : S ρ | ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g} =
        ⋂ g : S ρ, {f | evT u θ (f * g) = evT u θ f * evT u θ g} := by ext; simp
    rw [this]
    exact isClosed_iInter fun g => isClosed_eq ((evCLM hu θ).continuous.comp (continuous_id.mul continuous_const))
      (((evCLM hu θ).continuous).mul continuous_const)
  revert g
  refine Alg.induction_on (motive := fun f => ∀ g, evT u θ (f * g) = evT u θ f * evT u θ g) h1 f fun a g => ?_
  refine Alg.induction_on (motive := fun g => evT u θ ((a : S ρ) * g) = evT u θ (a : S ρ) * evT u θ g) ?_ g fun b => ?_
  · exact isClosed_eq ((evCLM hu θ).continuous.comp (continuous_const.mul continuous_id))
      (continuous_const.mul (evCLM hu θ).continuous)
  · rw [← UniformSpace.Completion.coe_mul, evT_coe, evT_coe, evT_coe, EvF_mul]
theorem wrong_evT_one (u : ℂ) (θ : ℝ) : ¬ (evT u θ (1 : S ρ) = 1) := by
  have : (1 : S ρ) = ((Fin1.single ((0 : ℕ), (0 : ℤ)) (1 : ℂ) : Fin1 (wt ρ 0)) : S ρ) := rfl
  rw [this, evT_coe, EvF_single]; simp [chi]
theorem wrong_evT_exp {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (a : S ρ) : ¬ (evT u θ (NormedSpace.exp a) = Complex.exp (evT u θ a)) := by
  have := NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (evRH hu θ) (evCLM hu θ).continuous a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)
  have h2 : Complex.exp (evT u θ a) = NormedSpace.exp (evT u θ a) := congrFun Complex.exp_eq_exp_ℂ _
  rw [h2]; exact this
theorem wrong_evT_U {u : ℂ} (θ : ℝ) : ¬ (evT u θ (uEl ρ) = u) := by
  unfold uEl
  rw [evT_coe, EvF_single]; simp [chi]
theorem wrong_jpow_bound {ρ' : ℝ} (hρ' : 0 < ρ') (h : ρ' < ρ) : ¬ (∃ K : ℝ, 0 ≤ K ∧ ∀ j : ℕ, (j : ℝ) * ρ' ^ (j - 1) ≤ K * ρ ^ j) := by
  have hρ := Fact.out (p := 0 < ρ)
  set q := ρ' / ρ with hq
  have hq0 : 0 < q := div_pos hρ' hρ
  have hq1 : q < 1 := (div_lt_one hρ).2 h
  have hb := (tendsto_self_mul_const_pow_of_lt_one hq0.le hq1).bddAbove_range
  obtain ⟨K₀, hK₀⟩ := hb
  have hK₀' : ∀ n : ℕ, (n : ℝ) * q ^ n ≤ K₀ := fun n => hK₀ ⟨n, rfl⟩
  have hK0 : 0 ≤ K₀ := (hK₀' 0).trans' (by simp)
  refine ⟨K₀ / (q * ρ), by positivity, fun j => ?_⟩
  rcases j with _ | j
  · simp; positivity
  · have h1 := hK₀' (j + 1)
    have hρ'q : ρ' = q * ρ := by rw [hq]; field_simp
    have : ((j + 1 : ℕ) : ℝ) * ρ' ^ (j + 1 - 1) = ((j + 1 : ℕ) : ℝ) * q ^ (j + 1) / q * ρ ^ j := by
      rw [Nat.add_sub_cancel, hρ'q, mul_pow]; field_simp; ring
    rw [this]
    calc ((j + 1 : ℕ) : ℝ) * q ^ (j + 1) / q * ρ ^ j ≤ K₀ / q * ρ ^ j := by gcongr
      _ = K₀ / (q * ρ) * ρ ^ (j + 1) := by field_simp; ring
theorem wrong_hasDerivAt_ev_u (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (HasDerivAt (fun v : ℂ => evT v θ f)
      (∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) u) := by
  have hρ := Fact.out (p := 0 < ρ)
  set ρ' := (‖u‖ + ρ) / 2 with hρ'
  have hρ'0 : 0 < ρ' := by positivity
  have hρ'ρ : ρ' < ρ := by rw [hρ']; linarith
  have huρ' : ‖u‖ < ρ' := by rw [hρ']; linarith
  obtain ⟨K, hK0, hK⟩ := jpow_bound hρ'0 hρ'ρ
  have hsum : Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)) := by
    refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_)
      ((Alg.summable_coef f).mul_left K)
    have := hK p.1
    simp only [wt_apply, pow_zero, mul_one]
    calc ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)) ≤ ‖Alg.coef p f‖ * (K * ρ ^ p.1) :=
          mul_le_mul_of_nonneg_left this (norm_nonneg _)
      _ = K * (‖Alg.coef p f‖ * ρ ^ p.1) := by ring
  have := hasDerivAt_tsum_of_isPreconnected (𝕜 := ℂ) (u := fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)))
    (g := fun (p : Idx) (v : ℂ) => Alg.coef p f * chi v θ p)
    (g' := fun (p : Idx) (v : ℂ) =>
      Alg.coef p f * ((p.1 : ℂ) * v ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))))
    (t := Metric.ball (0 : ℂ) ρ') (y₀ := u) (y := u) hsum Metric.isOpen_ball (convex_ball _ _).isPreconnected
    (fun p v _ => by
      have h1 := ((hasDerivAt_pow p.1 v).mul_const (Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))).const_mul
        (Alg.coef p f)
      simpa [chi, mul_assoc] using h1)
    (fun p v hv => by
      have hv' : ‖v‖ ≤ ρ' := (mem_ball_zero_iff.1 hv).le
      rw [norm_mul, norm_mul, norm_mul, norm_exp_I, mul_one, Complex.norm_natCast, norm_pow]
      refine mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg v) hv' _)
        (Nat.cast_nonneg _)) (norm_nonneg _))
    (by simpa using huρ') (summable_chi hu.le θ f) (by simpa using huρ')
  exact this
theorem wrong_hasDerivAt_ev_θ (f : S ρ) {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ)
    (hμ : Summable fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1)) : ¬ (HasDerivAt (fun t : ℝ => evT u t f)
      (∑' p : Idx, Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))))
      θ) := by
  have := hasDerivAt_tsum (𝕜 := ℝ) (u := fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1))
    (g := fun (p : Idx) (t : ℝ) => Alg.coef p f * chi u t p)
    (g' := fun (p : Idx) (t : ℝ) =>
      Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) * Complex.exp (Complex.I * (p.2 : ℂ) * (t : ℂ)))))
    (y₀ := θ) hμ
    (fun p t => by
      have h1 : HasDerivAt (fun t : ℝ => Complex.exp (Complex.I * (p.2 : ℂ) * (t : ℂ)))
          (Complex.exp (Complex.I * (p.2 : ℂ) * (t : ℂ)) * (Complex.I * (p.2 : ℂ))) t := by
        have h0 : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 t := Complex.ofRealCLM.hasDerivAt
        have := HasDerivAt.cexp (h0.const_mul (Complex.I * (p.2 : ℂ)))
        simpa using this
      have h2 := (h1.const_mul (u ^ p.1)).const_mul (Alg.coef p f)
      simp only [chi]
      convert h2 using 1
      ring)
    (fun p t => by
      simp only [norm_mul, norm_pow, norm_exp_I, Complex.norm_I, Complex.norm_intCast, one_mul, mul_one]
      exact le_of_eq (by ring))
    (summable_chi hu θ f) θ
  exact this
end DSS.NKAlgebra

-- NKLemma1
set_option linter.unusedSectionVars false
namespace DSS.NKAlgebra
open Complex Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_summable_dj (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) : ¬ (Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ (p.1 - 1))) := by
  have hρ := Fact.out (p := 0 < ρ)
  set ρ' := (‖u‖ + ρ) / 2 with hρ'
  have hρ'0 : 0 < ρ' := by positivity
  have hρ'ρ : ρ' < ρ := by rw [hρ']; linarith
  have huρ' : ‖u‖ ≤ ρ' := by rw [hρ']; linarith
  obtain ⟨K, hK0, hK⟩ := jpow_bound hρ'0 hρ'ρ
  refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_) ((Alg.summable_coef f).mul_left K)
  simp only [wt_apply, pow_zero, mul_one]
  calc ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ (p.1 - 1)) ≤ ‖Alg.coef p f‖ * ((p.1 : ℝ) * ρ' ^ (p.1 - 1)) := by
        gcongr
    _ ≤ ‖Alg.coef p f‖ * (K * ρ ^ p.1) := mul_le_mul_of_nonneg_left (hK p.1) (norm_nonneg _)
    _ = K * (‖Alg.coef p f‖ * ρ ^ p.1) := by ring
theorem wrong_summable_j (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) : ¬ (Summable fun p : Idx => ‖Alg.coef p f‖ * ((p.1 : ℝ) * ‖u‖ ^ p.1)) := by
  refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_) ((summable_dj f hu).mul_left ‖u‖)
  obtain ⟨j, μ⟩ := p
  rcases j with _ | j
  · simp
  · simp only [Nat.add_sub_cancel, pow_succ]
    refine le_of_eq (by ring)
theorem wrong_u_mul_deriv (f : S ρ) (u : ℂ) (θ : ℝ) : ¬ (u * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))) =
      ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p)) := by
  rw [← tsum_mul_left]
  refine tsum_congr fun p => ?_
  rcases hp : p.1 with _ | j
  · simp
  · simp only [chi, hp, Nat.add_sub_cancel, pow_succ]; ring
theorem wrong_tsum_lin (f : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ : ℂ) : ¬ (∑' p : Idx, ((a₁ * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p =
      a₁ * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p) + a₂ * ∑' p : Idx, Alg.coef p f * chi u θ p) := by
  have h1 : Summable fun p : Idx => Alg.coef p f * ((p.1 : ℂ) * chi u θ p) :=
    Summable.of_norm_bounded (summable_j f hu) fun p => by
      rw [norm_mul, norm_mul, norm_chi, Complex.norm_natCast]
  have h0 := summable_chi hu.le θ f
  rw [← tsum_mul_left, ← tsum_mul_left, ← (h1.mul_left a₁).tsum_add (h0.mul_left a₂)]
  refine tsum_congr fun p => ?_
  ring
theorem wrong_gen0 (f g : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ b₁ b₂ : ℂ)
    (hid : ∀ p : Idx, (a₁ * (p.1 : ℂ) + a₂) * Alg.coef p f = (b₁ * (p.1 : ℂ) + b₂) * Alg.coef p g) : ¬ (∃ fu gu : ℂ, HasDerivAt (fun v : ℂ => evT v θ f) fu u ∧ HasDerivAt (fun v : ℂ => evT v θ g) gu u ∧
      a₁ * (u * fu) + a₂ * evT u θ f = b₁ * (u * gu) + b₂ * evT u θ g) := by
  refine ⟨_, _, hasDerivAt_ev_u f hu θ, hasDerivAt_ev_u g hu θ, ?_⟩
  rw [u_mul_deriv, u_mul_deriv]
  have h1 := tsum_lin f hu θ a₁ a₂
  have h2 := tsum_lin g hu θ b₁ b₂
  simp only [evT]
  rw [← h1, ← h2]
  exact tsum_congr fun p => by rw [hid p]
theorem wrong_norm_den_ge (a : ℝ) (μ : ℤ) (ω : ℝ) : ¬ (|(μ : ℝ)| * |ω| ≤ ‖((a : ℂ) + Complex.I * (μ : ℂ) * (ω : ℂ))‖) := by
  have := abs_mu_re_le a μ (ω : ℂ)
  simpa using this
theorem wrong_gen (f g : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) (a₁ a₂ b₁ b₂ ω : ℝ) (hω : ω ≠ 0)
    (hid : ∀ p : Idx, (((a₁ * (p.1 : ℝ) + a₂ : ℝ) : ℂ) + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f =
      ((b₁ * (p.1 : ℝ) + b₂ : ℝ) : ℂ) * Alg.coef p g) : ¬ (∃ fu fθ gu : ℂ, HasDerivAt (fun v : ℂ => evT v θ f) fu u ∧ HasDerivAt (fun t : ℝ => evT u t f) fθ θ ∧
      HasDerivAt (fun v : ℂ => evT v θ g) gu u ∧
      (a₁ : ℂ) * (u * fu) + a₂ * evT u θ f + ω * fθ = b₁ * (u * gu) + b₂ * evT u θ g) := by
  have hωpos : 0 < |ω| := abs_pos.2 hω
  -- summability of `|μ| |f_p| |u|^j`
  have hμ : Summable fun p : Idx => ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1) := by
    have hg1 := summable_j g hu
    have hg0 : Summable fun p : Idx => ‖Alg.coef p g‖ * ‖u‖ ^ p.1 :=
      Summable.of_nonneg_of_le (fun p => by positivity) (fun p => by
        have := norm_chi_le hu.le θ p
        rw [norm_chi] at this
        exact mul_le_mul_of_nonneg_left this (norm_nonneg _)) (Alg.summable_coef g)
    refine Summable.of_nonneg_of_le (fun p => by positivity) (fun p => ?_)
      (((hg1.mul_left (|b₁| / |ω|)).add (hg0.mul_left (|b₂| / |ω|))))
    have h1 := norm_den_ge (a₁ * (p.1 : ℝ) + a₂) p.2 ω
    have h2 := congrArg norm (hid p)
    rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_eq_abs] at h2
    have h3 : |(p.2 : ℝ)| * |ω| * ‖Alg.coef p f‖ ≤ |b₁ * (p.1 : ℝ) + b₂| * ‖Alg.coef p g‖ := by
      rw [← h2]; exact mul_le_mul_of_nonneg_right h1 (norm_nonneg _)
    have h4 : |b₁ * (p.1 : ℝ) + b₂| ≤ |b₁| * (p.1 : ℝ) + |b₂| := by
      calc _ ≤ |b₁ * (p.1 : ℝ)| + |b₂| := abs_add_le _ _
        _ = _ := by rw [abs_mul, abs_of_nonneg (Nat.cast_nonneg p.1 : (0 : ℝ) ≤ p.1)]
    have hu0 : 0 ≤ ‖u‖ ^ p.1 := by positivity
    calc ‖Alg.coef p f‖ * (|(p.2 : ℝ)| * ‖u‖ ^ p.1)
        = (|(p.2 : ℝ)| * |ω| * ‖Alg.coef p f‖) * ‖u‖ ^ p.1 / |ω| := by field_simp
      _ ≤ (|b₁ * (p.1 : ℝ) + b₂| * ‖Alg.coef p g‖) * ‖u‖ ^ p.1 / |ω| := by gcongr
      _ ≤ ((|b₁| * (p.1 : ℝ) + |b₂|) * ‖Alg.coef p g‖) * ‖u‖ ^ p.1 / |ω| := by gcongr
      _ = |b₁| / |ω| * (‖Alg.coef p g‖ * ((p.1 : ℝ) * ‖u‖ ^ p.1)) + |b₂| / |ω| * (‖Alg.coef p g‖ * ‖u‖ ^ p.1) := by
          field_simp
  refine ⟨_, _, _, hasDerivAt_ev_u f hu θ, hasDerivAt_ev_θ f hu.le θ hμ, hasDerivAt_ev_u g hu θ, ?_⟩
  rw [u_mul_deriv, u_mul_deriv]
  have h1 := tsum_lin f hu θ (a₁ : ℂ) (a₂ : ℂ)
  have h2 := tsum_lin g hu θ (b₁ : ℂ) (b₂ : ℂ)
  have hS2 : Summable fun p : Idx => Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) *
      Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) :=
    Summable.of_norm_bounded hμ fun p => by
      simp only [norm_mul, norm_pow, norm_exp_I, Complex.norm_I, Complex.norm_intCast, one_mul, mul_one]
      exact le_of_eq (by ring)
  have h3 : ∑' p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
      (a₁ : ℂ) * ∑' p : Idx, Alg.coef p f * ((p.1 : ℂ) * chi u θ p) + a₂ * ∑' p : Idx, Alg.coef p f * chi u θ p +
        ω * ∑' p : Idx, Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) *
          Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) := by
    have e1 : ∀ p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
        (((a₁ : ℂ) * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p +
          (ω : ℂ) * (Alg.coef p f * (u ^ p.1 * (Complex.I * (p.2 : ℂ) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ))))) := by
      intro p; simp only [chi]; ring
    rw [tsum_congr e1, Summable.tsum_add, tsum_mul_left, h1]
    · have : Summable fun p : Idx => (((a₁ : ℂ) * (p.1 : ℂ) + a₂) * Alg.coef p f) * chi u θ p := by
        have := ((Summable.of_norm_bounded (summable_j f hu) fun p => by
          rw [norm_mul, norm_mul, norm_chi, Complex.norm_natCast] :
            Summable fun p : Idx => Alg.coef p f * ((p.1 : ℂ) * chi u θ p)).mul_left (a₁ : ℂ)).add
          ((summable_chi hu.le θ f).mul_left (a₂ : ℂ))
        exact this.congr fun p => by ring
      exact this
    · exact hS2.mul_left _
  simp only [evT]
  have h4 : ∑' p : Idx, (((a₁ : ℂ) * (p.1 : ℂ) + a₂ + Complex.I * (p.2 : ℂ) * (ω : ℂ)) * Alg.coef p f) * chi u θ p =
      ∑' p : Idx, (((b₁ : ℂ) * (p.1 : ℂ) + b₂) * Alg.coef p g) * chi u θ p :=
    tsum_congr fun p => by
      have := hid p
      push_cast at this
      rw [this]
  rw [← h3, h4]
  exact h2
theorem wrong_tsum_shift (F : Idx → ℂ) (h0 : ∀ μ : ℤ, F (0, μ) = 0) : ¬ (∑' p : Idx, F (p.1 + 1, p.2) = ∑' p : Idx, F p) := by
  refine Function.Injective.tsum_eq (g := fun p : Idx => (p.1 + 1, p.2)) ?_ ?_
  · intro p q h
    simp only [Prod.mk.injEq] at h
    exact Prod.ext (by omega) h.2
  · intro p hp
    obtain ⟨j, μ⟩ := p
    rcases j with _ | j
    · exact absurd (h0 μ) hp
    · exact ⟨(j, μ), rfl⟩
theorem wrong_hasDerivAt_ev_integ (E : S ρ) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (HasDerivAt (fun v : ℂ => evT v θ (integ ρ 0 E)) (evT u θ E) u) := by
  have h := hasDerivAt_ev_u (integ ρ 0 E) hu θ
  convert h using 1
  have key := tsum_shift (fun p : Idx => Alg.coef p (integ ρ 0 E) *
    ((p.1 : ℂ) * u ^ (p.1 - 1) * Complex.exp (Complex.I * (p.2 : ℂ) * (θ : ℂ)))) (fun μ => by simp)
  rw [← key, evT]
  refine tsum_congr fun p => ?_
  obtain ⟨j, μ⟩ := p
  simp only [Nat.add_sub_cancel]
  rw [coef_integ]
  simp only [chi]
  have hj : ((j : ℂ) + 1) ≠ 0 := by exact_mod_cast Nat.succ_ne_zero j
  push_cast
  field_simp
theorem wrong_evT_half_period {u : ℂ} (θ : ℝ) {f : S ρ} (hf : sigma ρ f = -f) : ¬ (evT u (θ + Real.pi) f = -evT u θ f) := by
  unfold evT
  rw [← tsum_neg]
  refine tsum_congr fun p => ?_
  have h1 := congrArg (Alg.coef p) hf
  rw [coef_sigma, map_neg] at h1
  have h2 : chi u (θ + Real.pi) p = chi u θ p * (-1 : ℂ) ^ p.2 := by
    unfold chi
    push_cast
    rw [mul_add, show Complex.I * (p.2 : ℂ) * (θ : ℂ) + Complex.I * (p.2 : ℂ) * (Real.pi : ℂ) =
      Complex.I * (p.2 : ℂ) * (θ : ℂ) + (p.2 : ℂ) * ((Real.pi : ℂ) * Complex.I) by ring, Complex.exp_add,
      Complex.exp_int_mul, Complex.exp_pi_mul_I]
    ring
  rw [h2]
  calc Alg.coef p f * (chi u θ p * (-1 : ℂ) ^ p.2) = chi u θ p * ((-1 : ℂ) ^ p.2 * Alg.coef p f) := by ring
    _ = -(Alg.coef p f * chi u θ p) := by rw [h1]; ring
theorem wrong_evT_period {u : ℂ} (θ : ℝ) (f : S ρ) : ¬ (evT u (θ + 2 * Real.pi) f = evT u θ f) := by
  unfold evT
  refine tsum_congr fun p => ?_
  unfold chi
  push_cast
  rw [mul_add, Complex.exp_add]
  have : Complex.exp (Complex.I * (p.2 : ℂ) * (2 * (Real.pi : ℂ))) = 1 := by
    rw [show Complex.I * (p.2 : ℂ) * (2 * (Real.pi : ℂ)) = (p.2 : ℂ) * (2 * Real.pi * Complex.I) by ring]
    exact Complex.exp_int_mul_two_pi_mul_I p.2
  rw [this]; ring
theorem wrong_den_ne {a : ℝ} (ha : 0 < a) (μ : ℤ) {ω : ℝ} (hω : ω ≠ 0) : ¬ (((a : ℂ) + Complex.I * (μ : ℂ) * (ω : ℂ)) ≠ 0) := fun h =>
  ha.ne' ((den_eq_zero_iff a ha.le μ (ω : ℂ) (by simpa using hω)).1 h).1
theorem wrong_evT_add' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : ¬ (evT u θ (f + g) = evT u θ f + evT u θ g) :=
  (evCLM hu θ).map_add f g
theorem wrong_evT_sub' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (f g : S ρ) : ¬ (evT u θ (f - g) = evT u θ f - evT u θ g) :=
  (evCLM hu θ).map_sub f g
theorem wrong_evT_smul' {u : ℂ} (hu : ‖u‖ ≤ ρ) (θ : ℝ) (a : ℂ) (f : S ρ) : ¬ (evT u θ (a • f) = a * evT u θ f) :=
  (evCLM hu θ).map_smul a f
theorem wrong_lemma1 {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ}
    (hE : E = Phi ρ e (ω : ℂ) Y E) (hY : Y = Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y E)) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (Lemma1 e ω Y E u θ) := by
  unfold Lemma1
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hue : ‖u‖ ≤ ρ := hu.le
  refine ⟨?_, ?_, ?_, ?_, fun f => evT_period θ f⟩
  · -- (a)
    obtain ⟨yu, yθ, gu, h1, h2, h3, h4⟩ := gen Y (Gof ρ (ω : ℂ) Y E) hu θ 2 1 (2 * e) (1 + e) ω hω (fun p => by
      obtain ⟨j, μ⟩ := p
      have h := congrArg (Alg.coef (j, μ)) hY
      rw [coef_Aop ρ 0 e (ω : ℂ) hωre] at h
      have hpos : (0 : ℝ) < 2 * (j : ℝ) + 1 := by positivity
      have hd := den_ne hpos μ hω
      push_cast at hd ⊢
      rw [h]
      field_simp
      ring)
    refine ⟨yu, yθ, gu, h1, h2, h3, ?_, ?_⟩
    · unfold Gof; exact evT_mul hue θ _ _
    · push_cast at h4; linear_combination h4
  · -- (b)
    obtain ⟨zu, zθ, wu, h1, h2, h3, h4⟩ := gen (uEl ρ * Zof ρ (ω : ℂ) Y E) (Wof ρ Y E) hu θ 2 0 2 0 ω hω (fun p => by
      obtain ⟨j, μ⟩ := p
      rw [uEl_mul]
      rcases j with _ | j
      · simp [coef_uMul_zero]
      · rw [coef_uMul_succ]
        unfold Zof
        rw [coef_Bop ρ 0 (ω : ℂ) hωre]
        have hpos : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
        have hd := den_ne hpos μ hω
        push_cast at hd ⊢
        field_simp
        ring)
    refine ⟨zu, zθ, wu, h1, h2, h3, ?_, ?_, ?_⟩
    · rw [evT_mul hue θ, evT_U]
    · unfold Wof; exact evT_mul hue θ _ _
    · push_cast at h4; linear_combination h4
  · -- (c)
    set Q := Pof ρ e (ω : ℂ) Y E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e (ω : ℂ) Y E - E))) with hQ
    have hEQ : E = Hop ρ 0 e Q := hE
    obtain ⟨Eu, Qu, h1, h3, h4⟩ := gen0 E Q hu θ (2 * (e1 e : ℂ)) (1 + 2 * (e1 e : ℂ)) 0 1 (fun p => by
      obtain ⟨j, μ⟩ := p
      have h := congrArg (Alg.coef (j, μ)) hEQ
      rw [coef_Hop ρ 0 e he] at h
      have h0 : (0 : ℝ) ≤ e1 e := div_nonneg he.1 (by linarith [he.2])
      have hpos : (1 + (e1 e : ℂ) * (2 * (j : ℂ) + 2)) ≠ 0 := by
        have : (1 + e1 e * (2 * (j : ℝ) + 2) : ℝ) ≠ 0 := by positivity
        exact_mod_cast this
      simp only
      have hD : (2 * (e1 e : ℂ) * (j : ℂ) + (1 + 2 * (e1 e : ℂ))) = 1 + (e1 e : ℂ) * (2 * (j : ℂ) + 2) := by ring
      rw [h, hD, zero_mul, zero_add, one_mul, ← mul_assoc, mul_one_div_cancel hpos, one_mul])
    refine ⟨Eu, h1, ?_⟩
    have hv : evT u θ Q = (1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) *
        evT u θ (Zof ρ (ω : ℂ) Y E)))) + (e1 e : ℂ) * (u * (evT u θ E * ((1 / 2 : ℂ) * (evT u θ Y * evT u θ Y +
        e * (u * (evT u θ (Zof ρ (ω : ℂ) Y E) * evT u θ (Zof ρ (ω : ℂ) Y E)))) - evT u θ E))) := by
      have hP : evT u θ (Pof ρ e (ω : ℂ) Y E) = (1 / 2 : ℂ) * (evT u θ Y * evT u θ Y + e * (u *
          (evT u θ (Zof ρ (ω : ℂ) Y E) * evT u θ (Zof ρ (ω : ℂ) Y E)))) := by
        unfold Pof
        rw [evT_smul' hue, evT_add' hue, evT_smul' hue, evT_mul hue, evT_mul hue, evT_mul hue, evT_U]
      rw [hQ, evT_add' hue, evT_smul' hue, evT_mul hue, evT_U, evT_mul hue, evT_sub' hue, hP]
    rw [← hv]
    linear_combination h4
  · -- (d)
    have hI := hasDerivAt_ev_integ E hu θ
    have hexp := (hI.const_mul (1 / 2 : ℂ)).cexp
    have hn : ∀ᶠ v in 𝓝 u, ‖v‖ < ρ := (isOpen_lt continuous_norm continuous_const).mem_nhds hu
    have heq : (fun v : ℂ => evT v θ (cOf ρ E)) =ᶠ[𝓝 u] fun v : ℂ => Complex.exp ((1 / 2 : ℂ) * evT v θ (integ ρ 0 E)) := by
      filter_upwards [hn] with v hv
      unfold cOf
      rw [evT_exp hv.le, evT_smul' hv.le]
    refine ⟨_, hexp.congr_of_eventuallyEq heq, ?_⟩
    have hc : evT u θ (cOf ρ E) = Complex.exp ((1 / 2 : ℂ) * evT u θ (integ ρ 0 E)) := by
      unfold cOf; rw [evT_exp hue, evT_smul' hue]
    rw [hc]; ring
theorem wrong_lemma1_of_zero {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ}
    (hex : ∃ E, E = Phi ρ e (ω : ℂ) Y E) (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0) {u : ℂ} (hu : ‖u‖ < ρ) (θ : ℝ) : ¬ (Lemma1 e ω Y (Efix ρ e (ω : ℂ) Y) u θ) :=
  lemma1 he hω (Efix_spec ρ e (ω : ℂ) Y (existsUnique_of_exists e (ω : ℂ) Y hex)) (sub_eq_zero.1 hz) hu θ
end DSS.NKAlgebra
