import DSS.NKFinal
import DSS.NKCertLocal
import DSS.NKLemma1

/-!
#1329 (leanmap, proof/FORMAL.md rows 61 to 63): for every theorem of `DSS/NKAlgebra.lean`, `DSS/NKOps.lean`, `DSS/NKMult.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanmap.lean     -- exit 1, with 98 errors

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
