import DSS.NKCenters

/-!
# `X = 1 + finite rank` for the inverse polynomial (proof/A_all.md §3 and §7; row 74; #1329)

`NKCert.IdPlusFinRank X` (the field `idfin` of `BoxHyp`) says that `X − 1` has finite-dimensional range. The inverse of a box
is `X(e) = Σ_{k<K} T_k(s(e)) X_k` (`chebPoly`), and each stored coefficient `X_k` is the identity (for `k = 0`) plus a finite
matrix on the block: an operator `x ↦ Σ_{i∈s} f_i(x) v_i` with finitely many functionals and vectors.

* `FinRank A`: the range of `A` is finite-dimensional. Closed under sums (`finRank_add`, `finRank_sum`), real multiples
  (`finRank_real_smul`: the action `r • A` of `chebPoly` is the complex one by `(r : ℂ)`), and holds for a finite sum of
  rank-one operators (`finRank_of_form`).
* `idPlusFinRank_chebPoly`: if `X_0 − 1` and every `X_k` (`k ≥ 1`) have finite rank, then `chebPoly K X a b e` is the identity
  plus finite rank, at every `e` (`K ≥ 1`).
* `idPlusFinRank_of_lists`: the same from finite lists of rank-one terms.

No hypothesis beyond the form of the coefficients. The earlier attempt failed in the instance search of a `smul_sub`
rewrite; here the real action is turned into the complex one by hand (`real_smul_apply`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKIdFin

open DSS.NKCert DSS.NKCenters Polynomial.Chebyshev

section Rank

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

/-- The range of `A` is finite-dimensional. -/
def FinRank (A : E →L[ℂ] E) : Prop := FiniteDimensional ℂ (LinearMap.range (A : E →ₗ[ℂ] E))

theorem finRank_zero : FinRank (0 : E →L[ℂ] E) := by
  unfold FinRank
  have : LinearMap.range (((0 : E →L[ℂ] E)) : E →ₗ[ℂ] E) = ⊥ := LinearMap.range_zero
  rw [this]
  infer_instance

theorem finRank_add {A B : E →L[ℂ] E} (hA : FinRank A) (hB : FinRank B) : FinRank (A + B) := by
  unfold FinRank at *
  have h : LinearMap.range ((A + B : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤
      LinearMap.range (A : E →ₗ[ℂ] E) ⊔ LinearMap.range (B : E →ₗ[ℂ] E) := by
    rintro _ ⟨x, rfl⟩
    exact Submodule.add_mem_sup ⟨x, rfl⟩ ⟨x, rfl⟩
  exact Submodule.finiteDimensional_of_le h

theorem finRank_neg {A : E →L[ℂ] E} (hA : FinRank A) : FinRank (-A) := by
  unfold FinRank at *
  have h : LinearMap.range ((-A : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤ LinearMap.range (A : E →ₗ[ℂ] E) := by
    rintro _ ⟨x, rfl⟩
    exact ⟨-x, by simp⟩
  exact Submodule.finiteDimensional_of_le h

theorem finRank_sum {ι : Type*} (s : Finset ι) {A : ι → E →L[ℂ] E} (h : ∀ i ∈ s, FinRank (A i)) :
    FinRank (∑ i ∈ s, A i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using finRank_zero
  | insert a s ha ih =>
    rw [Finset.sum_insert ha]
    exact finRank_add (h a (Finset.mem_insert_self a s)) (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

theorem real_smul_apply (r : ℝ) (A : E →L[ℂ] E) (x : E) : (r • A) x = A ((r : ℂ) • x) := by
  rw [smul_apply, map_smul, Complex.coe_smul]

theorem finRank_real_smul (r : ℝ) {A : E →L[ℂ] E} (hA : FinRank A) : FinRank (r • A) := by
  unfold FinRank at *
  have h : LinearMap.range ((r • A : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤ LinearMap.range (A : E →ₗ[ℂ] E) := by
    rintro _ ⟨x, rfl⟩
    exact ⟨(r : ℂ) • x, (real_smul_apply r A x).symm⟩
  exact Submodule.finiteDimensional_of_le h

/-- **A finite sum of rank-one operators `x ↦ f_i(x) v_i` has finite rank.** -/
theorem finRank_of_form {ι : Type*} (s : Finset ι) (f : ι → E →L[ℂ] ℂ) (v : ι → E) :
    FinRank (∑ i ∈ s, (f i).smulRight (v i)) := by
  unfold FinRank
  have h : LinearMap.range ((∑ i ∈ s, (f i).smulRight (v i) : E →L[ℂ] E) : E →ₗ[ℂ] E) ≤
      Submodule.span ℂ (Set.range fun i : s => v i) := by
    rintro _ ⟨x, rfl⟩
    simp only [ContinuousLinearMap.coe_coe, sum_apply, ContinuousLinearMap.smulRight_apply]
    refine Submodule.sum_mem _ fun i hi => Submodule.smul_mem _ _ (Submodule.subset_span ⟨⟨i, hi⟩, rfl⟩)
  have : FiniteDimensional ℂ (Submodule.span ℂ (Set.range fun i : s => v i)) :=
    FiniteDimensional.span_of_finite ℂ (Set.finite_range _)
  exact Submodule.finiteDimensional_of_le h

/-- **`X = 1 + finite rank` for a Chebyshev polynomial of operators.** -/
theorem idPlusFinRank_chebPoly {K : ℕ} (hK : 0 < K) (c : ℕ → E →L[ℂ] E) (a b e : ℝ) (h0 : FinRank (c 0 - 1))
    (hk : ∀ k, 0 < k → FinRank (c k)) : IdPlusFinRank (chebPoly K c a b e) := by
  obtain ⟨K', rfl⟩ : ∃ K', K = K' + 1 := ⟨K - 1, by omega⟩
  unfold IdPlusFinRank chebPoly
  rw [Finset.sum_range_succ']
  have h : (∑ k ∈ Finset.range K', ((T ℝ ((k + 1 : ℕ) : ℤ)).eval (sOf a b e)) • c (k + 1) +
      ((T ℝ ((0 : ℕ) : ℤ)).eval (sOf a b e)) • c 0 - ContinuousLinearMap.id ℂ E) =
      (c 0 - 1) + ∑ k ∈ Finset.range K', ((T ℝ ((k + 1 : ℕ) : ℤ)).eval (sOf a b e)) • c (k + 1) := by
    simp only [Nat.cast_zero, T_zero, Polynomial.eval_one, one_smul]
    rw [show ContinuousLinearMap.id ℂ E = (1 : E →L[ℂ] E) from rfl]
    abel
  rw [h]
  exact finRank_add h0 (finRank_sum _ fun k _ => finRank_real_smul _ (hk (k + 1) (by omega)))

/-- **From finite lists**: `X_0 = 1 + Σ_{i∈s₀} f_{0i}(·) v_{0i}` and `X_k = Σ_{i∈s_k} f_{ki}(·) v_{ki}` for `k ≥ 1`. -/
theorem idPlusFinRank_of_lists {K : ℕ} (hK : 0 < K) {ι : Type*} (s : ℕ → Finset ι) (f : ℕ → ι → E →L[ℂ] ℂ)
    (v : ℕ → ι → E) (c : ℕ → E →L[ℂ] E) (h0 : c 0 = 1 + ∑ i ∈ s 0, (f 0 i).smulRight (v 0 i))
    (hk : ∀ k, 0 < k → c k = ∑ i ∈ s k, (f k i).smulRight (v k i)) (a b e : ℝ) :
    IdPlusFinRank (chebPoly K c a b e) :=
  idPlusFinRank_chebPoly hK c a b e (by rw [h0]; simpa using finRank_of_form (s 0) (f 0) (v 0))
    (fun k hk' => by rw [hk k hk']; exact finRank_of_form (s k) (f k) (v k))

end Rank

end DSS.NKIdFin
