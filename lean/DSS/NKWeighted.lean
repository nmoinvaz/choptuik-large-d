import Mathlib.Analysis.Normed.Lp.lpSpace
import Mathlib.Analysis.Complex.Basic
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.GCongr
import Mathlib.Analysis.Normed.Operator.NormedSpace

/-!
# Lemma 1's operator facts on the weighted ℓ¹ space (proof/A_all.md §2; proof/FORMAL.md row 52, part; #1329)

The space of §2 is the set of `f = Σ f_{j,μ} u^j e^{iμθ}` with `‖f‖ = Σ |f_{j,μ}| ρ^j` finite, for `ρ > 0`. Here `f` is its
sequence of coefficients `Idx → ℂ` with `Idx = ℕ × ℤ` (`(j, μ)`), `wnorm ρ f` is the sum, and `WSummable ρ f` says it is
finite. For real `ω`:

* `A(ω)` multiplies the coefficient `(j, μ)` by `1/(2j + 1 + iμω)`: `Aop_norm_le` gives `‖A f‖ ≤ ‖f‖`.
* `B(ω)` sends `u^{j+1} e^{iμθ}` to `2(j+1)/(2j+2+iμω) · u^j e^{iμθ}` and `u⁰` to `0`: `Bop_norm_le` gives
  `‖B f‖ ≤ ‖f‖/ρ`. In coefficients, `(B f)_{j,μ} = 2(j+1)/(2j+2+iμω) · f_{j+1,μ}`.
* The norm of an operator on `ℓ¹` is the largest norm of its columns (`opNorm_le_iff_columns`, `opNorm_eq_sup_columns`),
  for `lp (fun _ => ℂ) 1`, which is the weighted space after scaling each coefficient by `ρ^j` (the weighted norm is the
  `ℓ¹` norm of `(f_{j,μ} ρ^j)`; that identification is not a theorem here, it is how the note's `Z` is computed).

Not in Lean: that `F` maps the space into itself, `‖∫₀^u f‖ ≤ ρ‖f‖`, and the Banach algebra property.
-/

namespace DSS.NKWeighted

open Complex

/-- The index `(j, μ)` of a coefficient: the power `j ≥ 0` of `u` and the harmonic `μ ∈ ℤ`. -/
abbrev Idx : Type := ℕ × ℤ

/-- `‖f‖ = Σ |f_{j,μ}| ρ^j`, as a sum (it is `0` when the family is not summable). -/
noncomputable def wnorm (ρ : ℝ) (f : Idx → ℂ) : ℝ := ∑' i : Idx, ‖f i‖ * ρ ^ i.1

/-- `‖f‖` is finite. -/
def WSummable (ρ : ℝ) (f : Idx → ℂ) : Prop := Summable fun i : Idx => ‖f i‖ * ρ ^ i.1

/-- `A(ω)`: multiply the coefficient `(j, μ)` by `1/(2j+1+iμω)`. -/
noncomputable def Aop (ω : ℝ) (f : Idx → ℂ) : Idx → ℂ :=
  fun i => f i / ((2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I)

/-- `B(ω)`: the coefficient `(j+1, μ)` goes to `(j, μ)`, times `2(j+1)/(2j+2+iμω)`. -/
noncomputable def Bop (ω : ℝ) (f : Idx → ℂ) : Idx → ℂ :=
  fun i => (2 * (i.1 + 1 : ℂ)) / ((2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I) * f (i.1 + 1, i.2)

theorem norm_den_ge (a : ℝ) (b : ℝ) : |a| ≤ ‖(a : ℂ) + b * I‖ := by
  have := Complex.abs_re_le_norm ((a : ℂ) + b * I)
  simpa using this

/-- `|1/(2j+1+iμω)| ≤ 1`. -/
theorem A_coeff_le (ω : ℝ) (i : Idx) : ‖(1 : ℂ) / ((2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I)‖ ≤ 1 := by
  have h := norm_den_ge (2 * i.1 + 1) (i.2 * ω)
  have h0 : (1 : ℝ) ≤ |2 * (i.1 : ℝ) + 1| := by
    rw [abs_of_nonneg (by positivity)]; linarith [(Nat.cast_nonneg i.1 : (0 : ℝ) ≤ i.1)]
  have h1 : (1 : ℝ) ≤ ‖((2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I)‖ := by
    have : ((2 * (i.1 : ℝ) + 1 : ℝ) : ℂ) + ((i.2 * ω : ℝ) : ℂ) * I = (2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I := by
      push_cast; ring
    rw [this] at h
    linarith
  rw [norm_div, norm_one]
  exact div_le_one_of_le₀ h1 (norm_nonneg _)

/-- `|2(j+1)/(2j+2+iμω)| ≤ 1`. -/
theorem B_coeff_le (ω : ℝ) (i : Idx) : ‖(2 * (i.1 + 1 : ℂ)) / ((2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I)‖ ≤ 1 := by
  have h := norm_den_ge (2 * i.1 + 2) (i.2 * ω)
  have h1 : ‖(2 * (i.1 + 1 : ℂ))‖ ≤ ‖((2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I)‖ := by
    have : ((2 * (i.1 : ℝ) + 2 : ℝ) : ℂ) + ((i.2 * ω : ℝ) : ℂ) * I = (2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I := by
      push_cast; ring
    rw [this] at h
    have h2 : ‖(2 * (i.1 + 1 : ℂ))‖ = |2 * (i.1 : ℝ) + 2| := by
      have : (2 * (i.1 + 1 : ℂ)) = ((2 * (i.1 : ℝ) + 2 : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs]
    rw [h2]; exact h
  rw [norm_div]
  by_cases h0 : ‖((2 * i.1 + 2 : ℂ) + (i.2 : ℂ) * ω * I)‖ = 0
  · rw [h0] at h1
    rw [h0, div_zero]; exact zero_le_one
  · exact div_le_one_of_le₀ h1 (norm_nonneg _)

/-- **`‖A(ω)‖ ≤ 1`** for real `ω`. -/
theorem Aop_norm_le {ρ : ℝ} (hρ : 0 < ρ) (ω : ℝ) {f : Idx → ℂ} (hf : WSummable ρ f) :
    WSummable ρ (Aop ω f) ∧ wnorm ρ (Aop ω f) ≤ wnorm ρ f := by
  have key : ∀ i : Idx, ‖Aop ω f i‖ * ρ ^ i.1 ≤ ‖f i‖ * ρ ^ i.1 := fun i => by
    have h := A_coeff_le ω i
    have : ‖Aop ω f i‖ = ‖(1 : ℂ) / ((2 * i.1 + 1 : ℂ) + (i.2 : ℂ) * ω * I)‖ * ‖f i‖ := by
      rw [Aop, ← norm_mul]; congr 1; ring
    rw [this]
    have hp : 0 ≤ ρ ^ i.1 := by positivity
    nlinarith [norm_nonneg (f i), mul_nonneg (norm_nonneg (f i)) hp]
  have hs : WSummable ρ (Aop ω f) :=
    Summable.of_nonneg_of_le (fun i => by positivity) key hf
  exact ⟨hs, Summable.tsum_le_tsum key hs hf⟩

/-- **`‖B(ω)‖ ≤ 1/ρ`** for real `ω`. -/
theorem Bop_norm_le {ρ : ℝ} (hρ : 0 < ρ) (ω : ℝ) {f : Idx → ℂ} (hf : WSummable ρ f) :
    WSummable ρ (Bop ω f) ∧ wnorm ρ (Bop ω f) ≤ wnorm ρ f / ρ := by
  let s : Idx → Idx := fun i => (i.1 + 1, i.2)
  have hsinj : Function.Injective s := fun a b h => by
    simp only [s, Prod.mk.injEq] at h
    exact Prod.ext (by omega) h.2
  let g : Idx → ℝ := fun i => ‖f i‖ * ρ ^ i.1
  have hg : Summable g := hf
  have key : ∀ i : Idx, ‖Bop ω f i‖ * ρ ^ i.1 ≤ g (s i) / ρ := fun i => by
    have h := B_coeff_le ω i
    have : ‖Bop ω f i‖ ≤ ‖f (s i)‖ := by
      rw [Bop, norm_mul]
      calc _ ≤ 1 * ‖f (s i)‖ := by gcongr
        _ = _ := one_mul _
    have hp : g (s i) / ρ = ‖f (s i)‖ * ρ ^ i.1 := by
      simp only [g, s, pow_succ]; field_simp
    rw [hp]
    gcongr
  have hgs : Summable fun i => g (s i) / ρ := (hg.comp_injective hsinj).div_const ρ
  have hs : WSummable ρ (Bop ω f) := Summable.of_nonneg_of_le (fun i => by positivity) key hgs
  refine ⟨hs, ?_⟩
  calc wnorm ρ (Bop ω f) ≤ ∑' i, g (s i) / ρ := Summable.tsum_le_tsum key hs hgs
    _ = (∑' i, g (s i)) / ρ := by rw [tsum_div_const]
    _ ≤ wnorm ρ f / ρ := by
      gcongr
      exact tsum_comp_le_tsum_of_inj hg (fun i => by positivity) hsinj

section Columns

variable {ι : Type*} [DecidableEq ι]

/-- The `k`-th unit vector of `ℓ¹`. -/
noncomputable abbrev unitVec (k : ι) : lp (fun _ : ι => ℂ) 1 := lp.single 1 k (1 : ℂ)

/-- The `k`-th column of `T` on `ℓ¹`: the image of the unit vector. -/
noncomputable abbrev column (T : lp (fun _ : ι => ℂ) 1 →L[ℂ] lp (fun _ : ι => ℂ) 1) (k : ι) :
    lp (fun _ : ι => ℂ) 1 := T (unitVec k)

theorem norm_column_le (T : lp (fun _ : ι => ℂ) 1 →L[ℂ] lp (fun _ : ι => ℂ) 1) (k : ι) :
    ‖column T k‖ ≤ ‖T‖ := by
  have h : ‖unitVec (ι := ι) k‖ = 1 := by
    simp [unitVec]
  calc ‖column T k‖ ≤ ‖T‖ * ‖unitVec (ι := ι) k‖ := T.le_opNorm _
    _ = ‖T‖ := by rw [h, mul_one]

/-- **The norm of an operator on `ℓ¹` is the largest norm of its columns:** `‖T‖ ≤ M` iff every column has norm at
most `M`. -/
theorem opNorm_le_iff_columns (T : lp (fun _ : ι => ℂ) 1 →L[ℂ] lp (fun _ : ι => ℂ) 1) {M : ℝ} (hM : 0 ≤ M) :
    ‖T‖ ≤ M ↔ ∀ k, ‖column T k‖ ≤ M := by
  refine ⟨fun h k => (norm_column_le T k).trans h, fun h => ?_⟩
  refine T.opNorm_le_bound hM fun a => ?_
  have hs := (lp.hasSum_single (E := fun _ : ι => ℂ) (p := 1) ENNReal.one_ne_top a).mapL T
  have hnorm : HasSum (fun k : ι => ‖a k‖) ‖a‖ := by
    have := lp.hasSum_norm (E := fun _ : ι => ℂ) (p := 1) (by norm_num) a
    simpa using this
  have hterm : ∀ k : ι, ‖T (lp.single 1 k (a k))‖ ≤ M * ‖a k‖ := fun k => by
    have : lp.single 1 k (a k) = (a k) • unitVec k := by
      ext j
      by_cases hj : j = k
      · subst hj; simp [unitVec]
      · simp [unitVec, Pi.single_eq_of_ne hj]
    rw [this, map_smul, norm_smul, mul_comm]
    exact mul_le_mul_of_nonneg_right (h k) (norm_nonneg _)
  have hsum : Summable fun k : ι => ‖T (lp.single 1 k (a k))‖ :=
    Summable.of_nonneg_of_le (fun _ => norm_nonneg _) hterm (hnorm.summable.mul_left M)
  calc ‖T a‖ = ‖∑' k : ι, T (lp.single 1 k (a k))‖ := by rw [hs.tsum_eq]
    _ ≤ ∑' k : ι, ‖T (lp.single 1 k (a k))‖ := norm_tsum_le_tsum_norm hsum
    _ ≤ ∑' k : ι, M * ‖a k‖ := Summable.tsum_le_tsum hterm hsum (hnorm.summable.mul_left M)
    _ = M * ‖a‖ := by rw [tsum_mul_left, hnorm.tsum_eq]

/-- With the supremum: `‖T‖ = ⨆ k, ‖column T k‖` when there is a column. -/
theorem opNorm_eq_sup_columns [Nonempty ι] (T : lp (fun _ : ι => ℂ) 1 →L[ℂ] lp (fun _ : ι => ℂ) 1) :
    ‖T‖ = ⨆ k, ‖column T k‖ := by
  have hbdd : BddAbove (Set.range fun k => ‖column T k‖) := ⟨‖T‖, by rintro _ ⟨k, rfl⟩; exact norm_column_le T k⟩
  refine le_antisymm ?_ (ciSup_le fun k => norm_column_le T k)
  exact (opNorm_le_iff_columns T (le_ciSup_of_le hbdd (Classical.arbitrary ι) (norm_nonneg _))).2
    fun k => le_ciSup hbdd k

end Columns

end DSS.NKWeighted
