import Mathlib.Analysis.Normed.Module.Completion
import Mathlib.Algebra.MonoidAlgebra.Defs
import Mathlib.Algebra.MonoidAlgebra.Basic
import Mathlib.Analysis.Normed.Group.Constructions
import Mathlib.Analysis.Normed.Algebra.Exponential
import Mathlib.Topology.Algebra.LinearMapCompletion
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-!
# The weighted ℓ¹ algebra of proof/A_all.md §2 (proof/FORMAL.md row 61; #1329)

The space of §2 is the set of series `f = Σ f_{j,μ} u^j e^{iμθ}` (`j ∈ ℕ`, `μ ∈ ℤ`, complex coefficients) with
`‖f‖ = Σ |f_{j,μ}| ρ^j` finite. The note says that it is a Banach algebra, `‖f g‖ ≤ ‖f‖ ‖g‖`, for the convolution product
of the coefficients, which is the product of the series.

Here the algebra is built for any weight `w : ℕ × ℤ → ℝ` with `w > 0`, `w (p + q) ≤ w p * w q` and `w 0 = 1`
(`Weight w`): the note's weight is `w (j, μ) = ρ^j`, and Lemma 1's proof uses the weights `ρ^j (1+|μ|)^k`, which
are submultiplicative. The construction:

* `Fin1 w` is the algebra `ℂ[ℕ × ℤ]` of finitely supported coefficient families with the norm `Σ |f p| w p`.
  `norm_mul_le` is a finite computation (`NormedCommRing (Fin1 w)`, `NormedAlgebra ℂ`).
* `Alg w` is its completion. Mathlib turns the completion of a normed commutative algebra into a complete normed
  commutative algebra over `ℂ` (a Banach algebra with unit, so `NormedSpace.exp` is available in it).
* `coef p : Alg w →L[ℂ] ℂ` is the coefficient `f_p`, with `|f_p| w p ≤ ‖f‖`, and `norm_eq_tsum` shows that the completion is
  the space of the note: `Summable fun p => ‖coef p f‖ * w p` and `‖f‖ = ∑' p, ‖coef p f‖ * w p`, and `f` is determined
  by its coefficients (`ext_coef`). The product has the coefficients of the convolution: `coef_mul`.

No hypothesis stands for anything outside Lean here. The identification with `lp (fun _ => ℂ) 1` by scaling each
coefficient by `w p` is not stated: `norm_eq_tsum` and `ext_coef` say the same thing without the transport.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open AddMonoidAlgebra UniformSpace

/-- The index `(j, μ)` of a coefficient: the power `j ≥ 0` of `u` and the harmonic `μ ∈ ℤ`. -/
abbrev Idx : Type := ℕ × ℤ

/-- A positive submultiplicative weight with `w 0 = 1`. -/
class Weight (w : Idx → ℝ) : Prop where
  pos : ∀ p, 0 < w p
  mul_le : ∀ p q, w (p + q) ≤ w p * w q
  zero : w 0 = 1

/-- Finitely supported coefficient families, with the convolution product, normed by `Σ |f p| w p`. -/
def Fin1 (_w : Idx → ℝ) : Type := AddMonoidAlgebra ℂ Idx

namespace Fin1

variable {w : Idx → ℝ}

noncomputable instance : CommRing (Fin1 w) := inferInstanceAs (CommRing (AddMonoidAlgebra ℂ Idx))
noncomputable instance : Algebra ℂ (Fin1 w) := inferInstanceAs (Algebra ℂ (AddMonoidAlgebra ℂ Idx))

/-- The coefficients of an element, as a finitely supported function. -/
def cf (f : Fin1 w) : Idx →₀ ℂ := AddMonoidAlgebra.coeff (show AddMonoidAlgebra ℂ Idx from f)

/-- The element with the given coefficients. -/
def mk (f : Idx →₀ ℂ) : Fin1 w := show AddMonoidAlgebra ℂ Idx from AddMonoidAlgebra.ofCoeff f

/-- The monomial `a u^j e^{iμθ}`. -/
noncomputable def single (p : Idx) (a : ℂ) : Fin1 w := show AddMonoidAlgebra ℂ Idx from AddMonoidAlgebra.single p a

@[simp] theorem cf_mk (f : Idx →₀ ℂ) : (mk f : Fin1 w).cf = f := rfl
@[simp] theorem mk_cf (f : Fin1 w) : mk f.cf = f := rfl
@[simp] theorem cf_single (p : Idx) (a : ℂ) : (single p a : Fin1 w).cf = Finsupp.single p a := rfl
theorem cf_injective : Function.Injective (cf : Fin1 w → Idx →₀ ℂ) := fun _ _ h => AddMonoidAlgebra.coeff_injective h
@[ext] theorem ext {f g : Fin1 w} (h : ∀ p, f.cf p = g.cf p) : f = g := cf_injective (Finsupp.ext h)
@[simp] theorem cf_zero : (0 : Fin1 w).cf = 0 := rfl
@[simp] theorem cf_add (f g : Fin1 w) : (f + g).cf = f.cf + g.cf := rfl
@[simp] theorem cf_neg (f : Fin1 w) : (-f).cf = -f.cf := rfl
@[simp] theorem cf_sub (f g : Fin1 w) : (f - g).cf = f.cf - g.cf := rfl
@[simp] theorem cf_smul (a : ℂ) (f : Fin1 w) : (a • f).cf = a • f.cf := rfl
theorem single_mul_single (p q : Idx) (a b : ℂ) : (single p a * single q b : Fin1 w) = single (p + q) (a * b) :=
  AddMonoidAlgebra.single_mul_single p q a b
theorem one_eq : (1 : Fin1 w) = single 0 1 := rfl
theorem cf_sum {ι : Type*} (S : Finset ι) (g : ι → Fin1 w) : (∑ i ∈ S, g i).cf = ∑ i ∈ S, (g i).cf :=
  AddMonoidAlgebra.coeff_sum S (fun i => show AddMonoidAlgebra ℂ Idx from g i)
theorem cf_mul (f g : Fin1 w) :
    (f * g).cf = f.cf.sum fun p a => g.cf.sum fun q b => Finsupp.single (p + q) (a * b) := by
  have := AddMonoidAlgebra.mul_def (show AddMonoidAlgebra ℂ Idx from f) (show AddMonoidAlgebra ℂ Idx from g)
  exact congrArg AddMonoidAlgebra.coeff this |>.trans (by
    simp only [Finsupp.sum, AddMonoidAlgebra.coeff_sum, AddMonoidAlgebra.coeff_single]
    rfl)
theorem single_add_index (p : Idx) (a b : ℂ) : (single p (a + b) : Fin1 w) = single p a + single p b :=
  AddMonoidAlgebra.single_add p a b

theorem induction_linear {motive : Fin1 w → Prop} (x : Fin1 w) (zero : motive 0)
    (add : ∀ x y : Fin1 w, motive x → motive y → motive (x + y)) (single : ∀ p a, motive (single p a)) :
    motive x :=
  AddMonoidAlgebra.induction_linear (motive := motive) x zero add single

variable [Weight w]

/-- `‖f‖ = Σ |f p| w p`. -/
noncomputable instance : Norm (Fin1 w) := ⟨fun f => f.cf.sum fun p a => ‖a‖ * w p⟩

omit [Weight w] in
theorem norm_def (f : Fin1 w) : ‖f‖ = f.cf.sum fun p a => ‖a‖ * w p := rfl

theorem norm_eq_sum (f : Fin1 w) (S : Finset Idx) (h : f.cf.support ⊆ S) :
    ‖f‖ = ∑ p ∈ S, ‖f.cf p‖ * w p := by
  rw [norm_def, Finsupp.sum_of_support_subset f.cf h]
  intro p _; simp

theorem norm_nonneg' (f : Fin1 w) : 0 ≤ ‖f‖ :=
  Finset.sum_nonneg fun p _ => mul_nonneg (norm_nonneg _) (Weight.pos p).le

theorem norm_single (p : Idx) (a : ℂ) : ‖(single p a : Fin1 w)‖ = ‖a‖ * w p := by
  rw [norm_def]; simp [Finsupp.sum_single_index]

theorem norm_add_le' (f g : Fin1 w) : ‖f + g‖ ≤ ‖f‖ + ‖g‖ := by
  classical
  have hs : (f + g).cf.support ⊆ f.cf.support ∪ g.cf.support := Finsupp.support_add
  rw [norm_eq_sum (f + g) _ hs, norm_eq_sum f (f.cf.support ∪ g.cf.support) Finset.subset_union_left,
    norm_eq_sum g (f.cf.support ∪ g.cf.support) Finset.subset_union_right, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun p _ => ?_
  rw [← add_mul]
  exact mul_le_mul_of_nonneg_right (by simpa using norm_add_le (f.cf p) (g.cf p)) (Weight.pos p).le

theorem norm_neg' (f : Fin1 w) : ‖-f‖ = ‖f‖ := by
  rw [norm_def, norm_def]; simp [Finsupp.sum, Finsupp.support_neg]

theorem eq_zero_of_norm (f : Fin1 w) (h : ‖f‖ = 0) : f = 0 := by
  rw [norm_def, Finsupp.sum] at h
  have := (Finset.sum_eq_zero_iff_of_nonneg fun p _ => mul_nonneg (norm_nonneg _) (Weight.pos p).le).1 h
  ext p
  by_cases hp : p ∈ f.cf.support
  · have := this p hp
    rcases mul_eq_zero.1 this with h1 | h1
    · simpa using h1
    · exact absurd h1 (Weight.pos p).ne'
  · simpa using hp

noncomputable instance : NormedAddCommGroup (Fin1 w) :=
  AddGroupNorm.toNormedAddCommGroup
    { toFun := fun f => ‖f‖
      map_zero' := by simp [norm_def]
      add_le' := norm_add_le'
      neg' := norm_neg'
      eq_zero_of_map_eq_zero' := eq_zero_of_norm }

omit [Weight w] in
theorem norm_eq (f : Fin1 w) : ‖f‖ = f.cf.sum fun p a => ‖a‖ * w p := rfl

theorem norm_smul' (a : ℂ) (f : Fin1 w) : ‖a • f‖ = ‖a‖ * ‖f‖ := by
  classical
  have hs : (a • f).cf.support ⊆ f.cf.support := by
    intro p hp; simp [Finsupp.mem_support_iff] at hp ⊢; exact hp.2
  rw [norm_eq_sum (a • f) _ hs, norm_eq f, Finsupp.sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun p _ => ?_
  simp; ring

noncomputable instance : NormedSpace ℂ (Fin1 w) := ⟨fun a f => (norm_smul' a f).le⟩

theorem norm_mul_le' (f g : Fin1 w) : ‖f * g‖ ≤ ‖f‖ * ‖g‖ := by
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

noncomputable instance : NormedCommRing (Fin1 w) :=
  { (inferInstance : NormedAddCommGroup (Fin1 w)), (inferInstance : CommRing (Fin1 w)) with
    norm_mul_le := norm_mul_le' }

noncomputable instance : NormedAlgebra ℂ (Fin1 w) :=
  { (inferInstance : Algebra ℂ (Fin1 w)) with
    norm_smul_le := fun a f => (norm_smul' a f).le }

theorem norm_one' : ‖(1 : Fin1 w)‖ = 1 := by
  rw [one_eq, norm_single]; simp [Weight.zero]

noncomputable instance : NormOneClass (Fin1 w) := ⟨norm_one'⟩

theorem coef_mul_le (f : Fin1 w) (p : Idx) : ‖f.cf p‖ * w p ≤ ‖f‖ := by
  classical
  rw [norm_eq_sum f (insert p f.cf.support) (Finset.subset_insert _ _)]
  refine (Finset.single_le_sum (f := fun q => ‖f.cf q‖ * w q) (fun q _ => mul_nonneg (norm_nonneg _)
    (Weight.pos q).le) (Finset.mem_insert_self p _))

theorem sum_le_norm (f : Fin1 w) (S : Finset Idx) : ∑ p ∈ S, ‖f.cf p‖ * w p ≤ ‖f‖ := by
  classical
  rw [norm_eq_sum f (S ∪ f.cf.support) Finset.subset_union_right]
  exact Finset.sum_le_sum_of_subset_of_nonneg Finset.subset_union_left
    fun q _ _ => mul_nonneg (norm_nonneg _) (Weight.pos q).le

/-- The coefficient `f p` as a bounded linear functional. -/
noncomputable def coefF (p : Idx) : Fin1 w →L[ℂ] ℂ :=
  LinearMap.mkContinuous
    { toFun := fun f => f.cf p
      map_add' := fun f g => by simp
      map_smul' := fun a f => by simp } (1 / w p) (fun f => by
    show ‖f.cf p‖ ≤ 1 / w p * ‖f‖
    have := coef_mul_le f p
    have hp := Weight.pos (w := w) p
    rw [div_mul_eq_mul_div, one_mul, le_div_iff₀ hp]
    simpa [mul_comm] using this)

@[simp] theorem coefF_apply (p : Idx) (f : Fin1 w) : coefF p f = f.cf p := rfl

end Fin1

/-- **The algebra of §2**: the completion of `Fin1 w`. A complete normed commutative algebra over `ℂ` (instances of
Mathlib), whose elements are the coefficient families with `Σ |f p| w p` finite (`norm_eq_tsum`). -/
abbrev Alg (w : Idx → ℝ) [Weight w] : Type := Completion (Fin1 w)

namespace Alg

variable {w : Idx → ℝ} [Weight w]

noncomputable example : NormedCommRing (Alg w) := inferInstance
noncomputable example : NormedAlgebra ℂ (Alg w) := inferInstance
noncomputable example : CompleteSpace (Alg w) := inferInstance

/-- The embedding of the finitely supported families. -/
noncomputable def ofFin : Fin1 w →L[ℂ] Alg w := Completion.toComplL

theorem ofFin_apply (f : Fin1 w) : ofFin f = (f : Alg w) := rfl

theorem norm_ofFin (f : Fin1 w) : ‖(f : Alg w)‖ = ‖f‖ := Completion.norm_coe f

theorem denseRange_ofFin : DenseRange (fun f : Fin1 w => (f : Alg w)) := Completion.denseRange_coe

/-- The coefficient `f_p`: `|f_p| w p ≤ ‖f‖`. -/
noncomputable def coef (p : Idx) : Alg w →L[ℂ] ℂ := (Fin1.coefF p).fromCompletion

@[simp] theorem coef_coe (p : Idx) (f : Fin1 w) : coef p (f : Alg w) = f.cf p := by
  simp [coef, ContinuousLinearMap.fromCompletion_apply_coe]

/-- Induction on the dense subalgebra. -/
theorem induction_on {motive : Alg w → Prop} (hc : IsClosed {f | motive f}) (f : Alg w)
    (h : ∀ g : Fin1 w, motive (g : Alg w)) : motive f :=
  Completion.induction_on f hc h

theorem sum_le_norm (f : Alg w) (S : Finset Idx) : ∑ p ∈ S, ‖coef p f‖ * w p ≤ ‖f‖ := by
  refine induction_on (motive := fun f => ∑ p ∈ S, ‖coef p f‖ * w p ≤ ‖f‖) ?_ f fun g => ?_
  · exact isClosed_le (by fun_prop) (by fun_prop)
  · simpa [norm_ofFin] using Fin1.sum_le_norm g S

theorem summable_coef (f : Alg w) : Summable fun p => ‖coef p f‖ * w p :=
  summable_of_sum_le (fun p => mul_nonneg (norm_nonneg _) (Weight.pos p).le) (sum_le_norm f)

theorem tsum_le_norm (f : Alg w) : ∑' p, ‖coef p f‖ * w p ≤ ‖f‖ :=
  Real.tsum_le_of_sum_le (fun p => mul_nonneg (norm_nonneg _) (Weight.pos p).le) (sum_le_norm f)

/-- **The norm of the note**: `‖f‖ = Σ |f_{j,μ}| ρ^j`, for the weight `w`. -/
theorem norm_eq_tsum (f : Alg w) : ‖f‖ = ∑' p, ‖coef p f‖ * w p := by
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

/-- An element is determined by its coefficients. -/
theorem ext_coef {f g : Alg w} (h : ∀ p, coef p f = coef p g) : f = g := by
  have : ‖f - g‖ = 0 := by
    rw [norm_eq_tsum]; simp [h]
  exact sub_eq_zero.1 (norm_eq_zero.1 this)

theorem coef_eq_zero_of_norm_eq_zero {f : Alg w} (h : ‖f‖ = 0) (p : Idx) : coef p f = 0 := by
  rw [norm_eq_zero.1 h]; simp

end Alg

/-- The note's weight `ρ^j (1+|μ|)^k` of the coefficient `(j, μ)`; `k = 0` is `ρ^j` of §2. -/
noncomputable def wt (ρ : ℝ) (k : ℕ) : Idx → ℝ := fun p => ρ ^ p.1 * (1 + |(p.2 : ℝ)|) ^ k

theorem wt_apply (ρ : ℝ) (k : ℕ) (p : Idx) : wt ρ k p = ρ ^ p.1 * (1 + |(p.2 : ℝ)|) ^ k := rfl

instance weight_wt (ρ : ℝ) (k : ℕ) [Fact (0 < ρ)] : Weight (wt ρ k) where
  pos p := by
    have := Fact.out (p := 0 < ρ)
    simp only [wt_apply]; positivity
  mul_le p q := by
    have hρ := Fact.out (p := 0 < ρ)
    simp only [wt_apply, Prod.fst_add, Prod.snd_add, pow_add, Int.cast_add]
    have h1 : 1 + |((p.2 : ℝ) + (q.2 : ℝ))| ≤ (1 + |(p.2 : ℝ)|) * (1 + |(q.2 : ℝ)|) := by
      nlinarith [abs_add_le (p.2 : ℝ) (q.2 : ℝ), abs_nonneg (p.2 : ℝ), abs_nonneg (q.2 : ℝ),
        mul_nonneg (abs_nonneg (p.2 : ℝ)) (abs_nonneg (q.2 : ℝ))]
    have h2 : (1 + |((p.2 : ℝ) + (q.2 : ℝ))|) ^ k ≤ ((1 + |(p.2 : ℝ)|) * (1 + |(q.2 : ℝ)|)) ^ k :=
      pow_le_pow_left₀ (by positivity) h1 k
    rw [mul_pow] at h2
    calc ρ ^ p.1 * ρ ^ q.1 * (1 + |(p.2 : ℝ) + (q.2 : ℝ)|) ^ k
        ≤ ρ ^ p.1 * ρ ^ q.1 * ((1 + |(p.2 : ℝ)|) ^ k * (1 + |(q.2 : ℝ)|) ^ k) := by gcongr
      _ = _ := by ring
  zero := by simp [wt_apply]

end DSS.NKAlgebra
