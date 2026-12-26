import DSS.NKWideWeights
import DSS.NKWideColumn
import DSS.NKWideDelta
import DSS.NKWideBound
import DSS.NKWideRefl
import DSS.NKWideContr
import DSS.NKWideTau
import DSS.NKWideTau2
import DSS.NKWideTau3
import DSS.NKWideTau4
import DSS.NKWideTau5
import DSS.NKWideTau6
import DSS.NKWideB
import DSS.NKWideOm
import DSS.NKWideTauOm
import DSS.NKWideTauNum

/-!
#1329 (leanwide, proof/FORMAL.md rows 82 to 84): for every theorem of `DSS/NKWideWeights.lean`, `DSS/NKWideColumn.lean`, `DSS/NKWideDelta.lean`, a copy `wrong_<name>` whose
conclusion `P` is replaced by `¬ P`, under the proof script of the true theorem. This file must NOT compile.
From `lean/`:

    lake env lean review/MustFail_leanwide.lean     -- exit 1, with 86 errors

Made by `review/make_mustfail_leanwide.py` from the sources.
-/

-- NKWideWeights
set_option linter.unusedSectionVars false
namespace DSS.NKWide
open DSS.NKAlgebra Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
section Basic
variable {v v' : Idx → ℝ} {C C' : ℝ} {f g : S ρ}
namespace Bd
theorem wrong_mono_C (h : Bd v C g) (hC : C ≤ C') : ¬ (Bd v C' g) := fun F => (h F).trans hC
end Bd
namespace Bd
theorem wrong_mono_v (h : Bd v' C g) (hv : ∀ p, v p ≤ v' p) : ¬ (Bd v C g) := fun F =>
  (Finset.sum_le_sum fun p _ => mul_le_mul_of_nonneg_left (hv p) (norm_nonneg _)).trans (h F)
end Bd
namespace Bd
theorem wrong_nonneg (h : Bd v C g) : ¬ (0 ≤ C) := by
  simpa using h ∅
end Bd
namespace Bd
theorem wrong_zero (hC : 0 ≤ C) : ¬ (Bd v C (0 : S ρ)) := fun F => by simpa using hC
end Bd
namespace Bd
theorem wrong_add (hv : ∀ p, 0 ≤ v p) (hf : Bd v C f) (hg : Bd v C' g) : ¬ (Bd v (C + C') (f + g)) := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p (f + g)‖ * v p ≤ ∑ p ∈ F, (‖Alg.coef p f‖ * v p + ‖Alg.coef p g‖ * v p) := by
        refine Finset.sum_le_sum fun p _ => ?_
        rw [map_add, ← add_mul]
        exact mul_le_mul_of_nonneg_right (norm_add_le _ _) (hv p)
    _ = ∑ p ∈ F, ‖Alg.coef p f‖ * v p + ∑ p ∈ F, ‖Alg.coef p g‖ * v p := Finset.sum_add_distrib
    _ ≤ C + C' := add_le_add (hf F) (hg F)
end Bd
namespace Bd
theorem wrong_neg (hf : Bd v C f) : ¬ (Bd v C (-f)) := fun F => by simpa using hf F
end Bd
namespace Bd
theorem wrong_sub (hv : ∀ p, 0 ≤ v p) (hf : Bd v C f) (hg : Bd v C' g) : ¬ (Bd v (C + C') (f - g)) := by
  rw [sub_eq_add_neg]; exact hf.add hv hg.neg
end Bd
namespace Bd
theorem wrong_smul (a : ℂ) (hf : Bd v C f) : ¬ (Bd v (‖a‖ * C) (a • f)) := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p (a • f)‖ * v p = ‖a‖ * ∑ p ∈ F, ‖Alg.coef p f‖ * v p := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [map_smul, smul_eq_mul, norm_mul]; ring
    _ ≤ ‖a‖ * C := mul_le_mul_of_nonneg_left (hf F) (norm_nonneg _)
end Bd
namespace Bd
theorem wrong_of_tendsto {ι : Type*} {l : Filter ι} [l.NeBot] {h : ι → S ρ} (hh : Tendsto h l (𝓝 g))
    (hb : ∀ᶠ i in l, Bd v C (h i)) : ¬ (Bd v C g) := fun F => by
  have ht : Tendsto (fun i => ∑ p ∈ F, ‖Alg.coef p (h i)‖ * v p) l (𝓝 (∑ p ∈ F, ‖Alg.coef p g‖ * v p)) := by
    refine tendsto_finsetSum _ fun p _ => ?_
    exact (((Alg.coef p).continuous.tendsto g).comp hh).norm.mul_const _
  exact le_of_tendsto ht (hb.mono fun i hi => hi F)
end Bd
theorem wrong_bd_wt_iff {C : ℝ} {g : S ρ} : ¬ (Bd (fun p : Idx => ρ ^ p.1) C g ↔ ‖g‖ ≤ C) := by
  have hw : (fun p : Idx => ρ ^ p.1) = wt ρ 0 := by funext p; simp [wt_apply]
  rw [hw]
  constructor
  · intro h
    rw [Alg.norm_eq_tsum]
    exact Real.tsum_le_of_sum_le (fun p => mul_nonneg (norm_nonneg _) (Weight.pos (w := wt ρ 0) p).le) h
  · intro h F
    exact (Alg.sum_le_norm g F).trans h
namespace Bd
theorem wrong_of_le {h : S ρ} (hle : ∀ p, ‖Alg.coef p h‖ * v p ≤ ‖Alg.coef p g‖ * v' p) (hg : Bd v' C g) : ¬ (Bd v C h) :=
  fun F => (Finset.sum_le_sum fun p _ => hle p).trans (hg F)
end Bd
namespace Bd
theorem wrong_add_w {C' : ℝ} (hg : Bd v C g) (hg' : Bd v' C' g) : ¬ (Bd (fun p => v p + v' p) (C + C') g) := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p g‖ * (v p + v' p) = ∑ p ∈ F, ‖Alg.coef p g‖ * v p + ∑ p ∈ F, ‖Alg.coef p g‖ * v' p := by
        rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun p _ => by ring
    _ ≤ C + C' := add_le_add (hg F) (hg' F)
end Bd
namespace Bd
theorem wrong_sum_w {ι : Type*} (s : Finset ι) {w : ι → Idx → ℝ} {c : ι → ℝ} (hg : ∀ m ∈ s, Bd (w m) (c m) g) : ¬ (Bd (fun p => ∑ m ∈ s, w m p) (∑ m ∈ s, c m) g) := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p g‖ * ∑ m ∈ s, w m p = ∑ m ∈ s, ∑ p ∈ F, ‖Alg.coef p g‖ * w m p := by
        simp only [Finset.mul_sum]; exact Finset.sum_comm
    _ ≤ ∑ m ∈ s, c m := Finset.sum_le_sum fun m hm => hg m hm F
end Bd
end Basic
section Weights
theorem wrong_uW_nonneg {r : ℝ} (hr : 0 ≤ r) (σ : ℝ) (p : Idx) : ¬ (0 ≤ uW r σ p) := by unfold uW; positivity
theorem wrong_vW_nonneg {r : ℝ} (hr : 0 ≤ r) (σ : ℝ) (m : ℤ) (p : Idx) : ¬ (0 ≤ vW r σ m p) := by unfold vW; positivity
theorem wrong_uW_eq_vW (r σ : ℝ) : ¬ (uW r σ = vW r σ 0) := by funext p; simp [uW, vW]
theorem wrong_vW_add {r : ℝ} (hr : 0 ≤ r) {σ : ℝ} (hσ : 0 ≤ σ) (m : ℤ) (p q : Idx) : ¬ (vW r σ m (p + q) ≤ uW r σ p * vW r σ m q) := by
  unfold vW uW
  have h1 : |((p + q).2 : ℝ) - m| ≤ |(p.2 : ℝ)| + |(q.2 : ℝ) - m| := by
    have : (((p + q).2 : ℤ) : ℝ) - m = (p.2 : ℝ) + ((q.2 : ℝ) - m) := by simp; ring
    rw [this]; exact abs_add_le _ _
  have h2 : Real.exp (σ * |((p + q).2 : ℝ) - m|) ≤ Real.exp (σ * |(p.2 : ℝ)|) * Real.exp (σ * |(q.2 : ℝ) - m|) := by
    rw [← Real.exp_add, ← mul_add]
    exact Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left h1 hσ)
  have h3 : r ^ (p + q).1 = r ^ p.1 * r ^ q.1 := by simp [pow_add]
  calc r ^ (p + q).1 * Real.exp (σ * |((p + q).2 : ℝ) - m|)
      ≤ (r ^ p.1 * r ^ q.1) * (Real.exp (σ * |(p.2 : ℝ)|) * Real.exp (σ * |(q.2 : ℝ) - m|)) := by
        rw [h3]; exact mul_le_mul_of_nonneg_left h2 (by positivity)
    _ = _ := by ring
theorem wrong_uW_add {r : ℝ} (hr : 0 ≤ r) {σ : ℝ} (hσ : 0 ≤ σ) (p q : Idx) : ¬ (uW r σ (p + q) ≤ uW r σ p * uW r σ q) := by
  have := vW_add hr hσ 0 p q
  simpa [uW_eq_vW] using this
end Weights
section Mul
variable {u1 u2 v v1 v2 : Idx → ℝ}
theorem wrong_tendsto_trunc (f : S ρ) : ¬ (Tendsto (fun F : Finset Idx => trunc F f) atTop (𝓝 f)) :=
  hasSum_single_coef f
theorem wrong_coef_trunc (F : Finset Idx) (f : S ρ) (r : Idx) : ¬ (Alg.coef r (trunc F f) = if r ∈ F then Alg.coef r f else 0) := by
  classical
  unfold trunc
  rw [map_sum]
  simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  rw [Finset.sum_ite_eq']
theorem wrong_coef_trunc_mul (F G : Finset Idx) (f g : S ρ) (r : Idx) : ¬ (Alg.coef r (trunc F f * trunc G g) =
      ∑ p ∈ F, ∑ q ∈ G, if p + q = r then Alg.coef p f * Alg.coef q g else 0) := by
  classical
  have h1 : trunc F f * trunc G g = ((∑ p ∈ F, ∑ q ∈ G,
      (Fin1.single (p + q) (Alg.coef p f * Alg.coef q g) : Fin1 (wt ρ 0)) : Fin1 (wt ρ 0)) : S ρ) := by
    unfold trunc
    rw [Finset.sum_mul_sum]
    rw [← Alg.ofFin_apply]
    simp only [map_sum, Alg.ofFin_apply]
    refine Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun q _ => ?_
    rw [← UniformSpace.Completion.coe_mul, Fin1.single_mul_single]
  rw [h1, Alg.coef_coe]
  simp only [Fin1.cf_sum, Fin1.cf_single, Finsupp.coe_finsetSum, Finset.sum_apply, Finsupp.single_apply]
theorem wrong_sum_conv_le (F G T : Finset Idx) (x y : Idx → ℂ) {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) : ¬ (∑ r ∈ T, ‖∑ p ∈ F, ∑ q ∈ G, (if p + q = r then x p * y q else 0)‖ * v r ≤
      ∑ p ∈ F, ∑ q ∈ G, ‖x p‖ * ‖y q‖ * v (p + q)) := by
  classical
  calc ∑ r ∈ T, ‖∑ p ∈ F, ∑ q ∈ G, (if p + q = r then x p * y q else 0)‖ * v r
      ≤ ∑ r ∈ T, (∑ p ∈ F, ∑ q ∈ G, (if p + q = r then ‖x p‖ * ‖y q‖ else 0)) * v r := by
        refine Finset.sum_le_sum fun r _ => mul_le_mul_of_nonneg_right ?_ (hv r)
        refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun p _ => (norm_sum_le _ _).trans
          (Finset.sum_le_sum fun q _ => ?_))
        by_cases h : p + q = r <;> simp [h]
    _ = ∑ p ∈ F, ∑ q ∈ G, ∑ r ∈ T, (if p + q = r then ‖x p‖ * ‖y q‖ else 0) * v r := by
        simp only [Finset.sum_mul]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [Finset.sum_comm]
    _ ≤ ∑ p ∈ F, ∑ q ∈ G, ‖x p‖ * ‖y q‖ * v (p + q) := by
        refine Finset.sum_le_sum fun p _ => Finset.sum_le_sum fun q _ => ?_
        have : ∑ r ∈ T, (if p + q = r then ‖x p‖ * ‖y q‖ else 0) * v r =
            if p + q ∈ T then ‖x p‖ * ‖y q‖ * v (p + q) else 0 := by
          simp only [ite_mul, zero_mul]
          rw [Finset.sum_ite_eq]
        rw [this]
        split_ifs
        · exact le_rfl
        · exact mul_nonneg (mul_nonneg (norm_nonneg _) (norm_nonneg _)) (hv _)
namespace Bd
theorem wrong_mul (hv : ∀ p, 0 ≤ v p) (hv1 : ∀ p, 0 ≤ v1 p)
    (hv2 : ∀ p, 0 ≤ v2 p) (hle : ∀ p q, v (p + q) ≤ u1 p * v1 q + u2 p * v2 q) {f g : S ρ} {A1 B1 A2 B2 : ℝ}
    (hf1 : Bd u1 A1 f) (hg1 : Bd v1 B1 g) (hf2 : Bd u2 A2 f) (hg2 : Bd v2 B2 g) : ¬ (Bd v (A1 * B1 + A2 * B2) (f * g)) := by
  classical
  have hlim : Tendsto (fun FG : Finset Idx × Finset Idx => trunc FG.1 f * trunc FG.2 g) (atTop ×ˢ atTop) (𝓝 (f * g)) := by
    have h1 : Tendsto (fun FG : Finset Idx × Finset Idx => trunc FG.1 f) (atTop ×ˢ atTop) (𝓝 f) :=
      (tendsto_trunc f).comp tendsto_fst
    have h2 : Tendsto (fun FG : Finset Idx × Finset Idx => trunc FG.2 g) (atTop ×ˢ atTop) (𝓝 g) :=
      (tendsto_trunc g).comp tendsto_snd
    exact h1.mul h2
  refine Bd.of_tendsto hlim (Eventually.of_forall fun FG => ?_)
  obtain ⟨F, G⟩ := FG
  intro T
  have hA1 := hf1 F
  have hA2 := hf2 F
  have hB1 := hg1 G
  have hB2 := hg2 G
  have hnn1 : 0 ≤ A1 := (Bd.nonneg hf1)
  have hnn2 : 0 ≤ A2 := (Bd.nonneg hf2)
  have hnnb1 : 0 ≤ B1 := (Bd.nonneg hg1)
  have hnnb2 : 0 ≤ B2 := (Bd.nonneg hg2)
  calc ∑ r ∈ T, ‖Alg.coef r (trunc F f * trunc G g)‖ * v r
      = ∑ r ∈ T, ‖∑ p ∈ F, ∑ q ∈ G, (if p + q = r then Alg.coef p f * Alg.coef q g else 0)‖ * v r := by
        refine Finset.sum_congr rfl fun r _ => ?_
        rw [coef_trunc_mul F G f g r]
    _ ≤ ∑ p ∈ F, ∑ q ∈ G, ‖Alg.coef p f‖ * ‖Alg.coef q g‖ * v (p + q) :=
        sum_conv_le F G T (fun p => Alg.coef p f) (fun q => Alg.coef q g) hv
    _ ≤ ∑ p ∈ F, ∑ q ∈ G, (‖Alg.coef p f‖ * ‖Alg.coef q g‖ * (u1 p * v1 q + u2 p * v2 q)) :=
        Finset.sum_le_sum fun p _ => Finset.sum_le_sum fun q _ =>
          mul_le_mul_of_nonneg_left (hle p q) (mul_nonneg (norm_nonneg _) (norm_nonneg _))
    _ = (∑ p ∈ F, ‖Alg.coef p f‖ * u1 p) * (∑ q ∈ G, ‖Alg.coef q g‖ * v1 q) +
        (∑ p ∈ F, ‖Alg.coef p f‖ * u2 p) * (∑ q ∈ G, ‖Alg.coef q g‖ * v2 q) := by
        rw [Finset.sum_mul_sum, Finset.sum_mul_sum, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun q _ => ?_
        ring
    _ ≤ A1 * B1 + A2 * B2 := by
        refine add_le_add (mul_le_mul hA1 hB1 (Finset.sum_nonneg fun q _ => mul_nonneg (norm_nonneg _) (hv1 q)) hnn1)
          (mul_le_mul hA2 hB2 (Finset.sum_nonneg fun q _ => mul_nonneg (norm_nonneg _) (hv2 q)) hnn2)
end Bd
end Mul
section Ops
variable {v v' : Idx → ℝ} {C : ℝ} {g : S ρ}
namespace Bd
theorem wrong_of_inj {h g : S ρ} (φ : Idx → Idx) (s : Set Idx) (hinj : Set.InjOn φ s) (hz : ∀ p ∉ s, Alg.coef p h = 0)
    (hle : ∀ p ∈ s, ‖Alg.coef p h‖ * v p ≤ ‖Alg.coef (φ p) g‖ * v' (φ p))
    (hg : Bd v' C g) : ¬ (Bd v C h) := fun F => by
  classical
  have h1 : ∑ p ∈ F, ‖Alg.coef p h‖ * v p = ∑ p ∈ F.filter (· ∈ s), ‖Alg.coef p h‖ * v p := by
    rw [Finset.sum_filter]
    refine Finset.sum_congr rfl fun p _ => ?_
    by_cases hp : p ∈ s
    · simp [hp]
    · simp [hp, hz p hp]
  rw [h1]
  calc ∑ p ∈ F.filter (· ∈ s), ‖Alg.coef p h‖ * v p
      ≤ ∑ p ∈ F.filter (· ∈ s), ‖Alg.coef (φ p) g‖ * v' (φ p) :=
        Finset.sum_le_sum fun p hp => hle p (Finset.mem_filter.1 hp).2
    _ = ∑ q ∈ (F.filter (· ∈ s)).image φ, ‖Alg.coef q g‖ * v' q := by
        rw [Finset.sum_image]
        intro a ha b hb hab
        exact hinj (Finset.mem_filter.1 ha).2 (Finset.mem_filter.1 hb).2 hab
    _ ≤ C := hg _
end Bd
namespace Bd
theorem wrong_diag (m : Bdd) (hle : ∀ p, ‖m p‖ * v p ≤ v' p) (hg : Bd v' C g) : ¬ (Bd v C (diagA m g)) := fun F => by
  refine (Finset.sum_le_sum fun p _ => ?_).trans (hg F)
  rw [coef_diagA, norm_mul, mul_assoc]
  calc ‖m p‖ * (‖Alg.coef p g‖ * v p) = ‖Alg.coef p g‖ * (‖m p‖ * v p) := by ring
    _ ≤ ‖Alg.coef p g‖ * v' p := mul_le_mul_of_nonneg_left (hle p) (norm_nonneg _)
end Bd
namespace Bd
theorem wrong_integ (hle : ∀ (j : ℕ) (μ : ℤ), v (j + 1, μ) / ((j : ℝ) + 1) ≤ v' (j, μ)) 
    (hg : Bd v' C g) : ¬ (Bd v C (integ ρ 0 g)) := by
  refine Bd.of_inj (fun p => (p.1 - 1, p.2)) {p : Idx | 1 ≤ p.1} ?_ ?_ ?_ hg
  · intro a ha b hb hab
    simp only [Set.mem_ofPred_eq, Prod.mk.injEq] at ha hb hab
    exact Prod.ext (by omega) hab.2
  · intro p hp
    obtain ⟨j, μ⟩ := p
    have : j = 0 := by simpa using hp
    subst this
    exact coef_integ_zero ρ 0 g μ
  · rintro ⟨j, μ⟩ hp
    simp only [Set.mem_ofPred_eq] at hp
    obtain ⟨j, rfl⟩ : ∃ i, j = i + 1 := ⟨j - 1, by omega⟩
    rw [coef_integ]
    have h1 := hle j μ
    have hj : (0 : ℝ) < (j : ℝ) + 1 := by positivity
    have h2 : ‖(1 : ℂ) / ((j : ℂ) + 1)‖ = 1 / ((j : ℝ) + 1) := by
      rw [norm_div, norm_one]
      have : ((j : ℂ) + 1) = (((j : ℝ) + 1 : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hj]
    rw [norm_mul, h2]
    simp only [Nat.add_sub_cancel]
    calc 1 / ((j : ℝ) + 1) * ‖Alg.coef (j, μ) g‖ * v (j + 1, μ)
        = ‖Alg.coef (j, μ) g‖ * (v (j + 1, μ) / ((j : ℝ) + 1)) := by ring
      _ ≤ ‖Alg.coef (j, μ) g‖ * v' (j, μ) := mul_le_mul_of_nonneg_left h1 (norm_nonneg _)
end Bd
theorem wrong_B_coeff_le_real (ω : ℝ) (j : ℕ) (μ : ℤ) : ¬ (‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ ≤ 1) := by
  have hj : (0 : ℝ) < 2 * ((j : ℝ) + 1) := by positivity
  have h1 : ‖(2 * (j + 1 : ℂ))‖ = 2 * ((j : ℝ) + 1) := by
    have : (2 * (j + 1 : ℂ)) = ((2 * ((j : ℝ) + 1) : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hj]
  have h2 : 2 * ((j : ℝ) + 1) ≤ ‖((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ := by
    have := Complex.abs_re_le_norm ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)
    have hr : ((2 * (j + 1) : ℂ) + Complex.I * μ * ω).re = 2 * ((j : ℝ) + 1) := by
      simp [Complex.mul_re, Complex.mul_im]
    rw [hr, abs_of_pos hj] at this
    exact this
  rw [norm_div, h1]
  exact div_le_one_of_le₀ h2 (norm_nonneg _)
namespace Bd
theorem wrong_Bop_gen {ω : ℝ} (hω : ω ≠ 0)
    (hle : ∀ (j : ℕ) (μ : ℤ), ‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ * v (j, μ) ≤ v' (j + 1, μ))
    (hg : Bd v' C g) : ¬ (Bd v C (Bop ρ 0 (ω : ℂ) g)) := by
  refine Bd.of_inj (fun p => (p.1 + 1, p.2)) Set.univ ?_ (fun p hp => absurd (Set.mem_univ p) hp) ?_ hg
  · intro a _ b _ hab
    simp only [Prod.mk.injEq] at hab
    exact Prod.ext (by omega) hab.2
  · rintro ⟨j, μ⟩ _
    show ‖Alg.coef (j, μ) (Bop ρ 0 (ω : ℂ) g)‖ * v (j, μ) ≤ ‖Alg.coef (j + 1, μ) g‖ * v' (j + 1, μ)
    rw [coef_Bop ρ 0 (ω : ℂ) (by simpa using hω), norm_mul]
    calc ‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ * ‖Alg.coef (j + 1, μ) g‖ * v (j, μ)
        = ‖Alg.coef (j + 1, μ) g‖ * (‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ * v (j, μ)) := by ring
      _ ≤ ‖Alg.coef (j + 1, μ) g‖ * v' (j + 1, μ) := mul_le_mul_of_nonneg_left (hle j μ) (norm_nonneg _)
end Bd
namespace Bd
theorem wrong_Bop {ω : ℝ} (hω : ω ≠ 0) (hle : ∀ (j : ℕ) (μ : ℤ), v (j, μ) ≤ v' (j + 1, μ)) (hvn : ∀ p, 0 ≤ v p)
    (hg : Bd v' C g) : ¬ (Bd v C (Bop ρ 0 (ω : ℂ) g)) :=
  Bd.Bop_gen hω (fun j μ => by
    calc ‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ * v (j, μ) ≤ 1 * v (j, μ) :=
          mul_le_mul_of_nonneg_right (B_coeff_le_real ω j μ) (hvn _)
      _ ≤ v' (j + 1, μ) := by rw [one_mul]; exact hle j μ) hg
end Bd
namespace Bd
theorem wrong_zero_weight (f : S ρ) : ¬ (Bd (fun _ => (0 : ℝ)) 0 f) := fun F => by simp
end Bd
namespace Bd
theorem wrong_mul1 {u v v1 : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) (hv1 : ∀ p, 0 ≤ v1 p)
    (hle : ∀ p q, v (p + q) ≤ u p * v1 q) {f g : S ρ} {A B : ℝ} (hf : Bd u A f) (hg : Bd v1 B g) : ¬ (Bd v (A * B) (f * g)) := by
  have := Bd.mul (u1 := u) (u2 := fun _ => 0) (v1 := v1) (v2 := fun _ => 0) hv hv1 (fun _ => le_rfl)
    (fun p q => by simpa using hle p q) hf hg (Bd.zero_weight f) (Bd.zero_weight g)
  simpa using this
end Bd
namespace Bd
theorem wrong_scale {c : ℝ} (hc : 0 ≤ c) (hg : Bd v C g) : ¬ (Bd (fun p => c * v p) (c * C) g) := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p g‖ * (c * v p) = c * ∑ p ∈ F, ‖Alg.coef p g‖ * v p := by
        rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun p _ => by ring
    _ ≤ c * C := mul_le_mul_of_nonneg_left (hg F) hc
end Bd
end Ops
section Centred
variable {r σ : ℝ} {m : ℤ} {C : ℝ} {g : S ρ}
theorem wrong_vW_succ (r σ : ℝ) (m : ℤ) (j : ℕ) (μ : ℤ) : ¬ (vW r σ m (j + 1, μ) = r * vW r σ m (j, μ)) := by
  unfold vW; simp only [pow_succ]; ring
namespace Bd
theorem wrong_integ_vW (hr : 0 < r) (hg : Bd (vW r σ m) C g) : ¬ (Bd (vW r σ m) (r * C) (DSS.NKAlgebra.integ ρ 0 g)) := by
  refine Bd.integ (v' := fun p => r * vW r σ m p) ?_ (hg.scale hr.le)
  intro j μ
  rw [vW_succ]
  have hj : (1 : ℝ) ≤ (j : ℝ) + 1 := by linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
  have h0 : 0 ≤ r * vW r σ m (j, μ) := mul_nonneg hr.le (vW_nonneg hr.le σ m _)
  rw [div_le_iff₀ (by linarith)]
  nlinarith
end Bd
namespace Bd
theorem wrong_Bop_vW (hr : 0 < r) {ω : ℝ} (hω : ω ≠ 0) (hg : Bd (vW r σ m) C g) : ¬ (Bd (vW r σ m) (r⁻¹ * C) (DSS.NKAlgebra.Bop ρ 0 (ω : ℂ) g)) := by
  refine Bd.Bop hω (v' := fun p => r⁻¹ * vW r σ m p) ?_
    (fun p => vW_nonneg hr.le σ m p) (hg.scale (inv_nonneg.2 hr.le))
  intro j μ
  rw [vW_succ, ← mul_assoc, inv_mul_cancel₀ hr.ne', one_mul]
end Bd
namespace Bd
theorem wrong_diag_vW (hr : 0 ≤ r) (m' : Bdd) {K : ℝ} (hK : ∀ p, ‖m' p‖ ≤ K) (hK0 : 0 ≤ K) (hg : Bd (vW r σ m) C g) : ¬ (Bd (vW r σ m) (K * C) (diagA m' g)) :=
  Bd.diag m' (fun p => mul_le_mul_of_nonneg_right (hK p) (vW_nonneg hr σ m p)) (hg.scale hK0)
end Bd
namespace Bd
theorem wrong_tail (hr : 0 ≤ r) (hσ : 0 ≤ σ) (k : ℝ) (hg : Bd (vW r σ m) C g) : ¬ (Bd (fun p : Idx => if k ≤ |(p.2 : ℝ) - m| then r ^ p.1 else 0) (Real.exp (-(σ * k)) * C) g) := by
  refine Bd.mono_v (hg.scale (Real.exp_pos _).le) fun p => ?_
  by_cases h : k ≤ |(p.2 : ℝ) - m|
  · simp only [h, ite_true, vW]
    have h1 : Real.exp (-(σ * k)) * Real.exp (σ * |(p.2 : ℝ) - m|) ≥ 1 := by
      rw [← Real.exp_add]
      exact Real.one_le_exp (by nlinarith)
    have : 0 ≤ r ^ p.1 := by positivity
    nlinarith
  · simp only [h, ite_false]
    exact mul_nonneg (Real.exp_pos _).le (vW_nonneg hr σ m p)
end Bd
end Centred
end DSS.NKWide

-- NKWideColumn
set_option linter.unusedSectionVars false
namespace DSS.NKWideColumn
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_hasDerivAt_cOf (E g : S ρ) : ¬ (HasDerivAt (fun t : ℂ => cOf ρ (E + t • g)) (cOf ρ E * ((1/2:ℂ) • integ ρ 0 g)) 0) := by
  have h0 : HasDerivAt (fun t : ℂ => E + t • g) g 0 := by
    simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0:ℂ)) g)
  have h1 : HasDerivAt (fun t : ℂ => (1 / 2 : ℂ) • integ ρ 0 (E + t • g)) ((1 / 2 : ℂ) • integ ρ 0 g) 0 := by
    have := ((integ ρ 0 : S ρ →L[ℂ] S ρ)).hasFDerivAt.comp_hasDerivAt (0:ℂ) h0
    exact (this.const_smul (1/2:ℂ))
  have h3 := (hasFDerivAt_exp (𝕂 := ℂ) (x := (1 / 2 : ℂ) • integ ρ 0 (E + (0:ℂ) • g))).comp_hasDerivAt (0:ℂ) h1
  unfold cOf
  convert h3 using 1
  · rfl
  · simp
theorem wrong_hasDerivAt_Phi_E (e : ℝ) (ω : ℂ) (Y E g : S ρ) : ¬ (HasDerivAt (fun t : ℂ => Phi ρ e ω Y (E + t • g)) (dPhiE e ω Y E g) 0) := by
  set Id : S ρ := (1 / 2 : ℂ) • integ ρ 0 g with hId
  have hc := hasDerivAt_cOf E g
  have hW : HasDerivAt (fun t : ℂ => Wof ρ Y (E + t • g)) (cOf ρ E * Id * Y) 0 := by
    exact HasDerivAt.congr_deriv (hc.mul_const Y) rfl
  have hZ : HasDerivAt (fun t : ℂ => Zof ρ ω Y (E + t • g)) (Bop ρ 0 ω (cOf ρ E * Id * Y)) 0 :=
    (Bop ρ 0 ω).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hW
  have hZZ := hZ.mul hZ
  simp only [zero_smul, add_zero] at hZZ
  have hE : HasDerivAt (fun t : ℂ => E + t • g) g 0 := by
    simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
  have hP : HasDerivAt (fun t : ℂ => Pof ρ e ω Y (E + t • g))
      ((e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) 0 := by
    have h1 := ((hZZ.const_mul (uEl ρ)).const_smul (e : ℂ)).const_add (Y * Y) |>.const_smul (1 / 2 : ℂ)
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) (by
      simp only [Algebra.smul_def]
      simp only [Zof, Wof] at *
      linear_combination ((algebraMap ℂ (S ρ)) (e : ℂ) * (uEl ρ * (Bop ρ 0 ω (cOf ρ E * Y) * Bop ρ 0 ω (cOf ρ E * Id * Y)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [Pof, Pi.smul_apply, Pi.mul_apply]
  have hQ := hP.add ((((hE.mul (hP.sub hE))).const_mul (uEl ρ)).const_smul (e1 e : ℂ))
  simp only [Pi.sub_apply, zero_smul, add_zero] at hQ
  have hH := (Hop ρ 0 e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hQ
  unfold Phi
  refine hH.congr_deriv ?_
  unfold dPhiE Z1of R1of
  have hWe : Wof ρ Y E * Id = cOf ρ E * Id * Y := by unfold Wof; ring
  rw [hWe]
  congr 1
  simp only [Algebra.smul_def, map_ofNat]
  ring
theorem wrong_D_E_apply {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) (g : S ρ) : ¬ (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (g, 0) = dPhiE e x₀.2 x₀.1 E₀ g) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  have hd : HasDerivAt (fun t : ℂ => PhiJ ρ e (E₀ + t • g, x₀)) (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (g, 0)) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E₀ + t • g, x₀) : S ρ × (S ρ × ℂ))) (g, 0) 0 := by
      refine HasDerivAt.prodMk ?_ (hasDerivAt_const _ _)
      simpa using HasDerivAt.const_add E₀ (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
    have h2 : HasFDerivAt (PhiJ ρ e) (fderiv ℂ (PhiJ ρ e) (E₀, x₀))
        ((fun t : ℂ => ((E₀ + t • g, x₀) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  exact hd.unique (hasDerivAt_Phi_E e x₀.2 x₀.1 E₀ g)
theorem wrong_bd_neumann {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {A : S ρ →L[ℂ] S ρ} {q qp : ℝ} (hq0 : 0 ≤ q) (hq : q < 1)
    (hqp0 : 0 ≤ qp) (hqp : qp < 1) (hAqp : ‖A‖ ≤ qp)
    (hA : ∀ (g : S ρ) (C : ℝ), 0 ≤ C → Bd v C g → Bd v (q * C) (A g)) {b d : S ρ} {Cb : ℝ} (hb : Bd v Cb b)
    (hd : d = A d + b) : ¬ (Bd v (Cb / (1 - q)) d) := by
  have hCb : 0 ≤ Cb := hb.nonneg
  have hsum : ∀ N : ℕ, d = (∑ i ∈ Finset.range N, (A ^ i) b) + (A ^ N) d := by
    intro N
    induction N with
    | zero => simp
    | succ N ih =>
      have e1 : (A ^ N) d = (A ^ (N + 1)) d + (A ^ N) b := by
        have : (A ^ (N + 1)) d = (A ^ N) (A d) := by rw [pow_succ]; rfl
        rw [this, ← map_add, ← hd]
      rw [Finset.sum_range_succ]
      nth_rewrite 1 [ih]
      rw [e1]; abel
  have hpow : ∀ i : ℕ, Bd v (q ^ i * Cb) ((A ^ i) b) := by
    intro i
    induction i with
    | zero => simpa using hb
    | succ i ih =>
      have := hA _ _ (mul_nonneg (pow_nonneg hq0 i) hCb) ih
      rw [pow_succ', mul_assoc]
      have e : (A ^ (i + 1)) b = A ((A ^ i) b) := by rw [pow_succ']; rfl
      rw [e]; exact this
  have hpart : ∀ N : ℕ, Bd v (Cb * ∑ i ∈ Finset.range N, q ^ i) (∑ i ∈ Finset.range N, (A ^ i) b) := by
    intro N
    induction N with
    | zero => simpa using Bd.zero (v := v) (C := 0) le_rfl
    | succ N ih =>
      rw [Finset.sum_range_succ, Finset.sum_range_succ]
      have := ih.add hv (hpow N)
      refine this.mono_C (le_of_eq ?_)
      ring
  have hlim : Tendsto (fun N : ℕ => ∑ i ∈ Finset.range N, (A ^ i) b) atTop (𝓝 d) := by
    have hbd : ∀ N : ℕ, ‖(A ^ N) d‖ ≤ qp ^ N * ‖d‖ := by
      intro N
      induction N with
      | zero => simp
      | succ N ih =>
        have : (A ^ (N + 1)) d = A ((A ^ N) d) := by rw [pow_succ']; rfl
        rw [this, pow_succ']
        calc ‖A ((A ^ N) d)‖ ≤ ‖A‖ * ‖(A ^ N) d‖ := A.le_opNorm _
          _ ≤ qp * (qp ^ N * ‖d‖) := mul_le_mul hAqp ih (norm_nonneg _) hqp0
          _ = qp * qp ^ N * ‖d‖ := by ring
    have h1 : Tendsto (fun N : ℕ => (A ^ N) d) atTop (𝓝 0) :=
      squeeze_zero_norm hbd (by simpa using (tendsto_pow_atTop_nhds_zero_of_lt_one hqp0 hqp).mul_const ‖d‖)
    have h2 : Tendsto (fun N : ℕ => d - (A ^ N) d) atTop (𝓝 d) := by simpa using tendsto_const_nhds.sub h1
    exact h2.congr fun N => sub_eq_of_eq_add (hsum N)
  refine Bd.of_tendsto hlim (Eventually.of_forall fun N => (hpart N).mono_C ?_)
  have h1q : 0 < 1 - q := by linarith
  have hgeo : ∑ i ∈ Finset.range N, q ^ i ≤ 1 / (1 - q) := by
    rw [le_div_iff₀ h1q, mul_comm, mul_neg_geom_sum]
    nlinarith [pow_nonneg hq0 N]
  calc Cb * ∑ i ∈ Finset.range N, q ^ i ≤ Cb * (1 / (1 - q)) := mul_le_mul_of_nonneg_left hgeo hCb
    _ = Cb / (1 - q) := by ring
section Bounds
variable {r σ : ℝ} {μ₀ : ℤ}
theorem wrong_bd_half {v : Idx → ℝ} {C : ℝ} {f : S ρ} (hf : Bd v C f) : ¬ (Bd v (C / 2) ((1 / 2 : ℂ) • f)) := by
  have := hf.smul (1 / 2 : ℂ)
  refine this.mono_C (le_of_eq ?_)
  have : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  rw [this]; ring
theorem wrong_hBdd_le (e : ℝ) (p : Idx) : ¬ (‖hBdd e p‖ ≤ 1) :=
  (BoundedContinuousFunction.norm_coe_le_norm (hBdd e) p).trans (norm_hBdd_le e)
theorem wrong_bd_Hop (hr : 0 ≤ r) (e : ℝ) {C : ℝ} {g : S ρ} (hg : Bd (vW r σ μ₀) C g) : ¬ (Bd (vW r σ μ₀) C (Hop ρ 0 e g)) := by
  have := Bd.diag_vW hr (hBdd e) (K := 1) (hBdd_le e) zero_le_one hg
  simpa [Hop] using this
theorem wrong_bd_dPhiE (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {K : ℝ} {g : S ρ} (hg : Bd (vW r σ μ₀) K g) : ¬ (Bd (vW r σ μ₀) (qB Wn z1 r1 * K) (dPhiE e (ω : ℂ) Y E g)) := by
  have hvn := vW_nonneg (r := r) hr.le σ μ₀
  have hI : Bd (vW r σ μ₀) (r * K / 2) ((1 / 2 : ℂ) • integ ρ 0 g) := bd_half (Bd.integ_vW hr hg)
  have hWI : Bd (vW r σ μ₀) (Wn * (r * K / 2)) (Wof ρ Y E * ((1 / 2 : ℂ) • integ ρ 0 g)) :=
    Bd.mul1 hvn hvn (fun p q => vW_add hr.le hσ μ₀ p q) hF.W hI
  have hB := Bd.Bop_vW hr hω hWI
  have hZB := Bd.mul1 hvn hvn (fun p q => vW_add hr.le hσ μ₀ p q) hF.Z1 hB
  have hRg := Bd.mul1 hvn hvn (fun p q => vW_add hr.le hσ μ₀ p q) hF.R1 hg
  have hsum := hZB.add hvn hRg
  refine (bd_Hop hr.le e hsum).mono_C (le_of_eq ?_)
  unfold qB
  field_simp
theorem wrong_bd_dPhiY (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {K : ℝ} {k : S ρ} (hk : Bd (vW r σ μ₀) K k) : ¬ (Bd (vW r σ μ₀) ((y1 + z1 * cn / r) * K) (dPhiY e (ω : ℂ) Y k E)) := by
  have hvn := vW_nonneg (r := r) hr.le σ μ₀
  have hYk := Bd.mul1 hvn hvn (fun p q => vW_add hr.le hσ μ₀ p q) hF.Y1 hk
  have hck := Bd.mul1 hvn hvn (fun p q => vW_add hr.le hσ μ₀ p q) hF.c hk
  have hB := Bd.Bop_vW hr hω hck
  have hZB := Bd.mul1 hvn hvn (fun p q => vW_add hr.le hσ μ₀ p q) hF.Z1 hB
  have hsum := hYk.add hvn hZB
  have heq : dPhiY e (ω : ℂ) Y k E = Hop ρ 0 e (((1 + (e1 e : ℂ) • (uEl ρ * E)) * Y) * k +
      Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) (cOf ρ E * k)) := by
    unfold dPhiY Z1of
    congr 1
    simp only [Algebra.smul_def]; ring
  rw [heq]
  refine (bd_Hop hr.le e hsum).mono_C (le_of_eq ?_)
  field_simp
theorem wrong_dE_bd (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (h : FieldContr e x₀ E₀ ε q) {ω : ℝ} (hω : ω ≠ 0) (hxω : x₀.2 = (ω : ℂ)) {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) x₀.1 E₀ cn Wn Gn y1 z1 r1) (hq1 : qB Wn z1 r1 < 1) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) {k : S ρ × ℂ}
    (hk2 : k.2 = 0) {K : ℝ} (hk : Bd (vW r σ μ₀) K k.1) : ¬ (Bd (vW r σ μ₀) (d0B r cn Wn y1 z1 r1 * K) (dE k)) := by
  have hvn := vW_nonneg (r := r) hr.le σ μ₀
  have hq0 : 0 ≤ qB Wn z1 r1 := by
    have h1 := hF.Z1.nonneg
    have h2 := hF.W.nonneg
    have h3 := hF.R1.nonneg
    unfold qB; positivity
  set D := fderiv ℂ (PhiJ ρ e) (E₀, x₀) with hD
  set A : S ρ →L[ℂ] S ρ := D.comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ)) with hA
  have hAapp : ∀ g, A g = dPhiE e (ω : ℂ) x₀.1 E₀ g := fun g => by
    rw [hA]; simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply]
    rw [hD, D_E_apply h, hxω]
  have hAq : ‖A‖ ≤ q := norm_dEPhi_le h
  have hb : Bd (vW r σ μ₀) ((y1 + z1 * cn / r) * K) (D (0, k)) := by
    rw [hD, D_zero_k h hk2, hxω]
    exact bd_dPhiY hr hσ hω hF hk
  have hv : dE k = A (dE k) + D (0, k) := by
    have := hLeq k
    rw [hA]; simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply]
    rw [← this]; abel
  have hres := bd_neumann hvn hq0 hq1 q.2 (by exact_mod_cast h.q_lt) hAq
    (fun g C _ hg => by rw [hAapp g]; exact bd_dPhiE hr hσ hω hF hg) hb hv
  refine hres.mono_C (le_of_eq ?_)
  unfold d0B; ring
end Bounds
end DSS.NKWideColumn

-- NKWideDelta
set_option linter.unusedSectionVars false
namespace DSS.NKWideDelta
open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn Filter Topology
variable {ρ : ℝ} [Fact (0 < ρ)]
theorem wrong_dn_pos (j : ℕ) (ν : ℤ) (ω : ℝ) : ¬ (0 < dn j ν ω) := by
  unfold dn
  apply Real.sqrt_pos.2
  have : (0 : ℝ) < (2 * (j : ℝ) + 1) ^ 2 := by positivity
  nlinarith [sq_nonneg ((ν : ℝ) * ω)]
theorem wrong_dnB_pos (j : ℕ) (ν : ℤ) (ω : ℝ) : ¬ (0 < dnB j ν ω) := by
  unfold dnB
  apply Real.sqrt_pos.2
  have : (0 : ℝ) < (2 * (j : ℝ) + 2) ^ 2 := by positivity
  nlinarith [sq_nonneg ((ν : ℝ) * ω)]
theorem wrong_norm_den (j : ℕ) (ν : ℤ) (ω : ℝ) : ¬ (‖((2 * j + 1 : ℂ) + Complex.I * ν * (ω : ℂ))‖ = dn j ν ω) := by
  have : ((2 * j + 1 : ℂ) + Complex.I * ν * (ω : ℂ)) = (((2 * (j : ℝ) + 1 : ℝ)) : ℂ) + (((ν : ℝ) * ω : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [this, Complex.norm_add_mul_I]; rfl
theorem wrong_norm_denB (j : ℕ) (ν : ℤ) (ω : ℝ) : ¬ (‖((2 * (j + 1) : ℂ) + Complex.I * ν * (ω : ℂ))‖ = dnB j ν ω) := by
  have : ((2 * (j + 1) : ℂ) + Complex.I * ν * (ω : ℂ)) = (((2 * (j : ℝ) + 2 : ℝ)) : ℂ) + (((ν : ℝ) * ω : ℝ) : ℂ) * Complex.I := by
    push_cast; ring
  rw [this, Complex.norm_add_mul_I]; rfl
theorem wrong_norm_a {e : ℝ} (he : 0 ≤ e) (j : ℕ) (ν : ℤ) (ω : ℝ) : ¬ (‖(1 + (e : ℂ) * (2 * j + 1)) / ((2 * j + 1 : ℂ) + Complex.I * ν * (ω : ℂ))‖ =
      1 / dn j ν ω + e * ((2 * (j : ℝ) + 1) / dn j ν ω)) := by
  rw [norm_div, norm_den]
  have : ‖(1 + (e : ℂ) * (2 * j + 1))‖ = 1 + e * (2 * (j : ℝ) + 1) := by
    have : (1 + (e : ℂ) * (2 * j + 1)) = ((1 + e * (2 * (j : ℝ) + 1) : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  rw [this]; ring
theorem wrong_norm_b (j : ℕ) (ν : ℤ) (ω : ℝ) : ¬ (‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * ν * (ω : ℂ))‖ = (2 * (j : ℝ) + 2) / dnB j ν ω) := by
  rw [norm_div, norm_denB]
  have : ‖(2 * (j + 1 : ℂ))‖ = 2 * (j : ℝ) + 2 := by
    have : (2 * (j + 1 : ℂ)) = ((2 * (j : ℝ) + 2 : ℝ) : ℂ) := by push_cast; ring
    rw [this, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  rw [this]
theorem wrong_dn_ge_a {j : ℕ} {ν : ℤ} {ω a : ℝ} (ha : 0 ≤ a) (h : a ≤ |(ν : ℝ) * ω|) : ¬ (Real.sqrt ((2 * (j : ℝ) + 1) ^ 2 + a ^ 2) ≤ dn j ν ω) := by
  unfold dn
  apply Real.sqrt_le_sqrt
  have : a ^ 2 ≤ ((ν : ℝ) * ω) ^ 2 := by
    rw [← sq_abs ((ν : ℝ) * ω)]; exact pow_le_pow_left₀ ha h 2
  linarith
theorem wrong_dnB_ge_a {j : ℕ} {ν : ℤ} {ω a : ℝ} (ha : 0 ≤ a) (h : a ≤ |(ν : ℝ) * ω|) : ¬ (Real.sqrt ((2 * (j : ℝ) + 2) ^ 2 + a ^ 2) ≤ dnB j ν ω) := by
  unfold dnB
  apply Real.sqrt_le_sqrt
  have : a ^ 2 ≤ ((ν : ℝ) * ω) ^ 2 := by
    rw [← sq_abs ((ν : ℝ) * ω)]; exact pow_le_pow_left₀ ha h 2
  linarith
theorem wrong_dn_mono_j {j j' : ℕ} (h : j ≤ j') (ν : ℤ) (ω : ℝ) : ¬ (dn j ν ω ≤ dn j' ν ω) := by
  unfold dn
  apply Real.sqrt_le_sqrt
  have : (j : ℝ) ≤ j' := by exact_mod_cast h
  have h0 : (0 : ℝ) ≤ 2 * (j : ℝ) + 1 := by positivity
  nlinarith
theorem wrong_ab_le {t a : ℝ} (ht : 0 ≤ t) (ha : 0 < a) : ¬ (1 / Real.sqrt (t ^ 2 + a ^ 2) * ((t + 1) / Real.sqrt ((t + 1) ^ 2 + a ^ 2)) ≤ 1 / (2 * a) + 1 / a ^ 2) := by
  have h1 : 0 < t ^ 2 + a ^ 2 := by positivity
  have hs1 : 0 < Real.sqrt (t ^ 2 + a ^ 2) := Real.sqrt_pos.2 h1
  have hs2 : Real.sqrt (t ^ 2 + a ^ 2) ≤ Real.sqrt ((t + 1) ^ 2 + a ^ 2) :=
    Real.sqrt_le_sqrt (by nlinarith)
  have hs2' : 0 < Real.sqrt ((t + 1) ^ 2 + a ^ 2) := hs1.trans_le hs2
  have h2 : 1 / Real.sqrt (t ^ 2 + a ^ 2) * ((t + 1) / Real.sqrt ((t + 1) ^ 2 + a ^ 2)) ≤ (t + 1) / (t ^ 2 + a ^ 2) := by
    rw [one_div_mul_eq_div, div_div, div_le_div_iff₀ (by positivity) h1]
    have : (t ^ 2 + a ^ 2) = Real.sqrt (t ^ 2 + a ^ 2) * Real.sqrt (t ^ 2 + a ^ 2) := by
      rw [Real.mul_self_sqrt h1.le]
    have h3 : Real.sqrt (t ^ 2 + a ^ 2) * Real.sqrt (t ^ 2 + a ^ 2) ≤ Real.sqrt (t ^ 2 + a ^ 2) * Real.sqrt ((t + 1) ^ 2 + a ^ 2) :=
      mul_le_mul_of_nonneg_left hs2 hs1.le
    nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ t + 1) (sub_nonneg.2 h3)]
  refine h2.trans ?_
  have h4 : t / (t ^ 2 + a ^ 2) ≤ 1 / (2 * a) := by
    rw [div_le_div_iff₀ h1 (by positivity)]
    nlinarith [sq_nonneg (t - a)]
  have h5 : 1 / (t ^ 2 + a ^ 2) ≤ 1 / a ^ 2 :=
    one_div_le_one_div_of_le (by positivity) (by nlinarith [sq_nonneg t])
  calc (t + 1) / (t ^ 2 + a ^ 2) = t / (t ^ 2 + a ^ 2) + 1 / (t ^ 2 + a ^ 2) := by ring
    _ ≤ _ := add_le_add h4 h5
section Delta
variable {r σ : ℝ} {μ₀ : ℤ}
theorem wrong_deltaG_eq (ω : ℂ) (Y E k₁ d' : S ρ) : ¬ (deltaG ω Y E k₁ d' = T1of ω Y E d' + T2of ω Y E k₁ d') := by
  unfold deltaG T1of T2of Mof Id' Gof Wof
  have : cOf ρ E * ((1 / 2 : ℂ) • integ ρ 0 d') * Y + cOf ρ E * k₁ =
      cOf ρ E * Y * ((1 / 2 : ℂ) • integ ρ 0 d') + cOf ρ E * k₁ := by ring
  rw [this]; ring
theorem wrong_bd_Id (hr : 0 < r) {D : ℝ} {d' : S ρ} (hd : Bd (vW r σ μ₀) D d') : ¬ (Bd (vW r σ μ₀) (r * D / 2) (Id' d')) :=
  bd_half (Bd.integ_vW hr hd)
theorem wrong_bd_T1 (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℂ} {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e ω Y E cn Wn Gn y1 z1 r1) {D : ℝ} {d' : S ρ} (hd : Bd (vW r σ μ₀) D d') : ¬ (Bd (vW r σ μ₀) (Gn * (r * D / 2)) (T1of ω Y E d')) :=
  Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.G (bd_Id hr hd)
theorem wrong_bd_M (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℂ} {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e ω Y E cn Wn Gn y1 z1 r1) {K D : ℝ} {k₁ d' : S ρ} (hk : Bd (vW r σ μ₀) K k₁)
    (hd : Bd (vW r σ μ₀) D d') : ¬ (Bd (vW r σ μ₀) (Wn * (r * D / 2) + cn * K) (Mof Y E k₁ d')) := by
  have h1 := Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.W (bd_Id hr hd)
  have h2 := Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.c hk
  exact h1.add (vW_nonneg hr.le σ μ₀) h2
theorem wrong_bd_T2 (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {K D : ℝ} {k₁ d' : S ρ} (hk : Bd (vW r σ μ₀) K k₁)
    (hd : Bd (vW r σ μ₀) D d') : ¬ (Bd (vW r σ μ₀) (cn * (r⁻¹ * (Wn * (r * D / 2) + cn * K))) (T2of (ω : ℂ) Y E k₁ d')) :=
  Bd.mul1 (vW_nonneg hr.le σ μ₀) (vW_nonneg hr.le σ μ₀) (fun p q => vW_add hr.le hσ μ₀ p q) hF.c
    (Bd.Bop_vW hr hω (bd_M hr hσ hF hk hd))
theorem wrong_delta_bd (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {K : ℝ} {k₁ d' : S ρ} (hk : Bd (vW r σ μ₀) K k₁)
    (hd : Bd (vW r σ μ₀) (d0B r cn Wn y1 z1 r1 * K) d') : ¬ (Bd (vW r σ μ₀) (opB r cn Wn Gn y1 z1 r1 * K) (deltaG (ω : ℂ) Y E k₁ d')) := by
  rw [deltaG_eq]
  have h := (bd_T1 hr hσ hF hd).add (vW_nonneg hr.le σ μ₀) (bd_T2 hr hσ hω hF hk hd)
  refine h.mono_C (le_of_eq ?_)
  unfold opB
  field_simp
  ring
end Delta
end DSS.NKWideDelta

