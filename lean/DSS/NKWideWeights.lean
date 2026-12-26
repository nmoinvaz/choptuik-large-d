import DSS.NKColumns

/-!
# Exponential weights on the algebra of the note (proof/A_all.md §3 "High harmonics", §7 "τ"; nk_point.py:337-355; row 82; #1329)

The columns at high harmonics (`wide`) and the change `τ` of the columns use the norms `Σ |f_{j,μ}| ρ^j e^{σ|μ|}` (`σ ≥ 0`) and
`Σ |f_{j,μ}| (ρx)^j` (`x > 1`). Lean's `S ρ` has the weights `ρ^j (1+|μ|)^k` only. Here the second norm is not a second
space: one space `S ρ` carries a family of functionals, and the facts of `NKWeighted`, `NKMap` are transported to it.

* `Bd v C g`: every finite partial sum of `|g_p| v(p)` is at most `C` (so the sum `Σ_p |g_p| v(p)` is at most `C`).
  With `v(j, μ) = ρ^j` it is `‖g‖ ≤ C` (`bd_wt_iff`).
* `uW r σ` is `(j, μ) ↦ r^j e^{σ|μ|}`, an algebra weight: `uW_add` is its submultiplicativity. `vW r σ m` is the same
  weight centred at the harmonic `m`: `(j, μ) ↦ r^j e^{σ|μ−m|}`. With `r = ρ x` it is the second norm.
* **`Bd.mul`: the product of `f` and `g` is bounded in `v` by the product of the bounds in `u` and `v′`** whenever
  `v(p+q) ≤ u(p) v′(q)` (two terms allowed). With `v = u = uW` this is `‖fg‖ ≤ ‖f‖‖g‖` for the new norm;
  with `u = uW`, `v = v′ = vW m` it is `‖fg‖_m ≤ ‖f‖_0 ‖g‖_m`: the centred norm of a product.
* `Bd.diag`, `Bd.integ`, `Bd.Bop`: the diagonal multipliers (`A`, `H`), `∫` and `B` act in `Bd` with the bounds of `σ = 0`
  (`ρ` replaced by `r`): `‖∫‖ ≤ r`, `‖B‖ ≤ 1/r`, `|A|, |H| ≤ 1`.
* `Bd.tail`: a function with `Bd (vW r σ m) C g` has at most `C e^{-σk}` of its plain mass `Σ |g_p| r^j` at harmonics with
  `|μ − m| ≥ k` (`tail_le`).

No hypothesis stands for anything outside Lean here. The `Bd` bounds are not derived from the field equations here: that is
`NKWideColumn.lean`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWide

open DSS.NKAlgebra Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **Partial sums bounded**: `Σ_{p ∈ F} |g_p| v(p) ≤ C` for every finite set `F`. -/
def Bd (v : Idx → ℝ) (C : ℝ) (g : S ρ) : Prop := ∀ F : Finset Idx, ∑ p ∈ F, ‖Alg.coef p g‖ * v p ≤ C

section Basic

variable {v v' : Idx → ℝ} {C C' : ℝ} {f g : S ρ}

theorem Bd.mono_C (h : Bd v C g) (hC : C ≤ C') : Bd v C' g := fun F => (h F).trans hC

theorem Bd.mono_v (h : Bd v' C g) (hv : ∀ p, v p ≤ v' p) : Bd v C g := fun F =>
  (Finset.sum_le_sum fun p _ => mul_le_mul_of_nonneg_left (hv p) (norm_nonneg _)).trans (h F)

theorem Bd.nonneg (h : Bd v C g) : 0 ≤ C := by
  simpa using h ∅

theorem Bd.zero (hC : 0 ≤ C) : Bd v C (0 : S ρ) := fun F => by simpa using hC

theorem Bd.add (hv : ∀ p, 0 ≤ v p) (hf : Bd v C f) (hg : Bd v C' g) : Bd v (C + C') (f + g) := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p (f + g)‖ * v p ≤ ∑ p ∈ F, (‖Alg.coef p f‖ * v p + ‖Alg.coef p g‖ * v p) := by
        refine Finset.sum_le_sum fun p _ => ?_
        rw [map_add, ← add_mul]
        exact mul_le_mul_of_nonneg_right (norm_add_le _ _) (hv p)
    _ = ∑ p ∈ F, ‖Alg.coef p f‖ * v p + ∑ p ∈ F, ‖Alg.coef p g‖ * v p := Finset.sum_add_distrib
    _ ≤ C + C' := add_le_add (hf F) (hg F)

theorem Bd.neg (hf : Bd v C f) : Bd v C (-f) := fun F => by simpa using hf F

theorem Bd.sub (hv : ∀ p, 0 ≤ v p) (hf : Bd v C f) (hg : Bd v C' g) : Bd v (C + C') (f - g) := by
  rw [sub_eq_add_neg]; exact hf.add hv hg.neg

theorem Bd.smul (a : ℂ) (hf : Bd v C f) : Bd v (‖a‖ * C) (a • f) := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p (a • f)‖ * v p = ‖a‖ * ∑ p ∈ F, ‖Alg.coef p f‖ * v p := by
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [map_smul, smul_eq_mul, norm_mul]; ring
    _ ≤ ‖a‖ * C := mul_le_mul_of_nonneg_left (hf F) (norm_nonneg _)

/-- `Bd` is closed under limits in `S ρ`. -/
theorem Bd.of_tendsto {ι : Type*} {l : Filter ι} [l.NeBot] {h : ι → S ρ} (hh : Tendsto h l (𝓝 g))
    (hb : ∀ᶠ i in l, Bd v C (h i)) : Bd v C g := fun F => by
  have ht : Tendsto (fun i => ∑ p ∈ F, ‖Alg.coef p (h i)‖ * v p) l (𝓝 (∑ p ∈ F, ‖Alg.coef p g‖ * v p)) := by
    refine tendsto_finsetSum _ fun p _ => ?_
    exact (((Alg.coef p).continuous.tendsto g).comp hh).norm.mul_const _
  exact le_of_tendsto ht (hb.mono fun i hi => hi F)

/-- The new weighted sum with the weight of the note is the norm. -/
theorem bd_wt_iff {C : ℝ} {g : S ρ} : Bd (fun p : Idx => ρ ^ p.1) C g ↔ ‖g‖ ≤ C := by
  have hw : (fun p : Idx => ρ ^ p.1) = wt ρ 0 := by funext p; simp [wt_apply]
  rw [hw]
  constructor
  · intro h
    rw [Alg.norm_eq_tsum]
    exact Real.tsum_le_of_sum_le (fun p => mul_nonneg (norm_nonneg _) (Weight.pos (w := wt ρ 0) p).le) h
  · intro h F
    exact (Alg.sum_le_norm g F).trans h

/-- Comparing two weights coefficient by coefficient. -/
theorem Bd.of_le {h : S ρ} (hle : ∀ p, ‖Alg.coef p h‖ * v p ≤ ‖Alg.coef p g‖ * v' p) (hg : Bd v' C g) : Bd v C h :=
  fun F => (Finset.sum_le_sum fun p _ => hle p).trans (hg F)

/-- Bounds in two weights add to a bound in the sum of the weights. -/
theorem Bd.add_w {C' : ℝ} (hg : Bd v C g) (hg' : Bd v' C' g) : Bd (fun p => v p + v' p) (C + C') g := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p g‖ * (v p + v' p) = ∑ p ∈ F, ‖Alg.coef p g‖ * v p + ∑ p ∈ F, ‖Alg.coef p g‖ * v' p := by
        rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun p _ => by ring
    _ ≤ C + C' := add_le_add (hg F) (hg' F)

/-- Bounds in the weights `w m` (`m ∈ s`) add to a bound in their sum. -/
theorem Bd.sum_w {ι : Type*} (s : Finset ι) {w : ι → Idx → ℝ} {c : ι → ℝ} (hg : ∀ m ∈ s, Bd (w m) (c m) g) :
    Bd (fun p => ∑ m ∈ s, w m p) (∑ m ∈ s, c m) g := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p g‖ * ∑ m ∈ s, w m p = ∑ m ∈ s, ∑ p ∈ F, ‖Alg.coef p g‖ * w m p := by
        simp only [Finset.mul_sum]; exact Finset.sum_comm
    _ ≤ ∑ m ∈ s, c m := Finset.sum_le_sum fun m hm => hg m hm F

end Basic

section Weights

/-- The algebra weight `(j, μ) ↦ r^j e^{σ|μ|}`. -/
noncomputable def uW (r σ : ℝ) : Idx → ℝ := fun p => r ^ p.1 * Real.exp (σ * |(p.2 : ℝ)|)

/-- The same weight centred at the harmonic `m`: `(j, μ) ↦ r^j e^{σ|μ−m|}`. -/
noncomputable def vW (r σ : ℝ) (m : ℤ) : Idx → ℝ := fun p => r ^ p.1 * Real.exp (σ * |(p.2 : ℝ) - m|)

theorem uW_nonneg {r : ℝ} (hr : 0 ≤ r) (σ : ℝ) (p : Idx) : 0 ≤ uW r σ p := by unfold uW; positivity

theorem vW_nonneg {r : ℝ} (hr : 0 ≤ r) (σ : ℝ) (m : ℤ) (p : Idx) : 0 ≤ vW r σ m p := by unfold vW; positivity

theorem uW_eq_vW (r σ : ℝ) : uW r σ = vW r σ 0 := by funext p; simp [uW, vW]

/-- **The centred weight of a product**: `v_m(p+q) ≤ u(p) v_m(q)`. -/
theorem vW_add {r : ℝ} (hr : 0 ≤ r) {σ : ℝ} (hσ : 0 ≤ σ) (m : ℤ) (p q : Idx) :
    vW r σ m (p + q) ≤ uW r σ p * vW r σ m q := by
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

/-- **`uW` is a weight** (submultiplicative): the algebra property of the norm `Σ |f_{jμ}| ρ^j e^{σ|μ|}`. -/
theorem uW_add {r : ℝ} (hr : 0 ≤ r) {σ : ℝ} (hσ : 0 ≤ σ) (p q : Idx) : uW r σ (p + q) ≤ uW r σ p * uW r σ q := by
  have := vW_add hr hσ 0 p q
  simpa [uW_eq_vW] using this

end Weights

section Mul

variable {u1 u2 v v1 v2 : Idx → ℝ}

/-- The truncation of `f` to the finite set `F`. -/
noncomputable def trunc (F : Finset Idx) (f : S ρ) : S ρ :=
  ∑ p ∈ F, ((Fin1.single p (Alg.coef p f) : Fin1 (wt ρ 0)) : S ρ)

theorem tendsto_trunc (f : S ρ) : Tendsto (fun F : Finset Idx => trunc F f) atTop (𝓝 f) :=
  hasSum_single_coef f

theorem coef_trunc (F : Finset Idx) (f : S ρ) (r : Idx) :
    Alg.coef r (trunc F f) = if r ∈ F then Alg.coef r f else 0 := by
  classical
  unfold trunc
  rw [map_sum]
  simp only [Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  rw [Finset.sum_ite_eq']

theorem coef_trunc_mul (F G : Finset Idx) (f g : S ρ) (r : Idx) :
    Alg.coef r (trunc F f * trunc G g) =
      ∑ p ∈ F, ∑ q ∈ G, if p + q = r then Alg.coef p f * Alg.coef q g else 0 := by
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

theorem sum_conv_le (F G T : Finset Idx) (x y : Idx → ℂ) {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) :
    ∑ r ∈ T, ‖∑ p ∈ F, ∑ q ∈ G, (if p + q = r then x p * y q else 0)‖ * v r ≤
      ∑ p ∈ F, ∑ q ∈ G, ‖x p‖ * ‖y q‖ * v (p + q) := by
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

/-- **The product**: `v(p+q) ≤ u₁(p) v₁(q) + u₂(p) v₂(q)` gives `Bd v (A₁B₁ + A₂B₂) (fg)`. -/
theorem Bd.mul (hv : ∀ p, 0 ≤ v p) (hv1 : ∀ p, 0 ≤ v1 p)
    (hv2 : ∀ p, 0 ≤ v2 p) (hle : ∀ p q, v (p + q) ≤ u1 p * v1 q + u2 p * v2 q) {f g : S ρ} {A1 B1 A2 B2 : ℝ}
    (hf1 : Bd u1 A1 f) (hg1 : Bd v1 B1 g) (hf2 : Bd u2 A2 f) (hg2 : Bd v2 B2 g) :
    Bd v (A1 * B1 + A2 * B2) (f * g) := by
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

end Mul

section Ops

variable {v v' : Idx → ℝ} {C : ℝ} {g : S ρ}

/-- **A pull-back along an injection**: `|h_p| v(p) ≤ |g_{φ p}| v′(φ p)` on a set `s` where `φ` is injective, `h = 0` off `s`. -/
theorem Bd.of_inj {h g : S ρ} (φ : Idx → Idx) (s : Set Idx) (hinj : Set.InjOn φ s) (hz : ∀ p ∉ s, Alg.coef p h = 0)
    (hle : ∀ p ∈ s, ‖Alg.coef p h‖ * v p ≤ ‖Alg.coef (φ p) g‖ * v' (φ p))
    (hg : Bd v' C g) : Bd v C h := fun F => by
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

/-- **A diagonal multiplier** (`A`, `H`, the factors of `B`): `|m_p| v(p) ≤ v′(p)` transfers the bound. -/
theorem Bd.diag (m : Bdd) (hle : ∀ p, ‖m p‖ * v p ≤ v' p) (hg : Bd v' C g) :
    Bd v C (diagA m g) := fun F => by
  refine (Finset.sum_le_sum fun p _ => ?_).trans (hg F)
  rw [coef_diagA, norm_mul, mul_assoc]
  calc ‖m p‖ * (‖Alg.coef p g‖ * v p) = ‖Alg.coef p g‖ * (‖m p‖ * v p) := by ring
    _ ≤ ‖Alg.coef p g‖ * v' p := mul_le_mul_of_nonneg_left (hle p) (norm_nonneg _)

/-- **`∫`**: `v(j+1, μ)/(j+1) ≤ v′(j, μ)` transfers the bound (`‖∫‖ ≤ r` for `v = v′ = r^j …`). -/
theorem Bd.integ (hle : ∀ (j : ℕ) (μ : ℤ), v (j + 1, μ) / ((j : ℝ) + 1) ≤ v' (j, μ)) 
    (hg : Bd v' C g) : Bd v C (integ ρ 0 g) := by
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

theorem B_coeff_le_real (ω : ℝ) (j : ℕ) (μ : ℤ) :
    ‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ ≤ 1 := by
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

/-- **`B(ω)`** (`ω` real, `≠ 0`) with its multiplier: `|2(j+1)/(2j+2+iμω)| v(j, μ) ≤ v′(j+1, μ)` transfers the bound. -/
theorem Bd.Bop_gen {ω : ℝ} (hω : ω ≠ 0)
    (hle : ∀ (j : ℕ) (μ : ℤ), ‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ * v (j, μ) ≤ v' (j + 1, μ))
    (hg : Bd v' C g) : Bd v C (Bop ρ 0 (ω : ℂ) g) := by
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

/-- **`B(ω)`** (`ω` real, `≠ 0`): `v(j, μ) ≤ v′(j+1, μ)` transfers the bound (`‖B‖ ≤ 1/r`). -/
theorem Bd.Bop {ω : ℝ} (hω : ω ≠ 0) (hle : ∀ (j : ℕ) (μ : ℤ), v (j, μ) ≤ v' (j + 1, μ)) (hvn : ∀ p, 0 ≤ v p)
    (hg : Bd v' C g) : Bd v C (Bop ρ 0 (ω : ℂ) g) :=
  Bd.Bop_gen hω (fun j μ => by
    calc ‖(2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * ω)‖ * v (j, μ) ≤ 1 * v (j, μ) :=
          mul_le_mul_of_nonneg_right (B_coeff_le_real ω j μ) (hvn _)
      _ ≤ v' (j + 1, μ) := by rw [one_mul]; exact hle j μ) hg

theorem Bd.zero_weight (f : S ρ) : Bd (fun _ => (0 : ℝ)) 0 f := fun F => by simp

/-- **The one-term product** (`v(p+q) ≤ u(p) v′(q)`): with `u = v = v′ = uW` the norm `Σ |f_p| r^j e^{σ|μ|}` is
submultiplicative; with `v = v′ = vW m` the centred norm of a product is at most the norm of the first factor times the
centred norm of the second. -/
theorem Bd.mul1 {u v v1 : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) (hv1 : ∀ p, 0 ≤ v1 p)
    (hle : ∀ p q, v (p + q) ≤ u p * v1 q) {f g : S ρ} {A B : ℝ} (hf : Bd u A f) (hg : Bd v1 B g) :
    Bd v (A * B) (f * g) := by
  have := Bd.mul (u1 := u) (u2 := fun _ => 0) (v1 := v1) (v2 := fun _ => 0) hv hv1 (fun _ => le_rfl)
    (fun p q => by simpa using hle p q) hf hg (Bd.zero_weight f) (Bd.zero_weight g)
  simpa using this

/-- Scaling the weight scales the bound. -/
theorem Bd.scale {c : ℝ} (hc : 0 ≤ c) (hg : Bd v C g) : Bd (fun p => c * v p) (c * C) g := fun F => by
  calc ∑ p ∈ F, ‖Alg.coef p g‖ * (c * v p) = c * ∑ p ∈ F, ‖Alg.coef p g‖ * v p := by
        rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun p _ => by ring
    _ ≤ c * C := mul_le_mul_of_nonneg_left (hg F) hc

end Ops

section Centred

variable {r σ : ℝ} {m : ℤ} {C : ℝ} {g : S ρ}

theorem vW_succ (r σ : ℝ) (m : ℤ) (j : ℕ) (μ : ℤ) : vW r σ m (j + 1, μ) = r * vW r σ m (j, μ) := by
  unfold vW; simp only [pow_succ]; ring

/-- **`∫` in the weight `vW`**: `‖∫‖ ≤ r`. -/
theorem Bd.integ_vW (hr : 0 < r) (hg : Bd (vW r σ m) C g) : Bd (vW r σ m) (r * C) (DSS.NKAlgebra.integ ρ 0 g) := by
  refine Bd.integ (v' := fun p => r * vW r σ m p) ?_ (hg.scale hr.le)
  intro j μ
  rw [vW_succ]
  have hj : (1 : ℝ) ≤ (j : ℝ) + 1 := by linarith [(Nat.cast_nonneg j : (0 : ℝ) ≤ j)]
  have h0 : 0 ≤ r * vW r σ m (j, μ) := mul_nonneg hr.le (vW_nonneg hr.le σ m _)
  rw [div_le_iff₀ (by linarith)]
  nlinarith

/-- **`B(ω)` in the weight `vW`**: `‖B‖ ≤ 1/r`. -/
theorem Bd.Bop_vW (hr : 0 < r) {ω : ℝ} (hω : ω ≠ 0) (hg : Bd (vW r σ m) C g) :
    Bd (vW r σ m) (r⁻¹ * C) (DSS.NKAlgebra.Bop ρ 0 (ω : ℂ) g) := by
  refine Bd.Bop hω (v' := fun p => r⁻¹ * vW r σ m p) ?_
    (fun p => vW_nonneg hr.le σ m p) (hg.scale (inv_nonneg.2 hr.le))
  intro j μ
  rw [vW_succ, ← mul_assoc, inv_mul_cancel₀ hr.ne', one_mul]

/-- **A diagonal multiplier bounded by `K`** (`A_e`, `H_e`, the factors of `B`) keeps the weight, with the bound times `K`. -/
theorem Bd.diag_vW (hr : 0 ≤ r) (m' : Bdd) {K : ℝ} (hK : ∀ p, ‖m' p‖ ≤ K) (hK0 : 0 ≤ K) (hg : Bd (vW r σ m) C g) :
    Bd (vW r σ m) (K * C) (diagA m' g) :=
  Bd.diag m' (fun p => mul_le_mul_of_nonneg_right (hK p) (vW_nonneg hr σ m p)) (hg.scale hK0)

/-- **The tail**: a function whose centred norm is at most `C` has at most `C e^{-σk}` of its plain mass `Σ |g_p| r^j`
at the harmonics with `|μ − m| ≥ k`. -/
theorem Bd.tail (hr : 0 ≤ r) (hσ : 0 ≤ σ) (k : ℝ) (hg : Bd (vW r σ m) C g) :
    Bd (fun p : Idx => if k ≤ |(p.2 : ℝ) - m| then r ^ p.1 else 0) (Real.exp (-(σ * k)) * C) g := by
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

end Centred

end DSS.NKWide
