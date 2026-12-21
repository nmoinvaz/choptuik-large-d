import DSS

/-!
#1313: 19 mutated statements under the proof scripts of the true ones in `DSS/OrderCounting.lean` (Lemmas O, L, C and
Identity H of proof/B_tail_M7.md §6, proof/FORMAL.md row 42). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1313.lean     -- exit 1, with 20 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The controls of the library file are proved false there and
are not broken here. Made by copying the true theorems and changing one thing in each statement (the threshold 2M + 4
raised, the Schur term's sign, the factor κ/(1 − κ) cut to κ, ...). `wrong_lemmaL_linear` gives two errors.
-/

set_option autoImplicit false

namespace DSS.OrderCounting

open Filter Topology MeasureTheory Set

open DSS.OrderCounting

noncomputable section

theorem wrong_outside_bound {M : ℕ} {h : ℤ} (hh : Outside M h) : 2 * (M : ℤ) + 5 ≤ 2 * |h| := by
  rcases hh with ⟨-, h1⟩ | ⟨-, h1⟩ <;> linarith

theorem wrong_outsideTrunc_bound {M : ℕ} {h : ℤ} (hh : OutsideTrunc M h) : 2 * (M : ℤ) + 4 ≤ 2 * |h| := by
  rcases hh with ⟨-, h1⟩ | ⟨-, h1⟩ <;> linarith

theorem wrong_order_bound {Out : ℤ → Prop} {D : ℕ → ℤ → Prop} {T : ℤ} (hR : Reasons Out D)
    (hout : ∀ h, Out h → T ≤ 2 * |h|) : ∀ k h, D k h → T + 1 ≤ k + |h| := by
  intro k
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    intro h hD
    have hdom := (hR.dom k h hD).1
    rcases hR.reason k h hD with ho | ⟨k₁, h₁, hk, hD₁, hb⟩ | ⟨k', k'', μ, hsum, ⟨hk, hD₁, hb⟩ | ⟨hk, hD₁, hb⟩⟩
    · have := hout h ho; linarith
    · have := ih k₁ hk h₁ hD₁
      have h3 : |h₁| ≤ |h| + |h - h₁| := by
        calc |h₁| = |h - (h - h₁)| := by ring_nf
          _ ≤ |h| + |h - h₁| := by simpa using abs_sub h (h - h₁)
      linarith
    · have := ih k' hk μ hD₁
      have h3 : |μ| ≤ |h| + |h - μ| := by
        calc |μ| = |h - (h - μ)| := by ring_nf
          _ ≤ |h| + |h - μ| := by simpa using abs_sub h (h - μ)
      have : (k : ℤ) = k' + k'' := by exact_mod_cast hsum.symm
      linarith
    · have := ih k'' hk (h - μ) hD₁
      have h3 : |h - μ| ≤ |h| + |μ| := by simpa using abs_sub h μ
      have : (k : ℤ) = k' + k'' := by exact_mod_cast hsum.symm
      linarith

theorem wrong_lemmaO {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) :
    ∀ k h, D k h → 2 * (M : ℤ) + 5 - |h| ≤ k := by
  intro k h hD
  have := order_bound hR (fun h hh => outside_bound hh) k h hD
  linarith

theorem wrong_lemmaO_trunc {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (OutsideTrunc M) D) :
    ∀ k h, D k h → 2 * (M : ℤ) + 3 - |h| ≤ k := by
  intro k h hD
  have := order_bound hR (fun h hh => outsideTrunc_bound hh) k h hD
  linarith

theorem wrong_sigma_same {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (j : ℕ) (hj : j ≤ M + 1) :
    ¬ D (2 * j + 1) 1 := by
  intro hD
  have := lemmaO hR _ _ hD
  push_cast at this
  norm_num at this
  omega

theorem wrong_sigma_same_trunc {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (OutsideTrunc M) D) (j : ℕ) (hj : j ≤ M) :
    ¬ D (2 * j + 1) 1 := by
  intro hD
  have := lemmaO_trunc hR _ _ hD
  push_cast at this
  norm_num at this
  omega

theorem wrong_f_same {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (k : ℕ) (ν : ℤ) (hν : 0 ≤ ν)
    (hk : (k : ℤ) ≤ 2 * M + 4 - ν) : ¬ D k ν := by
  intro hD
  have := lemmaO hR _ _ hD
  rw [abs_of_nonneg hν] at this
  linarith

theorem wrong_order_ge {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) {k : ℕ} {h : ℤ} (hD : D k h) :
    (M : ℤ) + 3 ≤ k := by
  have h1 := lemmaO hR k h hD
  have h2 := (hR.dom k h hD).1
  linarith [abs_nonneg h]

theorem wrong_lemmaL {ι : Type*} [DecidableEq ι] {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (s : Finset ι) (k : ι → ℕ)
    (h : ι → ℤ) (htot : ((∑ i ∈ s, k i : ℕ) : ℤ) < 2 * M + 5) :
    ∀ i ∈ s, ∀ j ∈ s, D (k i) (h i) → D (k j) (h j) → i = j := by
  intro i hi j hj hDi hDj
  by_contra hij
  have h1 := order_ge hR hDi
  have h2 := order_ge hR hDj
  have hsub : ({i, j} : Finset ι) ⊆ s := by
    intro x hx; simp only [Finset.mem_insert, Finset.mem_singleton] at hx
    rcases hx with rfl | rfl <;> assumption
  have h3 : ∑ x ∈ ({i, j} : Finset ι), k x ≤ ∑ x ∈ s, k x :=
    Finset.sum_le_sum_of_subset hsub
  rw [Finset.sum_pair hij] at h3
  have : ((k i + k j : ℕ) : ℤ) ≤ ((∑ x ∈ s, k x : ℕ) : ℤ) := by exact_mod_cast h3
  push_cast at this htot
  linarith

theorem wrong_lemmaL_threshold {ι : Type*} [DecidableEq ι] {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (s : Finset ι)
    (k : ι → ℕ) (h : ι → ℤ) (hne : ∑ i ∈ s, h i ≠ 0)
    (htot : ((∑ i ∈ s, k i : ℕ) : ℤ) = 2 * M + 5 - |∑ i ∈ s, h i|) :
    ∀ i ∈ s, ∀ j ∈ s, D (k i) (h i) → D (k j) (h j) → i = j := by
  apply lemmaL hR s k h
  have := abs_pos.mpr hne
  linarith

theorem wrong_prod_sub_prod_one {ι R : Type*} [DecidableEq ι] [CommRing R] (s : Finset ι) (a b : ι → R) {j : ι}
    (hj : j ∈ s) (h : ∀ i ∈ s, i ≠ j → a i = b i) :
    ∏ i ∈ s, a i - ∏ i ∈ s, b i = (b j - a j) * ∏ i ∈ s.erase j, a i := by
  rw [← Finset.mul_prod_erase s a hj, ← Finset.mul_prod_erase s b hj]
  have : ∏ i ∈ s.erase j, b i = ∏ i ∈ s.erase j, a i :=
    Finset.prod_congr rfl (fun i hi => (h i (Finset.mem_of_mem_erase hi) (Finset.ne_of_mem_erase hi)).symm)
  rw [this]; ring

theorem wrong_lemmaL_linear {ι R : Type*} [DecidableEq ι] [CommRing R] {M : ℕ} {D : ℕ → ℤ → Prop}
    (hR : Reasons (Outside M) D) (A B : ℕ → ℤ → R) (hAB : ∀ k h, D k h ↔ A k h ≠ B k h) (s : Finset ι)
    (k : ι → ℕ) (h : ι → ℤ) (htot : ((∑ i ∈ s, k i : ℕ) : ℤ) < 2 * M + 4) :
    ∏ i ∈ s, A (k i) (h i) = ∏ i ∈ s, B (k i) (h i) ∨
      ∃ j ∈ s, ∏ i ∈ s, A (k i) (h i) - ∏ i ∈ s, B (k i) (h i) =
        (B (k j) (h j) - A (k j) (h j)) * ∏ i ∈ s.erase j, A (k i) (h i) := by
  by_cases hall : ∀ i ∈ s, A (k i) (h i) = B (k i) (h i)
  · left; exact Finset.prod_congr rfl hall
  · right
    push Not at hall
    obtain ⟨j, hj, hne⟩ := hall
    refine ⟨j, hj, prod_sub_prod_one s (fun i => A (k i) (h i)) (fun i => B (k i) (h i)) hj ?_⟩
    intro i hi hij
    by_contra hne'
    exact hij (lemmaL hR s k h htot i hi j hj ((hAB _ _).2 hne') ((hAB _ _).2 hne))

theorem wrong_lemmaC {E : Type*} [NormedAddCommGroup E] [CompleteSpace E] (s : ℕ → E) {κ : ℝ} (hκ0 : 0 ≤ κ)
    (hκ1 : κ < 1) (hr : ∀ j, ‖s (j + 2) - s (j + 1)‖ ≤ κ * ‖s (j + 1) - s j‖) :
    ∃ L, Tendsto s atTop (𝓝 L) ∧ ‖L - s 1‖ ≤ κ * ‖s 1 - s 0‖ := by
  have hd : ∀ n, dist (s n) (s (n + 1)) ≤ ‖s 1 - s 0‖ * κ ^ n := by
    intro n
    induction n with
    | zero => simp [dist_eq_norm, norm_sub_rev]
    | succ n ih =>
      rw [dist_eq_norm, norm_sub_rev]
      calc ‖s (n + 1 + 1) - s (n + 1)‖ ≤ κ * ‖s (n + 1) - s n‖ := hr n
        _ ≤ κ * (‖s 1 - s 0‖ * κ ^ n) := by
          rw [dist_eq_norm, norm_sub_rev] at ih
          exact mul_le_mul_of_nonneg_left ih hκ0
        _ = ‖s 1 - s 0‖ * κ ^ (n + 1) := by ring
  obtain ⟨L, hL⟩ := cauchySeq_tendsto_of_complete (cauchySeq_of_le_geometric κ _ hκ1 hd)
  refine ⟨L, hL, ?_⟩
  have := dist_le_of_le_geometric_of_tendsto κ _ hκ1 hd hL 1
  rw [dist_eq_norm, norm_sub_rev] at this
  calc ‖L - s 1‖ ≤ ‖s 1 - s 0‖ * κ ^ 1 / (1 - κ) := this
    _ = κ / (1 - κ) * ‖s 1 - s 0‖ := by ring

theorem wrong_lemmaC_M {E : Type*} [NormedAddCommGroup E] [CompleteSpace E] (s : ℕ → E) {κ : ℝ} (hκ0 : 0 ≤ κ)
    (hκ1 : κ < 1)
    (hr : ∀ M, Odd M → 5 ≤ M → ‖s (M + 4) - s (M + 2)‖ ≤ κ * ‖s (M + 2) - s M‖) :
    ∃ L, Tendsto (fun j => s (5 + 2 * j)) atTop (𝓝 L) ∧ ‖L - s 7‖ ≤ κ * ‖s 7 - s 5‖ := by
  have := lemmaC (fun j => s (5 + 2 * j)) hκ0 hκ1 (fun j => by
    have := hr (5 + 2 * j) ⟨2 + j, by ring⟩ (by omega)
    convert this using 3)
  simpa using this

theorem wrong_lemmaC_sup {B : Type*} (s : ℕ → B → ℝ) (D : ℕ → ℝ) {κ : ℝ} (hκ1 : κ < 1)
    (hδ : ∀ j p, |s (j + 1) p - s j p| ≤ D j) (hD : ∀ j, D (j + 1) ≤ κ * D j) (hκ0 : 0 ≤ κ) :
    ∀ p, ∃ L, Tendsto (fun j => s j p) atTop (𝓝 L) ∧ ∀ j, |L - s j p| ≤ D 0 * κ ^ (j + 1) / (1 - κ) := by
  intro p
  have hDj : ∀ j, D j ≤ D 0 * κ ^ j := by
    intro j
    induction j with
    | zero => simp
    | succ j ih =>
      calc D (j + 1) ≤ κ * D j := hD j
        _ ≤ κ * (D 0 * κ ^ j) := mul_le_mul_of_nonneg_left ih hκ0
        _ = D 0 * κ ^ (j + 1) := by ring
  have hd : ∀ n, dist (s n p) (s (n + 1) p) ≤ D 0 * κ ^ n := by
    intro n
    rw [Real.dist_eq, abs_sub_comm]
    exact (hδ n p).trans (hDj n)
  obtain ⟨L, hL⟩ := cauchySeq_tendsto_of_complete (cauchySeq_of_le_geometric κ _ hκ1 hd)
  refine ⟨L, hL, fun j => ?_⟩
  have := dist_le_of_le_geometric_of_tendsto κ _ hκ1 hd hL j
  rw [Real.dist_eq, abs_sub_comm] at this
  exact this

theorem wrong_identityH_ftc (g g' : ℝ → ℝ) (hd : ∀ x ∈ uIcc (0 : ℝ) 1, HasDerivAt g (g' x) x)
    (hi : IntervalIntegrable g' volume 0 1) : g 0 - g 1 = ∫ x in (0 : ℝ)..1, g' x :=
  (intervalIntegral.integral_eq_sub_of_hasDerivAt hd hi).symm

section tuned

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

theorem wrong_hasDerivAt_tuned (S1 : ℝ × V → ℝ) (SH : ℝ × V → V) (f f' : ℝ → V) (L1 : ℝ × V →L[ℝ] ℝ)
    (LH : ℝ × V →L[ℝ] V) (e : V ≃L[ℝ] V) (x : ℝ) (hf : HasDerivAt f (f' x) x)
    (h1 : HasFDerivAt S1 L1 (x, f x)) (hH : HasFDerivAt SH LH (x, f x))
    (htune : ∀ᶠ μ in 𝓝 x, SH (μ, f μ) = 0)
    (he : ∀ v, (e : V → V) v = LH (0, v)) :
    HasDerivAt (fun μ => S1 (μ, f μ)) (L1 (1, 0) + L1 (0, e.symm (LH (1, 0)))) x := by
  have hp : HasDerivAt (fun μ => (μ, f μ)) (1, f' x) x := (hasDerivAt_id x).prodMk hf
  have hA := h1.comp_hasDerivAt x hp
  have hB := hH.comp_hasDerivAt x hp
  have hz : HasDerivAt (fun μ => SH (μ, f μ)) 0 x :=
    (hasDerivAt_const x (0 : V)).congr_of_eventuallyEq htune
  have hzero : LH (1, f' x) = 0 := hB.unique hz
  have hsplit : LH (1, f' x) = LH (1, 0) + LH (0, f' x) := by
    rw [← map_add]; simp
  have hfx : f' x = e.symm (-(LH (1, 0))) := by
    apply e.injective
    rw [e.apply_symm_apply, he]
    have : LH (0, f' x) = -(LH (1, 0)) := by rw [hsplit] at hzero; exact eq_neg_of_add_eq_zero_right hzero
    exact this
  have hsplit1 : L1 (1, f' x) = L1 (1, 0) + L1 (0, f' x) := by
    rw [← map_add]; simp
  have : schur L1 LH e = L1 (1, f' x) := by
    rw [schur, hsplit1, hfx, map_neg e.symm, show ((0 : ℝ), -e.symm (LH (1, 0))) = -((0 : ℝ), e.symm (LH (1, 0)))
      by simp, map_neg]
    ring
  rw [this]
  exact hA

theorem wrong_identityH (S1 : ℝ × V → ℝ) (SH : ℝ × V → V) (f f' : ℝ → V) (L1 : ℝ → ℝ × V →L[ℝ] ℝ)
    (LH : ℝ → ℝ × V →L[ℝ] V) (e : ℝ → (V ≃L[ℝ] V))
    (hf : ∀ x ∈ uIcc (0 : ℝ) 1, HasDerivAt f (f' x) x)
    (h1 : ∀ x ∈ uIcc (0 : ℝ) 1, HasFDerivAt S1 (L1 x) (x, f x))
    (hH : ∀ x ∈ uIcc (0 : ℝ) 1, HasFDerivAt SH (LH x) (x, f x))
    (htune : ∀ x ∈ uIcc (0 : ℝ) 1, ∀ᶠ μ in 𝓝 x, SH (μ, f μ) = 0)
    (he : ∀ x v, (e x : V → V) v = LH x (0, v))
    (hint : IntervalIntegrable (fun x => schur (L1 x) (LH x) (e x)) volume 0 1) {sM sM2 : ℝ}
    (h0 : S1 (0, f 0) = sM) (h1' : S1 (1, f 1) = sM2) :
    sM - sM2 = ∫ x in (0 : ℝ)..1, schur (L1 x) (LH x) (e x) := by
  rw [← h0, ← h1']
  exact identityH_ftc (fun x => S1 (x, f x)) _
    (fun x hx => hasDerivAt_tuned S1 SH f f' (L1 x) (LH x) (e x) x (hf x hx) (h1 x hx) (hH x hx) (htune x hx)
      (he x)) hint

end tuned

end

end DSS.OrderCounting
