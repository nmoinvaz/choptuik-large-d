import Mathlib

/-!
# Order counting, the telescoping bound and the coupling integral
(proof/B_tail_M7.md §6, Lemmas O, L, C and Identity H; proof/FORMAL.md row 42; #1313)

The tail bound for hier's M-harmonic model compares it with the untruncated expansion in the amplitude A. This file
proves the four statements of §6 that do not need the expansion itself.

**What stands for the expansion of 𝔐_M.** Lemma O is stated on an abstract index set. A "different" predicate `D k h`
on pairs (k, h) with k ∈ ℕ (the order in A) and h ∈ ℤ (the harmonic) is any predicate that
* lives on the pairs of the expansion: |h| ≤ k and h ≡ k (mod 2) (`Reasons.dom`), and
* holds for one of the note's three reasons (`Reasons.reason`): (i) h is outside 𝔐_M's space; (ii) it is a sum of
  products one factor (k₁, h₁) of which is different, the other factors having total order at least |h − h₁|;
  (iii) it is a tuned term whose multiplier involves a different (k′, μ) with k″ ≥ |h − μ| and k′ + k″ = k, or the
  mirror case, a different (k″, h − μ) with k′ ≥ |μ|.

That the coefficients of the real expansion have these three reasons (the form of E1–E4's products, the
de-mixing of the late orders, the tuning order by order, the bound |h − h₁| ≤ order of the other factors) is the
hypothesis `Reasons`, and it is not proved here: that is the expansion of 𝔐_M, which stays outside Lean.

* `lemmaO`: different implies k ≥ 2M + 4 − |h| (strong induction on k, `order_bound`); `lemmaO_trunc` the variant of
  `amp_trunc.py` (every function at |μ| ≤ M, so the even harmonics stop at M − 1): 2M + 2 − |h|. The two corollaries
  `sigma_same` (σ_j^{[M]} = σ_j for j ≤ M, with σ_j the coefficient at k = 2j + 1, h = 1) and `f_same`
  (f_ν^{(k)} equal for k ≤ 2M + 2 − ν) and `sigma_same_trunc` (σ_j for j < M) are read off it.
* `lemmaL`: a product of factors (k_i, h_i) with total order k < 2M + 4 has at most one different factor, so in
  particular at k = 2M + 4 − |h| with h = Σ h_i ≠ 0 (`lemmaL_threshold`). The note's second half of Lemma L, that the
  difference is then a linear functional of the top-degree harmonic of y, is about the expansion and is not proved;
  `lemmaL_linear` is its product-level core: the two products are equal, or differ by one factor's difference times
  the other, common, factors (`prod_sub_prod_one`).
* `lemmaC`: for a sequence s (s_M, M = 5 + 2j) in a complete normed space with ‖δ_{j+1}‖ ≤ κ ‖δ_j‖, 0 ≤ κ < 1,
  δ_j = s_{j+1} − s_j: s converges and the limit is within κ/(1 − κ) ‖δ₀‖ of s₁ (`lemmaC`, `lemmaC_M` in the note's
  indexing, M odd, s₇ and δ₅); `lemmaC_sup` is the form with a bound D_M for sup_B |δ_M| and gives the uniform tail.
  That the limit is the untruncated s_∞ is (T3) of the note, and is not a statement of this file.
* `identityH`: for a tuned path f(λ) (Ŝ_H(λ, f(λ)) = 0 near [0, 1], differentiable, with ∂_f Ŝ_H invertible) and
  Ŝ₁ differentiable, d/dλ Ŝ₁(λ, f(λ)) = G(λ) with G = ∂_λ Ŝ₁ − ∂_f Ŝ₁ (∂_f Ŝ_H)⁻¹ ∂_λ Ŝ_H (`hasDerivAt_tuned`), so
  s^1 − s^0 = ∫₀¹ G (`identityH`), from `identityH_ftc`, g(1) − g(0) = ∫₀¹ g′. The path's existence and
  differentiability (the implicit function theorem under (H_T)), s^0 = s_M and s^1 = s_{M+2}, and G(0) = 0 are the
  note's and are hypotheses or outside.

Over ℝ. Each theorem that is not a control has a mutation in `review/MustFail1313.lean`; the controls are
statements proved false: `order_bound_control` (2M + 5 in place of 2M + 4: the bound is sharp),
`order_bound_control_le` (the strictness k₁ < k dropped in (ii): then the claim fails, at the pair (0, 0)),
`lemmaL_control_zero` (h = 0: two different factors at k = 2M + 4), `lemmaC_control` (κ = 1: no limit) and
`hasDerivAt_tuned_control` (the Schur term with the wrong sign).
-/

namespace DSS.OrderCounting

open Filter Topology MeasureTheory Set

noncomputable section

/-! ### Lemma O -/

/-- 𝔐_M's space is the odd harmonics |μ| ≤ M and the even ones |μ| ≤ M + 1: h is outside it when it is odd with
|h| ≥ M + 2 or even with |h| ≥ M + 3 (M odd). -/
def Outside (M : ℕ) (h : ℤ) : Prop := (Odd h ∧ (M : ℤ) + 2 ≤ |h|) ∨ (Even h ∧ (M : ℤ) + 3 ≤ |h|)

/-- `amp_trunc.py`'s space: every function at |μ| ≤ M, so the even harmonics stop at M − 1 and the first one
outside is M + 1. -/
def OutsideTrunc (M : ℕ) (h : ℤ) : Prop := (Odd h ∧ (M : ℤ) + 2 ≤ |h|) ∨ (Even h ∧ (M : ℤ) + 1 ≤ |h|)

theorem outside_bound {M : ℕ} {h : ℤ} (hh : Outside M h) : 2 * (M : ℤ) + 4 ≤ 2 * |h| := by
  rcases hh with ⟨-, h1⟩ | ⟨-, h1⟩ <;> linarith

theorem outsideTrunc_bound {M : ℕ} {h : ℤ} (hh : OutsideTrunc M h) : 2 * (M : ℤ) + 2 ≤ 2 * |h| := by
  rcases hh with ⟨-, h1⟩ | ⟨-, h1⟩ <;> linarith

/-- The three reasons of the note's induction. `Out` says h lies outside the truncated space. A pair that is
different has |h| ≤ k and h ≡ k (mod 2), and holds for one of: (i) `Out h`; (ii) a different factor
(k₁, h₁) with k₁ < k, the other factors having total order k − k₁ ≥ |h − h₁|; (iii) a tuned term, k = k′ + k″, with a
different (k′, μ), k′ < k and k″ ≥ |h − μ|, or the mirror case, a different (k″, h − μ), k″ < k and k′ ≥ |μ|. -/
structure Reasons (Out : ℤ → Prop) (D : ℕ → ℤ → Prop) : Prop where
  dom : ∀ k h, D k h → |h| ≤ k ∧ (k : ℤ) ≡ h [ZMOD 2]
  reason : ∀ k h, D k h → Out h ∨
    (∃ k₁ h₁, k₁ < k ∧ D k₁ h₁ ∧ |h - h₁| ≤ (k : ℤ) - k₁) ∨
    (∃ k' k'' μ, k' + k'' = k ∧
      ((k' < k ∧ D k' μ ∧ |h - μ| ≤ k'') ∨ (k'' < k ∧ D k'' (h - μ) ∧ |μ| ≤ k')))

/-- **Lemma O, abstract form.** If h outside the space forces 2|h| ≥ T, a different pair has k + |h| ≥ T. -/
theorem order_bound {Out : ℤ → Prop} {D : ℕ → ℤ → Prop} {T : ℤ} (hR : Reasons Out D)
    (hout : ∀ h, Out h → T ≤ 2 * |h|) : ∀ k h, D k h → T ≤ k + |h| := by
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

/-- **Lemma O.** Different implies k ≥ 2M + 4 − |h|, so every coefficient of 𝔐_M at order k and harmonic h agrees
with the untruncated one whenever k < 2M + 4 − |h|. -/
theorem lemmaO {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) :
    ∀ k h, D k h → 2 * (M : ℤ) + 4 - |h| ≤ k := by
  intro k h hD
  have := order_bound hR (fun h hh => outside_bound hh) k h hD
  linarith

/-- **Lemma O for `amp_trunc.py`.** With every function cut at |μ| ≤ M the threshold is 2M + 2 − |h|. -/
theorem lemmaO_trunc {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (OutsideTrunc M) D) :
    ∀ k h, D k h → 2 * (M : ℤ) + 2 - |h| ≤ k := by
  intro k h hD
  have := order_bound hR (fun h hh => outsideTrunc_bound hh) k h hD
  linarith

/-- σ_j^{[M]} = σ_j for j ≤ M: σ_j is the coefficient at order k = 2j + 1 and harmonic 1. -/
theorem sigma_same {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (j : ℕ) (hj : j ≤ M) :
    ¬ D (2 * j + 1) 1 := by
  intro hD
  have := lemmaO hR _ _ hD
  push_cast at this
  norm_num at this
  omega

/-- For `amp_trunc.py`, σ_j^{[M]} = σ_j for j < M, so σ_M is the first that can change. -/
theorem sigma_same_trunc {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (OutsideTrunc M) D) (j : ℕ) (hj : j < M) :
    ¬ D (2 * j + 1) 1 := by
  intro hD
  have := lemmaO_trunc hR _ _ hD
  push_cast at this
  norm_num at this
  omega

/-- f_ν^{(k),[M]} = f_ν^{(k)} for k ≤ 2M + 2 − ν (ν ≥ 0). -/
theorem f_same {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (k : ℕ) (ν : ℤ) (hν : 0 ≤ ν)
    (hk : (k : ℤ) ≤ 2 * M + 2 - ν) : ¬ D k ν := by
  intro hD
  have := lemmaO hR _ _ hD
  rw [abs_of_nonneg hν] at this
  linarith

/-- Control of `order_bound`: the bound cannot be raised to 2M + 5. With M = 1 the pair (3, 3) is outside, hence
different, and has k + |h| = 6 = 2M + 4. -/
theorem order_bound_control :
    ¬ ∀ (D : ℕ → ℤ → Prop), Reasons (Outside 1) D → ∀ k h, D k h → 2 * ((1 : ℕ) : ℤ) + 5 ≤ k + |h| := by
  intro H
  have hR : Reasons (Outside 1) (fun k h => k = 3 ∧ h = 3) := by
    refine ⟨?_, ?_⟩
    · rintro k h ⟨rfl, rfl⟩
      refine ⟨by norm_num, by decide⟩
    · rintro k h ⟨rfl, rfl⟩
      left
      left
      exact ⟨by decide, by norm_num⟩
  have := H _ hR 3 3 ⟨rfl, rfl⟩
  norm_num at this

/-- Control of Lemma O: with `k₁ ≤ k` in place of `k₁ < k` in (ii) the claim fails, because (0, 0) is then its own
different factor (the other factors having order 0 ≥ |h − h₁| = 0). -/
theorem order_bound_control_le :
    ¬ ∀ (D : ℕ → ℤ → Prop), (∀ k h, D k h → |h| ≤ k ∧ (k : ℤ) ≡ h [ZMOD 2]) →
      (∀ k h, D k h → Outside 1 h ∨ ∃ k₁ h₁, k₁ ≤ k ∧ D k₁ h₁ ∧ |h - h₁| ≤ (k : ℤ) - k₁) →
      ∀ k h, D k h → 2 * ((1 : ℕ) : ℤ) + 4 ≤ k + |h| := by
  intro H
  have := H (fun k h => k = 0 ∧ h = 0) (by rintro k h ⟨rfl, rfl⟩; simp [Int.ModEq])
    (by rintro k h ⟨rfl, rfl⟩; right; exact ⟨0, 0, le_rfl, ⟨rfl, rfl⟩, by simp⟩) 0 0 ⟨rfl, rfl⟩
  norm_num at this

/-! ### Lemma L -/

/-- A different pair of the expansion has k ≥ M + 2: k + |h| ≥ 2M + 4 and |h| ≤ k. -/
theorem order_ge {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) {k : ℕ} {h : ℤ} (hD : D k h) :
    (M : ℤ) + 2 ≤ k := by
  have h1 := lemmaO hR k h hD
  have h2 := (hR.dom k h hD).1
  linarith [abs_nonneg h]

/-- **Lemma L.** In a product of factors (k_i, h_i) with total order k < 2M + 4, at most one factor is different:
each different factor has k_i ≥ M + 2, so two of them need k ≥ 2M + 4. -/
theorem lemmaL {ι : Type*} [DecidableEq ι] {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (s : Finset ι) (k : ι → ℕ)
    (h : ι → ℤ) (htot : ((∑ i ∈ s, k i : ℕ) : ℤ) < 2 * M + 4) :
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

/-- **Lemma L at the threshold.** A product of total order k = 2M + 4 − |h|, h = Σ h_i ≠ 0, has at most one
different factor. -/
theorem lemmaL_threshold {ι : Type*} [DecidableEq ι] {M : ℕ} {D : ℕ → ℤ → Prop} (hR : Reasons (Outside M) D) (s : Finset ι)
    (k : ι → ℕ) (h : ι → ℤ) (hne : ∑ i ∈ s, h i ≠ 0)
    (htot : ((∑ i ∈ s, k i : ℕ) : ℤ) = 2 * M + 4 - |∑ i ∈ s, h i|) :
    ∀ i ∈ s, ∀ j ∈ s, D (k i) (h i) → D (k j) (h j) → i = j := by
  apply lemmaL hR s k h
  have := abs_pos.mpr hne
  linarith

/-- The difference of two products that agree in every factor but one is that factor's difference times the common
factors. -/
theorem prod_sub_prod_one {ι R : Type*} [DecidableEq ι] [CommRing R] (s : Finset ι) (a b : ι → R) {j : ι}
    (hj : j ∈ s) (h : ∀ i ∈ s, i ≠ j → a i = b i) :
    ∏ i ∈ s, a i - ∏ i ∈ s, b i = (a j - b j) * ∏ i ∈ s.erase j, a i := by
  rw [← Finset.mul_prod_erase s a hj, ← Finset.mul_prod_erase s b hj]
  have : ∏ i ∈ s.erase j, b i = ∏ i ∈ s.erase j, a i :=
    Finset.prod_congr rfl (fun i hi => (h i (Finset.mem_of_mem_erase hi) (Finset.ne_of_mem_erase hi)).symm)
  rw [this]; ring

/-- **Lemma L, the linear form of a product.** Let A and B be the coefficients of the two expansions and "different"
mean A k h ≠ B k h. For a product of factors of total order k < 2M + 4 (in particular at the threshold) the two
products are equal, or their difference is the difference of one factor times the other factors (of the
untruncated expansion): at the threshold the difference is linear in one different factor. -/
theorem lemmaL_linear {ι R : Type*} [DecidableEq ι] [CommRing R] {M : ℕ} {D : ℕ → ℤ → Prop}
    (hR : Reasons (Outside M) D) (A B : ℕ → ℤ → R) (hAB : ∀ k h, D k h ↔ A k h ≠ B k h) (s : Finset ι)
    (k : ι → ℕ) (h : ι → ℤ) (htot : ((∑ i ∈ s, k i : ℕ) : ℤ) < 2 * M + 4) :
    ∏ i ∈ s, A (k i) (h i) = ∏ i ∈ s, B (k i) (h i) ∨
      ∃ j ∈ s, ∏ i ∈ s, A (k i) (h i) - ∏ i ∈ s, B (k i) (h i) =
        (A (k j) (h j) - B (k j) (h j)) * ∏ i ∈ s.erase j, A (k i) (h i) := by
  by_cases hall : ∀ i ∈ s, A (k i) (h i) = B (k i) (h i)
  · left; exact Finset.prod_congr rfl hall
  · right
    push Not at hall
    obtain ⟨j, hj, hne⟩ := hall
    refine ⟨j, hj, prod_sub_prod_one s (fun i => A (k i) (h i)) (fun i => B (k i) (h i)) hj ?_⟩
    intro i hi hij
    by_contra hne'
    exact hij (lemmaL hR s k h htot i hi j hj ((hAB _ _).2 hne') ((hAB _ _).2 hne))

/-- Control of Lemma L: at h = 0 (k = 2M + 4) two factors can differ: with M = 1, (3, 3) and (3, −3) are both
outside, k = 6 = 2M + 4 and h = 3 − 3 = 0. -/
theorem lemmaL_control_zero :
    ¬ ∀ (D : ℕ → ℤ → Prop), Reasons (Outside 1) D → ∀ (s : Finset (Fin 2)) (k : Fin 2 → ℕ) (h : Fin 2 → ℤ),
      ((∑ i ∈ s, k i : ℕ) : ℤ) = 2 * ((1 : ℕ) : ℤ) + 4 - |∑ i ∈ s, h i| →
      ∀ i ∈ s, ∀ j ∈ s, D (k i) (h i) → D (k j) (h j) → i = j := by
  intro H
  have hR : Reasons (Outside 1) (fun k h => k = 3 ∧ (h = 3 ∨ h = -3)) := by
    refine ⟨?_, ?_⟩
    · rintro k h ⟨rfl, rfl | rfl⟩ <;> exact ⟨by norm_num, by decide⟩
    · rintro k h ⟨rfl, rfl | rfl⟩
      · left; left; exact ⟨by decide, by norm_num⟩
      · left; left; exact ⟨by decide, by norm_num⟩
  have := H _ hR Finset.univ (fun _ => 3) (fun i => if i = 0 then 3 else -3)
    (by simp [Fin.sum_univ_two]) 0 (by simp) 1 (by simp) ⟨rfl, Or.inl (by simp)⟩
    ⟨rfl, Or.inr (by simp)⟩
  exact absurd this (by decide)

/-! ### Lemma C -/

/-- **Lemma C, abstract form.** `s j` stands for s_{5+2j}, so δ₅ = s 1 − s 0 and s₇ = s 1. If
‖s (j+2) − s (j+1)‖ ≤ κ ‖s (j+1) − s j‖ with 0 ≤ κ < 1, then s converges, and its limit is within κ/(1 − κ) ‖δ₅‖ of
s₇. -/
theorem lemmaC {E : Type*} [NormedAddCommGroup E] [CompleteSpace E] (s : ℕ → E) {κ : ℝ} (hκ0 : 0 ≤ κ)
    (hκ1 : κ < 1) (hr : ∀ j, ‖s (j + 2) - s (j + 1)‖ ≤ κ * ‖s (j + 1) - s j‖) :
    ∃ L, Tendsto s atTop (𝓝 L) ∧ ‖L - s 1‖ ≤ κ / (1 - κ) * ‖s 1 - s 0‖ := by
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

/-- **Lemma C in the note's indexing.** s_M for odd M ≥ 5, with ‖δ_{M+2}‖ ≤ κ ‖δ_M‖ for odd M ≥ 5, δ_M =
s_{M+2} − s_M: along M = 5, 7, 9, … s converges and ‖s_∞ − s₇‖ ≤ κ/(1 − κ) ‖δ₅‖. -/
theorem lemmaC_M {E : Type*} [NormedAddCommGroup E] [CompleteSpace E] (s : ℕ → E) {κ : ℝ} (hκ0 : 0 ≤ κ)
    (hκ1 : κ < 1)
    (hr : ∀ M, Odd M → 5 ≤ M → ‖s (M + 4) - s (M + 2)‖ ≤ κ * ‖s (M + 2) - s M‖) :
    ∃ L, Tendsto (fun j => s (5 + 2 * j)) atTop (𝓝 L) ∧ ‖L - s 7‖ ≤ κ / (1 - κ) * ‖s 7 - s 5‖ := by
  have := lemmaC (fun j => s (5 + 2 * j)) hκ0 hκ1 (fun j => by
    have := hr (5 + 2 * j) ⟨2 + j, by ring⟩ (by omega)
    convert this using 3)
  simpa using this

/-- **Lemma C with sups.** `s M p` for p in a set B, `D M` a bound of sup_B |δ_M| (finite) with D(M+2) ≤ κ D(M), in
the index j = (M − 5)/2. Then s_M p converges for every p, and uniformly in p the limit satisfies
|s_∞ p − s_{5+2j} p| ≤ D₅ κ^j/(1 − κ); in particular |s_∞ p − s₇ p| ≤ κ/(1 − κ) D₅. -/
theorem lemmaC_sup {B : Type*} (s : ℕ → B → ℝ) (D : ℕ → ℝ) {κ : ℝ} (hκ1 : κ < 1)
    (hδ : ∀ j p, |s (j + 1) p - s j p| ≤ D j) (hD : ∀ j, D (j + 1) ≤ κ * D j) (hκ0 : 0 ≤ κ) :
    ∀ p, ∃ L, Tendsto (fun j => s j p) atTop (𝓝 L) ∧ ∀ j, |L - s j p| ≤ D 0 * κ ^ j / (1 - κ) := by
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

/-- Control of Lemma C: at κ = 1 the increments do not shrink and the sequence s j = j has no limit although
‖δ_{j+1}‖ ≤ 1 · ‖δ_j‖. -/
theorem lemmaC_control :
    ¬ ∀ s : ℕ → ℝ, (∀ j, ‖s (j + 2) - s (j + 1)‖ ≤ 1 * ‖s (j + 1) - s j‖) → ∃ L, Tendsto s atTop (𝓝 L) := by
  intro H
  obtain ⟨L, hL⟩ := H (fun j => (j : ℝ)) (fun j => by norm_num)
  have := tendsto_natCast_atTop_atTop (R := ℝ)
  exact not_tendsto_nhds_of_tendsto_atTop this L hL

/-! ### Identity H -/

/-- **Identity H, calculus.** g(1) − g(0) = ∫₀¹ g′. -/
theorem identityH_ftc (g g' : ℝ → ℝ) (hd : ∀ x ∈ uIcc (0 : ℝ) 1, HasDerivAt g (g' x) x)
    (hi : IntervalIntegrable g' volume 0 1) : g 1 - g 0 = ∫ x in (0 : ℝ)..1, g' x :=
  (intervalIntegral.integral_eq_sub_of_hasDerivAt hd hi).symm

section tuned

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- The Schur complement of the note, G = ∂_λ Ŝ₁ − ∂_f Ŝ₁ (∂_f Ŝ_H)⁻¹ ∂_λ Ŝ_H, from the derivatives `L1` of
Ŝ₁ and `LH` of Ŝ_H at (λ, f(λ)) in the variables (λ, f) ∈ ℝ × V and the inverse `e` of ∂_f Ŝ_H. -/
def schur (L1 : ℝ × V →L[ℝ] ℝ) (LH : ℝ × V →L[ℝ] V) (e : V ≃L[ℝ] V) : ℝ :=
  L1 (1, 0) - L1 (0, e.symm (LH (1, 0)))

/-- **The tuned harmonic-1 multiplier changes at the rate G.** `S1 : ℝ × V → ℝ` is Ŝ₁ and `SH : ℝ × V → V` the
tuning rows Ŝ_H, both differentiable along a path f(λ) that tunes them (Ŝ_H(μ, f μ) = 0 near λ), with ∂_f Ŝ_H =
`e`. Then d/dλ Ŝ₁(λ, f(λ)) = G(λ). (Chain rule and the implicit function theorem on the tuned set.) -/
theorem hasDerivAt_tuned (S1 : ℝ × V → ℝ) (SH : ℝ × V → V) (f f' : ℝ → V) (L1 : ℝ × V →L[ℝ] ℝ)
    (LH : ℝ × V →L[ℝ] V) (e : V ≃L[ℝ] V) (x : ℝ) (hf : HasDerivAt f (f' x) x)
    (h1 : HasFDerivAt S1 L1 (x, f x)) (hH : HasFDerivAt SH LH (x, f x))
    (htune : ∀ᶠ μ in 𝓝 x, SH (μ, f μ) = 0)
    (he : ∀ v, (e : V → V) v = LH (0, v)) :
    HasDerivAt (fun μ => S1 (μ, f μ)) (schur L1 LH e) x := by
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

/-- **Identity H.** If the tuned path is differentiable on [0, 1] with the above at every point, and G is
integrable, s^1 − s^0 = ∫₀¹ G, with s^λ = Ŝ₁(λ, f(λ)): the increment δ_M = s_{M+2} − s_M when s^0 = s_M and
s^1 = s_{M+2}. -/
theorem identityH (S1 : ℝ × V → ℝ) (SH : ℝ × V → V) (f f' : ℝ → V) (L1 : ℝ → ℝ × V →L[ℝ] ℝ)
    (LH : ℝ → ℝ × V →L[ℝ] V) (e : ℝ → (V ≃L[ℝ] V))
    (hf : ∀ x ∈ uIcc (0 : ℝ) 1, HasDerivAt f (f' x) x)
    (h1 : ∀ x ∈ uIcc (0 : ℝ) 1, HasFDerivAt S1 (L1 x) (x, f x))
    (hH : ∀ x ∈ uIcc (0 : ℝ) 1, HasFDerivAt SH (LH x) (x, f x))
    (htune : ∀ x ∈ uIcc (0 : ℝ) 1, ∀ᶠ μ in 𝓝 x, SH (μ, f μ) = 0)
    (he : ∀ x v, (e x : V → V) v = LH x (0, v))
    (hint : IntervalIntegrable (fun x => schur (L1 x) (LH x) (e x)) volume 0 1) {sM sM2 : ℝ}
    (h0 : S1 (0, f 0) = sM) (h1' : S1 (1, f 1) = sM2) :
    sM2 - sM = ∫ x in (0 : ℝ)..1, schur (L1 x) (LH x) (e x) := by
  rw [← h0, ← h1']
  exact identityH_ftc (fun x => S1 (x, f x)) _
    (fun x hx => hasDerivAt_tuned S1 SH f f' (L1 x) (LH x) (e x) x (hf x hx) (h1 x hx) (hH x hx) (htune x hx)
      (he x)) hint

/-- Control of `hasDerivAt_tuned`: the Schur term with a plus sign is not the derivative. With V = ℝ, Ŝ_H(λ, f) =
λ + f (∂_λ Ŝ_H = ∂_f Ŝ_H = 1, so f(λ) = −λ) and Ŝ₁(λ, f) = f: G = −1 (`schur`), while the plus sign gives +1, which
is not the derivative of λ ↦ Ŝ₁(λ, f(λ)) = −λ. -/
theorem hasDerivAt_tuned_control :
    ¬ HasDerivAt (fun μ : ℝ => (fun p : ℝ × ℝ => p.2) (μ, -μ))
      ((ContinuousLinearMap.snd ℝ ℝ ℝ) (1, 0) +
        (ContinuousLinearMap.snd ℝ ℝ ℝ) (0, (ContinuousLinearEquiv.refl ℝ ℝ).symm
          ((ContinuousLinearMap.fst ℝ ℝ ℝ + ContinuousLinearMap.snd ℝ ℝ ℝ) (1, 0)))) 0 := by
  intro h1
  have h2 : HasDerivAt (fun μ : ℝ => (fun p : ℝ × ℝ => p.2) (μ, -μ)) (-1 : ℝ) 0 := hasDerivAt_neg (0 : ℝ)
  have := h1.unique h2
  norm_num at this

end tuned

end

end DSS.OrderCounting
