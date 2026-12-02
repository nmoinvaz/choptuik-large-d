import DSS.DarbouxSigmaB
import DSS.Route3Weights

/-!
# P6 route 3: the interior r_j and its bound by CrTot (notes/P6_route3.md §10.1, B3 and B5; #1135)

The one-step model's increment splits as ΔR_j/K_ν = Σ_λ C_λ(j) ρ^λ_j + r_j (§10). With the background
X^{±1}_l = ∓i T^{±1}_l and the perturbation X^μ_l = p T^μ_l, the interior is (`route3_cancel.py`)

  r_j = −(1/T^ν_{j+1}) Σ_τ [c_j Σ_{i=3}^{j} g^τ_i s^τ_{j−i} + Σ_{i=3}^{j} g^τ_i X^{τ₃}_{j+1−i}
                            + (Σ_{0<l<j} X^{τ₁}_l X^{τ₂}_{j−l}) X^{τ₃}_0/(8(j + 1))],

with g^τ_i = Σ_{l<i} X^{τ₁}_l X^{τ₂}_{i−1−l}/(8i), s^τ_l = (2l + 1 + iλ_{τ₃}ω) X^{τ₃}_l and the sum over the triples τ
of labels whose sum is ν and of which exactly one is the perturbation (`trip`, `rint`). This file proves:

* B3's first sentence: the triples are the three of μ = ν − 2, the six of μ = ν and the three of μ = ν + 2
  (`trip_minus`, `trip_zero`, `trip_plus`);
* B5's grouping: |r_j| ≤ CrTot(n_τ, 2, ω, t₁, t₂, t₃, 1/j) ν P |p|/j² for real ω ≥ 0 with ω² ≤ 20, ν ≥ 3, |μ| ≤ ν + 2,
  j ≥ max(2ν, 10) and |ρ^μ_l| ≤ P for l ≤ j + 1 (`rint_le`), from the per-factor bound |X_l| ≤ K^{deg} t_l
  (`norm_X_le`, B2 and B3), the lapse sum (`norm_lapG_le`), the three sums of `remainder_sup` (`sumA`, `sumB`, `sumC`,
  after `DarbouxSigmaB`), B4 and the arithmetic of `arith` (with `PA_le`);
* at the physical ω: `rint_minus`, `rint_zero` and `rint_plus` (P = 1, 1 and `Psup`), which discharge the hypothesis
  `hr` of `tail_minus`, `tail_zero` and `tail_plus` (`tail_minus'`, `tail_zero'`, `tail_plus'`).

That the r_j of the one-step model is `rint` is proved in `Route3Split.lean` (`rintM_M3`, with the split ΔR_j/K_ν =
Σ_λ C_λ ρ^λ_j + r_j, `split_family`). Not proved here: the certified sups S_λ and the weight W of B6.

Controls, false statements proved false: `control_label_only`, `control_LWx`, `control_P_one` and `control_nu_one`.
-/

namespace DSS.Route3Interior

open Complex Finset DSS.Route3
open DSS.DarbouxSigmaB (gam PA PB PC)

noncomputable section

local notation "iv" => DSS.Route3.invk

/-! ## Route3's t: the bounds of `DarbouxSigmaB` -/

theorem t_zero (w : ℝ) : t w 0 = 1 := by simp [t]

theorem t_prod_le_k (w : ℝ) (hw : w ^ 2 ≤ 20) {k l n : ℕ} (hk : 1 ≤ k) (hkl : k ≤ l) (hln : l + k ≤ n) :
    t w l * t w (n - l) ≤ t w k * t w (n - k) := by
  simpa only [DarbouxSigmaB.t_eq] using DarbouxSigmaB.t_prod_le_k w hw hk hkl hln

theorem lapse (w : ℝ) (hw : w ^ 2 ≤ 20) (n : ℕ) :
    ∑ i ∈ range (n + 1), t w i * t w (n - i) ≤ (2 + t w 1) * t w n := by
  simpa only [DarbouxSigmaB.t_eq] using DarbouxSigmaB.lapse w hw n

theorem t_le_ratio (w : ℝ) {j k : ℕ} (hj : 1 ≤ j) (hk : k ≤ j) :
    t w (j - k) ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ (k + 1) * iv (1 / (j : ℝ)) k) := by
  simpa only [DarbouxSigmaB.t_eq] using DarbouxSigmaB.t_le_ratio w hj hk

theorem gam_pos (w : ℝ) : 0 < gam (t w 1) := by unfold gam; linarith [t_pos w 1]

theorem iv_pos {x : ℝ} (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10) (k : ℕ) (hk : k ≤ 10) : 0 < iv x k :=
  (invk_le x hx0 hx1 k hk).1

/-! ## The three sums of `remainder_sup`, in real terms -/

/-- γ t_{i−1}/i · L t_l with t_{i−1} ≤ B₁ and t_l ≤ B₂. -/
theorem piece (w : ℝ) {i l : ℕ} {L B1 B2 : ℝ} (hL : 0 ≤ L) (h1 : t w (i - 1) ≤ B1) (h2 : t w l ≤ B2) :
    gam (t w 1) * t w (i - 1) / i * (L * t w l) ≤ gam (t w 1) * B1 / i * (L * B2) := by
  have hg := gam_pos w
  have hB1 : 0 ≤ B1 := (t_pos w _).le.trans h1
  have ht := t_pos w l
  gcongr

/-- **𝒮^s.** Σ_{3≤i≤j} γ t_{i−1}/i (2(j − i) + 1 + Ω) t_{j−i} ≤ t_{j+1} x³ PA(Ω), x = 1/j, for Ω ≥ 0, j ≥ 10. -/
theorem sumA (w : ℝ) (hw : w ^ 2 ≤ 20) {Om : ℝ} (hOm : 0 ≤ Om) {j : ℕ} (hj : 10 ≤ j) :
    ∑ i ∈ Icc 3 j, gam (t w 1) * t w (i - 1) / i * ((2 * ((j - i : ℕ) : ℝ) + 1 + Om) * t w (j - i))
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PA Om (t w 1) (t w 2) (t w 3) (1 / j)) := by
  have hj1 : 1 ≤ j := by omega
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (j : ℝ) ≠ 0 := by positivity
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hx1 : 1 / (j : ℝ) ≤ 1 / 10 := one_div_le_one_div_of_le (by norm_num) hJ
  have hg := gam_pos w
  have i4 := iv_pos hx0 hx1 4 (by norm_num)
  have hT := t_pos w (j + 1)
  have ht3 := t_pos w 3
  set f : ℕ → ℝ := fun i => gam (t w 1) * t w (i - 1) / i * ((2 * ((j - i : ℕ) : ℝ) + 1 + Om) * t w (j - i))
    with hf
  have hL : ∀ n : ℕ, 0 ≤ 2 * (n : ℝ) + 1 + Om := fun n => add_nonneg (by positivity) hOm
  have hsplit : Icc 3 j = insert 3 (insert (j - 2) (insert (j - 1) (insert j (Icc 4 (j - 3))))) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  rw [hsplit, sum_insert (by simp; omega), sum_insert (by simp; omega), sum_insert (by simp; omega),
    sum_insert (by simp; omega)]
  -- i = 3
  have b1 : f 3 ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) / 3 * t w 2 * (2 - 5 * (1 / (j : ℝ)) + Om * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3)) := by
    refine (piece w (i := 3) (l := j - 3) (hL _) (B1 := t w 2) le_rfl
      (t_le_ratio w (k := 3) hj1 (by omega))).trans (le_of_eq ?_)
    rw [Nat.cast_sub (by omega : 3 ≤ j)]; push_cast; field_simp; ring
  -- i = j − 2
  have b2 : f (j - 2) ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) * (5 + Om) * t w 2 * (1 / (j : ℝ) * (1 / (j : ℝ)) / (1 - 2 * (1 / (j : ℝ))))
        * iv (1 / (j : ℝ)) 3)) := by
    have hl : t w (j - (j - 2)) ≤ t w 2 := le_of_eq (by rw [show j - (j - 2) = 2 by omega])
    have hr := t_le_ratio w (k := 3) hj1 (by omega)
    rw [show j - 3 = j - 2 - 1 by omega] at hr
    refine (piece w (i := j - 2) (l := j - (j - 2)) (hL _) hr hl).trans (le_of_eq ?_)
    have h2 : (j : ℝ) - 2 ≠ 0 := by linarith
    rw [show j - (j - 2) = 2 by omega, Nat.cast_sub (by omega : 2 ≤ j)]; push_cast; field_simp; ring
  -- i = j − 1
  have b3 : f (j - 1) ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) * (3 + Om) * t w 1 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2)) := by
    have hl : t w (j - (j - 1)) ≤ t w 1 := le_of_eq (by rw [show j - (j - 1) = 1 by omega])
    have hr := t_le_ratio w (k := 2) hj1 (by omega)
    rw [show j - 2 = j - 1 - 1 by omega] at hr
    refine (piece w (i := j - 1) (l := j - (j - 1)) (hL _) hr hl).trans (le_of_eq ?_)
    have h2 : (j : ℝ) - 1 ≠ 0 := by linarith
    rw [show j - (j - 1) = 1 by omega, Nat.cast_sub (by omega : 1 ≤ j)]; push_cast; field_simp; ring
  -- i = j
  have b4 : f j ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * (1 + Om) * iv (1 / (j : ℝ)) 1)) := by
    have hl : t w (j - j) ≤ 1 := le_of_eq (by rw [Nat.sub_self, t_zero])
    have hr := t_le_ratio w (k := 1) hj1 (by omega)
    refine (piece w (i := j) (l := j - j) (hL _) hr hl).trans (le_of_eq ?_)
    rw [Nat.sub_self]; push_cast; field_simp; ring
  -- 4 ≤ i ≤ j − 3: j − 6 terms, each at most γ t₃ t_{j−4} (2j + Ω)/4
  have b5 : ∑ i ∈ Icc 4 (j - 3), f i ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) / 4 * (2 + Om * (1 / (j : ℝ))) * (1 - 6 * (1 / (j : ℝ))) * t w 3 * iv (1 / (j : ℝ)) 4)) := by
    have hr := t_le_ratio w (k := 4) hj1 (by omega)
    set c : ℝ := gam (t w 1) * (t w 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (4 + 1) * iv (1 / (j : ℝ)) 4)))
      * ((2 * j + Om) / 4) with hc
    refine (sum_le_card_nsmul _ _ c fun i hi => ?_).trans (le_of_eq ?_)
    · simp only [mem_Icc] at hi
      have hi4 : (4 : ℝ) ≤ i := by exact_mod_cast hi.1
      have hij : (i : ℝ) + 3 ≤ j := by exact_mod_cast (by omega : i + 3 ≤ j)
      have hp := t_prod_le_k w hw (k := 3) (l := i - 1) (n := j - 1) (by norm_num) (by omega) (by omega)
      rw [show j - 1 - (i - 1) = j - i by omega, show j - 1 - 3 = j - 4 by omega] at hp
      have hq : (2 * ((j - i : ℕ) : ℝ) + 1 + Om) / i ≤ (2 * j + Om) / 4 := by
        rw [Nat.cast_sub (by omega : i ≤ j), div_le_div_iff₀ (by linarith) (by norm_num)]
        nlinarith
      have hq0 : 0 ≤ (2 * ((j - i : ℕ) : ℝ) + 1 + Om) / i := div_nonneg (hL _) (by positivity)
      have e : f i = gam (t w 1) * (t w (i - 1) * t w (j - i)) * ((2 * ((j - i : ℕ) : ℝ) + 1 + Om) / i) := by
        rw [hf]; ring
      rw [e, hc]
      exact mul_le_mul (mul_le_mul_of_nonneg_left (hp.trans (mul_le_mul_of_nonneg_left hr ht3.le)) hg.le) hq hq0
        (mul_pos hg (mul_pos ht3 (mul_pos hT (mul_pos (by positivity) i4)))).le
    · rw [Nat.card_Icc, nsmul_eq_mul, show j - 3 + 1 - 4 = j - 6 by omega, Nat.cast_sub (by omega : 6 ≤ j), hc]
      push_cast; field_simp
  have e : t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PA Om (t w 1) (t w 2) (t w 3) (1 / j))
      = t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) / 3 * t w 2 * (2 - 5 * (1 / (j : ℝ)) + Om * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) / 4 * (2 + Om * (1 / (j : ℝ))) * (1 - 6 * (1 / (j : ℝ))) * t w 3 * iv (1 / (j : ℝ)) 4))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) * (5 + Om) * t w 2 * (1 / (j : ℝ) * (1 / (j : ℝ)) / (1 - 2 * (1 / (j : ℝ))))
            * iv (1 / (j : ℝ)) 3))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) * (3 + Om) * t w 1 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * (1 + Om) * iv (1 / (j : ℝ)) 1)) := by
    rw [PA]; ring
  simp only [hf] at b1 b2 b3 b4 b5
  rw [e]
  linarith

/-- γ t_{i−1}/i · t_l with t_{i−1} ≤ B₁ and t_l ≤ B₂. -/
theorem piece' (w : ℝ) {i l : ℕ} {B1 B2 : ℝ} (h1 : t w (i - 1) ≤ B1) (h2 : t w l ≤ B2) :
    gam (t w 1) * t w (i - 1) / i * t w l ≤ gam (t w 1) * B1 / i * B2 := by
  have hg := gam_pos w
  have hB1 : 0 ≤ B1 := (t_pos w _).le.trans h1
  have ht := t_pos w l
  gcongr

/-- **𝒮^d.** Σ_{3≤i≤j} γ t_{i−1}/i t_{j+1−i} ≤ t_{j+1} x³ PB, x = 1/j, for j ≥ 10. -/
theorem sumB (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    ∑ i ∈ Icc 3 j, gam (t w 1) * t w (i - 1) / i * t w (j + 1 - i)
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PB (t w 1) (t w 2) (t w 3) (1 / j)) := by
  have hj1 : 1 ≤ j := by omega
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (j : ℝ) ≠ 0 := by positivity
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hx1 : 1 / (j : ℝ) ≤ 1 / 10 := one_div_le_one_div_of_le (by norm_num) hJ
  have hg := gam_pos w
  have i3 := iv_pos hx0 hx1 3 (by norm_num)
  have hT := t_pos w (j + 1)
  have ht3 := t_pos w 3
  set f : ℕ → ℝ := fun i => gam (t w 1) * t w (i - 1) / i * t w (j + 1 - i) with hf
  have hsplit : Icc 3 j = insert 3 (insert (j - 1) (insert j (Icc 4 (j - 2)))) := by
    ext i; simp only [mem_insert, mem_Icc]; omega
  rw [hsplit, sum_insert (by simp; omega), sum_insert (by simp; omega), sum_insert (by simp; omega)]
  -- i = 3
  have b1 : f 3 ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) / 3 * t w 2 * iv (1 / (j : ℝ)) 2)) := by
    have hr := t_le_ratio w (k := 2) hj1 (by omega)
    rw [show j - 2 = j + 1 - 3 by omega] at hr
    refine (piece' w (i := 3) (l := j + 1 - 3) (B1 := t w 2) le_rfl hr).trans (le_of_eq ?_)
    push_cast; field_simp
  -- i = j − 1
  have b2 : f (j - 1) ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) * t w 2 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2)) := by
    have hr := t_le_ratio w (k := 2) hj1 (by omega)
    rw [show j - 2 = j - 1 - 1 by omega] at hr
    have hl : t w (j + 1 - (j - 1)) ≤ t w 2 := le_of_eq (by rw [show j + 1 - (j - 1) = 2 by omega])
    refine (piece' w (i := j - 1) (l := j + 1 - (j - 1)) hr hl).trans (le_of_eq ?_)
    have h2 : (j : ℝ) - 1 ≠ 0 := by linarith
    rw [Nat.cast_sub (by omega : 1 ≤ j)]; push_cast; field_simp
  -- i = j
  have b3 : f j ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * t w 1 * iv (1 / (j : ℝ)) 1)) := by
    have hr := t_le_ratio w (k := 1) hj1 (by omega)
    have hl : t w (j + 1 - j) ≤ t w 1 := le_of_eq (by rw [show j + 1 - j = 1 by omega])
    refine (piece' w (i := j) (l := j + 1 - j) hr hl).trans (le_of_eq ?_)
    generalize iv (1 / (j : ℝ)) 1 = I1
    simp only [Nat.reduceAdd]; field_simp
  -- 4 ≤ i ≤ j − 2: j − 5 terms, each at most γ t₃ t_{j−3}/4
  have b4 : ∑ i ∈ Icc 4 (j - 2), f i ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (gam (t w 1) / 4 * t w 3 * (1 - 5 * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3)) := by
    have hr := t_le_ratio w (k := 3) hj1 (by omega)
    set c : ℝ := gam (t w 1) * (t w 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (3 + 1) * iv (1 / (j : ℝ)) 3)))
      * (1 / 4) with hc
    refine (sum_le_card_nsmul _ _ c fun i hi => ?_).trans (le_of_eq ?_)
    · simp only [mem_Icc] at hi
      have hi4 : (4 : ℝ) ≤ i := by exact_mod_cast hi.1
      have hp := t_prod_le_k w hw (k := 3) (l := i - 1) (n := j) (by norm_num) (by omega) (by omega)
      rw [show j - (i - 1) = j + 1 - i by omega] at hp
      have e : f i = gam (t w 1) * (t w (i - 1) * t w (j + 1 - i)) * (1 / i) := by rw [hf]; ring
      rw [e, hc]
      exact mul_le_mul (mul_le_mul_of_nonneg_left (hp.trans (mul_le_mul_of_nonneg_left hr ht3.le)) hg.le)
        (one_div_le_one_div_of_le (by norm_num) hi4) (by positivity)
        (mul_pos hg (mul_pos ht3 (mul_pos hT (mul_pos (by positivity) i3)))).le
    · rw [Nat.card_Icc, nsmul_eq_mul, show j - 2 + 1 - 4 = j - 5 by omega, Nat.cast_sub (by omega : 5 ≤ j), hc]
      push_cast; field_simp
  have e : t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PB (t w 1) (t w 2) (t w 3) (1 / j))
      = t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) / 3 * t w 2 * iv (1 / (j : ℝ)) 2))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) / 4 * t w 3 * (1 - 5 * (1 / (j : ℝ))) * iv (1 / (j : ℝ)) 3))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * (gam (t w 1) * t w 2 * (1 / (j : ℝ) / (1 - 1 / (j : ℝ))) * iv (1 / (j : ℝ)) 2))
        + t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * (gam (t w 1) * t w 1 * iv (1 / (j : ℝ)) 1)) := by
    rw [PB]; ring
  simp only [hf] at b1 b2 b3 b4
  rw [e]
  linarith

/-- **The interior of g_{j+1}.** 3/(8(j + 1)) Σ_{0<l<j} t_l t_{j−l} ≤ t_{j+1} x³ PC, x = 1/j, for j ≥ 10. -/
theorem sumC (w : ℝ) (hw : w ^ 2 ≤ 20) {j : ℕ} (hj : 10 ≤ j) :
    3 / (8 * ((j : ℝ) + 1)) * ∑ l ∈ Ioo 0 j, t w l * t w (j - l)
      ≤ t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PC (t w 1) (t w 2) (1 / j)) := by
  have hj1 : 1 ≤ j := by omega
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (j : ℝ) ≠ 0 := by positivity
  have hJ1 : (j : ℝ) + 1 ≠ 0 := by positivity
  set S := ∑ l ∈ Ioo 0 j, t w l * t w (j - l) with hS
  have hsplit : Ioo 0 j = insert 1 (insert (j - 1) (Icc 2 (j - 2))) := by
    ext i; simp only [mem_insert, mem_Ioo, mem_Icc]; omega
  have hS2 : S ≤ 2 * t w 1 * t w (j - 1) + ((j : ℝ) - 3) * (t w 2 * t w (j - 2)) := by
    rw [hS, hsplit, sum_insert (by simp; omega), sum_insert (by simp; omega), show j - (j - 1) = 1 by omega]
    have hc := sum_le_card_nsmul (Icc 2 (j - 2)) (fun l => t w l * t w (j - l)) (t w 2 * t w (j - 2))
      fun l hl => by
        simp only [mem_Icc] at hl
        exact t_prod_le_k w hw (k := 2) (l := l) (n := j) (by norm_num) hl.1 (by omega)
    rw [Nat.card_Icc, nsmul_eq_mul, show j - 2 + 1 - 2 = j - 3 by omega, Nat.cast_sub (by omega : 3 ≤ j)] at hc
    push_cast at hc
    linarith
  have r1 := t_le_ratio w (k := 1) hj1 (by omega)
  have r2 := t_le_ratio w (k := 2) hj1 (by omega)
  have ht1 := t_pos w 1
  have ht2 := t_pos w 2
  have hj3 : (0 : ℝ) ≤ (j : ℝ) - 3 := by linarith
  have q1 := mul_le_mul_of_nonneg_left r1 (by positivity : (0 : ℝ) ≤ 2 * t w 1)
  have q2 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left r2 ht2.le) hj3
  have h3a : (0 : ℝ) ≤ 3 / (8 * ((j : ℝ) + 1)) := by positivity
  calc 3 / (8 * ((j : ℝ) + 1)) * S
      ≤ 3 / (8 * ((j : ℝ) + 1)) * (2 * t w 1 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (1 + 1) * iv (1 / (j : ℝ)) 1))
          + ((j : ℝ) - 3) * (t w 2 * (t w (j + 1) * ((1 / (j : ℝ)) ^ (2 + 1) * iv (1 / (j : ℝ)) 2)))) :=
        mul_le_mul_of_nonneg_left (by linarith) h3a
    _ = _ := by
      rw [PC]; generalize iv (1 / (j : ℝ)) 1 = I1; generalize iv (1 / (j : ℝ)) 2 = I2
      simp only [Nat.reduceAdd]; field_simp

/-! ## The interior r_j -/

/-- The labels λ of the three families: the background ±1 and the perturbation μ. -/
def lab (mu : ℝ) : Fin 3 → ℝ := ![1, -1, mu]

/-- The amplitudes: X^{±1}_l = ∓i T^{±1}_l and X^μ_l = p T^μ_l. -/
def amp (p : ℂ) : Fin 3 → ℂ := ![-I, I, p]

/-- The degree of each family in the perturbation. -/
def deg : Fin 3 → ℕ := ![0, 0, 1]

/-- X^{(i)}_l = amp_i T^{λ_i}_l. -/
def X (w mu : ℝ) (p : ℂ) (i : Fin 3) (l : ℕ) : ℂ := amp p i * T w (lab mu i) l

/-- g_m = Σ_{l<m} u_l v_{m−1−l}/(8m). -/
def lapG (u v : ℕ → ℂ) (m : ℕ) : ℂ := (∑ l ∈ range m, u l * v (m - 1 - l)) / (8 * m)

/-- One triple's bracket: c Σ_{3≤i≤j} g_i (2(j − i) + 1 + iλω) z_{j−i} + Σ_{3≤i≤j} g_i z_{j+1−i}
+ (Σ_{0<l<j} u_l v_{j−l}) z_0/(8(j + 1)). -/
def bI (c : ℂ) (w lr : ℝ) (u v z : ℕ → ℂ) (j : ℕ) : ℂ :=
  c * ∑ i ∈ Icc 3 j, lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))
    + ∑ i ∈ Icc 3 j, lapG u v i * z (j + 1 - i)
    + (∑ l ∈ Ioo 0 j, u l * v (j - l)) / (8 * ((j : ℂ) + 1)) * z 0

/-- The triples of families whose labels sum to ν, linear in the perturbation. -/
def trip (nu mu : ℝ) : Finset (Fin 3 × Fin 3 × Fin 3) :=
  univ.filter fun τ => lab mu τ.1 + lab mu τ.2.1 + lab mu τ.2.2 = nu ∧ deg τ.1 + deg τ.2.1 + deg τ.2.2 = 1

/-- r_j = −(1/T^ν_{j+1}) Σ_τ bracket_τ, with c = c^ν_j. -/
def rint (w nu mu : ℝ) (p : ℂ) (j : ℕ) : ℂ :=
  -(∑ τ ∈ trip nu mu, bI (cj w nu j) w (lab mu τ.2.2) (X w mu p τ.1) (X w mu p τ.2.1) (X w mu p τ.2.2) j)
    / T w nu (j + 1)

/-! ## The norms of the factors -/

/-- **B2 and B3 per factor.** |X^{(i)}_l| ≤ K^{deg i} t_l for l ≤ N, K = |p| P |T^ν_N|/t_N, given |ρ^μ_l| ≤ P for
l ≤ N and |ν| ≥ 1. -/
theorem norm_X_le (w nu mu P : ℝ) (p : ℂ) (hnu : 1 ≤ |nu|) {N : ℕ} (hP : ∀ l ≤ N, ‖rho w mu nu l‖ ≤ P)
    (i : Fin 3) {l : ℕ} (hl : l ≤ N) :
    ‖X w mu p i l‖ ≤ (‖p‖ * P * ‖T w nu N‖ / t w N) ^ deg i * t w l := by
  fin_cases i
  · simp [X, amp, lab, deg, norm_T_pm w 1 (by norm_num)]
  · simp [X, amp, lab, deg, norm_T_pm w (-1) (by norm_num)]
  · simp only [X, amp, lab, deg]
    simp only [Fin.reduceFinMk, Matrix.cons_val, pow_one]
    have hTN : 0 < ‖T w nu N‖ := norm_pos_iff.2 (T_ne w nu N)
    have htN := t_pos w N
    have hr := B3_ratio w nu hnu hl
    rw [div_le_iff₀ hTN] at hr
    have hP0 : 0 ≤ P := (norm_nonneg _).trans (hP l hl)
    rw [norm_mul, norm_T_rho w mu nu l]
    calc ‖p‖ * (‖rho w mu nu l‖ * ‖T w nu l‖) ≤ ‖p‖ * (P * (t w l / t w N * ‖T w nu N‖)) := by
          gcongr; exact hP l hl
      _ = ‖p‖ * P * ‖T w nu N‖ / t w N * t w l := by field_simp

/-- **The lapse sum.** |g_m| ≤ k_u k_v γ t_{m−1}/(3m) for m ≥ 1, given |u_l| ≤ k_u t_l and |v_l| ≤ k_v t_l for l < m. -/
theorem norm_lapG_le (w : ℝ) (hw : w ^ 2 ≤ 20) {u v : ℕ → ℂ} {ku kv : ℝ} {m : ℕ} (hm : 1 ≤ m)
    (hu : ∀ l < m, ‖u l‖ ≤ ku * t w l) (hv : ∀ l < m, ‖v l‖ ≤ kv * t w l) (hku : 0 ≤ ku) (hkv : 0 ≤ kv) :
    ‖lapG u v m‖ ≤ ku * kv * (gam (t w 1) * t w (m - 1) / m) / 3 := by
  have hm' : (0 : ℝ) < m := by exact_mod_cast hm
  have h8 : ‖(8 * (m : ℂ))‖ = 8 * m := by
    rw [show (8 * (m : ℂ)) = ((8 * m : ℝ) : ℂ) by push_cast; ring, Complex.norm_real,
      Real.norm_of_nonneg (by positivity)]
  have hl := lapse w hw (m - 1)
  rw [Nat.sub_add_cancel hm] at hl
  have hS : ‖∑ l ∈ range m, u l * v (m - 1 - l)‖ ≤ ku * kv * ((2 + t w 1) * t w (m - 1)) := by
    refine (norm_sum_le _ _).trans ?_
    calc ∑ l ∈ range m, ‖u l * v (m - 1 - l)‖ ≤ ∑ l ∈ range m, ku * kv * (t w l * t w (m - 1 - l)) := by
          refine sum_le_sum fun l hl' => ?_
          have hl'' := mem_range.1 hl'
          rw [norm_mul]
          calc ‖u l‖ * ‖v (m - 1 - l)‖ ≤ (ku * t w l) * (kv * t w (m - 1 - l)) :=
                mul_le_mul (hu l hl'') (hv _ (by omega)) (norm_nonneg _) (mul_nonneg hku (t_pos w l).le)
            _ = _ := by ring
      _ = ku * kv * ∑ l ∈ range m, t w l * t w (m - 1 - l) := by rw [mul_sum]
      _ ≤ ku * kv * ((2 + t w 1) * t w (m - 1)) := by gcongr
  rw [lapG, norm_div, h8, div_le_iff₀ (by positivity)]
  refine hS.trans (le_of_eq ?_)
  unfold gam; field_simp

/-- **One triple.** |bracket| ≤ k_u k_v k_z/3 · t_{j+1} x³ (c̄ PA((ν + 2)ω) + PB + PC), x = 1/j, for j ≥ 10, |c| ≤ c̄,
|λ| ≤ ν + 2 and |u_l| ≤ k_u t_l, |v_l| ≤ k_v t_l, |z_l| ≤ k_z t_l for l ≤ j (B4 and the three sums). -/
theorem norm_bI_le (w : ℝ) (hw0 : 0 ≤ w) (hw : w ^ 2 ≤ 20) {c : ℂ} {cb : ℝ} (hc : ‖c‖ ≤ cb) {lr nu : ℝ}
    (hlr : |lr| ≤ nu + 2) {u v z : ℕ → ℂ} {ku kv kz : ℝ} {j : ℕ} (hj : 10 ≤ j)
    (hu : ∀ l ≤ j, ‖u l‖ ≤ ku * t w l) (hv : ∀ l ≤ j, ‖v l‖ ≤ kv * t w l) (hz : ∀ l ≤ j, ‖z l‖ ≤ kz * t w l) :
    ‖bI c w lr u v z j‖ ≤ ku * kv * kz / 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ 3
      * (cb * PA ((nu + 2) * w) (t w 1) (t w 2) (t w 3) (1 / j) + PB (t w 1) (t w 2) (t w 3) (1 / j)
        + PC (t w 1) (t w 2) (1 / j)))) := by
  have k0 : ∀ {f : ℕ → ℂ} {k : ℝ}, (∀ l ≤ j, ‖f l‖ ≤ k * t w l) → 0 ≤ k := fun h => by
    have := h 0 (Nat.zero_le _); rw [t_zero, mul_one] at this; exact (norm_nonneg _).trans this
  have hku := k0 hu
  have hkv := k0 hv
  have hkz := k0 hz
  have hcb : 0 ≤ cb := (norm_nonneg _).trans hc
  have hOm : 0 ≤ (nu + 2) * w := mul_nonneg ((abs_nonneg lr).trans hlr) hw0
  have hk : 0 ≤ ku * kv * kz / 3 := by positivity
  have hg : ∀ i ∈ Icc 3 j, ‖lapG u v i‖ ≤ ku * kv * (gam (t w 1) * t w (i - 1) / i) / 3 := fun i hi => by
    have hi' := mem_Icc.1 hi
    exact norm_lapG_le w hw (by omega) (fun l hl => hu l (by omega)) (fun l hl => hv l (by omega)) hku hkv
  have hg0 : ∀ i ∈ Icc 3 j, 0 ≤ ku * kv * (gam (t w 1) * t w (i - 1) / i) / 3 :=
    fun i hi => (norm_nonneg _).trans (hg i hi)
  have T1 : ‖c * ∑ i ∈ Icc 3 j, lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))‖
      ≤ cb * (ku * kv * kz / 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PA ((nu + 2) * w) (t w 1) (t w 2) (t w 3)
        (1 / j)))) := by
    rw [norm_mul]
    refine mul_le_mul hc ((norm_sum_le _ _).trans ?_) (norm_nonneg _) hcb
    calc ∑ i ∈ Icc 3 j, ‖lapG u v i * ((2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I) * z (j - i))‖
        ≤ ∑ i ∈ Icc 3 j, ku * kv * kz / 3
          * (gam (t w 1) * t w (i - 1) / i * ((2 * ((j - i : ℕ) : ℝ) + 1 + (nu + 2) * w) * t w (j - i))) := by
          refine sum_le_sum fun i hi => ?_
          rw [norm_mul, norm_mul]
          have hL : 0 ≤ 2 * ((j - i : ℕ) : ℝ) + 1 + (nu + 2) * w := by positivity
          calc ‖lapG u v i‖ * (‖(2 * ((j - i : ℕ) : ℂ) + 1 + lr * w * I)‖ * ‖z (j - i)‖)
              ≤ ku * kv * (gam (t w 1) * t w (i - 1) / i) / 3
                * ((2 * ((j - i : ℕ) : ℝ) + 1 + (nu + 2) * w) * (kz * t w (j - i))) :=
                mul_le_mul (hg i hi) (mul_le_mul (B4_s w lr nu (j - i) hw0 hlr) (hz _ (by omega))
                  (norm_nonneg _) hL) (by positivity) (hg0 i hi)
            _ = _ := by ring
      _ = ku * kv * kz / 3 * ∑ i ∈ Icc 3 j,
          gam (t w 1) * t w (i - 1) / i * ((2 * ((j - i : ℕ) : ℝ) + 1 + (nu + 2) * w) * t w (j - i)) := by
          rw [mul_sum]
      _ ≤ _ := mul_le_mul_of_nonneg_left (sumA w hw hOm hj) hk
  have T2 : ‖∑ i ∈ Icc 3 j, lapG u v i * z (j + 1 - i)‖
      ≤ ku * kv * kz / 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PB (t w 1) (t w 2) (t w 3) (1 / j))) := by
    refine (norm_sum_le _ _).trans ?_
    calc ∑ i ∈ Icc 3 j, ‖lapG u v i * z (j + 1 - i)‖
        ≤ ∑ i ∈ Icc 3 j, ku * kv * kz / 3 * (gam (t w 1) * t w (i - 1) / i * t w (j + 1 - i)) := by
          refine sum_le_sum fun i hi => ?_
          have hi' := mem_Icc.1 hi
          rw [norm_mul]
          calc ‖lapG u v i‖ * ‖z (j + 1 - i)‖
              ≤ ku * kv * (gam (t w 1) * t w (i - 1) / i) / 3 * (kz * t w (j + 1 - i)) :=
                mul_le_mul (hg i hi) (hz _ (by omega)) (norm_nonneg _) (hg0 i hi)
            _ = _ := by ring
      _ = ku * kv * kz / 3 * ∑ i ∈ Icc 3 j, gam (t w 1) * t w (i - 1) / i * t w (j + 1 - i) := by rw [mul_sum]
      _ ≤ _ := mul_le_mul_of_nonneg_left (sumB w hw hj) hk
  have T3 : ‖(∑ l ∈ Ioo 0 j, u l * v (j - l)) / (8 * ((j : ℂ) + 1)) * z 0‖
      ≤ ku * kv * kz / 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ 3 * PC (t w 1) (t w 2) (1 / j))) := by
    have h8 : ‖(8 * ((j : ℂ) + 1))‖ = 8 * ((j : ℝ) + 1) := by
      rw [show (8 * ((j : ℂ) + 1)) = ((8 * ((j : ℝ) + 1) : ℝ) : ℂ) by push_cast; ring, Complex.norm_real,
        Real.norm_of_nonneg (by positivity)]
    have hS : ‖∑ l ∈ Ioo 0 j, u l * v (j - l)‖ ≤ ku * kv * ∑ l ∈ Ioo 0 j, t w l * t w (j - l) := by
      refine (norm_sum_le _ _).trans ?_
      rw [mul_sum]
      refine sum_le_sum fun l hl => ?_
      have hl' := mem_Ioo.1 hl
      rw [norm_mul]
      calc ‖u l‖ * ‖v (j - l)‖ ≤ (ku * t w l) * (kv * t w (j - l)) :=
            mul_le_mul (hu l (by omega)) (hv _ (by omega)) (norm_nonneg _) (mul_nonneg hku (t_pos w l).le)
        _ = _ := by ring
    have hz0 := hz 0 (Nat.zero_le _)
    rw [t_zero, mul_one] at hz0
    have hC := sumC w hw hj
    rw [norm_mul, norm_div, h8]
    calc ‖∑ l ∈ Ioo 0 j, u l * v (j - l)‖ / (8 * ((j : ℝ) + 1)) * ‖z 0‖
        ≤ ku * kv * (∑ l ∈ Ioo 0 j, t w l * t w (j - l)) / (8 * ((j : ℝ) + 1)) * kz := by
          have hSt : 0 ≤ ∑ l ∈ Ioo 0 j, t w l * t w (j - l) :=
            sum_nonneg fun l _ => (mul_pos (t_pos w l) (t_pos w _)).le
          refine mul_le_mul (by gcongr) hz0 (norm_nonneg _)
            (div_nonneg (mul_nonneg (mul_nonneg hku hkv) hSt) (by positivity))
      _ = ku * kv * kz / 3 * (3 / (8 * ((j : ℝ) + 1)) * ∑ l ∈ Ioo 0 j, t w l * t w (j - l)) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left hC hk
  refine (norm_add_le _ _).trans ((add_le_add (norm_add_le _ _) T3).trans ?_)
  refine (add_le_add (add_le_add T1 T2) le_rfl).trans (le_of_eq ?_)
  ring


/-! ## The triples (B3's first sentence) -/

theorem mem_trip {nu mu : ℝ} {τ : Fin 3 × Fin 3 × Fin 3} :
    τ ∈ trip nu mu ↔ lab mu τ.1 + lab mu τ.2.1 + lab mu τ.2.2 = nu ∧ deg τ.1 + deg τ.2.1 + deg τ.2.2 = 1 := by
  simp [trip]

/-- **B3, μ = ν − 2.** The triples are (+1, +1, ν − 2) in its three orders. -/
theorem trip_minus (nu : ℝ) : trip nu (nu - 2) = {(0, 0, 2), (0, 2, 0), (2, 0, 0)} := by
  ext ⟨a, b, c⟩
  rw [mem_trip]
  fin_cases a <;> fin_cases b <;> fin_cases c <;> simp [lab, deg] <;> first | ring1 | (intro h; linarith)

/-- **B3, μ = ν.** The triples are (+1, −1, ν) in its six orders. -/
theorem trip_zero (nu : ℝ) : trip nu nu = {(0, 1, 2), (1, 0, 2), (0, 2, 1), (1, 2, 0), (2, 0, 1), (2, 1, 0)} := by
  ext ⟨a, b, c⟩
  rw [mem_trip]
  fin_cases a <;> fin_cases b <;> fin_cases c <;> simp [lab, deg] <;> first | ring1 | (intro h; linarith)

/-- **B3, μ = ν + 2.** The triples are (−1, −1, ν + 2) in its three orders. -/
theorem trip_plus (nu : ℝ) : trip nu (nu + 2) = {(1, 1, 2), (1, 2, 1), (2, 1, 1)} := by
  ext ⟨a, b, c⟩
  rw [mem_trip]
  fin_cases a <;> fin_cases b <;> fin_cases c <;> simp [lab, deg] <;> first | ring1 | (intro h; linarith)

theorem card_trip_minus (nu : ℝ) : (trip nu (nu - 2)).card = 3 := by rw [trip_minus]; decide

theorem card_trip_zero (nu : ℝ) : (trip nu nu).card = 6 := by rw [trip_zero]; decide

theorem card_trip_plus (nu : ℝ) : (trip nu (nu + 2)).card = 3 := by rw [trip_plus]; decide

/-! ## B5: the grouping into CrTot -/

/-- PA(Ω) ≤ 3(A(L) + g(1 + Ω) I₁) for Ωx ≤ L, with A of `CrTot` at LWx = L and g = (2 + t₁)/8. -/
theorem PA_le {om x t1 t2 t3 L : ℝ} (h1 : 0 < t1) (h2 : 0 < t2) (h3 : 0 < t3) (hx0 : 0 ≤ x)
    (hx1 : x ≤ 1 / 10) (hL : om * x ≤ L) :
    PA om t1 t2 t3 x ≤ 3 * ((2 + t1) / 8 / 3 * t2 * (2 - 5 * x + L) * iv x 3
      + (2 + t1) / 8 / 4 * t3 * (2 + L) * (1 - 6 * x) * iv x 4
      + (2 + t1) / 8 * t2 * (5 * x + L) * x / (1 - 2 * x) * iv x 3
      + (2 + t1) / 8 * t1 * (3 * x + L) / (1 - x) * iv x 2 + (2 + t1) / 8 * (1 + om) * iv x 1) := by
  have i2 := (invk_le x hx0 hx1 2 (by norm_num)).1
  have i3 := (invk_le x hx0 hx1 3 (by norm_num)).1
  have i4 := (invk_le x hx0 hx1 4 (by norm_num)).1
  have s6 : 0 ≤ 1 - 6 * x := by linarith
  have s2 : 0 < 1 - 2 * x := by linarith
  have s1 : 0 < 1 - x := by linarith
  have hQ : 0 ≤ (2 + t1) / 8 * t2 * iv x 3 + 3 * ((2 + t1) / 8) / 4 * t3 * iv x 4 * (1 - 6 * x)
      + 3 * ((2 + t1) / 8) * t2 * x / (1 - 2 * x) * iv x 3 + 3 * ((2 + t1) / 8) * t1 / (1 - x) * iv x 2 := by
    positivity
  have hd : 0 ≤ L - om * x := by linarith
  have e : 3 * ((2 + t1) / 8 / 3 * t2 * (2 - 5 * x + L) * iv x 3
      + (2 + t1) / 8 / 4 * t3 * (2 + L) * (1 - 6 * x) * iv x 4
      + (2 + t1) / 8 * t2 * (5 * x + L) * x / (1 - 2 * x) * iv x 3
      + (2 + t1) / 8 * t1 * (3 * x + L) / (1 - x) * iv x 2 + (2 + t1) / 8 * (1 + om) * iv x 1)
      - PA om t1 t2 t3 x = (L - om * x) * ((2 + t1) / 8 * t2 * iv x 3
        + 3 * ((2 + t1) / 8) / 4 * t3 * iv x 4 * (1 - 6 * x)
        + 3 * ((2 + t1) / 8) * t2 * x / (1 - 2 * x) * iv x 3 + 3 * ((2 + t1) / 8) * t1 / (1 - x) * iv x 2) := by
    unfold PA gam; ring
  nlinarith [mul_nonneg hd hQ]

/-- **B5's arithmetic.** x³(c̄ PA((ν + 2)ω) + PB + PC)/3 ≤ CrTot(1, 2, ω, t₁, t₂, t₃, x) ν x² at x = 1/j, with
c̄ = B4's bound at κ = 2, for ω ≥ 0, ν ≥ 3 and j ≥ max(2ν, 10). The step (ν + 2)ωx ≤ (1/2 + 2x)ω = LWx uses 2ν ≤ j,
and ν/3 ≥ 1 covers the remaining terms. -/
theorem arith (w nu : ℝ) (hw0 : 0 ≤ w) (hnu : 3 ≤ nu) {j : ℕ} (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    (1 / (j : ℝ)) ^ 3 * ((2 + 2 * (1 / (j : ℝ)) + w / 2) / (4 * (1 + 1 / (j : ℝ)))
        * PA ((nu + 2) * w) (t w 1) (t w 2) (t w 3) (1 / j) + PB (t w 1) (t w 2) (t w 3) (1 / j)
        + PC (t w 1) (t w 2) (1 / j)) / 3
      ≤ CrTot 1 2 w (t w 1) (t w 2) (t w 3) (1 / j) * nu / (j : ℝ) ^ 2 := by
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (0 : ℝ) < j := by linarith
  have hx0 : 0 ≤ 1 / (j : ℝ) := by positivity
  have hx1 : 1 / (j : ℝ) ≤ 1 / 10 := one_div_le_one_div_of_le (by norm_num) hJ
  have hnx : (nu + 2) * w * (1 / (j : ℝ)) ≤ (1 / 2 + 2 * (1 / (j : ℝ))) * w := by
    have : nu * (1 / (j : ℝ)) ≤ 1 / 2 := by rw [mul_one_div, div_le_iff₀ hJ0]; linarith
    nlinarith
  rw [div_eq_mul_inv _ ((j : ℝ) ^ 2), show ((j : ℝ) ^ 2)⁻¹ = (1 / (j : ℝ)) ^ 2 by rw [one_div, inv_pow]]
  have hPA := PA_le (t_pos w 1) (t_pos w 2) (t_pos w 3) hx0 hx1 hnx
  have h1 := t_pos w 1
  have h2 := t_pos w 2
  have h3 := t_pos w 3
  generalize 1 / (j : ℝ) = x at *
  generalize t w 1 = t1 at *
  generalize t w 2 = t2 at *
  generalize t w 3 = t3 at *
  have i1 := (invk_le x hx0 hx1 1 (by norm_num)).1
  have i2 := (invk_le x hx0 hx1 2 (by norm_num)).1
  have i3 := (invk_le x hx0 hx1 3 (by norm_num)).1
  have i4 := (invk_le x hx0 hx1 4 (by norm_num)).1
  have s6 : 0 ≤ 1 - 6 * x := by linarith
  have s5 : 0 ≤ 1 - 5 * x := by linarith
  have s3 : 0 ≤ 1 - 3 * x := by linarith
  have s2 : 0 < 1 - 2 * x := by linarith
  have s1 : 0 < 1 - x := by linarith
  have sA : 0 ≤ 2 - 5 * x + (1 / 2 + 2 * x) * w := by nlinarith
  have hPB : PB t1 t2 t3 x = 3 * ((2 + t1) / 8 / 3 * t2 * iv x 2 + (2 + t1) / 8 / 4 * t3 * (1 - 5 * x) * iv x 3
      + (2 + t1) / 8 * t2 * x / (1 - x) * iv x 2 + (2 + t1) / 8 * t1 * iv x 1) := by
    unfold PB gam; ring
  have hPC : PC t1 t2 x = 3 * ((2 * t1 * iv x 1 + (1 - 3 * x) * t2 * iv x 2) / (8 * (1 + x))) := by
    unfold PC; field_simp
  have eR : CrTot 1 2 w t1 t2 t3 x = x / 3 * ((2 + 2 * x + w / 2) / (4 * (1 + x))
      * ((2 + t1) / 8 / 3 * t2 * (2 - 5 * x + (1 / 2 + 2 * x) * w) * iv x 3
        + (2 + t1) / 8 / 4 * t3 * (2 + (1 / 2 + 2 * x) * w) * (1 - 6 * x) * iv x 4
        + (2 + t1) / 8 * t2 * (5 * x + (1 / 2 + 2 * x) * w) * x / (1 - 2 * x) * iv x 3
        + (2 + t1) / 8 * t1 * (3 * x + (1 / 2 + 2 * x) * w) / (1 - x) * iv x 2)
      + ((2 + t1) / 8 / 3 * t2 * iv x 2 + (2 + t1) / 8 / 4 * t3 * (1 - 5 * x) * iv x 3
        + (2 + t1) / 8 * t2 * x / (1 - x) * iv x 2 + (2 + t1) / 8 * t1 * iv x 1)
      + (2 * t1 * iv x 1 + (1 - 3 * x) * t2 * iv x 2) / (8 * (1 + x)))
      + (2 + 2 * x + w / 2) / (4 * (1 + x)) * ((2 + t1) / 8 * iv x 1 * (x / 3 + 5 * x * w / 3)) := by
    simp only [CrTot]; ring
  have hE1 : 0 ≤ (2 + 2 * x + w / 2) / (4 * (1 + x))
      * ((2 + t1) / 8 / 3 * t2 * (2 - 5 * x + (1 / 2 + 2 * x) * w) * iv x 3
        + (2 + t1) / 8 / 4 * t3 * (2 + (1 / 2 + 2 * x) * w) * (1 - 6 * x) * iv x 4
        + (2 + t1) / 8 * t2 * (5 * x + (1 / 2 + 2 * x) * w) * x / (1 - 2 * x) * iv x 3
        + (2 + t1) / 8 * t1 * (3 * x + (1 / 2 + 2 * x) * w) / (1 - x) * iv x 2)
      + ((2 + t1) / 8 / 3 * t2 * iv x 2 + (2 + t1) / 8 / 4 * t3 * (1 - 5 * x) * iv x 3
        + (2 + t1) / 8 * t2 * x / (1 - x) * iv x 2 + (2 + t1) / 8 * t1 * iv x 1)
      + (2 * t1 * iv x 1 + (1 - 3 * x) * t2 * iv x 2) / (8 * (1 + x)) := by positivity
  have hc : 0 ≤ (2 + 2 * x + w / 2) / (4 * (1 + x)) * ((2 + t1) / 8) * iv x 1 := by positivity
  have hcb : 0 ≤ (2 + 2 * x + w / 2) / (4 * (1 + x)) := by positivity
  rw [hPB, hPC, eR]
  have hx3 : 0 ≤ x ^ 3 := by positivity
  have q1 := mul_nonneg (mul_nonneg hx3 hE1) (sub_nonneg.2 hnu)
  have q2 := mul_nonneg (mul_nonneg hx3 hc) (mul_nonneg (sub_nonneg.2 hnu) (by linarith : (0 : ℝ) ≤ 1 + 2 * w))
  have hPA' := mul_le_mul_of_nonneg_left hPA (mul_nonneg hx3 hcb)
  linarith [q1, q2, hPA']

/-- **B3 + B5.** |r_j| ≤ CrTot(n_τ, 2, ω, t₁, t₂, t₃, 1/j) ν P |p|/j², n_τ the number of triples, for real ω ≥ 0 with
ω² ≤ 20, ν ≥ 3, |μ| ≤ ν + 2, j ≥ max(2ν, 10) and |ρ^μ_l| ≤ P for l ≤ j + 1. -/
theorem rint_le (w : ℝ) (hw0 : 0 ≤ w) (hw : w ^ 2 ≤ 20) {nu mu P : ℝ} (p : ℂ) (hnu : 3 ≤ nu)
    (hmu : |mu| ≤ nu + 2) {j : ℕ} (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) (hP : ∀ l ≤ j + 1, ‖rho w mu nu l‖ ≤ P) :
    ‖rint w nu mu p j‖
      ≤ CrTot (trip nu mu).card 2 w (t w 1) (t w 2) (t w 3) (1 / j) * nu * P * ‖p‖ / (j : ℝ) ^ 2 := by
  have hJ : (10 : ℝ) ≤ j := by exact_mod_cast hj
  have hJ0 : (0 : ℝ) < j := by linarith
  have hnu1 : 1 ≤ |nu| := by rw [abs_of_nonneg (show (0 : ℝ) ≤ nu by linarith)]; linarith
  have hP0 : 0 ≤ P := (norm_nonneg _).trans (hP 0 (Nat.zero_le _))
  have hTN : 0 < ‖T w nu (j + 1)‖ := norm_pos_iff.2 (T_ne w nu (j + 1))
  have htN := t_pos w (j + 1)
  have hcj := B4_c w nu j 2 hw0 (by linarith) (by norm_num) hJ0 hjn
  have hlab : ∀ i, |lab mu i| ≤ nu + 2 := by
    intro i; fin_cases i <;> simp [lab] <;> linarith
  have hX : ∀ i, ∀ l ≤ j, ‖X w mu p i l‖ ≤ (‖p‖ * P * ‖T w nu (j + 1)‖ / t w (j + 1)) ^ deg i * t w l :=
    fun i l hl => norm_X_le w nu mu P p hnu1 hP i (by omega)
  have hb : ∀ τ ∈ trip nu mu,
      ‖bI (cj w nu j) w (lab mu τ.2.2) (X w mu p τ.1) (X w mu p τ.2.1) (X w mu p τ.2.2) j‖
        ≤ ‖p‖ * P * ‖T w nu (j + 1)‖ / t w (j + 1) / 3 * (t w (j + 1) * ((1 / (j : ℝ)) ^ 3
          * ((2 + 2 * (1 / (j : ℝ)) + w / 2) / (4 * (1 + 1 / (j : ℝ)))
            * PA ((nu + 2) * w) (t w 1) (t w 2) (t w 3) (1 / j) + PB (t w 1) (t w 2) (t w 3) (1 / j)
            + PC (t w 1) (t w 2) (1 / j)))) := by
    intro τ hτ
    have h := norm_bI_le w hw0 hw hcj (hlab τ.2.2) hj (hX τ.1) (hX τ.2.1) (hX τ.2.2)
    rwa [← pow_add, ← pow_add, (mem_trip.1 hτ).2, pow_one] at h
  have hA := arith w nu hw0 hnu hj hjn
  have hCr : CrTot ((trip nu mu).card : ℝ) 2 w (t w 1) (t w 2) (t w 3) (1 / j)
      = (trip nu mu).card * CrTot 1 2 w (t w 1) (t w 2) (t w 3) (1 / j) := by
    simp only [CrTot]; ring
  have hM : 0 ≤ ((trip nu mu).card : ℝ) * (‖p‖ * P * ‖T w nu (j + 1)‖) := by positivity
  rw [rint, norm_div, norm_neg, div_le_iff₀ hTN, hCr]
  refine (norm_sum_le _ _).trans ((sum_le_card_nsmul _ _ _ hb).trans ?_)
  rw [nsmul_eq_mul]
  calc ((trip nu mu).card : ℝ) * (‖p‖ * P * ‖T w nu (j + 1)‖ / t w (j + 1) / 3 * (t w (j + 1)
        * ((1 / (j : ℝ)) ^ 3 * ((2 + 2 * (1 / (j : ℝ)) + w / 2) / (4 * (1 + 1 / (j : ℝ)))
          * PA ((nu + 2) * w) (t w 1) (t w 2) (t w 3) (1 / j) + PB (t w 1) (t w 2) (t w 3) (1 / j)
          + PC (t w 1) (t w 2) (1 / j)))))
      = ((trip nu mu).card : ℝ) * (‖p‖ * P * ‖T w nu (j + 1)‖) * ((1 / (j : ℝ)) ^ 3
        * ((2 + 2 * (1 / (j : ℝ)) + w / 2) / (4 * (1 + 1 / (j : ℝ)))
          * PA ((nu + 2) * w) (t w 1) (t w 2) (t w 3) (1 / j) + PB (t w 1) (t w 2) (t w 3) (1 / j)
          + PC (t w 1) (t w 2) (1 / j)) / 3) := by
        field_simp
    _ ≤ ((trip nu mu).card : ℝ) * (‖p‖ * P * ‖T w nu (j + 1)‖)
        * (CrTot 1 2 w (t w 1) (t w 2) (t w 3) (1 / j) * nu / (j : ℝ) ^ 2) :=
        mul_le_mul_of_nonneg_left hA hM
    _ = _ := by ring

/-! ## At the physical ω -/

/-- **μ = ν − 2** (P = 1 by B2(i)): `tail_minus`'s hypothesis `hr` holds for r_j = `rint` when j ≥ max(2ν, 10). -/
theorem rint_minus (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖rint ω nu (nu - 2) p j‖ ≤ CrTot 3 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * 1 * |p| / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hmu : |(nu : ℝ) - 2| ≤ nu + 2 := abs_le.2 ⟨by linarith, by linarith⟩
  have hle : |(nu : ℝ) - 2| ≤ |(nu : ℝ)| := by
    rw [abs_of_nonneg (show (0 : ℝ) ≤ nu - 2 by linarith), abs_of_nonneg (show (0 : ℝ) ≤ nu by linarith)]
    linarith
  have h := rint_le (nu := nu) (mu := nu - 2) (P := 1) ω ω_pos.le (by linarith [ω_sq_le]) (p : ℂ) hnu' hmu hj
    (by exact_mod_cast hjn) (fun l _ => B2_le_one ω _ _ hle l)
  rwa [card_trip_minus, Nat.cast_ofNat, Complex.norm_real, Real.norm_eq_abs] at h

/-- **μ = ν** (P = 1 by B2(i)): `tail_zero`'s hypothesis `hr` holds for r_j = `rint` when j ≥ max(2ν, 10). -/
theorem rint_zero (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖rint ω nu nu p j‖ ≤ CrTot 6 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * 1 * |p| / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hmu : |(nu : ℝ)| ≤ nu + 2 := by
    rw [abs_of_nonneg (show (0 : ℝ) ≤ nu by linarith)]; linarith
  have h := rint_le (nu := nu) (mu := nu) (P := 1) ω ω_pos.le (by linarith [ω_sq_le]) (p : ℂ) hnu' hmu hj
    (by exact_mod_cast hjn) (fun l _ => B2_le_one ω _ _ le_rfl l)
  rwa [card_trip_zero, Nat.cast_ofNat, Complex.norm_real, Real.norm_eq_abs] at h

/-- **μ = ν + 2** (P = `Psup` by B2(ii) and `P_le`): `tail_plus`'s hypothesis `hr` holds for r_j = `rint` when
j ≥ max(2ν, 10). -/
theorem rint_plus (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) :
    ‖rint ω nu (nu + 2) p j‖ ≤ CrTot 3 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * Psup * |p| / (j : ℝ) ^ 2 := by
  have hnu' : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have e : |(nu : ℝ) + 2| = nu + 2 := abs_of_nonneg (by linarith)
  have hle : |(nu : ℝ)| ≤ |(nu : ℝ) + 2| := by
    rw [e, abs_of_nonneg (show (0 : ℝ) ≤ nu by linarith)]; linarith
  have h := rint_le (nu := nu) (mu := nu + 2) (P := Psup) ω ω_pos.le (by linarith [ω_sq_le]) (p : ℂ) hnu'
    e.le hj (by exact_mod_cast hjn) (fun l _ => (B2_le_Plim ω _ _ hle l).trans (P_le nu hnu'))
  rwa [card_trip_plus, Nat.cast_ofNat, Complex.norm_real, Real.norm_eq_abs] at h

/-- **The tail bound, μ = ν − 2, with r_j = `rint`:** `tail_minus` with `hr` from `rint_minus`, for ν ≥ 3 and
j ≥ max(2ν, 10). -/
theorem tail_minus' (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) (C ρ : Fin 2 → ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![1, 2] i ≤ ![1, Wsup] i * nu) :
    ‖∑ i, C i * ρ i + rint ω nu (nu - 2) p j‖ ≤ 284492 / 10000 * |p| * nu / (j : ℝ) ^ 2 :=
  tail_minus nu j p (by omega) hj C ρ _ hC hρ (rint_minus nu j p hnu hj hjn)

/-- **The tail bound, μ = ν, with r_j = `rint`:** `tail_zero` with `hr` from `rint_zero`, for ν ≥ 3 and
j ≥ max(2ν, 10). -/
theorem tail_zero' (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) (C ρ : Fin 3 → ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i /
      (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![1, 2, 2] i ≤ ![1, Wsup, Wsup] i * nu) :
    ‖∑ i, C i * ρ i + rint ω nu nu p j‖ ≤ 568735 / 10000 * |p| * nu / (j : ℝ) ^ 2 :=
  tail_zero nu j p (by omega) hj C ρ _ hC hρ (rint_zero nu j p hnu hj hjn)

/-- **The tail bound, μ = ν + 2, with r_j = `rint`:** `tail_plus` with `hr` from `rint_plus`, for ν ≥ 3 and
j ≥ max(2ν, 10). -/
theorem tail_plus' (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j) (C ρ : Fin 2 → ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![1, 2] i ≤ ![Psup, Wsup] i * nu) :
    ‖∑ i, C i * ρ i + rint ω nu (nu + 2) p j‖ ≤ 4766110 * |p| * nu / (j : ℝ) ^ 2 :=
  tail_plus nu j p (by omega) hj C ρ _ hC hρ (rint_plus nu j p hnu hj hjn)


/-! ## Controls: false statements proved false -/

/-- `trip` needs its degree condition: at ν = μ = 3 the label sum alone also admits (+1, +1, +1), of degree 0. -/
theorem control_label_only :
    trip 3 3 ≠ univ.filter fun τ : Fin 3 × Fin 3 × Fin 3 => lab 3 τ.1 + lab 3 τ.2.1 + lab 3 τ.2.2 = 3 := by
  intro h
  have h0 : ((0 : Fin 3), (0 : Fin 3), (0 : Fin 3)) ∈ trip 3 3 := by
    rw [h, mem_filter]
    exact ⟨mem_univ _, by norm_num [lab]⟩
  have := (mem_trip.1 h0).2
  simp [deg] at this

/-- `arith`'s step (ν + 2)ωx ≤ (1/2 + 2x)ω needs 2ν ≤ j: it fails at ν = 6, j = 10, ω = 1. -/
theorem control_LWx : ¬ ∀ (nu w : ℝ) (j : ℕ), 0 ≤ w → 10 ≤ j →
    (nu + 2) * w * (1 / (j : ℝ)) ≤ (1 / 2 + 2 * (1 / (j : ℝ))) * w := by
  intro h
  have := h 6 1 10 (by norm_num) le_rfl
  norm_num at this

/-- `rint_le`'s hypothesis on ρ with P = 1 (B2(i), as in `rint_minus` and `rint_zero`) fails for μ = ν + 2:
|ρ^5_1| > 1 at ν = 3, ω = 1. -/
theorem control_P_one : ¬ ∀ l ≤ 11, ‖rho 1 5 3 l‖ ≤ 1 := by
  intro hP
  have h := norm_rho_succ 1 5 3 0
  rw [rho_zero, norm_one, one_mul] at h
  have h1 := hP 1 (by norm_num)
  rw [h, div_le_one (norm_pos_iff.2 (a_ne 1 3 0))] at h1
  have h2 := pow_le_pow_left₀ (norm_nonneg _) h1 2
  rw [norm_a_sq, norm_a_sq] at h2
  norm_num at h2

/-- `arith` needs ν ≥ 3: its conclusion fails at ν = 1, ω = 0, j = 10, whatever t₁, t₂, t₃ > 0. -/
theorem control_nu_one :
    ¬ ((1 / ((10 : ℕ) : ℝ)) ^ 3 * ((2 + 2 * (1 / ((10 : ℕ) : ℝ)) + 0 / 2) / (4 * (1 + 1 / ((10 : ℕ) : ℝ)))
        * PA ((1 + 2) * 0) (t 0 1) (t 0 2) (t 0 3) (1 / ((10 : ℕ) : ℝ))
        + PB (t 0 1) (t 0 2) (t 0 3) (1 / ((10 : ℕ) : ℝ)) + PC (t 0 1) (t 0 2) (1 / ((10 : ℕ) : ℝ))) / 3
      ≤ CrTot 1 2 0 (t 0 1) (t 0 2) (t 0 3) (1 / ((10 : ℕ) : ℝ)) * 1 / ((10 : ℕ) : ℝ) ^ 2) := by
  intro h
  have h1 := t_pos 0 1
  have h2 := t_pos 0 2
  have h3 := t_pos 0 3
  generalize t 0 1 = t1 at *
  generalize t 0 2 = t2 at *
  generalize t 0 3 = t3 at *
  simp only [PA, PB, PC, CrTot, gam, invk] at h
  norm_num [Finset.prod_range_succ] at h
  nlinarith [mul_pos h1 h2, mul_pos h1 h3, mul_pos h1 h1]

end

end DSS.Route3Interior
