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
  after `DarbouxSigmaB`) and B4;
* at the physical ω: `rint_minus`, `rint_zero` and `rint_plus` (P = 1, 1 and `Psup`), which discharge the hypothesis
  `hr` of `tail_minus`, `tail_zero` and `tail_plus` (`tail_minus'`, `tail_zero'`, `tail_plus'`).

Not proved here: that the r_j of the one-step model is `rint` (the split ΔR_j/K_ν = Σ_λ C_λ ρ^λ_j + r_j, numerical
evidence: raw I1135-mac/rj), the certified sups S_λ and the weight W of B6.

Controls, false statements proved false: `control_label_only`, `control_LWx`, `control_P_one` and `control_nu_one`.

In progress (#1135): so far only `sumA`, `sumB` and `sumC` are proved.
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

end

end DSS.Route3Interior
