import Mathlib

/-! # P6 route 3: the tail bound's hand lemmas and final test (notes/P6_route3.md §10, #1135)

The one-step model's increment splits as ΔR_j/K_ν = Σ_λ C_λ(j) ρ^λ_j + r_j (§10). This file proves:

* B1 (`B1_lower`, `B1_mono`) and B4 (`B4_c`, `B4_s`) of §10.1, for real ω and real labels;
* B5's ingredients: r_m increases for m ≥ 1 when ω² ≤ 16 (`r_le_succ`, `r_mono`), the lapse sum
  Σ_l t_l t_{n−l} ≤ (2 + t₁) t_n (`lapse_sum`), and t_{j−k}/t_{j+1} ≤ ∏_{q≤k} (j − q + ½)⁻¹ = x^{k+1} inv(k), x = 1/j
  (`t_ratio'`, `t_ratio_invk`);
* B5's final test: `route3_bound.py`'s `Cr_sup` expression, `CrTot`, at the physical ω = 2π/1.64389375, is at most
  22.609 with 3 triples and 45.217 with 6 triples for every x ∈ [0, 1/10] (`Cr_three`, `Cr_six`);
* §10.2's assembly C_μ = Σ_λ S_λ w_λ + Cr P_μ (`assembly`; `tail_minus`, `tail_zero`, `tail_plus` with the table's
  constants) and the tail sum Σ_{j₀ ≤ j < N} C ν/j² ≤ C ν/(j₀ − 1) ≤ (3/5) C (`tail_sum`, `nu_div_j0`, `tail_total`).

Outside Lean, as hypotheses of `tail_minus`, `tail_zero` and `tail_plus`: the reduction of r_j to `CrTot` at x = 1/j
(B3 and B5's grouping, notes/P6_route3.md §10.1, after D_entire.md §6.3), the certified sups S_λ of §10.2 (arb over
(s, u) boxes) and the weights P (B2) and W (B6). B2 and P are proved in `Route3Weights.lean` (row 20).

Controls, false statements proved false: `r_le_succ_control` (r_m is not increasing from m = 0), `CrHi3_control`,
`tail_sum_control` and `nu_div_j0_control`.
-/

namespace DSS.Route3

open Complex Finset Finset.HasAntidiagonal

noncomputable section

/-- The physical frequency ω = 2π/T_Δ, with T_Δ = 1.64389375. -/
def ω : ℝ := 2 * Real.pi / 1.64389375

/-- α_λ = (1 + iλω)/2. -/
def alpha (w lam : ℝ) : ℂ := (1 + lam * w * I) / 2

/-- β_λ = (2 + iλω)/2. -/
def beta (w lam : ℝ) : ℂ := (2 + lam * w * I) / 2

/-- The step a^λ_m = (m + α_λ)(m + β_λ)/(m + 1), the ratio T^λ_{m+1}/T^λ_m. -/
def a (w lam : ℝ) (m : ℕ) : ℂ := (m + alpha w lam) * (m + beta w lam) / (m + 1)

/-- T^λ_n = ∏_{m<n} a^λ_m. -/
def T (w lam : ℝ) (n : ℕ) : ℂ := ∏ m ∈ range n, a w lam m

theorem norm_a (w lam : ℝ) (m : ℕ) :
    ‖a w lam m‖ = √(((m : ℝ) + 1 / 2) ^ 2 + (lam * w / 2) ^ 2) *
      √(((m : ℝ) + 1) ^ 2 + (lam * w / 2) ^ 2) / ((m : ℝ) + 1) := by
  have h1 : (m : ℂ) + alpha w lam = (((m : ℝ) + 1 / 2 : ℝ) : ℂ) + ((lam * w / 2 : ℝ) : ℂ) * I := by
    simp only [alpha]; push_cast; ring
  have h2 : (m : ℂ) + beta w lam = (((m : ℝ) + 1 : ℝ) : ℂ) + ((lam * w / 2 : ℝ) : ℂ) * I := by
    simp only [beta]; push_cast; ring
  have h3 : ‖(m : ℂ) + 1‖ = (m : ℝ) + 1 := by
    rw [show (m : ℂ) + 1 = ((m + 1 : ℕ) : ℂ) by push_cast; ring, Complex.norm_natCast]; push_cast; ring
  rw [a, norm_div, norm_mul, h1, h2, h3, norm_add_mul_I, norm_add_mul_I]

/-- **B1, lower bound.** |a^λ_m| ≥ m + ½ for every real ω and λ. -/
theorem B1_lower (w lam : ℝ) (m : ℕ) : (m : ℝ) + 1 / 2 ≤ ‖a w lam m‖ := by
  rw [norm_a]
  have hm : (0 : ℝ) < m + 1 := by positivity
  have hh : (0 : ℝ) ≤ m + 1 / 2 := by positivity
  rw [le_div_iff₀ hm]
  have e1 : (m : ℝ) + 1 / 2 ≤ √(((m : ℝ) + 1 / 2) ^ 2 + (lam * w / 2) ^ 2) :=
    (Real.le_sqrt hh (by positivity)).2 (by nlinarith [sq_nonneg (lam * w / 2)])
  have e2 : (m : ℝ) + 1 ≤ √(((m : ℝ) + 1) ^ 2 + (lam * w / 2) ^ 2) :=
    (Real.le_sqrt hm.le (by positivity)).2 (by nlinarith [sq_nonneg (lam * w / 2)])
  exact mul_le_mul e1 e2 hm.le (hh.trans e1)

/-- **B1, monotonicity.** |a^λ_m| ≤ |a^ν_m| whenever |λ| ≤ |ν|. -/
theorem B1_mono (w lam nu : ℝ) (m : ℕ) (h : |lam| ≤ |nu|) : ‖a w lam m‖ ≤ ‖a w nu m‖ := by
  rw [norm_a, norm_a]
  have hsq : (lam * w / 2) ^ 2 ≤ (nu * w / 2) ^ 2 := by
    have : lam ^ 2 ≤ nu ^ 2 := sq_le_sq.2 h
    have hw : 0 ≤ (w / 2) ^ 2 := sq_nonneg _
    calc (lam * w / 2) ^ 2 = lam ^ 2 * (w / 2) ^ 2 := by ring
      _ ≤ nu ^ 2 * (w / 2) ^ 2 := mul_le_mul_of_nonneg_right this hw
      _ = (nu * w / 2) ^ 2 := by ring
  have hm : (0 : ℝ) < m + 1 := by positivity
  gcongr

/-- r_m = |a^1_m|. -/
def r (w : ℝ) (m : ℕ) : ℝ := ‖a w 1 m‖

/-- t_n = ∏_{m<n} r_m = |T^1_n|. -/
def t (w : ℝ) (n : ℕ) : ℝ := ∏ m ∈ range n, r w m

theorem t_eq_norm_T (w : ℝ) (n : ℕ) : t w n = ‖T w 1 n‖ := by
  simp [t, T, r, norm_prod]

theorem r_ge (w : ℝ) (m : ℕ) : (m : ℝ) + 1 / 2 ≤ r w m := B1_lower w 1 m

theorem r_pos (w : ℝ) (m : ℕ) : 0 < r w m := lt_of_lt_of_le (by positivity) (r_ge w m)

theorem t_pos (w : ℝ) (n : ℕ) : 0 < t w n := prod_pos fun m _ => r_pos w m

theorem t_succ (w : ℝ) (n : ℕ) : t w (n + 1) = t w n * r w n := prod_range_succ _ _

theorem r_sq (w : ℝ) (m : ℕ) :
    r w m ^ 2 = (((m : ℝ) + 1 / 2) ^ 2 + w ^ 2 / 4) * (((m : ℝ) + 1) ^ 2 + w ^ 2 / 4) / ((m : ℝ) + 1) ^ 2 := by
  rw [r, norm_a, div_pow, mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]
  ring

/-- **r_m increases for m ≥ 1** when |ω| ≤ 4 (the physical ω is about 3.822). -/
theorem r_le_succ (w : ℝ) (hw : w ^ 2 ≤ 16) (m : ℕ) (hm : 1 ≤ m) : r w m ≤ r w (m + 1) := by
  have h0 := (r_pos w m).le
  have h1 := (r_pos w (m + 1)).le
  refine (pow_le_pow_iff_left₀ h0 h1 two_ne_zero).1 ?_
  rw [r_sq, r_sq]
  set v := w ^ 2 / 4 with hv
  have v0 : 0 ≤ v := by positivity
  have v4 : v ≤ 4 := by rw [hv]; linarith
  have hM : (1 : ℝ) ≤ m := by exact_mod_cast hm
  push_cast
  have p1 : (0 : ℝ) < (m + 1) ^ 2 := by positivity
  have p2 : (0 : ℝ) < (m + 1 + 1) ^ 2 := by positivity
  rw [div_le_div_iff₀ p1 p2]
  rcases eq_or_lt_of_le hm with h | h
  · subst h; norm_num
    nlinarith [mul_nonneg v0 v0]
  · have hM2 : (2 : ℝ) ≤ m := by exact_mod_cast h
    -- f(m) ≤ (m + 3/2)² + v ≤ f(m + 1)
    have k1 : ((m + 1 / 2) ^ 2 + v) * ((m + 1) ^ 2 + v) ≤ ((m + 3 / 2) ^ 2 + v) * (m + 1) ^ 2 := by
      nlinarith [mul_nonneg v0 v0, mul_nonneg v0 (sub_nonneg.2 v4), mul_nonneg (sub_nonneg.2 hM2) v0,
        mul_nonneg (sub_nonneg.2 hM2) (sub_nonneg.2 hM2), mul_nonneg (mul_nonneg (sub_nonneg.2 hM2)
        (sub_nonneg.2 hM2)) (sub_nonneg.2 hM2)]
    have k2 : ((m + 3 / 2) ^ 2 + v) * (m + 1 + 1) ^ 2 ≤ ((m + 1 + 1 / 2) ^ 2 + v) * ((m + 1 + 1) ^ 2 + v) := by
      nlinarith [mul_nonneg v0 (by positivity : (0 : ℝ) ≤ (m + 3 / 2) ^ 2 + v)]
    nlinarith [mul_le_mul_of_nonneg_right k1 p2.le, mul_le_mul_of_nonneg_right k2 p1.le]

/-- r is increasing from index 1 on. -/
theorem r_mono (w : ℝ) (hw : w ^ 2 ≤ 16) {i j : ℕ} (hi : 1 ≤ i) (hij : i ≤ j) : r w i ≤ r w j := by
  induction j, hij using Nat.le_induction with
  | base => exact le_rfl
  | succ j hij ih => exact ih.trans (r_le_succ w hw j (hi.trans hij))

/-- One step of the log-convexity: t_{1+a} t_c ≤ t_1 t_{c+a} for c ≥ 1. -/
theorem t_mul_le (w : ℝ) (hw : w ^ 2 ≤ 16) (a c : ℕ) (hc : 1 ≤ c) :
    t w (1 + a) * t w c ≤ t w 1 * t w (c + a) := by
  have e1 : t w (1 + a) = t w 1 * ∏ k ∈ range a, r w (1 + k) := prod_range_add _ _ _
  have e2 : t w (c + a) = t w c * ∏ k ∈ range a, r w (c + k) := prod_range_add _ _ _
  have hp : ∏ k ∈ range a, r w (1 + k) ≤ ∏ k ∈ range a, r w (c + k) :=
    prod_le_prod₀ (fun k _ => (r_pos w _).le) fun k _ => r_mono w hw (by omega) (by omega)
  rw [e1, e2]
  have := (t_pos w 1).le
  have := (t_pos w c).le
  calc t w 1 * (∏ k ∈ range a, r w (1 + k)) * t w c
      = t w 1 * t w c * ∏ k ∈ range a, r w (1 + k) := by ring
    _ ≤ t w 1 * t w c * ∏ k ∈ range a, r w (c + k) := by gcongr
    _ = t w 1 * (t w c * ∏ k ∈ range a, r w (c + k)) := by ring

/-- **The lapse sum** (D_entire.md §6.3): Σ_{l+m=n} t_l t_m ≤ (2 + t₁) t_n, when |ω| ≤ 4. -/
theorem lapse_sum (w : ℝ) (hw : w ^ 2 ≤ 16) (n : ℕ) :
    ∑ p ∈ antidiagonal n, t w p.1 * t w p.2 ≤ (2 + t w 1) * t w n := by
  have t0 : t w 0 = 1 := prod_range_zero _
  have h1 := (t_pos w 1).le
  match n with
  | 0 => simp [t0]; linarith
  | 1 => simp [Finset.Nat.sum_antidiagonal_succ, t0]; nlinarith
  | n + 2 =>
    rw [Finset.Nat.sum_antidiagonal_succ, Finset.Nat.sum_antidiagonal_succ']
    simp only [t0, one_mul, mul_one]
    have inner : ∑ p ∈ antidiagonal n, t w (p.1 + 1) * t w (p.2 + 1) ≤
        ∑ p ∈ antidiagonal n, t w 1 * t w (n + 1) := by
      refine sum_le_sum fun p hp => ?_
      have hs : p.1 + p.2 = n := mem_antidiagonal.1 hp
      have := t_mul_le w hw p.1 (p.2 + 1) (by omega)
      rw [show 1 + p.1 = p.1 + 1 by omega, show p.2 + 1 + p.1 = n + 1 by omega] at this
      exact this
    rw [sum_const, Finset.Nat.card_antidiagonal, nsmul_eq_mul] at inner
    have hr : ((n : ℝ) + 1) ≤ r w (n + 1) := by have := r_ge w (n + 1); push_cast at this; linarith
    have ht : ((n : ℝ) + 1) * t w (n + 1) ≤ t w (n + 2) := by
      rw [show t w (n + 2) = t w (n + 1) * r w (n + 1) from t_succ w (n + 1)]
      have := (t_pos w (n + 1)).le; nlinarith
    push_cast at inner
    nlinarith [mul_le_mul_of_nonneg_left ht h1]

/-- **The ratio.** t_i/t_{i+k+1} ≤ ∏_{q≤k} (i + q + ½)⁻¹, for every real ω. -/
theorem t_ratio (w : ℝ) (i k : ℕ) :
    t w i / t w (i + (k + 1)) ≤ ∏ q ∈ range (k + 1), (((i + q : ℕ) : ℝ) + 1 / 2)⁻¹ := by
  have e : t w (i + (k + 1)) = t w i * ∏ q ∈ range (k + 1), r w (i + q) := prod_range_add _ _ _
  have hP : ∏ q ∈ range (k + 1), (((i + q : ℕ) : ℝ) + 1 / 2) ≤ ∏ q ∈ range (k + 1), r w (i + q) :=
    prod_le_prod₀ (fun q _ => by positivity) fun q _ => r_ge w _
  have hP0 : 0 < ∏ q ∈ range (k + 1), (((i + q : ℕ) : ℝ) + 1 / 2) := prod_pos fun q _ => by positivity
  rw [e, prod_inv_distrib, ← div_div, div_self (t_pos w i).ne', one_div]
  exact inv_anti₀ hP0 hP

/-- The same in the note's indices: t_{j−k}/t_{j+1} ≤ ∏_{q≤k} (j − q + ½)⁻¹ for k ≤ j. -/
theorem t_ratio' (w : ℝ) (j k : ℕ) (hk : k ≤ j) :
    t w (j - k) / t w (j + 1) ≤ ∏ q ∈ range (k + 1), ((j : ℝ) - q + 1 / 2)⁻¹ := by
  have h := t_ratio w (j - k) k
  rw [show j - k + (k + 1) = j + 1 by omega] at h
  refine h.trans (le_of_eq ?_)
  rw [← prod_range_reflect]
  refine prod_congr rfl fun q hq => ?_
  have hq' : q < k + 1 := mem_range.1 hq
  congr 1
  rw [show j - k + (k + 1 - 1 - q) = j - q by omega, Nat.cast_sub (by omega)]

/-- The factor in Cr_sup's variable x = 1/j: (j − q + ½)⁻¹ = x/(1 − (q − ½)x). -/
theorem inv_factor (j q : ℝ) (hj : 0 < j) :
    (j - q + 1 / 2)⁻¹ = (1 / j) / (1 - (q - 1 / 2) * (1 / j)) := by
  have : 1 - (q - 1 / 2) * (1 / j) = (j - q + 1 / 2) / j := by field_simp; ring
  rw [this]; field_simp

/-! ## B4, the prefactors -/

/-- c^ν_j = (2j + 2 + iνω)/(4(j + 1)). -/
def cj (w nu j : ℝ) : ℂ := (2 * j + 2 + nu * w * I) / (4 * (j + 1))

/-- **B4.** For j ≥ κν, x = 1/j: |c^ν_j| ≤ (2 + 2x + ω/κ)/(4(1 + x)). -/
theorem B4_c (w nu j κ : ℝ) (hw : 0 ≤ w) (hnu : 0 ≤ nu) (hκ : 0 < κ) (hj : 0 < j) (hjk : κ * nu ≤ j) :
    ‖cj w nu j‖ ≤ (2 + 2 * (1 / j) + w / κ) / (4 * (1 + 1 / j)) := by
  have hn : ‖(2 * j + 2 + nu * w * I : ℂ)‖ ≤ 2 * j + 2 + nu * w := by
    refine (norm_add_le _ _).trans (le_of_eq ?_)
    rw [show (2 * j + 2 : ℂ) = ((2 * j + 2 : ℝ) : ℂ) by push_cast; ring,
      show (nu * w * I : ℂ) = ((nu * w : ℝ) : ℂ) * I by push_cast; ring, norm_mul, Complex.norm_I,
      Complex.norm_real, Complex.norm_real, Real.norm_of_nonneg (by positivity),
      Real.norm_of_nonneg (by positivity)]
    ring
  have hd : ‖(4 * (j + 1) : ℂ)‖ = 4 * (j + 1) := by
    rw [show (4 * (j + 1) : ℂ) = ((4 * (j + 1) : ℝ) : ℂ) by push_cast; ring, Complex.norm_real,
      Real.norm_of_nonneg (by positivity)]
  have hnu' : nu * w ≤ j * w / κ := by
    rw [le_div_iff₀ hκ]; nlinarith
  rw [cj, norm_div, hd]
  have e : (2 + 2 * (1 / j) + w / κ) / (4 * (1 + 1 / j)) = (2 * j + 2 + j * w / κ) / (4 * (j + 1)) := by
    field_simp
  rw [e]
  gcongr
  exact hn.trans (by linarith)

/-- **B4, second part.** |2l + 1 + iλω| ≤ 2l + 1 + (ν + 2)ω for |λ| ≤ ν + 2. -/
theorem B4_s (w lam nu : ℝ) (l : ℕ) (hw : 0 ≤ w) (hl : |lam| ≤ nu + 2) :
    ‖(2 * l + 1 + lam * w * I : ℂ)‖ ≤ 2 * l + 1 + (nu + 2) * w := by
  refine (norm_add_le _ _).trans ?_
  rw [show (2 * l + 1 : ℂ) = ((2 * l + 1 : ℝ) : ℂ) by push_cast; ring,
    show (lam * w * I : ℂ) = ((lam * w : ℝ) : ℂ) * I by push_cast; ring, norm_mul, Complex.norm_I,
    Complex.norm_real, Complex.norm_real, Real.norm_of_nonneg (by positivity), Real.norm_eq_abs, abs_mul,
    abs_of_nonneg hw]
  nlinarith

/-! ## The interior constant Cr: B5's final test -/

theorem ω_pos : 0 < ω := by unfold ω; positivity

/-- ω < 2 · 3.141593/1.64389375 ≤ 3.8221364 (Real.pi_lt_d6). -/
theorem ω_le : ω ≤ 9555341 / 2500000 := by
  unfold ω; rw [div_le_iff₀ (by norm_num)]; nlinarith [Real.pi_lt_d6]

theorem ω_sq_le : ω ^ 2 ≤ 16 := by nlinarith [ω_pos, ω_le]

theorem r_le_of_sq (w : ℝ) (m : ℕ) (R : ℝ) (hR : 0 ≤ R) (h : r w m ^ 2 ≤ R ^ 2) : r w m ≤ R :=
  (pow_le_pow_iff_left₀ (r_pos w m).le hR two_ne_zero).1 h

theorem r_sq_le (w W : ℝ) (m : ℕ) (hw : w ^ 2 ≤ W) :
    r w m ^ 2 ≤ (((m : ℝ) + 1 / 2) ^ 2 + W / 4) * (((m : ℝ) + 1) ^ 2 + W / 4) / ((m : ℝ) + 1) ^ 2 := by
  have : 0 ≤ W := (sq_nonneg w).trans hw
  rw [r_sq]; gcongr

theorem ω_sq_le' : ω ^ 2 ≤ (9555341 / 2500000) ^ 2 := pow_le_pow_left₀ ω_pos.le ω_le 2

theorem r0_le : r ω 0 ≤ 4260711 / 1000000 :=
  r_le_of_sq _ _ _ (by norm_num) ((r_sq_le _ _ 0 ω_sq_le').trans (by norm_num))

theorem r1_le : r ω 1 ≤ 16801147 / 5000000 :=
  r_le_of_sq _ _ _ (by norm_num) ((r_sq_le _ _ 1 ω_sq_le').trans (by norm_num))

theorem r2_le : r ω 2 ≤ 18655071 / 5000000 :=
  r_le_of_sq _ _ _ (by norm_num) ((r_sq_le _ _ 2 ω_sq_le').trans (by norm_num))

/-- inv(k) = 1/∏_{q≤k} (1 − (q − ½)x), so that ∏_{q≤k} (j − q + ½)⁻¹ = x^{k+1} inv(k) at x = 1/j. -/
def invk (x : ℝ) (k : ℕ) : ℝ := (∏ q ∈ range (k + 1), (1 - ((q : ℝ) - 1 / 2) * x))⁻¹

/-- Each factor's lower end on [0, 1/10]: 1 at q = 0, and 1 − (q − ½)/10 above. -/
def lo (q : ℕ) : ℝ := if q = 0 then 1 else 1 - ((q : ℝ) - 1 / 2) / 10

theorem invk_le (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10) (k : ℕ) (hk : k ≤ 10) :
    0 < invk x k ∧ invk x k ≤ (∏ q ∈ range (k + 1), lo q)⁻¹ := by
  have hlo : ∀ q ∈ range (k + 1), 0 < lo q := by
    intro q hq
    have hq' : (q : ℝ) ≤ 10 := by exact_mod_cast (show q ≤ 10 by have := mem_range.1 hq; omega)
    unfold lo; split_ifs
    · norm_num
    · linarith
  have hf : ∀ q ∈ range (k + 1), lo q ≤ 1 - ((q : ℝ) - 1 / 2) * x := by
    intro q _; unfold lo; split_ifs with h
    · subst h; norm_num; linarith
    · have : (1 : ℝ) ≤ q := by exact_mod_cast Nat.one_le_iff_ne_zero.2 h
      nlinarith
  have hP : 0 < ∏ q ∈ range (k + 1), lo q := prod_pos hlo
  have hle := prod_le_prod₀ (fun q hq => (hlo q hq).le) hf
  exact ⟨inv_pos.2 (hP.trans_le hle), inv_anti₀ hP hle⟩

/-- Cr_sup's bound (route3_bound.py) on j²|r_j|/(νP_μ|p|) at x = 1/j, for ntr triples and j ≥ κν, in the
upper bounds om of ω and t₁, t₂, t₃ of the lapse products. -/
def CrTot (ntr κ om t1 t2 t3 x : ℝ) : ℝ :=
  let g := (2 + t1) / 8
  let c := (2 + 2 * x + om / κ) / (4 * (1 + x))
  let LWx := (1 / κ + 2 * x) * om
  let A := g / 3 * t2 * (2 - 5 * x + LWx) * invk x 3 + g / 4 * t3 * (2 + LWx) * (1 - 6 * x) * invk x 4
    + g * t2 * (5 * x + LWx) * x / (1 - 2 * x) * invk x 3 + g * t1 * (3 * x + LWx) / (1 - x) * invk x 2
  let B := g / 3 * t2 * invk x 2 + g / 4 * t3 * (1 - 5 * x) * invk x 3 + g * t2 * x / (1 - x) * invk x 2
    + g * t1 * invk x 1
  let Fe := (2 * t1 * invk x 1 + (1 - 3 * x) * t2 * invk x 2) / (8 * (1 + x))
  let A5 := g * invk x 1 * (x / 3 + 5 * x * om / 3)
  ntr * (x / 3 * (c * A + B + Fe) + c * A5)

/-- CrTot with every factor at its worst end of x ∈ [0, 1/10] and the inputs at their upper bounds. -/
def CrHi (ntr OM T1 T2 T3 : ℝ) : ℝ :=
  let x : ℝ := 1 / 10
  let g := (2 + T1) / 8
  let c := (2 + 2 * x + OM / 2) / (4 * (1 + 0))
  let LWx := (1 / 2 + 2 * x) * OM
  let I1 : ℝ := 20 / 19
  let I2 : ℝ := I1 * (20 / 17)
  let I3 : ℝ := I2 * (20 / 15)
  let I4 : ℝ := I3 * (20 / 13)
  let A := g / 3 * T2 * (2 - 5 * 0 + LWx) * I3 + g / 4 * T3 * (2 + LWx) * (1 - 6 * 0) * I4
    + g * T2 * (5 * x + LWx) * x / (1 - 2 * x) * I3 + g * T1 * (3 * x + LWx) / (1 - x) * I2
  let B := g / 3 * T2 * I2 + g / 4 * T3 * (1 - 5 * 0) * I3 + g * T2 * x / (1 - x) * I2 + g * T1 * I1
  let Fe := (2 * T1 * I1 + (1 - 3 * 0) * T2 * I2) / (8 * (1 + 0))
  let A5 := g * I1 * (x / 3 + 5 * x * OM / 3)
  ntr * (x / 3 * (c * A + B + Fe) + c * A5)

theorem CrTot_le (ntr om t1 t2 t3 x OM T1 T2 T3 : ℝ) (hntr : 0 ≤ ntr) (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10)
    (ho : 0 ≤ om) (hoU : om ≤ OM) (h1 : 0 ≤ t1) (h1U : t1 ≤ T1) (h2 : 0 ≤ t2) (h2U : t2 ≤ T2)
    (h3 : 0 ≤ t3) (h3U : t3 ≤ T3) : CrTot ntr 2 om t1 t2 t3 x ≤ CrHi ntr OM T1 T2 T3 := by
  obtain ⟨i1, I1⟩ := invk_le x hx0 hx1 1 (by norm_num)
  obtain ⟨i2, I2⟩ := invk_le x hx0 hx1 2 (by norm_num)
  obtain ⟨i3, I3⟩ := invk_le x hx0 hx1 3 (by norm_num)
  obtain ⟨i4, I4⟩ := invk_le x hx0 hx1 4 (by norm_num)
  simp only [prod_range_succ, prod_range_zero, lo] at I1 I2 I3 I4
  norm_num at I1 I2 I3 I4
  have hOM : 0 ≤ OM := ho.trans hoU
  have hT1 : 0 ≤ T1 := h1.trans h1U
  have hT2 : 0 ≤ T2 := h2.trans h2U
  have hT3 : 0 ≤ T3 := h3.trans h3U
  have hL : 0 ≤ (1 / 2 + 2 * x) * om := by positivity
  have hLU : (1 / 2 + 2 * x) * om ≤ (1 / 2 + 2 * (1 / 10)) * OM := by gcongr
  have s1 : 0 ≤ 2 - 5 * x + (1 / 2 + 2 * x) * om := by linarith
  have s2 : 0 ≤ 1 - 6 * x := by linarith
  have s3 : 0 < 1 - 2 * x := by linarith
  have s4 : 0 < 1 - x := by linarith
  have s5 : 0 ≤ 1 - 5 * x := by linarith
  have s6 : 0 ≤ 1 - 3 * x := by linarith
  simp only [CrTot, CrHi]
  gcongr
  all_goals first | assumption | positivity | linarith

theorem CrHi3 : CrHi 3 (9555341 / 2500000) (4260711 / 1000000) (4260711 / 1000000 * (16801147 / 5000000))
    (4260711 / 1000000 * (16801147 / 5000000) * (18655071 / 5000000)) ≤ 22609 / 1000 := by
  norm_num [CrHi]

theorem CrHi6 : CrHi 6 (9555341 / 2500000) (4260711 / 1000000) (4260711 / 1000000 * (16801147 / 5000000))
    (4260711 / 1000000 * (16801147 / 5000000) * (18655071 / 5000000)) ≤ 45217 / 1000 := by
  norm_num [CrHi]

theorem t_one (w : ℝ) : t w 1 = r w 0 := by simp [t]

theorem t_two (w : ℝ) : t w 2 = r w 0 * r w 1 := by simp [t, prod_range_succ]

theorem t_three (w : ℝ) : t w 3 = r w 0 * r w 1 * r w 2 := by simp [t, prod_range_succ]

theorem t_le :
    t ω 1 ≤ 4260711 / 1000000 ∧ t ω 2 ≤ 4260711 / 1000000 * (16801147 / 5000000) ∧
      t ω 3 ≤ 4260711 / 1000000 * (16801147 / 5000000) * (18655071 / 5000000) := by
  have p0 := (r_pos ω 0).le
  have p1 := (r_pos ω 1).le
  have p2 := (r_pos ω 2).le
  have q01 : r ω 0 * r ω 1 ≤ 4260711 / 1000000 * (16801147 / 5000000) :=
    mul_le_mul r0_le r1_le p1 (by norm_num)
  refine ⟨by rw [t_one]; exact r0_le, by rw [t_two]; exact q01, ?_⟩
  rw [t_three]
  exact mul_le_mul q01 r2_le p2 (by norm_num)

/-- **B5's final test, 3 triples (μ = ν ∓ 2).** For every x ∈ [0, 1/10], the interior bound at the physical ω is at
most 22.609, below the note's 27.885. -/
theorem Cr_three (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10) :
    CrTot 3 2 ω (t ω 1) (t ω 2) (t ω 3) x ≤ 22609 / 1000 := by
  obtain ⟨h1, h2, h3⟩ := t_le
  exact (CrTot_le _ _ _ _ _ _ _ _ _ _ (by norm_num) hx0 hx1 ω_pos.le ω_le (t_pos _ _).le h1 (t_pos _ _).le h2
    (t_pos _ _).le h3).trans CrHi3

/-- **B5's final test, 6 triples (μ = ν).** At most 45.217, below the note's 55.770. -/
theorem Cr_six (x : ℝ) (hx0 : 0 ≤ x) (hx1 : x ≤ 1 / 10) :
    CrTot 6 2 ω (t ω 1) (t ω 2) (t ω 3) x ≤ 45217 / 1000 := by
  obtain ⟨h1, h2, h3⟩ := t_le
  exact (CrTot_le _ _ _ _ _ _ _ _ _ _ (by norm_num) hx0 hx1 ω_pos.le ω_le (t_pos _ _).le h1 (t_pos _ _).le h2
    (t_pos _ _).le h3).trans CrHi6

/-- ∏_{q≤k} (j − q + ½)⁻¹ = x^{k+1} inv(k) at x = 1/j. -/
theorem prod_inv_eq (j : ℝ) (hj : 0 < j) (k : ℕ) :
    ∏ q ∈ range (k + 1), (j - q + 1 / 2)⁻¹ = (1 / j) ^ (k + 1) * invk (1 / j) k := by
  have e : ∀ q ∈ range (k + 1), (j - (q : ℝ) + 1 / 2)⁻¹ = (1 / j) / (1 - ((q : ℝ) - 1 / 2) * (1 / j)) :=
    fun q _ => inv_factor j q hj
  rw [prod_congr rfl e, prod_div_distrib, prod_const, card_range, invk,
    div_eq_mul_inv]

/-- **B5's ratio in the form Cr_sup uses.** t_{j−k}/t_{j+1} ≤ x^{k+1} inv(k), x = 1/j, for 1 ≤ j and k ≤ j. -/
theorem t_ratio_invk (w : ℝ) (j k : ℕ) (hj : 1 ≤ j) (hk : k ≤ j) :
    t w (j - k) / t w (j + 1) ≤ (1 / (j : ℝ)) ^ (k + 1) * invk (1 / (j : ℝ)) k := by
  rw [← prod_inv_eq _ (by exact_mod_cast hj) k]
  exact t_ratio' w j k hk

/-! ## §10's assembly of C_μ and the tail sum -/

/-- **The assembly.** If ΔR_j/K_ν = Σ_λ C_λ ρ_λ + r_j with |C_λ| ≤ S_λ|p|ν^{d_λ}/j², |ρ_λ| ν^{d_λ} ≤ w_λ ν and
|r_j| ≤ Cr ν P_μ |p|/j², then |ΔR_j/K_ν| ≤ (Σ_λ S_λ w_λ + Cr P_μ)|p|ν/j². -/
theorem assembly {ι : Type*} (s : Finset ι) (C ρ : ι → ℂ) (S w : ι → ℝ) (d : ι → ℕ) (rj : ℂ)
    (nu j p Cr Pm : ℝ) (hnu : 0 < nu)
    (hC : ∀ i ∈ s, ‖C i‖ ≤ S i * |p| * nu ^ d i / j ^ 2)
    (hρ : ∀ i ∈ s, ‖ρ i‖ * nu ^ d i ≤ w i * nu)
    (hr : ‖rj‖ ≤ Cr * nu * Pm * |p| / j ^ 2) :
    ‖∑ i ∈ s, C i * ρ i + rj‖ ≤ ((∑ i ∈ s, S i * w i) + Cr * Pm) * |p| * nu / j ^ 2 := by
  have term : ∀ i ∈ s, ‖C i * ρ i‖ ≤ S i * w i * (|p| * nu / j ^ 2) := by
    intro i hi
    have hd : 0 < nu ^ d i := pow_pos hnu _
    have hCi : ‖C i‖ ≤ S i * |p| / j ^ 2 * nu ^ d i := by
      rw [show S i * |p| / j ^ 2 * nu ^ d i = S i * |p| * nu ^ d i / j ^ 2 by ring]; exact hC i hi
    have K0 : 0 ≤ S i * |p| / j ^ 2 := by nlinarith [norm_nonneg (C i)]
    rw [norm_mul]
    calc ‖C i‖ * ‖ρ i‖ ≤ S i * |p| / j ^ 2 * nu ^ d i * ‖ρ i‖ := by gcongr
      _ = S i * |p| / j ^ 2 * (‖ρ i‖ * nu ^ d i) := by ring
      _ ≤ S i * |p| / j ^ 2 * (w i * nu) := mul_le_mul_of_nonneg_left (hρ i hi) K0
      _ = S i * w i * (|p| * nu / j ^ 2) := by ring
  calc ‖∑ i ∈ s, C i * ρ i + rj‖ ≤ ∑ i ∈ s, ‖C i * ρ i‖ + ‖rj‖ :=
        (norm_add_le _ _).trans (by gcongr; exact norm_sum_le _ _)
    _ ≤ ∑ i ∈ s, S i * w i * (|p| * nu / j ^ 2) + Cr * nu * Pm * |p| / j ^ 2 := by
        gcongr with i hi; exact term i hi
    _ = ((∑ i ∈ s, S i * w i) + Cr * Pm) * |p| * nu / j ^ 2 := by rw [← sum_mul]; ring

/-- Σ_{j₀ ≤ j < j₀ + n} 1/j² ≤ 1/(j₀ − 1) − 1/(j₀ + n − 1), by 1/j² ≤ 1/(j − 1) − 1/j. -/
theorem sum_inv_sq_aux (j0 : ℕ) (hj0 : 2 ≤ j0) (n : ℕ) :
    ∑ j ∈ Ico j0 (j0 + n), (1 : ℝ) / (j : ℝ) ^ 2 ≤ 1 / ((j0 : ℝ) - 1) - 1 / ((j0 : ℝ) + n - 1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [← add_assoc, sum_Ico_succ_top (by omega)]
    have h2 : (2 : ℝ) ≤ j0 := by exact_mod_cast hj0
    have step : 1 / ((j0 : ℝ) + n) ^ 2 ≤ 1 / ((j0 : ℝ) + n - 1) - 1 / ((j0 : ℝ) + n) := by
      have : 1 < (j0 : ℝ) + n := by have : (0 : ℝ) ≤ n := n.cast_nonneg; linarith
      rw [div_sub_div _ _ (by linarith) (by linarith), div_le_div_iff₀ (by positivity) (by nlinarith)]
      nlinarith
    push_cast
    rw [show (j0 : ℝ) + (n + 1) - 1 = j0 + n by ring]
    linarith

/-- **The tail sum.** If f_j ≤ C ν/j² for j ≥ j₀ ≥ 2, then Σ_{j₀ ≤ j < N} f_j ≤ C ν/(j₀ − 1). -/
theorem tail_sum (f : ℕ → ℝ) (C nu : ℝ) (j0 N : ℕ) (hj0 : 2 ≤ j0) (hCnu : 0 ≤ C * nu)
    (hf : ∀ j, j0 ≤ j → f j ≤ C * nu / (j : ℝ) ^ 2) :
    ∑ j ∈ Ico j0 N, f j ≤ C * nu / ((j0 : ℝ) - 1) := by
  have h2 : (2 : ℝ) ≤ j0 := by exact_mod_cast hj0
  rcases le_or_gt N j0 with h | h
  · rw [Ico_eq_empty_of_le h, sum_empty]; exact div_nonneg hCnu (by linarith)
  obtain ⟨n, rfl⟩ := Nat.exists_eq_add_of_le h.le
  calc ∑ j ∈ Ico j0 (j0 + n), f j ≤ ∑ j ∈ Ico j0 (j0 + n), C * nu * (1 / (j : ℝ) ^ 2) := by
        gcongr with j hj
        rw [mul_one_div]; exact hf j (mem_Ico.1 hj).1
    _ = C * nu * ∑ j ∈ Ico j0 (j0 + n), 1 / (j : ℝ) ^ 2 := by rw [mul_sum]
    _ ≤ C * nu * (1 / ((j0 : ℝ) - 1)) := by
        gcongr
        refine (sum_inv_sq_aux j0 hj0 n).trans ?_
        have : 0 < (j0 : ℝ) + n - 1 := by have : (0 : ℝ) ≤ n := n.cast_nonneg; linarith
        have := one_div_pos.2 this
        linarith
    _ = C * nu / ((j0 : ℝ) - 1) := by rw [mul_one_div]

/-- j₀ = max(2ν, 10) and ν ≥ 3 give ν/(j₀ − 1) ≤ 3/5, so the tail is at most (3/5) C_μ|p| for every ν. -/
theorem nu_div_j0 (nu : ℕ) (h : 3 ≤ nu) : (nu : ℝ) / ((max (2 * nu) 10 : ℕ) - 1 : ℝ) ≤ 3 / 5 := by
  have h3 : (3 : ℝ) ≤ nu := by exact_mod_cast h
  rcases le_total (2 * nu) 10 with h10 | h10
  · rw [max_eq_right h10]
    have : (nu : ℝ) ≤ 5 := by have : (2 * nu : ℝ) ≤ 10 := by exact_mod_cast h10
                              linarith
    rw [div_le_iff₀ (by norm_num)]; push_cast; linarith
  · rw [max_eq_left h10, div_le_iff₀ (by push_cast; linarith)]; push_cast; linarith

/-! ## §10.2's constants -/

/-- W = sup over odd ν ≥ 3 of ν|ρ^{±1}_{j₀}| ≤ 4.729×10⁻⁴ (B6, outside Lean). -/
def Wsup : ℝ := 4729 / 10000000

/-- P = sup P_{ν+2} ≤ 1.63996×10⁵ (B2, proved in `Route3Weights.lean` as `P_le`). -/
def Psup : ℝ := 163996

theorem Cr_at (nu j : ℕ) (p Pm : ℝ) (ntr Crq : ℝ) (hPm : 0 ≤ Pm) (hj : 10 ≤ j)
    (hCr : ∀ x : ℝ, 0 ≤ x → x ≤ 1 / 10 → CrTot ntr 2 ω (t ω 1) (t ω 2) (t ω 3) x ≤ Crq) (rj : ℂ)
    (hr : ‖rj‖ ≤ CrTot ntr 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * Pm * |p| / (j : ℝ) ^ 2) :
    ‖rj‖ ≤ Crq * nu * Pm * |p| / (j : ℝ) ^ 2 := by
  have hj' : (10 : ℝ) ≤ j := by exact_mod_cast hj
  refine hr.trans ?_
  gcongr
  exact hCr _ (by positivity) (by rw [div_le_div_iff₀ (by linarith) (by norm_num)]; linarith)

/-- **The tail bound, μ = ν − 2** (families ν − 2 and +1, 3 triples). Given §10.2's certified sups S, B2's and
B6's weights, and B3 + B5's reduction of r_j to CrTot at x = 1/j (all outside Lean, valid for j ≥ max(2ν, 10)),
|ΔR_j/K_ν| ≤ 28.4492 |p| ν/j². -/
theorem tail_minus (nu j : ℕ) (p : ℝ) (hnu : 1 ≤ nu) (hj : 10 ≤ j) (C ρ : Fin 2 → ℂ) (rj : ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![1, 2] i ≤ ![1, Wsup] i * nu)
    (hr : ‖rj‖ ≤ CrTot 3 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * 1 * |p| / (j : ℝ) ^ 2) :
    ‖∑ i, C i * ρ i + rj‖ ≤ 284492 / 10000 * |p| * nu / (j : ℝ) ^ 2 := by
  have hr' := Cr_at nu j p 1 3 (22609 / 1000) zero_le_one hj Cr_three rj hr
  refine (assembly univ C ρ _ _ _ rj nu j p _ 1 (by exact_mod_cast hnu) (fun i _ => hC i) (fun i _ => hρ i)
    hr').trans ?_
  gcongr
  simp [Fin.sum_univ_two, Wsup]
  norm_num

/-- **The tail bound, μ = ν** (families ν, −1 and +1, 6 triples): |ΔR_j/K_ν| ≤ 56.8735 |p| ν/j². -/
theorem tail_zero (nu j : ℕ) (p : ℝ) (hnu : 1 ≤ nu) (hj : 10 ≤ j) (C ρ : Fin 3 → ℂ) (rj : ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i /
      (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![1, 2, 2] i ≤ ![1, Wsup, Wsup] i * nu)
    (hr : ‖rj‖ ≤ CrTot 6 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * 1 * |p| / (j : ℝ) ^ 2) :
    ‖∑ i, C i * ρ i + rj‖ ≤ 568735 / 10000 * |p| * nu / (j : ℝ) ^ 2 := by
  have hr' := Cr_at nu j p 1 6 (45217 / 1000) zero_le_one hj Cr_six rj hr
  refine (assembly univ C ρ _ _ _ rj nu j p _ 1 (by exact_mod_cast hnu) (fun i _ => hC i) (fun i _ => hρ i)
    hr').trans ?_
  gcongr
  simp [Fin.sum_univ_three, Wsup]
  norm_num

/-- **The tail bound, μ = ν + 2** (families ν + 2 and −1, 3 triples, weight P): |ΔR_j/K_ν| ≤ 4.76611×10⁶ |p| ν/j². -/
theorem tail_plus (nu j : ℕ) (p : ℝ) (hnu : 1 ≤ nu) (hj : 10 ≤ j) (C ρ : Fin 2 → ℂ) (rj : ℂ)
    (hC : ∀ i, ‖C i‖ ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2)
    (hρ : ∀ i, ‖ρ i‖ * (nu : ℝ) ^ ![1, 2] i ≤ ![Psup, Wsup] i * nu)
    (hr : ‖rj‖ ≤ CrTot 3 2 ω (t ω 1) (t ω 2) (t ω 3) (1 / j) * nu * Psup * |p| / (j : ℝ) ^ 2) :
    ‖∑ i, C i * ρ i + rj‖ ≤ 4766110 * |p| * nu / (j : ℝ) ^ 2 := by
  have hr' := Cr_at nu j p Psup 3 (22609 / 1000) (by norm_num [Psup]) hj Cr_three rj hr
  refine (assembly univ C ρ _ _ _ rj nu j p _ Psup (by exact_mod_cast hnu) (fun i _ => hC i)
    (fun i _ => hρ i) hr').trans ?_
  gcongr
  simp [Fin.sum_univ_two, Wsup, Psup]
  norm_num

/-- **The Darboux tail is uniform in ν.** If |ΔR_j/K_ν| ≤ C|p|ν/j² for j ≥ j₀ = max(2ν, 10), then
Σ_{j₀ ≤ j < N} |ΔR_j/K_ν| ≤ (3/5) C|p| for every N and every ν ≥ 3. -/
theorem tail_total (f : ℕ → ℝ) (C p : ℝ) (nu N : ℕ) (hnu : 3 ≤ nu) (hC : 0 ≤ C)
    (hf : ∀ j, max (2 * nu) 10 ≤ j → f j ≤ C * |p| * nu / (j : ℝ) ^ 2) :
    ∑ j ∈ Ico (max (2 * nu) 10) N, f j ≤ 3 / 5 * C * |p| := by
  have h10 : 10 ≤ max (2 * nu) 10 := le_max_right _ _
  have hj0 : (10 : ℝ) ≤ ((max (2 * nu) 10 : ℕ) : ℝ) := by exact_mod_cast h10
  refine (tail_sum f (C * |p|) nu _ N (by omega) (by positivity) hf).trans ?_
  have := nu_div_j0 nu hnu
  rw [mul_div_assoc]
  calc C * |p| * (nu / (((max (2 * nu) 10 : ℕ) : ℝ) - 1)) ≤ C * |p| * (3 / 5) := by gcongr
    _ = 3 / 5 * C * |p| := by ring

/-! ## Controls -/

theorem ω_ge : 382213 / 100000 ≤ ω := by
  unfold ω; rw [le_div_iff₀ (by norm_num)]; nlinarith [Real.pi_gt_d6]

/-- r_m is not increasing from m = 0: r₁ < r₀ at the physical ω, so `r_le_succ` needs m ≥ 1. -/
theorem r_le_succ_control : r ω 1 < r ω 0 := by
  have h0 : (4 : ℝ) ^ 2 < r ω 0 ^ 2 := by
    rw [r_sq]
    have := ω_ge
    have hw : (382213 / 100000 : ℝ) ^ 2 ≤ ω ^ 2 := pow_le_pow_left₀ (by norm_num) this 2
    norm_num
    nlinarith
  have h4 : (4 : ℝ) < r ω 0 := (pow_lt_pow_iff_left₀ (by norm_num) (r_pos ω 0).le two_ne_zero).1 h0
  linarith [r1_le]

/-- The surrogate `CrHi` with 3 triples exceeds 22.608, so `CrHi3`'s bound is within 10⁻³ of it. -/
theorem CrHi3_control : ¬ CrHi 3 (9555341 / 2500000) (4260711 / 1000000) (4260711 / 1000000 * (16801147 / 5000000))
    (4260711 / 1000000 * (16801147 / 5000000) * (18655071 / 5000000)) ≤ 22608 / 1000 := by
  norm_num [CrHi]

/-- `tail_sum` with j₀ in place of j₀ − 1 is false: Σ_{2 ≤ j < 8} 1/j² > 1/2. -/
theorem tail_sum_control : ¬ ∀ N : ℕ, ∑ j ∈ Ico 2 N, (1 : ℝ) / (j : ℝ) ^ 2 ≤ 1 / 2 := by
  intro h
  have := h 8
  norm_num [sum_Ico_succ_top] at this

/-- `nu_div_j0` with 1/2 in place of 3/5 is false at ν = 5 (5/9). -/
theorem nu_div_j0_control : ¬ ∀ nu : ℕ, 3 ≤ nu → (nu : ℝ) / ((max (2 * nu) 10 : ℕ) - 1 : ℝ) ≤ 1 / 2 := by
  intro h
  have := h 5 (by norm_num)
  norm_num at this

end

end DSS.Route3
