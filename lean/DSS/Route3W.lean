import DSS.Route3Split

/-!
# P6 route 3: B6's weight W at j₀ (notes/P6_route3.md B6 and §10.2; #1135)

B6 bounds the background labels' weight at the start of the tail: ν|ρ^{±1}_{j₀}| ≤ W = 4.729×10⁻⁴ at
j₀ = max(2ν, 10), with ρ^λ_l = T^λ_l/T^ν_l (`Route3Weights.rho`) at the physical ω = 2π/1.64389375. The notes take the
sup over odd ν ≥ 3 from an arb product for ν ≤ 99 and a hand bound past it. Here it is proved for every natural ν ≥ 3.

With X = (ω/2)² and c = ν², ‖ρ^{+1}_l‖² = ∏_{m<l} fac X c m (`norm_rho_sq`), where
fac X c m = ((m + ½)² + X)((m + 1)² + X)/(((m + ½)² + cX)((m + 1)² + cX)) is the squared ratio of the steps |a^1_m|
and |a^ν_m|. Each factor decreases in X when c ≥ 1 (`fac_anti`), and 3.6521 ≤ X ≤ 3.6522 follows from
3.141592 < π < 3.141593 (`X_ge`, `X_le`). B2(i) (`B2_anti`) brings j₀ ≥ 10 down to l = 10.

What is proved:

1. `norm_rho_sq`, `fac_anti`, `G_anti`: the product form, and that it decreases in X.
2. `W_three`, `W_four`: ν²‖ρ^{+1}_{10}‖² ≤ W² at ν = 3 and 4, by exact rational products at X = 3.6521. At ν = 3
   the ratio to W² is 0.99980, so W is sharp to its fourth digit (`control_W_tight`).
3. `W_five`: for real ν ≥ 5, ν²‖ρ^{+1}_{10}‖² ≤ ∏_{m<10} (1 + (m + ½)²/X)(1 + (m + 1)²/X)/ν³⁸ ≤ W², from
   ((m + ½)² + ν²X)((m + 1)² + ν²X) ≥ ν⁴X² (`fac_le_crude`); the ratio to W² is at most 0.00125.
4. `W_le`: B6, ν‖ρ^{+1}_{j₀}‖ ≤ W for every natural ν ≥ 3 (the `hW` of `Route3Split.lean`), and `weight_pm_W`:
   ‖ρ^{±1}_j‖ν² ≤ Wν for j ≥ j₀.
5. `tail_split_minus_W`, `tail_split_zero_W`, `tail_split_plus_W`: §10's tail bounds for the model with `hW`
   discharged; §10.2's sups (`hC`) remain hypotheses.

Controls, false statements proved false: `control_W_tight` (3‖ρ^{+1}_{10}‖ ≤ 4.728×10⁻⁴ at ν = 3), `control_j9` (the
bound at l = 9 for ν = 3, ratio 1.68 to W²) and `control_nu2` (the bound at ν = 2, ratio 1744).
-/

namespace DSS.Route3W

open Complex Finset DSS.Route3 DSS.Route3Split DSS.Route3Interior

noncomputable section

/-! ## The product form of ‖ρ^{+1}_l‖² -/

/-- The factor of ‖ρ^{+1}_l‖² at step m, with X = (ω/2)² and c = ν². -/
def fac (X c : ℝ) (m : ℕ) : ℝ :=
  (((m : ℝ) + 1 / 2) ^ 2 + X) * (((m : ℝ) + 1) ^ 2 + X) /
    ((((m : ℝ) + 1 / 2) ^ 2 + c * X) * (((m : ℝ) + 1) ^ 2 + c * X))

/-- ∏_{m<l} fac X c m. -/
def G (X c : ℝ) (l : ℕ) : ℝ := ∏ m ∈ range l, fac X c m

theorem fac_nonneg {X c : ℝ} (hX : 0 ≤ X) (hc : 0 ≤ c) (m : ℕ) : 0 ≤ fac X c m := by
  unfold fac; positivity

theorem G_nonneg {X c : ℝ} (hX : 0 ≤ X) (hc : 0 ≤ c) (l : ℕ) : 0 ≤ G X c l :=
  prod_nonneg fun m _ => fac_nonneg hX hc m

/-- ‖ρ^{+1}_l‖² = ∏_{m<l} fac ((ω/2)²) (ν²) m, from |a^λ_m|² (`norm_a_sq`). -/
theorem norm_rho_sq (w nu : ℝ) (l : ℕ) : ‖rho w 1 nu l‖ ^ 2 = G ((w / 2) ^ 2) (nu ^ 2) l := by
  induction l with
  | zero => simp [rho_zero, G]
  | succ l ih =>
    have h1 : (0 : ℝ) < ((l : ℝ) + 1 / 2) ^ 2 + (nu * w / 2) ^ 2 := by positivity
    have h2 : (0 : ℝ) < ((l : ℝ) + 1) ^ 2 + (nu * w / 2) ^ 2 := by positivity
    have h3 : (0 : ℝ) < ((l : ℝ) + 1) ^ 2 := by positivity
    rw [norm_rho_succ, mul_pow, ih]
    simp only [G, prod_range_succ]
    congr 1
    rw [div_pow (‖a w 1 l‖), norm_a_sq, norm_a_sq]
    unfold fac
    field_simp

/-- (A + Y)/(A + cY) ≤ (A + X)/(A + cX) for 0 < X ≤ Y, c ≥ 1 and A ≥ 0. -/
theorem ratio_anti {A X Y c : ℝ} (hA : 0 ≤ A) (hX : 0 < X) (hXY : X ≤ Y) (hc : 1 ≤ c) :
    (A + Y) / (A + c * Y) ≤ (A + X) / (A + c * X) := by
  rw [div_le_div_iff₀ (by nlinarith) (by nlinarith)]
  nlinarith [mul_nonneg hA (mul_nonneg (sub_nonneg.2 hc) (sub_nonneg.2 hXY))]

/-- Each factor decreases in X when c ≥ 1. -/
theorem fac_anti {X Y c : ℝ} (hX : 0 < X) (hXY : X ≤ Y) (hc : 1 ≤ c) (m : ℕ) : fac Y c m ≤ fac X c m := by
  have hY : 0 < Y := hX.trans_le hXY
  unfold fac
  rw [mul_div_mul_comm, mul_div_mul_comm]
  exact mul_le_mul (ratio_anti (by positivity) hX hXY hc) (ratio_anti (by positivity) hX hXY hc)
    (div_nonneg (by positivity) (by nlinarith)) (div_nonneg (by positivity) (by nlinarith))

theorem G_anti {X Y c : ℝ} (hX : 0 < X) (hXY : X ≤ Y) (hc : 1 ≤ c) (l : ℕ) : G Y c l ≤ G X c l :=
  prod_le_prod₀ (fun m _ => fac_nonneg (hX.trans_le hXY).le (by linarith) m) fun m _ => fac_anti hX hXY hc m

/-! ## X = (ω/2)² from π -/

theorem half_ω : ω / 2 = Real.pi / 1.64389375 := by unfold ω; ring

theorem X_ge : (36521 / 10000 : ℝ) ≤ (ω / 2) ^ 2 := by
  rw [half_ω, div_pow, le_div_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6]

theorem X_le : (ω / 2) ^ 2 ≤ (36522 / 10000 : ℝ) := by
  rw [half_ω, div_pow, div_le_iff₀ (by norm_num)]
  nlinarith [Real.pi_gt_d6, Real.pi_lt_d6]

/-! ## B6 at ν = 3, 4 and ν ≥ 5 -/

theorem W_three : (3 : ℝ) ^ 2 * G ((ω / 2) ^ 2) ((3 : ℝ) ^ 2) 10 ≤ Wsup ^ 2 := by
  refine (mul_le_mul_of_nonneg_left (G_anti (by norm_num) X_ge (by norm_num) 10) (by norm_num)).trans ?_
  simp only [G, fac, prod_range_succ, prod_range_zero, Wsup]
  norm_num

theorem W_four : (4 : ℝ) ^ 2 * G ((ω / 2) ^ 2) ((4 : ℝ) ^ 2) 10 ≤ Wsup ^ 2 := by
  refine (mul_le_mul_of_nonneg_left (G_anti (by norm_num) X_ge (by norm_num) 10) (by norm_num)).trans ?_
  simp only [G, fac, prod_range_succ, prod_range_zero, Wsup]
  norm_num

/-- fac X c m ≤ (1 + (m + ½)²/X₀)(1 + (m + 1)²/X₀)/c² for 0 < X₀ ≤ X and c > 0. -/
theorem fac_le_crude {X₀ X c : ℝ} (h0 : 0 < X₀) (hX : X₀ ≤ X) (hc : 0 < c) (m : ℕ) :
    fac X c m ≤ (1 + ((m : ℝ) + 1 / 2) ^ 2 / X₀) * (1 + ((m : ℝ) + 1) ^ 2 / X₀) / c ^ 2 := by
  have hX' : 0 < X := h0.trans_le hX
  set A := ((m : ℝ) + 1 / 2) ^ 2 with hA
  set B := ((m : ℝ) + 1) ^ 2 with hB
  have hA0 : 0 ≤ A := by positivity
  have hB0 : 0 ≤ B := by positivity
  have hcX : 0 < c * X := mul_pos hc hX'
  calc fac X c m = (A + X) * (B + X) / ((A + c * X) * (B + c * X)) := rfl
    _ ≤ (A + X) * (B + X) / ((c * X) ^ 2) :=
        div_le_div_of_nonneg_left (by positivity) (by positivity)
          (by nlinarith [mul_nonneg hA0 hB0, mul_nonneg (add_nonneg hA0 hB0) hcX.le])
    _ = (1 + A / X) * (1 + B / X) / c ^ 2 := by field_simp; ring
    _ ≤ (1 + A / X₀) * (1 + B / X₀) / c ^ 2 := by gcongr

/-- ∏_{m<10} (1 + (m + ½)²/X₀)(1 + (m + 1)²/X₀) at X₀ = 3.6521. -/
def Kc : ℝ := ∏ m ∈ range 10,
  (1 + ((m : ℝ) + 1 / 2) ^ 2 / (36521 / 10000)) * (1 + ((m : ℝ) + 1) ^ 2 / (36521 / 10000))

theorem Kc_nonneg : 0 ≤ Kc := prod_nonneg fun m _ => by positivity

theorem Kc_le : Kc / 5 ^ 38 ≤ Wsup ^ 2 := by
  simp only [Kc, prod_range_succ, prod_range_zero, Wsup]
  norm_num

theorem W_five (nu : ℝ) (hnu : 5 ≤ nu) : nu ^ 2 * G ((ω / 2) ^ 2) (nu ^ 2) 10 ≤ Wsup ^ 2 := by
  have hn : 0 < nu := by linarith
  have hG : G ((ω / 2) ^ 2) (nu ^ 2) 10 ≤ Kc / (nu ^ 2) ^ 20 := by
    have e : Kc / (nu ^ 2) ^ 20 = ∏ m ∈ range 10,
        (1 + ((m : ℝ) + 1 / 2) ^ 2 / (36521 / 10000)) * (1 + ((m : ℝ) + 1) ^ 2 / (36521 / 10000)) /
          (nu ^ 2) ^ 2 := by
      rw [prod_div_distrib, prod_const, card_range, Kc]
      ring
    rw [e]
    exact prod_le_prod₀ (fun m _ => fac_nonneg (by positivity) (by positivity) m)
      fun m _ => fac_le_crude (by norm_num) X_ge (by positivity) m
  calc nu ^ 2 * G ((ω / 2) ^ 2) (nu ^ 2) 10 ≤ nu ^ 2 * (Kc / (nu ^ 2) ^ 20) :=
        mul_le_mul_of_nonneg_left hG (by positivity)
    _ = Kc / nu ^ 38 := by field_simp
    _ ≤ Kc / 5 ^ 38 := div_le_div_of_nonneg_left Kc_nonneg (by norm_num) (pow_le_pow_left₀ (by norm_num) hnu 38)
    _ ≤ Wsup ^ 2 := Kc_le

/-! ## B6 -/

/-- **B6: ν|ρ^{+1}_{j₀}| ≤ W = 4.729×10⁻⁴ at j₀ = max(2ν, 10) for every natural ν ≥ 3** (`Route3Split`'s `hW`). -/
theorem W_le (nu : ℕ) (hnu : 3 ≤ nu) : (nu : ℝ) * ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ Wsup := by
  have hn : (3 : ℝ) ≤ nu := by exact_mod_cast hnu
  have h10 : ‖rho ω 1 nu (max (2 * nu) 10)‖ ≤ ‖rho ω 1 nu 10‖ :=
    B2_anti ω 1 nu (by rw [abs_one, abs_of_nonneg (by linarith)]; linarith) (le_max_right _ _)
  have hsq : ((nu : ℝ) * ‖rho ω 1 nu 10‖) ^ 2 ≤ Wsup ^ 2 := by
    rw [mul_pow, norm_rho_sq]
    rcases (by omega : nu = 3 ∨ nu = 4 ∨ 5 ≤ nu) with h | h | h
    · subst h; exact_mod_cast W_three
    · subst h; exact_mod_cast W_four
    · exact W_five nu (by exact_mod_cast h)
  have hW : (0 : ℝ) < Wsup := by unfold Wsup; norm_num
  have h0 : 0 ≤ (nu : ℝ) * ‖rho ω 1 nu 10‖ := by positivity
  have : (nu : ℝ) * ‖rho ω 1 nu 10‖ ≤ Wsup := by nlinarith
  exact (mul_le_mul_of_nonneg_left h10 (by positivity)).trans this

/-- B6 carried to every j ≥ j₀ and both background labels: ‖ρ^{±1}_j‖ν² ≤ Wν. -/
theorem weight_pm_W (nu j : ℕ) (hnu : 3 ≤ nu) (hjn : max (2 * nu) 10 ≤ j) {s : ℝ} (hs : |s| = 1) :
    ‖rho ω s nu j‖ * (nu : ℝ) ^ 2 ≤ Wsup * nu :=
  weight_pm nu j (by omega) hjn hs (W_le nu hnu)

/-! ## §10's tail bounds with `hW` discharged -/

/-- `tail_split_minus` without `hW`: |ΔR_j/K_ν| ≤ 28.4492 |p| ν/j² for μ = ν − 2, given §10.2's sups (`hC`). -/
theorem tail_split_minus_W (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) - 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) - 2) p) ω nu id 0 j] i‖
      ≤ ![56383 / 100000, 92291 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2) :
    ‖dR (M3 ((nu : ℝ) - 2) p) ω nu j‖ ≤ 284492 / 10000 * |p| * nu / (j : ℝ) ^ 2 :=
  tail_split_minus nu j p hnu hj hjn hC (W_le nu hnu)

/-- `tail_split_zero` without `hW`: |ΔR_j/K_ν| ≤ 56.8735 |p| ν/j² for μ = ν, given §10.2's sups (`hC`). -/
theorem tail_split_zero_W (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 (nu : ℝ) p) ω nu id 2 j, Cg (M3 (nu : ℝ) p) ω nu id 1 j, Cg (M3 (nu : ℝ) p) ω nu id 0 j] i‖
      ≤ ![11028 / 10000, 10454 / 10000, 95300 / 100000] i * |p| * (nu : ℝ) ^ ![1, 2, 2] i / (j : ℝ) ^ 2) :
    ‖dR (M3 (nu : ℝ) p) ω nu j‖ ≤ 568735 / 10000 * |p| * nu / (j : ℝ) ^ 2 :=
  tail_split_zero nu j p hnu hj hjn hC (W_le nu hnu)

/-- `tail_split_plus` without `hW`: |ΔR_j/K_ν| ≤ 4766110 |p| ν/j² for μ = ν + 2, given §10.2's sups (`hC`). -/
theorem tail_split_plus_W (nu j : ℕ) (p : ℝ) (hnu : 3 ≤ nu) (hj : 10 ≤ j) (hjn : 2 * nu ≤ j)
    (hC : ∀ i, ‖![Cg (M3 ((nu : ℝ) + 2) p) ω nu id 2 j, Cg (M3 ((nu : ℝ) + 2) p) ω nu id 1 j] i‖
      ≤ ![11776 / 10000, 26324 / 10000] i * |p| * (nu : ℝ) ^ ![1, 2] i / (j : ℝ) ^ 2) :
    ‖dR (M3 ((nu : ℝ) + 2) p) ω nu j‖ ≤ 4766110 * |p| * nu / (j : ℝ) ^ 2 :=
  tail_split_plus nu j p hnu hj hjn hC (W_le nu hnu)

/-! ## Controls: false statements proved false -/

/-- From b² < ν²G(X₁, ν², l) with X₁ ≥ (ω/2)², ν‖ρ^{+1}_l‖ ≤ b is false. -/
theorem not_le_of_G {nu b X₁ : ℝ} (l : ℕ) (hnu : 1 ≤ nu) (hX₁ : (ω / 2) ^ 2 ≤ X₁)
    (h : b ^ 2 < nu ^ 2 * G X₁ (nu ^ 2) l) : ¬ nu * ‖rho ω 1 nu l‖ ≤ b := by
  intro hle
  have hG : G X₁ (nu ^ 2) l ≤ G ((ω / 2) ^ 2) (nu ^ 2) l :=
    G_anti ((by norm_num : (0 : ℝ) < 36521 / 10000).trans_le X_ge) hX₁ (by nlinarith) l
  have h2 : (nu * ‖rho ω 1 nu l‖) ^ 2 ≤ b ^ 2 := pow_le_pow_left₀ (by positivity) hle 2
  rw [mul_pow, norm_rho_sq] at h2
  nlinarith [mul_le_mul_of_nonneg_left hG (sq_nonneg nu)]

/-- W cannot lose its fourth digit: 3‖ρ^{+1}_{10}‖ ≤ 4.728×10⁻⁴ is false at ν = 3 (3‖ρ^{+1}_{10}‖ = 4.72817×10⁻⁴). -/
theorem control_W_tight : ¬ (3 : ℝ) * ‖rho ω 1 3 10‖ ≤ 4728 / 10000000 := by
  refine not_le_of_G 10 (by norm_num) X_le ?_
  simp only [G, fac, prod_range_succ, prod_range_zero]
  norm_num

/-- B6 needs l ≥ 10 at ν = 3: the bound at l = 9 is false (ratio 1.68 to W²). -/
theorem control_j9 : ¬ (3 : ℝ) * ‖rho ω 1 3 9‖ ≤ Wsup := by
  refine not_le_of_G 9 (by norm_num) X_le ?_
  simp only [G, fac, prod_range_succ, prod_range_zero, Wsup]
  norm_num

/-- B6 needs ν ≥ 3: the bound at ν = 2 is false (ratio 1744 to W²). -/
theorem control_nu2 : ¬ (2 : ℝ) * ‖rho ω 1 2 10‖ ≤ Wsup := by
  refine not_le_of_G 10 (by norm_num) X_le ?_
  simp only [G, fac, prod_range_succ, prod_range_zero, Wsup]
  norm_num

end

end DSS.Route3W
