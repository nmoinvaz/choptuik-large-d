import DSS.Route3HeadB7
import DSS.Route3HeadKernel

/-!
# P6 route 3: the head past the kernel's range (notes/P6_route3.md §11, #1135)

`Route3HeadB7` bounds the head H_μ(ν) of the model `M3 μ 1` (`Route3HeadKernel.Hmu`) by a closed form. With
ω ≤ WH, WL ≤ ω and t₁ = r₀ ≤ T1H (`ω_le`, `ω_ge`, `r0_le`), and j₀ = 2ν for ν ≥ 5, it gives H_μ(ν) ≤ G(ν), where
G(ν) = N P (2 + T1H)²/8 · g(ν) + 2ν · 27P/(2 WL) and g(ν) = 2 + 4(2ν − 1)/3 + (2ν + 2) WH + ν(ν + 2) WH²/4 (`Gq`,
`gpoly`). N is the number of admissible triples, and P bounds |ρ^μ_l|: 1 for μ = ν − 2 and μ = ν (B2), `Psup` for
μ = ν + 2 (B2's limit). Since g(ν + 1) ≤ 2 g(ν) and 2 ≤ L, G(ν + 1) ≤ L G(ν), so G ≤ Λ^head L^ν holds from the first
ν where it holds.

What is proved:

1. `Hmu_le_Gq`: H_{ν+sh}(ν) ≤ G(ν) for every ν ≥ 5 and |sh| ≤ 2, given P.
2. `Gq_step`, `Gq_le_pow`: G(ν + 1) ≤ L G(ν) for ν ≥ 2, so G(ν₁) ≤ Λ L^{ν₁} carries to every ν ≥ ν₁.
3. `head_minus_far`, `head_zero_far`, `head_plus_far`: H ≤ Λ^head L^ν for ν ≥ 21, 19 and 31, with each base
   checked in exact rational arithmetic (`base_minus`, `base_zero`, `base_plus`).

The controls are false statements proved false: one odd step below each base, G exceeds Λ^head L^ν
(`control_base_*`), and at ν = 21 the summed bound of `sum_dR_le` exceeds G/100 (`control_sum_small`).
-/

namespace DSS.Route3HeadBound

open Finset DSS.Route3 DSS.Route3Interior DSS.Route3Split DSS.Route3HeadB7 DSS.Route3.HeadK

noncomputable section

/-- Rational ends of ω and t₁: ω ≤ WH, WL ≤ ω, t₁ = r₀ ≤ T1H. -/
def WH : ℝ := 9555341 / 2500000
def WL : ℝ := 382213 / 100000
def T1H : ℝ := 4260711 / 1000000

def gpoly (nu : ℝ) : ℝ := 2 + 4 * (2 * nu - 1) / 3 + (2 * nu + 2) * WH + nu * (nu + 2) * WH ^ 2 / 4

/-- The closed form of the head with ω and t₁ at their rational ends. -/
def Gq (N P nu : ℝ) : ℝ := N * P * ((2 + T1H) ^ 2 / 8) * gpoly nu + 2 * nu * (27 * P / (2 * WL))

theorem two_le_L : (2 : ℝ) ≤ (Lexp : ℝ) := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]; norm_num

theorem Gq_step (N P nu : ℝ) (hN : 0 ≤ N) (hP : 0 ≤ P) (hnu : 2 ≤ nu) :
    Gq N P (nu + 1) ≤ (Lexp : ℝ) * Gq N P nu := by
  have hg : gpoly (nu + 1) ≤ 2 * gpoly nu := by
    unfold gpoly WH; nlinarith
  have hg0 : 0 ≤ gpoly nu := by unfold gpoly WH; nlinarith
  have hA : 0 ≤ N * P * ((2 + T1H) ^ 2 / 8) := by unfold T1H; positivity
  have hW : 0 ≤ 27 * P / (2 * WL) := by unfold WL; positivity
  have hG0 : 0 ≤ Gq N P nu := by unfold Gq; have : 0 ≤ 2 * nu := by linarith
                                 positivity
  calc Gq N P (nu + 1) = N * P * ((2 + T1H) ^ 2 / 8) * gpoly (nu + 1) + 2 * (nu + 1) * (27 * P / (2 * WL)) := rfl
    _ ≤ N * P * ((2 + T1H) ^ 2 / 8) * (2 * gpoly nu) + 2 * (2 * nu) * (27 * P / (2 * WL)) :=
        add_le_add (mul_le_mul_of_nonneg_left hg hA) (mul_le_mul_of_nonneg_right (by linarith) hW)
    _ = 2 * Gq N P nu := by unfold Gq; ring
    _ ≤ (Lexp : ℝ) * Gq N P nu := mul_le_mul_of_nonneg_right two_le_L hG0

theorem Gq_le_pow (N P Λ : ℝ) (hN : 0 ≤ N) (hP : 0 ≤ P) (n1 : ℕ) (h2 : 2 ≤ n1)
    (hb : Gq N P n1 ≤ Λ * (Lexp : ℝ) ^ n1) {n : ℕ} (hn : n1 ≤ n) : Gq N P n ≤ Λ * (Lexp : ℝ) ^ n := by
  induction n, hn using Nat.le_induction with
  | base => exact hb
  | succ m hm ih =>
    have hL0 : (0 : ℝ) ≤ Lexp := le_trans (by norm_num) two_le_L
    push_cast
    calc Gq N P ((m : ℝ) + 1) ≤ (Lexp : ℝ) * Gq N P m := Gq_step N P m hN hP (by exact_mod_cast h2.trans hm)
      _ ≤ (Lexp : ℝ) * (Λ * (Lexp : ℝ) ^ m) := mul_le_mul_of_nonneg_left ih hL0
      _ = Λ * (Lexp : ℝ) ^ (m + 1) := by ring

theorem base_minus : Gq 3 1 (21 : ℕ) ≤ 11013 / 1000000 * (Lexp : ℝ) ^ 21 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H]; norm_num

theorem base_zero : Gq 6 1 (19 : ℕ) ≤ 58818 / 1000000 * (Lexp : ℝ) ^ 19 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H]; norm_num

theorem base_plus : Gq 3 Psup (31 : ℕ) ≤ 33073 / 10000 * (Lexp : ℝ) ^ 31 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H, Psup]; norm_num

/-- Control: one odd step below each base the closed form exceeds Λ^head L^ν. -/
theorem control_base_minus : ¬ Gq 3 1 (19 : ℕ) ≤ 11013 / 1000000 * (Lexp : ℝ) ^ 19 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H]; norm_num

theorem control_base_zero : ¬ Gq 6 1 (17 : ℕ) ≤ 58818 / 1000000 * (Lexp : ℝ) ^ 17 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H]; norm_num

theorem control_base_plus : ¬ Gq 3 Psup (29 : ℕ) ≤ 33073 / 10000 * (Lexp : ℝ) ^ 29 := by
  rw [show (Lexp : ℝ) = 208756851758619 / 100000000000000 by simp [Lexp]]
  simp only [Gq, gpoly, WH, WL, T1H, Psup]; norm_num

/-- B7 summed over j < 2ν with ω and t₁ at their rational ends, for ν ≥ 5 (where j₀ = 2ν). -/
theorem Hmu_le_Gq (sh : ℤ) (hsh : |sh| ≤ 2) (nu : ℕ) (hnu : 5 ≤ nu) {P : ℝ} (hP1 : 1 ≤ P)
    (hP : ∀ l, ‖rho ω ((nu : ℝ) + sh) nu l‖ ≤ P) :
    Hmu sh nu ≤ Gq (trip nu ((nu : ℝ) + sh)).card P nu := by
  have hw0 := ω_pos
  have hw2 : ω ^ 2 ≤ 20 := by linarith [ω_sq_le]
  have hnu5 : (5 : ℝ) ≤ nu := by exact_mod_cast hnu
  have hnu3 : (3 : ℝ) ≤ nu := by linarith
  have hshR : |(sh : ℝ)| ≤ 2 := by rw [← Int.cast_abs]; exact_mod_cast hsh
  have hmu : |(nu : ℝ) + sh| ≤ nu + 2 := by
    refine (abs_add_le _ _).trans ?_
    rw [abs_of_nonneg (by positivity : (0 : ℝ) ≤ nu)]; linarith
  have hgap : (nu : ℝ) + sh ≠ nu → 1 ≤ |(nu : ℝ) - (nu + sh)| := by
    intro h
    have h0 : sh ≠ 0 := by rintro rfl; simp at h
    rw [show (nu : ℝ) - (nu + sh) = -(sh : ℝ) by ring, abs_neg, ← Int.cast_abs]
    exact_mod_cast Int.one_le_abs h0
  have hsum := sum_dR_le ω hw0 hw2 (1 : ℂ) (by simp) hnu3 hmu hgap hP1 hP (2 * nu - 1)
  have hn : ((2 * nu - 1 : ℕ) : ℝ) = 2 * nu - 1 := by
    rw [Nat.cast_sub (by omega)]; push_cast; ring
  rw [hn] at hsum
  unfold Hmu
  rw [max_eq_left (by omega : 10 ≤ 2 * nu), show 2 * nu = 2 * nu - 1 + 1 by omega]
  refine hsum.trans ?_
  have hwH : ω ≤ WH := by unfold WH; exact ω_le
  have hwL : WL ≤ ω := by unfold WL; exact ω_ge
  have ht1 : t ω 1 ≤ T1H := by rw [t_one]; unfold T1H; exact r0_le
  have ht0 : 0 ≤ t ω 1 := (t_pos ω 1).le
  have hA : (2 + t ω 1) ^ 2 / 8 ≤ (2 + T1H) ^ 2 / 8 :=
    div_le_div_of_nonneg_right (pow_le_pow_left₀ (by linarith) (by linarith) 2) (by norm_num)
  have hK : 0 ≤ ((trip nu ((nu : ℝ) + sh)).card : ℝ) * P := mul_nonneg (Nat.cast_nonneg _) (by linarith)
  have hc0 := c2_nonneg ω nu hw0.le (by positivity)
  have hpos : (0 : ℝ) < 2 * nu - 1 + 1 / 2 := by linarith
  have hfr0 : 0 ≤ 1 / ((2 * nu : ℝ) - 1 + 1 / 2) := by positivity
  have hfr2 : 1 / ((2 * nu : ℝ) - 1 + 1 / 2) ≤ 2 := by rw [div_le_iff₀ hpos]; linarith
  have hB0 : 0 ≤ 2 + 4 * (2 * (nu : ℝ) - 1) / 3 + c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)) := by
    have := mul_nonneg hc0 (by linarith : (0 : ℝ) ≤ 2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2))
    linarith
  have hB : 2 + 4 * (2 * (nu : ℝ) - 1) / 3 + c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)) ≤ gpoly nu := by
    have h1 : c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)) ≤ c2 ω nu * 2 :=
      mul_le_mul_of_nonneg_left (by linarith) hc0
    have hsq : ω ^ 2 ≤ WH ^ 2 := pow_le_pow_left₀ hw0.le hwH 2
    have h2 : c2 ω nu * 2 ≤ (2 * nu + 2) * WH + nu * (nu + 2) * WH ^ 2 / 4 := by
      unfold c2
      have e1 := mul_le_mul_of_nonneg_left hwH (by positivity : (0 : ℝ) ≤ 2 * nu + 2)
      have e2 := mul_le_mul_of_nonneg_left hsq (by positivity : (0 : ℝ) ≤ nu * (nu + 2) / 4)
      nlinarith
    unfold gpoly; linarith
  have hD : 27 * P / (2 * ω) ≤ 27 * P / (2 * WL) :=
    div_le_div_of_nonneg_left (by linarith) (by unfold WL; norm_num) (by linarith)
  have e1 : ((trip nu ((nu : ℝ) + sh)).card : ℝ) * P * ((2 + t ω 1) ^ 2 / 8)
        * (2 + 4 * (2 * (nu : ℝ) - 1) / 3 + c2 ω nu * (2 - 1 / (2 * (nu : ℝ) - 1 + 1 / 2)))
      ≤ ((trip nu ((nu : ℝ) + sh)).card : ℝ) * P * ((2 + T1H) ^ 2 / 8) * gpoly nu :=
    mul_le_mul (mul_le_mul_of_nonneg_left hA hK) hB hB0 (mul_nonneg hK (by unfold T1H; positivity))
  have e2 : (2 * (nu : ℝ) - 1 + 1) * (27 * P / (2 * ω)) ≤ 2 * nu * (27 * P / (2 * WL)) := by
    rw [show (2 * (nu : ℝ) - 1 + 1) = 2 * nu by ring]
    exact mul_le_mul_of_nonneg_left hD (by positivity)
  unfold Gq
  linarith

/-- Control: at ν = 21 (n = 41, N = 3, P = 1) the right side of `sum_dR_le` exceeds G/100. -/
theorem control_sum_small :
    ¬ (3 : ℝ) * 1 * ((2 + t ω 1) ^ 2 / 8) * (2 + 4 * 41 / 3 + c2 ω 21 * (2 - 1 / (41 + 1 / 2)))
        + (41 + 1) * (27 * 1 / (2 * ω)) ≤ Gq 3 1 (21 : ℕ) / 100 := by
  intro h
  have hw := ω_ge
  have hw0 := ω_pos
  have ht0 : 0 ≤ t ω 1 := (t_pos ω 1).le
  have hA : (1 : ℝ) / 2 ≤ (2 + t ω 1) ^ 2 / 8 := by nlinarith
  have hc : (21 : ℝ) * 23 * (382213 / 100000) ^ 2 / 8 ≤ c2 ω 21 := by
    have := mul_le_mul hw hw (by norm_num) hw0.le
    unfold c2; nlinarith
  have hB : (2 : ℝ) + 4 * 41 / 3 + 21 * 23 * (382213 / 100000) ^ 2 / 8 * (2 - 1 / (41 + 1 / 2))
      ≤ 2 + 4 * 41 / 3 + c2 ω 21 * (2 - 1 / (41 + 1 / 2)) :=
    by linarith [mul_le_mul_of_nonneg_right hc (by norm_num : (0 : ℝ) ≤ 2 - 1 / (41 + 1 / 2))]
  have hAB := mul_le_mul hA hB (by norm_num) (by positivity)
  have hD : 0 ≤ 27 * 1 / (2 * ω) := by positivity
  have hG : Gq 3 1 (21 : ℕ) / 100
      < 3 * (1 / 2 * (2 + 4 * 41 / 3 + 21 * 23 * (382213 / 100000) ^ 2 / 8 * (2 - 1 / (41 + 1 / 2)))) := by
    simp only [Gq, gpoly, WH, WL, T1H]; norm_num
  nlinarith

theorem head_minus_far (nu : ℕ) (hnu : 21 ≤ nu) : Hmu (-2) nu ≤ 11013 / 1000000 * (Lexp : ℝ) ^ nu := by
  have h5 : (5 : ℝ) ≤ nu := by exact_mod_cast (show 5 ≤ nu by omega)
  have e : (nu : ℝ) + ((-2 : ℤ) : ℝ) = nu - 2 := by push_cast; ring
  have hP : ∀ l, ‖rho ω ((nu : ℝ) + ((-2 : ℤ) : ℝ)) nu l‖ ≤ 1 := fun l => by
    rw [e]; refine B2_le_one ω _ _ ?_ l
    rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
  refine (Hmu_le_Gq (-2) (by norm_num) nu (by omega) le_rfl hP).trans ?_
  rw [e, card_trip_minus, Nat.cast_ofNat]
  exact Gq_le_pow 3 1 _ (by norm_num) (by norm_num) 21 (by norm_num) base_minus hnu

theorem head_zero_far (nu : ℕ) (hnu : 19 ≤ nu) : Hmu 0 nu ≤ 58818 / 1000000 * (Lexp : ℝ) ^ nu := by
  have e : (nu : ℝ) + ((0 : ℤ) : ℝ) = nu := by push_cast; ring
  have hP : ∀ l, ‖rho ω ((nu : ℝ) + ((0 : ℤ) : ℝ)) nu l‖ ≤ 1 := fun l => by
    rw [e, rho_self, norm_one]
  refine (Hmu_le_Gq 0 (by norm_num) nu (by omega) le_rfl hP).trans ?_
  rw [e, card_trip_zero, Nat.cast_ofNat]
  exact Gq_le_pow 6 1 _ (by norm_num) (by norm_num) 19 (by norm_num) base_zero hnu

theorem head_plus_far (nu : ℕ) (hnu : 31 ≤ nu) : Hmu 2 nu ≤ 33073 / 10000 * (Lexp : ℝ) ^ nu := by
  have h5 : (5 : ℝ) ≤ nu := by exact_mod_cast (show 5 ≤ nu by omega)
  have e : (nu : ℝ) + ((2 : ℤ) : ℝ) = nu + 2 := by push_cast; ring
  have hP : ∀ l, ‖rho ω ((nu : ℝ) + ((2 : ℤ) : ℝ)) nu l‖ ≤ Psup := fun l => by
    rw [e]
    refine (B2_le_Plim ω _ _ ?_ l).trans (P_le nu (by linarith))
    rw [abs_of_nonneg (by linarith), abs_of_nonneg (by linarith)]; linarith
  refine (Hmu_le_Gq 2 (by norm_num) nu (by omega) (by unfold Psup; norm_num) hP).trans ?_
  rw [e, card_trip_plus, Nat.cast_ofNat]
  exact Gq_le_pow 3 Psup _ (by norm_num) (by unfold Psup; norm_num) 31 (by norm_num) base_plus hnu

end

end DSS.Route3HeadBound
