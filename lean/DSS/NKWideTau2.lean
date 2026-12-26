import DSS.NKWideTau

/-!
# `τ`: the cascade from `δE` to `δG` (proof/A_all.md §7 "τ", "The small terms, written out"; nk_box.py:102-111; row 83; #1329)

At a real `e` with a real center `(Y, ω)`, the real field `E` and the field `Ẽ` of `F̃` (`H` frozen above `N₀`) differ by at most `δE`
(`NKWideTau.delta_E`). Here the changes of `c, W, Z, G, P, Y₁, Z₁, R₁` follow, each from the previous one, as exact inequalities
(`exp_sub_one`, `c_diff`, `W_diff`, `Z_diff`, `G_diff`, `P_diff`, `Y1_diff`, `Z1_diff`, `R1_diff`), with the second-order terms kept.
The note keeps the first order and multiplies each step by 1.01; the second-order terms are in the statements here, so that the
program's `τ` is a finite check on numbers (`NKWideTau3.lean`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTau2

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideTau DSS.NKComplexE

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`c` changes by `‖c‖ (ρ/2 δE) e^{ρ/2 δE}`** (`c̃ = c exp(½∫(Ẽ − E))`). -/
theorem c_diff (E Et : S ρ) {dE : ℝ} (h : ‖Et - E‖ ≤ dE) :
    ‖cOf ρ Et - cOf ρ E‖ ≤ ‖cOf ρ E‖ * (ρ / 2 * dE * Real.exp (ρ / 2 * dE)) := by
  have hρ : 0 < ρ := Fact.out
  have h1 : cOf ρ Et - cOf ρ E = cOf ρ E * (NormedSpace.exp ((1 / 2 : ℂ) • integ ρ 0 (Et - E)) - 1) := by
    rw [cOf_sub Et E]; ring_nf
  rw [h1]
  refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left ?_ (norm_nonneg _))
  set a := (1 / 2 : ℂ) • integ ρ 0 (Et - E) with ha
  have h1 : ‖a‖ ≤ ρ / 2 * dE := by
    rw [ha, norm_smul]
    have := (ContinuousLinearMap.le_opNorm (integ ρ 0) (Et - E))
    have h2 := (norm_integ_le (ρ := ρ) (k := 0))
    have h3 : ‖integ ρ 0 (Et - E)‖ ≤ ρ * dE := this.trans (mul_le_mul h2 h (norm_nonneg _) hρ.le)
    simp only [norm_div, norm_one, Complex.norm_ofNat]
    linarith
  calc ‖NormedSpace.exp a - 1‖ ≤ ‖a‖ * Real.exp ‖a‖ := norm_exp_sub_one_le a
    _ ≤ ρ / 2 * dE * Real.exp (ρ / 2 * dE) :=
        mul_le_mul h1 (Real.exp_le_exp.2 h1) (Real.exp_pos _).le ((norm_nonneg _).trans h1)

/-- **`W = cY`**. -/
theorem W_diff (Y E Et : S ρ) {dc : ℝ} (h : ‖cOf ρ Et - cOf ρ E‖ ≤ dc) :
    ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dc * ‖Y‖ := by
  have : Wof ρ Y Et - Wof ρ Y E = (cOf ρ Et - cOf ρ E) * Y := by unfold Wof; ring
  rw [this]
  exact (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right h (norm_nonneg _))

/-- **`Z = B(W)`**, `‖B‖ ≤ 1/ρ`. -/
theorem Z_diff {ω : ℝ} (hω : ω ≠ 0) (Y E Et : S ρ) {dW : ℝ} (h : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW) :
    ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dW / ρ := by
  have hρ : 0 < ρ := Fact.out
  have : Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E = Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) := by
    unfold Zof; rw [map_sub]
  rw [this]
  calc ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E)‖ ≤ ‖Bop ρ 0 (ω : ℂ)‖ * ‖Wof ρ Y Et - Wof ρ Y E‖ := (Bop ρ 0 (ω : ℂ)).le_opNorm _
    _ ≤ 1 / ρ * dW := mul_le_mul (norm_Bop_real_le ρ 0 hω) h (norm_nonneg _) (by positivity)
    _ = dW / ρ := by ring

/-- **`G = cZ`**: `G̃ − G = (c̃ − c) Z̃ + c (Z̃ − Z)`, so `δG ≤ δc (‖Z‖ + δZ) + ‖c‖ δZ`. -/
theorem G_diff (ω : ℂ) (Y E Et : S ρ) {dc dZ nZ : ℝ} (hc : ‖cOf ρ Et - cOf ρ E‖ ≤ dc)
    (hZ : ‖Zof ρ ω Y Et - Zof ρ ω Y E‖ ≤ dZ) (hnZ : ‖Zof ρ ω Y E‖ ≤ nZ) :
    ‖Gof ρ ω Y Et - Gof ρ ω Y E‖ ≤ dc * (nZ + dZ) + ‖cOf ρ E‖ * dZ := by
  have h1 : Gof ρ ω Y Et - Gof ρ ω Y E = (cOf ρ Et - cOf ρ E) * Zof ρ ω Y Et + cOf ρ E * (Zof ρ ω Y Et - Zof ρ ω Y E) := by
    unfold Gof; ring
  have hZt : ‖Zof ρ ω Y Et‖ ≤ nZ + dZ := by
    calc ‖Zof ρ ω Y Et‖ = ‖(Zof ρ ω Y Et - Zof ρ ω Y E) + Zof ρ ω Y E‖ := by congr 1; abel
      _ ≤ _ := ((norm_add_le _ _).trans (add_le_add hZ hnZ)).trans (le_of_eq (add_comm _ _))
  have hdc0 : 0 ≤ dc := (norm_nonneg _).trans hc
  rw [h1]
  refine (norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hc hZt (norm_nonneg _) hdc0)) ?_)
  exact (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_left hZ (norm_nonneg _))

/-- **`P = ½(Y² + e u Z²)`**: `P̃ − P = ½ e u (Z̃ − Z)(Z̃ + Z)`. -/
theorem P_diff {e : ℝ} (he : 0 ≤ e) (ω : ℂ) (Y E Et : S ρ) {dZ nZ : ℝ} (hZ : ‖Zof ρ ω Y Et - Zof ρ ω Y E‖ ≤ dZ)
    (hnZ : ‖Zof ρ ω Y E‖ ≤ nZ) :
    ‖Pof ρ e ω Y Et - Pof ρ e ω Y E‖ ≤ 1 / 2 * (e * (ρ * (dZ * (2 * nZ + dZ)))) := by
  have hρ : 0 < ρ := Fact.out
  have h1 : Pof ρ e ω Y Et - Pof ρ e ω Y E = (1 / 2 : ℂ) • ((e : ℂ) • (uEl ρ * ((Zof ρ ω Y Et - Zof ρ ω Y E) *
      (Zof ρ ω Y Et + Zof ρ ω Y E)))) := by
    unfold Pof
    rw [← smul_sub, add_sub_add_left_eq_sub, ← smul_sub, ← mul_sub]
    congr 3
    ring
  have hdZ0 : 0 ≤ dZ := (norm_nonneg _).trans hZ
  have hnZ0 : 0 ≤ nZ := (norm_nonneg _).trans hnZ
  have hsum : ‖Zof ρ ω Y Et + Zof ρ ω Y E‖ ≤ 2 * nZ + dZ := by
    have : Zof ρ ω Y Et + Zof ρ ω Y E = (Zof ρ ω Y Et - Zof ρ ω Y E) + 2 • Zof ρ ω Y E := by
      rw [two_smul]; abel
    rw [this]
    refine (norm_add_le _ _).trans ?_
    have : ‖(2 : ℕ) • Zof ρ ω Y E‖ ≤ 2 * nZ := by
      rw [← Nat.cast_smul_eq_nsmul ℂ, norm_smul]
      simp only [Nat.cast_ofNat, Complex.norm_ofNat]
      linarith
    linarith
  rw [h1, norm_smul, norm_smul]
  have h2 : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  have h3 : ‖(e : ℂ)‖ = e := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he]
  rw [h2, h3]
  have h4 : ‖uEl ρ * ((Zof ρ ω Y Et - Zof ρ ω Y E) * (Zof ρ ω Y Et + Zof ρ ω Y E))‖ ≤ ρ * (dZ * (2 * nZ + dZ)) :=
    (norm_mul_le _ _).trans (mul_le_mul norm_uEl_le ((norm_mul_le _ _).trans (mul_le_mul hZ hsum (norm_nonneg _) hdZ0))
      (norm_nonneg _) hρ.le)
  have : 0 ≤ e * ‖uEl ρ * ((Zof ρ ω Y Et - Zof ρ ω Y E) * (Zof ρ ω Y Et + Zof ρ ω Y E))‖ := by positivity
  nlinarith

/-- `Y₁ = (1 + e₁ u E) Y`. -/
noncomputable def Y1of (e : ℝ) (Y E : S ρ) : S ρ := (1 + (e1 e : ℂ) • (uEl ρ * E)) * Y

theorem norm_e1_smul_uEl_mul {e : ℝ} (he : 0 ≤ e ∧ e < 1) (f : S ρ) : ‖(e1 e : ℂ) • (uEl ρ * f)‖ ≤ e1 e * (ρ * ‖f‖) := by
  rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (e1_nonneg he)]
  exact mul_le_mul_of_nonneg_left (norm_uEl_mul_le f) (e1_nonneg he)

theorem norm_one_add_le {e : ℝ} (he : 0 ≤ e ∧ e < 1) (E : S ρ) {nE : ℝ} (h : ‖E‖ ≤ nE) :
    ‖(1 + (e1 e : ℂ) • (uEl ρ * E))‖ ≤ 1 + e1 e * (ρ * nE) := by
  have hρ : 0 < ρ := Fact.out
  have h1 : ‖(1 : S ρ)‖ ≤ 1 := by
    have : ‖(1 : S ρ)‖ = ‖((1 : Fin1 (wt ρ 0)) : S ρ)‖ := rfl
    rw [this, Alg.norm_ofFin, Fin1.norm_eq]; exact (Fin1.norm_one' (w := wt ρ 0)).le
  refine (norm_add_le _ _).trans (add_le_add h1 ((norm_e1_smul_uEl_mul he E).trans ?_))
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h hρ.le) (e1_nonneg he)

/-- **`Y₁`**: `Ỹ₁ − Y₁ = e₁ u (Ẽ − E) Y`. -/
theorem Y1_diff {e : ℝ} (he : 0 ≤ e ∧ e < 1) (Y E Et : S ρ) {dE : ℝ} (h : ‖Et - E‖ ≤ dE) :
    ‖Y1of e Y Et - Y1of e Y E‖ ≤ e1 e * (ρ * dE) * ‖Y‖ := by
  have : Y1of e Y Et - Y1of e Y E = ((e1 e : ℂ) • (uEl ρ * (Et - E))) * Y := by
    unfold Y1of; rw [mul_sub, smul_sub]; ring
  rw [this]
  refine (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right ((norm_e1_smul_uEl_mul he _).trans ?_) (norm_nonneg _))
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h (Fact.out : 0 < ρ).le) (e1_nonneg he)

/-- **`Z₁ = (1 + e₁uE)(e u Z)`**. -/
theorem Z1_diff {e : ℝ} (he : 0 ≤ e ∧ e < 1) (ω : ℂ) (Y E Et : S ρ) {dE dZ nZ nE : ℝ} (hE : ‖Et - E‖ ≤ dE)
    (hZ : ‖Zof ρ ω Y Et - Zof ρ ω Y E‖ ≤ dZ) (hnZ : ‖Zof ρ ω Y E‖ ≤ nZ) (hnE : ‖E‖ ≤ nE) :
    ‖Z1of e ω Y Et - Z1of e ω Y E‖ ≤ e * ρ * (e1 e * (ρ * dE) * (nZ + dZ) + (1 + e1 e * (ρ * nE)) * dZ) := by
  have hρ : 0 < ρ := Fact.out
  have h0 : Z1of e ω Y Et - Z1of e ω Y E = ((e1 e : ℂ) • (uEl ρ * (Et - E))) * ((e : ℂ) • (uEl ρ * Zof ρ ω Y Et)) +
      (1 + (e1 e : ℂ) • (uEl ρ * E)) * ((e : ℂ) • (uEl ρ * (Zof ρ ω Y Et - Zof ρ ω Y E))) := by
    unfold Z1of
    simp only [mul_sub, smul_sub, add_mul, one_mul]
    ring_nf
  have hdZ0 : 0 ≤ dZ := (norm_nonneg _).trans hZ
  have hnZ0 : 0 ≤ nZ := (norm_nonneg _).trans hnZ
  have hdE0 : 0 ≤ dE := (norm_nonneg _).trans hE
  have hZt : ‖Zof ρ ω Y Et‖ ≤ nZ + dZ := by
    calc ‖Zof ρ ω Y Et‖ = ‖(Zof ρ ω Y Et - Zof ρ ω Y E) + Zof ρ ω Y E‖ := by congr 1; abel
      _ ≤ _ := ((norm_add_le _ _).trans (add_le_add hZ hnZ)).trans (le_of_eq (add_comm _ _))
  have h3 : ∀ f : S ρ, ‖(e : ℂ) • (uEl ρ * f)‖ ≤ e * (ρ * ‖f‖) := fun f => by
    rw [norm_smul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg he.1]
    exact mul_le_mul_of_nonneg_left (norm_uEl_mul_le f) he.1
  have h1 : ‖(e1 e : ℂ) • (uEl ρ * (Et - E))‖ ≤ e1 e * (ρ * dE) :=
    (norm_e1_smul_uEl_mul he _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hE hρ.le) (e1_nonneg he))
  have h2 : ‖(e : ℂ) • (uEl ρ * Zof ρ ω Y Et)‖ ≤ e * (ρ * (nZ + dZ)) :=
    (h3 _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hZt hρ.le) he.1)
  have h4 : ‖(e : ℂ) • (uEl ρ * (Zof ρ ω Y Et - Zof ρ ω Y E))‖ ≤ e * (ρ * dZ) :=
    (h3 _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hZ hρ.le) he.1)
  have h5 := norm_one_add_le he E hnE
  rw [h0]
  refine (norm_add_le _ _).trans ?_
  have t1 : ‖((e1 e : ℂ) • (uEl ρ * (Et - E))) * ((e : ℂ) • (uEl ρ * Zof ρ ω Y Et))‖ ≤ e1 e * (ρ * dE) * (e * (ρ * (nZ + dZ))) :=
    (norm_mul_le _ _).trans (mul_le_mul h1 h2 (norm_nonneg _) (by have := e1_nonneg he; positivity))
  have t2 : ‖(1 + (e1 e : ℂ) • (uEl ρ * E)) * ((e : ℂ) • (uEl ρ * (Zof ρ ω Y Et - Zof ρ ω Y E)))‖ ≤
      (1 + e1 e * (ρ * nE)) * (e * (ρ * dZ)) :=
    (norm_mul_le _ _).trans (mul_le_mul h5 h4 (norm_nonneg _) (by have := e1_nonneg he; have : 0 ≤ nE := (norm_nonneg _).trans hnE; positivity))
  calc _ ≤ e1 e * (ρ * dE) * (e * (ρ * (nZ + dZ))) + (1 + e1 e * (ρ * nE)) * (e * (ρ * dZ)) := add_le_add t1 t2
    _ = _ := by ring

/-- **`R₁ = e₁ u (P − 2E)`**. -/
theorem R1_diff {e : ℝ} (he : 0 ≤ e ∧ e < 1) (ω : ℂ) (Y E Et : S ρ) {dE dP : ℝ} (hE : ‖Et - E‖ ≤ dE)
    (hP : ‖Pof ρ e ω Y Et - Pof ρ e ω Y E‖ ≤ dP) :
    ‖R1of e ω Y Et - R1of e ω Y E‖ ≤ e1 e * (ρ * (dP + 2 * dE)) := by
  have hρ : 0 < ρ := Fact.out
  have h0 : R1of e ω Y Et - R1of e ω Y E = (e1 e : ℂ) • (uEl ρ * ((Pof ρ e ω Y Et - Pof ρ e ω Y E) - (2 : ℂ) • (Et - E))) := by
    unfold R1of; rw [← smul_sub, ← mul_sub]; congr 2; rw [smul_sub]; abel
  rw [h0]
  refine (norm_e1_smul_uEl_mul he _).trans (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left ?_ hρ.le) (e1_nonneg he))
  refine (norm_sub_le _ _).trans ?_
  have : ‖(2 : ℂ) • (Et - E)‖ ≤ 2 * dE := by
    rw [norm_smul]; simp only [Complex.norm_ofNat]
    exact mul_le_mul_of_nonneg_left hE (by norm_num)
  linarith

end DSS.NKWideTau2
