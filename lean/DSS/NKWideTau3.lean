import DSS.NKWideTau2

/-!
# `τ`: the change of the derivative of the field and of `δG` (proof/A_all.md §7 "τ"; nk_box.py:102-111; row 83; #1329)

With the equations `d = H(S(E; d))` and `d̃ = H̃(S(Ẽ; d̃))`, `S(E; d) = Y₁ k + Z₁ B(W · ½∫d + c k) + R₁ d`, the change `δd = ‖d̃ − d‖` is at
most `(T + Δ₁)/(1 − q̃)`, `T = ‖(H − H̃) S(E; d)‖` (the part of the right side above `N₀`, `NKWideTau.norm_Dh_le`) and `Δ₁ = ‖S(Ẽ; d) − S(E; d)‖`
(first order in the changes of the fields, `S_diff`); `δG` of the column changes by `delta_diff`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTau3

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2 DSS.NKComplexE

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem norm_Id'_le (g : S ρ) : ‖Id' g‖ ≤ ρ / 2 * ‖g‖ := by
  unfold Id'
  rw [norm_smul]
  have : ‖(1 / 2 : ℂ)‖ = 1 / 2 := by simp
  rw [this]
  have h3 : ‖integ ρ 0 g‖ ≤ ρ * ‖g‖ := ((integ ρ 0).le_opNorm _).trans
    (mul_le_mul_of_nonneg_right (norm_integ_le ρ 0) (norm_nonneg _))
  linarith

theorem norm_Bop_apply_le {ω : ℝ} (hω : ω ≠ 0) (f : S ρ) : ‖Bop ρ 0 (ω : ℂ) f‖ ≤ 1 / ρ * ‖f‖ :=
  ((Bop ρ 0 (ω : ℂ)).le_opNorm _).trans (mul_le_mul_of_nonneg_right (norm_Bop_real_le ρ 0 hω) (norm_nonneg _))

/-- `S(E; d) = Y₁ k + Z₁ B(W · ½∫d + c k) + R₁ d`, the argument of `H` in the equation for `d`. -/
noncomputable def Sof (e : ℝ) (ω : ℂ) (Y E d k : S ρ) : S ρ :=
  Y1of e Y E * k + Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k) + R1of e ω Y E * d

theorem Id'_sub (g h : S ρ) : Id' g - Id' h = Id' (g - h) := by
  unfold Id'; rw [map_sub, smul_sub]

/-- `S(Ẽ; d̃) − S(Ẽ; d)` is the linear part in `d̃ − d`. -/
theorem S_lin (e : ℝ) (ω : ℂ) (Y E d dt k : S ρ) :
    Sof e ω Y E dt k - Sof e ω Y E d k =
      Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) + R1of e ω Y E * (dt - d) := by
  unfold Sof
  have : Wof ρ Y E * Id' dt + cOf ρ E * k - (Wof ρ Y E * Id' d + cOf ρ E * k) = Wof ρ Y E * Id' (dt - d) := by
    rw [← Id'_sub]; ring
  have h2 : Bop ρ 0 ω (Wof ρ Y E * Id' dt + cOf ρ E * k) - Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k) =
      Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) := by rw [← map_sub, this]
  calc _ = Z1of e ω Y E * (Bop ρ 0 ω (Wof ρ Y E * Id' dt + cOf ρ E * k) - Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k)) +
        R1of e ω Y E * (dt - d) := by ring
    _ = _ := by rw [h2]

/-- **`Δ₁`: `S(Ẽ; d) − S(E; d)`, first order in the changes of the fields.** -/
theorem S_diff {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) (Y E Et d k : S ρ) {K D dY1 dZ1 nZ1 nWt nct dW dc dR1 : ℝ}
    (hk : ‖k‖ ≤ K) (hd : ‖d‖ ≤ D) (hY1 : ‖Y1of e Y Et - Y1of e Y E‖ ≤ dY1)
    (hZ1 : ‖Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E‖ ≤ dZ1) (hnZ1 : ‖Z1of e (ω : ℂ) Y E‖ ≤ nZ1)
    (hWt : ‖Wof ρ Y Et‖ ≤ nWt) (hct : ‖cOf ρ Et‖ ≤ nct) (hW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW)
    (hc : ‖cOf ρ Et - cOf ρ E‖ ≤ dc) (hR1 : ‖R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E‖ ≤ dR1) :
    ‖Sof e (ω : ℂ) Y Et d k - Sof e (ω : ℂ) Y E d k‖ ≤
      dY1 * K + dZ1 * (1 / ρ * (nWt * (ρ / 2 * D) + nct * K)) + nZ1 * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) + dR1 * D := by
  have hρ : 0 < ρ := Fact.out
  have hK : 0 ≤ K := (norm_nonneg _).trans hk
  have hD : 0 ≤ D := (norm_nonneg _).trans hd
  have hId : ‖Id' d‖ ≤ ρ / 2 * D := (norm_Id'_le d).trans (mul_le_mul_of_nonneg_left hd (by positivity))
  have h0 : Sof e (ω : ℂ) Y Et d k - Sof e (ω : ℂ) Y E d k =
      (Y1of e Y Et - Y1of e Y E) * k +
      (Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d + cOf ρ Et * k) +
      Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k) +
      (R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d := by
    unfold Sof
    have : (Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k =
        (Wof ρ Y Et * Id' d + cOf ρ Et * k) - (Wof ρ Y E * Id' d + cOf ρ E * k) := by ring
    rw [this, map_sub]
    ring
  have b1 : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d + cOf ρ Et * k)‖ ≤ 1 / ρ * (nWt * (ρ / 2 * D) + nct * K) := by
    refine (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
    refine (norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hWt hId (norm_nonneg _) ((norm_nonneg _).trans hWt)))
      ((norm_mul_le _ _).trans (mul_le_mul hct hk (norm_nonneg _) ((norm_nonneg _).trans hct))))
  have b2 : ‖Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      1 / ρ * (dW * (ρ / 2 * D) + dc * K) := by
    refine (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
    refine (norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) ((norm_nonneg _).trans hW)))
      ((norm_mul_le _ _).trans (mul_le_mul hc hk (norm_nonneg _) ((norm_nonneg _).trans hc))))
  rw [h0]
  have t1 : ‖(Y1of e Y Et - Y1of e Y E) * k‖ ≤ dY1 * K := (norm_mul_le _ _).trans (mul_le_mul hY1 hk (norm_nonneg _) ((norm_nonneg _).trans hY1))
  have t2 : ‖(Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d + cOf ρ Et * k)‖ ≤
      dZ1 * (1 / ρ * (nWt * (ρ / 2 * D) + nct * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hZ1 b1 (norm_nonneg _) ((norm_nonneg _).trans hZ1))
  have t3 : ‖Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      nZ1 * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hnZ1 b2 (norm_nonneg _) ((norm_nonneg _).trans hnZ1))
  have t4 : ‖(R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d‖ ≤ dR1 * D :=
    (norm_mul_le _ _).trans (mul_le_mul hR1 hd (norm_nonneg _) ((norm_nonneg _).trans hR1))
  have hsum : ∀ a b c d : S ρ, ‖a + b + c + d‖ ≤ ‖a‖ + ‖b‖ + ‖c‖ + ‖d‖ := fun a b c d =>
    (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add (norm_add_le _ _) le_rfl)) le_rfl)
  exact (hsum _ _ _ _).trans (by linarith)

theorem norm_HopT_le {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) (f : S ρ) : ‖HopT ρ N₀ (e : ℂ) f‖ ≤ ‖f‖ := by
  rw [← bd_wt_iff]
  refine Bd.of_le (g := f) (fun p => ?_) (bd_wt_iff.2 le_rfl)
  obtain ⟨j, μ⟩ := p
  rw [coef_HopT, norm_mul, hc_real, Complex.norm_real, Real.norm_eq_abs]
  obtain ⟨a0, a1⟩ := h_mem he (min j N₀)
  have : |1 / (1 + e1 e * (2 * ((min j N₀ : ℕ) : ℝ) + 2))| ≤ 1 := by rw [abs_of_nonneg a0]; exact a1
  have h2 : 0 ≤ ‖Alg.coef (j, μ) f‖ * ρ ^ (j, μ).1 := mul_nonneg (norm_nonneg _) (pow_nonneg (Fact.out : 0 < ρ).le _)
  calc _ = |1 / (1 + e1 e * (2 * ((min j N₀ : ℕ) : ℝ) + 2))| * (‖Alg.coef (j, μ) f‖ * ρ ^ (j, μ).1) := by ring
    _ ≤ 1 * (‖Alg.coef (j, μ) f‖ * ρ ^ (j, μ).1) := mul_le_mul_of_nonneg_right this h2
    _ = _ := by ring

/-- **`δd`**: if `d = H(S(E; d))`, `d̃ = H̃(S(Ẽ; d̃))`, `‖H̃(Z₁ B(W ½∫g) + R₁ g)‖ ≤ q̃ ‖g‖` (the linear part of the equation of `d̃`), `T`
bounds `‖(H − H̃) S(E; d)‖` and `Δ₁` bounds `‖S(Ẽ; d) − S(E; d)‖`, then `‖d̃ − d‖ ≤ (T + Δ₁)/(1 − q̃)`. -/
theorem delta_d {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {ω : ℂ} {Y E Et d dt k : S ρ}
    (hd : d = Hop ρ 0 e (Sof e ω Y E d k)) (hdt : dt = HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k)) {qt : ℝ} (hq : qt < 1)
    (hL : ∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' g) + R1of e ω Y Et * g)‖ ≤ qt * ‖g‖)
    {T Δ1 : ℝ} (hT : ‖Dh ρ e N₀ (Sof e ω Y E d k)‖ ≤ T) (hΔ : ‖Sof e ω Y Et d k - Sof e ω Y E d k‖ ≤ Δ1) :
    ‖dt - d‖ ≤ (T + Δ1) / (1 - qt) := by
  have h1 : dt - d = HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k) +
      HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k) - Dh ρ e N₀ (Sof e ω Y E d k) := by
    have key : HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k) - Hop ρ 0 e (Sof e ω Y E d k) =
        HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k) +
        HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k) - Dh ρ e N₀ (Sof e ω Y E d k) := by
      unfold Dh
      simp only [map_sub, sub_apply]
      abel
    calc dt - d = HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k) - Hop ρ 0 e (Sof e ω Y E d k) := by rw [← hdt, ← hd]
      _ = _ := key
  have h2 : ‖HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k)‖ ≤ qt * ‖dt - d‖ := by
    rw [S_lin]; exact hL _
  have h3 : ‖HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k)‖ ≤ Δ1 := (norm_HopT_le he N₀ _).trans hΔ
  have h4 : ‖dt - d‖ ≤ qt * ‖dt - d‖ + Δ1 + T := by
    calc ‖dt - d‖ = ‖HopT ρ N₀ (e : ℂ) (Sof e ω Y Et dt k - Sof e ω Y Et d k) +
          HopT ρ N₀ (e : ℂ) (Sof e ω Y Et d k - Sof e ω Y E d k) - Dh ρ e N₀ (Sof e ω Y E d k)‖ := congrArg norm h1
      _ ≤ _ := (norm_sub_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add h2 h3)) hT)
  rw [le_div_iff₀ (by linarith)]
  nlinarith

/-- **`δG` of the column changes by**
`(ρ/2) δd (‖G̃‖ + ‖c̃‖‖W̃‖/ρ) + (ρ/2) D δG + (‖c̃‖/ρ)((ρ/2) D δW + δc K) + (δc/ρ)((ρ/2) D ‖W‖ + ‖c‖ K)`. -/
theorem delta_diff {ω : ℝ} (hω : ω ≠ 0) (Y E Et d dt k : S ρ) {K D dd nGt nWt nct nW nc dG dW dc : ℝ} (hk : ‖k‖ ≤ K)
    (hd : ‖d‖ ≤ D) (hdd : ‖dt - d‖ ≤ dd) (hGt : ‖Gof ρ (ω : ℂ) Y Et‖ ≤ nGt) (hWt : ‖Wof ρ Y Et‖ ≤ nWt) (hct : ‖cOf ρ Et‖ ≤ nct)
    (hW : ‖Wof ρ Y E‖ ≤ nW) (hc : ‖cOf ρ E‖ ≤ nc) (hG : ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ dG)
    (hdW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW) (hdc : ‖cOf ρ Et - cOf ρ E‖ ≤ dc) :
    ‖deltaG (ω : ℂ) Y Et k dt - deltaG (ω : ℂ) Y E k d‖ ≤
      ρ / 2 * dd * (nGt + nct * nWt / ρ) + ρ / 2 * D * dG + nct / ρ * (ρ / 2 * D * dW + dc * K) +
        dc / ρ * (ρ / 2 * D * nW + nc * K) := by
  have hρ : 0 < ρ := Fact.out
  have hK : 0 ≤ K := (norm_nonneg _).trans hk
  have hD : 0 ≤ D := (norm_nonneg _).trans hd
  have hdd0 : 0 ≤ dd := (norm_nonneg _).trans hdd
  rw [deltaG_eq, deltaG_eq]
  unfold T1of T2of Mof
  have hId : ‖Id' d‖ ≤ ρ / 2 * D := (norm_Id'_le d).trans (mul_le_mul_of_nonneg_left hd (by positivity))
  have hIdd : ‖Id' dt - Id' d‖ ≤ ρ / 2 * dd := by
    rw [Id'_sub]; exact (norm_Id'_le _).trans (mul_le_mul_of_nonneg_left hdd (by positivity))
  have h0 : Gof ρ (ω : ℂ) Y Et * Id' dt + cOf ρ Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' dt + cOf ρ Et * k) -
      (Gof ρ (ω : ℂ) Y E * Id' d + cOf ρ E * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k)) =
      (Id' dt - Id' d) * Gof ρ (ω : ℂ) Y Et + Id' d * (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E) +
      cOf ρ Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d)) +
      cOf ρ Et * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k) +
      (cOf ρ Et - cOf ρ E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k) := by
    have e1 : Wof ρ Y Et * Id' dt + cOf ρ Et * k - (Wof ρ Y E * Id' d + cOf ρ E * k) =
        Wof ρ Y Et * (Id' dt - Id' d) + ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k) := by ring
    have e2 : Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' dt + cOf ρ Et * k) =
        Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k) +
        (Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d)) +
          Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)) := by
      rw [← map_add, ← map_add]; congr 1
      have : Wof ρ Y Et * Id' dt + cOf ρ Et * k = (Wof ρ Y E * Id' d + cOf ρ E * k) +
          (Wof ρ Y Et * (Id' dt - Id' d) + ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)) := by
        linear_combination e1
      rw [this]
    rw [e2]
    ring
  rw [h0]
  have hMt : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d))‖ ≤ 1 / ρ * (nWt * (ρ / 2 * dd)) :=
    (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
      ((norm_mul_le _ _).trans (mul_le_mul hWt hIdd (norm_nonneg _) ((norm_nonneg _).trans hWt))) (by positivity))
  have hM1 : ‖Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      1 / ρ * (dW * (ρ / 2 * D) + dc * K) :=
    (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
      ((norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hdW hId (norm_nonneg _) ((norm_nonneg _).trans hdW)))
        ((norm_mul_le _ _).trans (mul_le_mul hdc hk (norm_nonneg _) ((norm_nonneg _).trans hdc))))) (by positivity))
  have hM2 : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k)‖ ≤ 1 / ρ * (nW * (ρ / 2 * D) + nc * K) :=
    (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
      ((norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) ((norm_nonneg _).trans hW)))
        ((norm_mul_le _ _).trans (mul_le_mul hc hk (norm_nonneg _) ((norm_nonneg _).trans hc))))) (by positivity))
  have t1 : ‖(Id' dt - Id' d) * Gof ρ (ω : ℂ) Y Et‖ ≤ ρ / 2 * dd * nGt :=
    (norm_mul_le _ _).trans (mul_le_mul hIdd hGt (norm_nonneg _) (by positivity))
  have t2 : ‖Id' d * (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E)‖ ≤ ρ / 2 * D * dG :=
    (norm_mul_le _ _).trans (mul_le_mul hId hG (norm_nonneg _) (by positivity))
  have t3 : ‖cOf ρ Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * (Id' dt - Id' d))‖ ≤ nct * (1 / ρ * (nWt * (ρ / 2 * dd))) :=
    (norm_mul_le _ _).trans (mul_le_mul hct hMt (norm_nonneg _) ((norm_nonneg _).trans hct))
  have t4 : ‖cOf ρ Et * Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d + (cOf ρ Et - cOf ρ E) * k)‖ ≤
      nct * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hct hM1 (norm_nonneg _) ((norm_nonneg _).trans hct))
  have t5 : ‖(cOf ρ Et - cOf ρ E) * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' d + cOf ρ E * k)‖ ≤ dc * (1 / ρ * (nW * (ρ / 2 * D) + nc * K)) :=
    (norm_mul_le _ _).trans (mul_le_mul hdc hM2 (norm_nonneg _) ((norm_nonneg _).trans hdc))
  have hsum : ∀ a b c d e : S ρ, ‖a + b + c + d + e‖ ≤ ‖a‖ + ‖b‖ + ‖c‖ + ‖d‖ + ‖e‖ := fun a b c d e =>
    (norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add ((norm_add_le _ _).trans
      (add_le_add (norm_add_le _ _) le_rfl)) le_rfl)) le_rfl)
  refine (hsum _ _ _ _ _).trans ?_
  have : ρ / 2 * dd * (nGt + nct * nWt / ρ) + ρ / 2 * D * dG + nct / ρ * (ρ / 2 * D * dW + dc * K) +
      dc / ρ * (ρ / 2 * D * nW + nc * K) =
      ρ / 2 * dd * nGt + ρ / 2 * D * dG + nct * (1 / ρ * (nWt * (ρ / 2 * dd))) + nct * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) +
        dc * (1 / ρ * (nW * (ρ / 2 * D) + nc * K)) := by
    field_simp
    ring
  rw [this]
  linarith

end DSS.NKWideTau3
