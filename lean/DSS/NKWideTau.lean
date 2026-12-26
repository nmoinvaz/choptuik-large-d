import DSS.NKWideBound
import DSS.NKColumnProg

/-!
# `τ`: the change of the field when `H` is frozen above `N₀` (proof/A_all.md §7 "τ"; nk_box.py:102-111; row 83; #1329)

`H − H̃` acts only above the power `N₀` and by a multiplier in `[−1, 1]`: `norm_Dh_le`, a function with `Bd (ρx)` bound `C` has
`‖(H − H̃) f‖ ≤ x^{-(N₀+1)} C` (the note: "a part of a series above the power `N₀` has norm at most `x^{-N₀-1}` times its norm with
the weight `x^j`"). `delta_E`: `‖Ẽ − E‖ ≤ x^{-(N₀+1)} (‖P‖_x + t ρx ‖E‖_x (‖P‖_x + ‖E‖_x))/(1 − q)`, the note's `δE`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTau

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKComplexE Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `H − H̃` at real `e`. -/
noncomputable def Dh (ρ : ℝ) [Fact (0 < ρ)] (e : ℝ) (N₀ : ℕ) : S ρ →L[ℂ] S ρ := Hop ρ 0 e - HopT ρ N₀ (e : ℂ)

theorem hc_real {e : ℝ} (m : ℕ) : hc (e : ℂ) m = (((1 / (1 + e1 e * (2 * (m : ℝ) + 2)) : ℝ)) : ℂ) := by
  unfold hc e1; push_cast; ring_nf

theorem e1_nonneg {e : ℝ} (he : 0 ≤ e ∧ e < 1) : 0 ≤ e1 e := div_nonneg he.1 (by linarith [he.2])

theorem h_mem {e : ℝ} (he : 0 ≤ e ∧ e < 1) (m : ℕ) : 0 ≤ 1 / (1 + e1 e * (2 * (m : ℝ) + 2)) ∧
    1 / (1 + e1 e * (2 * (m : ℝ) + 2)) ≤ 1 := by
  have h1 := e1_nonneg he
  have h2 : (0 : ℝ) ≤ e1 e * (2 * (m : ℝ) + 2) := by positivity
  refine ⟨by positivity, ?_⟩
  rw [div_le_one (by linarith)]; linarith

/-- **`H − H̃` acts above `N₀` with a multiplier of modulus at most `1`.** -/
theorem norm_coef_Dh {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) (f : S ρ) (p : Idx) :
    ‖Alg.coef p (Dh ρ e N₀ f)‖ ≤ (if N₀ < p.1 then 1 else 0) * ‖Alg.coef p f‖ := by
  obtain ⟨j, μ⟩ := p
  unfold Dh
  rw [sub_apply, coef_Hop_sub_HopT ρ he N₀ f j μ, norm_mul]
  by_cases hj : j ≤ N₀
  · have h1 : hc (e : ℂ) (min j N₀) = 1 / (1 + (e1 e : ℂ) * (2 * j + 2)) := by
      unfold hc; rw [min_eq_left hj]; unfold e1; push_cast; ring_nf
    rw [h1, sub_self, norm_zero, zero_mul]
    simp only [not_lt.2 hj, ite_false, zero_mul, le_refl]
  · have hj' : N₀ < j := not_le.1 hj
    simp only [hj', ite_true, one_mul]
    refine mul_le_of_le_one_left (norm_nonneg _) ?_
    have h1 : (1 / (1 + (e1 e : ℂ) * (2 * j + 2))) = (((1 / (1 + e1 e * (2 * (j : ℝ) + 2)) : ℝ)) : ℂ) := by push_cast; ring
    rw [h1, hc_real, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs, abs_le]
    obtain ⟨a0, a1⟩ := h_mem he j
    obtain ⟨b0, b1⟩ := h_mem he (min j N₀)
    constructor <;> linarith

/-- **The tail of `H − H̃` in the weight `ρx`**: `Bd (ρx)^j C f` gives `‖(H − H̃) f‖ ≤ x^{-(N₀+1)} C`. -/
theorem norm_Dh_le {e : ℝ} (he : 0 ≤ e ∧ e < 1) (N₀ : ℕ) {x' : ℝ} (hx' : 1 < x') {C : ℝ} {f : S ρ}
    (hf : Bd (fun p : Idx => (ρ * x') ^ p.1) C f) : ‖Dh ρ e N₀ f‖ ≤ (x' ^ (N₀ + 1))⁻¹ * C := by
  have hρ : 0 < ρ := Fact.out
  have hx0 : 0 < x' := by linarith
  rw [← bd_wt_iff]
  refine Bd.of_le (g := f) (fun p => ?_) (hf.scale (c := (x' ^ (N₀ + 1))⁻¹) (by positivity))
  refine (mul_le_mul_of_nonneg_right (norm_coef_Dh he N₀ f p) (pow_nonneg hρ.le _)).trans ?_
  by_cases hp : N₀ < p.1
  · simp only [hp, ite_true, one_mul]
    have h1 : x' ^ (N₀ + 1) ≤ x' ^ p.1 := pow_le_pow_right₀ hx'.le hp
    have h2 : 0 ≤ ‖Alg.coef p f‖ * ρ ^ p.1 := mul_nonneg (norm_nonneg _) (pow_nonneg hρ.le _)
    calc ‖Alg.coef p f‖ * ρ ^ p.1 = ‖Alg.coef p f‖ * ρ ^ p.1 * 1 := by ring
      _ ≤ ‖Alg.coef p f‖ * ρ ^ p.1 * ((x' ^ (N₀ + 1))⁻¹ * x' ^ p.1) := by
          refine mul_le_mul_of_nonneg_left ?_ h2
          rw [inv_mul_eq_div, le_div_iff₀ (by positivity)]; linarith
      _ = ‖Alg.coef p f‖ * ((x' ^ (N₀ + 1))⁻¹ * (ρ * x') ^ p.1) := by rw [mul_pow]; ring
  · simp only [hp, ite_false, zero_mul]
    have : 0 ≤ ‖Alg.coef p f‖ * ((x' ^ (N₀ + 1))⁻¹ * (ρ * x') ^ p.1) := by positivity
    exact this

/-- The argument of `H` in `Φ`: `Q(E) = P + e₁ u E (P − E)`. -/
noncomputable def Qof (e : ℝ) (ω : ℂ) (Y E : S ρ) : S ρ :=
  Pof ρ e ω Y E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω Y E - E)))

theorem Phi_eq_Q (e : ℝ) (ω : ℂ) (Y E : S ρ) : Phi ρ e ω Y E = Hop ρ 0 e (Qof e ω Y E) := rfl

theorem PhiT_real_eq (N₀ : ℕ) {e : ℝ} (ω : ℂ) (Y E : S ρ) :
    PhiT ρ N₀ (e : ℂ) ω Y E = HopT ρ N₀ (e : ℂ) (Qof e ω Y E) := by
  unfold PhiT Qof
  rw [PofC_real]
  congr 3
  unfold e1; push_cast; ring

theorem bd_uEl {r : ℝ} (hr : 0 ≤ r) (σ : ℝ) : Bd (uW r σ) r (uEl ρ) := by
  classical
  intro F
  have hk : ∀ q : Idx, Alg.coef q (uEl ρ) = if ((1 : ℕ), (0 : ℤ)) = q then 1 else 0 := by
    intro q
    simp [uEl, Alg.coef_coe, Fin1.cf_single, Finsupp.single_apply]
  simp only [hk]
  have hv : uW r σ ((1 : ℕ), (0 : ℤ)) = r := by simp [uW]
  calc ∑ q ∈ F, ‖(if ((1 : ℕ), (0 : ℤ)) = q then (1 : ℂ) else 0)‖ * uW r σ q ≤
        ∑ q ∈ F, (if ((1 : ℕ), (0 : ℤ)) = q then uW r σ q else 0) := by
        refine Finset.sum_le_sum fun q _ => ?_
        split_ifs <;> simp
    _ ≤ r := by
        rw [Finset.sum_ite_eq]
        split_ifs
        · rw [hv]
        · exact hr

/-- **`Q` in a weight**: `‖Q‖ ≤ ‖P‖ + e₁ r ‖E‖ (‖P‖ + ‖E‖)`, `r = ρx`. -/
theorem bd_Q {r σ : ℝ} (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℂ} {Y E : S ρ} {Pn En : ℝ}
    (hP : Bd (uW r σ) Pn (Pof ρ e ω Y E)) (hE : Bd (uW r σ) En E) :
    Bd (uW r σ) (Pn + e1 e * (r * (En * (Pn + En)))) (Qof e ω Y E) := by
  have hn : ∀ p, 0 ≤ uW r σ p := uW_nonneg hr.le σ
  have hmul : ∀ p q, uW r σ (p + q) ≤ uW r σ p * uW r σ q := fun p q => uW_add hr.le hσ p q
  have h1 : Bd (uW r σ) (Pn + En) (Pof ρ e ω Y E - E) := hP.sub hn hE
  have h2 := Bd.mul1 hn hn hmul hE h1
  have h3 := Bd.mul1 hn hn hmul (bd_uEl (ρ := ρ) hr.le σ) h2
  have h4 := h3.smul (e1 e : ℂ)
  have h5 := hP.add hn h4
  refine h5.mono_C (le_of_eq ?_)
  have : ‖(e1 e : ℂ)‖ = e1 e := by rw [Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (e1_nonneg he)]
  rw [this]

/-- **`δE`** (the note's §7 "τ"): `‖Ẽ − E‖ ≤ x^{-(N₀+1)} (‖P‖_x + e₁ρx ‖E‖_x (‖P‖_x + ‖E‖_x))/(1 − q)` when `E = Φ(E)`,
`Ẽ = Φ̃(Ẽ)` and `Φ̃` is `q`-Lipschitz between them. -/
theorem delta_E {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {ω : ℝ} {Y E Et : S ρ} (hE : E = Phi ρ e (ω : ℂ) Y E)
    (hEt : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) {q : ℝ} (hq : q < 1)
    (hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ q * ‖E - Et‖) {x' : ℝ} (hx' : 1 < x')
    {Pn En : ℝ} (hP : Bd (uW (ρ * x') 0) Pn (Pof ρ e (ω : ℂ) Y E)) (hEx : Bd (uW (ρ * x') 0) En E) :
    ‖Et - E‖ ≤ (x' ^ (N₀ + 1))⁻¹ * (Pn + e1 e * (ρ * x' * (En * (Pn + En)))) / (1 - q) := by
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hQ := bd_Q hρx le_rfl he hP hEx
  have hQ' : Bd (fun p : Idx => (ρ * x') ^ p.1) (Pn + e1 e * (ρ * x' * (En * (Pn + En)))) (Qof e (ω : ℂ) Y E) :=
    hQ.mono_v fun p => by rw [uW_zero]
  have hD := norm_Dh_le he N₀ hx' hQ'
  have h1 : E - Et = Dh ρ e N₀ (Qof e (ω : ℂ) Y E) + (PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) := by
    have e1' : Phi ρ e (ω : ℂ) Y E = Hop ρ 0 e (Qof e (ω : ℂ) Y E) := rfl
    have e2 : PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E = HopT ρ N₀ (e : ℂ) (Qof e (ω : ℂ) Y E) := PhiT_real_eq N₀ _ _ _
    unfold Dh
    rw [sub_apply, ← hEt, e2, ← e1', ← hE]
    abel
  have h2 : ‖E - Et‖ ≤ (x' ^ (N₀ + 1))⁻¹ * (Pn + e1 e * (ρ * x' * (En * (Pn + En)))) + q * ‖E - Et‖ := by
    calc ‖E - Et‖ = ‖Dh ρ e N₀ (Qof e (ω : ℂ) Y E) + (PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et)‖ :=
          congrArg norm h1
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hD hlip)
  rw [← norm_neg (Et - E), neg_sub]
  rw [le_div_iff₀ (by linarith)]
  nlinarith

end DSS.NKWideTau
