import DSS.NKWideOm
import DSS.NKWideTau6

/-!
# `τ` for the column of `ω` (proof/A_all.md §7 "τ"; nk_box.py:106-111, `Tw`; row 83; #1329)

The column `(0, 1)`: `d = H(Z₁ (B(W ½∫d) + Ḃ W) + R₁ d)` (`real_d_om`, `tilde_d_om`), and the columns of `F′` and of `F̃′` are
`(−(A δG_ω + Ȧ G), 0)`. The chain of `NKWideTau5` holds with `k = 0` and the extra terms of `Ḃ`, `Ȧ`
(`‖Ḃ f‖ ≤ ‖B f‖/|ω|`): `tau_colom`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTauOm

open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKWideB DSS.NKWideOm DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound
  DSS.NKContrNumbers Metric Set

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`δd` for a general right side**: `d = H(S(d))`, `d̃ = H̃(S̃(d̃))`, `H̃(S̃ g − S̃ h)` is `q̃`-Lipschitz, `T` bounds
`‖(H − H̃) S(d)‖` and `Δ₁` bounds `‖S̃ d − S d‖`. -/
theorem delta_d_gen {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {d dt : S ρ} (SE SEt : S ρ → S ρ)
    (hd : d = Hop ρ 0 e (SE d)) (hdt : dt = HopT ρ N₀ (e : ℂ) (SEt dt)) {qt : ℝ} (hq : qt < 1)
    (hL : ‖HopT ρ N₀ (e : ℂ) (SEt dt - SEt d)‖ ≤ qt * ‖dt - d‖) {T Δ1 : ℝ} (hT : ‖Dh ρ e N₀ (SE d)‖ ≤ T)
    (hΔ : ‖SEt d - SE d‖ ≤ Δ1) : ‖dt - d‖ ≤ (T + Δ1) / (1 - qt) := by
  have h1 : dt - d = HopT ρ N₀ (e : ℂ) (SEt dt - SEt d) + HopT ρ N₀ (e : ℂ) (SEt d - SE d) - Dh ρ e N₀ (SE d) := by
    have key : HopT ρ N₀ (e : ℂ) (SEt dt) - Hop ρ 0 e (SE d) =
        HopT ρ N₀ (e : ℂ) (SEt dt - SEt d) + HopT ρ N₀ (e : ℂ) (SEt d - SE d) - Dh ρ e N₀ (SE d) := by
      unfold Dh
      simp only [map_sub, sub_apply]
      abel
    calc dt - d = HopT ρ N₀ (e : ℂ) (SEt dt) - Hop ρ 0 e (SE d) := by rw [← hdt, ← hd]
      _ = _ := key
  have h3 : ‖HopT ρ N₀ (e : ℂ) (SEt d - SE d)‖ ≤ Δ1 := (norm_HopT_le he N₀ _).trans hΔ
  have h4 : ‖dt - d‖ ≤ qt * ‖dt - d‖ + Δ1 + T := by
    calc ‖dt - d‖ = ‖HopT ρ N₀ (e : ℂ) (SEt dt - SEt d) + HopT ρ N₀ (e : ℂ) (SEt d - SE d) - Dh ρ e N₀ (SE d)‖ :=
          congrArg norm h1
      _ ≤ _ := (norm_sub_le _ _).trans (add_le_add ((norm_add_le _ _).trans (add_le_add hL h3)) hT)
  rw [le_div_iff₀ (by linarith)]
  nlinarith

/-- `‖coef p (Ḃ f)‖ ≤ ‖coef p (B f)‖/|ω|`. -/
theorem norm_coef_Bder_le {ω : ℝ} (hω : ω ≠ 0) (f : S ρ) (p : Idx) :
    ‖Alg.coef p (Bder ρ (ω : ℂ) f)‖ ≤ 1 / |ω| * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) f)‖ := by
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  obtain ⟨j, μ⟩ := p
  rw [coef_Bder (ω : ℂ), coef_Bop ρ 0 (ω : ℂ) hre]
  have hrr : rr aB (ω : ℂ) (j + 1, μ) = (2 * (j + 1 : ℂ)) / ((2 * (j + 1) : ℂ) + Complex.I * μ * (ω : ℂ)) := by
    rw [rr_apply aB aB_nonneg (ω : ℂ) hre]
    unfold rrf aB
    push_cast
    ring_nf
  have hgg : ‖gg aB (ω : ℂ) (j + 1, μ)‖ ≤ 1 / |ω| := by
    have := BoundedContinuousFunction.norm_coe_le_norm (gg aB (ω : ℂ)) (j + 1, μ)
    refine this.trans ((norm_gg_le aB aB_nonneg (ω : ℂ) hre).trans ?_)
    simp
  rw [← hrr]
  simp only [norm_mul, norm_neg]
  have h0 : 0 ≤ ‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖ := mul_nonneg (norm_nonneg _) (norm_nonneg _)
  calc ‖gg aB (ω : ℂ) (j + 1, μ)‖ * ‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖
      = ‖gg aB (ω : ℂ) (j + 1, μ)‖ * (‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖) := by ring
    _ ≤ 1 / |ω| * (‖rr aB (ω : ℂ) (j + 1, μ)‖ * ‖Alg.coef (j + 1, μ) f‖) := mul_le_mul_of_nonneg_right hgg h0

/-- **`Ḃ` in a weight**: `Bd v C (B f)` gives `Bd v (C/|ω|) (Ḃ f)`. -/
theorem bd_Bder {v : Idx → ℝ} (hv : ∀ p, 0 ≤ v p) {ω : ℝ} (hω : ω ≠ 0) {f : S ρ} {C : ℝ} (hf : Bd v C (Bop ρ 0 (ω : ℂ) f)) :
    Bd v (1 / |ω| * C) (Bder ρ (ω : ℂ) f) := by
  refine Bd.of_le (g := Bop ρ 0 (ω : ℂ) f) (fun p => ?_) ((hf.scale (c := 1 / |ω|) (by positivity)))
  calc ‖Alg.coef p (Bder ρ (ω : ℂ) f)‖ * v p ≤ (1 / |ω| * ‖Alg.coef p (Bop ρ 0 (ω : ℂ) f)‖) * v p :=
        mul_le_mul_of_nonneg_right (norm_coef_Bder_le hω f p) (hv p)
    _ = ‖Alg.coef p (Bop ρ 0 (ω : ℂ) f)‖ * (1 / |ω| * v p) := by ring

/-- `∂_ωΦ = H(Z₁ Ḃ W)` (the real field). -/
theorem D_om_apply {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) :
    fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, ((0 : S ρ), (1 : ℂ))) = Hop ρ 0 e (Z1of e x₀.2 x₀.1 E₀ * Bder ρ x₀.2 (Wof ρ x₀.1 E₀)) := by
  have hdiff := differentiableAt_PhiJ (ρ := ρ) e (E₀, x₀) h.re
  have hd : HasDerivAt (fun t : ℂ => PhiJ ρ e (E₀, (x₀.1, x₀.2 + t)))
      (fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, ((0 : S ρ), (1 : ℂ)))) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E₀, (x₀.1, x₀.2 + t)) : S ρ × (S ρ × ℂ))) (0, ((0 : S ρ), (1 : ℂ))) 0 := by
      refine HasDerivAt.prodMk (hasDerivAt_const _ _) (HasDerivAt.prodMk (hasDerivAt_const _ _) ?_)
      simpa using (hasDerivAt_id (0 : ℂ)).const_add x₀.2
    have h2 : HasFDerivAt (PhiJ ρ e) (fderiv ℂ (PhiJ ρ e) (E₀, x₀))
        ((fun t : ℂ => ((E₀, (x₀.1, x₀.2 + t)) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiJ ρ e (E₀, (x₀.1, x₀.2 + t))) = fun t : ℂ => Hop ρ 0 e (Qc (e : ℂ) (x₀.2 + t) x₀.1 E₀) := by
    funext t; simp only [PhiJ]; rw [Qc_real]; rfl
  rw [he] at hd
  have := hd.unique ((Hop ρ 0 e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Qc_om (e : ℂ) x₀.2 h.re x₀.1 E₀))
  rw [this, Z1c_real]

/-- **The derivative of the real field in the column of `ω`, in a weight** (`σ = 0`): `Bd (r^j) (z₁ Z/(ω (1 − q))) (dE (0, 1))`. -/
theorem dE_bd_om {r : ℝ} (hr : 0 < r) {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {ω : ℝ}
    (hω : ω ≠ 0) (hxω : x₀.2 = (ω : ℂ)) {cn Wn Gn y1 z1 r1 Zn : ℝ} (hF : FieldBd r 0 e (ω : ℂ) x₀.1 E₀ cn Wn Gn y1 z1 r1)
    (hZ : Bd (vW r 0 0) Zn (Zof ρ (ω : ℂ) x₀.1 E₀)) (hq1 : qB Wn z1 r1 < 1) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) :
    Bd (vW r 0 0) (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) (dE ((0 : S ρ), (1 : ℂ))) := by
  have hvn := vW_nonneg (r := r) hr.le 0 0
  have hq0 : 0 ≤ qB Wn z1 r1 := by
    have h1 := hF.Z1.nonneg
    have h2 := hF.W.nonneg
    have h3 := hF.R1.nonneg
    unfold qB; positivity
  set D := fderiv ℂ (PhiJ ρ e) (E₀, x₀) with hD
  set A : S ρ →L[ℂ] S ρ := D.comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ)) with hA
  have hAapp : ∀ g, A g = dPhiE e (ω : ℂ) x₀.1 E₀ g := fun g => by
    rw [hA]; simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply]
    rw [hD, D_E_apply h, hxω]
  have hAq : ‖A‖ ≤ q := norm_dEPhi_le h
  have hb : Bd (vW r 0 0) (z1 * (1 / |ω| * Zn)) (D (0, ((0 : S ρ), (1 : ℂ)))) := by
    rw [hD, D_om_apply h, hxω]
    have h1 := bd_Bder hvn hω (f := Wof ρ x₀.1 E₀) (C := Zn) hZ
    have h2 := Bd.mul1 hvn hvn (fun p q => vW_add hr.le (le_refl 0) 0 p q) hF.Z1 h1
    exact bd_Hop hr.le e h2
  have hv : dE ((0 : S ρ), (1 : ℂ)) = A (dE ((0 : S ρ), (1 : ℂ))) + D (0, ((0 : S ρ), (1 : ℂ))) := by
    have := hLeq ((0 : S ρ), (1 : ℂ))
    rw [hA]; simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply]
    rw [← this]; abel
  exact bd_neumann hvn hq0 hq1 q.2 (by exact_mod_cast h.q_lt) hAq
    (fun g C _ hg => by rw [hAapp g]; exact bd_dPhiE hr le_rfl hω hF hg) hb hv

/-- `S` of the column of `ω` at a real `e`. -/
noncomputable def SomR (e : ℝ) (ω : ℂ) (Y E d : S ρ) : S ρ :=
  Z1of e ω Y E * (Bop ρ 0 ω (Wof ρ Y E * Id' d) + Bder ρ ω (Wof ρ Y E)) + R1of e ω Y E * d

theorem Som_real (e : ℝ) (ω : ℂ) (Y E d : S ρ) : Som (e : ℂ) ω Y E d = SomR e ω Y E d := by
  unfold Som SomR; rw [Z1c_real, R1c_real]

theorem SomR_lin (e : ℝ) (ω : ℂ) (Y E d dt : S ρ) :
    SomR e ω Y E dt - SomR e ω Y E d = Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) + R1of e ω Y E * (dt - d) := by
  unfold SomR
  have h1 : Wof ρ Y E * Id' dt - Wof ρ Y E * Id' d = Wof ρ Y E * Id' (dt - d) := by rw [← mul_sub, Id'_sub]
  have h2 : Bop ρ 0 ω (Wof ρ Y E * Id' dt) - Bop ρ 0 ω (Wof ρ Y E * Id' d) = Bop ρ 0 ω (Wof ρ Y E * Id' (dt - d)) := by
    rw [← map_sub, h1]
  calc _ = Z1of e ω Y E * (Bop ρ 0 ω (Wof ρ Y E * Id' dt) - Bop ρ 0 ω (Wof ρ Y E * Id' d)) + R1of e ω Y E * (dt - d) := by ring
    _ = _ := by rw [h2]

/-- **`Δ₁` of the column of `ω`**. -/
theorem SomR_diff {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) (Y E Et d : S ρ) {D dZ1 nZ1 nWt nZt dW dZ dR1 : ℝ} (hd : ‖d‖ ≤ D)
    (hZ1 : ‖Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E‖ ≤ dZ1) (hnZ1 : ‖Z1of e (ω : ℂ) Y E‖ ≤ nZ1)
    (hWt : ‖Wof ρ Y Et‖ ≤ nWt) (hZt : ‖Zof ρ (ω : ℂ) Y Et‖ ≤ nZt) (hW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dW)
    (hZ : ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dZ) (hR1 : ‖R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E‖ ≤ dR1) :
    ‖SomR e (ω : ℂ) Y Et d - SomR e (ω : ℂ) Y E d‖ ≤
      dZ1 * (1 / ρ * (nWt * (ρ / 2 * D)) + 1 / |ω| * nZt) + nZ1 * (1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ) + dR1 * D := by
  have hρ : 0 < ρ := Fact.out
  have hD : 0 ≤ D := (norm_nonneg _).trans hd
  have hId : ‖Id' d‖ ≤ ρ / 2 * D := (norm_Id'_le d).trans (mul_le_mul_of_nonneg_left hd (by positivity))
  have hωa : 0 < |ω| := abs_pos.2 hω
  have h0 : SomR e (ω : ℂ) Y Et d - SomR e (ω : ℂ) Y E d =
      (Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * (Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et)) +
      Z1of e (ω : ℂ) Y E * (Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E)) +
      (R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d := by
    unfold SomR
    have : (Wof ρ Y Et - Wof ρ Y E) * Id' d = Wof ρ Y Et * Id' d - Wof ρ Y E * Id' d := by ring
    rw [this, map_sub, map_sub]
    ring
  have b1 : ‖Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et)‖ ≤ 1 / ρ * (nWt * (ρ / 2 * D)) + 1 / |ω| * nZt := by
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · exact (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul hWt hId (norm_nonneg _) ((norm_nonneg _).trans hWt))) (by positivity))
    · exact (norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left hZt (by positivity))
  have b2 : ‖Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E)‖ ≤
      1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ := by
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · exact (norm_Bop_apply_le hω _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) ((norm_nonneg _).trans hW))) (by positivity))
    · have : Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) = Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E := by
        unfold Zof; rw [map_sub]
      refine (norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
      rw [this]; exact hZ
  rw [h0]
  have t1 : ‖(Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E) * (Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et))‖ ≤
      dZ1 * (1 / ρ * (nWt * (ρ / 2 * D)) + 1 / |ω| * nZt) := (norm_mul_le _ _).trans (mul_le_mul hZ1 b1 (norm_nonneg _) ((norm_nonneg _).trans hZ1))
  have t2 : ‖Z1of e (ω : ℂ) Y E * (Bop ρ 0 (ω : ℂ) ((Wof ρ Y Et - Wof ρ Y E) * Id' d) + Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E))‖ ≤
      nZ1 * (1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ) := (norm_mul_le _ _).trans (mul_le_mul hnZ1 b2 (norm_nonneg _) ((norm_nonneg _).trans hnZ1))
  have t3 : ‖(R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E) * d‖ ≤ dR1 * D :=
    (norm_mul_le _ _).trans (mul_le_mul hR1 hd (norm_nonneg _) ((norm_nonneg _).trans hR1))
  have hsum : ∀ a b c : S ρ, ‖a + b + c‖ ≤ ‖a‖ + ‖b‖ + ‖c‖ := fun a b c =>
    (norm_add_le _ _).trans (add_le_add (norm_add_le _ _) le_rfl)
  exact (hsum _ _ _).trans (by linarith)

/-- **The chain of `τ` for the column of `ω`**: `(‖δG̃_ω − δG_ω‖, ‖G̃ − G‖)` bounds. -/
noncomputable def tauGomfull (ρ ω e t x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 : ℝ) (N₀ : ℕ) : ℝ × ℝ :=
  let dE := dEnum ρ x' t qt Px Ex N₀
  let dc := dcnum ρ nc dE
  let dW := dc * nY
  let dZ := dW / ρ
  let dG := dGnum dc nZ dZ nc
  let dP := dPnum e ρ dZ nZ
  let dZ1 := dZ1num e t ρ dE dZ nZ nE
  let dR1 := t * (ρ * (dP + 2 * dE))
  let Δ1 := dZ1 * (1 / ρ * ((nW + dW) * (ρ / 2 * D)) + 1 / |ω| * (nZ + dZ)) +
    nZ1 * (1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ) + dR1 * D
  let dd := ((x' ^ (N₀ + 1))⁻¹ * Cx + Δ1) / (1 - qt)
  (tauGnum ρ 0 D dd (nG + dG) (nW + dW) (nc + dc) nW nc dG dW dc + (dc * (1 / |ω| * (nZ + dZ)) + nc * (1 / |ω| * dZ)), dG)

theorem tau_Gom {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {ω : ℝ} (hω : ω ≠ 0) {Y E Et d dt : S ρ}
    (hE : E = Phi ρ e (ω : ℂ) Y E) (hEt : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) {qt : ℝ} (hqt : qt < 1)
    (hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E - Et‖)
    (hd : d = Hop ρ 0 e (SomR e (ω : ℂ) Y E d)) (hdt : dt = HopT ρ N₀ (e : ℂ) (SomR e (ω : ℂ) Y Et dt))
    (hL : ∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' g) +
      R1of e (ω : ℂ) Y Et * g)‖ ≤ qt * ‖g‖)
    {x' : ℝ} (hx' : 1 < x') {Px Ex : ℝ} (hP : Bd (uW (ρ * x') 0) Px (Pof ρ e (ω : ℂ) Y E)) (hEx : Bd (uW (ρ * x') 0) Ex E)
    {Cx : ℝ} (hSx : Bd (uW (ρ * x') 0) Cx (SomR e (ω : ℂ) Y E d))
    {D nY nc nW nZ nG nE nZ1 : ℝ} (hdn : ‖d‖ ≤ D) (hY : ‖Y‖ ≤ nY) (hc : ‖cOf ρ E‖ ≤ nc)
    (hW : ‖Wof ρ Y E‖ ≤ nW) (hZ : ‖Zof ρ (ω : ℂ) Y E‖ ≤ nZ) (hG : ‖Gof ρ (ω : ℂ) Y E‖ ≤ nG) (hEn : ‖E‖ ≤ nE)
    (hZ1 : ‖Z1of e (ω : ℂ) Y E‖ ≤ nZ1) :
    ‖deltaGom (ω : ℂ) Y Et dt - deltaGom (ω : ℂ) Y E d‖ ≤ (tauGomfull ρ ω e (e1 e) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).1 ∧
    ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ (tauGomfull ρ ω e (e1 e) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).2 := by
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hE0 : ‖Et - E‖ ≤ dEnum ρ x' (e1 e) qt Px Ex N₀ := delta_E he hE hEt hqt hlip hx' hP hEx
  set dE := dEnum ρ x' (e1 e) qt Px Ex N₀ with hdE
  have hdE0 : 0 ≤ dE := (norm_nonneg _).trans hE0
  have hdc := c_diff E Et hE0
  have hdc' : ‖cOf ρ Et - cOf ρ E‖ ≤ dcnum ρ nc dE :=
    hdc.trans (mul_le_mul_of_nonneg_right hc (by have := Real.exp_pos (ρ / 2 * dE); positivity))
  set dc := dcnum ρ nc dE with hdc_def
  have hdc0 : 0 ≤ dc := (norm_nonneg _).trans hdc'
  have hdW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dc * nY := (W_diff Y E Et hdc').trans (mul_le_mul_of_nonneg_left hY hdc0)
  set dW := dc * nY with hdW_def
  have hdZ : ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dW / ρ := Z_diff hω Y E Et hdW
  set dZ := dW / ρ with hdZ_def
  have hdZ0 : 0 ≤ dZ := (norm_nonneg _).trans hdZ
  have hdG : ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ dGnum dc nZ dZ nc := by
    have := G_diff (ω : ℂ) Y E Et hdc' hdZ hZ
    refine this.trans ?_
    unfold dGnum
    have := mul_le_mul_of_nonneg_right hc hdZ0
    linarith
  set dG := dGnum dc nZ dZ nc with hdG_def
  have hdP : ‖Pof ρ e (ω : ℂ) Y Et - Pof ρ e (ω : ℂ) Y E‖ ≤ dPnum e ρ dZ nZ := P_diff he.1 (ω : ℂ) Y E Et hdZ hZ
  set dP := dPnum e ρ dZ nZ with hdP_def
  have hdZ1 : ‖Z1of e (ω : ℂ) Y Et - Z1of e (ω : ℂ) Y E‖ ≤ dZ1num e (e1 e) ρ dE dZ nZ nE := Z1_diff he (ω : ℂ) Y E Et hE0 hdZ hZ hEn
  have hdR1 : ‖R1of e (ω : ℂ) Y Et - R1of e (ω : ℂ) Y E‖ ≤ e1 e * (ρ * (dP + 2 * dE)) := R1_diff he (ω : ℂ) Y E Et hE0 hdP
  have hWt : ‖Wof ρ Y Et‖ ≤ nW + dW := by
    calc ‖Wof ρ Y Et‖ = ‖(Wof ρ Y Et - Wof ρ Y E) + Wof ρ Y E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdW hW) |>.trans (le_of_eq (add_comm _ _))
  have hct : ‖cOf ρ Et‖ ≤ nc + dc := by
    calc ‖cOf ρ Et‖ = ‖(cOf ρ Et - cOf ρ E) + cOf ρ E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdc' hc) |>.trans (le_of_eq (add_comm _ _))
  have hGt : ‖Gof ρ (ω : ℂ) Y Et‖ ≤ nG + dG := by
    calc ‖Gof ρ (ω : ℂ) Y Et‖ = ‖(Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E) + Gof ρ (ω : ℂ) Y E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdG hG) |>.trans (le_of_eq (add_comm _ _))
  have hZt : ‖Zof ρ (ω : ℂ) Y Et‖ ≤ nZ + dZ := by
    calc ‖Zof ρ (ω : ℂ) Y Et‖ = ‖(Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E) + Zof ρ (ω : ℂ) Y E‖ := by congr 1; abel
      _ ≤ _ := (norm_add_le _ _).trans (add_le_add hdZ hZ) |>.trans (le_of_eq (add_comm _ _))
  have hΔ := SomR_diff hω Y E Et d hdn hdZ1 hZ1 hWt hZt hdW hdZ hdR1
  have hT : ‖Dh ρ e N₀ (SomR e (ω : ℂ) Y E d)‖ ≤ (x' ^ (N₀ + 1))⁻¹ * Cx := by
    have : Bd (fun p : Idx => (ρ * x') ^ p.1) Cx (SomR e (ω : ℂ) Y E d) := hSx.mono_v fun p => by rw [uW_zero]
    exact norm_Dh_le he N₀ hx' this
  have hdd : ‖dt - d‖ ≤ ((x' ^ (N₀ + 1))⁻¹ * Cx +
      (dZ1num e (e1 e) ρ dE dZ nZ nE * (1 / ρ * ((nW + dW) * (ρ / 2 * D)) + 1 / |ω| * (nZ + dZ)) +
        nZ1 * (1 / ρ * (dW * (ρ / 2 * D)) + 1 / |ω| * dZ) + e1 e * (ρ * (dP + 2 * dE)) * D)) / (1 - qt) := by
    refine delta_d_gen he (fun g => SomR e (ω : ℂ) Y E g) (fun g => SomR e (ω : ℂ) Y Et g) hd hdt hqt ?_ hT hΔ
    rw [SomR_lin]; exact hL _
  refine ⟨?_, hdG⟩
  -- deltaGom = deltaG with k = 0 plus c Ḃ W
  have h1 := delta_diff (k := (0 : S ρ)) hω Y E Et d dt (K := 0) (by simp) hdn hdd hGt hWt hct hW hc hdG hdW hdc'
  have h2 : ‖cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E)‖ ≤
      dc * (1 / |ω| * (nZ + dZ)) + nc * (1 / |ω| * dZ) := by
    have e1' : cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E) =
        (cOf ρ Et - cOf ρ E) * Bder ρ (ω : ℂ) (Wof ρ Y Et) + cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) := by
      rw [map_sub]; ring
    rw [e1']
    refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
    · refine (norm_mul_le _ _).trans (mul_le_mul hdc' ((norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left hZt (by positivity)))
        (norm_nonneg _) hdc0)
    · have : Bop ρ 0 (ω : ℂ) (Wof ρ Y Et - Wof ρ Y E) = Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E := by
        unfold Zof; rw [map_sub]
      refine (norm_mul_le _ _).trans (mul_le_mul hc ((norm_Bder_le hω _).trans (mul_le_mul_of_nonneg_left ?_ (by positivity)))
        (norm_nonneg _) ((norm_nonneg _).trans hc))
      rw [this]; exact hdZ
  unfold deltaGom
  have h3 : deltaG (ω : ℂ) Y Et 0 dt + cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - (deltaG (ω : ℂ) Y E 0 d + cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E)) =
      (deltaG (ω : ℂ) Y Et 0 dt - deltaG (ω : ℂ) Y E 0 d) + (cOf ρ Et * Bder ρ (ω : ℂ) (Wof ρ Y Et) - cOf ρ E * Bder ρ (ω : ℂ) (Wof ρ Y E)) := by ring
  rw [h3]
  refine (norm_add_le _ _).trans ((add_le_add h1 h2).trans (le_of_eq ?_))
  unfold tauGomfull tauGnum
  simp only []
  ring

theorem dFgen_om (e : ℝ) (x₀ : S ρ × ℂ) (Ê : S ρ) (dE : S ρ × ℂ →L[ℂ] S ρ) :
    dFgen ρ e x₀ Ê dE ((0 : S ρ), (1 : ℂ)) =
      (-(Aop ρ 0 e x₀.2 (deltaGom x₀.2 x₀.1 Ê (dE ((0 : S ρ), (1 : ℂ)))) + Ader ρ e x₀.2 (Gof ρ x₀.2 x₀.1 Ê)), 0) := by
  unfold dFgen deltaGom deltaG
  simp only [map_zero, one_smul, zero_sub, mul_zero, add_zero, Prod.mk.injEq]
  refine ⟨?_, by simp⟩
  simp only [mul_add, add_assoc]

theorem tau_colom {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ qC R' : ℝ} (hCN : CNums N₀ U x₀ E₁ ε₁ qC R')
    {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1) (heU : ((c + h * x : ℝ) : ℂ) ∈ U)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q)
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁)
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : qC = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex Cx D nY nc nW nZ nG nE nZ1 : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    (hdn : ∀ dE : S ρ × ℂ →L[ℂ] S ρ,
      HasFDerivAt (fun y : S ρ × ℂ => Efix ρ (c + h * x) y.2 y.1) dE (thetaX ρ (x₀R (c + h * x) : XP ρ)) →
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ (c + h * x)) (E₀, thetaX ρ (x₀R (c + h * x) : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ (c + h * x)) (E₀, thetaX ρ (x₀R (c + h * x) : XP ρ)) (0, k')) →
      ‖dE ((0 : S ρ), (1 : ℂ))‖ ≤ D ∧ Bd (uW (ρ * x') 0) Cx (SomR (c + h * x) (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))))
    (hY : ‖Y‖ ≤ nY) (hcn : ‖cOf ρ E₀‖ ≤ nc) (hW : ‖Wof ρ Y E₀‖ ≤ nW) (hZ : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ)
    (hG : ‖Gof ρ (ω : ℂ) Y E₀‖ ≤ nG) (hEn : ‖E₀‖ ≤ nE) (hZ1 : ‖Z1of (c + h * x) (ω : ℂ) Y E₀‖ ≤ nZ1) :
    ‖((colV X x₀R (c + h * x) colW : EOdd ρ) : XP ρ) -
        fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ ((colW : EOdd ρ) : XP ρ)) (x : ℂ)‖ ≤
      XA * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).1 +
        XAd * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex Cx D nY nc nW nZ nG nE nZ1 N₀).2 := by
  set e := c + h * x with he
  have hρ : 0 < ρ := Fact.out
  have hFc := hF.toFieldContr
  have hre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hθW : thetaX ρ ((colW : EOdd ρ) : XP ρ) = ((0 : S ρ), (1 : ℂ)) := by simp [colW]
  -- the real side
  obtain ⟨L, dE, hL, hdE, hLeq, hLf⟩ := hasFDerivAt_Fmap hFc
  have hxθ' : thetaX ρ (x₀R e : XP ρ) = (Y, (ω : ℂ)) := hxθ
  have hdreal : dE ((0 : S ρ), (1 : ℂ)) = Hop ρ 0 e (SomR e (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) := by
    have := real_d_om hFc hLeq
    rw [hxθ'] at this
    simpa [Som_real] using this
  have hEfix' : E₀ = Phi ρ e (ω : ℂ) Y E₀ := by
    have := hFc.fix; rw [hxθ'] at this; simpa using this
  have hLW : ((dFodd (fun e => parityPres e) e (x₀R e) colW : EOdd ρ) : XP ρ) =
      (thetaX ρ).symm (-(Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) +
        Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀)), 0) := by
    rw [coe_dFodd (fun e => parityPres e) hL colW, hθW, hLf, dFgen_om, hxθ']
  -- the tilde side
  have heU' : (e : ℂ) ∈ U := heU
  obtain ⟨Lt, hLt, hdtq, hcolT⟩ := tilde_d_om hCN heU' hre hx₀
  obtain ⟨L1, -, -, hLq, -⟩ := tilde_d_c hCN heU' hx₀
  set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
  have hR0 : dist (x₀ (e : ℂ)) (x₀ (e : ℂ)) < R' := by simpa using hCN.R_pos
  obtain ⟨hEtball, hEtfix0⟩ := EfT_spec hCN heU' hR0
  have hEtfix : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et := by
    calc Et = PhiT ρ N₀ (e : ℂ) (x₀ (e : ℂ)).2 (x₀ (e : ℂ)).1 Et := hEtfix0
      _ = _ := by rw [hx₀]
  have hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E₀ - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E₀ - Et‖ := by
    have := (hCN.lip (e : ℂ) heU' (x₀ (e : ℂ)) hR0).dist_le_mul E₀ hEball Et hEtball
    rw [Real.coe_toNNReal qC hCN.q_nonneg, hx₀] at this
    simpa [dist_eq_norm, hqC] using this
  have hdt : Lt ((0 : S ρ), (1 : ℂ)) = HopT ρ N₀ (e : ℂ) (SomR e (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ)))) := by
    rw [← Som_real]; exact hdtq
  obtain ⟨hDn, hSx⟩ := hdn dE hdE hLeq
  have hLq' : ∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' g) +
      R1of e (ω : ℂ) Y Et * g)‖ ≤ qt * ‖g‖ := by
    intro g
    have := hLq g
    rw [Z1c_real, R1c_real] at this
    simpa [hqC] using this
  obtain ⟨hA1, hA2⟩ := tau_Gom (e := e) ⟨hhe.1, hhe.2⟩ (N₀ := N₀) hω (Y := Y) (E := E₀) (Et := Et) (d := dE ((0 : S ρ), (1 : ℂ)))
    (dt := Lt ((0 : S ρ), (1 : ℂ))) hEfix' hEtfix hqt hlip hdreal hdt hLq' hx' hP hEx hSx hDn hY hcn hW hZ hG hEn hZ1
  have hfcol : fcol ρ N₀ E₁ ε₁ Xh c h x₀ ((0 : S ρ), (1 : ℂ)) (x : ℂ) =
      (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) - Xh (x : ℂ) ((thetaX ρ).symm
        (-(Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ)))) + Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et)), 0)) := by
    unfold fcol
    have hee : ((c : ℂ) + h * (x : ℂ)) = (e : ℂ) := by rw [he]; push_cast; ring
    rw [hee, hcolT, AopC_real, AderC_real]
  rw [hθW, hfcol]
  have hcolV : ((colV X x₀R e colW : EOdd ρ) : XP ρ) = (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) -
      Xh (x : ℂ) ((thetaX ρ).symm (-(Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) +
        Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀)), 0)) := by
    have h1 : colV X x₀R e colW = colW - X e (dFodd (fun e => parityPres e) e (x₀R e) colW) := rfl
    rw [h1]
    have : ((colW - X e (dFodd (fun e => parityPres e) e (x₀R e) colW) : EOdd ρ) : XP ρ) =
        ((colW : EOdd ρ) : XP ρ) - ((X e (dFodd (fun e => parityPres e) e (x₀R e) colW) : EOdd ρ) : XP ρ) := rfl
    rw [this, ← hXhX, hLW]
    have : ((colW : EOdd ρ) : XP ρ) = (thetaX ρ).symm ((0 : S ρ), (1 : ℂ)) := by
      rw [← hθW]; simp
    rw [this]
  rw [hcolV]
  have hsub : ∀ a b : S ρ, (thetaX ρ).symm (-a, 0) - (thetaX ρ).symm (-b, 0) = -(thetaX ρ).symm (a - b, 0) := by
    intro a b; rw [← map_sub, ← map_neg]; congr 1; ext <;> simp [sub_eq_add_neg, add_comm]
  set a_t := Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ)))) + Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et) with ha_t
  set a_r := Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) + Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀) with ha_r
  have hdiff : (thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) -
      ((thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0))) =
      -(Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ))) -
          deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))), 0)) +
      Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀), 0))) := by
    have h1 : (thetaX ρ).symm (-a_t, 0) - (thetaX ρ).symm (-a_r, 0) = -((thetaX ρ).symm (a_t - a_r, 0)) := hsub a_t a_r
    have h2 : a_t - a_r = Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ))) - deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) +
        Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀) := by
      rw [ha_t, ha_r, map_sub, map_sub]; abel
    have h3 : (thetaX ρ).symm (a_t - a_r, 0) = (thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) (deltaGom (ω : ℂ) Y Et (Lt ((0 : S ρ), (1 : ℂ))) -
        deltaGom (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))), 0) + (thetaX ρ).symm (Ader ρ e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀), 0) := by
      rw [h2, ← map_add]; congr 1; ext <;> simp
    have h4 : Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0)) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) =
        -(Xh (x : ℂ) ((thetaX ρ).symm (a_t - a_r, 0))) := by
      rw [← map_sub, h1, map_neg]
    rw [h3, map_add] at h4
    have : (thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) -
        ((thetaX ρ).symm (0, 1) - Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0))) =
        Xh (x : ℂ) ((thetaX ρ).symm (-a_t, 0)) - Xh (x : ℂ) ((thetaX ρ).symm (-a_r, 0)) := by abel
    rw [this, h4]
  rw [hdiff, norm_neg]
  refine (norm_add_le _ _).trans (add_le_add ((hXA _).trans (mul_le_mul_of_nonneg_left ?_ hXA0))
    ((hXAd _).trans (mul_le_mul_of_nonneg_left ?_ hXAd0)))
  · exact hA1
  · exact hA2

end DSS.NKWideTauOm
