import DSS.NKWideTau4

/-!
# `τ`: the change of `δG` of a column from the numbers (proof/A_all.md §7 "τ"; nk_box.py:102-111; row 83; #1329)

`tau_G`: at a real `e`, a real center `(Y, ω)`, the real field `E` and the field `Ẽ` of `F̃`, the derivatives `d`, `d̃` of the two fields
along a column `k`: `‖δG̃ − δG‖ ≤ τG`, with `τG` the chain of `NKWideTau`, `NKWideTau2`, `NKWideTau3` from the numbers: the norms in the weight
`ρ` and in the weight `ρx` of the fields. The program's `tV` is `1.01 XA τG` plus the rounding of `X′` in float64: `τG` here keeps the
second-order terms, so `tV ≥ XA τG` is a finite check of numbers (`tau_col_of_numbers`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTau5

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKComplexE DSS.NKComplexCol

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **`S(E; d)` in a centred weight**: `Bd (vW r σ μ₀) (Y₁ K + Z₁ (W·(r D/2) + c K)/r + R₁ D) S`. -/
theorem bd_Sof {r σ : ℝ} {μ₀ : ℤ} (hr : 0 < r) (hσ : 0 ≤ σ) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r σ e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {K D : ℝ} {k d : S ρ} (hk : Bd (vW r σ μ₀) K k)
    (hd : Bd (vW r σ μ₀) D d) :
    Bd (vW r σ μ₀) (y1 * K + z1 * (r⁻¹ * (Wn * (r * D / 2) + cn * K)) + r1 * D) (Sof e (ω : ℂ) Y E d k) := by
  have hvn := vW_nonneg (r := r) hr.le σ μ₀
  have hm : ∀ p q, vW r σ μ₀ (p + q) ≤ uW r σ p * vW r σ μ₀ q := fun p q => vW_add hr.le hσ μ₀ p q
  have h1 := Bd.mul1 hvn hvn hm hF.Y1 hk
  have hM := bd_M hr hσ hF hk hd
  have h2 := Bd.mul1 hvn hvn hm hF.Z1 (Bd.Bop_vW hr hω hM)
  have h3 := Bd.mul1 hvn hvn hm hF.R1 hd
  unfold Sof
  have := (h1.add hvn h2).add hvn h3
  exact this

/-- The chain of numbers of the note's §7 "τ" (first order kept, second order exact). -/
noncomputable def dEnum (ρ x' t qt Px Ex : ℝ) (N₀ : ℕ) : ℝ :=
  (x' ^ (N₀ + 1))⁻¹ * (Px + t * (ρ * x' * (Ex * (Px + Ex)))) / (1 - qt)

noncomputable def dcnum (ρ nc dE : ℝ) : ℝ := nc * (ρ / 2 * dE * Real.exp (ρ / 2 * dE))

noncomputable def dGnum (dc nZ dZ nc : ℝ) : ℝ := dc * (nZ + dZ) + nc * dZ

noncomputable def dPnum (e ρ dZ nZ : ℝ) : ℝ := 1 / 2 * (e * (ρ * (dZ * (2 * nZ + dZ))))

noncomputable def dZ1num (e t ρ dE dZ nZ nE : ℝ) : ℝ :=
  e * ρ * (t * (ρ * dE) * (nZ + dZ) + (1 + t * (ρ * nE)) * dZ)

/-- `Δ₁`, the change of the right side of the equation of `d` for the same `d`. -/
noncomputable def Delta1num (ρ K D dY1 dZ1 nWt nct nZ1 dW dc dR1 : ℝ) : ℝ :=
  dY1 * K + dZ1 * (1 / ρ * (nWt * (ρ / 2 * D) + nct * K)) + nZ1 * (1 / ρ * (dW * (ρ / 2 * D) + dc * K)) + dR1 * D

/-- **The change of `δG` of the column**: `τG`. -/
noncomputable def tauGnum (ρ K D dd nGt nWt nct nW nc dG dW dc : ℝ) : ℝ :=
  ρ / 2 * dd * (nGt + nct * nWt / ρ) + ρ / 2 * D * dG + nct / ρ * (ρ / 2 * D * dW + dc * K) +
    dc / ρ * (ρ / 2 * D * nW + nc * K)

/-- **`τG` from the numbers**: the whole chain, `δE → δc → δW → δZ → δG, δP → δY₁, δZ₁, δR₁ → Δ₁, δd → τG`. -/
noncomputable def tauGfull (ρ e t x' qt Px Ex Cx K D nY nc nW nZ nG nE nZ1 : ℝ) (N₀ : ℕ) : ℝ :=
  let dE := dEnum ρ x' t qt Px Ex N₀
  let dc := dcnum ρ nc dE
  let dW := dc * nY
  let dZ := dW / ρ
  let dG := dGnum dc nZ dZ nc
  let dP := dPnum e ρ dZ nZ
  let dY1 := t * (ρ * dE) * nY
  let dZ1 := dZ1num e t ρ dE dZ nZ nE
  let dR1 := t * (ρ * (dP + 2 * dE))
  let Δ1 := Delta1num ρ K D dY1 dZ1 (nW + dW) (nc + dc) nZ1 dW dc dR1
  let dd := ((x' ^ (N₀ + 1))⁻¹ * Cx + Δ1) / (1 - qt)
  tauGnum ρ K D dd (nG + dG) (nW + dW) (nc + dc) nW nc dG dW dc

theorem tau_G {e : ℝ} (he : 0 ≤ e ∧ e < 1) {N₀ : ℕ} {ω : ℝ} (hω : ω ≠ 0) {Y E Et d dt k : S ρ}
    (hE : E = Phi ρ e (ω : ℂ) Y E) (hEt : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) {qt : ℝ} (hqt : qt < 1)
    (hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E - Et‖)
    (hd : d = Hop ρ 0 e (Sof e (ω : ℂ) Y E d k)) (hdt : dt = HopT ρ N₀ (e : ℂ) (Sof e (ω : ℂ) Y Et dt k))
    (hL : ∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' g) +
      R1of e (ω : ℂ) Y Et * g)‖ ≤ qt * ‖g‖)
    {x' : ℝ} (hx' : 1 < x') {Px Ex : ℝ} (hP : Bd (uW (ρ * x') 0) Px (Pof ρ e (ω : ℂ) Y E)) (hEx : Bd (uW (ρ * x') 0) Ex E)
    {Cx : ℝ} (hSx : Bd (uW (ρ * x') 0) Cx (Sof e (ω : ℂ) Y E d k))
    {K D nY nc nW nZ nG nE nZ1 : ℝ} (hk : ‖k‖ ≤ K) (hdn : ‖d‖ ≤ D) (hY : ‖Y‖ ≤ nY) (hc : ‖cOf ρ E‖ ≤ nc)
    (hW : ‖Wof ρ Y E‖ ≤ nW) (hZ : ‖Zof ρ (ω : ℂ) Y E‖ ≤ nZ) (hG : ‖Gof ρ (ω : ℂ) Y E‖ ≤ nG) (hEn : ‖E‖ ≤ nE)
    (hZ1 : ‖Z1of e (ω : ℂ) Y E‖ ≤ nZ1) :
    ‖deltaG (ω : ℂ) Y Et k dt - deltaG (ω : ℂ) Y E k d‖ ≤ tauGfull ρ e (e1 e) x' qt Px Ex Cx K D nY nc nW nZ nG nE nZ1 N₀ := by
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hE0 : ‖Et - E‖ ≤ dEnum ρ x' (e1 e) qt Px Ex N₀ := delta_E he hE hEt hqt hlip hx' hP hEx
  set dE := dEnum ρ x' (e1 e) qt Px Ex N₀ with hdE
  have hdE0 : 0 ≤ dE := (norm_nonneg _).trans hE0
  have hdc := c_diff E Et hE0
  have hdc' : ‖cOf ρ Et - cOf ρ E‖ ≤ dcnum ρ nc dE :=
    hdc.trans (mul_le_mul_of_nonneg_right hc (by have := Real.exp_pos (ρ / 2 * dE); positivity))
  set dc := dcnum ρ nc dE with hdc_def
  have hdW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dc * nY := (W_diff Y E Et hdc').trans (mul_le_mul_of_nonneg_left hY ((norm_nonneg _).trans hdc'))
  set dW := dc * nY with hdW_def
  have hdZ : ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dW / ρ := Z_diff hω Y E Et hdW
  set dZ := dW / ρ with hdZ_def
  have hdG : ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ dGnum dc nZ dZ nc := by
    have := G_diff (ω : ℂ) Y E Et hdc' hdZ hZ
    refine this.trans ?_
    unfold dGnum
    have := mul_le_mul_of_nonneg_right hc ((norm_nonneg _).trans hdZ)
    linarith
  set dG := dGnum dc nZ dZ nc with hdG_def
  have hdP : ‖Pof ρ e (ω : ℂ) Y Et - Pof ρ e (ω : ℂ) Y E‖ ≤ dPnum e ρ dZ nZ := P_diff he.1 (ω : ℂ) Y E Et hdZ hZ
  set dP := dPnum e ρ dZ nZ with hdP_def
  have hdY1 : ‖Y1of e Y Et - Y1of e Y E‖ ≤ e1 e * (ρ * dE) * nY :=
    (Y1_diff he Y E Et hE0).trans (mul_le_mul_of_nonneg_left hY (by have := e1_nonneg he; positivity))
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
  have hΔ := S_diff hω Y E Et d k hk hdn hdY1 hdZ1 hZ1 hWt hct hdW hdc' hdR1
  have hT : ‖Dh ρ e N₀ (Sof e (ω : ℂ) Y E d k)‖ ≤ (x' ^ (N₀ + 1))⁻¹ * Cx := by
    have : Bd (fun p : Idx => (ρ * x') ^ p.1) Cx (Sof e (ω : ℂ) Y E d k) := hSx.mono_v fun p => by rw [uW_zero]
    exact norm_Dh_le he N₀ hx' this
  have hdd := delta_d he hd hdt hqt hL hT hΔ
  exact (delta_diff hω Y E Et d dt k hk hdn hdd hGt hWt hct hW hc hdG hdW hdc')

end DSS.NKWideTau5
