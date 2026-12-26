import DSS.NKWideTauOm

/-!
# `τ` from the numbers alone (proof/A_all.md §7; nk_box.py:102-111; row 83; #1329)

`hdn_colY`, `hdn_colW`: the bounds of the derivative of the real field and of the right side of its equation in the weight `ρx`
that `tau_col` and `tau_colom` ask for, from the numbers of `Norms` in the weights `ρ` and `ρx` (`dE_bd`, `bd_Sof`, `dE_bd_om`,
`bd_SomR`). So `tau_colY`, `tau_colW` have only numbers, the identifications of `X̂` and the ball of `CNums` as hypotheses.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTauNum

open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKWideTau6 DSS.NKWideB DSS.NKWideOm DSS.NKWideTauOm DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound DSS.NKContrNumbers Metric Set

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The program's `T`-side numbers for a Y-column `colY p`: `Cx = Y₁ Kx + Z₁ (W·(ρx Dx/2) + c Kx)/(ρx) + R₁ Dx`. -/
noncomputable def CxY (ρ x' cx Wx y1x z1x r1x : ℝ) (j : ℕ) : ℝ :=
  y1x * (ρ * x') ^ j + z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (d0B (ρ * x') cx Wx y1x z1x r1x * (ρ * x') ^ j) / 2) + cx * (ρ * x') ^ j)) +
    r1x * (d0B (ρ * x') cx Wx y1x z1x r1x * (ρ * x') ^ j)

theorem hdn_colY {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0)
    (hxθ : thetaX ρ (x : XP ρ) = (Y, (ω : ℂ))) {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ}
    (hF0 : FieldBd ρ 0 e (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1) (hq0 : qB Wn z1 r1 < 1) {x' : ℝ} (hx' : 1 < x')
    (hFx : FieldBd (ρ * x') 0 e (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hqx : qB Wx z1x r1x < 1) (p : Idx) (hp : ¬ Even p.2) :
    ∀ dE : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE (thetaX ρ (x : XP ρ)) →
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (0, k')) →
      ‖dE (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ))‖ ≤ d0B ρ cn Wn y1 z1 r1 * ρ ^ p.1 ∧
        Bd (uW (ρ * x') 0) (CxY ρ x' cx Wx y1x z1x r1x p.1)
          (Sof e (ω : ℂ) Y E₀ (dE (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ))) (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1) := by
  intro dE hdE hLeq
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hFc := hF.toFieldContr
  rw [hxθ] at hFc hdE hLeq
  have hk2 : (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).2 = 0 := by simp [colY]
  have hk0 := bd_colY (ρ := ρ) hρ.le 0 p hp
  have hkx := bd_colY (ρ := ρ) hρx.le 0 p hp
  have hd0 := dE_bd hρ le_rfl hFc hω rfl hF0 hq0 hLeq hk2 hk0
  have hdx := dE_bd hρx le_rfl hFc hω rfl hFx hqx hLeq hk2 hkx
  refine ⟨?_, ?_⟩
  · have : Bd (fun p' : Idx => ρ ^ p'.1) (d0B ρ cn Wn y1 z1 r1 * ρ ^ p.1) (dE (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ))) :=
      hd0.mono_v fun p' => by rw [vW_zero]
    exact bd_wt_iff.1 this
  · have := bd_Sof hρx le_rfl hω hFx hkx hdx
    refine (this.mono_v fun p' => ?_).mono_C (le_of_eq ?_)
    · rw [uW_zero, vW_zero]
    · unfold CxY; rfl

theorem norm_Bd_uW0 {r C : ℝ} {g : S ρ} (h : Bd (uW r 0) C g) (hr : r = ρ) : ‖g‖ ≤ C := by
  subst hr
  exact bd_wt_iff.1 (h.mono_v fun p => by rw [uW_zero])

/-- **`τ` of a Y-column from the numbers**: `‖colV − fcol‖ ≤ XA · tauGfull` for `v = colY p`, with the numbers of `Norms` in the
weights `ρ` (`hF0`) and `ρx` (`hFx`), the norms `nY, nZ, nE`, `Px, Ex`, and the identifications `hXhX`, `hXA` of `X̂`. -/
theorem tau_colY {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ qC R' : ℝ} (hCN : CNums N₀ U x₀ E₁ ε₁ qC R')
    {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1) (heU : ((c + h * x : ℝ) : ℂ) ∈ U)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q)
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁) (p : Idx) (hp : ¬ Even p.2)
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : qC = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nZ nE : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ} (hF0 : FieldBd ρ 0 (c + h * x) (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1)
    (hq0 : qB Wn z1 r1 < 1) (hFx : FieldBd (ρ * x') 0 (c + h * x) (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hqx : qB Wx z1x r1x < 1)
    (hY : ‖Y‖ ≤ nY) (hZ : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ) (hEn : ‖E₀‖ ≤ nE) :
    ‖((colV X x₀R (c + h * x) (colY p hp) : EOdd ρ) : XP ρ) -
        fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)) (x : ℂ)‖ ≤
      XA * tauGfull ρ (c + h * x) (e1 (c + h * x)) x' qt Px Ex (CxY ρ x' cx Wx y1x z1x r1x p.1) (ρ ^ p.1)
        (d0B ρ cn Wn y1 z1 r1 * ρ ^ p.1) nY cn Wn nZ Gn nE z1 N₀ := by
  have hρ : 0 < ρ := Fact.out
  have hk : ‖(thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1‖ ≤ ρ ^ p.1 := by
    have h1 := bd_colY (ρ := ρ) hρ.le 0 p hp
    exact bd_wt_iff.1 (h1.mono_v fun p' => by rw [vW_zero])
  have hk2 : (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).2 = 0 := by simp [colY]
  refine tau_col hCN hhe heU X x₀R hF hω hxθ hx₀ hEball (colY p hp) hk2 hXhX hXA0 hXA hqt hqC hx' hP hEx hk
    (hdn_colY hF hω hxθ hF0 hq0 hx' hFx hqx p hp) hY (norm_Bd_uW0 hF0.c rfl) (norm_Bd_uW0 hF0.W rfl) hZ (norm_Bd_uW0 hF0.G rfl) hEn
    (norm_Bd_uW0 hF0.Z1 rfl)

/-- **`S` of the column of `ω` in a weight**. -/
theorem bd_SomR {r : ℝ} (hr : 0 < r) {e : ℝ} {ω : ℝ} (hω : ω ≠ 0) {Y E : S ρ} {cn Wn Gn y1 z1 r1 : ℝ}
    (hF : FieldBd r 0 e (ω : ℂ) Y E cn Wn Gn y1 z1 r1) {Zn D : ℝ} (hZ : Bd (vW r 0 0) Zn (Zof ρ (ω : ℂ) Y E)) {d : S ρ}
    (hd : Bd (vW r 0 0) D d) :
    Bd (vW r 0 0) (z1 * (r⁻¹ * (Wn * (r * D / 2)) + 1 / |ω| * Zn) + r1 * D) (SomR e (ω : ℂ) Y E d) := by
  have hvn := vW_nonneg (r := r) hr.le 0 0
  have hm : ∀ p q, vW r 0 0 (p + q) ≤ uW r 0 p * vW r 0 0 q := fun p q => vW_add hr.le (le_refl 0) 0 p q
  have h1 : Bd (vW r 0 0) (Wn * (r * D / 2)) (Wof ρ Y E * Id' d) := Bd.mul1 hvn hvn hm hF.W (bd_Id hr hd)
  have h2 := Bd.Bop_vW hr hω h1
  have h3 := bd_Bder hvn hω (f := Wof ρ Y E) (C := Zn) hZ
  have h4 := Bd.mul1 hvn hvn hm hF.Z1 (h2.add hvn h3)
  have h5 := Bd.mul1 hvn hvn hm hF.R1 hd
  exact h4.add hvn h5

theorem hdn_colW {P : Set ℝ} {e : ℝ} {x : EOdd ρ} {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P e (thetaX ρ (x : XP ρ)) E₀ ε q) {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0)
    (hxθ : thetaX ρ (x : XP ρ) = (Y, (ω : ℂ))) {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ}
    (hF0 : FieldBd ρ 0 e (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1) (hZ0 : Bd (vW ρ 0 0) Zn (Zof ρ (ω : ℂ) Y E₀))
    (hq0 : qB Wn z1 r1 < 1) {x' : ℝ} (hx' : 1 < x')
    (hFx : FieldBd (ρ * x') 0 e (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hZx : Bd (vW (ρ * x') 0 0) Zx (Zof ρ (ω : ℂ) Y E₀))
    (hqx : qB Wx z1x r1x < 1) :
    ∀ dE : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (fun y : S ρ × ℂ => Efix ρ e y.2 y.1) dE (thetaX ρ (x : XP ρ)) →
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ e) (E₀, thetaX ρ (x : XP ρ)) (0, k')) →
      ‖dE ((0 : S ρ), (1 : ℂ))‖ ≤ z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1) ∧
        Bd (uW (ρ * x') 0) (z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)) / 2)) + 1 / |ω| * Zx) +
          r1x * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x))) (SomR e (ω : ℂ) Y E₀ (dE ((0 : S ρ), (1 : ℂ)))) := by
  intro dE hdE hLeq
  have hρ : 0 < ρ := Fact.out
  have hρx : 0 < ρ * x' := by nlinarith
  have hFc := hF.toFieldContr
  rw [hxθ] at hFc hdE hLeq
  have hd0 := dE_bd_om hρ hFc hω rfl hF0 hZ0 hq0 hLeq
  have hdx := dE_bd_om hρx hFc hω rfl hFx hZx hqx hLeq
  refine ⟨?_, ?_⟩
  · have : Bd (fun p' : Idx => ρ ^ p'.1) (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) (dE ((0 : S ρ), (1 : ℂ))) :=
      hd0.mono_v fun p' => by rw [vW_zero]
    exact bd_wt_iff.1 this
  · have := bd_SomR hρx hω hFx hZx hdx
    exact this.mono_v fun p' => by rw [uW_zero, vW_zero]

/-- **`τ` of the column of `ω` from the numbers**: `‖colV − fcol‖ ≤ XA τ_ω + XAd δG`. -/
theorem tau_colW {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ qC R' : ℝ} (hCN : CNums N₀ U x₀ E₁ ε₁ qC R')
    {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1) (heU : ((c + h * x : ℝ) : ℂ) ∈ U)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q)
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁)
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : qC = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nE : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    {cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ} (hF0 : FieldBd ρ 0 (c + h * x) (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1)
    (hZ0 : Bd (vW ρ 0 0) Zn (Zof ρ (ω : ℂ) Y E₀)) (hq0 : qB Wn z1 r1 < 1)
    (hFx : FieldBd (ρ * x') 0 (c + h * x) (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x) (hZx : Bd (vW (ρ * x') 0 0) Zx (Zof ρ (ω : ℂ) Y E₀))
    (hqx : qB Wx z1x r1x < 1) (hY : ‖Y‖ ≤ nY) (hEn : ‖E₀‖ ≤ nE) :
    ‖((colV X x₀R (c + h * x) colW : EOdd ρ) : XP ρ) -
        fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ ((colW : EOdd ρ) : XP ρ)) (x : ℂ)‖ ≤
      XA * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex
        (z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)) / 2)) + 1 / |ω| * Zx) +
          r1x * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)))
        (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) nY cn Wn Zn Gn nE z1 N₀).1 +
      XAd * (tauGomfull ρ ω (c + h * x) (e1 (c + h * x)) x' qt Px Ex
        (z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)) / 2)) + 1 / |ω| * Zx) +
          r1x * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)))
        (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) nY cn Wn Zn Gn nE z1 N₀).2 := by
  have hZn : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ Zn := bd_wt_iff.1 (hZ0.mono_v fun p' => by rw [vW_zero])
  exact tau_colom hCN hhe heU X x₀R hF hω hxθ hx₀ hEball hXhX hXA0 hXAd0 hXA hXAd hqt hqC hx' hP hEx
    (hdn_colW hF hω hxθ hF0 hZ0 hq0 hx' hFx hZx hqx) hY (norm_Bd_uW0 hF0.c rfl) (norm_Bd_uW0 hF0.W rfl) hZn
    (norm_Bd_uW0 hF0.G rfl) hEn (norm_Bd_uW0 hF0.Z1 rfl)

end DSS.NKWideTauNum
