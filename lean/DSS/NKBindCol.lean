import DSS.NKWideTauNum
import DSS.NKWideContr


/-!
# The near columns and the column of `ω` on the whole box, from numbers (proof/A_all.md §7; nk_box.py:102-125; #1329, leanbind)

`near_col`: `unit_col_bound` for `colY p` with `hB` from `B_colY` (the numbers of the ellipse) and `hτ` from `tau_colY` (the numbers of `Norms` at
the weights `1` and `ρx′`, `TauFields` at each real `e` of the box): `‖(1 − X dF) colY p‖ ≤ ρ^j ((m + τ̄ + ε̄)/c₀ + ε̄ + τ̄)`.
`omega_col`: the same for the column of `ω` (`fcol_bound_om`, `tau_colW`). The names of the numbers are those of the program: `m` the maximum
at the nodes (`own`), `τ̄` its `tV`, `ε̄ ≥ 2Bϱ^{-d}/(ϱ−1)`, `c₀ + dN 2⁻³⁰ ≤ cos(πd/2N)`.
Hypotheses (named, in the statement): `hXhX` (`X̂` extends `X`), `hXA`, `hXAd` (`XA`, `XAd` bound `X̂ (A f, 0)`, `X̂ (Ȧ f, 0)`), `hflds`
(the real field at each `e` has the norms of `TauFields`), `hτj` (the program's `τ` is at most `τ̄ ρ^j`).
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000

namespace DSS.NKBindCol

open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg DSS.NKContrNumbers DSS.NKWide DSS.NKWideB DSS.NKWideColumn DSS.NKWideTau5
  DSS.NKWideTauNum DSS.NKWideOm DSS.NKFieldWF

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The real field at `e` with the numbers the program takes for `τ`** (the weights `1` and `ρx′`, nk_box.py:102-109; the norms
`‖P‖ₓ, ‖E‖ₓ` and `FieldBd` of nk_point.py:206-216): the field `E₀` lies in the ball of the contraction, the center is `(Y, ω)`. -/
def TauFields (P : Set ℝ) (x₀R : ℝ → EOdd ρ) (x₀C : ℂ → S ρ × ℂ) (E₁ : S ρ) (ε₁ : ℝ) (e : ℝ)
    (x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ) : Prop :=
  ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (Y : S ρ) (ω : ℝ), FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ ω ≠ 0 ∧
    thetaX ρ (x₀R e : XP ρ) = (Y, (ω : ℂ)) ∧ x₀C (e : ℂ) = (Y, (ω : ℂ)) ∧ E₀ ∈ closedBall E₁ ε₁ ∧
    Bd (uW (ρ * x') 0) Px (Pof ρ e (ω : ℂ) Y E₀) ∧ Bd (uW (ρ * x') 0) Ex E₀ ∧
    FieldBd ρ 0 e (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1 ∧ qB Wn z1 r1 < 1 ∧
    FieldBd (ρ * x') 0 e (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x ∧ qB Wx z1x r1x < 1 ∧
    ‖Y‖ ≤ nY ∧ ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ ∧ ‖E₀‖ ≤ nE

/-- The program's `τ` of a Y-column at the power `j` (the right side of `tau_colY` without `XA`). -/
noncomputable def tauY (N₀ : ℕ) (e x' qt Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx y1x z1x r1x : ℝ) (j : ℕ) : ℝ :=
  tauGfull ρ e (e1 e) x' qt Px Ex (CxY ρ x' cx Wx y1x z1x r1x j) (ρ ^ j) (d0B ρ cn Wn y1 z1 r1 * ρ ^ j) nY cn Wn nZ Gn nE z1 N₀

theorem real_mem_Ell {ϱ : ℝ} (hϱ : 1 < ϱ) {x : ℝ} (hx : |x| ≤ 1) : (x : ℂ) ∈ Ell ϱ := by
  have h0 : 0 < ϱ := by linarith
  have h1 : (0 : ℝ) < (ϱ + ϱ⁻¹) / 2 - 1 := by
    have : ϱ⁻¹ * ϱ = 1 := inv_mul_cancel₀ h0.ne'
    have h2 : 0 < ϱ⁻¹ := inv_pos.2 h0
    nlinarith [sq_nonneg (ϱ - 1), mul_pos h2 (sub_pos.2 hϱ)]
  exact DSS.NKBoxShift.closedBall_subset_Ell (t := 0) hϱ hx h1 (mem_closedBall_self le_rfl)

/-- **A near column on the whole box, from numbers** (`unit_col_bound` with `hB` from `B_colY` and `hτ` from `tau_colY`): the
column `u^j e^{iμθ}` of `1 − X dF` is at most `ρ^j ((m + τ̄ + εb)/c₀ + εb + τ̄)` at every `e = c + h x`, `|x| ≤ 1`, if its value at the
nodes is at most `m ρ^j`, `XA · τ(j) ≤ τ̄ ρ^j`, and `εb ≥ 2 B ϱ^{-d}/(ϱ − 1)` for `B = 1 + XO(2 + A · op)`. -/
theorem near_col {N₀ : ℕ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb y1b z1b r1b kB gH A : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Y1c e Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ y1b ∧ ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧
      ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧ ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A)
    (hq : qEll gH kB z1b Wb r1b < 1)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧ TauFields P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x)
    (p : Idx) (hp : ¬ Even p.2) {τbar mbar c₀ εb : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hτj : ∀ x : ℝ, |x| ≤ 1 → XA * tauY (ρ := ρ) N₀ (c + h * x) x' qt Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx y1x z1x r1x p.1 ≤ τbar * ρ ^ p.1)
    (hnode : ∀ j < N, ‖colV X x₀R (c + h * rnode N j) (colY p hp)‖ ≤ mbar * ρ ^ p.1) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb) {x : ℝ} (hx : |x| ≤ 1) :
    ‖colV X x₀R (c + h * x) (colY p hp)‖ ≤ ρ ^ p.1 * ((mbar + τbar + εb) / c₀ + εb + τbar) := by
  have hρ : 0 < ρ := Fact.out
  have hρj : 0 < ρ ^ p.1 := pow_pos hρ _
  have hB := B_colY hC hXO hXO0 hnum hq hh p hp
  have h1 := unit_col_bound hϱ hh hC hX X x₀R (colY p hp) hN hN1 hdN hd1 (B := ρ ^ p.1 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)))
    (most := mbar * ρ ^ p.1) (τ := τbar * ρ ^ p.1) (c₀ := c₀) (ε := εb * ρ ^ p.1) hB (fun y hy => ?_) hnode hc0 hc ?_ hx
  · calc _ ≤ _ := h1
      _ = _ := by field_simp
  · obtain ⟨hhe, E₀, ε, q', Y, ω, hF, hω, hxθ, hx₀, hEball, hP, hEx, hF0, hq0, hFx, hqx, hY, hZ, hEn⟩ := hflds y hy
    have heU : ((c + h * y : ℝ) : ℂ) ∈ Ue ϱ c h := by
      have := mem_Ue (c := c) hh (real_mem_Ell hϱ hy)
      simpa using this
    have h2 := tau_colY hC hhe heU X x₀R hF hω hxθ hx₀ hEball p hp (hXhX y hy) hXA0 (hXA y hy Y ω hxθ) hqt hqC hx' hP hEx hF0 hq0 hFx hqx hY hZ hEn
    exact h2.trans (hτj y hy)
  · calc 2 * (ρ ^ p.1 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b))) * (ϱ⁻¹) ^ d / (ϱ - 1)
        = ρ ^ p.1 * (2 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) * (ϱ⁻¹) ^ d / (ϱ - 1)) := by ring
      _ ≤ ρ ^ p.1 * εb := mul_le_mul_of_nonneg_left hε hρj.le
      _ = εb * ρ ^ p.1 := mul_comm _ _

/-- The same for the column of `ω` (`tau_colW`): the extra norms `‖Z‖` in the weights `1` and `ρx′`. -/
def TauFieldsW (P : Set ℝ) (x₀R : ℝ → EOdd ρ) (x₀C : ℂ → S ρ × ℂ) (E₁ : S ρ) (ε₁ : ℝ) (e : ℝ)
    (x' Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ) : Prop :=
  ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (Y : S ρ) (ω : ℝ), FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ ω ≠ 0 ∧
    thetaX ρ (x₀R e : XP ρ) = (Y, (ω : ℂ)) ∧ x₀C (e : ℂ) = (Y, (ω : ℂ)) ∧ E₀ ∈ closedBall E₁ ε₁ ∧
    Bd (uW (ρ * x') 0) Px (Pof ρ e (ω : ℂ) Y E₀) ∧ Bd (uW (ρ * x') 0) Ex E₀ ∧
    FieldBd ρ 0 e (ω : ℂ) Y E₀ cn Wn Gn y1 z1 r1 ∧ Bd (vW ρ 0 0) Zn (Zof ρ (ω : ℂ) Y E₀) ∧ qB Wn z1 r1 < 1 ∧
    FieldBd (ρ * x') 0 e (ω : ℂ) Y E₀ cx Wx Gx y1x z1x r1x ∧ Bd (vW (ρ * x') 0 0) Zx (Zof ρ (ω : ℂ) Y E₀) ∧ qB Wx z1x r1x < 1 ∧
    ‖Y‖ ≤ nY ∧ ‖E₀‖ ≤ nE

/-- The program's `τ` of the column of `ω`: `(XA coefficient, XAd coefficient)` of `tau_colW`. -/
noncomputable def tauW (N₀ : ℕ) (e ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx : ℝ) : ℝ × ℝ :=
  DSS.NKWideTauOm.tauGomfull ρ ω e (e1 e) x' qt Px Ex
    (z1x * ((ρ * x')⁻¹ * (Wx * (ρ * x' * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)) / 2) ) + 1 / |ω| * Zx) +
      r1x * (z1x * (1 / |ω| * Zx) / (1 - qB Wx z1x r1x)))
    (z1 * (1 / |ω| * Zn) / (1 - qB Wn z1 r1)) nY cn Wn Zn Gn nE z1 N₀

theorem omega_col {N₀ : ℕ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb z1b r1b kB gH A Ad bW : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧ ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧
      ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A ∧ ‖AderC ρ e ω‖ ≤ Ad ∧ ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e)))‖ ≤ bW)
    (hq : qEll gH kB z1b Wb r1b < 1)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x')
    {Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFieldsW P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx)
    {wlow τbar mbar c₀ εb : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hwlow : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) → wlow ≤ |ω|)
    (hτj : ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, wlow ≤ |ω| →
      XA * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).1 +
        XAd * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).2 ≤ τbar)
    (hnode : ∀ j < N, ‖colV X x₀R (c + h * rnode N j) colW‖ ≤ mbar) (hc0 : 0 < c₀)
    (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb) {x : ℝ} (hx : |x| ≤ 1) :
    ‖colV X x₀R (c + h * x) colW‖ ≤ (mbar + τbar + εb) / c₀ + εb + τbar := by
  have hB : ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀C (thetaX ρ ((colW : EOdd ρ) : XP ρ)) w‖ ≤
      1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb) := by
    intro w hw
    have hth : thetaX ρ ((colW : EOdd ρ) : XP ρ) = ((0 : S ρ), (1 : ℂ)) := by simp [colW]
    rw [hth]
    exact fcol_bound_om hC hXO hXO0 hnum hq hw hh
  refine unit_col_bound hϱ hh hC hX X x₀R colW hN hN1 hdN hd1 hB (fun y hy => ?_) hnode hc0 hc hε hx
  obtain ⟨hhe, E₀, ε, q', Y, ω, hF, hω, hxθ, hx₀, hEball, hP, hEx, hF0, hZ0, hq0, hFx, hZx, hqx, hY, hEn⟩ := hflds y hy
  have heU : ((c + h * y : ℝ) : ℂ) ∈ Ue ϱ c h := by
    have := mem_Ue (c := c) hh (real_mem_Ell hϱ hy)
    simpa using this
  have h2 := tau_colW hC hhe heU X x₀R hF hω hxθ hx₀ hEball (hXhX y hy) hXA0 hXAd0 (hXA y hy Y ω hxθ) (hXAd y hy Y ω hxθ) hqt hqC hx'
    hP hEx hF0 hZ0 hq0 hFx hZx hqx hY hEn
  exact h2.trans (hτj y hy ω (hwlow y hy Y ω hxθ))

end DSS.NKBindCol
