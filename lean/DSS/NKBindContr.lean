import DSS.NKBindCol
import DSS.NKBindForm


/-!
# `Z` of a box from the columns (proof/A_all.md §3, §7; nk_box.py:112-125, 134; #1329, leanbind)

`contr_box`: `‖1 − X dF‖ ≤ Z` at every real `e ∈ [a, b]`, with `Z` at least the largest of the near columns (`near_col`, every `p` with
`j ≤ J+1`, `0 < μ ≤ M₂`), the column of `ω` (`omega_col`), the high powers (`zHigh`, from the norms of the fields `hF`) and the high harmonics
(`WideAt` at each `e`). The center is real and `X e` commutes with the reflection (`hrefx`, `hrefX`: `XPoly_refl`), so `μ > 0` suffices.
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000

namespace DSS.NKBindContr

open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE DSS.NKComplexCol
  DSS.NKColumnBound DSS.NKColumnProg DSS.NKContrNumbers DSS.NKWide DSS.NKWideB DSS.NKWideColumn DSS.NKWideTauNum DSS.NKWideOm
  DSS.NKFieldWF DSS.NKWideContr DSS.NKBindCol DSS.NKCenters

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem e_of_s {a b : ℝ} (hab : a < b) (e : ℝ) : (a + b) / 2 + (b - a) / 2 * sOf a b e = e := by
  unfold sOf
  have : b - a ≠ 0 := by linarith
  field_simp
  ring

/-- **`Z` of the box from the columns** (the program's `Z = max(near, high, wide, ω)` on the whole box): the near columns (`j ≤ J+1`,
`0 < μ ≤ M₂`) by `near_col`, the column of `ω` by `omega_col`, the far columns (`hF`, `zHigh`) and the high harmonics (`hW`, `WideAt`)
as in `contr_of_near_high_wide_pos`. -/
theorem contr_box {a b c h : ℝ} {J M M₂ : ℕ} (hM₂ : Odd M₂) (hab : a < b) (hc : c = (a + b) / 2) (hh : h = (b - a) / 2)
    {N₀ : ℕ} {x₀C : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {ϱ : ℝ} (hϱ : 1 < ϱ)
    (hC : CNums N₀ (Ue ϱ c h) x₀C E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb y1b z1b r1b kB gH A Ad bW : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Y1c e Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ y1b ∧ ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧
      ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧ ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A)
    (hnumW : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀C e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ Gb ∧
      ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ z1b ∧ ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀C e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧
      ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A ∧ ‖AderC ρ e ω‖ ≤ Ad ∧ ‖Bder ρ ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀C e)))‖ ≤ bW)
    (hq : qEll gH kB z1b Wb r1b < 1)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ) (hP : P = Icc a b)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA XAd : ℝ} (hXA0 : 0 ≤ XA) (hXAd0 : 0 ≤ XAd)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    (hXAd : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Ader ρ (c + h * x) (ω : ℂ) f, 0))‖ ≤ XAd * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x')
    {Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFields P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x)
    (hfldsW : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFieldsW P x₀R x₀C E₁ ε₁ (c + h * x) x' Px Ex nY nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x Zn Zx)
    {wlow τbar mbar τbarW mbarW c₀ εb εbW Znear Zw Z : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hwlow : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) → wlow ≤ |ω|)
    (hτj : ∀ (p : Idx), ¬ Even p.2 → p.1 ≤ J + 1 → ∀ x : ℝ, |x| ≤ 1 →
      XA * tauY (ρ := ρ) N₀ (c + h * x) x' qt Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx y1x z1x r1x p.1 ≤ τbar * ρ ^ p.1)
    (hτω : ∀ x : ℝ, |x| ≤ 1 → ∀ ω : ℝ, wlow ≤ |ω| →
      XA * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).1 +
        XAd * (tauW (ρ := ρ) N₀ (c + h * x) ω x' qt Px Ex nY nE cn Wn Gn z1 r1 Wx z1x r1x Zn Zx).2 ≤ τbarW)
    (hnode : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → 0 < p.2 → p.2.natAbs ≤ M₂ → ∀ j < N, ‖colV X x₀R (c + h * rnode N j) (colY p hp)‖ ≤ mbar * ρ ^ p.1)
    (hnodeW : ∀ j < N, ‖colV X x₀R (c + h * rnode N j) colW‖ ≤ mbarW) (hc0 : 0 < c₀)
    (hcos : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb)
    (hεW : 2 * (1 + XO * (A * (bW * opzEll ρ gH kB z1b cb Wb Gb r1b) + Ad * Gb)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εbW)
    (hZn : (mbar + τbar + εb) / c₀ + εb + τbar ≤ Znear) (hZw : (mbarW + τbarW + εbW) / c₀ + εbW + τbarW ≤ Zw)
    {ef qq Zwide : ℝ} (hqq : qq < 1)
    (hF : ∀ e ∈ P, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧ (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ qq ∧ ‖cOf ρ E₀‖ ≤ cn ∧
      ‖Wof ρ (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Wn ∧
      ‖Gof ρ (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x₀R e : XP ρ)).1‖ ≤ y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x₀R e : XP ρ)).2
        (thetaX ρ (x₀R e : XP ρ)).1 E₀))‖ ≤ z1)
    (hef : ∀ e ∈ P, 0 ≤ e ∧ e ≤ ef) (hW : ∀ e ∈ P, WideAt X x₀R P J M M₂ Zwide e)
    (hrefX : ∀ e ∈ P, ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hrefx : ∀ e ∈ P, reflOdd (x₀R e) = x₀R e)
    (hZ : max (max Znear Zwide) (max (zHigh ρ J ef cn Wn Gn y1 z1 qq) Zw) ≤ Z) :
    ∀ e ∈ Icc a b, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤ Z := by
  subst hP hc hh
  have hρ : 0 < ρ := Fact.out
  have hmain := contr_of_near_high_wide_pos (Znear := Znear) (Zw := Zw) X x₀R (Icc a b) J M₂ M hM₂ hqq hef hF
    (fun p hp hpJ hμ hμM e he => ?_) hW (fun e he => ?_) hrefX hrefx
  · intro e he
    exact (hmain e he).trans hZ
  · have hs := abs_sOf_le hab he
    have h1 := near_col (c := (a + b) / 2) (h := (b - a) / 2) hϱ (by linarith) hC hX hXO hXO0 hnum hq X x₀R (Icc a b) hXhX hXA0 hXA hqt hqC hx'
      hflds p hp (τbar := τbar) (mbar := mbar) (c₀ := c₀) (εb := εb) hN hN1 hdN hd1 (hτj p hp hpJ) (hnode p hp hpJ hμ hμM) hc0 hcos hε hs
    rw [e_of_s hab e] at h1
    exact h1.trans (by rw [mul_comm]; exact mul_le_mul_of_nonneg_right hZn (pow_pos hρ _).le)
  · have hs := abs_sOf_le hab he
    have h1 := omega_col (c := (a + b) / 2) (h := (b - a) / 2) hϱ (by linarith) hC hX hXO hXO0 hnumW hq X x₀R (Icc a b) hXhX hXA0 hXAd0 hXA hXAd
      hqt hqC hx' hfldsW (wlow := wlow) (τbar := τbarW) (mbar := mbarW) (c₀ := c₀) (εb := εbW) hN hN1 hdN hd1 hwlow hτω hnodeW hc0 hcos hεW hs
    rw [e_of_s hab e] at h1
    exact h1.trans hZw


end DSS.NKBindContr
