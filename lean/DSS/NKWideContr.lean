import DSS.NKContrNumbers
import DSS.NKWideRefl

/-!
# `BoxHyp.contr` with `wide` proved (proof/A_all.md §3; nk_point.py:337-355; row 82; #1329)

`WideAt`: the numbers of the program's `wide` at one `e` (the field contraction, the norms in the weights `1`, `σ`, `x`, the
block's matrix `X`, `aw`, `moved`), and `wide_of_WideAt`: they bound every column `j ≤ J+1`, `|μ| > M₂` by `Zwide ρ^j`
(`NKWideBound.wide_column`). `norm_colV_neg`: the column `(j, −μ)` has the norm of the column `(j, μ)` (reflection).

`contr_of_near_high_wide_pos` is `contr_of_near_high_wide` with `hwide` replaced by `WideAt` at every `e` and `hnear` asked for
`μ > 0` only (`hrefX`: `X e` commutes with the reflection, `hrefx`: the center is real).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideContr

open DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKWide DSS.NKWideColumn DSS.NKWideDelta DSS.NKWideBound DSS.NKWideRefl
  DSS.NKContrNumbers DSS.NKComplexE DSS.NKFinalSmooth

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The column `(j, −μ)` is the reflection of the column `(j, μ)`.** -/
theorem colV_refl (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {e : ℝ}
    (hrefX : ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hx : reflOdd (x₀R e) = x₀R e)
    (hd : HasFDerivAt (Fodd ρ e (parityPres e)) (dFodd (fun e => parityPres e) e (x₀R e)) (x₀R e)) (v : EOdd ρ) :
    colV X x₀R e (reflOdd v) = reflOdd (colV X x₀R e v) := by
  unfold colV
  simp only [sub_apply, ContinuousLinearMap.id_apply, ContinuousLinearMap.comp_apply]
  rw [dFodd_refl (fun e => parityPres e) hx hd v, hrefX, map_sub]

theorem norm_colV_neg (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {e : ℝ}
    (hrefX : ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hx : reflOdd (x₀R e) = x₀R e)
    (hd : HasFDerivAt (Fodd ρ e (parityPres e)) (dFodd (fun e => parityPres e) e (x₀R e)) (x₀R e))
    (p q : Idx) (hq : q = (p.1, -p.2)) (hp : ¬ Even p.2) (hq' : ¬ Even q.2) :
    ‖colV X x₀R e (colY q hq')‖ = ‖colV X x₀R e (colY p hp)‖ := by
  rw [← reflOdd_colY p q hq hp hq', colV_refl X x₀R hrefX hx hd, norm_reflOdd]

/-- **The numbers of the program's `wide` at one `e`**: a field contraction at the center, `ω` real with `|ω| ≥ wf`, the matrix `X e`
(the identity outside the block, `hXout`, with the column weights `wX` on it, `hXin`), the weights `aw` of the block's rows
(`haw`), the norms of the fields in the weights `ρ` and `ρx′` (`FieldBd`), the program's `moved` (`hmv`: for every `n` a weight `σ`
with `op e^{-σn} ≤ mv n`), `kk ≤ M₂+1−M`, and `wideNum ≤ Zwide`. The program's lines: nk_point.py:337-355, nk_box.py:93-98. -/
def WideAt (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ) (J M M₂ : ℕ) (Zwide e : ℝ) : Prop :=
  ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω ef wf x' : ℝ) (kk : ℕ) (wX : Idx → ℝ) (aw mv : ℕ → ℝ)
    (cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ),
    FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ ω ≠ 0 ∧ (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) ∧ 0 ≤ e ∧ e ≤ ef ∧
    0 < wf ∧ wf ≤ |ω| ∧ (∀ p, 0 ≤ wX p) ∧ kk + M ≤ M₂ + 1 ∧
    (∀ v : EOdd ρ, (∀ p ∈ blockF J M, Alg.coef p (thetaX ρ (v : XP ρ)).1 = 0) → (thetaX ρ (v : XP ρ)).2 = 0 → X e v = v) ∧
    (∀ (p : Idx) (hp : ¬ Even p.2), p ∈ blockF J M → ‖X e (colY p hp)‖ ≤ wX p * ρ ^ p.1) ∧ (∀ m, 0 ≤ aw m) ∧
    (∀ p ∈ blockF J M, ¬ Even p.2 →
      wX p * (1 / dn p.1 p.2 ω + e * ((2 * (p.1 : ℝ) + 1) / dn p.1 p.2 ω)) ≤ aw p.2.natAbs) ∧
    FieldBd ρ 0 e (ω : ℂ) (thetaX ρ (x₀R e : XP ρ)).1 E₀ cn Wn Gn y1 z1 r1 ∧ qB Wn z1 r1 < 1 ∧ 1 < x' ∧
    FieldBd (ρ * x') 0 e (ω : ℂ) (thetaX ρ (x₀R e : XP ρ)).1 E₀ cx Wx Gx y1x z1x r1x ∧ qB Wx z1x r1x < 1 ∧
    (∀ n : ℕ, ∃ (σ cσ Wσ Gσ y1σ z1σ r1σ : ℝ), 0 ≤ σ ∧
      FieldBd ρ σ e (ω : ℂ) (thetaX ρ (x₀R e : XP ρ)).1 E₀ cσ Wσ Gσ y1σ z1σ r1σ ∧ qB Wσ z1σ r1σ < 1 ∧
      opB ρ cσ Wσ Gσ y1σ z1σ r1σ * Real.exp (-(σ * n)) ≤ mv n) ∧
    wideNum ρ J M M₂ kk wf ef x' cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x mv aw ≤ Zwide

/-- **A column at a high harmonic is bounded by `Zwide ρ^j`** from the numbers of `WideAt`. -/
theorem wide_of_WideAt {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {x₀R : ℝ → EOdd ρ} {P : Set ℝ} {J M M₂ : ℕ} {Zwide e : ℝ}
    (h : WideAt X x₀R P J M M₂ Zwide e) (p : Idx) (hp : ¬ Even p.2) (hj : p.1 ≤ J + 1) (hμ : M₂ + 2 ≤ p.2.natAbs) :
    ‖colV X x₀R e (colY p hp)‖ ≤ Zwide * ρ ^ p.1 := by
  obtain ⟨E₀, ε, q, ω, ef, wf, x', kk, wX, aw, mv, cn, Wn, Gn, y1, z1, r1, cx, Wx, Gx, y1x, z1x, r1x, hF, hω, hxω, he0, hef,
    hwf0, hwf, hw, hkM, hXout, hXin, haw0, haw, hF0, hq0, hx', hFx, hqx, hmv, hZ⟩ := h
  have := wide_column (fun e => parityPres e) he0 hef hF hω hxω hwf0 hwf (X e) hw J M M₂ kk hkM hXout hXin p hp hj hμ haw0 haw
    hF0 hq0 hx' hFx hqx hmv
  refine this.trans ?_
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_right hZ (pow_nonneg (Fact.out : 0 < ρ).le _)

/-- **`‖1 − X dF‖ ≤ max(Znear, Zwide, high, Zw)` with `wide` from numbers and `hnear` for `μ > 0` only**: the columns at high
harmonics from `WideAt` (`wide_of_WideAt`), the columns at negative harmonics from the positive ones by the reflection
(`norm_colV_neg`). Named hypotheses: `hrefX` (`X e` commutes with the reflection: the program's `X′` does), `hrefx` (the center is
real), and those of `contr_of_near_high_wide`. -/
theorem contr_of_near_high_wide_pos (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (J M₂ M : ℕ) (hM₂ : Odd M₂) {ef cn Wn Gn y1 z1 qq Znear Zwide Zw : ℝ} (hqq : qq < 1)
    (he : ∀ e ∈ P, 0 ≤ e ∧ e ≤ ef)
    (hF : ∀ e ∈ P, ∃ (E₀ : S ρ) (ε : ℝ) (q : NNReal) (ω : ℝ), ω ≠ 0 ∧ (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) ∧
      FieldContrE P e (thetaX ρ (x₀R e : XP ρ)) E₀ ε q ∧ (q : ℝ) ≤ qq ∧ ‖cOf ρ E₀‖ ≤ cn ∧
      ‖Wof ρ (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Wn ∧
      ‖Gof ρ (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 E₀‖ ≤ Gn ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * (thetaX ρ (x₀R e : XP ρ)).1‖ ≤ y1 ∧
      ‖(1 + (e1 e : ℂ) • (uEl ρ * E₀)) * ((e : ℂ) • (uEl ρ * Zof ρ (thetaX ρ (x₀R e : XP ρ)).2
        (thetaX ρ (x₀R e : XP ρ)).1 E₀))‖ ≤ z1)
    (hnearPos : ∀ (p : Idx) (hp : ¬ Even p.2), p.1 ≤ J + 1 → 0 < p.2 → (p.2).natAbs ≤ M₂ → ∀ e ∈ P,
      ‖colV X x₀R e (colY p hp)‖ ≤ Znear * ρ ^ p.1)
    (hW : ∀ e ∈ P, WideAt X x₀R P J M M₂ Zwide e)
    (hω : ∀ e ∈ P, ‖colV X x₀R e colW‖ ≤ Zw)
    (hrefX : ∀ e ∈ P, ∀ v : EOdd ρ, X e (reflOdd v) = reflOdd (X e v)) (hrefx : ∀ e ∈ P, reflOdd (x₀R e) = x₀R e) :
    ∀ e ∈ P, ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X e ∘L dFodd (fun e => parityPres e) e (x₀R e)‖ ≤
      max (max Znear Zwide) (max (zHigh ρ J ef cn Wn Gn y1 z1 qq) Zw) := by
  have hd : ∀ e ∈ P, HasFDerivAt (Fodd ρ e (parityPres e)) (dFodd (fun e => parityPres e) e (x₀R e)) (x₀R e) := by
    intro e he'
    obtain ⟨E₀, ε, q, ω, -, -, hFc, -⟩ := hF e he'
    exact hasFDerivAt_Fodd (fun e => parityPres e) hFc
  have hX : ∀ e ∈ P, ∀ v : EOdd ρ, DSS.NKAlgebra.Van (J + 1) (thetaX ρ (v : XP ρ)).1 → (thetaX ρ (v : XP ρ)).2 = 0 → X e v = v := by
    intro e he' v hv hv2
    obtain ⟨E₀, ε, q, ω, ef, wf, x', kk, wX, aw, mv, cn, Wn, Gn, y1, z1, r1, cx, Wx, Gx, y1x, z1x, r1x, hFc, hω', hxω, he0, hef,
      hwf0, hwf, hw, hkM, hXout, -⟩ := hW e he'
    refine hXout v (fun p hp => ?_) hv2
    have hpJ : p.1 ≤ J := (mem_blockF.1 hp).1
    exact hv p.1 (by omega) p.2
  refine contr_of_near_high_wide X x₀R P J M₂ hqq he hF hX ?_ ?_ hω
  · intro p hp hj hμ e he'
    rcases lt_trichotomy p.2 0 with hneg | hzero | hpos
    · have hq : ¬ Even (p.1, -p.2).2 := by simpa using hp
      have hpos' : 0 < (p.1, -p.2).2 := by simpa using hneg
      have h1 := hnearPos (p.1, -p.2) hq hj hpos' (by simpa using hμ) e he'
      have h2 := norm_colV_neg X x₀R (hrefX e he') (hrefx e he') (hd e he') (p.1, -p.2) p
        (by simp) hq hp
      rw [← h2] at h1
      simpa using h1
    · exact absurd (by rw [hzero]; exact ⟨0, by simp⟩) hp
    · exact hnearPos p hp hj hpos hμ e he'
  · intro p hp hj hμ e he'
    have h1 : M₂ + 2 ≤ p.2.natAbs := by
      have h2 : Odd p.2.natAbs := Int.natAbs_odd.2 (by simpa using hp)
      obtain ⟨a, ha⟩ := hM₂
      obtain ⟨b, hb⟩ := h2
      omega
    exact wide_of_WideAt (hW e he') p hp hj h1

end DSS.NKWideContr
