import DSS.NKBindCol
import DSS.NKBindContr


/-!
# `X′F` on the box (proof/A_all.md §7 "τ", "The bound B on the ellipse"; nk_box.py:111 `tF`, 125, 112 `R`; #1329, leanbind)

The same chain as for the columns, for the residual. `fres`: `s ↦ X̂(s) F̃(x₀(e); e)` at `e = c + h s`, holomorphic on the ellipse (`fres_holo`, `holo_FJ`).
`B_F`: `‖X̂ F̃‖ ≤ XO (‖Y‖ + A ‖G‖)` there, if the center satisfies `Y_{0,1} + Y_{0,−1} = 0` (the program's center does: nk_point.py `real`; it
makes the second component of `F̃` vanish). `tau_F`: the real `X′F` and `X̂ F̃` differ by `XA · dG` (`G_gap`: `‖G̃ − G‖`, the chain `δE → δc → δW → δZ → δG`).
`res_col`: `‖X′(e) F(x₀(e), e)‖ ≤ (m + τ̄ + ε̄)/c₀ + ε̄ + τ̄` on the whole box (`bound_prog_gen`: the Ehlich–Zeller step for any holomorphic `f`).
-/

set_option linter.unusedSectionVars false
set_option maxHeartbeats 800000

namespace DSS.NKBindRes

open Metric Set DSS.NKCheb DSS.NKNodes DSS.NKBoxCover DSS.NKBoxAllow DSS.NKAlgebra DSS.NKConcrete DSS.NKReal DSS.NKComplexE
  DSS.NKComplexCol DSS.NKColumnBound DSS.NKColumnProg DSS.NKWide DSS.NKWideTau2 DSS.NKWideTau5 DSS.NKWideTau DSS.NKFieldWF
  DSS.NKBindCol

variable {ρ : ℝ} [Fact (0 < ρ)] {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ} {U : Set ℂ}

theorem holo_FJ (h : CNums N₀ U x₀ E₁ ε₁ q R') :
    DifferentiableOn ℂ (fun e => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ e)) U := by
  intro e he
  have hn := h.isOpen.mem_nhds he
  have hre : (gam ρ N₀ x₀ E₁ ε₁ e).2.1.2.re ≠ 0 := (h.good e he).1
  have hcd := contDiffAt_FJ (ρ := ρ) hre
  have hg := (differentiableOn_gam h e he).differentiableAt hn
  exact ((hcd.differentiableAt (by simp)).comp e hg).differentiableWithinAt

/-- **`X̂(s) F̃` at `e = c + h s`**, the function of `s` whose bound on the ellipse and values at the nodes give `R`. -/
noncomputable def fres (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (E₁ : S ρ) (ε₁ : ℝ) (Xh : ℂ → XP ρ →L[ℂ] XP ρ) (c h : ℝ)
    (x₀ : ℂ → S ρ × ℂ) (s : ℂ) : XP ρ :=
  Xh s ((thetaX ρ).symm (FJ ρ (gam ρ N₀ x₀ E₁ ε₁ ((c : ℂ) + h * s))))

theorem fres_holo {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) :
    DifferentiableOn ℂ (fres ρ N₀ E₁ ε₁ Xh c h x₀) (Ell ϱ) := by
  intro s hs
  have hn : Ell ϱ ∈ nhds s := (isOpen_Ell hϱ).mem_nhds hs
  have he : (c : ℂ) + h * s ∈ Ue ϱ c h := mem_Ue hh hs
  have h1 : DifferentiableAt ℂ (fun e => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ e)) ((c : ℂ) + h * s) :=
    (holo_FJ hC).differentiableAt ((isOpen_Ue hϱ c h).mem_nhds he)
  have h2 : DifferentiableAt ℂ (fun s : ℂ => (c : ℂ) + h * s) s := by fun_prop
  have h3 : DifferentiableAt ℂ (fun s : ℂ => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ ((c : ℂ) + h * s))) s :=
    DifferentiableAt.comp (g := fun e => FJ ρ (gam ρ N₀ x₀ E₁ ε₁ e)) s h1 h2
  exact ((hX.differentiableAt hn).clm_apply ((thetaX ρ).symm.differentiableAt.comp s h3)).differentiableWithinAt

/-- **`B` of `X′F` on the ellipse**: `‖X̂(s) F̃‖ ≤ XO (‖Y‖ + A ‖G‖)` (nk_box.py:125, second entry). The center satisfies the constraint
`Y_{0,1} + Y_{0,−1} = 0` on the ellipse (the stored polynomial does: nk_point.py `real`), so the second component of `F̃` is zero. -/
theorem B_F {ϱ c h : ℝ} (hh : 0 < h) {Xh : ℂ → XP ρ →L[ℂ] XP ρ} {XO : ℝ} (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {Yb Gb A : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖Y‖ ≤ Yb ∧
      ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧ ‖AopC ρ e ω‖ ≤ A ∧
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0) :
    ∀ w ∈ Ell ϱ, ‖fres ρ N₀ E₁ ε₁ Xh c h x₀ w‖ ≤ XO * (Yb + A * Gb) := by
  intro w hw
  have hwU : (c : ℂ) + h * w ∈ Ue ϱ c h := mem_Ue hh hw
  obtain ⟨Y, ω, hx, hY, hG, hA, hcon⟩ := hnum _ hwU
  have hF : FJ ρ (gam ρ N₀ x₀ E₁ ε₁ ((c : ℂ) + h * w)) =
      (Y - AopC ρ ((c : ℂ) + h * w) ω (Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ ((c : ℂ) + h * w) (x₀ ((c : ℂ) + h * w)))), 0) := by
    simp only [FJ, gam, FgenC, hx, hcon]
  unfold fres
  rw [hF]
  have hn : ‖(thetaX ρ).symm (Y - AopC ρ ((c : ℂ) + h * w) ω (Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ ((c : ℂ) + h * w) (x₀ ((c : ℂ) + h * w)))), 0)‖ ≤
      Yb + A * Gb := by
    rw [norm_XP]
    simp only [ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero]
    refine (norm_sub_le _ _).trans (add_le_add hY ?_)
    exact ((AopC ρ _ ω).le_opNorm _).trans (mul_le_mul hA hG (norm_nonneg _) (by linarith [(norm_nonneg _).trans hA]))
  exact ((Xh w).le_opNorm _).trans (mul_le_mul (hXO w hw) hn (norm_nonneg _) hXO0)

/-- The program's `dG` of the field itself (nk_box.py:110 `dG`, second order kept): `‖G̃ − G‖ ≤ dGF`. -/
noncomputable def dGF (ρ x' t qt Px Ex nY nc nZ : ℝ) (N₀ : ℕ) : ℝ :=
  dGnum (dcnum ρ nc (dEnum ρ x' t qt Px Ex N₀)) nZ (dcnum ρ nc (dEnum ρ x' t qt Px Ex N₀) * nY / ρ) nc

theorem G_gap {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y E Et : S ρ} (hE : E = Phi ρ e (ω : ℂ) Y E)
    (hEt : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et) {qt : ℝ} (hqt : qt < 1)
    (hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E - Et‖) {x' : ℝ} (hx' : 1 < x')
    {Px Ex : ℝ} (hP : Bd (uW (ρ * x') 0) Px (Pof ρ e (ω : ℂ) Y E)) (hEx : Bd (uW (ρ * x') 0) Ex E) {nY nc nZ : ℝ}
    (hY : ‖Y‖ ≤ nY) (hc : ‖cOf ρ E‖ ≤ nc) (hZ : ‖Zof ρ (ω : ℂ) Y E‖ ≤ nZ) :
    ‖Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E‖ ≤ dGF ρ x' (e1 e) qt Px Ex nY nc nZ N₀ := by
  have hE0 : ‖Et - E‖ ≤ dEnum ρ x' (e1 e) qt Px Ex N₀ := delta_E he hE hEt hqt hlip hx' hP hEx
  set dE := dEnum ρ x' (e1 e) qt Px Ex N₀ with hdE
  have hρ : 0 < ρ := Fact.out
  have hdE0 : 0 ≤ dE := (norm_nonneg _).trans hE0
  have hdc := c_diff E Et hE0
  have hdc' : ‖cOf ρ Et - cOf ρ E‖ ≤ dcnum ρ nc dE :=
    hdc.trans (mul_le_mul_of_nonneg_right hc (by have := Real.exp_pos (ρ / 2 * dE); positivity))
  set dc := dcnum ρ nc dE with hdc_def
  have hdW : ‖Wof ρ Y Et - Wof ρ Y E‖ ≤ dc * nY := (W_diff Y E Et hdc').trans (mul_le_mul_of_nonneg_left hY ((norm_nonneg _).trans hdc'))
  have hdZ : ‖Zof ρ (ω : ℂ) Y Et - Zof ρ (ω : ℂ) Y E‖ ≤ dc * nY / ρ := Z_diff hω Y E Et hdW
  have := G_diff (ω : ℂ) Y E Et hdc' hdZ hZ
  refine this.trans ?_
  unfold dGF dGnum
  have := mul_le_mul_of_nonneg_right hc ((norm_nonneg _).trans hdZ)
  linarith

/-- **`τ_F`**: the real `X′F` and `X̂ F̃` differ by at most `XA · dG` at real `e = c + h x` (nk_box.py:111 `tF`, without the rounding of `X′`). -/
theorem tau_F (hCN : CNums N₀ U x₀ E₁ ε₁ q R') {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1)
    (heU : ((c + h * x : ℝ) : ℂ) ∈ U) (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q' : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q')
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁) {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x') {Px Ex nY nc nZ : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    (hY : ‖Y‖ ≤ nY) (hc : ‖cOf ρ E₀‖ ≤ nc) (hZ : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ) :
    ‖((X (c + h * x) (Fodd ρ (c + h * x) (parityPres (c + h * x)) (x₀R (c + h * x))) : EOdd ρ) : XP ρ) -
        fres ρ N₀ E₁ ε₁ Xh c h x₀ (x : ℂ)‖ ≤ XA * dGF ρ x' (e1 (c + h * x)) qt Px Ex nY nc nZ N₀ := by
  set e := c + h * x with he
  have hFc := hF.toFieldContr
  have hEfix : Efix ρ e (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 = E₀ := Efix_at hFc
  have heU' : (e : ℂ) ∈ U := heU
  set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
  have hR0 : dist (x₀ (e : ℂ)) (x₀ (e : ℂ)) < R' := by simpa using hCN.R_pos
  obtain ⟨hEtball, hEtfix0⟩ := EfT_spec hCN heU' hR0
  have hEtfix : Et = PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et := by
    calc Et = PhiT ρ N₀ (e : ℂ) (x₀ (e : ℂ)).2 (x₀ (e : ℂ)).1 Et := hEtfix0
      _ = _ := by rw [hx₀]
  have hlip : ‖PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y E₀ - PhiT ρ N₀ (e : ℂ) (ω : ℂ) Y Et‖ ≤ qt * ‖E₀ - Et‖ := by
    have := (hCN.lip (e : ℂ) heU' (x₀ (e : ℂ)) hR0).dist_le_mul E₀ hEball Et hEtball
    rw [Real.coe_toNNReal q hCN.q_nonneg, hx₀] at this
    simpa [dist_eq_norm, hqC] using this
  have hEfix' : E₀ = Phi ρ e (ω : ℂ) Y E₀ := by
    have := hFc.fix; rw [hxθ] at this; simpa using this
  have hG := G_gap (N₀ := N₀) ⟨hhe.1, hhe.2⟩ hω hEfix' hEtfix hqt hlip hx' hP hEx hY hc hZ
  have hee : ((c : ℂ) + h * (x : ℂ)) = (e : ℂ) := by rw [he]; push_cast; ring
  have hF1 : ((Fodd ρ e (parityPres e) (x₀R e) : EOdd ρ) : XP ρ) = (thetaX ρ).symm (Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀),
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) := by
    show Fx ρ e (x₀R e : XP ρ) = _
    unfold Fx Fmap Fgen
    rw [hxθ] at hEfix ⊢
    simp only [hEfix]
  have hF2 : FJ ρ (gam ρ N₀ x₀ E₁ ε₁ ((c : ℂ) + h * (x : ℂ))) = (Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et),
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) := by
    have hEt' : EfT ρ N₀ E₁ ε₁ (e : ℂ) (Y, (ω : ℂ)) = Et := by rw [hEt, hx₀]
    rw [hee]
    simp only [FJ, gam, FgenC, hx₀, AopC_real, hEt']
  unfold fres
  rw [hF2, ← hXhX, hF1, ← map_sub, ← map_sub]
  have : ((Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y E₀), Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) : S ρ × ℂ) -
      (Y - Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et), Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y) =
      (Aop ρ 0 e (ω : ℂ) (Gof ρ (ω : ℂ) Y Et - Gof ρ (ω : ℂ) Y E₀), 0) := by
    rw [map_sub]; ext <;> simp
  rw [this]
  exact (hXA _).trans (mul_le_mul_of_nonneg_left hG hXA0)

theorem bound_prog_gen {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] [CompleteSpace V] {ϱ B most τ c₀ ε : ℝ} {N d : ℕ}
    (hϱ : 1 < ϱ) (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d) {f : ℂ → V} (hf : DifferentiableOn ℂ f (Ell ϱ))
    (hB : ∀ w ∈ Ell ϱ, ‖f w‖ ≤ B) (g : ℝ → V) (hτ : ∀ x : ℝ, |x| ≤ 1 → ‖g x - f (x : ℂ)‖ ≤ τ)
    (hnode : ∀ j < N, ‖g (rnode N j)‖ ≤ most) (hc0 : 0 < c₀) (hc : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * B * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ ε) {x : ℝ} (hx : |x| ≤ 1) : ‖g x‖ ≤ (most + τ + ε) / c₀ + ε + τ := by
  have h1 := box_bound_prog hN hN1 hdN hd1 (m := most + τ) hϱ hf hB (fun j hj => by
    have := hτ (rnode N j) (abs_rnode_le N j)
    have h2 := hnode j hj
    calc ‖f (rnode N j : ℂ)‖ ≤ ‖g (rnode N j)‖ + ‖g (rnode N j) - f (rnode N j : ℂ)‖ := by
          calc _ = ‖g (rnode N j) - (g (rnode N j) - f (rnode N j : ℂ))‖ := by congr 1; abel
            _ ≤ _ := norm_sub_le _ _
      _ ≤ most + τ := add_le_add h2 this) hc0 hc hε hx
  have h3 := hτ x hx
  calc ‖g x‖ ≤ ‖f (x : ℂ)‖ + ‖g x - f (x : ℂ)‖ := by
        calc _ = ‖f (x : ℂ) + (g x - f (x : ℂ))‖ := by congr 1; abel
          _ ≤ _ := norm_add_le _ _
    _ ≤ (most + τ + ε) / c₀ + ε + τ := by linarith

/-- **`X′F` on the whole box from numbers** (nk_box.py:112 `R`, 111 `tF`, 125): `‖X′(e) F(x₀(e), e)‖ ≤ (m + τ̄ + ε̄)/c₀ + ε̄ + τ̄`. -/
theorem res_col {ϱ c h : ℝ} (hϱ : 1 < ϱ) (hh : 0 < h) (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R')
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ} (hX : DifferentiableOn ℂ Xh (Ell ϱ)) {XO : ℝ} (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO)
    {Yb Gb A : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖Y‖ ≤ Yb ∧
      ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧ ‖AopC ρ e ω‖ ≤ A ∧
      Alg.coef ((0 : ℕ), (1 : ℤ)) Y + Alg.coef ((0 : ℕ), (-1 : ℤ)) Y = 0)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) (P : Set ℝ)
    (hXhX : ∀ x : ℝ, |x| ≤ 1 → ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ))
    {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ x : ℝ, |x| ≤ 1 → ∀ (Y : S ρ) (ω : ℝ), thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)) →
      ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : q = qt) {x' : ℝ} (hx' : 1 < x')
    {Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x : ℝ}
    (hflds : ∀ x : ℝ, |x| ≤ 1 → (0 ≤ c + h * x ∧ c + h * x < 1) ∧
      TauFields P x₀R x₀ E₁ ε₁ (c + h * x) x' Px Ex nY nZ nE cn Wn Gn y1 z1 r1 cx Wx Gx y1x z1x r1x)
    {τbar mbar c₀ εb : ℝ} {N d : ℕ} (hN : 1 ≤ N) (hN1 : N ≤ 1000) (hdN : d < N) (hd1 : 1 ≤ d)
    (hτj : ∀ x : ℝ, |x| ≤ 1 → XA * dGF ρ x' (e1 (c + h * x)) qt Px Ex nY cn nZ N₀ ≤ τbar)
    (hnode : ∀ j < N, ‖X (c + h * rnode N j) (Fodd ρ (c + h * rnode N j) (parityPres (c + h * rnode N j)) (x₀R (c + h * rnode N j)))‖ ≤ mbar)
    (hc0 : 0 < c₀) (hcos : c₀ + d * N * (2 : ℝ) ^ (-30 : ℤ) ≤ ezFactor N d)
    (hε : 2 * (XO * (Yb + A * Gb)) * (ϱ⁻¹) ^ d / (ϱ - 1) ≤ εb) {x : ℝ} (hx : |x| ≤ 1) :
    ‖X (c + h * x) (Fodd ρ (c + h * x) (parityPres (c + h * x)) (x₀R (c + h * x)))‖ ≤ (mbar + τbar + εb) / c₀ + εb + τbar := by
  have h1 := bound_prog_gen (V := XP ρ) (f := fres ρ N₀ E₁ ε₁ Xh c h x₀) (B := XO * (Yb + A * Gb)) (τ := τbar) hϱ hN hN1 hdN hd1
    (fres_holo hϱ hh hC hX) (B_F hh hXO hXO0 hnum)
    (fun x => ((X (c + h * x) (Fodd ρ (c + h * x) (parityPres (c + h * x)) (x₀R (c + h * x))) : EOdd ρ) : XP ρ))
    (fun y hy => ?_) (fun j hj => hnode j hj) hc0 hcos hε hx
  · exact h1
  · obtain ⟨hhe, E₀, ε, q', Y, ω, hF, hω, hxθ, hx₀, hEball, hP, hEx, hF0, hq0, hFx, hqx, hY, hZ, hEn⟩ := hflds y hy
    have heU : ((c + h * y : ℝ) : ℂ) ∈ Ue ϱ c h := by
      have := mem_Ue (c := c) hh (real_mem_Ell hϱ hy)
      simpa using this
    exact (tau_F hC hhe heU X x₀R hF hω hxθ hx₀ hEball (hXhX y hy) hXA0 (hXA y hy Y ω hxθ) hqt hqC hx' hP hEx hY
      (DSS.NKWideTauNum.norm_Bd_uW0 hF0.c rfl) hZ).trans (hτj y hy)

end DSS.NKBindRes
