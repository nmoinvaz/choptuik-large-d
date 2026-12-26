import DSS.NKWideTau5
import DSS.NKContrNumbers

/-!
# `τ`: the real column and the column of `F̃` differ by `XA τG` (proof/A_all.md §7 "τ"; nk_box.py:102-111; row 83; #1329)

`tau_col`: the hypothesis `hτ` of `unit_col_bound` / `column_bound_prog_real` for a Y-column `v` (any odd `v` with no `ω` part,
in the block or not), at a real `e = c + h x`: `‖colV − fcol‖ ≤ XA · τG`, with `τG = tauGfull` the chain of `NKWideTau5`.

Named hypotheses (identifications of the program's objects): `hXhX` (the extended `X̂(x)` extends the real `X e`), `hXA` (`‖X̂(x) (A f, 0)‖ ≤ XA ‖f‖`: the program's `XA`), `hx₀` (the complex center is the real center at
real `e`: `chebPolyC_real`), `hEball` (the real field lies in the ball of the contraction `CNums`).
The Y-columns only; the column of `ω` (`h₂ ≠ 0`) is not covered.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTau6

open DSS.NKAlgebra DSS.NKConcrete DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKWideTau5 DSS.NKComplexE DSS.NKComplexCol DSS.NKColumnBound DSS.NKContrNumbers Metric Set

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem tau_col {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ qC R' : ℝ} (hCN : CNums N₀ U x₀ E₁ ε₁ qC R')
    {P : Set ℝ} {c h x : ℝ} (hhe : 0 ≤ c + h * x ∧ c + h * x < 1) (heU : ((c + h * x : ℝ) : ℂ) ∈ U)
    (X : ℝ → EOdd ρ →L[ℂ] EOdd ρ) (x₀R : ℝ → EOdd ρ) {E₀ : S ρ} {ε : ℝ} {q : NNReal}
    (hF : FieldContrE P (c + h * x) (thetaX ρ (x₀R (c + h * x) : XP ρ)) E₀ ε q)
    {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0) (hxθ : thetaX ρ (x₀R (c + h * x) : XP ρ) = (Y, (ω : ℂ)))
    (hx₀ : x₀ ((c + h * x : ℝ) : ℂ) = (Y, (ω : ℂ))) (hEball : E₀ ∈ closedBall E₁ ε₁)
    (v : EOdd ρ) (hv2 : (thetaX ρ (v : XP ρ)).2 = 0)
    {Xh : ℂ → XP ρ →L[ℂ] XP ρ}
    (hXhX : ∀ w : EOdd ρ, Xh (x : ℂ) (w : XP ρ) = ((X (c + h * x) w : EOdd ρ) : XP ρ)) {XA : ℝ} (hXA0 : 0 ≤ XA)
    (hXA : ∀ f : S ρ, ‖Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 (c + h * x) (ω : ℂ) f, 0))‖ ≤ XA * ‖f‖)
    {qt : ℝ} (hqt : qt < 1) (hqC : qC = qt)
    {x' : ℝ} (hx' : 1 < x') {Px Ex Cx K D nY nc nW nZ nG nE nZ1 : ℝ}
    (hP : Bd (uW (ρ * x') 0) Px (Pof ρ (c + h * x) (ω : ℂ) Y E₀)) (hEx : Bd (uW (ρ * x') 0) Ex E₀)
    (hk : ‖(thetaX ρ (v : XP ρ)).1‖ ≤ K) (hdn : ∀ dE : S ρ × ℂ →L[ℂ] S ρ,
      HasFDerivAt (fun y : S ρ × ℂ => Efix ρ (c + h * x) y.2 y.1) dE (thetaX ρ (x₀R (c + h * x) : XP ρ)) →
      (∀ k', dE k' - fderiv ℂ (PhiJ ρ (c + h * x)) (E₀, thetaX ρ (x₀R (c + h * x) : XP ρ)) (dE k', 0) =
        fderiv ℂ (PhiJ ρ (c + h * x)) (E₀, thetaX ρ (x₀R (c + h * x) : XP ρ)) (0, k')) →
      ‖dE (thetaX ρ (v : XP ρ))‖ ≤ D ∧ Bd (uW (ρ * x') 0) Cx
        (Sof (c + h * x) (ω : ℂ) Y E₀ (dE (thetaX ρ (v : XP ρ))) (thetaX ρ (v : XP ρ)).1))
    (hY : ‖Y‖ ≤ nY) (hcn : ‖cOf ρ E₀‖ ≤ nc) (hW : ‖Wof ρ Y E₀‖ ≤ nW) (hZ : ‖Zof ρ (ω : ℂ) Y E₀‖ ≤ nZ)
    (hG : ‖Gof ρ (ω : ℂ) Y E₀‖ ≤ nG) (hEn : ‖E₀‖ ≤ nE) (hZ1 : ‖Z1of (c + h * x) (ω : ℂ) Y E₀‖ ≤ nZ1) :
    ‖((colV X x₀R (c + h * x) v : EOdd ρ) : XP ρ) -
        fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ (v : XP ρ)) (x : ℂ)‖ ≤
      XA * tauGfull ρ (c + h * x) (e1 (c + h * x)) x' qt Px Ex Cx K D nY nc nW nZ nG nE nZ1 N₀ := by
  set e := c + h * x with he
  have hρ : 0 < ρ := Fact.out
  set kθ := thetaX ρ (v : XP ρ) with hkθ
  -- the real column
  have hFc := hF.toFieldContr
  obtain ⟨Lr, dE, hLr, hdE, hLeq, hLf⟩ := hasFDerivAt_Fmap hFc
  have hxω : (thetaX ρ (x₀R e : XP ρ)).2 = (ω : ℂ) := by rw [hxθ]
  have hEfix : Efix ρ e (thetaX ρ (x₀R e : XP ρ)).2 (thetaX ρ (x₀R e : XP ρ)).1 = E₀ := Efix_at hFc
  -- the tilde side
  have heU' : (e : ℂ) ∈ U := heU
  obtain ⟨L, hL, hdt, hLq, hcolT⟩ := tilde_d hCN heU' hω hx₀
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
  have hEfix' : E₀ = Phi ρ e (ω : ℂ) Y E₀ := by
    have := hFc.fix; rw [hxθ] at this; simpa using this
  -- the real derivative
  have hk2 : kθ.2 = 0 := hv2
  have hd_eq : dE kθ = Hop ρ 0 e (Sof e (ω : ℂ) Y E₀ (dE kθ) kθ.1) := by
    have := real_d_eq hFc hLeq hk2
    rw [hxθ] at this; simpa using this
  have hLk : L kθ = L (kθ.1, 0) := by
    congr 1; exact Prod.ext rfl hk2
  have hdt' := hdt kθ.1
  obtain ⟨hDn, hSx⟩ := hdn dE hdE hLeq
  have htau := tau_G (e := e) ⟨hhe.1, hhe.2⟩ (N₀ := N₀) hω (Y := Y) (E := E₀) (Et := Et) (d := dE kθ) (dt := L (kθ.1, 0)) (k := kθ.1)
    hEfix' hEtfix hqt hlip hd_eq hdt' (by
      intro g; have := hLq g; simpa [hqC] using this) hx' hP hEx
    hSx hk hDn hY hcn hW hZ hG hEn hZ1
  -- the difference of the columns
  have hee : ((c : ℂ) + h * (x : ℂ)) = (e : ℂ) := by rw [he]; push_cast; ring
  have hfc : colT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) kθ = (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y Et kθ.1 (L (kθ.1, 0))),
      Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1) := by
    rw [hcolT kθ, dFgen_eq e (x₀ (e : ℂ)) Et L kθ hk2, hx₀, hLk]
  have hdF : ((dFodd (fun e => parityPres e) e (x₀R e) v : EOdd ρ) : XP ρ) = (thetaX ρ).symm
      (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y E₀ kθ.1 (dE kθ)),
        Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1) := by
    rw [coe_dFodd (fun e => parityPres e) hLr v, hLf kθ, dFgen_eq e (thetaX ρ (x₀R e : XP ρ)) E₀ dE kθ hk2, hxθ]
  have hcolV : ((colV X x₀R e v : EOdd ρ) : XP ρ) = (v : XP ρ) - Xh (x : ℂ) ((thetaX ρ).symm
      (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y E₀ kθ.1 (dE kθ)),
        Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1)) := by
    have h1 : colV X x₀R e v = v - X e (dFodd (fun e => parityPres e) e (x₀R e) v) := rfl
    rw [h1]
    have : ((v - X e (dFodd (fun e => parityPres e) e (x₀R e) v) : EOdd ρ) : XP ρ) =
        (v : XP ρ) - ((X e (dFodd (fun e => parityPres e) e (x₀R e) v) : EOdd ρ) : XP ρ) := rfl
    rw [this, ← hXhX, hdF]
  have hfcol : fcol ρ N₀ E₁ ε₁ Xh c h x₀ kθ (x : ℂ) = (v : XP ρ) - Xh (x : ℂ) ((thetaX ρ).symm
      (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y Et kθ.1 (L (kθ.1, 0))),
        Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1)) := by
    unfold fcol
    rw [hee, hfc, hkθ]
    simp
  rw [hcolV, hfcol]
  have hdiff : (v : XP ρ) - Xh (x : ℂ) ((thetaX ρ).symm
      (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y E₀ kθ.1 (dE kθ)),
        Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1)) -
      ((v : XP ρ) - Xh (x : ℂ) ((thetaX ρ).symm
      (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y Et kθ.1 (L (kθ.1, 0))),
        Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1))) =
      -(Xh (x : ℂ) ((thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y Et kθ.1 (L (kθ.1, 0)) -
        deltaG (ω : ℂ) Y E₀ kθ.1 (dE kθ)), 0))) := by
    rw [sub_sub_sub_cancel_left, ← map_sub, ← map_neg, ← map_sub]
    congr 1
    have : (thetaX ρ).symm (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y Et kθ.1 (L (kθ.1, 0))),
        Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1) -
        (thetaX ρ).symm (kθ.1 - Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y E₀ kθ.1 (dE kθ)),
        Alg.coef ((0 : ℕ), (1 : ℤ)) kθ.1 + Alg.coef ((0 : ℕ), (-1 : ℤ)) kθ.1) =
        -(thetaX ρ).symm (Aop ρ 0 e (ω : ℂ) (deltaG (ω : ℂ) Y Et kθ.1 (L (kθ.1, 0)) - deltaG (ω : ℂ) Y E₀ kθ.1 (dE kθ)), 0) := by
      rw [← map_sub, ← map_neg]; congr 1; rw [map_sub]; ext <;> simp
    exact this
  rw [hdiff, norm_neg]
  refine (hXA _).trans (mul_le_mul_of_nonneg_left ?_ hXA0)
  exact htau

end DSS.NKWideTau6
