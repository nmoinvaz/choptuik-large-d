import DSS.NKWideTau3

/-!
# `τ`: the equations of the field's derivative for `H` and for `H̃` at a real `e` (proof/A_all.md §6, §7; row 83; #1329)

`Qof e ω Y E` is the argument of `H` in `Φ = H Q`. Its derivative in `E` along `g` is `Z₁ B(W·½∫g) + R₁ g` (`hasDerivAt_Q_E`) and in
`Y` along `k` is `Y₁ k + Z₁ B(c k)` (`hasDerivAt_Q_Y`), whatever `H` follows: so the derivative of `Φ` and that of `Φ̃` (`H̃` for `H`)
have the same form (`PhiE_E_apply`, `PhiE_Y_apply` for the complex `Φ̃` at a real `e`).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideTau4

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKComplexE DSS.NKComplexCol Filter Topology

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem hasDerivAt_Q_E (e : ℝ) (ω : ℂ) (Y E g : S ρ) :
    HasDerivAt (fun t : ℂ => Qof e ω Y (E + t • g)) (Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1of e ω Y E * g) 0 := by
  set Id : S ρ := Id' g with hId
  have hc := hasDerivAt_cOf E g
  have hW : HasDerivAt (fun t : ℂ => Wof ρ Y (E + t • g)) (cOf ρ E * Id * Y) 0 :=
    HasDerivAt.congr_deriv (hc.mul_const Y) rfl
  have hZ : HasDerivAt (fun t : ℂ => Zof ρ ω Y (E + t • g)) (Bop ρ 0 ω (cOf ρ E * Id * Y)) 0 :=
    (Bop ρ 0 ω).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hW
  have hZZ := hZ.mul hZ
  simp only [zero_smul, add_zero] at hZZ
  have hE : HasDerivAt (fun t : ℂ => E + t • g) g 0 := by
    simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
  have hP : HasDerivAt (fun t : ℂ => Pof ρ e ω Y (E + t • g))
      ((e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) 0 := by
    have h1 := ((hZZ.const_mul (uEl ρ)).const_smul (e : ℂ)).const_add (Y * Y) |>.const_smul (1 / 2 : ℂ)
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) (by
      simp only [Algebra.smul_def]
      simp only [Zof, Wof] at *
      linear_combination ((algebraMap ℂ (S ρ)) (e : ℂ) * (uEl ρ * (Bop ρ 0 ω (cOf ρ E * Y) * Bop ρ 0 ω (cOf ρ E * Id * Y)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [Pof, Pi.smul_apply, Pi.mul_apply]
  have hQ := hP.add ((((hE.mul (hP.sub hE))).const_mul (uEl ρ)).const_smul (e1 e : ℂ))
  simp only [Pi.sub_apply, zero_smul, add_zero] at hQ
  refine hQ.congr_deriv ?_
  unfold Z1of R1of
  have hWe : Wof ρ Y E * Id = cOf ρ E * Id * Y := by unfold Wof; ring
  rw [hWe]
  simp only [Algebra.smul_def, map_ofNat]
  ring

theorem hasDerivAt_Q_Y (e : ℝ) (ω : ℂ) (Y k E : S ρ) :
    HasDerivAt (fun t : ℂ => Qof e ω (Y + t • k) E) (Y1of e Y E * k + Z1of e ω Y E * Bop ρ 0 ω (cOf ρ E * k)) 0 := by
  have hZ : ∀ t : ℂ, Zof ρ ω (Y + t • k) E = Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k) := by
    intro t; unfold Zof Wof; rw [mul_add, map_add, mul_smul_comm, map_smul]
  have hY : HasDerivAt (fun t : ℂ => Y + t • k) k 0 := by
    simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
  have hZd : HasDerivAt (fun t : ℂ => Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k)) (Bop ρ 0 ω (cOf ρ E * k)) 0 := by
    simpa using HasDerivAt.const_add (Zof ρ ω Y E) (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) (Bop ρ 0 ω (cOf ρ E * k)))
  have hYY := hY.mul hY
  have hZZ := hZd.mul hZd
  have hP : HasDerivAt (fun t : ℂ => Pof ρ e ω (Y + t • k) E)
      (Y * k + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) 0 := by
    have h1 := ((hYY.add ((hZZ.const_mul (uEl ρ)).const_smul (e : ℂ))).const_smul (1 / 2 : ℂ))
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := Y * k + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) (by
      simp only [zero_smul, add_zero]
      simp only [Algebra.smul_def]
      linear_combination (Y * k + algebraMap ℂ (S ρ) (e : ℂ) * (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [Pof, hZ, Pi.smul_apply, Pi.add_apply, Pi.mul_apply]
  have hQ : HasDerivAt (fun t : ℂ => Pof ρ e ω (Y + t • k) E + (e1 e : ℂ) • (uEl ρ * (E * (Pof ρ e ω (Y + t • k) E - E))))
      ((1 + (e1 e : ℂ) • (uEl ρ * E)) * (Y * k + (e : ℂ) • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k))))) 0 := by
    have h1 := hP.add (((hP.sub_const E).const_mul E |>.const_mul (uEl ρ)).const_smul (e1 e : ℂ))
    refine h1.congr_deriv ?_
    simp only [Algebra.smul_def]; ring
  refine hQ.congr_deriv ?_
  unfold Y1of Z1of
  simp only [Algebra.smul_def]; ring

/-- **The derivative of `Φ̃` at a real `e`, in `E`**: `∂_EΦ̃ g = H̃(Z₁ B(W ½∫g) + R₁ g)`. -/
theorem PhiE_E_apply {N₀ : ℕ} {e : ℝ} {ω : ℝ} {Y E : S ρ}
    (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ)))) (g : S ρ) :
    fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (g, 0) =
      HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) (Wof ρ Y E * Id' g) + R1of e (ω : ℂ) Y E * g) := by
  have hd : HasDerivAt (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E + t • g, (Y, (ω : ℂ))))
      (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (g, 0)) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E + t • g, (Y, (ω : ℂ))) : S ρ × (S ρ × ℂ))) (g, 0) 0 := by
      refine HasDerivAt.prodMk ?_ (hasDerivAt_const _ _)
      simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
    have h2 : HasFDerivAt (PhiE ρ N₀ (e : ℂ)) (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))))
        ((fun t : ℂ => ((E + t • g, (Y, (ω : ℂ))) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E + t • g, (Y, (ω : ℂ)))) =
      fun t : ℂ => HopT ρ N₀ (e : ℂ) (Qof e (ω : ℂ) Y (E + t • g)) := by
    funext t; exact PhiT_real_eq N₀ _ _ _
  rw [he] at hd
  exact hd.unique ((HopT ρ N₀ (e : ℂ)).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Q_E e (ω : ℂ) Y E g))

/-- **The derivative of `Φ̃` at a real `e`, in `Y`**: `∂_YΦ̃ k = H̃(Y₁ k + Z₁ B(c k))`. -/
theorem PhiE_Y_apply {N₀ : ℕ} {e : ℝ} {ω : ℝ} {Y E : S ρ}
    (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ)))) (k : S ρ) :
    fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (0, (k, 0)) =
      HopT ρ N₀ (e : ℂ) (Y1of e Y E * k + Z1of e (ω : ℂ) Y E * Bop ρ 0 (ω : ℂ) (cOf ρ E * k)) := by
  have hd : HasDerivAt (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E, (Y + t • k, (ω : ℂ))))
      (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))) (0, (k, 0))) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E, (Y + t • k, (ω : ℂ))) : S ρ × (S ρ × ℂ))) (0, (k, 0)) 0 := by
      refine HasDerivAt.prodMk (hasDerivAt_const _ _) (HasDerivAt.prodMk ?_ (hasDerivAt_const _ _))
      simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
    have h2 : HasFDerivAt (PhiE ρ N₀ (e : ℂ)) (fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (E, (Y, (ω : ℂ))))
        ((fun t : ℂ => ((E, (Y + t • k, (ω : ℂ))) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiE ρ N₀ (e : ℂ) (E, (Y + t • k, (ω : ℂ)))) =
      fun t : ℂ => HopT ρ N₀ (e : ℂ) (Qof e (ω : ℂ) (Y + t • k) E) := by
    funext t; exact PhiT_real_eq N₀ _ _ _
  rw [he] at hd
  exact hd.unique ((HopT ρ N₀ (e : ℂ)).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Q_Y e (ω : ℂ) Y k E))

theorem Sof_eq_add {H : S ρ →L[ℂ] S ρ} (e : ℝ) (ω : ℂ) (Y E d k : S ρ) :
    H (Z1of e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' d) + R1of e ω Y E * d) +
      H (Y1of e Y E * k + Z1of e ω Y E * Bop ρ 0 ω (cOf ρ E * k)) = H (Sof e ω Y E d k) := by
  rw [← map_add]
  congr 1
  unfold Sof
  have : Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k) = Bop ρ 0 ω (Wof ρ Y E * Id' d) + Bop ρ 0 ω (cOf ρ E * k) := map_add _ _ _
  rw [this]; ring

/-- **The equation of the derivative of the real field**: `d = H(S(E; d))`. -/
theorem real_d_eq {e : ℝ} {x₀ : S ρ × ℂ} {E₀ : S ρ} {ε : ℝ} {q : NNReal} (h : FieldContr e x₀ E₀ ε q) {dE : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k, dE k - fderiv ℂ (PhiJ ρ e) (E₀, x₀) (dE k, 0) = fderiv ℂ (PhiJ ρ e) (E₀, x₀) (0, k)) {k : S ρ × ℂ}
    (hk2 : k.2 = 0) : dE k = Hop ρ 0 e (Sof e x₀.2 x₀.1 E₀ (dE k) k.1) := by
  have h1 := hLeq k
  rw [D_E_apply h, D_zero_k h hk2] at h1
  have h2 : dE k = dPhiE e x₀.2 x₀.1 E₀ (dE k) + dPhiY e x₀.2 x₀.1 k.1 E₀ := by rw [← h1]; abel
  have e1 : dPhiE e x₀.2 x₀.1 E₀ (dE k) = Hop ρ 0 e (Z1of e x₀.2 x₀.1 E₀ * Bop ρ 0 x₀.2 (Wof ρ x₀.1 E₀ * Id' (dE k)) +
      R1of e x₀.2 x₀.1 E₀ * dE k) := rfl
  have e2 : dPhiY e x₀.2 x₀.1 k.1 E₀ = Hop ρ 0 e (Y1of e x₀.1 E₀ * k.1 + Z1of e x₀.2 x₀.1 E₀ * Bop ρ 0 x₀.2 (cOf ρ E₀ * k.1)) := by
    unfold dPhiY Y1of Z1of
    congr 1
    simp only [Algebra.smul_def]; ring
  calc dE k = dPhiE e x₀.2 x₀.1 E₀ (dE k) + dPhiY e x₀.2 x₀.1 k.1 E₀ := h2
    _ = _ := by rw [e1, e2]
    _ = _ := Sof_eq_add (H := Hop ρ 0 e) e x₀.2 x₀.1 E₀ (dE k) k.1

section Tilde

variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

theorem differentiableAt_PhiE (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) (E : S ρ) :
    DifferentiableAt ℂ (PhiE ρ N₀ e) (E, x₀ e) := by
  have h1 : DifferentiableAt ℂ (PsiJ ρ N₀) ((E, x₀ e, e) : T3 ρ) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := ((E, x₀ e, e) : T3 ρ)) (h.good e he)).differentiableAt (by simp)
  have h2 : DifferentiableAt ℂ (fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ)) (E, x₀ e) :=
    differentiableAt_fst.prodMk (differentiableAt_snd.prodMk (differentiableAt_const e))
  have h3 : PhiE ρ N₀ e = PsiJ ρ N₀ ∘ fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ) := rfl
  rw [h3]
  exact DifferentiableAt.comp (g := PsiJ ρ N₀) (E, x₀ e) h1 h2

/-- **The derivative of the field of `F̃` at a real `e`**: `d̃ = L(k, 0)` solves `d̃ = H̃(S(Ẽ; d̃))`, and the linear part of that
equation has norm at most `q` (`CNums`). -/
theorem tilde_d {e : ℝ} (h : CNums N₀ U x₀ E₁ ε₁ q R') (he : (e : ℂ) ∈ U) {Y : S ρ} {ω : ℝ} (hω : ω ≠ 0)
    (hx : x₀ (e : ℂ) = (Y, (ω : ℂ))) :
    ∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (EfT ρ N₀ E₁ ε₁ (e : ℂ)) L (x₀ (e : ℂ)) ∧
      (∀ k : S ρ, L (k, 0) = HopT ρ N₀ (e : ℂ) (Sof e (ω : ℂ) Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) (L (k, 0)) k)) ∧
      (∀ g : S ρ, ‖HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) *
          Bop ρ 0 (ω : ℂ) (Wof ρ Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) * Id' g) +
          R1of e (ω : ℂ) Y (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) * g)‖ ≤ q * ‖g‖) ∧
      (∀ hd : S ρ × ℂ, colT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) hd =
        dFgen ρ e (x₀ (e : ℂ)) (EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ))) L hd) := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  refine ⟨L, hL, fun k => ?_, fun g => ?_, fun hd => ?_⟩
  · set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
    have hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (Et, (Y, (ω : ℂ))) := by
      have := differentiableAt_PhiE h he Et
      rwa [hx] at this
    have h1 := hLeq (k, 0)
    rw [hx] at h1
    rw [PhiE_E_apply hdiff, PhiE_Y_apply hdiff] at h1
    have h2 : L (k, 0) = HopT ρ N₀ (e : ℂ) (Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (Wof ρ Y Et * Id' (L (k, 0))) +
        R1of e (ω : ℂ) Y Et * L (k, 0)) + HopT ρ N₀ (e : ℂ) (Y1of e Y Et * k + Z1of e (ω : ℂ) Y Et * Bop ρ 0 (ω : ℂ) (cOf ρ Et * k)) := by
      rw [← h1]; abel
    calc L (k, 0) = _ := h2
      _ = _ := Sof_eq_add (H := HopT ρ N₀ (e : ℂ)) e (ω : ℂ) Y Et (L (k, 0)) k
  · set Et := EfT ρ N₀ E₁ ε₁ (e : ℂ) (x₀ (e : ℂ)) with hEt
    have hdiff : DifferentiableAt ℂ (PhiE ρ N₀ (e : ℂ)) (Et, (Y, (ω : ℂ))) := by
      have := differentiableAt_PhiE h he Et
      rwa [hx] at this
    have h3 := ((fderiv ℂ (PhiE ρ N₀ (e : ℂ)) (Et, x₀ (e : ℂ))).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))).le_opNorm g
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply] at h3
    rw [hx] at h3
    rw [PhiE_E_apply hdiff] at h3
    rw [hx] at hAle
    exact h3.trans (mul_le_mul_of_nonneg_right hAle (norm_nonneg _))
  · have hre : (x₀ (e : ℂ)).2.re ≠ 0 := by
      rw [hx]; simpa using hω
    obtain ⟨L', hL', hLf⟩ := hasFDerivAt_Fgen ρ e (x₀ (e : ℂ)) hre (EfT ρ N₀ E₁ ε₁ (e : ℂ)) L hL
    unfold colT
    have : (fun y : S ρ × ℂ => FgenC ρ (e : ℂ) (fun y' => EfT ρ N₀ E₁ ε₁ (e : ℂ) y') y) =
        Fgen ρ e (EfT ρ N₀ E₁ ε₁ (e : ℂ)) := by
      funext y; exact FgenC_real ρ e _ y
    rw [this, hL'.fderiv, hLf]

end Tilde

end DSS.NKWideTau4
