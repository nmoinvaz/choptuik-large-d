import DSS.NKWideTau4
import DSS.NKColumnProg

/-!
# `B`: the column of `F̃′` on the ellipse from the norms of the fields (proof/A_all.md §7 "The bound `B` on the ellipse"; nk_box.py:117-125; row 84; #1329)

For a complex `e` and `ω`, `Qc e ω Y E` is the argument of `H̃` in `Φ̃`; its derivatives in `E` and in `Y` are the complex
versions of `NKWideTau4.hasDerivAt_Q_E`, `hasDerivAt_Q_Y` (`Z₁ B(W ½∫g) + R₁ g`, `Y₁ k + Z₁ B(c k)`), so the derivative `d̃ = L(k, 0)` of the
field solves `d̃ = H̃(S(Ẽ; d̃))` and `‖d̃‖ ≤ ‖b‖/(1 − q)` (`tilde_d_c`), and the column of `F̃′` is `(k − A_e δG̃, …)` (`colT_c`): its norm is
at most `K (2 + A op)` (`colT_bound`), the note's `|F′| ≤ 2 + (1+|e′|) k Op′`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKWideB

open DSS.NKAlgebra DSS.NKHigh DSS.NKWide DSS.NKWideColumn DSS.NKWideBound DSS.NKWideDelta DSS.NKWideTau DSS.NKWideTau2
  DSS.NKWideTau3 DSS.NKWideTau4 DSS.NKComplexE DSS.NKComplexCol Filter Topology Metric Set

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- `Z₁ = (1 + t u E)(e u Z)`, `t = e/(1−e)`, for a complex `e`. -/
noncomputable def Z1c (e ω : ℂ) (Y E : S ρ) : S ρ := (1 + (e / (1 - e)) • (uEl ρ * E)) * (e • (uEl ρ * Zof ρ ω Y E))

/-- `Y₁ = (1 + t u E) Y`. -/
noncomputable def Y1c (e : ℂ) (Y E : S ρ) : S ρ := (1 + (e / (1 - e)) • (uEl ρ * E)) * Y

/-- `R₁ = t u (P − 2E)`. -/
noncomputable def R1c (e ω : ℂ) (Y E : S ρ) : S ρ := (e / (1 - e)) • (uEl ρ * (PofC ρ e ω Y E - (2 : ℂ) • E))

/-- The argument of `H̃` in `Φ̃`. -/
noncomputable def Qc (e ω : ℂ) (Y E : S ρ) : S ρ := PofC ρ e ω Y E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e ω Y E - E)))

theorem PhiT_eq_Qc (N₀ : ℕ) (e ω : ℂ) (Y E : S ρ) : PhiT ρ N₀ e ω Y E = HopT ρ N₀ e (Qc e ω Y E) := rfl

theorem hasDerivAt_Qc_E (e ω : ℂ) (Y E g : S ρ) :
    HasDerivAt (fun t : ℂ => Qc e ω Y (E + t • g)) (Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1c e ω Y E * g) 0 := by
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
  have hP : HasDerivAt (fun t : ℂ => PofC ρ e ω Y (E + t • g))
      (e • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) 0 := by
    have h1 := ((hZZ.const_mul (uEl ρ)).const_smul e).const_add (Y * Y) |>.const_smul (1 / 2 : ℂ)
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := e • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * Id * Y)))) (by
      simp only [Algebra.smul_def]
      simp only [Zof, Wof] at *
      linear_combination ((algebraMap ℂ (S ρ)) e * (uEl ρ * (Bop ρ 0 ω (cOf ρ E * Y) * Bop ρ 0 ω (cOf ρ E * Id * Y)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [PofC, Pi.smul_apply, Pi.mul_apply]
  have hQ := hP.add ((((hE.mul (hP.sub hE))).const_mul (uEl ρ)).const_smul (e / (1 - e)))
  simp only [Pi.sub_apply, zero_smul, add_zero] at hQ
  refine hQ.congr_deriv ?_
  unfold Z1c R1c
  have hWe : Wof ρ Y E * Id = cOf ρ E * Id * Y := by unfold Wof; ring
  rw [hWe]
  simp only [Algebra.smul_def, map_ofNat]
  ring

theorem hasDerivAt_Qc_Y (e ω : ℂ) (Y k E : S ρ) :
    HasDerivAt (fun t : ℂ => Qc e ω (Y + t • k) E) (Y1c e Y E * k + Z1c e ω Y E * Bop ρ 0 ω (cOf ρ E * k)) 0 := by
  have hZ : ∀ t : ℂ, Zof ρ ω (Y + t • k) E = Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k) := by
    intro t; unfold Zof Wof; rw [mul_add, map_add, mul_smul_comm, map_smul]
  have hY : HasDerivAt (fun t : ℂ => Y + t • k) k 0 := by
    simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
  have hZd : HasDerivAt (fun t : ℂ => Zof ρ ω Y E + t • Bop ρ 0 ω (cOf ρ E * k)) (Bop ρ 0 ω (cOf ρ E * k)) 0 := by
    simpa using HasDerivAt.const_add (Zof ρ ω Y E) (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) (Bop ρ 0 ω (cOf ρ E * k)))
  have hYY := hY.mul hY
  have hZZ := hZd.mul hZd
  have hP : HasDerivAt (fun t : ℂ => PofC ρ e ω (Y + t • k) E)
      (Y * k + e • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) 0 := by
    have h1 := ((hYY.add ((hZZ.const_mul (uEl ρ)).const_smul e)).const_smul (1 / 2 : ℂ))
    have h2 : (algebraMap ℂ (S ρ) (1 / 2 : ℂ)) * 2 = 1 := by
      rw [← map_ofNat (algebraMap ℂ (S ρ)), ← map_mul]; norm_num
    have h3 := h1.congr_deriv (g' := Y * k + e • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) (by
      simp only [zero_smul, add_zero]
      simp only [Algebra.smul_def]
      linear_combination (Y * k + algebraMap ℂ (S ρ) e * (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k)))) * h2)
    refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
    simp only [PofC, hZ, Pi.smul_apply, Pi.add_apply, Pi.mul_apply]
  have hQ : HasDerivAt (fun t : ℂ => PofC ρ e ω (Y + t • k) E + (e / (1 - e)) • (uEl ρ * (E * (PofC ρ e ω (Y + t • k) E - E))))
      ((1 + (e / (1 - e)) • (uEl ρ * E)) * (Y * k + e • (uEl ρ * (Zof ρ ω Y E * Bop ρ 0 ω (cOf ρ E * k))))) 0 := by
    have h1 := hP.add (((hP.sub_const E).const_mul E |>.const_mul (uEl ρ)).const_smul (e / (1 - e)))
    refine h1.congr_deriv ?_
    simp only [Algebra.smul_def]; ring
  refine hQ.congr_deriv ?_
  unfold Y1c Z1c
  simp only [Algebra.smul_def]; ring

theorem PhiE_E_applyC {N₀ : ℕ} {e ω : ℂ} {Y E : S ρ} (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ e) (E, (Y, ω))) (g : S ρ) :
    fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)) (g, 0) =
      HopT ρ N₀ e (Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' g) + R1c e ω Y E * g) := by
  have hd : HasDerivAt (fun t : ℂ => PhiE ρ N₀ e (E + t • g, (Y, ω))) (fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)) (g, 0)) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E + t • g, (Y, ω)) : S ρ × (S ρ × ℂ))) (g, 0) 0 := by
      refine HasDerivAt.prodMk ?_ (hasDerivAt_const _ _)
      simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) g)
    have h2 : HasFDerivAt (PhiE ρ N₀ e) (fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)))
        ((fun t : ℂ => ((E + t • g, (Y, ω)) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiE ρ N₀ e (E + t • g, (Y, ω))) = fun t : ℂ => HopT ρ N₀ e (Qc e ω Y (E + t • g)) := rfl
  rw [he] at hd
  exact hd.unique ((HopT ρ N₀ e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Qc_E e ω Y E g))

theorem PhiE_Y_applyC {N₀ : ℕ} {e ω : ℂ} {Y E : S ρ} (hdiff : DifferentiableAt ℂ (PhiE ρ N₀ e) (E, (Y, ω))) (k : S ρ) :
    fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)) (0, (k, 0)) =
      HopT ρ N₀ e (Y1c e Y E * k + Z1c e ω Y E * Bop ρ 0 ω (cOf ρ E * k)) := by
  have hd : HasDerivAt (fun t : ℂ => PhiE ρ N₀ e (E, (Y + t • k, ω))) (fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)) (0, (k, 0))) 0 := by
    have h1 : HasDerivAt (fun t : ℂ => ((E, (Y + t • k, ω)) : S ρ × (S ρ × ℂ))) (0, (k, 0)) 0 := by
      refine HasDerivAt.prodMk (hasDerivAt_const _ _) (HasDerivAt.prodMk ?_ (hasDerivAt_const _ _))
      simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
    have h2 : HasFDerivAt (PhiE ρ N₀ e) (fderiv ℂ (PhiE ρ N₀ e) (E, (Y, ω)))
        ((fun t : ℂ => ((E, (Y + t • k, ω)) : S ρ × (S ρ × ℂ))) 0) := by simpa using hdiff.hasFDerivAt
    exact h2.comp_hasDerivAt (0 : ℂ) h1
  have he : (fun t : ℂ => PhiE ρ N₀ e (E, (Y + t • k, ω))) = fun t : ℂ => HopT ρ N₀ e (Qc e ω (Y + t • k) E) := rfl
  rw [he] at hd
  exact hd.unique ((HopT ρ N₀ e).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Qc_Y e ω Y k E))

/-- `S(E; d) = Y₁ k + Z₁ B(W ½∫d + c k) + R₁ d`, for a complex `e`. -/
noncomputable def Sc (e ω : ℂ) (Y E d k : S ρ) : S ρ :=
  Y1c e Y E * k + Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k) + R1c e ω Y E * d

theorem Sc_eq_add {H : S ρ →L[ℂ] S ρ} (e ω : ℂ) (Y E d k : S ρ) :
    H (Z1c e ω Y E * Bop ρ 0 ω (Wof ρ Y E * Id' d) + R1c e ω Y E * d) +
      H (Y1c e Y E * k + Z1c e ω Y E * Bop ρ 0 ω (cOf ρ E * k)) = H (Sc e ω Y E d k) := by
  rw [← map_add]
  congr 1
  unfold Sc
  have : Bop ρ 0 ω (Wof ρ Y E * Id' d + cOf ρ E * k) = Bop ρ 0 ω (Wof ρ Y E * Id' d) + Bop ρ 0 ω (cOf ρ E * k) := map_add _ _ _
  rw [this]; ring

/-- **`d/dt G(Y + t k, E + t a) = δG`**. -/
theorem hasDerivAt_Gof (ω : ℂ) (Y k E a : S ρ) :
    HasDerivAt (fun t : ℂ => Gof ρ ω (Y + t • k) (E + t • a)) (deltaG ω Y E k a) 0 := by
  have hc := hasDerivAt_cOf E a
  have hY : HasDerivAt (fun t : ℂ => Y + t • k) k 0 := by
    simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
  have hW := hc.mul hY
  simp only [zero_smul, add_zero] at hW
  have hZ : HasDerivAt (fun t : ℂ => Zof ρ ω (Y + t • k) (E + t • a)) (Bop ρ 0 ω (cOf ρ E * ((1 / 2 : ℂ) • integ ρ 0 a) * Y + cOf ρ E * k)) 0 := by
    have := (Bop ρ 0 ω).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hW
    exact this
  have hG := hc.mul hZ
  simp only [zero_smul, add_zero] at hG
  refine hG.congr_deriv ?_
  unfold deltaG Zof Wof
  rfl

/-- **The derivative of `F̃` in `(E, Y)`** at a complex `e`: for `(a, (k, 0), 0)`, `(k − A_e δG, coef(0,1) k + coef(0,−1) k)`. -/
theorem fderiv_FJ_apply {e ω : ℂ} {Y E : S ρ} (hdiff : DifferentiableAt ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ)) (k a : S ρ) :
    fderiv ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ) (a, (k, 0), 0) =
      (k - AopC ρ e ω (deltaG ω Y E k a), Alg.coef ((0 : ℕ), (1 : ℤ)) k + Alg.coef ((0 : ℕ), (-1 : ℤ)) k) := by
  have h1 : HasDerivAt (fun t : ℂ => ((E + t • a, (Y + t • k, ω), e) : T3 ρ)) (a, (k, 0), 0) 0 := by
    refine HasDerivAt.prodMk ?_ (HasDerivAt.prodMk (HasDerivAt.prodMk ?_ (hasDerivAt_const _ _)) (hasDerivAt_const _ _))
    · simpa using HasDerivAt.const_add E (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) a)
    · simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
  have h2 : HasFDerivAt (FJ ρ) (fderiv ℂ (FJ ρ) ((E, (Y, ω), e) : T3 ρ))
      ((fun t : ℂ => ((E + t • a, (Y + t • k, ω), e) : T3 ρ)) 0) := by simpa using hdiff.hasFDerivAt
  have hd := h2.comp_hasDerivAt (0 : ℂ) h1
  have hY : HasDerivAt (fun t : ℂ => Y + t • k) k 0 := by
    simpa using HasDerivAt.const_add Y (HasDerivAt.smul_const (hasDerivAt_id (0 : ℂ)) k)
  have hA : HasDerivAt (fun t : ℂ => AopC ρ e ω (Gof ρ ω (Y + t • k) (E + t • a))) (AopC ρ e ω (deltaG ω Y E k a)) 0 :=
    (AopC ρ e ω).hasFDerivAt.comp_hasDerivAt (0 : ℂ) (hasDerivAt_Gof ω Y k E a)
  have hc1 : HasDerivAt (fun t : ℂ => Alg.coef ((0 : ℕ), (1 : ℤ)) (Y + t • k)) (Alg.coef ((0 : ℕ), (1 : ℤ)) k) 0 :=
    (Alg.coef ((0 : ℕ), (1 : ℤ))).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hY
  have hc2 : HasDerivAt (fun t : ℂ => Alg.coef ((0 : ℕ), (-1 : ℤ)) (Y + t • k)) (Alg.coef ((0 : ℕ), (-1 : ℤ)) k) 0 :=
    (Alg.coef ((0 : ℕ), (-1 : ℤ))).hasFDerivAt.comp_hasDerivAt (0 : ℂ) hY
  have hF : HasDerivAt (fun t : ℂ => FJ ρ ((E + t • a, (Y + t • k, ω), e) : T3 ρ))
      (k - AopC ρ e ω (deltaG ω Y E k a), Alg.coef ((0 : ℕ), (1 : ℤ)) k + Alg.coef ((0 : ℕ), (-1 : ℤ)) k) 0 :=
    (hY.sub hA).prodMk (hc1.add hc2)
  exact hd.unique hF

section TildeC

variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

/-- **The derivative of the field of `F̃` at a complex `e`** (the equation `d̃ = H̃(S(Ẽ; d̃))`, the contraction of its linear part, the
column `(k − A_e δG̃, …)`). -/
theorem tilde_d_c (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {Y : S ρ} {ω : ℂ} (hx : x₀ e = (Y, ω)) :
    ∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (EfT ρ N₀ E₁ ε₁ e) L (x₀ e) ∧
      (∀ k : S ρ, L (k, 0) = HopT ρ N₀ e (Sc e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) (L (k, 0)) k)) ∧
      (∀ g : S ρ, ‖HopT ρ N₀ e (Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) * Bop ρ 0 ω (Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) * Id' g) +
          R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) * g)‖ ≤ q * ‖g‖) ∧
      (∀ k : S ρ, colT ρ N₀ E₁ ε₁ e (x₀ e) (k, 0) =
        (k - AopC ρ e ω (deltaG ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e)) k (L (k, 0))),
          Alg.coef ((0 : ℕ), (1 : ℤ)) k + Alg.coef ((0 : ℕ), (-1 : ℤ)) k)) := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  set Et := EfT ρ N₀ E₁ ε₁ e (x₀ e) with hEt
  have hdiff : DifferentiableAt ℂ (PhiE ρ N₀ e) (Et, (Y, ω)) := by
    have := differentiableAt_PhiE h he Et
    rwa [hx] at this
  refine ⟨L, hL, fun k => ?_, fun g => ?_, fun k => ?_⟩
  · have h1 := hLeq (k, 0)
    rw [hx] at h1
    rw [PhiE_E_applyC hdiff, PhiE_Y_applyC hdiff] at h1
    have h2 : L (k, 0) = HopT ρ N₀ e (Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' (L (k, 0))) + R1c e ω Y Et * L (k, 0)) +
        HopT ρ N₀ e (Y1c e Y Et * k + Z1c e ω Y Et * Bop ρ 0 ω (cOf ρ Et * k)) := by
      rw [← h1]; abel
    calc L (k, 0) = _ := h2
      _ = _ := Sc_eq_add (H := HopT ρ N₀ e) e ω Y Et (L (k, 0)) k
  · have h3 := ((fderiv ℂ (PhiE ρ N₀ e) (Et, x₀ e)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))).le_opNorm g
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.inl_apply] at h3
    rw [hx] at h3
    rw [PhiE_E_applyC hdiff] at h3
    rw [hx] at hAle
    exact h3.trans (mul_le_mul_of_nonneg_right hAle (norm_nonneg _))
  · rw [colT_eq h he (k, 0), ← L_eq_dT h he (k, 0) hLeq]
    have hγ : gam ρ N₀ x₀ E₁ ε₁ e = ((Et, (Y, ω), e) : T3 ρ) := Prod.ext rfl (Prod.ext hx rfl)
    rw [hγ]
    have hFd : DifferentiableAt ℂ (FJ ρ) ((Et, (Y, ω), e) : T3 ρ) := by
      have := (contDiffAt_FJ (t := ((Et, (Y, ω), e) : T3 ρ)) (by simpa [hx] using (h.good e he).1)).differentiableAt (by simp)
      exact this
    exact fderiv_FJ_apply hFd k (L (k, 0))

/-- The program's `q`, `d₀`, `op` on the ellipse (nk_box.py:121-125), `k = kB`, `g = gH`. -/
noncomputable def qEll (gH kB z1b Wb r1b : ℝ) : ℝ := gH * (kB * z1b * Wb / 2 + r1b)
noncomputable def d0Ell (ρ gH kB y1b z1b cb Wb r1b : ℝ) : ℝ := gH * (y1b + z1b * cb * kB / ρ) / (1 - qEll gH kB z1b Wb r1b)
noncomputable def opEll (ρ gH kB y1b z1b cb Wb Gb r1b : ℝ) : ℝ :=
  cb ^ 2 * kB / ρ + d0Ell ρ gH kB y1b z1b cb Wb r1b * ((cb * Wb * kB + ρ * Gb) / 2)

theorem norm_coef_pair_le (k : S ρ) :
    ‖Alg.coef ((0 : ℕ), (1 : ℤ)) k + Alg.coef ((0 : ℕ), (-1 : ℤ)) k‖ ≤ ‖k‖ := by
  refine (norm_add_le _ _).trans ?_
  have := Alg.sum_le_norm k {((0 : ℕ), (1 : ℤ)), ((0 : ℕ), (-1 : ℤ))}
  rw [Finset.sum_pair (by simp)] at this
  simpa [wt_apply] using this

/-- **The column of `F̃′` on the ellipse**: `‖(k − A_e δG̃, …)‖ ≤ K (2 + A op)`, with `d₀`, `op` from the norms of the fields. -/
theorem colT_bound (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {Y : S ρ} {ω : ℂ} (hx : x₀ e = (Y, ω))
    {cb Wb Gb y1b z1b r1b kB gH A K : ℝ} (hc : ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ cb)
    (hW : ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Wb) (hG : ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb)
    (hY1 : ‖Y1c e Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ y1b) (hZ1 : ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ z1b)
    (hR1 : ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ r1b) (hB : ‖Bop ρ 0 ω‖ ≤ kB / ρ) (hH : ‖HopT ρ N₀ e‖ ≤ gH)
    (hA : ‖AopC ρ e ω‖ ≤ A) (hq : qEll gH kB z1b Wb r1b < 1) {k : S ρ} (hk : ‖k‖ ≤ K) :
    ‖(thetaX ρ).symm (colT ρ N₀ E₁ ε₁ e (x₀ e) (k, 0))‖ ≤ K * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b) := by
  have hρ : 0 < ρ := Fact.out
  obtain ⟨L, hL, hLeq, hLq, hcol⟩ := tilde_d_c h he hx
  set Et := EfT ρ N₀ E₁ ε₁ e (x₀ e) with hEt
  have hK : 0 ≤ K := (norm_nonneg _).trans hk
  have hkB : 0 ≤ kB / ρ := (norm_nonneg _).trans hB
  have hcb : 0 ≤ cb := (norm_nonneg _).trans hc
  have hWb : 0 ≤ Wb := (norm_nonneg _).trans hW
  have hGb : 0 ≤ Gb := (norm_nonneg _).trans hG
  have hy1 : 0 ≤ y1b := (norm_nonneg _).trans hY1
  have hz1 : 0 ≤ z1b := (norm_nonneg _).trans hZ1
  have hr1 : 0 ≤ r1b := (norm_nonneg _).trans hR1
  have hgH : 0 ≤ gH := (norm_nonneg _).trans hH
  have hkBnn : 0 ≤ kB := by
    have := mul_nonneg hkB hρ.le; rwa [div_mul_cancel₀ _ hρ.ne'] at this
  have hBapp : ∀ f : S ρ, ‖Bop ρ 0 ω f‖ ≤ kB / ρ * ‖f‖ := fun f =>
    ((Bop ρ 0 ω).le_opNorm f).trans (mul_le_mul_of_nonneg_right hB (norm_nonneg _))
  have hq1 : 0 < 1 - qEll gH kB z1b Wb r1b := by linarith
  -- the linear part
  have hlin : ∀ g : S ρ, ‖HopT ρ N₀ e (Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' g) + R1c e ω Y Et * g)‖ ≤
      qEll gH kB z1b Wb r1b * ‖g‖ := by
    intro g
    refine ((HopT ρ N₀ e).le_opNorm _).trans ?_
    refine (mul_le_mul_of_nonneg_right hH (norm_nonneg _)).trans ?_
    have t1 : ‖Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' g)‖ ≤ z1b * (kB / ρ * (Wb * (ρ / 2 * ‖g‖))) :=
      (norm_mul_le _ _).trans (mul_le_mul hZ1 ((hBapp _).trans (mul_le_mul_of_nonneg_left
        ((norm_mul_le _ _).trans (mul_le_mul hW (norm_Id'_le g) (norm_nonneg _) hWb)) hkB)) (norm_nonneg _) hz1)
    have t2 : ‖R1c e ω Y Et * g‖ ≤ r1b * ‖g‖ := (norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right hR1 (norm_nonneg _))
    have : ‖Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' g) + R1c e ω Y Et * g‖ ≤ (kB * z1b * Wb / 2 + r1b) * ‖g‖ := by
      refine (norm_add_le _ _).trans ?_
      have e1 : z1b * (kB / ρ * (Wb * (ρ / 2 * ‖g‖))) = kB * z1b * Wb / 2 * ‖g‖ := by field_simp
      linarith
    unfold qEll
    calc gH * ‖Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' g) + R1c e ω Y Et * g‖ ≤ gH * ((kB * z1b * Wb / 2 + r1b) * ‖g‖) :=
          mul_le_mul_of_nonneg_left this hgH
      _ = _ := by ring
  -- the derivative
  have hd := hLeq k
  have hb : ‖HopT ρ N₀ e (Y1c e Y Et * k + Z1c e ω Y Et * Bop ρ 0 ω (cOf ρ Et * k))‖ ≤
      gH * (y1b * K + z1b * (kB / ρ * (cb * K))) := by
    refine ((HopT ρ N₀ e).le_opNorm _).trans ?_
    refine (mul_le_mul_of_nonneg_right hH (norm_nonneg _)).trans (mul_le_mul_of_nonneg_left ?_ hgH)
    refine (norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hY1 hk (norm_nonneg _) hy1)) ?_)
    exact (norm_mul_le _ _).trans (mul_le_mul hZ1 ((hBapp _).trans (mul_le_mul_of_nonneg_left
      ((norm_mul_le _ _).trans (mul_le_mul hc hk (norm_nonneg _) hcb)) hkB)) (norm_nonneg _) hz1)
  have hL1 : L (k, 0) = HopT ρ N₀ e (Z1c e ω Y Et * Bop ρ 0 ω (Wof ρ Y Et * Id' (L (k, 0))) + R1c e ω Y Et * L (k, 0)) +
      HopT ρ N₀ e (Y1c e Y Et * k + Z1c e ω Y Et * Bop ρ 0 ω (cOf ρ Et * k)) := by
    rw [Sc_eq_add]; exact hd
  have hDn : ‖L (k, 0)‖ ≤ d0Ell ρ gH kB y1b z1b cb Wb r1b * K := by
    have h1 : ‖L (k, 0)‖ ≤ qEll gH kB z1b Wb r1b * ‖L (k, 0)‖ + gH * (y1b * K + z1b * (kB / ρ * (cb * K))) := by
      calc ‖L (k, 0)‖ = ‖_‖ := congrArg norm hL1
        _ ≤ _ := (norm_add_le _ _).trans (add_le_add (hlin _) hb)
    unfold d0Ell
    rw [div_mul_eq_mul_div, le_div_iff₀ hq1]
    have : gH * (y1b + z1b * cb * kB / ρ) * K = gH * (y1b * K + z1b * (kB / ρ * (cb * K))) := by field_simp
    nlinarith
  -- δG
  have hId : ‖Id' (L (k, 0))‖ ≤ ρ / 2 * (d0Ell ρ gH kB y1b z1b cb Wb r1b * K) :=
    (norm_Id'_le _).trans (mul_le_mul_of_nonneg_left hDn (by positivity))
  have hδ : ‖deltaG ω Y Et k (L (k, 0))‖ ≤ opEll ρ gH kB y1b z1b cb Wb Gb r1b * K := by
    rw [deltaG_eq]
    unfold T1of T2of Mof
    have h1 : ‖Gof ρ ω Y Et * Id' (L (k, 0))‖ ≤ Gb * (ρ / 2 * (d0Ell ρ gH kB y1b z1b cb Wb r1b * K)) :=
      (norm_mul_le _ _).trans (mul_le_mul hG hId (norm_nonneg _) hGb)
    have h2 : ‖cOf ρ Et * Bop ρ 0 ω (Wof ρ Y Et * Id' (L (k, 0)) + cOf ρ Et * k)‖ ≤
        cb * (kB / ρ * (Wb * (ρ / 2 * (d0Ell ρ gH kB y1b z1b cb Wb r1b * K)) + cb * K)) :=
      (norm_mul_le _ _).trans (mul_le_mul hc ((hBapp _).trans (mul_le_mul_of_nonneg_left
        ((norm_add_le _ _).trans (add_le_add ((norm_mul_le _ _).trans (mul_le_mul hW hId (norm_nonneg _) hWb))
          ((norm_mul_le _ _).trans (mul_le_mul hc hk (norm_nonneg _) hcb)))) hkB)) (norm_nonneg _) hcb)
    refine (norm_add_le _ _).trans ((add_le_add h1 h2).trans (le_of_eq ?_))
    unfold opEll
    field_simp
    ring
  -- the column
  rw [hcol k, norm_XP]
  simp only [ContinuousLinearEquiv.apply_symm_apply]
  have c1 : ‖k - AopC ρ e ω (deltaG ω Y Et k (L (k, 0)))‖ ≤ K + A * (opEll ρ gH kB y1b z1b cb Wb Gb r1b * K) :=
    (norm_sub_le _ _).trans (add_le_add hk (((AopC ρ e ω).le_opNorm _).trans
      (mul_le_mul hA hδ (norm_nonneg _) ((norm_nonneg _).trans hA))))
  have c2 := norm_coef_pair_le k
  have : ‖Alg.coef ((0 : ℕ), (1 : ℤ)) k + Alg.coef ((0 : ℕ), (-1 : ℤ)) k‖ ≤ K := c2.trans hk
  show ‖k - AopC ρ e ω (deltaG ω Y Et k (L (k, 0)))‖ + ‖Alg.coef ((0 : ℕ), (1 : ℤ)) k + Alg.coef ((0 : ℕ), (-1 : ℤ)) k‖ ≤ _
  nlinarith

end TildeC

section Fcol

open DSS.NKColumnBound DSS.NKCheb

variable {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

/-- **`B` on the ellipse** (the program's `1 + XO (2 + A op)`, scaled by `K`): for a Y-column `(k, 0)` of norm at most `K`, the column of
`1 − X̂ F̃′` is at most `K (1 + XO (2 + A op))` on the whole ellipse, from the norms of the fields at every `e′` of it. -/
theorem fcol_bound {ϱ c h : ℝ} (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) {cb Wb Gb y1b z1b r1b kB gH A K : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧
      ‖Y1c e Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ y1b ∧ ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ z1b ∧
      ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧ ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A)
    (hq : qEll gH kB z1b Wb r1b < 1) {k : S ρ} (hk : ‖k‖ ≤ K) (hXO0 : 0 ≤ XO) {w : ℂ} (hw : w ∈ Ell ϱ) (hh : 0 < h) :
    ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ (k, 0) w‖ ≤ K * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) := by
  have he : (c : ℂ) + h * w ∈ Ue ϱ c h := mem_Ue hh hw
  obtain ⟨Y, ω, hx, hc, hW, hG, hY1, hZ1, hR1, hB, hH, hA⟩ := hnum _ he
  have hcol := colT_bound hC he hx hc hW hG hY1 hZ1 hR1 hB hH hA hq hk
  unfold fcol
  refine (norm_sub_le _ _).trans ?_
  have h1 : ‖(thetaX ρ).symm ((k, 0) : S ρ × ℂ)‖ ≤ K := by
    rw [norm_XP]; simp only [ContinuousLinearEquiv.apply_symm_apply, norm_zero, add_zero]; exact hk
  have h2 : ‖Xh w ((thetaX ρ).symm (colT ρ N₀ E₁ ε₁ ((c : ℂ) + h * w) (x₀ ((c : ℂ) + h * w)) (k, 0)))‖ ≤
      XO * (K * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) :=
    ((Xh w).le_opNorm _).trans (mul_le_mul (hXO w hw) hcol (norm_nonneg _) hXO0)
  nlinarith

end Fcol

section Xh

open DSS.NKCheb Polynomial.Chebyshev

theorem T_joukowski (z : ℂ) (hz : z ≠ 0) (k : ℕ) :
    (T ℂ (k : ℤ)).eval ((z + z⁻¹) / 2) = (z ^ k + z⁻¹ ^ k) / 2 := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    match k, ih with
    | 0, _ => simp
    | 1, _ => simp
    | n + 2, ih =>
      have h1 := ih (n + 1) (by omega)
      have h0 := ih n (by omega)
      have : ((n + 2 : ℕ) : ℤ) = (n : ℤ) + 2 := by push_cast; ring
      rw [this, T_add_two]
      simp only [Polynomial.eval_sub, Polynomial.eval_mul, Polynomial.eval_X, Polynomial.eval_ofNat]
      have e1 : ((n : ℤ) + 1 : ℤ) = ((n + 1 : ℕ) : ℤ) := by push_cast; ring
      rw [e1, h1, h0]
      have hzw : z * z⁻¹ = 1 := mul_inv_cancel₀ hz
      linear_combination (1 / 2 : ℂ) * (z⁻¹ ^ n + z ^ n) * hzw

theorem pow_add_inv_le {r ϱ : ℝ} (hr : 1 ≤ r) (hrϱ : r ≤ ϱ) (k : ℕ) : r ^ k + (r ^ k)⁻¹ ≤ ϱ ^ k + (ϱ ^ k)⁻¹ := by
  have h1 : 1 ≤ r ^ k := one_le_pow₀ hr
  have h2 : r ^ k ≤ ϱ ^ k := pow_le_pow_left₀ (by linarith) hrϱ k
  have h3 : 0 < r ^ k := by linarith
  have h4 : 0 < ϱ ^ k := by linarith
  rw [← sub_nonneg]
  have : ϱ ^ k + (ϱ ^ k)⁻¹ - (r ^ k + (r ^ k)⁻¹) = (ϱ ^ k - r ^ k) * (1 - (ϱ ^ k * r ^ k)⁻¹) := by
    field_simp; ring
  rw [this]
  refine mul_nonneg (by linarith) ?_
  have : 1 ≤ ϱ ^ k * r ^ k := by nlinarith
  have := inv_le_one_of_one_le₀ this
  linarith

/-- **`|T_k(s)| ≤ (ϱ^k + ϱ^{-k})/2` on the ellipse** (the note's `t_k`). -/
theorem norm_T_le_ell {ϱ : ℝ} (hϱ : 1 < ϱ) {s : ℂ} (hs : s ∈ Ell ϱ) (k : ℕ) :
    ‖(T ℂ (k : ℤ)).eval s‖ ≤ (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 := by
  obtain ⟨z, ⟨hz1, hz2⟩, rfl⟩ := hs
  have hϱ0 : 0 < ϱ := by linarith
  have hzn : 0 < ‖z‖ := lt_trans (inv_pos.2 hϱ0) hz1
  have hz0 : z ≠ 0 := norm_pos_iff.1 hzn
  rw [T_joukowski z hz0 k]
  have h1 : ‖(z ^ k + z⁻¹ ^ k) / 2‖ ≤ (‖z‖ ^ k + (‖z‖ ^ k)⁻¹) / 2 := by
    rw [norm_div]
    have : ‖(2 : ℂ)‖ = 2 := by simp
    rw [this]
    refine div_le_div_of_nonneg_right ((norm_add_le _ _).trans ?_) (by norm_num)
    rw [norm_pow, norm_pow, norm_inv, inv_pow]
  refine h1.trans ?_
  have : ‖z‖ ^ k + (‖z‖ ^ k)⁻¹ ≤ ϱ ^ k + (ϱ ^ k)⁻¹ := by
    by_cases hle : 1 ≤ ‖z‖
    · exact pow_add_inv_le hle hz2.le k
    · push Not at hle
      have h2 : 1 ≤ ‖z‖⁻¹ := (one_le_inv₀ hzn).2 hle.le
      have h3 : ‖z‖⁻¹ ≤ ϱ := by
        exact ((inv_lt_comm₀ hzn hϱ0).2 hz1).le
      have := pow_add_inv_le h2 h3 k
      rw [inv_pow, inv_inv] at this
      linarith
  linarith

/-- **`‖X̂(s)‖ ≤ Σ t_k ‖X_k‖` on the ellipse** for the Chebyshev polynomial `X̂(s) = Σ_{k<K} T_k(s) X_k` (the program's `XO`). -/
theorem norm_chebsum_le {V : Type*} [NormedAddCommGroup V] [NormedSpace ℂ V] {ϱ : ℝ} (hϱ : 1 < ϱ) {s : ℂ} (hs : s ∈ Ell ϱ)
    (K : ℕ) (Xk : ℕ → V) :
    ‖∑ k ∈ Finset.range K, ((T ℂ (k : ℤ)).eval s) • Xk k‖ ≤ ∑ k ∈ Finset.range K, (ϱ ^ k + (ϱ ^ k)⁻¹) / 2 * ‖Xk k‖ := by
  refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [norm_smul]
  exact mul_le_mul_of_nonneg_right (norm_T_le_ell hϱ hs k) (norm_nonneg _)

end Xh

section ColY

open DSS.NKColumnBound DSS.NKCheb

variable {N₀ : ℕ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

/-- **`B` for the column `u^j e^{iμθ}`** (`K = ρ^j`): the hypothesis `hB` of `unit_col_bound`. -/
theorem B_colY {ϱ c h : ℝ} (hC : CNums N₀ (Ue ϱ c h) x₀ E₁ ε₁ q R') {Xh : ℂ → XP ρ →L[ℂ] XP ρ} {XO : ℝ}
    (hXO : ∀ w ∈ Ell ϱ, ‖Xh w‖ ≤ XO) (hXO0 : 0 ≤ XO) {cb Wb Gb y1b z1b r1b kB gH A : ℝ}
    (hnum : ∀ e ∈ Ue ϱ c h, ∃ (Y : S ρ) (ω : ℂ), x₀ e = (Y, ω) ∧ ‖cOf ρ (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ cb ∧
      ‖Wof ρ Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Wb ∧ ‖Gof ρ ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ Gb ∧
      ‖Y1c e Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ y1b ∧ ‖Z1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ z1b ∧
      ‖R1c e ω Y (EfT ρ N₀ E₁ ε₁ e (x₀ e))‖ ≤ r1b ∧ ‖Bop ρ 0 ω‖ ≤ kB / ρ ∧ ‖HopT ρ N₀ e‖ ≤ gH ∧ ‖AopC ρ e ω‖ ≤ A)
    (hq : qEll gH kB z1b Wb r1b < 1) (hh : 0 < h) (p : Idx) (hp : ¬ Even p.2) :
    ∀ w ∈ Ell ϱ, ‖fcol ρ N₀ E₁ ε₁ Xh c h x₀ (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)) w‖ ≤
      ρ ^ p.1 * (1 + XO * (2 + A * opEll ρ gH kB y1b z1b cb Wb Gb r1b)) := by
  intro w hw
  have hθ : thetaX ρ ((colY p hp : EOdd ρ) : XP ρ) = ((thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1, 0) := by
    refine Prod.ext rfl ?_
    simp [colY]
  have hk : ‖(thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).1‖ ≤ ρ ^ p.1 := by
    have h1 := norm_colY (ρ := ρ) p hp
    have h2 : ‖(colY p hp : EOdd ρ)‖ = ‖((colY p hp : EOdd ρ) : XP ρ)‖ := rfl
    rw [h2, norm_XP] at h1
    have : (thetaX ρ ((colY p hp : EOdd ρ) : XP ρ)).2 = 0 := by simp [colY]
    rw [this, norm_zero, add_zero] at h1
    exact h1.le
  rw [hθ]
  exact fcol_bound hC hXO hnum hq hk hXO0 hw hh

end ColY

end DSS.NKWideB
