import DSS.NKFinal
import DSS.NKLemma1

/-!
# The reflection of §3, and the reality of the zero (proof/A_all.md §3; proof/FORMAL.md row 64; #1329)

`rf (j, μ) = (j, −μ)`. `tau ρ : S ρ →+* S ρ` is the ring homomorphism with `coef p (tau f) = conj (coef (rf p) f)`: the
reflection `(Y_{j,μ}) ↦ (conj Y_{j,−μ})` of the note. It is conjugate-linear and isometric, and it commutes with
`∫`, `B`, `A_e`, `H_e` up to `ω ↦ conj ω`, with `exp` and with the product, so `Fmap ρ e (conj-reflected x)` is the
reflection of `Fmap ρ e x` (`Fmap_refl`), for every real `e`, with no hypothesis (the field `E = Efix` included).
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Complex UniformSpace

/-- The reflection `(j, μ) ↦ (j, −μ)` of an index. -/
def rf (p : Idx) : Idx := (p.1, -p.2)

@[simp] theorem rf_rf (p : Idx) : rf (rf p) = p := by simp [rf]

theorem rf_add (p q : Idx) : rf (p + q) = rf p + rf q := by
  simp only [rf, Prod.fst_add, Prod.snd_add, neg_add_rev, Prod.ext_iff, true_and]
  exact add_comm _ _

theorem rf_zero : rf (0 : Idx) = 0 := by simp [rf]

/-- `rf` as an equivalence. -/
def rfE : Idx ≃ Idx where
  toFun := rf
  invFun := rf
  left_inv := rf_rf
  right_inv := rf_rf

variable {ρ : ℝ} [Fact (0 < ρ)]

namespace Fin1

/-- The reflection on finitely supported families: the coefficient `q` is the conjugate of the coefficient `rf q`. -/
noncomputable def refl (f : Fin1 (wt ρ 0)) : Fin1 (wt ρ 0) :=
  mk (Finsupp.equivMapDomain rfE (Finsupp.mapRange (starRingEnd ℂ) (map_zero _) f.cf))

@[simp] theorem cf_refl (f : Fin1 (wt ρ 0)) (q : Idx) : (refl f).cf q = starRingEnd ℂ (f.cf (rf q)) := by
  simp [refl, Finsupp.equivMapDomain_apply]
  rfl

theorem refl_single (p : Idx) (a : ℂ) : refl (single p a : Fin1 (wt ρ 0)) = single (rf p) (starRingEnd ℂ a) := by
  refine ext fun q => ?_
  rw [cf_refl, cf_single, cf_single, Finsupp.single_apply, Finsupp.single_apply]
  by_cases h : p = rf q
  · have : rf p = q := by rw [h, rf_rf]
    simp [h]
  · have : ¬ rf p = q := fun h' => h (by rw [← h', rf_rf])
    simp [h, this]

theorem refl_add (f g : Fin1 (wt ρ 0)) : refl (f + g) = refl f + refl g := by
  refine ext fun q => ?_
  simp

theorem refl_smul (a : ℂ) (f : Fin1 (wt ρ 0)) : refl (a • f) = starRingEnd ℂ a • refl f := by
  refine ext fun q => ?_
  simp

theorem refl_zero : refl (0 : Fin1 (wt ρ 0)) = 0 := by
  refine ext fun q => ?_
  simp

theorem refl_one : refl (1 : Fin1 (wt ρ 0)) = 1 := by
  rw [one_eq, refl_single, rf_zero]; simp

theorem refl_mul (a b : Fin1 (wt ρ 0)) : refl (a * b) = refl a * refl b := by
  refine induction_linear (motive := fun a => refl (a * b) = refl a * refl b) a ?_ ?_ ?_
  · simp [refl_zero]
  · intro a₁ a₂ h₁ h₂; rw [add_mul, refl_add, h₁, h₂, refl_add, add_mul]
  · intro p x
    refine induction_linear (motive := fun b => refl (single p x * b) = refl (single p x) * refl b) b ?_ ?_ ?_
    · simp [refl_zero]
    · intro b₁ b₂ h₁ h₂; rw [mul_add, refl_add, h₁, h₂, refl_add, mul_add]
    · intro q y
      rw [single_mul_single, refl_single, refl_single, refl_single, single_mul_single, rf_add, map_mul]

theorem norm_refl (f : Fin1 (wt ρ 0)) : ‖refl f‖ = ‖f‖ := by
  classical
  have hw : ∀ p, wt ρ 0 (rf p) = wt ρ 0 p := fun p => by simp [wt_apply, rf]
  rw [norm_eq_sum (refl f) (f.cf.support.image rf)]
  · rw [norm_eq_sum f f.cf.support subset_rfl, Finset.sum_image (fun p _ q _ h => by simpa using congrArg rf h)]
    refine Finset.sum_congr rfl fun p _ => ?_
    rw [cf_refl, rf_rf, hw, Complex.norm_conj]
  · intro q hq
    simp only [Finsupp.mem_support_iff, cf_refl, ne_eq, map_eq_zero] at hq
    exact Finset.mem_image.2 ⟨rf q, by simpa using hq, rf_rf q⟩

end Fin1

/-- The reflection of finitely supported families, as a ring homomorphism. -/
noncomputable def reflRH (ρ : ℝ) [Fact (0 < ρ)] : Fin1 (wt ρ 0) →+* Fin1 (wt ρ 0) where
  toFun := Fin1.refl
  map_one' := Fin1.refl_one
  map_mul' := Fin1.refl_mul
  map_zero' := Fin1.refl_zero
  map_add' := Fin1.refl_add

theorem continuous_reflRH : Continuous (reflRH ρ) := by
  refine continuous_of_continuousAt_zero (reflRH ρ).toAddMonoidHom ?_
  rw [ContinuousAt, map_zero, tendsto_iff_norm_sub_tendsto_zero]
  simpa [reflRH, Fin1.norm_refl] using tendsto_norm_zero

/-- **The reflection `Y_{j,μ} ↦ conj Y_{j,−μ}` of §3** on the algebra: a ring homomorphism, conjugate-linear. -/
noncomputable def tau (ρ : ℝ) [Fact (0 < ρ)] : S ρ →+* S ρ := Completion.mapRingHom (reflRH ρ) continuous_reflRH

theorem tau_coe (g : Fin1 (wt ρ 0)) : tau ρ (g : S ρ) = ((Fin1.refl g : Fin1 (wt ρ 0)) : S ρ) :=
  Completion.mapRingHom_coe continuous_reflRH g

theorem continuous_tau : Continuous (tau ρ) := Completion.continuous_map

theorem coef_tau (f : S ρ) (p : Idx) : Alg.coef p (tau ρ f) = starRingEnd ℂ (Alg.coef (rf p) f) := by
  refine Alg.induction_on (motive := fun f => Alg.coef p (tau ρ f) = starRingEnd ℂ (Alg.coef (rf p) f)) ?_ f fun g => ?_
  · exact isClosed_eq ((Alg.coef p).continuous.comp continuous_tau)
      ((Complex.continuous_conj).comp (Alg.coef (rf p)).continuous)
  · rw [tau_coe, Alg.coef_coe, Alg.coef_coe, Fin1.cf_refl]

theorem tau_tau (f : S ρ) : tau ρ (tau ρ f) = f := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_tau, coef_tau, rf_rf, Complex.conj_conj]

theorem tau_smul (a : ℂ) (f : S ρ) : tau ρ (a • f) = starRingEnd ℂ a • tau ρ f := by
  refine Alg.ext_coef fun p => ?_
  simp [coef_tau]

theorem norm_tau (f : S ρ) : ‖tau ρ f‖ = ‖f‖ := by
  refine Alg.induction_on (motive := fun f => ‖tau ρ f‖ = ‖f‖) ?_ f fun g => ?_
  · exact isClosed_eq (continuous_norm.comp continuous_tau) continuous_norm
  · rw [tau_coe, Alg.norm_ofFin, Alg.norm_ofFin, Fin1.norm_refl]

/-! ### `tau` commutes with the operators of §2 and §6 -/

theorem tau_diagA (m m' : Bdd) (h : ∀ p, m' p = starRingEnd ℂ (m (rf p))) (f : S ρ) :
    tau ρ (diagA m f) = diagA m' (tau ρ f) := by
  refine Alg.ext_coef fun p => ?_
  rw [coef_tau, coef_diagA, coef_diagA, coef_tau, map_mul, h]

theorem tau_integ (f : S ρ) : tau ρ (integ ρ 0 f) = integ ρ 0 (tau ρ f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rcases j with _ | j
  · rw [coef_tau]
    show starRingEnd ℂ (Alg.coef (0, -μ) (integ ρ 0 f)) = _
    rw [coef_integ_zero, coef_integ_zero]; simp
  · rw [coef_tau]
    show starRingEnd ℂ (Alg.coef (j + 1, -μ) (integ ρ 0 f)) = _
    rw [coef_integ, coef_integ, map_mul, coef_tau]
    simp [rf]

theorem tau_shiftDown (f : S ρ) : tau ρ (shiftDown ρ 0 f) = shiftDown ρ 0 (tau ρ f) := by
  refine Alg.ext_coef fun ⟨j, μ⟩ => ?_
  rw [coef_tau, coef_shiftDown, coef_shiftDown, coef_tau]
  rfl

theorem tau_uEl : tau ρ (uEl ρ) = uEl ρ := by
  unfold uEl
  rw [tau_coe, Fin1.refl_single]
  simp [rf]

theorem tau_rr (a : Idx → ℝ) (ha : ∀ p, 0 ≤ a p) (hs : ∀ p, a (rf p) = a p) (ω : ℂ) (p : Idx) :
    rr a (starRingEnd ℂ ω) p = starRingEnd ℂ (rr a ω (rf p)) := by
  by_cases hω : ω.re ≠ 0
  · have hω' : (starRingEnd ℂ ω).re ≠ 0 := by simpa using hω
    rw [rr_apply a ha _ hω', rr_apply a ha _ hω]
    unfold rrf
    have h1 : a (p.1, -p.2) = a p := hs p
    simp [rf, h1, map_div₀, map_add, map_mul]
  · simp [rr, hω]

theorem tau_nuB (e : ℝ) (p : Idx) : nuB e p = starRingEnd ℂ (nuB e (rf p)) := by
  simp [nuB_apply, rf, map_ofNat]

theorem tau_hBdd (e : ℝ) (p : Idx) : hBdd e p = starRingEnd ℂ (hBdd e (rf p)) := by
  unfold hBdd
  split_ifs with h
  · simp [rf, map_ofNat]
  · simp

theorem aA_rf (p : Idx) : aA (rf p) = aA p := rfl
theorem aB_rf (p : Idx) : aB (rf p) = aB p := rfl

theorem tau_Aop (e : ℝ) (ω : ℂ) (f : S ρ) : tau ρ (Aop ρ 0 e ω f) = Aop ρ 0 e (starRingEnd ℂ ω) (tau ρ f) := by
  unfold Aop
  refine tau_diagA _ _ (fun p => ?_) f
  simp only [BoundedContinuousFunction.coe_mul, Pi.mul_apply, map_mul]
  rw [tau_rr aA aA_nonneg aA_rf, tau_nuB e p]

theorem tau_Bop (ω : ℂ) (f : S ρ) : tau ρ (Bop ρ 0 ω f) = Bop ρ 0 (starRingEnd ℂ ω) (tau ρ f) := by
  unfold Bop
  simp only [ContinuousLinearMap.comp_apply, tau_shiftDown]
  rw [tau_diagA _ _ (fun p => ?_) f]
  rw [tau_rr aB aB_nonneg aB_rf]

theorem tau_Hop (e : ℝ) (f : S ρ) : tau ρ (Hop ρ 0 e f) = Hop ρ 0 e (tau ρ f) := by
  unfold Hop
  exact tau_diagA _ _ (fun p => tau_hBdd e p) f

theorem tau_smul_real (r : ℝ) (f : S ρ) : tau ρ ((r : ℂ) • f) = (r : ℂ) • tau ρ f := by
  rw [tau_smul]; simp

theorem tau_half (f : S ρ) : tau ρ ((1 / 2 : ℂ) • f) = (1 / 2 : ℂ) • tau ρ f := by
  rw [tau_smul]; simp [map_ofNat]

theorem tau_exp (a : S ρ) : tau ρ (NormedSpace.exp a) = NormedSpace.exp (tau ρ a) :=
  NormedSpace.map_exp_of_mem_ball (𝕂 := ℂ) (tau ρ) continuous_tau a
    ((NormedSpace.expSeries_radius_eq_top ℂ (S ρ)).symm ▸ edist_lt_top _ _)

theorem tau_cOf (E : S ρ) : tau ρ (cOf ρ E) = cOf ρ (tau ρ E) := by
  unfold cOf; rw [tau_exp, tau_half, tau_integ]

theorem tau_Wof (Y E : S ρ) : tau ρ (Wof ρ Y E) = Wof ρ (tau ρ Y) (tau ρ E) := by
  unfold Wof; rw [map_mul, tau_cOf]

theorem tau_Zof (ω : ℂ) (Y E : S ρ) :
    tau ρ (Zof ρ ω Y E) = Zof ρ (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E) := by
  unfold Zof; rw [tau_Bop, tau_Wof]

theorem tau_Gof (ω : ℂ) (Y E : S ρ) :
    tau ρ (Gof ρ ω Y E) = Gof ρ (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E) := by
  unfold Gof; rw [map_mul, tau_cOf, tau_Zof]

theorem tau_Pof (e : ℝ) (ω : ℂ) (Y E : S ρ) :
    tau ρ (Pof ρ e ω Y E) = Pof ρ e (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E) := by
  unfold Pof
  rw [tau_half, map_add, map_mul, tau_smul_real, map_mul, tau_uEl, map_mul, tau_Zof]

theorem tau_Phi (e : ℝ) (ω : ℂ) (Y E : S ρ) :
    tau ρ (Phi ρ e ω Y E) = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E) := by
  unfold Phi
  rw [tau_Hop, map_add, tau_Pof, tau_smul_real, map_mul, tau_uEl, map_mul, map_sub, tau_Pof]

theorem exists_unique_refl (e : ℝ) (ω : ℂ) (Y : S ρ) (h : ∃! E, E = Phi ρ e ω Y E) :
    ∃! E, E = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) E := by
  obtain ⟨E, hE, hu⟩ := h
  refine ⟨tau ρ E, show tau ρ E = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) (tau ρ E) by rw [← tau_Phi, ← hE],
    fun E' hE' => ?_⟩
  have h1 := congrArg (tau ρ) (show E' = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) E' from hE')
  rw [tau_Phi] at h1
  have : tau ρ E' = E := hu _ (by simpa [tau_tau] using h1)
  rw [← this, tau_tau]

theorem tau_Efix (e : ℝ) (ω : ℂ) (Y : S ρ) :
    tau ρ (Efix ρ e ω Y) = Efix ρ e (starRingEnd ℂ ω) (tau ρ Y) := by
  by_cases h : ∃! E, E = Phi ρ e ω Y E
  · have h' := exists_unique_refl e ω Y h
    have hs := Efix_spec ρ e ω Y h
    refine (Efix_eq ρ e _ _ _ h' ?_).symm
    conv_lhs => rw [hs]
    rw [tau_Phi]
  · have h' : ¬ ∃! E, E = Phi ρ e (starRingEnd ℂ ω) (tau ρ Y) E := fun h'' => h (by
      have := exists_unique_refl e _ _ h''
      simpa [tau_tau] using this)
    simp only [Efix, h, h', ↓reduceDIte, map_zero]

/-! ### `F` commutes with the reflection -/

/-- `(Y, ω) ↦ (conj-reflected Y, conj ω)` on `𝒜 × ℂ`. -/
noncomputable def reflP (x : S ρ × ℂ) : S ρ × ℂ := (tau ρ x.1, starRingEnd ℂ x.2)

theorem reflP_reflP (x : S ρ × ℂ) : reflP (reflP x) = x := by
  simp [reflP, tau_tau]

theorem Fmap_reflP (e : ℝ) (x : S ρ × ℂ) : Fmap ρ e (reflP x) = reflP (Fmap ρ e x) := by
  unfold Fmap Fgen reflP
  simp only [tau_Efix, map_sub, tau_Aop, tau_Gof, map_add, coef_tau]
  refine Prod.ext rfl ?_
  norm_num [rf]
  ring

/-- The same on `X = 𝒜 × ℂ` with the sum norm: a conjugate-linear isometry. -/
noncomputable def reflX : XP ρ →ₛₗ[starRingEnd ℂ] XP ρ where
  toFun x := (thetaX ρ).symm (reflP (thetaX ρ x))
  map_add' x y := by
    have : reflP (thetaX ρ (x + y)) = reflP (thetaX ρ x) + reflP (thetaX ρ y) := by
      simp [reflP, map_add]
    rw [this]; exact map_add _ _ _
  map_smul' a x := by
    have : reflP (thetaX ρ (a • x)) = starRingEnd ℂ a • reflP (thetaX ρ x) := by
      simp [reflP, tau_smul]
    rw [this]; exact map_smul _ _ _

theorem thetaX_reflX (x : XP ρ) : thetaX ρ (reflX x) = reflP (thetaX ρ x) := by
  simp [reflX]

theorem norm_reflX (x : XP ρ) : ‖reflX x‖ = ‖x‖ := by
  rw [norm_XP, norm_XP, thetaX_reflX]
  simp [reflP, norm_tau]

theorem Fx_reflX (e : ℝ) (x : XP ρ) : Fx ρ e (reflX x) = reflX (Fx ρ e x) := by
  unfold Fx
  rw [thetaX_reflX, Fmap_reflP]
  simp [reflX]

theorem reflX_mem_Xodd {x : XP ρ} (hx : x ∈ Xodd ρ) : reflX x ∈ Xodd ρ := by
  intro j μ hμ
  rw [thetaX_reflX]
  show Alg.coef (j, μ) (tau ρ (thetaX ρ x).1) = 0
  rw [coef_tau]
  have : Even (-μ) := by simpa using hμ
  have h := hx j (-μ) this
  simp [rf, h]

/-- The reflection on `𝒜₁ × ℂ`. -/
noncomputable def reflOdd : EOdd ρ →ₛₗ[starRingEnd ℂ] EOdd ρ where
  toFun x := ⟨reflX (x : XP ρ), reflX_mem_Xodd x.2⟩
  map_add' x y := by ext1; simp
  map_smul' a x := by ext1; simp

theorem norm_reflOdd (x : EOdd ρ) : ‖reflOdd x‖ = ‖x‖ := norm_reflX (x : XP ρ)

theorem Fodd_reflOdd (e : ℝ) (hp : ParityPres ρ e) (x : EOdd ρ) :
    Fodd ρ e hp (reflOdd x) = reflOdd (Fodd ρ e hp x) := by
  ext1
  show Fx ρ e (reflX (x : XP ρ)) = reflX (Fx ρ e (x : XP ρ))
  exact Fx_reflX e _

end DSS.NKAlgebra
