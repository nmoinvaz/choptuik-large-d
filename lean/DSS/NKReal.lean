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

/-! ### Reality of the series -/

theorem conj_chi (u : ℂ) (θ : ℝ) (p : Idx) : starRingEnd ℂ (chi u θ p) = chi (starRingEnd ℂ u) θ (rf p) := by
  unfold chi
  rw [map_mul, map_pow, ← Complex.exp_conj]
  congr 2
  simp [rf]

/-- The series at `(u, θ)` of the reflected `f` is the conjugate of the series of `f` at `(conj u, θ)`. -/
theorem conj_evT (u : ℂ) (θ : ℝ) (f : S ρ) :
    starRingEnd ℂ (evT u θ f) = evT (starRingEnd ℂ u) θ (tau ρ f) := by
  unfold evT
  rw [Complex.conj_tsum]
  simp_rw [map_mul, conj_chi, coef_tau]
  have := rfE.tsum_eq (fun q => starRingEnd ℂ (Alg.coef (rf q) f) * chi (starRingEnd ℂ u) θ q)
  simp only [rfE, Equiv.coe_fn_mk, rf_rf] at this
  exact this

theorem evT_real {u : ℝ} (θ : ℝ) {f : S ρ} (hf : tau ρ f = f) : (evT (u : ℂ) θ f).im = 0 := by
  have h := conj_evT (u : ℂ) θ f
  rw [hf, Complex.conj_ofReal] at h
  exact Complex.conj_eq_iff_im.1 h

/-! ### A fixed point of the reflection is a real solution -/

/-- **The conclusion for one zero**: `x = (Y, ω)` has `ω` real and nonzero, `Y` and the field `E = Efix` are real (invariant
under the reflection, `Y_{j,−μ} = conj Y_{j,μ}`), so are `c`, `Z`, `G = cZ`, and for every real `u` and `θ` with `|u| < ρ`
their series take real values; and Lemma 1 holds. -/
def RealSolution (ρ : ℝ) [Fact (0 < ρ)] (e : ℝ) (x : EOdd ρ) : Prop :=
  ∃ (ω : ℝ) (Y E : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ E = Efix ρ e (ω : ℂ) Y ∧
    tau ρ Y = Y ∧ tau ρ E = E ∧ (∀ u : ℂ, ‖u‖ < ρ → ∀ θ : ℝ, Lemma1 e ω Y E u θ) ∧
    ∀ u : ℝ, |u| < ρ → ∀ θ : ℝ, ∀ f ∈ ({Y, E, cOf ρ E, Zof ρ (ω : ℂ) Y E, Gof ρ (ω : ℂ) Y E} : Set (S ρ)),
      (evT (u : ℂ) θ f).im = 0

theorem realSolution_of_fixed {e : ℝ} (he : 0 ≤ e ∧ e < 1) {x : EOdd ρ} (hx : reflOdd x = x)
    (hz : Fodd ρ e (parityPres e) x = 0) (hω : (thetaX ρ (x : XP ρ)).2.re ≠ 0)
    (hex : ∃ E, E = Phi ρ e (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1 E) : RealSolution ρ e x := by
  have hxX : reflX (x : XP ρ) = (x : XP ρ) := congrArg Subtype.val hx
  have hP : reflP (thetaX ρ (x : XP ρ)) = thetaX ρ (x : XP ρ) := by rw [← thetaX_reflX, hxX]
  have hY : tau ρ (thetaX ρ (x : XP ρ)).1 = (thetaX ρ (x : XP ρ)).1 := congrArg Prod.fst hP
  have hωc : starRingEnd ℂ (thetaX ρ (x : XP ρ)).2 = (thetaX ρ (x : XP ρ)).2 := congrArg Prod.snd hP
  have hωim : (thetaX ρ (x : XP ρ)).2.im = 0 := Complex.conj_eq_iff_im.1 hωc
  set Y := (thetaX ρ (x : XP ρ)).1 with hYdef
  set ω := (thetaX ρ (x : XP ρ)).2 with hωdef
  have hωr : ω = ((ω.re : ℝ) : ℂ) := Complex.ext (by simp) (by simp [hωim])
  have hωne : ω.re ≠ 0 := hω
  have hF1 : (Fmap ρ e (Y, ω)).1 = 0 := by
    have h1 : (Fx ρ e (x : XP ρ)) = 0 := congrArg Subtype.val hz
    have h2 : thetaX ρ (Fx ρ e (x : XP ρ)) = Fmap ρ e (thetaX ρ (x : XP ρ)) := by simp [Fx]
    rw [h1, map_zero] at h2
    have h3 := congrArg Prod.fst h2.symm
    simpa using h3
  have hex' : ∃ E, E = Phi ρ e ((ω.re : ℝ) : ℂ) Y E := by rw [← hωr]; exact hex
  have hF1' : (Fmap ρ e (Y, ((ω.re : ℝ) : ℂ))).1 = 0 := by rw [← hωr]; exact hF1
  refine ⟨ω.re, Y, Efix ρ e ((ω.re : ℝ) : ℂ) Y, hωne, by rw [← hωr], rfl, hY, ?_, ?_, ?_⟩
  · have := tau_Efix e ((ω.re : ℝ) : ℂ) Y
    rwa [Complex.conj_ofReal, hY] at this
  · intro u hu θ
    exact lemma1_of_zero he hωne hex' hF1' hu θ
  · intro u hu θ f hf
    have hE : tau ρ (Efix ρ e ((ω.re : ℝ) : ℂ) Y) = Efix ρ e ((ω.re : ℝ) : ℂ) Y := by
      have := tau_Efix e ((ω.re : ℝ) : ℂ) Y
      rwa [Complex.conj_ofReal, hY] at this
    have hc : tau ρ (cOf ρ (Efix ρ e ((ω.re : ℝ) : ℂ) Y)) = cOf ρ (Efix ρ e ((ω.re : ℝ) : ℂ) Y) := by
      rw [tau_cOf, hE]
    have hZ : tau ρ (Zof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y)) =
        Zof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y) := by
      rw [tau_Zof, Complex.conj_ofReal, hY, hE]
    have hG : tau ρ (Gof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y)) =
        Gof ρ ((ω.re : ℝ) : ℂ) Y (Efix ρ e ((ω.re : ℝ) : ℂ) Y) := by
      rw [tau_Gof, Complex.conj_ofReal, hY, hE]
    simp only [Set.mem_insert_iff, Set.mem_singleton_iff] at hf
    rcases hf with rfl | rfl | rfl | rfl | rfl
    · exact evT_real θ hY
    · exact evT_real θ hE
    · exact evT_real θ hc
    · exact evT_real θ hZ
    · exact evT_real θ hG

end DSS.NKAlgebra

/-! ### The certificate with real zeros -/

namespace DSS.NKReal

open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra DSS.NKConcrete

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- A point within `r` of `x₀`, where `x₀` has `|Re ω| > r`, has `Re ω ≠ 0`. -/
theorem re_ne_zero_of_mem_ball {x₀ x : EOdd ρ} {r : ℝ} (hr : r < |(thetaX ρ (x₀ : XP ρ)).2.re|)
    (hx : x ∈ closedBall x₀ r) : (thetaX ρ (x : XP ρ)).2.re ≠ 0 := by
  have hd : dist x x₀ ≤ r := hx
  have h1 : ‖(thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2‖ ≤ r := by
    have h2 : ‖(x : XP ρ) - (x₀ : XP ρ)‖ ≤ r := by simpa [dist_eq_norm] using hd
    have h3 := norm_XP ρ ((x : XP ρ) - (x₀ : XP ρ))
    have h4 : thetaX ρ ((x : XP ρ) - (x₀ : XP ρ)) = thetaX ρ (x : XP ρ) - thetaX ρ (x₀ : XP ρ) := map_sub _ _ _
    rw [h4, Prod.fst_sub, Prod.snd_sub] at h3
    nlinarith [norm_nonneg ((thetaX ρ (x : XP ρ)).1 - (thetaX ρ (x₀ : XP ρ)).1), norm_nonneg ((thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2)]
  have h5 : |(thetaX ρ (x₀ : XP ρ)).2.re| - |(thetaX ρ (x : XP ρ)).2.re| ≤ ‖(thetaX ρ (x : XP ρ)).2 -
      (thetaX ρ (x₀ : XP ρ)).2‖ := by
    have := Complex.abs_re_le_norm ((thetaX ρ (x : XP ρ)).2 - (thetaX ρ (x₀ : XP ρ)).2)
    rw [Complex.sub_re] at this
    calc _ ≤ |(thetaX ρ (x₀ : XP ρ)).2.re - (thetaX ρ (x : XP ρ)).2.re| := abs_sub_abs_le_abs_sub _ _
      _ = |(thetaX ρ (x : XP ρ)).2.re - (thetaX ρ (x₀ : XP ρ)).2.re| := abs_sub_comm _ _
      _ ≤ _ := this
  intro h0; rw [h0] at h5; simp at h5; linarith

/-- **Every zero of a box branch is a real solution**, when the centers are fixed by the reflection and `r < |Re ω̄|`. -/
theorem boxHyp_realSolution {P : Set ℝ} {x₀ : ℝ → EOdd ρ} {X : ℝ → EOdd ρ →L[ℂ] EOdd ρ} {R Z C r : ℝ}
    (h : BoxHyp (fun e => parityPres e) P x₀ X R Z C r) {z : ℝ → EOdd ρ}
    (hz : IsBranch (fun e => Fodd ρ e (parityPres e)) P x₀ r z) (hreal : ∀ e ∈ P, reflOdd (x₀ e) = x₀ e)
    (hgap : ∀ e ∈ P, r < |(thetaX ρ (x₀ e : XP ρ)).2.re|) : ∀ e ∈ P, RealSolution ρ e (z e) := fun e he => by
  have hsym := hz.fixed_of_sym (𝕜 := ℂ) reflOdd norm_reflOdd (fun e x => Fodd_reflOdd e _ x) hreal e he
  have hmem := (hz e he).1
  have hex : ∃ E, E = Phi ρ e (thetaX ρ (z e : XP ρ)).2 (thetaX ρ (z e : XP ρ)).1 E := by
    obtain ⟨E₀, ε, q, hq⟩ := h.wf e he (z e) hmem
    exact ⟨E₀, hq.fix⟩
  exact realSolution_of_fixed (h.sub he) hsym (hz e he).2.1 (re_ne_zero_of_mem_ball (hgap e he) hmem) hex

/-- **The certificate for every real `D ≥ 200` and `D = ∞` with the zero real** (`e = 1/(D − 2)`): the branch `z` is
continuous with connected image, and every `z e` is a `RealSolution`. Added to the hypotheses of `certificate_final`: the
centers are fixed by the reflection (the program's centers have real coefficients) and `r < |Re ω̄|` (`ω̄ ≈ 3.8`). -/
theorem certificate_real
    (x₁ x₂ x₃ x₄ : ℝ → EOdd ρ) (X₁ X₂ X₃ X₄ : ℝ → EOdd ρ →L[ℂ] EOdd ρ)
    (h₁ : BoxHyp (fun e => parityPres e) (Icc 0 (1 / 2000)) x₁ X₁ (box1.R : ℝ) box1.Z box1.C box1.r)
    (h₂ : BoxHyp (fun e => parityPres e) (Icc (1 / 2000) (13 / 10000)) x₂ X₂ (box2.R : ℝ) box2.Z box2.C box2.r)
    (h₃ : BoxHyp (fun e => parityPres e) (Icc (13 / 10000) (21 / 6250)) x₃ X₃ (box3.R : ℝ) box3.Z box3.C box3.r)
    (h₄ : BoxHyp (fun e => parityPres e) (Icc (21 / 6250) (1 / 198)) x₄ X₄ (box4.R : ℝ) box4.Z box4.C box4.r)
    (c₁ : ContinuousOn x₁ (Icc 0 (1 / 2000)) ∧ ContinuousOn X₁ (Icc 0 (1 / 2000)))
    (c₂ : ContinuousOn x₂ (Icc (1 / 2000) (13 / 10000)) ∧ ContinuousOn X₂ (Icc (1 / 2000) (13 / 10000)))
    (c₃ : ContinuousOn x₃ (Icc (13 / 10000) (21 / 6250)) ∧ ContinuousOn X₃ (Icc (13 / 10000) (21 / 6250)))
    (c₄ : ContinuousOn x₄ (Icc (21 / 6250) (1 / 198)) ∧ ContinuousOn X₄ (Icc (21 / 6250) (1 / 198)))
    (j₁₂ : dist (x₁ (1 / 2000)) (x₂ (1 / 2000)) ≤ delta12)
    (j₂₃ : dist (x₂ (13 / 10000)) (x₃ (13 / 10000)) ≤ delta23)
    (j₃₄ : dist (x₃ (21 / 6250)) (x₄ (21 / 6250)) ≤ delta34)
    (r₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), reflOdd (x₁ e) = x₁ e)
    (r₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), reflOdd (x₂ e) = x₂ e)
    (r₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), reflOdd (x₃ e) = x₃ e)
    (r₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), reflOdd (x₄ e) = x₄ e)
    (g₁ : ∀ e ∈ Icc (0 : ℝ) (1 / 2000), (box1.r : ℝ) < |(thetaX ρ (x₁ e : XP ρ)).2.re|)
    (g₂ : ∀ e ∈ Icc (1 / 2000 : ℝ) (13 / 10000), (box2.r : ℝ) < |(thetaX ρ (x₂ e : XP ρ)).2.re|)
    (g₃ : ∀ e ∈ Icc (13 / 10000 : ℝ) (21 / 6250), (box3.r : ℝ) < |(thetaX ρ (x₃ e : XP ρ)).2.re|)
    (g₄ : ∀ e ∈ Icc (21 / 6250 : ℝ) (1 / 198), (box4.r : ℝ) < |(thetaX ρ (x₄ e : XP ρ)).2.re|) :
    ∃ z : ℝ → EOdd ρ, ContinuousOn z (Icc 0 (1 / 198)) ∧ IsPreconnected (z '' Icc 0 (1 / 198)) ∧
      UniqueZero (Fodd ρ 0 (parityPres 0)) (x₁ 0) (box1.r : ℝ) (z 0) ∧
      ∀ e ∈ Icc (0 : ℝ) (1 / 198), RealSolution ρ e (z e) := by
  obtain ⟨z, hc, hpc, b₁, b₂, b₃, b₄, -, -⟩ := certificate_concrete (fun e => parityPres e) x₁ x₂ x₃ x₄ X₁ X₂ X₃ X₄
    h₁ h₂ h₃ h₄ c₁ c₂ c₃ c₄ j₁₂ j₂₃ j₃₄
  refine ⟨z, hc, hpc, b₁ 0 ⟨le_rfl, by norm_num⟩, fun e he => ?_⟩
  rcases le_or_gt e (1 / 2000) with h | h
  · exact boxHyp_realSolution h₁ b₁ r₁ g₁ e ⟨he.1, h⟩
  rcases le_or_gt e (13 / 10000) with h' | h'
  · exact boxHyp_realSolution h₂ b₂ r₂ g₂ e ⟨h.le, h'⟩
  rcases le_or_gt e (21 / 6250) with h'' | h''
  · exact boxHyp_realSolution h₃ b₃ r₃ g₃ e ⟨h'.le, h''⟩
  · exact boxHyp_realSolution h₄ b₄ r₄ g₄ e ⟨h''.le, he.2⟩

end DSS.NKReal

namespace DSS.NKReal

open Metric Set DSS.NKCert DSS.NKBox DSS.NKNumbers DSS.NKStored DSS.NKCertificate DSS.NKAlgebra DSS.NKConcrete DSS.NKFinal

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **The D = ∞ zero is real**: the unique zero of `certificate_inf_final` is a `RealSolution` at `e = 0`, when the center is
fixed by the reflection. At `e = 0` the field is `E = Y²/2`, so no contraction hypothesis enters. -/
theorem certificate_inf_real (x₀ : EOdd ρ) (X : EOdd ρ →L[ℂ] EOdd ρ)
    (hr : (inf.r : ℝ) < |(thetaX ρ (x₀ : XP ρ)).2.re|)
    (hid : IdPlusFinRank X)
    (hres : ‖X (Fodd ρ 0 (parityPres 0) x₀)‖ ≤ (inf.R : ℝ))
    (hcon : ‖ContinuousLinearMap.id ℂ (EOdd ρ) - X ∘L dFodd (fun e => parityPres e) 0 x₀‖ ≤ inf.Z)
    (hcur : ∀ x ∈ closedBall x₀ (inf.r : ℝ),
      ‖X ∘L (dFodd (fun e => parityPres e) 0 x - dFodd (fun e => parityPres e) 0 x₀)‖ ≤ inf.C * ‖x - x₀‖)
    (hreal : reflOdd x₀ = x₀) :
    ∃ x ∈ closedBall x₀ (inf.r : ℝ), RealSolution ρ 0 x := by
  obtain ⟨x, ⟨hx, hx0⟩, huniq⟩ := certificate_inf_final x₀ X hr hid hres hcon hcur
  have hU : UniqueZero (Fodd ρ 0 (parityPres 0)) x₀ (inf.r : ℝ) x :=
    ⟨hx, hx0, fun y hy hy0 => huniq y ⟨hy, hy0⟩⟩
  have hsym := hU.fixed_of_sym (𝕜 := ℂ) reflOdd norm_reflOdd (fun x => Fodd_reflOdd 0 _ x) hreal
  refine ⟨x, hx, realSolution_of_fixed ⟨le_rfl, one_pos⟩ hsym hx0 (re_ne_zero_of_mem_ball hr hx) ?_⟩
  exact (existsUnique_zero ρ (thetaX ρ (x : XP ρ)).2 (thetaX ρ (x : XP ρ)).1).exists

end DSS.NKReal
