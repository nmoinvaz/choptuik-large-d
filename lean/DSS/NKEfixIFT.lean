import DSS.NKRot
import DSS.NKFieldWF
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff
import Mathlib.Analysis.Normed.Ring.Units

/-!
# The regularity of the field `E` at finite `D` (proof/A_all.md §6, "E is well defined"; proof/FORMAL.md row 73; #1329)

`NKSmoothFin.EfixReg` says: if `Y` has `WFin s k`, so has `E = Efix Y`. It is proved here from the one number of §6 that the program
checks, the contraction `q = ½‖Z₁‖‖W‖ + ‖R₁‖ < 1` of `Φ(·; Y)` at `E` (`qb ρ e 1 ‖W‖ ‖Z‖ ‖P‖ ‖E‖ 0`), by

1. `fixedpoint_graph` (abstract): `Φ : X × X → X` of class `C^∞` at `(y₀, x₀)` with `Φ(y₀, x₀) = x₀` and `‖∂_xΦ‖ < 1` has a `C^∞`
   function `g` with `x = g(y)` for every fixed point `x = Φ(y, x)` near `(y₀, x₀)` (the inverse function theorem for
   `(y, x) ↦ (y, x − Φ(y, x))`);
2. `Φ` commutes with the radius change `𝒜_ρ ⊂ 𝒜_s` and with the rotation `θ ↦ θ + t` (`rotS_Phi`), so the rotated fixed point is the
   fixed point of the rotated `Y`: `rotS t E = g(rotS t Y)` for small `t`;
3. `t ↦ rotS t Y` is `C^k` when `Y` has `WFin s k` (`contDiff_rotS_curve`), hence so is `t ↦ rotS t E`, hence `E` has the moment
   `|μ|^k` (`moment_of_contDiffAt`), hence `WFin s k`.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKAlgebra

open Filter Topology

local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

section Abstract

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℂ X] [CompleteSpace X]

/-- **Fixed points near a contracting one form a `C^∞` graph.** -/
theorem fixedpoint_graph (Φ : X × X → X) (y₀ x₀ : X) (hΦ : ContDiffAt ℂ C∞ Φ (y₀, x₀)) (hfix : Φ (y₀, x₀) = x₀)
    (hD : ‖(fderiv ℂ Φ (y₀, x₀)).comp (ContinuousLinearMap.inr ℂ X X)‖ < 1) :
    ∃ g : X → X, ContDiffAt ℂ C∞ g y₀ ∧ g y₀ = x₀ ∧ ∀ᶠ p in 𝓝 (y₀, x₀), p.2 = Φ p → p.2 = g p.1 := by
  have hn : (C∞ : WithTop ℕ∞) ≠ 0 := by simp
  set G : X × X → X × X := fun p => (p.1, p.2 - Φ p) with hG
  have hGd : ContDiffAt ℂ C∞ G (y₀, x₀) := contDiffAt_fst.prodMk (contDiffAt_snd.sub hΦ)
  have hdiff : DifferentiableAt ℂ Φ (y₀, x₀) := hΦ.differentiableAt (by simp)
  set dΦ := fderiv ℂ Φ (y₀, x₀) with hdΦ
  set D : X →L[ℂ] X := dΦ.comp (ContinuousLinearMap.inr ℂ X X) with hDdef
  set A : X →L[ℂ] X := dΦ.comp (ContinuousLinearMap.inl ℂ X X) with hAdef
  have hdsplit : ∀ k h : X, dΦ (k, h) = A k + D h := fun k h => by
    have : ((k, h) : X × X) = (k, 0) + (0, h) := by simp
    rw [this, map_add]; rfl
  set G' : X × X →L[ℂ] X × X := (ContinuousLinearMap.fst ℂ X X).prod (ContinuousLinearMap.snd ℂ X X - dΦ) with hG'
  have hGd' : HasFDerivAt G G' (y₀, x₀) :=
    (hasFDerivAt_fst (𝕜 := ℂ) (p := (y₀, x₀))).prodMk ((hasFDerivAt_snd (𝕜 := ℂ) (p := (y₀, x₀))).sub hdiff.hasFDerivAt)
  set N : X →L[ℂ] X := ↑(Units.oneSub D hD)⁻¹ with hN
  have hN1 : (1 - D).comp N = ContinuousLinearMap.id ℂ X := by
    have := Units.mul_inv (Units.oneSub D hD)
    rw [Units.val_oneSub] at this
    exact this
  have hN2 : N.comp (1 - D) = ContinuousLinearMap.id ℂ X := by
    have := Units.inv_mul (Units.oneSub D hD)
    rw [Units.val_oneSub] at this
    exact this
  set Ginv : X × X →L[ℂ] X × X := (ContinuousLinearMap.fst ℂ X X).prod
    (N.comp (ContinuousLinearMap.snd ℂ X X + A.comp (ContinuousLinearMap.fst ℂ X X))) with hGinv
  have happ1 : ∀ y : X, ((1 : X →L[ℂ] X) - D) y = y - D y := fun y => by simp
  have hl : Function.LeftInverse Ginv G' := fun p => by
    obtain ⟨k, h⟩ := p
    have e1 : N ((h - dΦ (k, h)) + A k) = h := by
      rw [hdsplit]
      have : (h - (A k + D h)) + A k = ((1 : X →L[ℂ] X) - D) h := by rw [happ1]; abel
      rw [this]
      exact congrArg (fun T => T h) hN2
    show (k, N ((h - dΦ (k, h)) + A k)) = (k, h)
    rw [e1]
  have hr : Function.RightInverse Ginv G' := fun p => by
    obtain ⟨a, b⟩ := p
    have e1 : N (b + A a) - dΦ (a, N (b + A a)) = b := by
      rw [hdsplit]
      have h1 : ((1 : X →L[ℂ] X) - D) (N (b + A a)) = b + A a := congrArg (fun T => T (b + A a)) hN1
      rw [happ1] at h1
      have : N (b + A a) - (A a + D (N (b + A a))) = (N (b + A a) - D (N (b + A a))) - A a := by abel
      rw [this, h1]; abel
    show (a, N (b + A a) - dΦ (a, N (b + A a))) = (a, b)
    rw [e1]
  let f' : (X × X) ≃L[ℂ] (X × X) := ContinuousLinearEquiv.equivOfInverse G' Ginv hl hr
  have hf' : HasFDerivAt G ((f' : (X × X) ≃L[ℂ] (X × X)) : (X × X) →L[ℂ] (X × X)) (y₀, x₀) := by
    have : ((f' : (X × X) ≃L[ℂ] (X × X)) : (X × X) →L[ℂ] (X × X)) = G' := ContinuousLinearEquiv.toContinuousLinearMap_equivOfInverse G' Ginv hl hr
    rw [this]; exact hGd'
  set φ := hGd.toOpenPartialHomeomorph G hf' hn with hφ
  have hloc : ∀ q : X × X, hGd.localInverse hf' hn q = φ.symm q := fun q => rfl
  have hG0 : G (y₀, x₀) = (y₀, 0) := by simp [hG, hfix]
  refine ⟨fun y => (hGd.localInverse hf' hn (y, 0)).2, ?_, ?_, ?_⟩
  · have h1 : ContDiffAt ℂ C∞ (hGd.localInverse hf' hn) (y₀, 0) := by
      have := hGd.to_localInverse hf' hn
      rwa [hG0] at this
    have h2 : ContDiffAt ℂ C∞ (fun y : X => (y, (0 : X))) y₀ := contDiffAt_id.prodMk contDiffAt_const
    exact contDiffAt_snd.comp y₀ (h1.comp y₀ h2)
  · have := hGd.localInverse_apply_image hf' hn
    rw [hG0] at this
    simp [this]
  · filter_upwards [φ.open_source.mem_nhds (hGd.mem_toOpenPartialHomeomorph_source hf' hn)] with p hp hpf
    have h1 : φ p = (p.1, 0) := by
      show G p = _
      simp [hG, ← hpf]
    have h2 : φ.symm (p.1, 0) = p := by rw [← h1]; exact φ.left_inv hp
    simp [hloc, h2]

end Abstract

section Phi

variable {ρ : ℝ} [Fact (0 < ρ)]

theorem contDiff_exp_S : ContDiff ℂ C∞ (NormedSpace.exp : S ρ → S ρ) :=
  contDiff_iff_contDiffAt.2 fun x => (NormedSpace.exp_analytic (𝕂 := ℂ) x).contDiffAt

/-- **`Φ` is `C^∞` jointly in `(Y, E)`** (`ω` fixed with `Re ω ≠ 0`). -/
theorem contDiff_Phi (e : ℝ) (ω : ℂ) :
    ContDiff ℂ C∞ (fun p : S ρ × S ρ => Phi ρ e ω p.1 p.2) := by
  have hY : ContDiff ℂ C∞ (fun p : S ρ × S ρ => p.1) := contDiff_fst
  have hE : ContDiff ℂ C∞ (fun p : S ρ × S ρ => p.2) := contDiff_snd
  have hc : ContDiff ℂ C∞ (fun p : S ρ × S ρ => cOf ρ p.2) := by
    unfold cOf
    exact contDiff_exp_S.comp (((1 / 2 : ℂ) • integ ρ 0).contDiff.comp hE)
  have hW : ContDiff ℂ C∞ (fun p : S ρ × S ρ => Wof ρ p.1 p.2) := hc.mul hY
  have hZ : ContDiff ℂ C∞ (fun p : S ρ × S ρ => Zof ρ ω p.1 p.2) := (Bop ρ 0 ω).contDiff.comp hW
  have hP : ContDiff ℂ C∞ (fun p : S ρ × S ρ => Pof ρ e ω p.1 p.2) := by
    unfold Pof
    exact ((hY.mul hY).add ((contDiff_const.mul (hZ.mul hZ)).const_smul (e : ℂ))).const_smul (1 / 2 : ℂ)
  unfold Phi
  exact (Hop ρ 0 e).contDiff.comp (hP.add ((contDiff_const.mul (hE.mul (hP.sub hE))).const_smul (e1 e : ℂ)))

/-- The slack `(ρ/2)δ exp((ρ/2)δ)` of `W = cY` on a ball of radius `δ` of `E`. -/
noncomputable def etaB (ρ δ : ℝ) : ℝ := ρ / 2 * δ * Real.exp (ρ / 2 * δ)

/-- **The norm of `∂_EΦ` is at most `q = ½‖Z₁‖‖W‖ + ‖R₁‖` with the norms at the point** (`K = 1`: `ω` real). It is the limit `ε → 0` of
the Lipschitz constant `qb` of `lip_Phi` on the ball of radius `ε` about `E`. -/
theorem norm_fderiv_Phi_le {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) (Y E : S ρ) :
    ‖fderiv ℂ (Phi ρ e (ω : ℂ) Y) E‖ ≤
      qb ρ e 1 ‖Wof ρ Y E‖ ‖Zof ρ (ω : ℂ) Y E‖ ‖Pof ρ e (ω : ℂ) Y E‖ ‖E‖ 0 := by
  have hρ := Fact.out (p := 0 < ρ)
  set W0 := ‖Wof ρ Y E‖ with hW0
  set Z0 := ‖Zof ρ (ω : ℂ) Y E‖ with hZ0
  set P0 := ‖Pof ρ e (ω : ℂ) Y E‖ with hP0
  set E0 := ‖E‖ with hE0
  have hB : ‖Bop ρ 0 (ω : ℂ)‖ ≤ 1 / ρ := norm_Bop_real_le ρ 0 hω
  let Δ : ℝ → ℝ := fun δ => 1 / ρ * (W0 * etaB ρ δ)
  let q : ℝ → ℝ := fun δ => qb ρ e 1 (W0 + W0 * etaB ρ δ) (Z0 + Δ δ) (P0 + 1 / 2 * e * ρ * (2 * Z0 + Δ δ) * Δ δ) (E0 + δ) δ
  have hq0 : q 0 = qb ρ e 1 W0 Z0 P0 E0 0 := by simp [q, Δ, etaB]
  have hqc : Continuous q := by
    simp only [q, Δ, etaB, qb]
    fun_prop
  have hbound : ∀ δ : ℝ, 0 < δ → ‖fderiv ℂ (Phi ρ e (ω : ℂ) Y) E‖ ≤ q δ := by
    intro δ hδ
    have hη : 0 ≤ etaB ρ δ := by unfold etaB; positivity
    have hΔ : 0 ≤ Δ δ := by simp only [Δ]; positivity
    have hW : ∀ E' ∈ Metric.closedBall E δ, ‖Wof ρ Y E'‖ ≤ W0 + W0 * etaB ρ δ := fun E' hE' => by
      have h1 := norm_Wof_sub_le Y E' E (d := δ) (by simpa [dist_eq_norm] using hE')
      have h2 : ‖Wof ρ Y E'‖ ≤ ‖Wof ρ Y E' - Wof ρ Y E‖ + ‖Wof ρ Y E‖ := by
        simpa using norm_add_le (Wof ρ Y E' - Wof ρ Y E) (Wof ρ Y E)
      unfold etaB at *
      nlinarith
    have hZd : ∀ E' ∈ Metric.closedBall E δ, ‖Zof ρ (ω : ℂ) Y E' - Zof ρ (ω : ℂ) Y E‖ ≤ Δ δ := fun E' hE' => by
      have h1 := norm_Wof_sub_le Y E' E (d := δ) (by simpa [dist_eq_norm] using hE')
      have h2 : Zof ρ (ω : ℂ) Y E' - Zof ρ (ω : ℂ) Y E = Bop ρ 0 (ω : ℂ) (Wof ρ Y E' - Wof ρ Y E) := by
        unfold Zof; rw [map_sub]
      rw [h2]
      refine (ContinuousLinearMap.le_opNorm _ _).trans ?_
      calc ‖Bop ρ 0 (ω : ℂ)‖ * ‖Wof ρ Y E' - Wof ρ Y E‖ ≤ 1 / ρ * (W0 * etaB ρ δ) :=
            mul_le_mul hB (by unfold etaB at *; simpa using h1) (norm_nonneg _) (by positivity)
        _ = Δ δ := rfl
    have hZ : ∀ E' ∈ Metric.closedBall E δ, ‖Zof ρ (ω : ℂ) Y E'‖ ≤ Z0 + Δ δ := fun E' hE' => by
      have := norm_add_le (Zof ρ (ω : ℂ) Y E' - Zof ρ (ω : ℂ) Y E) (Zof ρ (ω : ℂ) Y E)
      have h3 := hZd E' hE'
      simp only [sub_add_cancel] at this
      linarith
    have hP : ∀ E' ∈ Metric.closedBall E δ, ‖Pof ρ e (ω : ℂ) Y E'‖ ≤ P0 + 1 / 2 * e * ρ * (2 * Z0 + Δ δ) * Δ δ := fun E' hE' => by
      have h1 := Pof_sub e (ω : ℂ) Y E' E
      have h2 : ‖Pof ρ e (ω : ℂ) Y E' - Pof ρ e (ω : ℂ) Y E‖ ≤ 1 / 2 * e * ρ * (2 * Z0 + Δ δ) * Δ δ := by
        rw [h1, norm_smul, norm_real_smul, abs_of_nonneg he.1]
        simp only [norm_div, norm_one, Complex.norm_ofNat]
        have hz1 := hZ E' hE'
        have hz2 := hZd E' hE'
        have hn : ‖(Zof ρ (ω : ℂ) Y E' + Zof ρ (ω : ℂ) Y E) * (Zof ρ (ω : ℂ) Y E' - Zof ρ (ω : ℂ) Y E)‖ ≤
            (2 * Z0 + Δ δ) * Δ δ := by
          refine (norm_mul_le _ _).trans (mul_le_mul ?_ hz2 (norm_nonneg _) (by positivity))
          have := norm_add_le (Zof ρ (ω : ℂ) Y E') (Zof ρ (ω : ℂ) Y E)
          linarith
        have hu := norm_uEl_mul_le (ρ := ρ) ((Zof ρ (ω : ℂ) Y E' + Zof ρ (ω : ℂ) Y E) * (Zof ρ (ω : ℂ) Y E' - Zof ρ (ω : ℂ) Y E))
        calc 1 / 2 * (e * ‖uEl ρ * ((Zof ρ (ω : ℂ) Y E' + Zof ρ (ω : ℂ) Y E) * (Zof ρ (ω : ℂ) Y E' - Zof ρ (ω : ℂ) Y E))‖)
            ≤ 1 / 2 * (e * (ρ * ((2 * Z0 + Δ δ) * Δ δ))) :=
              mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (hu.trans (mul_le_mul_of_nonneg_left hn hρ.le)) he.1)
                (by norm_num)
          _ = 1 / 2 * e * ρ * (2 * Z0 + Δ δ) * Δ δ := by ring
      have h3 := norm_add_le (Pof ρ e (ω : ℂ) Y E' - Pof ρ e (ω : ℂ) Y E) (Pof ρ e (ω : ℂ) Y E)
      simp only [sub_add_cancel] at h3
      linarith
    have hEb : ∀ E' ∈ Metric.closedBall E δ, ‖E'‖ ≤ E0 + δ := fun E' hE' => by
      have := norm_add_le (E' - E) E
      simp only [sub_add_cancel] at this
      have h4 : ‖E' - E‖ ≤ δ := by simpa [dist_eq_norm] using hE'
      linarith
    have hlip := lip_Phi he hδ.le hB hW hZ hP hEb
    have hqnn : 0 ≤ q δ := by
      have := hlip E (Metric.mem_closedBall_self hδ.le) E (Metric.mem_closedBall_self hδ.le)
      simp only [sub_self, norm_zero, mul_zero, le_refl] at this
      -- nonnegativity of qb from nonnegative arguments
      have hW' : 0 ≤ W0 + W0 * etaB ρ δ := by positivity
      have hZ' : 0 ≤ Z0 + Δ δ := by positivity
      have hP' : 0 ≤ P0 + 1 / 2 * e * ρ * (2 * Z0 + Δ δ) * Δ δ := by
        have := he.1; positivity
      have hE' : 0 ≤ E0 + δ := by positivity
      have h0 := e1_nonneg he
      simp only [q, qb]
      have := he.1
      positivity
    have hL : LipschitzOnWith ⟨q δ, hqnn⟩ (Phi ρ e (ω : ℂ) Y) (Metric.closedBall E δ) :=
      LipschitzOnWith.of_dist_le_mul fun a ha b hb => by
        rw [dist_eq_norm, dist_eq_norm]
        exact hlip a ha b hb
    exact norm_fderiv_le_of_lipschitzOn ℂ (Metric.closedBall_mem_nhds E hδ) hL
  have hlim : Filter.Tendsto q (𝓝[>] 0) (𝓝 (q 0)) := (hqc.tendsto 0).mono_left nhdsWithin_le_nhds
  have hev : ∀ᶠ δ in 𝓝[>] (0 : ℝ), ‖fderiv ℂ (Phi ρ e (ω : ℂ) Y) E‖ ≤ q δ :=
    eventually_nhdsWithin_of_forall fun δ hδ => hbound δ hδ
  have := ge_of_tendsto hlim hev
  rw [hq0] at this
  exact this

end Phi

section Transfer

variable {ρ s : ℝ} [Fact (0 < ρ)] [Fact (0 < s)]

theorem embR_uEl (hs : s ≤ ρ) : embR hs (uEl ρ) = uEl s :=
  Alg.ext_coef fun q => by
    rw [coef_embR]
    unfold uEl
    simp only [Alg.coef_coe, Fin1.cf_single]

theorem embR_Hop (hs : s ≤ ρ) {e : ℝ} (he : 0 ≤ e ∧ e < 1) (f : S ρ) : embR hs (Hop ρ 0 e f) = Hop s 0 e (embR hs f) :=
  Alg.ext_coef fun ⟨j, μ⟩ => by
    rw [coef_embR, coef_Hop ρ 0 e he, coef_Hop s 0 e he, coef_embR]

theorem embR_Wof (hs : s ≤ ρ) (Y E : S ρ) : embR hs (Wof ρ Y E) = Wof s (embR hs Y) (embR hs E) := by
  unfold Wof; rw [map_mul, embR_cOf]

theorem embR_Zof (hs : s ≤ ρ) {ω : ℂ} (hω : ω.re ≠ 0) (Y E : S ρ) :
    embR hs (Zof ρ ω Y E) = Zof s ω (embR hs Y) (embR hs E) := by
  unfold Zof; rw [embR_Bop hs hω, embR_Wof]

theorem embR_Pof (hs : s ≤ ρ) {ω : ℂ} (hω : ω.re ≠ 0) (e : ℝ) (Y E : S ρ) :
    embR hs (Pof ρ e ω Y E) = Pof s e ω (embR hs Y) (embR hs E) := by
  unfold Pof
  rw [embR_smul, map_add, map_mul, embR_smul, map_mul, map_mul, embR_uEl, embR_Zof hs hω]

theorem embR_Phi (hs : s ≤ ρ) {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℂ} (hω : ω.re ≠ 0) (Y E : S ρ) :
    embR hs (Phi ρ e ω Y E) = Phi s e ω (embR hs Y) (embR hs E) := by
  unfold Phi
  rw [embR_Hop hs he, map_add, embR_smul, map_mul, embR_uEl, map_mul, map_sub, embR_Pof hs hω]

theorem norm_embR_le (hs : s ≤ ρ) (f : S ρ) : ‖embR hs f‖ ≤ ‖f‖ := Alg.norm_emb_le (wt_radius_le hs 0) f

theorem qb_zero_mono {s ρ e K Wb Zb Pb Eb Wb' Zb' Pb' Eb' : ℝ} (hs : 0 < s) (hsρ : s ≤ ρ) (he : 0 ≤ e ∧ e < 1) (hK : 0 ≤ K)
    (hW : Wb' ≤ Wb) (hZ : Zb' ≤ Zb) (hP : Pb' ≤ Pb) (hE : Eb' ≤ Eb) (hW0 : 0 ≤ Wb') (hZ0 : 0 ≤ Zb') (hP0 : 0 ≤ Pb')
    (hE0 : 0 ≤ Eb') : qb s e K Wb' Zb' Pb' Eb' 0 ≤ qb ρ e K Wb Zb Pb Eb 0 := by
  have h1 := e1_nonneg he
  have he0 := he.1
  have hρ : 0 ≤ ρ := hs.le.trans hsρ
  unfold qb
  simp only [mul_zero, Real.exp_zero, mul_one]
  generalize e1 e = a at h1 ⊢
  have hEb : 0 ≤ Eb := hE0.trans hE
  have hZb : 0 ≤ Zb := hZ0.trans hZ
  have hWb : 0 ≤ Wb := hW0.trans hW
  have hPb : 0 ≤ Pb := hP0.trans hP
  gcongr

theorem wfin_mono_k {s : ℝ} [Fact (0 < s)] {f : S ρ} {j k : ℕ} (hjk : j ≤ k) (h : WFin s k f) : WFin s j f := by
  have hs : 0 < s := Fact.out
  refine Summable.of_nonneg_of_le (fun p => ?_) (fun p => ?_) h
  · have := (Weight.pos (w := wt s j) p); positivity
  · refine mul_le_mul_of_nonneg_left ?_ (norm_nonneg _)
    simp only [wt_apply]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_right₀ (by linarith [abs_nonneg (p.2 : ℝ)]) hjk) (pow_nonneg hs.le _)

theorem wfin_embR (hs : s ≤ ρ) {f : S ρ} {k : ℕ} : WFin s k (embR hs f) ↔ WFin s k f := by
  unfold WFin
  simp only [coef_embR]

/-- **The regularity of `E`**: a fixed point `E` of `Φ(·; Y)` at which `qb ρ e 1 ‖W‖ ‖Z‖ ‖P‖ ‖E‖ 0 < 1` (the program's `q = ½‖Z₁‖‖W‖ + ‖R₁‖`,
nk_point.py `Norms`) is as regular as `Y`: `EfixReg`. -/
theorem efixReg_of_contraction {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ}
    (hex : ∃ E, E = Phi ρ e (ω : ℂ) Y E)
    (hq : qb ρ e 1 ‖Wof ρ Y (Efix ρ e (ω : ℂ) Y)‖ ‖Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖
      ‖Pof ρ e (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖ ‖Efix ρ e (ω : ℂ) Y‖ 0 < 1) :
    EfixReg e (ω : ℂ) Y := by
  intro s hs hsρ k hY
  have : Fact (0 < s) := ⟨hs⟩
  have hωre : (ω : ℂ).re ≠ 0 := by simpa using hω
  have hsρ' : s ≤ ρ := hsρ.le
  set E := Efix ρ e (ω : ℂ) Y with hEdef
  have hE : E = Phi ρ e (ω : ℂ) Y E := Efix_spec ρ e (ω : ℂ) Y (existsUnique_of_exists e (ω : ℂ) Y hex)
  set Ys := embR hsρ' Y with hYs
  set Es := embR hsρ' E with hEs
  have hEsfix : Es = Phi s e (ω : ℂ) Ys Es := by
    rw [hEs, hYs]; conv_lhs => rw [hE]
    exact embR_Phi hsρ' he hωre Y E
  -- the contraction at radius `s`
  have hD : ‖fderiv ℂ (Phi s e (ω : ℂ) Ys) Es‖ < 1 := by
    refine lt_of_le_of_lt (norm_fderiv_Phi_le he hω Ys Es) (lt_of_le_of_lt ?_ hq)
    rw [hEs, hYs, ← embR_Wof hsρ', ← embR_Zof hsρ' hωre, ← embR_Pof hsρ' hωre]
    exact qb_zero_mono hs hsρ' he zero_le_one (norm_embR_le hsρ' _) (norm_embR_le hsρ' _) (norm_embR_le hsρ' _)
      (norm_embR_le hsρ' _) (norm_nonneg _) (norm_nonneg _) (norm_nonneg _) (norm_nonneg _)
  set PH : S s × S s → S s := fun p => Phi s e (ω : ℂ) p.1 p.2 with hPH
  have hΦd : ContDiff ℂ C∞ PH := contDiff_Phi e (ω : ℂ)
  have hpart : (fderiv ℂ PH (Ys, Es)).comp (ContinuousLinearMap.inr ℂ (S s) (S s)) = fderiv ℂ (Phi s e (ω : ℂ) Ys) Es := by
    have h1 : HasFDerivAt PH (fderiv ℂ PH (Ys, Es)) (Ys, Es) := (hΦd.differentiable (by simp) (Ys, Es)).hasFDerivAt
    have h2 := h1.comp Es (hasFDerivAt_prodMk_right (𝕜 := ℂ) Ys Es)
    exact h2.fderiv.symm
  obtain ⟨g, hg, hg0, hgraph⟩ := fixedpoint_graph PH Ys Es hΦd.contDiffAt hEsfix.symm (by rw [hpart]; exact hD)
  -- the rotated fixed point is the fixed point of the rotated `Y`
  have hcont : Tendsto (fun t : ℝ => (rotS t Ys, rotS t Es)) (𝓝 0) (𝓝 (Ys, Es)) := by
    have h1 := (continuous_rotS_curve Ys).prodMk (continuous_rotS_curve Es)
    have := h1.tendsto 0
    simpa [rotS_zero] using this
  have hev : ∀ᶠ t in 𝓝 (0 : ℝ), rotS t Es = g (rotS t Ys) := by
    filter_upwards [hcont.eventually hgraph] with t ht
    refine ht ?_
    show rotS t Es = Phi s e (ω : ℂ) (rotS t Ys) (rotS t Es)
    rw [← rotS_Phi t he hωre, ← hEsfix]
  -- smoothness of the curve of `Y`
  have hYk : ∀ j : ℕ, (j : ℕ∞) ≤ k → WFin s j Ys := fun j hj =>
    (wfin_embR hsρ').2 (wfin_mono_k (by exact_mod_cast hj) hY)
  have hcurveY : ContDiff ℝ (k : ℕ∞) (fun t : ℝ => rotS t Ys) := contDiff_rotS_curve Ys k hYk
  have hgk : ContDiffAt ℝ (k : ℕ∞) g Ys :=
    (hg.restrict_scalars ℝ).of_le (by exact_mod_cast le_top)
  have hgY : ContDiffAt ℝ (k : ℕ∞) (fun t : ℝ => g (rotS t Ys)) 0 := by
    have h0 : rotS 0 Ys = Ys := rotS_zero Ys
    have hg' : ContDiffAt ℝ (k : ℕ∞) g (rotS 0 Ys) := by rw [h0]; exact hgk
    exact hg'.comp 0 hcurveY.contDiffAt
  have hE' : ContDiffAt ℝ (k : ℕ∞) (fun t : ℝ => rotS t Es) 0 :=
    hgY.congr_of_eventuallyEq hev
  have hmom := moment_of_contDiffAt Es (k := k) (by exact_mod_cast hE')
  exact (wfin_embR hsρ').1 (wfin_of_moment hmom)

/-- **`q ≤ q'` from the numbers**: the program's norms of the fields at the zero, `‖W‖ ≤ Wb` etc. with `qb ρ e K Wb Zb Pb Eb ε ≤ q < 1`
(`K ≥ 1`, `ε ≥ 0`), give the `q` of `efixReg_of_contraction`. -/
theorem qb_point_lt_one {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℂ} {Y E : S ρ} {K Wb Zb Pb Eb ε q : ℝ} (hK : 1 ≤ K) (hε : 0 ≤ ε)
    (hqb : qb ρ e K Wb Zb Pb Eb ε ≤ q) (hq : q < 1) (hW : ‖Wof ρ Y E‖ ≤ Wb) (hZ : ‖Zof ρ ω Y E‖ ≤ Zb)
    (hP : ‖Pof ρ e ω Y E‖ ≤ Pb) (hE : ‖E‖ ≤ Eb) : qb ρ e 1 ‖Wof ρ Y E‖ ‖Zof ρ ω Y E‖ ‖Pof ρ e ω Y E‖ ‖E‖ 0 < 1 := by
  have hρ := Fact.out (p := 0 < ρ)
  have h1 := e1_nonneg he
  have he0 := he.1
  have hW0 := norm_nonneg (Wof ρ Y E)
  have hZ0 := norm_nonneg (Zof ρ ω Y E)
  have hP0 := norm_nonneg (Pof ρ e ω Y E)
  have hE0 := norm_nonneg E
  have hWb : 0 ≤ Wb := hW0.trans hW
  have hZb : 0 ≤ Zb := hZ0.trans hZ
  have hEb : 0 ≤ Eb := hE0.trans hE
  have hexp : 1 ≤ Real.exp (ρ * ε) := Real.one_le_exp (by positivity)
  refine lt_of_le_of_lt (le_trans ?_ hqb) hq
  unfold qb
  simp only [mul_zero, Real.exp_zero, mul_one]
  generalize e1 e = a at h1 ⊢
  have hK' : 1 ≤ K * Real.exp (ρ * ε) := one_le_mul_of_one_le_of_one_le hK hexp
  have hZW : ‖Zof ρ ω Y E‖ * ‖Wof ρ Y E‖ ≤ (K * Real.exp (ρ * ε)) * Zb * Wb := by
    calc ‖Zof ρ ω Y E‖ * ‖Wof ρ Y E‖ ≤ Zb * Wb := mul_le_mul hZ hW hW0 hZb
      _ ≤ (K * Real.exp (ρ * ε)) * (Zb * Wb) := le_mul_of_one_le_left (mul_nonneg hZb hWb) hK'
      _ = (K * Real.exp (ρ * ε)) * Zb * Wb := by ring
  have l1 : (1 + a * ρ * ‖E‖) * (1 / 2 * e * ρ * ‖Zof ρ ω Y E‖ * ‖Wof ρ Y E‖) =
      (1 + a * ρ * ‖E‖) * (1 / 2 * e * ρ * (‖Zof ρ ω Y E‖ * ‖Wof ρ Y E‖)) := by ring
  have l2 : (1 + a * ρ * Eb) * (1 / 2 * e * ρ * K * Real.exp (ρ * ε) * Zb * Wb) =
      (1 + a * ρ * Eb) * (1 / 2 * e * ρ * ((K * Real.exp (ρ * ε)) * Zb * Wb)) := by ring
  rw [l1, l2]
  have hρ0 := hρ.le
  gcongr

end Transfer

section Final

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- **A zero at finite `D` has every weight at every interior radius**, from `q < 1` at the zero. -/
theorem regFin_of_zero_q {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} (hω : ω ≠ 0) {Y : S ρ}
    (hz : (Fmap ρ e (Y, (ω : ℂ))).1 = 0) (hex : ∃ E, E = Phi ρ e (ω : ℂ) Y E)
    (hq : qb ρ e 1 ‖Wof ρ Y (Efix ρ e (ω : ℂ) Y)‖ ‖Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖
      ‖Pof ρ e (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖ ‖Efix ρ e (ω : ℂ) Y‖ 0 < 1) :
    ∀ s : ℝ, 0 < s → s < ρ → ∀ k : ℕ, WFin s k Y :=
  regFin_of_zero he.1 hω hz (efixReg_of_contraction he hω hex hq)

/-- **A real solution at finite `D` is `C^∞` in `(u, θ)` for `|u| < s < ρ`**, `y, E, c, z, cz`: from the program's `q < 1` at the zero
(`hq`; the existence of the field `E`, `hex`, is `FieldWF`). -/
theorem smooth_realSolution_q {e : ℝ} (he : 0 ≤ e ∧ e < 1) {x : EOdd ρ} (h : RealSolution ρ e x)
    (hz : Fodd ρ e (parityPres e) x = 0)
    (hq : ∀ (ω : ℝ) (Y : S ρ), ω ≠ 0 → thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) →
      (∃ E, E = Phi ρ e (ω : ℂ) Y E) ∧
        qb ρ e 1 ‖Wof ρ Y (Efix ρ e (ω : ℂ) Y)‖ ‖Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖
          ‖Pof ρ e (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖ ‖Efix ρ e (ω : ℂ) Y‖ 0 < 1) :
    ∃ (ω : ℝ) (Y : S ρ), ω ≠ 0 ∧ thetaX ρ (x : XP ρ) = (Y, (ω : ℂ)) ∧ ∀ s : ℝ, 0 < s → s < ρ →
      ∀ f ∈ ({Y, Efix ρ e (ω : ℂ) Y, cOf ρ (Efix ρ e (ω : ℂ) Y), Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y),
        Gof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)} : Set (S ρ)),
        (∀ k : ℕ, WFin s k f) ∧ ContDiffOn ℝ C∞ (fun q : ℝ × ℝ => (evT (q.1 : ℂ) q.2 f).re) {q : ℝ × ℝ | |q.1| < s} :=
  smooth_realSolution he.1 h hz fun ω Y hω hx => efixReg_of_contraction he hω (hq ω Y hω hx).1 (hq ω Y hω hx).2

/-- **From the numbers of `FieldNumsAt` to the `q` of the zero**: if `Φ(E₁; Y) − E₁` is smaller than `(1 − q) ε₁`, the norms of `W, Z, P, E` are
at most `Wb, Zb, Pb, Eb` on the ball of `E₁` and `qb ρ e K Wb Zb Pb Eb ε₁ ≤ q < 1` with `1 ≤ K`, `‖B(ω)‖ ≤ K/ρ`, then the field `E` exists
and `qb ρ e 1 ‖W‖ ‖Z‖ ‖P‖ ‖E‖ 0 < 1` at `E = Efix` (the hypothesis of `efixReg_of_contraction`). -/
theorem zero_q_of_numbers {e : ℝ} (he : 0 ≤ e ∧ e < 1) {ω : ℝ} {Y E₁ : S ρ} {ε₁ K Wb Zb Pb Eb q : ℝ} (hε : 0 < ε₁) (hK : 1 ≤ K)
    (hq0 : 0 ≤ q) (hq : q < 1) (hqb : qb ρ e K Wb Zb Pb Eb ε₁ ≤ q) (hB : ‖Bop ρ 0 (ω : ℂ)‖ ≤ K / ρ)
    (hW : ∀ E ∈ Metric.closedBall E₁ ε₁, ‖Wof ρ Y E‖ ≤ Wb) (hZ : ∀ E ∈ Metric.closedBall E₁ ε₁, ‖Zof ρ (ω : ℂ) Y E‖ ≤ Zb)
    (hP : ∀ E ∈ Metric.closedBall E₁ ε₁, ‖Pof ρ e (ω : ℂ) Y E‖ ≤ Pb) (hE : ∀ E ∈ Metric.closedBall E₁ ε₁, ‖E‖ ≤ Eb)
    (hres : ‖Phi ρ e (ω : ℂ) Y E₁ - E₁‖ < (1 - q) * ε₁) :
    (∃ E, E = Phi ρ e (ω : ℂ) Y E) ∧
      qb ρ e 1 ‖Wof ρ Y (Efix ρ e (ω : ℂ) Y)‖ ‖Zof ρ (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖ ‖Pof ρ e (ω : ℂ) Y (Efix ρ e (ω : ℂ) Y)‖
        ‖Efix ρ e (ω : ℂ) Y‖ 0 < 1 := by
  have hlip := lip_Phi he hε.le hB hW hZ hP hE
  have hlip' : ∀ E ∈ Metric.closedBall E₁ ε₁, ∀ E' ∈ Metric.closedBall E₁ ε₁,
      ‖Phi ρ e (ω : ℂ) Y E - Phi ρ e (ω : ℂ) Y E'‖ ≤ q * ‖E - E'‖ := fun E hE E' hE' =>
    (hlip E hE E' hE').trans (mul_le_mul_of_nonneg_right hqb (norm_nonneg _))
  set Φ := Phi ρ e (ω : ℂ) Y with hΦ
  have hmap : Set.MapsTo Φ (Metric.closedBall E₁ ε₁) (Metric.closedBall E₁ ε₁) := fun E hE' => by
    rw [Metric.mem_closedBall, dist_eq_norm]
    have h1 := hlip' E hE' E₁ (Metric.mem_closedBall_self hε.le)
    have h2 : ‖E - E₁‖ ≤ ε₁ := by simpa [dist_eq_norm] using Metric.mem_closedBall.1 hE'
    calc ‖Φ E - E₁‖ = ‖(Φ E - Φ E₁) + (Φ E₁ - E₁)‖ := by congr 1; abel
      _ ≤ ‖Φ E - Φ E₁‖ + ‖Φ E₁ - E₁‖ := norm_add_le _ _
      _ ≤ q * ε₁ + (1 - q) * ε₁ := add_le_add (h1.trans (mul_le_mul_of_nonneg_left h2 hq0)) hres.le
      _ = ε₁ := by ring
  have hL : LipschitzOnWith q.toNNReal Φ (Metric.closedBall E₁ ε₁) := by
    refine LipschitzOnWith.of_dist_le_mul fun E hE' E' hE'' => ?_
    rw [dist_eq_norm, dist_eq_norm, Real.coe_toNNReal q hq0]
    exact hlip' E hE' E' hE''
  obtain ⟨E₀, hE₀, hfix⟩ := exists_fix_of_contr (by rwa [Real.coe_toNNReal q hq0]) hε ω Y hmap hL
  have hex : ∃ E, E = Phi ρ e (ω : ℂ) Y E := ⟨E₀, hfix⟩
  have hEf : Efix ρ e (ω : ℂ) Y = E₀ := Efix_eq ρ e (ω : ℂ) Y E₀ (existsUnique_of_exists e (ω : ℂ) Y hex) hfix
  refine ⟨hex, ?_⟩
  rw [hEf]
  exact qb_point_lt_one he hK hε.le hqb hq (hW E₀ hE₀) (hZ E₀ hE₀) (hP E₀ hE₀) (hE E₀ hE₀)

end Final

end DSS.NKAlgebra
