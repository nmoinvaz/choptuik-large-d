import DSS.NKRot
import DSS.NKFieldWF
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff
import Mathlib.Analysis.Normed.Ring.Units

/-!
# The regularity of the field `E` at finite `D` (proof/A_all.md §6, "E is well defined"; proof/FORMAL.md row 74; #1329)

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

end DSS.NKAlgebra
