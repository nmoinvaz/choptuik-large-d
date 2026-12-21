import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.MeasureTheory.Integral.DominatedConvergence
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Algebra.Algebra.Subalgebra.Basic
import DSS.SuperCrit
import Mathlib.Analysis.Calculus.ContDiff.Comp
import Mathlib.Analysis.Calculus.ContDiff.Operations

open MeasureTheory Set Metric Filter Topology PowerSeries
open scoped ContDiff PowerSeries

universe u

namespace DSS.SuperCrit

/-- Differentiation under the integral sign at every order over the fixed interval [0, 1]. -/
theorem contDiff_integral_unit {H : Type u} [NormedAddCommGroup H] [NormedSpace ℝ H] [ProperSpace H] (n : ℕ) :
    ∀ {E : Type u} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E] (F : H → ℝ → E),
      ContDiff ℝ n (Function.uncurry F) → ContDiff ℝ n (fun x => ∫ t in (0 : ℝ)..1, F x t) := by
  induction n with
  | zero =>
    intro E _ _ _ F hF
    have hc : Continuous (Function.uncurry F) := by simpa using hF.continuous
    have := intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (μ := volume) hc 0 1
    simp [contDiff_zero] at this ⊢
    exact this
  | succ n ih =>
    intro E _ _ _ F hF
    have hcast : (((n + 1 : ℕ) : WithTop ℕ∞)) = (n : WithTop ℕ∞) + 1 := by norm_cast
    rw [hcast] at hF ⊢
    have hF1 : ContDiff ℝ 1 (Function.uncurry F) := hF.of_le (by
      have : (0 : WithTop ℕ∞) ≤ n := by exact_mod_cast Nat.zero_le n
      simp)
    have hdf : ContDiff ℝ n (fderiv ℝ (Function.uncurry F)) := (contDiff_succ_iff_fderiv.mp hF).2.2
    have hc : Continuous (Function.uncurry F) := hF1.continuous
    have hdiff : Differentiable ℝ (Function.uncurry F) := hF1.differentiable (by simp)
    let F' : H → ℝ → (H →L[ℝ] E) := fun x t =>
      (fderiv ℝ (Function.uncurry F) (x, t)).comp (ContinuousLinearMap.inl ℝ H ℝ)
    have hF' : ContDiff ℝ n (Function.uncurry F') := by
      exact ContDiff.clm_comp hdf (contDiff_const (c := ContinuousLinearMap.inl ℝ H ℝ))
    have hderiv : ∀ x₀ : H, HasFDerivAt (fun x => ∫ t in (0 : ℝ)..1, F x t) (∫ t in (0 : ℝ)..1, F' x₀ t) x₀ := by
      intro x₀
      have hK : IsCompact (closedBall x₀ 1 ×ˢ Icc (0 : ℝ) 1) := (isCompact_closedBall x₀ 1).prod isCompact_Icc
      have hcont' : Continuous (Function.uncurry F') := hF'.continuous
      obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn (f := Function.uncurry F') hcont'.continuousOn
      refine hasFDerivAt_integral_of_dominated_of_fderiv_le'' (a := 0) (b := 1) (bound := fun _ => C)
        (ball_mem_nhds x₀ one_pos) ?_ ?_ ?_ ?_ ?_ ?_
      · exact Eventually.of_forall fun x =>
          ((hc.comp (Continuous.prodMk_right x)).aestronglyMeasurable)
      · exact (hc.comp (Continuous.prodMk_right x₀)).intervalIntegrable _ _
      · exact ((hcont'.comp (Continuous.prodMk_right x₀)).aestronglyMeasurable)
      · refine (ae_restrict_iff' measurableSet_uIoc).mpr (Eventually.of_forall fun t ht x hx => ?_)
        rw [uIoc_of_le zero_le_one] at ht
        exact hC (x, t) ⟨mem_closedBall.mpr hx.out.le, Ioc_subset_Icc_self ht⟩
      · exact intervalIntegrable_const
      · refine (ae_restrict_iff' measurableSet_uIoc).mpr (Eventually.of_forall fun t _ x _ => ?_)
        have h1 : HasFDerivAt (Function.uncurry F) (fderiv ℝ (Function.uncurry F) (x, t)) (x, t) :=
          (hdiff (x, t)).hasFDerivAt
        exact HasFDerivAt.comp (f := fun e : H => (e, t)) x h1 (hasFDerivAt_prodMk_left x t)
    have hfd : fderiv ℝ (fun x => ∫ t in (0 : ℝ)..1, F x t) = fun x => ∫ t in (0 : ℝ)..1, F' x t :=
      funext fun x => (hderiv x).fderiv
    refine contDiff_succ_iff_fderiv.mpr ⟨fun x => (hderiv x).differentiableAt, fun h => ?_, ?_⟩
    · exact absurd h (by simp)
    · rw [hfd]; exact ih F' hF'


/-! ### The smooth instance

R is the ring of C^∞ functions of (s, τ) ∈ ℝ², with z = eˢ (so z > 0 is all of it) and τ ∈ ℝ. -/

noncomputable section

/-- The C^∞ functions on ℝ², a ℚ-algebra of functions. -/
def SmoothR : Subalgebra ℚ (ℝ × ℝ → ℝ) where
  carrier := {f | ContDiff ℝ ∞ f}
  mul_mem' := fun {a b} (ha : ContDiff ℝ ∞ a) (hb : ContDiff ℝ ∞ b) => ContDiff.mul ha hb
  add_mem' := fun {a b} (ha : ContDiff ℝ ∞ a) (hb : ContDiff ℝ ∞ b) => ContDiff.add ha hb
  algebraMap_mem' := fun q => by
    show ContDiff ℝ ∞ (algebraMap ℚ (ℝ × ℝ → ℝ) q)
    exact contDiff_const

theorem SmoothR.contDiff (f : SmoothR) : ContDiff ℝ ∞ f.1 := f.2

/-- An element of `SmoothR` from a smooth function. -/
def sm (f : ℝ × ℝ → ℝ) (h : ContDiff ℝ ∞ f) : SmoothR := ⟨f, h⟩

/-- The directional derivative along v, times a smooth weight, as a derivation. -/
def smoothDer (w : ℝ × ℝ → ℝ) (hw : ContDiff ℝ ∞ w) (v : ℝ × ℝ) : Derivation ℚ SmoothR SmoothR :=
  Derivation.mk'
    { toFun := fun f => ⟨fun p => w p * fderiv ℝ f.1 p v,
        hw.mul (((SmoothR.contDiff f).fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const)⟩
      map_add' := fun f g => by
        apply Subtype.ext; funext p
        have hf := ((SmoothR.contDiff f).differentiable (by simp)) p
        have hg := ((SmoothR.contDiff g).differentiable (by simp)) p
        show w p * fderiv ℝ (f.1 + g.1) p v = w p * fderiv ℝ f.1 p v + w p * fderiv ℝ g.1 p v
        rw [fderiv_add hf hg]; simp [mul_add]
      map_smul' := fun q f => by
        apply Subtype.ext; funext p
        have hf := ((SmoothR.contDiff f).differentiable (by simp)) p
        show w p * fderiv ℝ ((q : ℝ) • f.1) p v = (q : ℝ) * (w p * fderiv ℝ f.1 p v)
        rw [fderiv_const_smul hf]; simp; ring }
    (fun f g => by
      apply Subtype.ext; funext p
      have hf := ((SmoothR.contDiff f).differentiable (by simp)) p
      have hg := ((SmoothR.contDiff g).differentiable (by simp)) p
      show w p * fderiv ℝ (f.1 * g.1) p v = f.1 p * (w p * fderiv ℝ g.1 p v) + g.1 p * (w p * fderiv ℝ f.1 p v)
      rw [fderiv_mul hf hg]; simp; ring)

theorem hasDerivAt_s {f : ℝ × ℝ → ℝ} (hf : ContDiff ℝ ∞ f) (p : ℝ × ℝ) :
    HasDerivAt (fun s => f (s, p.2)) (fderiv ℝ f p (1, 0)) p.1 := by
  have h1 : HasFDerivAt f (fderiv ℝ f p) (p.1, p.2) := ((hf.differentiable (by simp)) p).hasFDerivAt
  have h2 : HasDerivAt (fun s : ℝ => (s, p.2)) ((1 : ℝ), (0 : ℝ)) p.1 :=
    (hasDerivAt_id p.1).prodMk (hasDerivAt_const p.1 p.2)
  exact h1.comp_hasDerivAt p.1 h2

/-- The antiderivative ∫₀ˢ eˢ g(σ, τ) dσ, which is ∫₁ᶻ g dz at z = eˢ. -/
def smoothI (g : SmoothR) : ℝ × ℝ → ℝ := fun p => ∫ σ in (0 : ℝ)..p.1, Real.exp σ * g.1 (σ, p.2)

theorem smoothI_contDiff (g : SmoothR) : ContDiff ℝ ∞ (smoothI g) := by
  have hk : ContDiff ℝ ∞ (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) :=
    (Real.contDiff_exp.comp contDiff_fst).mul (SmoothR.contDiff g)
  have e : smoothI g = fun p => p.1 * ∫ u in (0 : ℝ)..1, (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (p.1 * u, p.2) := by
    funext p
    have := intervalIntegral.smul_integral_comp_mul_left (a := 0) (b := 1)
      (fun σ => (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (σ, p.2)) p.1
    simp only [mul_zero, mul_one, smul_eq_mul] at this
    exact this.symm
  rw [e]
  refine contDiff_infty.mpr fun n => contDiff_fst.mul ?_
  refine contDiff_integral_unit n (fun (p : ℝ × ℝ) (u : ℝ) => (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (p.1 * u, p.2)) ?_
  have : ContDiff ℝ ∞ (Function.uncurry fun (p : ℝ × ℝ) (u : ℝ) => (fun q : ℝ × ℝ => Real.exp q.1 * g.1 q) (p.1 * u, p.2)) :=
    hk.comp (by fun_prop)
  exact contDiff_infty.mp this n

theorem smoothI_add (g h : SmoothR) :
    (⟨smoothI (g + h), smoothI_contDiff (g + h)⟩ : SmoothR) =
      ⟨smoothI g, smoothI_contDiff g⟩ + ⟨smoothI h, smoothI_contDiff h⟩ := by
  apply Subtype.ext; funext p
  have hg : Continuous fun σ : ℝ => Real.exp σ * g.1 (σ, p.2) :=
    (Real.continuous_exp.mul ((SmoothR.contDiff g).continuous.comp (by fun_prop)))
  have hh : Continuous fun σ : ℝ => Real.exp σ * h.1 (σ, p.2) :=
    (Real.continuous_exp.mul ((SmoothR.contDiff h).continuous.comp (by fun_prop)))
  show smoothI (g + h) p = smoothI g p + smoothI h p
  simp only [smoothI]
  rw [← intervalIntegral.integral_add (hg.intervalIntegrable _ _) (hh.intervalIntegrable _ _)]
  refine intervalIntegral.integral_congr fun σ _ => ?_
  show Real.exp σ * (g.1 (σ, p.2) + h.1 (σ, p.2)) = _
  ring

/-- The smooth instance of `Setup`: R the C^∞ functions of (s, τ) ∈ ℝ², z = eˢ, d = e⁻ˢ ∂_s, D = ∂_τ,
I g = ∫₀ˢ eσ g dσ (= ∫₁ᶻ g dz), β(τ), f(τ) smooth and positive. -/
def smoothSetup (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ)
    (hγ0 : ∀ τ, 0 < γ τ) : Setup SmoothR where
  d := smoothDer (fun p => Real.exp (-p.1)) (by fun_prop) (1, 0)
  D := smoothDer (fun _ => 1) contDiff_const (0, 1)
  I := AddMonoidHom.mk' (fun g => ⟨smoothI g, smoothI_contDiff g⟩) smoothI_add
  z := sm (fun p => Real.exp p.1) (by fun_prop)
  b := sm (fun p => β p.2) (hβ.comp contDiff_snd)
  f := sm (fun p => γ p.2) (hγ.comp contDiff_snd)
  zi := sm (fun p => Real.exp (-p.1)) (by fun_prop)
  z1i := sm (fun p => (Real.exp p.1 + 1)⁻¹)
    (ContDiff.inv (f := fun p : ℝ × ℝ => Real.exp p.1 + 1) (by fun_prop) (fun p => by positivity))
  bi := sm (fun p => (β p.2)⁻¹) (ContDiff.inv (hβ.comp contDiff_snd) (fun p => (hβ0 p.2).ne'))
  fi := sm (fun p => (γ p.2)⁻¹) (ContDiff.inv (hγ.comp contDiff_snd) (fun p => (hγ0 p.2).ne'))
  hz := by
    apply Subtype.ext; funext p
    show Real.exp p.1 * Real.exp (-p.1) = 1
    rw [← Real.exp_add]; simp
  h1 := by
    apply Subtype.ext; funext p
    show (Real.exp p.1 + 1) * (Real.exp p.1 + 1)⁻¹ = 1
    exact mul_inv_cancel₀ (by positivity)
  hb := by
    apply Subtype.ext; funext p
    show β p.2 * (β p.2)⁻¹ = 1
    exact mul_inv_cancel₀ (hβ0 p.2).ne'
  hf := by
    apply Subtype.ext; funext p
    show γ p.2 * (γ p.2)⁻¹ = 1
    exact mul_inv_cancel₀ (hγ0 p.2).ne'
  dz := by
    apply Subtype.ext; funext p
    have h := (hasDerivAt_s (f := fun p : ℝ × ℝ => Real.exp p.1) (by fun_prop) p).unique
      (by simpa using Real.hasDerivAt_exp p.1)
    show Real.exp (-p.1) * fderiv ℝ (fun p : ℝ × ℝ => Real.exp p.1) p (1, 0) = 1
    rw [h, ← Real.exp_add]; simp
  db := by
    apply Subtype.ext; funext p
    have h := (hasDerivAt_s (f := fun p : ℝ × ℝ => β p.2) (hβ.comp contDiff_snd) p).unique
      (hasDerivAt_const p.1 (β p.2))
    show Real.exp (-p.1) * fderiv ℝ (fun p : ℝ × ℝ => β p.2) p (1, 0) = 0
    rw [h]; simp
  df := by
    apply Subtype.ext; funext p
    have h := (hasDerivAt_s (f := fun p : ℝ × ℝ => γ p.2) (hγ.comp contDiff_snd) p).unique
      (hasDerivAt_const p.1 (γ p.2))
    show Real.exp (-p.1) * fderiv ℝ (fun p : ℝ × ℝ => γ p.2) p (1, 0) = 0
    rw [h]; simp
  hI := by
    intro g
    apply Subtype.ext; funext p
    have hk : Continuous fun σ : ℝ => Real.exp σ * g.1 (σ, p.2) :=
      (Real.continuous_exp.mul ((SmoothR.contDiff g).continuous.comp (by fun_prop)))
    have h := (hasDerivAt_s (smoothI_contDiff g) p).unique (hk.integral_hasStrictDerivAt 0 p.1).hasDerivAt
    show Real.exp (-p.1) * fderiv ℝ (smoothI g) p (1, 0) = g.1 p
    rw [h]
    show Real.exp (-p.1) * (Real.exp p.1 * g.1 (p.1, p.2)) = g.1 p
    rw [← mul_assoc, ← Real.exp_add]; simp

/-- A smooth function of τ alone, as an element of `SmoothR`. -/
def ofTau (a : ℝ → ℝ) (ha : ContDiff ℝ ∞ a) : SmoothR := sm (fun p => a p.2) (ha.comp contDiff_snd)

theorem d_ofTau (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ)
    (hγ0 : ∀ τ, 0 < γ τ) (a : ℝ → ℝ) (ha : ContDiff ℝ ∞ a) :
    (smoothSetup β γ hβ hγ hβ0 hγ0).d (ofTau a ha) = 0 := by
  apply Subtype.ext; funext p
  have h := (hasDerivAt_s (f := fun p : ℝ × ℝ => a p.2) (ha.comp contDiff_snd) p).unique
    (hasDerivAt_const p.1 (a p.2))
  show Real.exp (-p.1) * fderiv ℝ (fun p : ℝ × ℝ => a p.2) p (1, 0) = 0
  rw [h]; simp

/-- **Proposition S, smooth form** (the formal statement of notes/SUPERCRITICAL.md §2.1). For smooth β(τ) > 0,
f(τ) > 0 and any smooth A_k(τ), B_k(τ), the four equations in R⟦ε⟧, R the C^∞ functions of (s, τ) with z = eˢ (all
of 0 < z < ∞), have exactly one solution Y, C, U, S with Y₀ = β, C₀ = f, U₀ = (z + 1)/z, S₀ = 0 and z Y_k − A_k,
C_k − B_k in the image of g ↦ ∫₁ᶻ g dz; every coefficient is in R. -/
theorem proposition_S_smooth (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ)
    (hγ0 : ∀ τ, 0 < γ τ) (A B : ℕ → ℝ → ℝ) (hA : ∀ k, ContDiff ℝ ∞ (A k)) (hB : ∀ k, ContDiff ℝ ∞ (B k)) :
    ∃! q : SmoothR⟦X⟧ × SmoothR⟦X⟧ × SmoothR⟦X⟧ × SmoothR⟦X⟧,
      IsSol (smoothSetup β γ hβ hγ hβ0 hγ0) (fun k => ofTau (A k) (hA k)) (fun k => ofTau (B k) (hB k))
        q.1 q.2.1 q.2.2.1 q.2.2.2 :=
  solve_unique (fun k => d_ofTau β γ hβ hγ hβ0 hγ0 (A k) (hA k)) (fun k => d_ofTau β γ hβ hγ hβ0 hγ0 (B k) (hB k))

/-- Control: the antiderivative never takes the value 1 (every I g vanishes at z = 1), so z Y_k − A_k and
z Y_k − (A_k + 1) are not both in its image. -/
theorem control_I_ne_one (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ)
    (hγ0 : ∀ τ, 0 < γ τ) (g : SmoothR) : (smoothSetup β γ hβ hγ hβ0 hγ0).I g ≠ 1 := by
  intro h
  have := congrArg (fun f : SmoothR => f.1 (0, 0)) h
  simp [smoothSetup, smoothI] at this

/-- Control: the free function A_1 is not fixed by the equations: solutions for A and for A + 1 have different Y. -/
theorem control_A_matters (β γ : ℝ → ℝ) (hβ : ContDiff ℝ ∞ β) (hγ : ContDiff ℝ ∞ γ) (hβ0 : ∀ τ, 0 < β τ)
    (hγ0 : ∀ τ, 0 < γ τ) (A B : ℕ → SmoothR) {Y C U S Y' C' U' S' : SmoothR⟦X⟧}
    (h : IsSol (smoothSetup β γ hβ hγ hβ0 hγ0) A B Y C U S)
    (h' : IsSol (smoothSetup β γ hβ hγ hβ0 hγ0) (fun k => A k + 1) B Y' C' U' S') : Y ≠ Y' := by
  intro hY
  subst hY
  obtain ⟨g1, h1⟩ := h.nY 1 le_rfl
  obtain ⟨g2, h2⟩ := h'.nY 1 le_rfl
  refine control_I_ne_one β γ hβ hγ hβ0 hγ0 (g1 - g2) ?_
  rw [map_sub, h1, h2]; ring

end

end DSS.SuperCrit
