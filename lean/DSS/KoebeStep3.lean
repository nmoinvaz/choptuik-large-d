import DSS.ReflectionPrinciple
import Mathlib.Analysis.Complex.RemovableSingularity
import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.Analysis.Complex.OpenMapping
import Mathlib.Analysis.ODE.ExistUnique

/-!
# Step 3 of Theorem A: smooth at the cone iff real on both sides (#1329, leankoebe)

notes/NO_ECHO_LARGE_D.md, Theorem A, step 3. In the variable `ζ` near the cone `ζ = x₀ = −κ` the center's solution `g`
(`f_c`) lives on a half disc `ball x₀ ρ ∩ {Im > 0}`: holomorphic, bounded, continuous up to the real segments
`(x₀ − ρ, x₀)` (the top line) and `(x₀, x₀ + ρ)` (the bottom line), where `g` is real on the right one.

* `cone_smooth_of_real`: if `g` is also real on the left segment, reflection (`DSS.Reflection.reflection_core`) makes it
  single valued on the punctured disc, and the removable singularity theorem makes it holomorphic at `x₀`: there is `h`
  holomorphic on the disc with `h = g` in the upper half.
* `real_of_cone_smooth`: a function holomorphic on the disc and real on the right segment is real on the left one
  (identity theorem for `h(w) − conj h(conj w)`).
* `cone_smooth_iff`: `g` extends holomorphically to the disc iff `g(t₀)` is real at one point `t₀` of the left
  segment, given the hypothesis `hprop` that realness at `t₀` spreads along the left segment.
* `real_of_ode`: that spreading, from the uniqueness of ODE solutions (`ODE_solution_unique_of_mem_Ioo`): `u` and
  `conj u` solve `u' = Φ(x, u)` with `Φ(x, conj z) = conj Φ(x, z)` and `Φ(x, ·)` Lipschitz on a set containing both.
  `cone_smooth_iff_ode` is `cone_smooth_iff` with `hprop` replaced by that ODE data. What stays a hypothesis: that
  `g` on the top line solves such an ODE (the note's (2), real there) and the Lipschitz set (the denominator
  `1 + a₁ h + g h²` of (2) away from 0).
-/

namespace DSS.Koebe

open Complex Set Metric Filter Topology
open scoped ComplexConjugate

theorem real_mem_closure_upper (x₀ : ℝ) {ρ : ℝ} {w : ℂ} (hw : w ∈ ball (x₀ : ℂ) ρ)
    (hw0 : w.im = 0) : w ∈ closure {w : ℂ | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im} := by
  rw [Metric.mem_closure_iff]
  intro ε hε
  set δ := min (ε / 2) ((ρ - dist w x₀) / 2) with hδ
  have hδ0 : 0 < δ := lt_min (by linarith) (by rw [mem_ball] at hw; linarith)
  refine ⟨w + (δ : ℝ) * I, ⟨?_, ?_⟩, ?_⟩
  · rw [mem_ball] at hw ⊢
    calc dist (w + δ * I) x₀ ≤ dist (w + δ * I) w + dist w x₀ := dist_triangle _ _ _
      _ < ρ := by
        have : dist (w + δ * I) w = δ := by simp [dist_eq_norm, abs_of_pos hδ0]
        have h2 : δ ≤ (ρ - dist w x₀) / 2 := min_le_right _ _
        rw [this]; linarith
  · simp [hw0, hδ0]
  · have : dist w (w + δ * I) = δ := by simp [dist_eq_norm, abs_of_pos hδ0]
    rw [this]
    have : δ ≤ ε / 2 := min_le_left _ _
    linarith

theorem cone_smooth_of_real (x₀ : ℝ) {ρ B : ℝ} (hρ : 0 < ρ) {g : ℂ → ℂ}
    (hc : ContinuousOn g ({w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 ≤ w.im} \ {(x₀ : ℂ)}))
    (hd : DifferentiableOn ℂ g {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im})
    (hb : ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → ‖g w‖ ≤ B)
    (hr : ∀ w ∈ ball (x₀ : ℂ) ρ, w.im = 0 → w ≠ x₀ → (g w).im = 0) :
    ∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ) ∧
      ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → h w = g w := by
  set U : Set ℂ := ball (x₀ : ℂ) ρ \ {(x₀ : ℂ)} with hU
  have hUo : IsOpen U := isOpen_ball.sdiff isClosed_singleton
  have hcd : ∀ z : ℂ, dist (conj z) (x₀ : ℂ) = dist z (x₀ : ℂ) := by
    intro z
    have := Complex.dist_conj_conj z (x₀ : ℂ)
    rwa [Complex.conj_ofReal] at this
  have hs : ∀ z ∈ U, z.im ≤ 0 → conj z ∈ U := by
    intro z hz _
    refine ⟨?_, ?_⟩
    · rw [mem_ball, hcd]; exact hz.1
    · intro h
      apply hz.2
      have := congrArg conj h
      simpa using this
  have hc' : ContinuousOn g (U ∩ {z | 0 ≤ z.im}) :=
    hc.mono (fun w hw => ⟨⟨hw.1.1, hw.2⟩, hw.1.2⟩)
  have hd' : DifferentiableOn ℂ g (U ∩ {z | 0 < z.im}) :=
    hd.mono (fun w hw => ⟨hw.1.1, hw.2⟩)
  have hr' : ∀ z ∈ U, z.im = 0 → (g z).im = 0 := fun z hz h => hr z hz.1 h hz.2
  have hF := DSS.Reflection.reflection_core hUo hs hc' hd' hr'
  have hreal : ∀ w ∈ ball (x₀ : ℂ) ρ, w.im = 0 → w ≠ x₀ → ‖g w‖ ≤ B := by
    intro w hw hw0 hwx
    set S : Set ℂ := {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im} with hS
    have hcl : w ∈ closure S := real_mem_closure_upper x₀ hw hw0
    have hcw : ContinuousWithinAt g S w := by
      refine (hc w ⟨⟨hw, hw0.ge⟩, hwx⟩).mono ?_
      intro y hy
      refine ⟨⟨hy.1, hy.2.le⟩, ?_⟩
      intro h
      have := hy.2
      rw [Set.mem_singleton_iff] at h
      rw [h] at this
      simp at this
    exact hcw.norm.closure_le hcl continuousWithinAt_const (fun y hy => hb y hy.1 hy.2)
  have hbdd : BddAbove (norm ∘ DSS.Reflection.ext g '' U) := by
    refine ⟨B, ?_⟩
    rintro _ ⟨z, hz, rfl⟩
    simp only [Function.comp]
    by_cases h0 : 0 ≤ z.im
    · rw [DSS.Reflection.ext, ite_eq_left h0]
      rcases h0.eq_or_lt with h | h
      · exact hreal z hz.1 h.symm hz.2
      · exact hb z hz.1 h
    · rw [DSS.Reflection.ext, ite_eq_right h0, Complex.norm_conj]
      refine hb _ ?_ ?_
      · rw [mem_ball, hcd]; exact hz.1
      · simpa using not_le.1 h0
  have hrem := differentiableOn_update_limUnder_of_bddAbove
    (isOpen_ball.mem_nhds (mem_ball_self hρ) : ball (x₀ : ℂ) ρ ∈ 𝓝 (x₀ : ℂ)) hF hbdd
  refine ⟨_, hrem, fun w hw hwi => ?_⟩
  have hwx : w ≠ (x₀ : ℂ) := by
    intro h; rw [h] at hwi; simp at hwi
  rw [Function.update_of_ne hwx, DSS.Reflection.ext, ite_eq_left hwi.le]

theorem real_of_cone_smooth (x₀ : ℝ) {ρ : ℝ} (hρ : 0 < ρ) {h : ℂ → ℂ}
    (hh : DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ))
    (hr : ∀ t : ℝ, x₀ < t → t < x₀ + ρ → (h t).im = 0) :
    ∀ t : ℝ, x₀ - ρ < t → t < x₀ + ρ → (h t).im = 0 := by
  have hcd : ∀ z : ℂ, dist (conj z) (x₀ : ℂ) = dist z (x₀ : ℂ) := by
    intro z
    have := Complex.dist_conj_conj z (x₀ : ℂ)
    rwa [Complex.conj_ofReal] at this
  set u : ℂ → ℂ := fun w => h w - conj (h (conj w)) with hu
  have hud : DifferentiableOn ℂ u (ball (x₀ : ℂ) ρ) := by
    refine hh.sub ?_
    intro w hw
    have hcw : conj w ∈ ball (x₀ : ℂ) ρ := by rw [mem_ball, hcd]; exact hw
    have h1 : DifferentiableAt ℂ h (conj w) := hh.differentiableAt (isOpen_ball.mem_nhds hcw)
    have h2 := h1.conj_conj
    rw [Complex.conj_conj] at h2
    exact h2.differentiableWithinAt
  have hz := (hud.analyticOnNhd isOpen_ball).eqOn_zero_of_preconnected_of_frequently_eq_zero
    (convex_ball (x₀ : ℂ) ρ).isPreconnected (mem_ball_self hρ) (by
      rw [Metric.nhdsWithin_basis_ball.frequently_iff]
      intro ε hε
      set δ := min ε ρ / 2 with hδ
      have hδ0 : 0 < δ := by have := lt_min hε hρ; positivity
      have hδε : δ < ε := by have := min_le_left ε ρ; linarith
      have hδρ : δ < ρ := by have := min_le_right ε ρ; linarith
      refine ⟨((x₀ + δ : ℝ) : ℂ), ⟨?_, ?_⟩, ?_⟩
      · rw [mem_ball, dist_eq_norm]; simp [abs_of_pos hδ0, hδε]
      · intro h
        have h' : (x₀ + δ : ℝ) = x₀ := by exact_mod_cast Set.mem_singleton_iff.1 h
        linarith
      · have him := hr (x₀ + δ) (by linarith) (by linarith)
        simp only [hu, Complex.conj_ofReal]
        rw [Complex.conj_eq_iff_im.mpr him, sub_self])
  intro t ht1 ht2
  have htb : (t : ℂ) ∈ ball (x₀ : ℂ) ρ := by
    rw [mem_ball, dist_eq_norm, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs,
      abs_lt]
    constructor <;> linarith
  have := hz htb
  simp only [hu, Pi.zero_apply, Complex.conj_ofReal] at this
  have h2 := congrArg Complex.im this
  simp at h2
  linarith

theorem cone_smooth_iff (x₀ : ℝ) {ρ B : ℝ} (hρ : 0 < ρ) {g : ℂ → ℂ}
    (hc : ContinuousOn g ({w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 ≤ w.im} \ {(x₀ : ℂ)}))
    (hd : DifferentiableOn ℂ g {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im})
    (hb : ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → ‖g w‖ ≤ B)
    (hright : ∀ t : ℝ, x₀ < t → t < x₀ + ρ → (g t).im = 0)
    {t₀ : ℝ} (ht₀ : x₀ - ρ < t₀ ∧ t₀ < x₀)
    (hprop : (g t₀).im = 0 → ∀ t : ℝ, x₀ - ρ < t → t < x₀ → (g t).im = 0) :
    (∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ) ∧
      ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → h w = g w) ↔ (g t₀).im = 0 := by
  have hreal_mem : ∀ t : ℝ, (t : ℂ) ∈ ball (x₀ : ℂ) ρ ↔ x₀ - ρ < t ∧ t < x₀ + ρ := by
    intro t
    rw [mem_ball, dist_eq_norm, ← Complex.ofReal_sub, Complex.norm_real, Real.norm_eq_abs, abs_lt]
    constructor <;> rintro ⟨h1, h2⟩ <;> constructor <;> linarith
  constructor
  · rintro ⟨h, hh, hhg⟩
    have hag : ∀ t : ℝ, (t : ℂ) ∈ ball (x₀ : ℂ) ρ → t ≠ x₀ → h t = g t := by
      intro t ht htx
      set S : Set ℂ := {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im} with hS
      have hcl : (t : ℂ) ∈ closure S := real_mem_closure_upper x₀ ht (by simp)
      have : (𝓝[S] (t : ℂ)).NeBot := mem_closure_iff_nhdsWithin_neBot.1 hcl
      have h1 : Tendsto h (𝓝[S] (t : ℂ)) (𝓝 (h t)) :=
        ((hh.continuousOn.continuousWithinAt ht).mono (fun y hy => hy.1)).tendsto
      have hcw : ContinuousWithinAt g S (t : ℂ) := by
        refine (hc (t : ℂ) ⟨⟨ht, by simp⟩, ?_⟩).mono ?_
        · intro h'; exact htx (by exact_mod_cast Set.mem_singleton_iff.1 h')
        · intro y hy
          refine ⟨⟨hy.1, hy.2.le⟩, ?_⟩
          intro h'
          have := hy.2
          rw [Set.mem_singleton_iff] at h'
          rw [h'] at this
          simp at this
      have h2 : Tendsto g (𝓝[S] (t : ℂ)) (𝓝 (g t)) := hcw.tendsto
      have h3 : h =ᶠ[𝓝[S] (t : ℂ)] g :=
        eventually_nhdsWithin_of_forall (fun y hy => hhg y hy.1 hy.2)
      exact tendsto_nhds_unique_of_eventuallyEq h1 h2 h3
    have hhr : ∀ t : ℝ, x₀ < t → t < x₀ + ρ → (h t).im = 0 := by
      intro t h1 h2
      rw [hag t ((hreal_mem t).2 ⟨by linarith, h2⟩) h1.ne']
      exact hright t h1 h2
    have := real_of_cone_smooth x₀ hρ hh hhr t₀ ht₀.1 (by linarith [ht₀.2])
    rwa [hag t₀ ((hreal_mem t₀).2 ⟨ht₀.1, by linarith [ht₀.2]⟩) ht₀.2.ne] at this
  · intro h0
    refine cone_smooth_of_real x₀ hρ hc hd hb ?_
    intro w hw hw0 hwx
    have hwt : w = (w.re : ℂ) := by
      apply Complex.ext <;> simp [hw0]
    have hmem := (hreal_mem w.re).1 (hwt ▸ hw)
    rcases lt_trichotomy w.re x₀ with h1 | h1 | h1
    · rw [hwt]; exact hprop h0 w.re hmem.1 h1
    · exfalso; apply hwx; rw [hwt, h1]
    · rw [hwt]; exact hright w.re h1 hmem.2

theorem real_of_ode {α β t₀ : ℝ} (ht : t₀ ∈ Ioo α β) {Φ : ℝ → ℂ → ℂ} {s : ℝ → Set ℂ} {K : NNReal}
    (hsymm : ∀ x ∈ Ioo α β, ∀ z : ℂ, Φ x (conj z) = conj (Φ x z))
    (hlip : ∀ x ∈ Ioo α β, LipschitzOnWith K (Φ x) (s x)) {u : ℝ → ℂ}
    (hu : ∀ x ∈ Ioo α β, HasDerivAt u (Φ x (u x)) x)
    (hus : ∀ x ∈ Ioo α β, u x ∈ s x ∧ conj (u x) ∈ s x) (h0 : (u t₀).im = 0) :
    ∀ x ∈ Ioo α β, (u x).im = 0 := by
  have hv : ∀ x ∈ Ioo α β, HasDerivAt (fun y => conj (u y)) (Φ x (conj (u x))) x := by
    intro x hx
    have := (hu x hx).star
    simpa [hsymm x hx] using this
  have heq : u t₀ = conj (u t₀) := (Complex.conj_eq_iff_im.mpr h0).symm
  have := ODE_solution_unique_of_mem_Ioo (f := u) (g := fun y => conj (u y)) (v := Φ) (s := s)
    hlip ht (fun x hx => ⟨hu x hx, (hus x hx).1⟩) (fun x hx => ⟨hv x hx, (hus x hx).2⟩) heq
  intro x hx
  have h1 : u x = conj (u x) := this hx
  exact Complex.conj_eq_iff_im.1 h1.symm

theorem cone_smooth_iff_ode (x₀ : ℝ) {ρ B : ℝ} (hρ : 0 < ρ) {g : ℂ → ℂ}
    (hc : ContinuousOn g ({w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 ≤ w.im} \ {(x₀ : ℂ)}))
    (hd : DifferentiableOn ℂ g {w | w ∈ ball (x₀ : ℂ) ρ ∧ 0 < w.im})
    (hb : ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → ‖g w‖ ≤ B)
    (hright : ∀ t : ℝ, x₀ < t → t < x₀ + ρ → (g t).im = 0)
    {t₀ : ℝ} (ht₀ : x₀ - ρ < t₀ ∧ t₀ < x₀) {Φ : ℝ → ℂ → ℂ} {s : ℝ → Set ℂ} {K : NNReal}
    (hsymm : ∀ x ∈ Ioo (x₀ - ρ) x₀, ∀ z : ℂ, Φ x (conj z) = conj (Φ x z))
    (hlip : ∀ x ∈ Ioo (x₀ - ρ) x₀, LipschitzOnWith K (Φ x) (s x))
    (hu : ∀ x ∈ Ioo (x₀ - ρ) x₀, HasDerivAt (fun y : ℝ => g y) (Φ x (g x)) x)
    (hus : ∀ x ∈ Ioo (x₀ - ρ) x₀, g x ∈ s x ∧ conj (g x) ∈ s x) :
    (∃ h : ℂ → ℂ, DifferentiableOn ℂ h (ball (x₀ : ℂ) ρ) ∧
      ∀ w ∈ ball (x₀ : ℂ) ρ, 0 < w.im → h w = g w) ↔ (g t₀).im = 0 :=
  cone_smooth_iff x₀ hρ hc hd hb hright ht₀ (fun h0 t ht1 ht2 =>
    real_of_ode (u := fun y : ℝ => g y) ⟨ht₀.1, ht₀.2⟩ hsymm hlip hu hus h0 t ⟨ht1, ht2⟩)

end DSS.Koebe
