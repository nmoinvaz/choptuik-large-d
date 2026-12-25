import DSS.ReflectionPrinciple
import DSS.Koebe

/-!
# Lemma 1 of notes/NO_ECHO_LARGE_D.md from Koebe's quarter theorem and reflection (#1329, leankoebe)

The note: at a point `ω` of the closed slit strip, with `d` such that the disc `B = B(ω, d)` meets at most one of the
four boundary lines, `ζ(ω)` extends by reflection across that line to a one to one analytic function on `B` that omits
`0`, `−κ` and `1`, so `|G'/G| ≤ 4/d` for `G = ζ − 1, ζ, ζ + κ` (Koebe).

`lemma1_line` is that argument for one boundary line `a + b ℝ` (`|b| = 1`) and one omitted real value `c₀`; the
slit strip, its four lines and the three values are not in this file. What step 0 of the note supplies (and Lean has not
proved: the Schwarz-Christoffel map) is the list of hypotheses on `ζ` on the disc, where `φ w = (w − a)/b` is the
coordinate in which the line is the real axis and the good side is `Im ≥ 0`:

* `hc`, `hdiff`: `ζ` continuous on `B` with `Im φ ≥ 0` and holomorphic with `Im φ > 0`;
* `hreal`: `ζ` real on the line; `hup`: `ζ` maps the open good side into the upper half plane;
* `hinj`: `ζ` one to one on `B` with `Im φ ≥ 0`; `hom`: `ζ` omits the real value `c₀` there.

The conclusion is a holomorphic extension `F` of `ζ` (`F = ζ` where `Im φ ≥ 0`) with `d |F'(ω)| ≤ 4 |ζ(ω) − c₀|`;
`lemma1_open_side` states it for `ζ'` itself when `ω` is in the open good side. The area theorem enters as the
hypothesis `AreaThm` (`DSS/Koebe.lean`).
-/

namespace DSS.Koebe

open Complex Set Metric
open scoped ComplexConjugate

theorem reflect_dist_le {a b ω w : ℂ} (hb : ‖b‖ = 1) (hω : 0 ≤ ((ω - a) / b).im)
    (hw : ((w - a) / b).im ≤ 0) : ‖a + b * conj ((w - a) / b) - ω‖ ≤ ‖w - ω‖ := by
  have hb0 : b ≠ 0 := by rintro rfl; simp at hb
  set v := (w - a) / b with hv
  set u := (ω - a) / b with hu
  have e1 : a + b * conj v - ω = b * (conj v - u) := by
    rw [hu]; field_simp; ring
  have e2 : w - ω = b * (v - u) := by
    rw [hu, hv]; field_simp; ring
  rw [e1, e2, norm_mul, norm_mul, hb, one_mul, one_mul]
  have h : ‖conj v - u‖ ^ 2 ≤ ‖v - u‖ ^ 2 := by
    simp only [Complex.sq_norm, Complex.normSq_apply, Complex.sub_re, Complex.sub_im,
      Complex.conj_re, Complex.conj_im]
    nlinarith [mul_nonneg hω (neg_nonneg.2 hw)]
  exact (sq_le_sq₀ (norm_nonneg _) (norm_nonneg _)).1 h

theorem lemma1_line (hA : AreaThm) {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 ≤ ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = ζ w) ∧
      ∀ c₀ : ℝ, (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) →
        d * ‖deriv F ω‖ ≤ 4 * ‖ζ ω - c₀‖ := by
  have hb0 : b ≠ 0 := by rintro rfl; simp at hb
  set φ : ℂ → ℂ := fun w => (w - a) / b with hφ
  set ρ : ℂ → ℂ := fun w => a + b * conj (φ w) with hρ
  have hφρ : ∀ w, φ (ρ w) = conj (φ w) := by
    intro w
    simp only [hφ, hρ]
    rw [add_sub_cancel_left, mul_div_cancel_left₀ _ hb0]
  have hwφ : ∀ w, a + b * φ w = w := by
    intro w; simp only [hφ]; field_simp; ring
  have hρmem : ∀ w ∈ ball ω d, (φ w).im ≤ 0 → ρ w ∈ ball ω d := by
    intro w hw hwi
    have := reflect_dist_le hb hω hwi
    rw [mem_ball, dist_eq_norm] at hw ⊢
    exact lt_of_le_of_lt this hw
  obtain ⟨F, hFdef⟩ : ∃ F : ℂ → ℂ, F = fun w => if 0 ≤ (φ w).im then ζ w else conj (ζ (ρ w)) :=
    ⟨_, rfl⟩
  have hFw : ∀ w, F w = if 0 ≤ (φ w).im then ζ w else conj (ζ (ρ w)) := by
    intro w; rw [hFdef]
  have hFd : DifferentiableOn ℂ F (ball ω d) := by
    rw [hFdef]
    exact DSS.Reflection.reflection_line isOpen_ball a b hb0 (fun w hw h => hρmem w hw h) hc hdiff hreal
  have hmixed : ∀ w ∈ ball ω d, ∀ w' ∈ ball ω d, 0 ≤ (φ w).im → (φ w').im < 0 → F w ≠ F w' := by
    intro w hw w' hw' h1 h2 h
    have hρw' : ρ w' ∈ ball ω d := hρmem w' hw' h2.le
    have himρ : 0 < (φ (ρ w')).im := by rw [hφρ]; simpa using h2
    have hz := hup (ρ w') hρw' himρ
    have hzw : 0 ≤ (ζ w).im := by
      rcases h1.eq_or_lt with h0 | h0
      · rw [hreal w hw h0.symm]
      · exact (hup w hw h0).le
    rw [hFw w, hFw w', ite_eq_left h1, ite_eq_right (not_le.2 h2)] at h
    have := congrArg Complex.im h
    simp only [Complex.conj_im] at this
    linarith
  have hFinj : InjOn F (ball ω d) := by
    intro w hw w' hw' h
    by_cases h1 : 0 ≤ (φ w).im <;> by_cases h2 : 0 ≤ (φ w').im
    · rw [hFw w, hFw w', ite_eq_left h1, ite_eq_left h2] at h
      exact hinj ⟨hw, h1⟩ ⟨hw', h2⟩ h
    · exact absurd h (hmixed w hw w' hw' h1 (not_le.1 h2))
    · exact absurd h.symm (hmixed w' hw' w hw h2 (not_le.1 h1))
    · have h1' : (φ w).im < 0 := not_le.1 h1
      have h2' : (φ w').im < 0 := not_le.1 h2
      rw [hFw w, hFw w', ite_eq_right h1, ite_eq_right h2] at h
      have h3 : ζ (ρ w) = ζ (ρ w') := (starRingEnd ℂ).injective h
      have hr1 : 0 ≤ (φ (ρ w)).im := by rw [hφρ]; simpa using h1'.le
      have hr2 : 0 ≤ (φ (ρ w')).im := by rw [hφρ]; simpa using h2'.le
      have h4 : ρ w = ρ w' := hinj ⟨hρmem w hw h1'.le, hr1⟩ ⟨hρmem w' hw' h2'.le, hr2⟩ h3
      have h5 : φ w = φ w' := by
        have := congrArg φ h4
        rw [hφρ, hφρ] at this
        exact (starRingEnd ℂ).injective this
      rw [← hwφ w, ← hwφ w', h5]
  have hFω : F ω = ζ ω := by rw [hFw ω, ite_eq_left hω]
  refine ⟨F, hFd, fun w _ hw => by rw [hFw w, ite_eq_left hw], fun c₀ hom => ?_⟩
  have hFne : ∀ w ∈ ball ω d, F w - c₀ ≠ 0 := by
    intro w hw h0
    have h0' : F w = c₀ := sub_eq_zero.1 h0
    by_cases h1 : 0 ≤ (φ w).im
    · rw [hFw w, ite_eq_left h1] at h0'
      exact hom w hw h1 h0'
    · have h1' : (φ w).im < 0 := not_le.1 h1
      rw [hFw w, ite_eq_right h1] at h0'
      have hr1 : 0 ≤ (φ (ρ w)).im := by rw [hφρ]; simpa using h1'.le
      refine hom (ρ w) (hρmem w hw h1'.le) hr1 ?_
      have := congrArg (starRingEnd ℂ) h0'
      simpa using this
  have hG : DifferentiableOn ℂ (fun w => F w - c₀) (ball ω d) := hFd.sub_const _
  have hGinj : InjOn (fun w => F w - c₀) (ball ω d) := fun w hw w' hw' h =>
    hFinj hw hw' (sub_left_inj.1 h)
  have key := koebe_distortion hA hd hG hGinj hFne
  have hder : deriv (fun w => F w - c₀) ω = deriv F ω := deriv_sub_const _
  rw [hder, hFω] at key
  exact key

/-- The same bound for `ζ'` itself when `ω` is on the open good side. -/
theorem lemma1_open_side (hA : AreaThm) {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 < ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) {c₀ : ℝ}
    (hom : ∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) :
    d * ‖deriv ζ ω‖ ≤ 4 * ‖ζ ω - c₀‖ := by
  obtain ⟨F, -, hF, hbound⟩ := lemma1_line hA hd hb hω.le hc hdiff hreal hup hinj
  have hev : F =ᶠ[nhds ω] ζ := by
    have h1 : ball ω d ∈ nhds ω := ball_mem_nhds ω hd
    have h2 : {w : ℂ | 0 < ((w - a) / b).im} ∈ nhds ω :=
      (isOpen_lt continuous_const (by fun_prop)).mem_nhds hω
    filter_upwards [h1, h2] with w hw1 hw2
    exact hF w hw1 (le_of_lt hw2)
  have := hbound c₀ hom
  rwa [hev.deriv_eq] at this

end DSS.Koebe
