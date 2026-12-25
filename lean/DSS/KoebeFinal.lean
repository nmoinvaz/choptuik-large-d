import DSS.KoebeArea
import DSS.KoebeLemma1

/-!
# The unconditional forms (#1329, leankoebe)

`areaThm` (`DSS/KoebeArea.lean`) discharges `AreaThm`, so the theorems of `DSS/Koebe.lean` and `DSS/KoebeLemma1.lean`
hold without that hypothesis:

* `bieberbach_a2_thm`: `f` one to one on the unit disc, `f 0 = 0`, `f'(0) = 1`: `|a₂| ≤ 2`, `a₂ = (dslope f 0)'(0)`.
* `koebe_quarter_thm`: the image contains the disc of radius `1/4` (constant `1/(C + 2)` with `C = 2`).
* `koebe_distortion_thm`: `G` one to one without zero on `B(c, d)`: `d |G'(c)| ≤ 4 |G(c)|`.
* `lemma1_ratio_thm`: the form `|F'(ω)/(ζ(ω) − c₀)| ≤ 4/d`, i.e. `|a_i| ≤ 4/d` of the note.
* `koebe_distortion_dist_thm`: on an open set `Ω`, `dist(ω, Ωᶜ) |G'(ω)| ≤ 4 |G(ω)|` for `G` one to one without zero.
* `koebe_image_ball_thm`: `G` one to one on `B(c, d)`: the image contains the disc of radius `d |G'(c)|/4` about `G(c)`.
* `lemma1_line_thm`, `lemma1_open_side_thm`: Lemma 1 of the note on a disc that meets one boundary line.

What stays a hypothesis there: only what the note's step 0 supplies for `ζ` (one to one, real on the line,
upper half plane, omitted value), named in the statements.
-/

namespace DSS.Koebe

open Complex Set Metric

theorem bieberbach_a2_thm {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) :
    ‖deriv (dslope f 0) 0‖ ≤ 2 :=
  bieberbach_a2 areaThm hf hinj h0 h1

theorem koebe_quarter_thm {f : ℂ → ℂ} (hf : DifferentiableOn ℂ f (ball 0 1))
    (hinj : InjOn f (ball 0 1)) (h0 : f 0 = 0) (h1 : deriv f 0 = 1) {w : ℂ}
    (hw : ∀ z ∈ ball (0 : ℂ) 1, f z ≠ w) : 1 / 4 ≤ ‖w‖ :=
  koebe_quarter areaThm hf hinj h0 h1 hw

theorem koebe_distortion_thm {G : ℂ → ℂ} {c : ℂ} {d : ℝ} (hd : 0 < d)
    (hG : DifferentiableOn ℂ G (ball c d)) (hinj : InjOn G (ball c d))
    (hne : ∀ z ∈ ball c d, G z ≠ 0) : d * ‖deriv G c‖ ≤ 4 * ‖G c‖ :=
  koebe_distortion areaThm hd hG hinj hne

theorem lemma1_line_thm {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 ≤ ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = ζ w) ∧
      ∀ c₀ : ℝ, (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) →
        d * ‖deriv F ω‖ ≤ 4 * ‖ζ ω - c₀‖ :=
  lemma1_line areaThm hd hb hω hc hdiff hreal hup hinj

theorem lemma1_open_side_thm {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 < ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) {c₀ : ℝ}
    (hom : ∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) :
    d * ‖deriv ζ ω‖ ≤ 4 * ‖ζ ω - c₀‖ :=
  lemma1_open_side areaThm hd hb hω hc hdiff hreal hup hinj hom

theorem lemma1_ratio_thm {ω a b : ℂ} {d : ℝ} (hd : 0 < d) (hb : ‖b‖ = 1)
    (hω : 0 ≤ ((ω - a) / b).im) {ζ : ℂ → ℂ}
    (hc : ContinuousOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im}))
    (hdiff : DifferentiableOn ℂ ζ (ball ω d ∩ {w | 0 < ((w - a) / b).im}))
    (hreal : ∀ w ∈ ball ω d, ((w - a) / b).im = 0 → (ζ w).im = 0)
    (hup : ∀ w ∈ ball ω d, 0 < ((w - a) / b).im → 0 < (ζ w).im)
    (hinj : InjOn ζ (ball ω d ∩ {w | 0 ≤ ((w - a) / b).im})) :
    ∃ F : ℂ → ℂ, DifferentiableOn ℂ F (ball ω d) ∧
      (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → F w = ζ w) ∧
      ∀ c₀ : ℝ, (∀ w ∈ ball ω d, 0 ≤ ((w - a) / b).im → ζ w ≠ (c₀ : ℂ)) →
        ‖deriv F ω / (ζ ω - c₀)‖ ≤ 4 / d := by
  obtain ⟨F, hF, hFeq, hbound⟩ := lemma1_line_thm hd hb hω hc hdiff hreal hup hinj
  refine ⟨F, hF, hFeq, fun c₀ hom => ?_⟩
  have hne : ζ ω - c₀ ≠ 0 := sub_ne_zero.2 (hom ω (mem_ball_self hd) hω)
  have h1 := hbound c₀ hom
  rw [norm_div, div_le_div_iff₀ (norm_pos_iff.2 hne) hd]
  linarith

theorem koebe_distortion_dist_thm {G : ℂ → ℂ} {Ω : Set ℂ} (hΩ : IsOpen Ω)
    (hG : DifferentiableOn ℂ G Ω) (hinj : InjOn G Ω) (hne : ∀ z ∈ Ω, G z ≠ 0) {ω : ℂ} (hω : ω ∈ Ω) :
    Metric.infDist ω Ωᶜ * ‖deriv G ω‖ ≤ 4 * ‖G ω‖ := by
  by_cases hc : Ωᶜ.Nonempty
  · have hd : 0 < Metric.infDist ω Ωᶜ :=
      (hΩ.isClosed_compl.notMem_iff_infDist_pos hc).1 (fun h => h hω)
    have hsub : ball ω (Metric.infDist ω Ωᶜ) ⊆ Ω := Metric.ball_infDist_compl_subset
    exact koebe_distortion_thm hd (hG.mono hsub) (hinj.mono hsub) (fun z hz => hne z (hsub hz))
  · rw [Set.not_nonempty_iff_eq_empty] at hc
    simp [hc]

theorem koebe_image_ball_thm {G : ℂ → ℂ} {c : ℂ} {d : ℝ} (hd : 0 < d)
    (hG : DifferentiableOn ℂ G (ball c d)) (hinj : InjOn G (ball c d)) :
    ball (G c) (d * ‖deriv G c‖ / 4) ⊆ G '' ball c d := by
  intro w hw
  by_contra hnot
  have hne : ∀ z ∈ ball c d, G z - w ≠ 0 := by
    intro z hz h
    exact hnot ⟨z, hz, sub_eq_zero.1 h⟩
  have h1 := koebe_distortion_thm (G := fun z => G z - w) hd (hG.sub_const w)
    (fun z hz z' hz' h => hinj hz hz' (sub_left_inj.1 h)) hne
  rw [deriv_sub_const] at h1
  rw [mem_ball, dist_eq_norm, norm_sub_rev] at hw
  linarith

end DSS.Koebe
