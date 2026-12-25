import Mathlib.Analysis.Complex.OpenMapping
import Mathlib.Analysis.Complex.Basic
import Mathlib.Topology.Connected.Basic

/-!
# The topological step of the area theorem (#1329, leankoebe)

`G` one to one and holomorphic on `|z| > 1` with `|G z| → ∞`. A connected set `V` that misses the image of the circle
`|z| = R` and meets the image of `|z| > R` lies inside it. So the image of the annulus `1 < |z| < R` misses `V`. Only
connectedness, the open mapping theorem and properness are used: no Jordan curve theorem, no winding number.

* `isClosed_image_of_proper`: the image of a closed set under a continuous map with `|G z| → ∞` is closed.
* `isOpen_image_of_injOn`: a holomorphic one to one map is open.
* `preconnected_subset_image`: the statement above.
* `annulus_image_disjoint`: for `1 < |z| < R`, `G z ∉ V`.
-/

namespace DSS.Koebe

open Set Filter Topology Metric

theorem isClosed_image_of_proper {G : ℂ → ℂ} {F : Set ℂ} (hF : IsClosed F) (hG : ContinuousOn G F)
    (hprop : ∀ B : ℝ, ∃ ρ : ℝ, ∀ z ∈ F, ρ ≤ ‖z‖ → B ≤ ‖G z‖) : IsClosed (G '' F) := by
  refine closure_subset_iff_isClosed.1 ?_
  intro w hw
  obtain ⟨ρ, hρ⟩ := hprop (‖w‖ + 1)
  have hK : IsCompact (F ∩ closedBall (0 : ℂ) ρ) := (isCompact_closedBall 0 ρ).inter_left hF
  have hKc : IsCompact (G '' (F ∩ closedBall (0 : ℂ) ρ)) :=
    hK.image_of_continuousOn (hG.mono inter_subset_left)
  have hw' : w ∈ closure (G '' (F ∩ closedBall (0 : ℂ) ρ)) := by
    rw [mem_closure_iff_nhds]
    intro t ht
    have ht' : t ∩ ball w 1 ∈ 𝓝 w := inter_mem ht (ball_mem_nhds w one_pos)
    obtain ⟨y, ⟨hyt, hyb⟩, z, hzF, rfl⟩ := mem_closure_iff_nhds.1 hw _ ht'
    refine ⟨G z, hyt, z, ⟨hzF, ?_⟩, rfl⟩
    by_contra hz
    have hz' : ρ ≤ ‖z‖ := by
      by_contra h
      exact hz (by simpa using (not_le.1 h).le)
    have h1 := hρ z hzF hz'
    have h3 : ‖G z - w‖ < 1 := by simpa [dist_eq_norm] using hyb
    have h4 := norm_sub_norm_le (G z) w
    linarith
  rw [hKc.isClosed.closure_eq] at hw'
  obtain ⟨z, hz, rfl⟩ := hw'
  exact ⟨z, hz.1, rfl⟩

theorem isOpen_image_of_injOn {G : ℂ → ℂ} {Ω : Set ℂ} (hΩ : IsOpen Ω) (hG : DifferentiableOn ℂ G Ω)
    (hinj : InjOn G Ω) : IsOpen (G '' Ω) := by
  rw [isOpen_iff_mem_nhds]
  rintro _ ⟨z, hz, rfl⟩
  have han : AnalyticAt ℂ G z := hG.analyticAt (hΩ.mem_nhds hz)
  rcases han.eventually_constant_or_nhds_le_map_nhds with hc | hm
  · exfalso
    have h1 : ∀ᶠ w in 𝓝[≠] z, G w = G z ∧ w ∈ Ω :=
      ((hc.and (hΩ.mem_nhds hz)).filter_mono nhdsWithin_le_nhds)
    obtain ⟨w, ⟨hw1, hw2⟩, hwne⟩ := (h1.and self_mem_nhdsWithin).exists
    exact hwne (hinj hw2 hz hw1)
  · exact hm (Filter.mem_map.2 (mem_of_superset (hΩ.mem_nhds hz) (subset_preimage_image G Ω)))

theorem preconnected_subset_image {G : ℂ → ℂ} {R : ℝ} (hG : ContinuousOn G {z | R ≤ ‖z‖})
    (hprop : ∀ B : ℝ, ∃ ρ : ℝ, ∀ z, R ≤ ‖z‖ → ρ ≤ ‖z‖ → B ≤ ‖G z‖)
    (hopen : IsOpen (G '' {z | R < ‖z‖})) {V : Set ℂ} (hV : IsPreconnected V)
    (hcirc : ∀ z, ‖z‖ = R → G z ∉ V) (hmeet : ∃ z, R < ‖z‖ ∧ G z ∈ V) :
    V ⊆ G '' {z | R < ‖z‖} := by
  have hF : IsClosed {z : ℂ | R ≤ ‖z‖} := isClosed_le continuous_const continuous_norm
  have hC : IsClosed (G '' {z : ℂ | R ≤ ‖z‖}) :=
    isClosed_image_of_proper hF hG (fun B => by
      obtain ⟨ρ, h⟩ := hprop B
      exact ⟨ρ, fun z hz hρ => h z hz hρ⟩)
  refine hV.subset_left_of_subset_union hopen hC.isOpen_compl ?_ ?_ ?_
  · rw [Set.disjoint_left]
    rintro w ⟨z, hz, rfl⟩ h
    exact h ⟨z, (show R ≤ ‖z‖ from le_of_lt hz), rfl⟩
  · intro w hwV
    by_cases h : w ∈ G '' {z | R ≤ ‖z‖}
    · obtain ⟨z, hz, rfl⟩ := h
      left
      rcases (show R ≤ ‖z‖ from hz).eq_or_lt with h | h
      · exact absurd hwV (hcirc z h.symm)
      · exact ⟨z, h, rfl⟩
    · right; exact h
  · obtain ⟨z, hz, hzV⟩ := hmeet
    exact ⟨G z, hzV, z, hz, rfl⟩

theorem annulus_image_disjoint {G : ℂ → ℂ} {R : ℝ} (hR : 1 < R)
    (hd : DifferentiableOn ℂ G {z | 1 < ‖z‖}) (hinj : InjOn G {z | 1 < ‖z‖})
    (hprop : ∀ B : ℝ, ∃ ρ : ℝ, ∀ z, R ≤ ‖z‖ → ρ ≤ ‖z‖ → B ≤ ‖G z‖) {V : Set ℂ}
    (hV : IsPreconnected V) (hcirc : ∀ z, ‖z‖ = R → G z ∉ V) (hmeet : ∃ z, R < ‖z‖ ∧ G z ∈ V) :
    ∀ z, 1 < ‖z‖ → ‖z‖ < R → G z ∉ V := by
  have hopenΩ : IsOpen {z : ℂ | R < ‖z‖} := isOpen_lt continuous_const continuous_norm
  have hsub : {z : ℂ | R < ‖z‖} ⊆ {z | 1 < ‖z‖} := fun z hz => lt_trans hR hz
  have hopen : IsOpen (G '' {z | R < ‖z‖}) :=
    isOpen_image_of_injOn hopenΩ (hd.mono hsub) (hinj.mono hsub)
  have hcont : ContinuousOn G {z | R ≤ ‖z‖} :=
    hd.continuousOn.mono (fun z hz => lt_of_lt_of_le hR hz)
  have hV' := preconnected_subset_image hcont hprop hopen hV hcirc hmeet
  intro z hz1 hzR hzV
  obtain ⟨z', hz', hzz⟩ := hV' hzV
  have := hinj (hsub hz') hz1 hzz
  rw [this] at hz'
  exact absurd hz' (not_lt.2 hzR.le)

end DSS.Koebe
