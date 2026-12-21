import DSS

/-!
#1314: 6 mutated statements under the proof scripts of the true ones in `DSS/LemmaG.lean` (Lemma G, the gluing, of
proof/A_certify.md §12.3, proof/FORMAL.md row 47). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1314.lean     -- exit 1, with 7 errors

It shows that those proof scripts do not close a false goal. Each mutation changes only the statement, as the
`wrong_*` name says: `wrong_x` in namespace N breaks `N.x`. The controls of the library file are proved false there and
are not broken here. Made by copying the true theorems and changing one thing in each statement (analytic F weakened to
continuous, preconnected weakened to non-empty, the conclusion of `solves_congr` strengthened to equality, the open sets
made closed, the conclusion of the gluing extended to the
whole union, the zero field made the constant 1). `wrong_local_unique` gives two errors.
-/

set_option autoImplicit false

namespace DSS.LemmaG

open Set Filter Topology Metric

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

theorem wrong_local_unique {F : ℂ × E → E} {f₁ f₂ : ℂ → E} {q : ℂ} (hF : ContinuousAt F (q, f₁ q))
    (h₁ : ∀ᶠ u in 𝓝 q, HasDerivAt f₁ (F (u, f₁ u)) u) (h₂ : ∀ᶠ u in 𝓝 q, HasDerivAt f₂ (F (u, f₂ u)) u)
    (hq : f₁ q = f₂ q) : f₁ =ᶠ[𝓝 q] f₂ := by
  obtain ⟨K, s, hs, hK⟩ := hF.hasStrictFDerivAt.exists_lipschitzOnWith
  have c₁ : ContinuousAt f₁ q := (h₁.self_of_nhds).continuousAt
  have c₂ : ContinuousAt f₂ q := (h₂.self_of_nhds).continuousAt
  have t₁ : ∀ᶠ u in 𝓝 q, (u, f₁ u) ∈ s :=
    (continuousAt_id.prodMk c₁).eventually_mem (by simpa using hs)
  have t₂ : ∀ᶠ u in 𝓝 q, (u, f₂ u) ∈ s :=
    (continuousAt_id.prodMk c₂).eventually_mem (by simpa [← hq] using hs)
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff_ball.1 (h₁.and (h₂.and (t₁.and t₂)))
  refine Metric.eventually_nhds_iff_ball.2 ⟨ε, hε, fun u hu => ?_⟩
  -- the segment from q to u
  let p : ℝ → ℂ := fun t => q + (t : ℂ) * (u - q)
  have hp : ∀ t : ℝ, 0 ≤ t → t ≤ 1 → p t ∈ ball q ε := by
    intro t h0 h1
    rw [mem_ball, dist_eq_norm]
    have : p t - q = (t : ℂ) * (u - q) := by simp [p]
    rw [this, norm_mul, Complex.norm_real, Real.norm_of_nonneg h0]
    have hu' : ‖u - q‖ < ε := by rwa [mem_ball, dist_eq_norm] at hu
    calc t * ‖u - q‖ ≤ 1 * ‖u - q‖ := by gcongr
      _ < ε := by simpa using hu'
  have hpd : ∀ t : ℝ, HasDerivAt p (u - q) t := by
    intro t
    have h1 : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 t := (hasDerivAt_id t).ofReal_comp
    simpa [p] using (h1.mul_const (u - q)).const_add q
  set φ : ℝ → E := fun t => f₁ (p t) - f₂ (p t) with hφ
  have hd : ∀ t : ℝ, 0 ≤ t → t ≤ 1 →
      HasDerivAt φ ((u - q) • (F (p t, f₁ (p t)) - F (p t, f₂ (p t)))) t := by
    intro t h0 h1
    obtain ⟨a1, a2, -⟩ := hball _ (hp t h0 h1)
    have e1 : HasDerivAt (f₁ ∘ p) ((u - q) • F (p t, f₁ (p t))) t := a1.scomp t (hpd t)
    have e2 : HasDerivAt (f₂ ∘ p) ((u - q) • F (p t, f₂ (p t))) t := a2.scomp t (hpd t)
    have := e1.sub e2
    rw [smul_sub]
    exact this
  have hnorm : ∀ t ∈ Ico (0 : ℝ) 1,
      ‖(u - q) • (F (p t, f₁ (p t)) - F (p t, f₂ (p t)))‖ ≤ (‖u - q‖ * K) * ‖φ t‖ + 0 := by
    intro t ht
    obtain ⟨-, -, b1, b2⟩ := hball _ (hp t ht.1 ht.2.le)
    have hL := hK.dist_le_mul _ b1 _ b2
    rw [dist_eq_norm, dist_eq_norm] at hL
    simp only [Prod.mk_sub_mk, sub_self, Prod.norm_def, norm_zero] at hL
    have hmax : max (0 : ℝ) ‖f₁ (p t) - f₂ (p t)‖ = ‖φ t‖ := by
      simp [hφ]
    rw [hmax] at hL
    rw [norm_smul, add_zero, mul_assoc]
    exact mul_le_mul_of_nonneg_left hL (norm_nonneg _)
  have hcont : ContinuousOn φ (Icc 0 1) := fun t ht =>
    (hd t ht.1 ht.2).continuousAt.continuousWithinAt
  have hg := norm_le_gronwallBound_of_norm_deriv_right_le (a := 0) (b := 1) (δ := 0) hcont
    (fun t ht => (hd t ht.1 ht.2.le).hasDerivWithinAt) (by simp [hφ, p, hq]) hnorm 1 ⟨zero_le_one, le_rfl⟩
  rw [gronwallBound_ε0_δ0] at hg
  have h0 : φ 1 = 0 := norm_le_zero_iff.1 hg
  have : f₁ u = f₂ u := by
    have : φ 1 = f₁ u - f₂ u := by simp [hφ, p]
    exact sub_eq_zero.1 (this ▸ h0)
  exact this

theorem wrong_eqOn_of_solves {F : ℂ × E → E} {Ω : Set (ℂ × E)} (hF : ∀ z ∈ Ω, AnalyticAt ℂ F z)
    {M : Set ℂ} (hM : IsOpen M) (hMc : M.Nonempty) {f₁ f₂ : ℂ → E}
    (a₁ : AnalyticOnNhd ℂ f₁ M) (a₂ : AnalyticOnNhd ℂ f₂ M) (s₁ : Solves F Ω f₁ M) (s₂ : Solves F Ω f₂ M)
    {q : ℂ} (hq : q ∈ M) (hfq : f₁ q = f₂ q) : EqOn f₁ f₂ M := by
  have hnhds : M ∈ 𝓝 q := hM.mem_nhds hq
  have e₁ : ∀ᶠ u in 𝓝 q, HasDerivAt f₁ (F (u, f₁ u)) u := by
    filter_upwards [hnhds] with u hu using (s₁ u hu).2
  have e₂ : ∀ᶠ u in 𝓝 q, HasDerivAt f₂ (F (u, f₂ u)) u := by
    filter_upwards [hnhds] with u hu using (s₂ u hu).2
  exact a₁.eqOn_of_preconnected_of_eventuallyEq a₂ hMc hq
    (local_unique (hF _ (s₁ q hq).1) e₁ e₂ hfq)

theorem wrong_solves_congr {F : ℂ × E → E} {Ω : Set (ℂ × E)} {f g : ℂ → E} {S : Set ℂ} (hS : IsOpen S)
    (h : Solves F Ω f S) (hfg : EqOn g f S) : g = f := by
  intro u hu
  obtain ⟨h1, h2⟩ := h u hu
  have hev : f =ᶠ[𝓝 u] g := by
    filter_upwards [hS.mem_nhds hu] with v hv using (hfg hv).symm
  rw [hfg hu]
  exact ⟨h1, (h2.congr_of_eventuallyEq hev.symm)⟩

theorem wrong_isOpen_U {G₀ : Set ℂ} {T : ℕ → Set ℂ} (hG : IsOpen G₀) {m : ℕ} (hT : ∀ l < m, IsOpen (T l)) :
    IsClosed (U G₀ T m) := by
  unfold U
  exact hG.union (isOpen_iUnion fun l => isOpen_iUnion fun hl => hT l hl)

theorem wrong_gluing {F : ℂ × E → E} {Ω : Set (ℂ × E)} (hF : ∀ z ∈ Ω, AnalyticAt ℂ F z)
    {G₀ : Set ℂ} (hG : IsOpen G₀) {y : ℂ → E} (hyA : AnalyticOnNhd ℂ y G₀) (hyS : Solves F Ω y G₀)
    (N : ℕ) {T : ℕ → Set ℂ} {f : ℕ → ℂ → E} (hT : ∀ m < N, IsOpen (T m))
    (hfA : ∀ m < N, AnalyticOnNhd ℂ (f m) (T m)) (hfS : ∀ m < N, Solves F Ω (f m) (T m))
    (hconn : ∀ m < N, IsPreconnected (T m ∩ U G₀ T m))
    (hq : ∀ m < N, ∃ q ∈ T m ∩ U G₀ T m,
      (q ∈ G₀ ∧ f m q = y q) ∨ ∃ l < m, q ∈ T l ∧ f m q = f l q) :
    ∃ g : ℂ → E, AnalyticOnNhd ℂ g (U G₀ T N) ∧ EqOn g y G₀ ∧ ∀ m < N, EqOn g (f m) (U G₀ T N) := by
  classical
  have key : ∀ n ≤ N, ∃ g : ℂ → E, AnalyticOnNhd ℂ g (U G₀ T n) ∧ EqOn g y G₀ ∧
      ∀ m < n, EqOn g (f m) (T m) := by
    intro n
    induction n with
    | zero =>
      intro _
      refine ⟨y, ?_, fun _ _ => rfl, fun m hm => absurd hm (Nat.not_lt_zero _)⟩
      simpa [U] using hyA
    | succ n ih =>
      intro hn
      obtain ⟨g, gA, gy, gf⟩ := ih (Nat.le_of_succ_le hn)
      have hnN : n < N := hn
      have hTo : ∀ l < n, IsOpen (T l) := fun l hl => hT l (hl.trans hnN)
      have hUo : IsOpen (U G₀ T n) := isOpen_U hG hTo
      have hMo : IsOpen (T n ∩ U G₀ T n) := (hT n hnN).inter hUo
      -- g solves the system on U n
      have gS : Solves F Ω g (U G₀ T n) := by
        intro u hu
        rcases hu with hu | hu
        · exact solves_congr hG hyS gy u hu
        · obtain ⟨l, hl, hul⟩ := mem_iUnion₂.1 hu
          exact solves_congr (hTo l hl) (hfS l (hl.trans hnN)) (gf l hl) u hul
      -- g analytic on the meeting set, f n and g agree on it
      obtain ⟨q, hqM, hqc⟩ := hq n hnN
      have hgq : g q = f n q := by
        rcases hqc with ⟨hqG, hfy⟩ | ⟨l, hl, hqT, hfl⟩
        · rw [gy hqG, hfy]
        · rw [gf l hl hqT, hfl]
      have hagree : EqOn (f n) g (T n ∩ U G₀ T n) :=
        eqOn_of_solves hF hMo (hconn n hnN)
          ((hfA n hnN).mono inter_subset_left) (gA.mono inter_subset_right)
          (fun u hu => hfS n hnN u hu.1) (fun u hu => gS u hu.2) hqM hgq.symm
      -- the glued function
      refine ⟨fun u => if u ∈ T n then f n u else g u, ?_, ?_, ?_⟩
      · intro u hu
        have hu' : u ∈ T n ∨ u ∈ U G₀ T n := by
          rcases hu with hu | hu
          · exact Or.inr (Or.inl hu)
          · obtain ⟨l, hl, hul⟩ := mem_iUnion₂.1 hu
            rcases Nat.lt_succ_iff_lt_or_eq.1 hl with hl | hl
            · exact Or.inr (Or.inr (mem_iUnion₂.2 ⟨l, hl, hul⟩))
            · exact Or.inl (hl ▸ hul)
        rcases hu' with hu' | hu'
        · refine (hfA n hnN u hu').congr ?_
          filter_upwards [(hT n hnN).mem_nhds hu'] with v hv using by simp [hv]
        · refine (gA u hu').congr ?_
          filter_upwards [hUo.mem_nhds hu'] with v hv
          by_cases h : v ∈ T n
          · simp [h, hagree ⟨h, hv⟩]
          · simp [h]
      · intro v hv
        have hvU : v ∈ U G₀ T n := Or.inl hv
        by_cases h : v ∈ T n
        · simp [h, hagree ⟨h, hvU⟩, gy hv]
        · simp [h, gy hv]
      · intro m hm v hv
        rcases Nat.lt_succ_iff_lt_or_eq.1 hm with hm | hm
        · have hvU : v ∈ U G₀ T n := Or.inr (mem_iUnion₂.2 ⟨m, hm, hv⟩)
          by_cases h : v ∈ T n
          · simp [h, hagree ⟨h, hvU⟩, gf m hm hv]
          · simp [h, gf m hm hv]
        · subst hm
          simp [hv]
  exact key N le_rfl

theorem wrong_solves_zero_of_locConst {y : ℂ → ℂ} {S : Set ℂ} (_hS : IsOpen S)
    (h : ∀ u ∈ S, ∃ c : ℂ, y =ᶠ[𝓝 u] fun _ => c) :
    Solves (fun _ : ℂ × ℂ => (1 : ℂ)) univ y S ∧ AnalyticOnNhd ℂ y S := by
  refine ⟨fun u hu => ⟨mem_univ _, ?_⟩, fun u hu => ?_⟩
  · obtain ⟨c, hc⟩ := h u hu
    exact (hasDerivAt_const u c).congr_of_eventuallyEq hc
  · obtain ⟨c, hc⟩ := h u hu
    exact analyticAt_const.congr hc.symm

end

end DSS.LemmaG
