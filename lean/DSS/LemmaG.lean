import Mathlib

/-!
# Lemma G, the gluing of the disc coverings (proof/A_certify.md §12.3; proof/FORMAL.md row 47; #1314)

The covering of lemma 6b₁(M) tiles the region A₁ with open sets T₁, …, T_N. On each tile a certified disc gives a
solution f_m of the first-order system y′ = F(u, y), analytic on a disc D_m ⊃ T_m. Lemma G says that these solutions and
the analytic solution y⁺ on the open set G₀ glue to one analytic function on G₀ ∪ T₁ ∪ … ∪ T_N, provided each new tile
meets the union so far in a connected set that holds a point where f_m agrees with what is already built.

Here the system is on a complex normed space `E` (ℂⁿ in the note). `F : ℂ × E → E` is analytic at every point
(u, y) of a set Ω, and a *solution on S* (`Solves F Ω f S`) is a function with (u, f u) ∈ Ω and f′(u) = F(u, f u) at
each u ∈ S.

1. **Local uniqueness** (`local_unique`). The piece Mathlib lacks is the uniqueness of a complex-analytic solution at a
   regular point. Two solutions with the same value at q agree near q: F is Lipschitz in y near (q, f q) (it is
   strictly differentiable there), so the difference w has ‖w′‖ ≤ L‖w‖ near q, and Grönwall
   (`norm_le_gronwallBound_of_norm_deriv_right_le`) along the segment from q to u gives w(u) = 0.
2. **Uniqueness on a connected set** (`eqOn_of_solves`): analytic solutions on a connected open set that agree at one
   point agree everywhere (`AnalyticOnNhd.eqOn_of_preconnected_of_eventuallyEq`).
3. **The gluing** (`gluing`): induction over the tiles. Tiles are indexed from 0, `T 0, …, T (N - 1)` for the note's
   T₁, …, T_N; `U m = G₀ ∪ ⋃_{l < m} T l`. The glued function exists, is analytic on `U N`, equals `y` on `G₀` and
   `f m` on `T m`.

What stands for the covering's numbers (`lemma6b1_cover.py check`, A_certify.md §12.3):

| hypothesis of `gluing` | what the note's check supplies |
|---|---|
| `hG`, `hT`: `G₀`, `T m` open | the open sector |u| > 257, and the open polar rectangles a < |u| < b, \|arg u − φ\| < α |
| `hyA`, `hfA`: analytic | y⁺ on G₀ (lemma 6b₀ and the sector lemma); f_m on its disc D_m ⊃ T_m (lemma D; check C2) |
| `hyS`, `hfS`: solutions | the system is regular for u ≠ 0, and every tile has \|u\| > 18 (C8) |
| `hconn`: `T m ∩ U m` preconnected | C7: a union of polar rectangles linked by proven non-empty overlaps |
| `hq`: the agreement point | C3, C5, C6: q on the arc, on the ray, or s₀ ∈ G₀ |

Not in Lean: the numbers of C1–C8 (they are arb checks), that the 178 f_jk are solutions, and that the system of
lemma 6 has F analytic on the graph of each f_jk (Ω is a hypothesis here).

Each theorem that is not a control has a mutation in `review/MustFail1314.lean`. The controls are statements proved
false: `connected_control` (a disconnected T₀ ∩ G₀ and no glued function) and `agreement_control` (a tile
whose solution agrees with y⁺ nowhere).
-/

namespace DSS.LemmaG

open Set Filter Topology Metric

noncomputable section

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℂ E]

/-- `f` solves y′ = F(u, y) on `S`, with the graph inside Ω. -/
def Solves (F : ℂ × E → E) (Ω : Set (ℂ × E)) (f : ℂ → E) (S : Set ℂ) : Prop :=
  ∀ u ∈ S, (u, f u) ∈ Ω ∧ HasDerivAt f (F (u, f u)) u

/-- **Local uniqueness.** Two solutions of y′ = F(u, y) near q, with F analytic at (q, f₁ q) and the same value at q,
agree near q. -/
theorem local_unique {F : ℂ × E → E} {f₁ f₂ : ℂ → E} {q : ℂ} (hF : AnalyticAt ℂ F (q, f₁ q))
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

/-- **Uniqueness on a connected open set.** Two analytic solutions on a preconnected open set that agree at one point
agree on the set. F is analytic on the graph's set Ω. -/
theorem eqOn_of_solves {F : ℂ × E → E} {Ω : Set (ℂ × E)} (hF : ∀ z ∈ Ω, AnalyticAt ℂ F z)
    {M : Set ℂ} (hM : IsOpen M) (hMc : IsPreconnected M) {f₁ f₂ : ℂ → E}
    (a₁ : AnalyticOnNhd ℂ f₁ M) (a₂ : AnalyticOnNhd ℂ f₂ M) (s₁ : Solves F Ω f₁ M) (s₂ : Solves F Ω f₂ M)
    {q : ℂ} (hq : q ∈ M) (hfq : f₁ q = f₂ q) : EqOn f₁ f₂ M := by
  have hnhds : M ∈ 𝓝 q := hM.mem_nhds hq
  have e₁ : ∀ᶠ u in 𝓝 q, HasDerivAt f₁ (F (u, f₁ u)) u := by
    filter_upwards [hnhds] with u hu using (s₁ u hu).2
  have e₂ : ∀ᶠ u in 𝓝 q, HasDerivAt f₂ (F (u, f₂ u)) u := by
    filter_upwards [hnhds] with u hu using (s₂ u hu).2
  exact a₁.eqOn_of_preconnected_of_eventuallyEq a₂ hMc hq
    (local_unique (hF _ (s₁ q hq).1) e₁ e₂ hfq)

/-- A function equal to a solution on an open set is a solution there. -/
theorem solves_congr {F : ℂ × E → E} {Ω : Set (ℂ × E)} {f g : ℂ → E} {S : Set ℂ} (hS : IsOpen S)
    (h : Solves F Ω f S) (hfg : EqOn g f S) : Solves F Ω g S := by
  intro u hu
  obtain ⟨h1, h2⟩ := h u hu
  have hev : f =ᶠ[𝓝 u] g := by
    filter_upwards [hS.mem_nhds hu] with v hv using (hfg hv).symm
  rw [hfg hu]
  exact ⟨h1, (h2.congr_of_eventuallyEq hev.symm)⟩

/-- The set built after the first `m` tiles. -/
def U (G₀ : Set ℂ) (T : ℕ → Set ℂ) (m : ℕ) : Set ℂ := G₀ ∪ ⋃ l < m, T l

theorem isOpen_U {G₀ : Set ℂ} {T : ℕ → Set ℂ} (hG : IsOpen G₀) {m : ℕ} (hT : ∀ l < m, IsOpen (T l)) :
    IsOpen (U G₀ T m) := by
  unfold U
  exact hG.union (isOpen_iUnion fun l => isOpen_iUnion fun hl => hT l hl)

/-- **Lemma G, the gluing.** Let y be an analytic solution on the open set G₀ and, for m < N, f m an analytic solution
on the open set T m. Suppose each M m = T m ∩ (G₀ ∪ ⋃_{l < m} T l) is connected and holds a point q where f m agrees
with y (if q ∈ G₀) or with f l (if q ∈ T l, l < m). Then there is a function g, analytic on G₀ ∪ ⋃_{m < N} T m, equal
to y on G₀ and to f m on T m. -/
theorem gluing {F : ℂ × E → E} {Ω : Set (ℂ × E)} (hF : ∀ z ∈ Ω, AnalyticAt ℂ F z)
    {G₀ : Set ℂ} (hG : IsOpen G₀) {y : ℂ → E} (hyA : AnalyticOnNhd ℂ y G₀) (hyS : Solves F Ω y G₀)
    (N : ℕ) {T : ℕ → Set ℂ} {f : ℕ → ℂ → E} (hT : ∀ m < N, IsOpen (T m))
    (hfA : ∀ m < N, AnalyticOnNhd ℂ (f m) (T m)) (hfS : ∀ m < N, Solves F Ω (f m) (T m))
    (hconn : ∀ m < N, IsPreconnected (T m ∩ U G₀ T m))
    (hq : ∀ m < N, ∃ q ∈ T m ∩ U G₀ T m,
      (q ∈ G₀ ∧ f m q = y q) ∨ ∃ l < m, q ∈ T l ∧ f m q = f l q) :
    ∃ g : ℂ → E, AnalyticOnNhd ℂ g (U G₀ T N) ∧ EqOn g y G₀ ∧ ∀ m < N, EqOn g (f m) (T m) := by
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

/-! ### Controls -/

theorem solves_zero_of_locConst {y : ℂ → ℂ} {S : Set ℂ} (_hS : IsOpen S)
    (h : ∀ u ∈ S, ∃ c : ℂ, y =ᶠ[𝓝 u] fun _ => c) :
    Solves (fun _ : ℂ × ℂ => (0 : ℂ)) univ y S ∧ AnalyticOnNhd ℂ y S := by
  refine ⟨fun u hu => ⟨mem_univ _, ?_⟩, fun u hu => ?_⟩
  · obtain ⟨c, hc⟩ := h u hu
    exact (hasDerivAt_const u c).congr_of_eventuallyEq hc
  · obtain ⟨c, hc⟩ := h u hu
    exact analyticAt_const.congr hc.symm

/-- **Control.** Without the connectedness of T 0 ∩ G₀ the gluing fails: with F = 0, G₀ = {|Re u| > 1} and y = 1 for
Re u > 0 and 0 otherwise, and T₀ a disc meeting both halves, f₀ = 0 agrees with y at a point of the left half and no
function equals y on G₀ and f₀ on T₀. -/
theorem connected_control :
    ∃ (G₀ T₀ : Set ℂ) (y f₀ : ℂ → ℂ), IsOpen G₀ ∧ IsOpen T₀ ∧ AnalyticOnNhd ℂ y G₀ ∧ AnalyticOnNhd ℂ f₀ T₀ ∧
      Solves (fun _ : ℂ × ℂ => (0 : ℂ)) univ y G₀ ∧ Solves (fun _ : ℂ × ℂ => (0 : ℂ)) univ f₀ T₀ ∧
      (∃ q ∈ T₀ ∩ G₀, f₀ q = y q) ∧
      ¬ ∃ g : ℂ → ℂ, EqOn g y G₀ ∧ EqOn g f₀ T₀ := by
  classical
  set y : ℂ → ℂ := fun u => if 0 < u.re then 1 else 0 with hy
  have hG : IsOpen {u : ℂ | 1 < |u.re|} :=
    isOpen_lt continuous_const (continuous_abs.comp Complex.continuous_re)
  obtain ⟨hyS, hyA⟩ := solves_zero_of_locConst (y := y) hG (by
    intro u hu
    have hu' : 1 < |u.re| := hu
    rcases lt_or_ge 0 u.re with h | h
    · refine ⟨1, ?_⟩
      filter_upwards [(isOpen_lt continuous_const Complex.continuous_re).mem_nhds h] with v hv
      simp [hy, hv]
    · refine ⟨0, ?_⟩
      have h' : u.re < 0 := by
        rcases h.lt_or_eq with h | h
        · exact h
        · rw [h] at hu'; simp at hu'; linarith
      filter_upwards [(isOpen_lt Complex.continuous_re continuous_const).mem_nhds h'] with v hv
      simp [hy, not_lt.2 hv.le])
  obtain ⟨hfS, hfA⟩ := solves_zero_of_locConst (y := fun _ => (0 : ℂ)) (S := ball (0 : ℂ) 3) isOpen_ball
    (fun u _ => ⟨0, Filter.EventuallyEq.rfl⟩)
  refine ⟨_, ball (0 : ℂ) 3, y, fun _ => 0, hG, isOpen_ball, hyA, hfA, hyS, hfS, ⟨-2, ⟨?_, ?_⟩, ?_⟩, ?_⟩
  · (simp; norm_num)
  · show 1 < |(-2 : ℂ).re|; norm_num
  · simp [hy]
  · rintro ⟨g, hg1, hg2⟩
    have h2G : (2 : ℂ) ∈ {u : ℂ | 1 < |u.re|} := by show 1 < |(2 : ℂ).re|; norm_num
    have h2T : (2 : ℂ) ∈ ball (0 : ℂ) 3 := by (simp; norm_num)
    have a := hg1 h2G
    have b := hg2 h2T
    simp [hy] at a b
    rw [a] at b
    exact one_ne_zero b

/-- **Control.** Without an agreement point the gluing fails: y = 0 on a disc, f₀ = 1 on the same disc, which is
connected and non-empty. -/
theorem agreement_control :
    ∃ (G₀ T₀ : Set ℂ) (y f₀ : ℂ → ℂ), IsOpen G₀ ∧ IsOpen T₀ ∧ AnalyticOnNhd ℂ y G₀ ∧ AnalyticOnNhd ℂ f₀ T₀ ∧
      Solves (fun _ : ℂ × ℂ => (0 : ℂ)) univ y G₀ ∧ Solves (fun _ : ℂ × ℂ => (0 : ℂ)) univ f₀ T₀ ∧
      IsPreconnected (T₀ ∩ G₀) ∧ (T₀ ∩ G₀).Nonempty ∧
      ¬ ∃ g : ℂ → ℂ, EqOn g y G₀ ∧ EqOn g f₀ T₀ := by
  obtain ⟨hyS, hyA⟩ := solves_zero_of_locConst (y := fun _ => (0 : ℂ)) (S := ball (0 : ℂ) 1) isOpen_ball
    (fun u _ => ⟨0, Filter.EventuallyEq.rfl⟩)
  obtain ⟨hfS, hfA⟩ := solves_zero_of_locConst (y := fun _ => (1 : ℂ)) (S := ball (0 : ℂ) 1) isOpen_ball
    (fun u _ => ⟨1, Filter.EventuallyEq.rfl⟩)
  refine ⟨ball 0 1, ball 0 1, fun _ => 0, fun _ => 1, isOpen_ball, isOpen_ball, hyA, hfA, hyS, hfS, ?_,
    ⟨0, by simp⟩, ?_⟩
  · rw [inter_self]; exact (convex_ball (0 : ℂ) 1).isPreconnected
  · rintro ⟨g, hg1, hg2⟩
    have h0 : (0 : ℂ) ∈ ball (0 : ℂ) 1 := by simp
    have a := hg1 h0
    have b := hg2 h0
    simp only at a b
    rw [a] at b
    exact zero_ne_one b

end

end DSS.LemmaG
