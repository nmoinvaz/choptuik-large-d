import DSS.NKComplexE
import DSS.NKHoloFix
import DSS.NKField

/-!
# The columns of `F̃′` are holomorphic in `e` (proof/A_all.md §7, "From nodes to the box"; row 78; #1329)

For the map `F̃` of `NKComplexE` (`H` frozen above `N₀`) and a holomorphic center `e ↦ x₀(e) = (Y(e), ω(e))` on an open
`U ⊆ ℂ`: if one ball `closedBall E₁ ε₁` of the field is contracted by `Φ̃(·; y, e)` with the constant `q < 1` for every
`e ∈ U` and every `y` within `R'` of `x₀(e)`, with `Φ̃(E₁) − E₁` below `(1 − q) ε₁` (the numbers of the note's `grow` on the
ellipse), then

* `E(e)`, the fixed point of `Φ̃` in the ball, is holomorphic on `U` (`holo_E`);
* `E(·; e)` is differentiable at `x₀(e)` and its derivative `d` solves `d = ∂_EΦ̃ d + ∂_yΦ̃` (`hasFDerivAt_EfT`);
* `colT e h = (F̃(·; e))′(x₀(e)) h`, the column of `F̃′`, is holomorphic on `U` (`holo_colT`).

`colT` is the derivative of the map `y ↦ F̃(y; e)` with the field `E(y; e)` (`EfT`), so `colT` is what it says; `F̃` is
`F` with `H̃` for `H` (`NKComplexE`), which differ at real `e` by the `τ` of the note: that difference is not proved here.
-/

set_option linter.unusedSectionVars false

namespace DSS.NKComplexCol

open Metric Set Filter Topology DSS.NKAlgebra DSS.NKComplexE DSS.NKHoloFix

local notation "C∞" => ((⊤ : ℕ∞) : WithTop ℕ∞)

variable {ρ : ℝ} [Fact (0 < ρ)]

/-- The space of `(E, (Y, ω), e)`. -/
abbrev T3 (ρ : ℝ) [Fact (0 < ρ)] : Type := S ρ × (S ρ × ℂ) × ℂ

/-- `Φ̃` as a function of `(E, (Y, ω), e)`. -/
noncomputable def PsiJ (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (t : T3 ρ) : S ρ := PhiT ρ N₀ t.2.2 t.2.1.2 t.2.1.1 t.1

/-- `F̃` for the field `E`, as a function of `(E, (Y, ω), e)`. -/
noncomputable def FJ (ρ : ℝ) [Fact (0 < ρ)] (t : T3 ρ) : S ρ × ℂ := FgenC ρ t.2.2 (fun _ => t.1) t.2.1

/-- The fixed point of `Φ̃(·; y, e)` in the ball `closedBall E₁ ε₁`, when there is one (`0` otherwise). -/
noncomputable def EfT (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (E₁ : S ρ) (ε₁ : ℝ) (e : ℂ) (y : S ρ × ℂ) : S ρ :=
  open scoped Classical in
  if h : ∃ E ∈ closedBall E₁ ε₁, E = PhiT ρ N₀ e y.2 y.1 E then h.choose else 0

/-- **The column of `F̃′`**: the derivative at `x₀` of `y ↦ F̃(y; e)`, with the field `E(y; e)`, applied to `h`. -/
noncomputable def colT (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (E₁ : S ρ) (ε₁ : ℝ) (e : ℂ) (x₀ h : S ρ × ℂ) : S ρ × ℂ :=
  fderiv ℂ (fun y : S ρ × ℂ => FgenC ρ e (fun y' => EfT ρ N₀ E₁ ε₁ e y') y) x₀ h

/-- **The numbers of `grow` on the ellipse** (a hypothesis of the note's kind): `x₀` is holomorphic on the open set `U`, the
points are good, and the ball of the field is contracted for every `e ∈ U` and `y` within `R'` of `x₀(e)`. -/
structure CNums (N₀ : ℕ) (U : Set ℂ) (x₀ : ℂ → S ρ × ℂ) (E₁ : S ρ) (ε₁ q R' : ℝ) : Prop where
  isOpen : IsOpen U
  diff : DifferentiableOn ℂ x₀ U
  good : ∀ e ∈ U, Good N₀ e (x₀ e).2
  ε_pos : 0 < ε₁
  q_nonneg : 0 ≤ q
  q_lt : q < 1
  R_pos : 0 < R'
  lip : ∀ e ∈ U, ∀ y : S ρ × ℂ, dist y (x₀ e) < R' →
    LipschitzOnWith q.toNNReal (PhiT ρ N₀ e y.2 y.1) (closedBall E₁ ε₁)
  res : ∀ e ∈ U, ∀ y : S ρ × ℂ, dist y (x₀ e) < R' → ‖PhiT ρ N₀ e y.2 y.1 E₁ - E₁‖ < (1 - q) * ε₁

section Fix

variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

theorem maps_ball (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') :
    MapsTo (PhiT ρ N₀ e y.2 y.1) (closedBall E₁ ε₁) (closedBall E₁ ε₁) := by
  intro E hE
  have h1 := (h.lip e he y hy).dist_le_mul E hE E₁ (mem_closedBall_self h.ε_pos.le)
  rw [Real.coe_toNNReal q h.q_nonneg] at h1
  have h2 := h.res e he y hy
  rw [mem_closedBall, dist_eq_norm] at hE ⊢
  simp only [dist_eq_norm] at h1
  calc ‖PhiT ρ N₀ e y.2 y.1 E - E₁‖ = ‖(PhiT ρ N₀ e y.2 y.1 E - PhiT ρ N₀ e y.2 y.1 E₁) + (PhiT ρ N₀ e y.2 y.1 E₁ - E₁)‖ := by
        congr 1; abel
    _ ≤ ‖PhiT ρ N₀ e y.2 y.1 E - PhiT ρ N₀ e y.2 y.1 E₁‖ + ‖PhiT ρ N₀ e y.2 y.1 E₁ - E₁‖ := norm_add_le _ _
    _ ≤ q * ‖E - E₁‖ + (1 - q) * ε₁ := add_le_add h1 h2.le
    _ ≤ q * ε₁ + (1 - q) * ε₁ := by gcongr; exact h.q_nonneg
    _ = ε₁ := by ring

theorem exists_fix (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') :
    ∃ E ∈ closedBall E₁ ε₁, E = PhiT ρ N₀ e y.2 y.1 E := by
  have hmap := maps_ball h he hy
  have hc : ContractingWith q.toNNReal (hmap.restrict (PhiT ρ N₀ e y.2 y.1) (closedBall E₁ ε₁) (closedBall E₁ ε₁)) :=
    ⟨by rw [← NNReal.coe_lt_coe, Real.coe_toNNReal q h.q_nonneg]; simpa using h.q_lt,
      (hmap.lipschitzOnWith_iff_restrict).1 (h.lip e he y hy)⟩
  obtain ⟨E, hE, hfix, -⟩ := hc.exists_fixedPoint' isClosed_closedBall.isComplete hmap (mem_closedBall_self h.ε_pos.le)
    (edist_ne_top _ _)
  exact ⟨E, hE, hfix.symm⟩

theorem fix_unique (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R')
    {E E' : S ρ} (hE : E ∈ closedBall E₁ ε₁) (hE' : E' ∈ closedBall E₁ ε₁) (h1 : E = PhiT ρ N₀ e y.2 y.1 E)
    (h2 : E' = PhiT ρ N₀ e y.2 y.1 E') : E = E' := by
  have := (h.lip e he y hy).dist_le_mul E hE E' hE'
  rw [Real.coe_toNNReal q h.q_nonneg, ← h1, ← h2] at this
  by_contra hne
  have hd : 0 < dist E E' := dist_pos.2 hne
  nlinarith [h.q_lt]

theorem EfT_spec (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') :
    EfT ρ N₀ E₁ ε₁ e y ∈ closedBall E₁ ε₁ ∧ EfT ρ N₀ E₁ ε₁ e y = PhiT ρ N₀ e y.2 y.1 (EfT ρ N₀ E₁ ε₁ e y) := by
  have hex := exists_fix h he hy
  unfold EfT
  simp only [hex, ↓reduceDIte]
  exact ⟨hex.choose_spec.1, hex.choose_spec.2⟩

theorem EfT_eq (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) {y : S ρ × ℂ} (hy : dist y (x₀ e) < R') {E : S ρ}
    (hE : E ∈ closedBall E₁ ε₁) (hf : E = PhiT ρ N₀ e y.2 y.1 E) : EfT ρ N₀ E₁ ε₁ e y = E := by
  obtain ⟨h1, h2⟩ := EfT_spec h he hy
  exact fix_unique h he hy h1 hE h2 hf

end Fix

/-- `Φ̃` at a fixed `e` as a function of `(E, y)`. -/
noncomputable def PhiE (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (e : ℂ) (p : S ρ × (S ρ × ℂ)) : S ρ :=
  PhiT ρ N₀ e p.2.2 p.2.1 p.1

section Smooth2

variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

theorem contDiffAt_PsiJ {t : T3 ρ} (h : Good N₀ t.2.2 t.2.1.2) : ContDiffAt ℂ C∞ (PsiJ ρ N₀) t := contDiffAt_PhiT h

theorem contDiffAt_FJ {t : T3 ρ} (h : t.2.1.2.re ≠ 0) : ContDiffAt ℂ C∞ (FJ ρ) t := contDiffAt_FgenC h

theorem differentiableAt_curve {g : ℂ → S ρ} {e : ℂ} (hg : DifferentiableAt ℂ g e) (hx : DifferentiableAt ℂ x₀ e) :
    DifferentiableAt ℂ (fun e => ((g e, x₀ e, e) : T3 ρ)) e :=
  hg.prodMk (hx.prodMk differentiableAt_id)

theorem holo_E (h : CNums N₀ U x₀ E₁ ε₁ q R') : DifferentiableOn ℂ (fun e => EfT ρ N₀ E₁ ε₁ e (x₀ e)) U := by
  have hR : ∀ e, dist (x₀ e) (x₀ e) < R' := fun e => by simpa using h.R_pos
  refine holo_fixedPoint (T := fun e v => PhiT ρ N₀ e (x₀ e).2 (x₀ e).1 v) h.isOpen h.ε_pos h.q_nonneg h.q_lt
    (fun e he => maps_ball h he (hR e)) (fun e he => h.lip e he _ (hR e)) ?_ _
    (fun e he => EfT_spec h he (hR e))
  intro g hg hgm e he
  have hn : U ∈ nhds e := h.isOpen.mem_nhds he
  have hc := differentiableAt_curve (x₀ := x₀) (hg.differentiableAt hn) (h.diff.differentiableAt hn)
  have hP : DifferentiableAt ℂ (PsiJ ρ N₀) ((g e, x₀ e, e) : T3 ρ) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := ((g e, x₀ e, e) : T3 ρ)) (h.good e he)).differentiableAt (by simp)
  exact (DifferentiableAt.comp (g := PsiJ ρ N₀) e hP hc).differentiableWithinAt

set_option maxHeartbeats 800000 in
theorem hasFDerivAt_EfT (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) :
    ∃ L : S ρ × ℂ →L[ℂ] S ρ, HasFDerivAt (EfT ρ N₀ E₁ ε₁ e) L (x₀ e) ∧
      (∀ k, L k - fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (L k, 0) =
        fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (0, k)) ∧
      ‖(fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))‖ ≤ q := by
  set x := x₀ e with hx
  set E₀ := EfT ρ N₀ E₁ ε₁ e x with hE₀
  have hR0 : dist x x < R' := by simpa using h.R_pos
  obtain ⟨hE₀m, hE₀f⟩ := EfT_spec h he hR0
  have hq1 : 0 < 1 - q := by linarith [h.q_lt]
  have hE₀E : ‖E₀ - E₁‖ < ε₁ := by
    have h1 := (h.lip e he x hR0).dist_le_mul E₀ hE₀m E₁ (mem_closedBall_self h.ε_pos.le)
    rw [Real.coe_toNNReal q h.q_nonneg] at h1
    simp only [dist_eq_norm] at h1
    have h2 := h.res e he x hR0
    have h3 : E₀ - E₁ = (PhiT ρ N₀ e x.2 x.1 E₀ - PhiT ρ N₀ e x.2 x.1 E₁) + (PhiT ρ N₀ e x.2 x.1 E₁ - E₁) := by
      rw [sub_add_sub_cancel, ← hE₀f]
    have h4 : ‖E₀ - E₁‖ < q * ‖E₀ - E₁‖ + (1 - q) * ε₁ := by
      calc ‖E₀ - E₁‖ = ‖(PhiT ρ N₀ e x.2 x.1 E₀ - PhiT ρ N₀ e x.2 x.1 E₁) + (PhiT ρ N₀ e x.2 x.1 E₁ - E₁)‖ := by rw [← h3]
        _ ≤ _ := norm_add_le _ _
        _ < q * ‖E₀ - E₁‖ + (1 - q) * ε₁ := add_lt_add_of_le_of_lt h1 h2
    nlinarith
  set ε := ε₁ - ‖E₀ - E₁‖ with hε
  have hεpos : 0 < ε := by linarith
  have hsub : closedBall E₀ ε ⊆ closedBall E₁ ε₁ := fun E hE => by
    rw [mem_closedBall, dist_eq_norm] at hE ⊢
    calc ‖E - E₁‖ = ‖(E - E₀) + (E₀ - E₁)‖ := by congr 1; abel
      _ ≤ ‖E - E₀‖ + ‖E₀ - E₁‖ := norm_add_le _ _
      _ ≤ ε₁ := by linarith
  have hgood := h.good e he
  have hΦ : DifferentiableAt ℂ (PhiE ρ N₀ e) (E₀, x) := by
    have h1 : DifferentiableAt ℂ (PsiJ ρ N₀) ((E₀, x, e) : T3 ρ) :=
      (contDiffAt_PsiJ (N₀ := N₀) (t := ((E₀, x, e) : T3 ρ)) hgood).differentiableAt (by simp)
    have h2 : DifferentiableAt ℂ (fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ)) (E₀, x) :=
      differentiableAt_fst.prodMk (differentiableAt_snd.prodMk (differentiableAt_const e))
    have h3 : PhiE ρ N₀ e = PsiJ ρ N₀ ∘ fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ) := rfl
    rw [h3]
    exact DifferentiableAt.comp (g := PsiJ ρ N₀) (E₀, x) h1 h2
  have hq' : ((q.toNNReal : NNReal) : ℝ) < 1 := by rw [Real.coe_toNNReal q h.q_nonneg]; exact h.q_lt
  have hnear : ∀ᶠ y in nhds x, dist y x < R' := Metric.ball_mem_nhds x h.R_pos
  have hcont : ContinuousAt (fun y : S ρ × ℂ => PhiT ρ N₀ e y.2 y.1 E₀) x := by
    have h1 : ContinuousAt (PsiJ ρ N₀) ((E₀, x, e) : T3 ρ) :=
      (contDiffAt_PsiJ (N₀ := N₀) (t := ((E₀, x, e) : T3 ρ)) hgood).continuousAt
    have h2 : ContinuousAt (fun y : S ρ × ℂ => ((E₀, y, e) : T3 ρ)) x :=
      continuousAt_const.prodMk (continuousAt_id.prodMk continuousAt_const)
    have h3 : (fun y : S ρ × ℂ => PhiT ρ N₀ e y.2 y.1 E₀) = PsiJ ρ N₀ ∘ fun y : S ρ × ℂ => ((E₀, y, e) : T3 ρ) := rfl
    rw [h3]
    exact ContinuousAt.comp (g := PsiJ ρ N₀) (x := x) h1 h2
  have hzero : Tendsto (fun y : S ρ × ℂ => ‖PhiT ρ N₀ e y.2 y.1 E₀ - E₀‖) (nhds x) (nhds 0) := by
    have := (hcont.sub (continuousAt_const (y := E₀))).norm
    have h0 : ‖PhiT ρ N₀ e x.2 x.1 E₀ - E₀‖ = 0 := by
      have h00 : PhiT ρ N₀ e x.2 x.1 E₀ = E₀ := hE₀f.symm
      rw [h00, sub_self, norm_zero]
    simpa [ContinuousAt, h0] using this
  have hsmall : ∀ᶠ y in nhds x, ‖PhiT ρ N₀ e y.2 y.1 E₀ - E₀‖ < (1 - q) * ε :=
    hzero.eventually (gt_mem_nhds (mul_pos hq1 hεpos))
  have hfix : ∀ᶠ y in nhds x, EfT ρ N₀ E₁ ε₁ e y = PhiE ρ N₀ e (EfT ρ N₀ E₁ ε₁ e y, y) := by
    filter_upwards [hnear] with y hy
    exact (EfT_spec h he hy).2
  have hlipy : ∀ᶠ y in nhds x, LipschitzOnWith q.toNNReal (fun E => PhiE ρ N₀ e (E, y)) (closedBall E₀ ε) := by
    filter_upwards [hnear] with y hy
    exact (h.lip e he y hy).mono hsub
  have hin : ∀ᶠ y in nhds x, EfT ρ N₀ E₁ ε₁ e y ∈ closedBall E₀ ε := by
    filter_upwards [hnear, hsmall] with y hy hs
    obtain ⟨hym, hyf⟩ := EfT_spec h he hy
    have h1 := (h.lip e he y hy).dist_le_mul _ hym E₀ hE₀m
    rw [Real.coe_toNNReal q h.q_nonneg] at h1
    simp only [dist_eq_norm] at h1
    have h3 : EfT ρ N₀ E₁ ε₁ e y - E₀ = (PhiT ρ N₀ e y.2 y.1 (EfT ρ N₀ E₁ ε₁ e y) - PhiT ρ N₀ e y.2 y.1 E₀) +
        (PhiT ρ N₀ e y.2 y.1 E₀ - E₀) := by
      rw [sub_add_sub_cancel, ← hyf]
    have h4 : ‖EfT ρ N₀ E₁ ε₁ e y - E₀‖ ≤ q * ‖EfT ρ N₀ E₁ ε₁ e y - E₀‖ + ‖PhiT ρ N₀ e y.2 y.1 E₀ - E₀‖ := by
      calc ‖EfT ρ N₀ E₁ ε₁ e y - E₀‖ = ‖(PhiT ρ N₀ e y.2 y.1 (EfT ρ N₀ E₁ ε₁ e y) - PhiT ρ N₀ e y.2 y.1 E₀) +
          (PhiT ρ N₀ e y.2 y.1 E₀ - E₀)‖ := by rw [← h3]
        _ ≤ _ := norm_add_le _ _
        _ ≤ _ := add_le_add h1 le_rfl
    rw [mem_closedBall, dist_eq_norm]
    nlinarith
  obtain ⟨L, hL, hLeq⟩ := DSS.NKFixed.hasFDerivAt_fixedPoint (Φ := PhiE ρ N₀ e)
    (D := fderiv ℂ (PhiE ρ N₀ e) (E₀, x)) (E₀ := E₀) (x₀ := x) (Ef := EfT ρ N₀ E₁ ε₁ e) (q := q.toNNReal) (ε := ε)
    hΦ.hasFDerivAt hq' hεpos rfl hfix hlipy hin
  refine ⟨L, hL, hLeq, ?_⟩
  have hAE : HasFDerivAt (fun E => PhiE ρ N₀ e (E, x))
      ((fderiv ℂ (PhiE ρ N₀ e) (E₀, x)).comp (ContinuousLinearMap.inl ℂ (S ρ) (S ρ × ℂ))) E₀ :=
    HasFDerivAt.comp (g := PhiE ρ N₀ e) E₀ hΦ.hasFDerivAt
      ((hasFDerivAt_id E₀).prodMk (hasFDerivAt_const x E₀))
  have hl : LipschitzOnWith q.toNNReal (fun E => PhiE ρ N₀ e (E, x)) (closedBall E₀ ε) :=
    (h.lip e he x hR0).mono hsub
  have := hAE.le_of_lipschitzOn (closedBall_mem_nhds E₀ hεpos) hl
  rwa [Real.coe_toNNReal q h.q_nonneg] at this

end Smooth2

section Col

variable {N₀ : ℕ} {U : Set ℂ} {x₀ : ℂ → S ρ × ℂ} {E₁ : S ρ} {ε₁ q R' : ℝ}

/-- The point `(E(e), x₀(e), e)`. -/
noncomputable def gam (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (x₀ : ℂ → S ρ × ℂ) (E₁ : S ρ) (ε₁ : ℝ) (e : ℂ) : T3 ρ :=
  (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e, e)

theorem differentiableOn_gam (h : CNums N₀ U x₀ E₁ ε₁ q R') : DifferentiableOn ℂ (gam ρ N₀ x₀ E₁ ε₁) U := by
  intro e he
  have hn : U ∈ nhds e := h.isOpen.mem_nhds he
  exact ((holo_E h).differentiableAt hn |>.prodMk ((h.diff.differentiableAt hn).prodMk differentiableAt_id)).differentiableWithinAt

theorem fderiv_PhiE {E₀ : S ρ} {y : S ρ × ℂ} {e : ℂ} (hg : DifferentiableAt ℂ (PsiJ ρ N₀) ((E₀ : S ρ), y, e)) :
    fderiv ℂ (PhiE ρ N₀ e) (E₀, y) = (fderiv ℂ (PsiJ ρ N₀) (E₀, y, e)).comp
      ((ContinuousLinearMap.fst ℂ (S ρ) (S ρ × ℂ)).prod ((ContinuousLinearMap.snd ℂ (S ρ) (S ρ × ℂ)).prod 0)) := by
  have h1 : HasFDerivAt (fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ))
      ((ContinuousLinearMap.fst ℂ (S ρ) (S ρ × ℂ)).prod ((ContinuousLinearMap.snd ℂ (S ρ) (S ρ × ℂ)).prod 0)) (E₀, y) :=
    (hasFDerivAt_fst).prodMk ((hasFDerivAt_snd).prodMk (hasFDerivAt_const e _))
  have h2 : PhiE ρ N₀ e = PsiJ ρ N₀ ∘ fun p : S ρ × (S ρ × ℂ) => ((p.1, p.2, e) : T3 ρ) := rfl
  rw [h2]
  exact (HasFDerivAt.comp (g := PsiJ ρ N₀) (E₀, y) hg.hasFDerivAt h1).fderiv

/-- `∂_EΦ̃` at `γ(e)`. -/
noncomputable def Aop' (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (x₀ : ℂ → S ρ × ℂ) (E₁ : S ρ) (ε₁ : ℝ) (e : ℂ) : S ρ →L[ℂ] S ρ :=
  (fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e)).comp (ContinuousLinearMap.inl ℂ (S ρ) ((S ρ × ℂ) × ℂ))

theorem holo_fderiv_PsiJ (h : CNums N₀ U x₀ E₁ ε₁ q R') :
    DifferentiableOn ℂ (fun e => fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e)) U := by
  intro e he
  have hc : ContDiffAt ℂ C∞ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    contDiffAt_PsiJ (N₀ := N₀) (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he)
  have hf : ContDiffAt ℂ 1 (fderiv ℂ (PsiJ ρ N₀)) (gam ρ N₀ x₀ E₁ ε₁ e) := hc.fderiv_right (m := 1) (by simp)
  exact ((hf.differentiableAt (by simp)).comp e
    ((differentiableOn_gam h e he).differentiableAt (h.isOpen.mem_nhds he))).differentiableWithinAt

theorem holo_fderiv_FJ (h : CNums N₀ U x₀ E₁ ε₁ q R') :
    DifferentiableOn ℂ (fun e => fderiv ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e)) U := by
  intro e he
  have hc : ContDiffAt ℂ C∞ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    contDiffAt_FJ (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he).1
  have hf : ContDiffAt ℂ 1 (fderiv ℂ (FJ ρ)) (gam ρ N₀ x₀ E₁ ε₁ e) := hc.fderiv_right (m := 1) (by simp)
  exact ((hf.differentiableAt (by simp)).comp e
    ((differentiableOn_gam h e he).differentiableAt (h.isOpen.mem_nhds he))).differentiableWithinAt

theorem norm_Aop'_lt (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) : ‖Aop' ρ N₀ x₀ E₁ ε₁ e‖ < 1 := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  have hg : DifferentiableAt ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he)).differentiableAt (by simp)
  have := fderiv_PhiE (N₀ := N₀) (e := e) hg
  rw [this] at hAle
  exact lt_of_le_of_lt hAle h.q_lt

/-- `d(e) = (1 − ∂_EΦ̃)⁻¹ ∂_yΦ̃ h`, the derivative of the field in the direction `h`. -/
noncomputable def dT (ρ : ℝ) [Fact (0 < ρ)] (N₀ : ℕ) (x₀ : ℂ → S ρ × ℂ) (E₁ : S ρ) (ε₁ : ℝ) (hd : S ρ × ℂ) (e : ℂ) : S ρ :=
  (Ring.inverse (1 - Aop' ρ N₀ x₀ E₁ ε₁ e))
    (fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) ((0 : S ρ), (hd, (0 : ℂ))))

theorem holo_dT (h : CNums N₀ U x₀ E₁ ε₁ q R') (hd : S ρ × ℂ) :
    DifferentiableOn ℂ (dT ρ N₀ x₀ E₁ ε₁ hd) U := by
  have hJ := holo_fderiv_PsiJ h
  have hA : DifferentiableOn ℂ (fun e => Aop' ρ N₀ x₀ E₁ ε₁ e) U := fun e he =>
    (((hJ e he).differentiableAt (h.isOpen.mem_nhds he)).clm_comp (differentiableAt_const _)).differentiableWithinAt
  have hb : DifferentiableOn ℂ (fun e => fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) ((0 : S ρ), (hd, (0 : ℂ)))) U :=
    fun e he => (((hJ e he).differentiableAt (h.isOpen.mem_nhds he)).clm_apply (differentiableAt_const _)).differentiableWithinAt
  exact holo_inverse_apply h.isOpen hA hb (fun e he => norm_Aop'_lt h he)

theorem FgenC_comp (e : ℂ) (G : S ρ × ℂ → S ρ) :
    (fun y : S ρ × ℂ => FgenC ρ e (fun y' => G y') y) = FJ ρ ∘ fun y : S ρ × ℂ => ((G y, y, e) : T3 ρ) := rfl

theorem L_eq_dT (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) (hd : S ρ × ℂ) {L : S ρ × ℂ →L[ℂ] S ρ}
    (hLeq : ∀ k : S ρ × ℂ, L k - fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (L k, 0) =
        fderiv ℂ (PhiE ρ N₀ e) (EfT ρ N₀ E₁ ε₁ e (x₀ e), x₀ e) (0, k)) : L hd = dT ρ N₀ x₀ E₁ ε₁ hd e := by
  have hg : DifferentiableAt ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    (contDiffAt_PsiJ (N₀ := N₀) (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he)).differentiableAt (by simp)
  have hD := fderiv_PhiE (N₀ := N₀) (e := e) hg
  have h1 := hLeq hd
  rw [hD] at h1
  have h1' : L hd - Aop' ρ N₀ x₀ E₁ ε₁ e (L hd) =
      fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) ((0 : S ρ), (hd, (0 : ℂ))) := h1
  set u := Units.oneSub (Aop' ρ N₀ x₀ E₁ ε₁ e) (norm_Aop'_lt h he) with hu
  have hu' : (u : S ρ →L[ℂ] S ρ) = 1 - Aop' ρ N₀ x₀ E₁ ε₁ e := Units.val_oneSub _ _
  have h3 : (u : S ρ →L[ℂ] S ρ) (L hd) = fderiv ℂ (PsiJ ρ N₀) (gam ρ N₀ x₀ E₁ ε₁ e) ((0 : S ρ), (hd, (0 : ℂ))) := by
    rw [hu']; simpa using h1'
  unfold dT
  rw [← hu', Ring.inverse_unit, ← h3]
  exact (congrArg (fun T : S ρ →L[ℂ] S ρ => T (L hd)) u.inv_mul).symm

theorem colT_eq (h : CNums N₀ U x₀ E₁ ε₁ q R') {e : ℂ} (he : e ∈ U) (hd : S ρ × ℂ) :
    colT ρ N₀ E₁ ε₁ e (x₀ e) hd = fderiv ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e) (dT ρ N₀ x₀ E₁ ε₁ hd e, (hd, (0 : ℂ))) := by
  obtain ⟨L, hL, hLeq, hAle⟩ := hasFDerivAt_EfT h he
  have hFd : DifferentiableAt ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e) :=
    (contDiffAt_FJ (t := gam ρ N₀ x₀ E₁ ε₁ e) (h.good e he).1).differentiableAt (by simp)
  have hin : HasFDerivAt (fun y : S ρ × ℂ => ((EfT ρ N₀ E₁ ε₁ e y, y, e) : T3 ρ))
      (L.prod ((ContinuousLinearMap.id ℂ (S ρ × ℂ)).prod 0)) (x₀ e) :=
    hL.prodMk ((hasFDerivAt_id _).prodMk (hasFDerivAt_const e _))
  have hcomp := HasFDerivAt.comp (g := FJ ρ) (x₀ e) hFd.hasFDerivAt hin
  unfold colT
  rw [FgenC_comp (ρ := ρ) e (EfT ρ N₀ E₁ ε₁ e), hcomp.fderiv, ← L_eq_dT h he hd hLeq]
  rfl

theorem holo_colT (h : CNums N₀ U x₀ E₁ ε₁ q R') (hd : S ρ × ℂ) :
    DifferentiableOn ℂ (fun e => colT ρ N₀ E₁ ε₁ e (x₀ e) hd) U := by
  have hJF := holo_fderiv_FJ h
  have hdd := holo_dT h hd
  have hfin : DifferentiableOn ℂ (fun e => fderiv ℂ (FJ ρ) (gam ρ N₀ x₀ E₁ ε₁ e)
      (dT ρ N₀ x₀ E₁ ε₁ hd e, (hd, (0 : ℂ)))) U := by
    intro e he
    have hn' := h.isOpen.mem_nhds he
    exact (((hJF e he).differentiableAt hn').clm_apply
      (((hdd e he).differentiableAt hn').prodMk (differentiableAt_const _))).differentiableWithinAt
  exact hfin.congr fun e he => colT_eq h he hd

end Col

end DSS.NKComplexCol
