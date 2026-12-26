import DSS.EchoFreeLiftAlg

/-!
# Theorem 1, the lift to x, item 3a: gluing solutions of E1–E4 (proof/FORMAL.md row 97; #1329)

`Solves n b c p m s`: at every x of s the fields have derivatives with E1–E4 (`DSS.CssConstraint.Eqs`) and M = 0.

* `eqs_solve`: E1–E4 at a point with x, x − c, x + c ≠ 0 determine the derivatives (`Gb`, `Gc`, `Gp`, `Gm`).
* `hasDerivAt_of_local`: a function continuous at x₀ with derivative g y at each y ≠ x₀ near x₀, g continuous at x₀,
  has the derivative g x₀ there (a local form of Mathlib's `hasDerivAt_of_hasDerivAt_of_ne`).
* `glue_solves`: fields that are continuous at x₀, solve E1–E4 near x₀ on both sides and have x₀, x₀ ± c ≠ 0 solve E1–E4 at x₀.

Not in Lean: that E1–E4 are the Einstein–scalar equations.
-/

namespace DSS.EchoFreeLiftGlue

open Set Filter Topology DSS.CssConstraint

noncomputable section

/-- The fields solve E1–E4 and M = 0 at the point x. -/
abbrev SolvesAt (n : ℝ) (b c p m : ℝ → ℝ) (x : ℝ) : Prop :=
  ∃ b' c' p' m' : ℝ, HasDerivAt b b' x ∧ HasDerivAt c c' x ∧ HasDerivAt p p' x ∧ HasDerivAt m m' x ∧
    Eqs n x (b x) (c x) (p x) (m x) b' c' p' m' ∧ Mc n x (b x) (c x) (p x) (m x) = 0

/-- The fields solve E1–E4 and M = 0 at every point of s. -/
def Solves (n : ℝ) (b c p m : ℝ → ℝ) (s : Set ℝ) : Prop := ∀ x ∈ s, SolvesAt n b c p m x

theorem solvesAt_congr {n x : ℝ} {b c p m b₀ c₀ p₀ m₀ : ℝ → ℝ} (h : SolvesAt n b₀ c₀ p₀ m₀ x)
    (hb : b =ᶠ[𝓝 x] b₀) (hc : c =ᶠ[𝓝 x] c₀) (hp : p =ᶠ[𝓝 x] p₀) (hm : m =ᶠ[𝓝 x] m₀) :
    SolvesAt n b c p m x := by
  obtain ⟨b', c', p', m', h1, h2, h3, h4, h5, h6⟩ := h
  unfold SolvesAt
  rw [hb.self_of_nhds, hc.self_of_nhds, hp.self_of_nhds, hm.self_of_nhds]
  exact ⟨b', c', p', m', h1.congr_of_eventuallyEq hb, h2.congr_of_eventuallyEq hc, h3.congr_of_eventuallyEq hp,
    h4.congr_of_eventuallyEq hm, h5, h6⟩

def Gb (n x b p m : ℝ) : ℝ := (b * (p ^ 2 + m ^ 2) - (n - 1) * b * (b - 1)) / x
def Gc (n x b c : ℝ) : ℝ := (n - 1) * c * (b - 1) / x
def Gp (n x b c p m : ℝ) : ℝ := ((n - 1) * c * (b - 1) * p - c * p + n / 2 * c * (p + m)) / (x * (x - c))
def Gm (n x b c p m : ℝ) : ℝ := (-((n - 1) * c * (b - 1)) * m + c * m - n / 2 * c * (p + m)) / (x * (x + c))

theorem eqs_solve {n x b c p m b' c' p' m' : ℝ} (h : Eqs n x b c p m b' c' p' m') (hx : x ≠ 0)
    (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    b' = Gb n x b p m ∧ c' = Gc n x b c ∧ p' = Gp n x b c p m ∧ m' = Gm n x b c p m := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold Gb; field_simp; linarith [h.e2]
  · unfold Gc; field_simp; linarith [h.e1]
  · unfold Gp; field_simp; linarith [h.e3]
  · unfold Gm; field_simp; linarith [h.e4]

theorem eqs_of_G {n x b c p m : ℝ} (hx : x ≠ 0) (h1 : x - c ≠ 0) (h2 : x + c ≠ 0) :
    Eqs n x b c p m (Gb n x b p m) (Gc n x b c) (Gp n x b c p m) (Gm n x b c p m) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold Gc; field_simp
  · unfold Gb; field_simp
  · unfold Gp; field_simp
  · unfold Gm; field_simp

theorem hasDerivAt_of_local {f g : ℝ → ℝ} {x δ : ℝ} (hδ : 0 < δ)
    (hd : ∀ y ∈ Ioo (x - δ) (x + δ), y ≠ x → HasDerivAt f (g y) y) (hf : ContinuousAt f x)
    (hg : ContinuousAt g x) : HasDerivAt f (g x) x := by
  have A : HasDerivWithinAt f (g x) (Ici x) x := by
    have diff : DifferentiableOn ℝ f (Ioo x (x + δ)) := fun y hy =>
      (hd y ⟨by linarith [hy.1], hy.2⟩ (ne_of_gt hy.1)).differentiableAt.differentiableWithinAt
    refine hasDerivWithinAt_Ici_of_tendsto_deriv diff hf.continuousWithinAt (Ioo_mem_nhdsGT (by linarith)) ?_
    have : Tendsto g (𝓝[>] x) (𝓝 (g x)) := tendsto_inf_left hg
    refine this.congr' ?_
    filter_upwards [Ioo_mem_nhdsGT (by linarith : x < x + δ)] with y hy
    exact (hd y ⟨by linarith [hy.1], hy.2⟩ (ne_of_gt hy.1)).deriv.symm
  have B : HasDerivWithinAt f (g x) (Iic x) x := by
    have diff : DifferentiableOn ℝ f (Ioo (x - δ) x) := fun y hy =>
      (hd y ⟨hy.1, by linarith [hy.2]⟩ (ne_of_lt hy.2)).differentiableAt.differentiableWithinAt
    refine hasDerivWithinAt_Iic_of_tendsto_deriv diff hf.continuousWithinAt (Ioo_mem_nhdsLT (by linarith)) ?_
    have : Tendsto g (𝓝[<] x) (𝓝 (g x)) := tendsto_inf_left hg
    refine this.congr' ?_
    filter_upwards [Ioo_mem_nhdsLT (by linarith : x - δ < x)] with y hy
    exact (hd y ⟨hy.1, by linarith [hy.2]⟩ (ne_of_lt hy.2)).deriv.symm
  simpa using B.union A

/-- **Gluing.** Fields continuous at x₀ that solve E1–E4 on both sides of x₀ (in a punctured neighborhood) and have
x₀, x₀ − c, x₀ + c ≠ 0 have derivatives at x₀ with E1–E4. -/
theorem glue_solves {n x₀ δ : ℝ} {b c p m : ℝ → ℝ} (hδ : 0 < δ)
    (hb : ContinuousAt b x₀) (hc : ContinuousAt c x₀) (hp : ContinuousAt p x₀) (hm : ContinuousAt m x₀)
    (hx : x₀ ≠ 0) (h1 : x₀ - c x₀ ≠ 0) (h2 : x₀ + c x₀ ≠ 0)
    (hloc : ∀ y ∈ Ioo (x₀ - δ) (x₀ + δ), y ≠ x₀ → ∃ b' c' p' m' : ℝ, HasDerivAt b b' y ∧ HasDerivAt c c' y ∧
      HasDerivAt p p' y ∧ HasDerivAt m m' y ∧ Eqs n y (b y) (c y) (p y) (m y) b' c' p' m') :
    ∃ b' c' p' m' : ℝ, HasDerivAt b b' x₀ ∧ HasDerivAt c c' x₀ ∧ HasDerivAt p p' x₀ ∧ HasDerivAt m m' x₀ ∧
      Eqs n x₀ (b x₀) (c x₀) (p x₀) (m x₀) b' c' p' m' := by
  have hev : ∀ᶠ y in 𝓝 x₀, y ≠ 0 ∧ y - c y ≠ 0 ∧ y + c y ≠ 0 := by
    have e1 : ContinuousAt (fun y => y - c y) x₀ := continuousAt_id.sub hc
    have e2 : ContinuousAt (fun y => y + c y) x₀ := continuousAt_id.add hc
    exact (continuousAt_id.eventually_ne hx).and ((e1.eventually_ne h1).and (e2.eventually_ne h2))
  obtain ⟨δ', hδ', hδ'a⟩ := Metric.eventually_nhds_iff.1 hev
  set d := min δ δ' with hd
  have hd0 : 0 < d := lt_min hδ hδ'
  have hloc' : ∀ y ∈ Ioo (x₀ - d) (x₀ + d), y ≠ x₀ →
      HasDerivAt b (Gb n y (b y) (p y) (m y)) y ∧ HasDerivAt c (Gc n y (b y) (c y)) y ∧
      HasDerivAt p (Gp n y (b y) (c y) (p y) (m y)) y ∧ HasDerivAt m (Gm n y (b y) (c y) (p y) (m y)) y := by
    intro y hy hne
    have hyδ : y ∈ Ioo (x₀ - δ) (x₀ + δ) := ⟨by linarith [hy.1, min_le_left δ δ'], by linarith [hy.2, min_le_left δ δ']⟩
    have hydist : dist y x₀ < δ' := by
      rw [Real.dist_eq, abs_lt]; constructor <;> linarith [hy.1, hy.2, min_le_right δ δ']
    obtain ⟨hy0, hy1, hy2⟩ := hδ'a hydist
    obtain ⟨b', c', p', m', hb', hc', hp', hm', he⟩ := hloc y hyδ hne
    obtain ⟨e1, e2, e3, e4⟩ := eqs_solve he hy0 hy1 hy2
    subst e1 e2 e3 e4
    exact ⟨hb', hc', hp', hm'⟩
  refine ⟨Gb n x₀ (b x₀) (p x₀) (m x₀), Gc n x₀ (b x₀) (c x₀), Gp n x₀ (b x₀) (c x₀) (p x₀) (m x₀),
    Gm n x₀ (b x₀) (c x₀) (p x₀) (m x₀), ?_, ?_, ?_, ?_, eqs_of_G hx h1 h2⟩
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).1) hb ?_
    unfold Gb
    exact ContinuousAt.div (by fun_prop) (by fun_prop) hx
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).2.1) hc ?_
    unfold Gc
    exact ContinuousAt.div (by fun_prop) (by fun_prop) hx
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).2.2.1) hp ?_
    unfold Gp
    exact ContinuousAt.div (by fun_prop) (by fun_prop) (mul_ne_zero hx h1)
  · refine hasDerivAt_of_local hd0 (fun y hy hne => (hloc' y hy hne).2.2.2) hm ?_
    unfold Gm
    exact ContinuousAt.div (by fun_prop) (by fun_prop) (mul_ne_zero hx h2)

end

end DSS.EchoFreeLiftGlue
