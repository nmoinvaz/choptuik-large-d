import DSS.StripLemma1
import DSS.StripStep2
import Mathlib.Analysis.Real.Pi.Bounds

/-!
# Step 2 of Theorem A for the strip: the `a_i` of Lemma 1 and the solution on the horizontal rays (#1329, leanstrip)

With `ζ = ζ(ω)` (the inverse of the Schwarz-Christoffel map, `Zup` from above the slit, `Zlo` from below) and
`ζ_ω = ζ(ζ + κ)/(L(ζ − 1))`, the functions of the note are

* `a₁ = (ln(ζ − 1))_ω = ζ(ζ + κ)/(L(ζ − 1)²)` (`aOne`), `a₂ = (ln ζ)_ω = (ζ + κ)/(L(ζ − 1))` (`aTwo`),
  `a₃ = (ln(ζ + κ))_ω = ζ/(L(ζ − 1))` (`aThree`).

* `ai_bound_up`, `ai_bound_lo`: at a point of the open strip above (below) the slit, `|a_i| ≤ 4/d` (Lemma 1, `lemma1_up`,
  `lemma1_lo`, with `ζ_ω` the derivative of the inverse).
* `step2_upper`: on `Wup R L` (the part of the closed upper channel of Ω₁ that the horizontal rays reach: `R ≤ y ≤ Lπ`, or
  `0 ≤ y ≤ R` and `x ≥ R`), for `R ≥ 128`, `R ≤ L`, `R ≤ M` (the note's `λ ≥ 2R`, `L, M ≥ λ/2`) there is one bounded
  continuous `e`, `|e| ≤ 1/2`, with `e = T e` (equation (3) on horizontal rays); `e` is holomorphic on the interior and real
  on the top line and on the upper side of the slit.  `step2_lower` is the same below the slit with `Zlo`.

`step2_upper` and `step2_lower` also give the ODE (2) for `e` in the interior (`e' = e + b`) and that `e` is the only continuous
`e'`, `|e'| ≤ 1/2`, that solves it there (the note's "the only one that is bounded").  `lemma1_note_up`, `lemma1_note_lo`,
`lemma1_note_st`: `|a_i| ≤ 4/d` in the note's parameters (`d = min(|ω|, πλ/4)` with `λ = nκ/(1 + κ)`; `d = min(|ω|, πN/2)`).

Not in Lean: the diagonal part of Ω₁ (`x − y ≤ −2R`, reached by the diagonal path of the note), where the integral depends on the
path and its independence (Cauchy on a region that is not convex, or the flow of a holomorphic ODE) is not proved; so `e` is
not constructed near the cone, which lies in that part (`StripCone.lean` takes it as a hypothesis).
-/

set_option autoImplicit false

namespace DSS.Strip

open Real Set Metric Filter Topology BoundedContinuousFunction

noncomputable def aOne (M L : ℝ) (ζ : ℂ) : ℂ := ζ * (ζ + ((L / M : ℝ) : ℂ)) / ((L : ℂ) * (ζ - 1) ^ 2)
noncomputable def aTwo (M L : ℝ) (ζ : ℂ) : ℂ := (ζ + ((L / M : ℝ) : ℂ)) / ((L : ℂ) * (ζ - 1))
noncomputable def aThree (L : ℝ) (ζ : ℂ) : ℂ := ζ / ((L : ℂ) * (ζ - 1))

theorem ai_of_bound (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) (B : ℝ)
    (h : ∀ c₀ : ℝ, (c₀ = 0 ∨ c₀ = -(L / M) ∨ c₀ = 1) →
      ‖(L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ))))⁻¹ / (ζ - c₀)‖ ≤ B) :
    ‖aOne M L ζ‖ ≤ B ∧ ‖aTwo M L ζ‖ ≤ B ∧ ‖aThree L ζ‖ ≤ B := by
  have hk : 0 < L / M := div_pos hL hM
  have hz0 : ζ ≠ 0 := fun h => by rw [h] at hζ; simp at hζ
  have hz1 : ζ - 1 ≠ 0 := fun h => by
    have := congrArg Complex.im h; simp at this; linarith
  have hzk : ζ + ((L / M : ℝ) : ℂ) ≠ 0 := fun h => by
    have := congrArg Complex.im h; simp at this; linarith
  have hL' : (L : ℂ) ≠ 0 := by exact_mod_cast hL.ne'
  obtain ⟨κc, hκc⟩ : ∃ κc : ℂ, κc = ((L / M : ℝ) : ℂ) := ⟨_, rfl⟩
  have hneg : (((-(L / M) : ℝ)) : ℂ) = -κc := by rw [Complex.ofReal_neg, hκc]
  rw [← hκc] at hzk h
  unfold aOne aTwo aThree
  rw [← hκc]
  have hz2 : ζ + κc ≠ 0 := hzk
  have h1 := h 1 (Or.inr (Or.inr rfl))
  have h2 := h 0 (Or.inl rfl)
  have h3 := h (-(L / M)) (Or.inr (Or.inl rfl))
  rw [Complex.ofReal_one] at h1
  rw [Complex.ofReal_zero, sub_zero] at h2
  rw [hneg] at h3
  refine ⟨?_, ?_, ?_⟩
  · convert h1 using 2
    field_simp
  · convert h2 using 2
    field_simp
  · convert h3 using 2
    have : ζ - -κc = ζ + κc := by ring
    rw [this]
    field_simp

theorem Zup_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (h0 : 0 < ω.im) (h1 : ω.im < L * π) :
    HasDerivAt (Zup M L) (L * (Zup M L ω - 1) / (Zup M L ω * (Zup M L ω + ((L / M : ℝ) : ℂ))))⁻¹ ω := by
  obtain ⟨hc, hsp, -⟩ := Zup_package M L hM hL
  have hopen : IsOpen {w : ℂ | 0 < w.im ∧ w.im < L * π} :=
    (isOpen_lt continuous_const Complex.continuous_im).inter (isOpen_lt Complex.continuous_im continuous_const)
  have hsubY : {w : ℂ | 0 < w.im ∧ w.im < L * π} ⊆ Yup L := fun w hw =>
    ⟨hw.1.le, hw.2.le, fun h => by rw [h] at hw; simp at hw⟩
  have hmem : ω ∈ {w : ℂ | 0 < w.im ∧ w.im < L * π} := ⟨h0, h1⟩
  have hwS : ∀ w ∈ {w : ℂ | 0 < w.im ∧ w.im < L * π}, w ∈ stripSet M L := by
    intro w hw
    have hMπ : 0 < M * π := by positivity
    exact ⟨⟨by linarith [hw.1], hw.2⟩, fun h => by linarith [hw.1, h.1]⟩
  have hζ : 0 < (Zup M L ω).im := (hsp ω (hsubY hmem)).2.2.1 (hwS ω hmem)
  have hcont : ContinuousAt (Zup M L) ω :=
    (hc.continuousAt (Filter.mem_of_superset (hopen.mem_nhds hmem) hsubY))
  refine HasDerivAt.of_local_left_inverse (f := omegaML M L) hcont (omegaML_hasDerivAt M L hM hL hζ)
    (omegaML_deriv_ne M L hM hL hζ) ?_
  filter_upwards [hopen.mem_nhds hmem] with y hy
  exact (hsp y (hsubY hy)).2.1

theorem Zlo_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (h0 : -(M * π) < ω.im) (h1 : ω.im < 0) :
    HasDerivAt (Zlo M L) (L * (Zlo M L ω - 1) / (Zlo M L ω * (Zlo M L ω + ((L / M : ℝ) : ℂ))))⁻¹ ω := by
  obtain ⟨hc, hsp, -⟩ := Zlo_package M L hM hL
  have hopen : IsOpen {w : ℂ | -(M * π) < w.im ∧ w.im < 0} :=
    (isOpen_lt continuous_const Complex.continuous_im).inter (isOpen_lt Complex.continuous_im continuous_const)
  have hsubY : {w : ℂ | -(M * π) < w.im ∧ w.im < 0} ⊆ Ylo M := fun w hw =>
    ⟨hw.1.le, hw.2.le, fun h => by rw [h] at hw; simp at hw⟩
  have hmem : ω ∈ {w : ℂ | -(M * π) < w.im ∧ w.im < 0} := ⟨h0, h1⟩
  have hLπ : 0 < L * π := by positivity
  have hwS : ∀ w ∈ {w : ℂ | -(M * π) < w.im ∧ w.im < 0}, w ∈ stripSet M L := by
    intro w hw
    exact ⟨⟨hw.1, by linarith [hw.2]⟩, fun h => by linarith [hw.2, h.1]⟩
  have hζ : 0 < (Zlo M L ω).im := (hsp ω (hsubY hmem)).2.2.1 (hwS ω hmem)
  have hcont : ContinuousAt (Zlo M L) ω :=
    (hc.continuousAt (Filter.mem_of_superset (hopen.mem_nhds hmem) hsubY))
  refine HasDerivAt.of_local_left_inverse (f := omegaML M L) hcont (omegaML_hasDerivAt M L hM hL hζ)
    (omegaML_deriv_ne M L hM hL hζ) ?_
  filter_upwards [hopen.mem_nhds hmem] with y hy
  exact (hsp y (hsubY hy)).2.1

theorem Zst_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ stripSet M L) :
    HasDerivAt (Zst M L) (L * (Zst M L ω - 1) / (Zst M L ω * (Zst M L ω + ((L / M : ℝ) : ℂ))))⁻¹ ω := by
  obtain ⟨hc, hsp, -⟩ := Zst_package M L hM hL
  have hsubY : stripSet M L ⊆ Yst M L := fun w hw => ⟨hw.1.1.le, hw.1.2.le, hw.2⟩
  have hζ : 0 < (Zst M L ω).im := (hsp ω (hsubY hω)).2.2.1 hω
  have hcont : ContinuousAt (Zst M L) ω :=
    hc.continuousAt (Filter.mem_of_superset ((stripSet_isOpen M L).mem_nhds hω) hsubY)
  refine HasDerivAt.of_local_left_inverse (f := omegaML M L) hcont (omegaML_hasDerivAt M L hM hL hζ)
    (omegaML_deriv_ne M L hM hL hζ) ?_
  filter_upwards [(stripSet_isOpen M L).mem_nhds hω] with y hy
  exact (hsp y (hsubY hy)).2.1

theorem ai_bound_st (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdN : 2 * d ≤ (M + L) * π) (hre : ω.re ≤ 0) (hω : ω ∈ stripSet M L) :
    ‖aOne M L (Zst M L ω)‖ ≤ 4 / d ∧ ‖aTwo M L (Zst M L ω)‖ ≤ 4 / d ∧
      ‖aThree L (Zst M L ω)‖ ≤ 4 / d := by
  obtain ⟨F, hF, hFω, hFZ, hbound⟩ := lemma1_st M L hM hL hd hdω hdN hre hω.1.1.le hω.1.2.le
  have hopen : IsOpen {w : ℂ | -(M * π) < w.im ∧ w.im < L * π} :=
    (isOpen_lt continuous_const Complex.continuous_im).inter (isOpen_lt Complex.continuous_im continuous_const)
  have hev : F =ᶠ[𝓝 ω] Zst M L := by
    filter_upwards [Metric.ball_mem_nhds ω hd,
      hopen.mem_nhds (show ω ∈ {w : ℂ | -(M * π) < w.im ∧ w.im < L * π} from hω.1)] with w hw hw'
    exact hFZ w hw hw'.1 hw'.2
  have hder : deriv F ω = (L * (Zst M L ω - 1) / (Zst M L ω * (Zst M L ω + ((L / M : ℝ) : ℂ))))⁻¹ := by
    rw [hev.deriv_eq]
    exact (Zst_hasDerivAt M L hM hL hω).deriv
  have hωY : ω ∈ Yst M L := ⟨hω.1.1.le, hω.1.2.le, hω.2⟩
  have hζ : 0 < (Zst M L ω).im := ((Zst_package M L hM hL).2.1 ω hωY).2.2.1 hω
  exact ai_of_bound M L hM hL hζ (4 / d) (fun c₀ hc => by
    have := hbound c₀ hc
    rwa [hder] at this)

theorem ai_bound_up (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : 0 < ω.im) (h1 : ω.im < L * π) :
    ‖aOne M L (Zup M L ω)‖ ≤ 4 / d ∧ ‖aTwo M L (Zup M L ω)‖ ≤ 4 / d ∧
      ‖aThree L (Zup M L ω)‖ ≤ 4 / d := by
  obtain ⟨F, hF, hFω, hFZ, hbound⟩ := lemma1_up M L hM hL hd hdω hdL hdM h0.le h1.le
  have hopen : IsOpen {w : ℂ | 0 < w.im ∧ w.im < L * π} :=
    (isOpen_lt continuous_const Complex.continuous_im).inter (isOpen_lt Complex.continuous_im continuous_const)
  have hev : F =ᶠ[𝓝 ω] Zup M L := by
    filter_upwards [Metric.ball_mem_nhds ω hd, hopen.mem_nhds (show ω ∈ {w : ℂ | 0 < w.im ∧ w.im < L * π} from ⟨h0, h1⟩)]
      with w hw hw'
    exact hFZ w hw hw'.1 hw'.2
  have hder : deriv F ω = (L * (Zup M L ω - 1) / (Zup M L ω * (Zup M L ω + ((L / M : ℝ) : ℂ))))⁻¹ := by
    rw [hev.deriv_eq]
    exact (Zup_hasDerivAt M L hM hL h0 h1).deriv
  have hωY : ω ∈ Yup L := ⟨h0.le, h1.le, fun h => by rw [h] at h0; simp at h0⟩
  have hωS : ω ∈ stripSet M L := by
    have hMπ : 0 < M * π := by positivity
    exact ⟨⟨by linarith, h1⟩, fun h => by linarith [h.1]⟩
  have hζ : 0 < (Zup M L ω).im := ((Zup_package M L hM hL).2.1 ω hωY).2.2.1 hωS
  exact ai_of_bound M L hM hL hζ (4 / d) (fun c₀ hc => by
    have := hbound c₀ hc
    rwa [hder] at this)

theorem ai_bound_lo (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} {d : ℝ} (hd : 0 < d) (hdω : d ≤ ‖ω‖)
    (hdL : 2 * d ≤ L * π) (hdM : 2 * d ≤ M * π) (h0 : -(M * π) < ω.im) (h1 : ω.im < 0) :
    ‖aOne M L (Zlo M L ω)‖ ≤ 4 / d ∧ ‖aTwo M L (Zlo M L ω)‖ ≤ 4 / d ∧
      ‖aThree L (Zlo M L ω)‖ ≤ 4 / d := by
  obtain ⟨F, hF, hFω, hFZ, hbound⟩ := lemma1_lo M L hM hL hd hdω hdL hdM h0.le h1.le
  have hopen : IsOpen {w : ℂ | -(M * π) < w.im ∧ w.im < 0} :=
    (isOpen_lt continuous_const Complex.continuous_im).inter (isOpen_lt Complex.continuous_im continuous_const)
  have hev : F =ᶠ[𝓝 ω] Zlo M L := by
    filter_upwards [Metric.ball_mem_nhds ω hd,
      hopen.mem_nhds (show ω ∈ {w : ℂ | -(M * π) < w.im ∧ w.im < 0} from ⟨h0, h1⟩)] with w hw hw'
    exact hFZ w hw hw'.1 hw'.2
  have hder : deriv F ω = (L * (Zlo M L ω - 1) / (Zlo M L ω * (Zlo M L ω + ((L / M : ℝ) : ℂ))))⁻¹ := by
    rw [hev.deriv_eq]
    exact (Zlo_hasDerivAt M L hM hL h0 h1).deriv
  have hωY : ω ∈ Ylo M := ⟨h0.le, h1.le, fun h => by rw [h] at h1; simp at h1⟩
  have hLπ : 0 < L * π := by positivity
  have hωS : ω ∈ stripSet M L := ⟨⟨h0, by linarith⟩, fun h => by linarith [h.1]⟩
  have hζ : 0 < (Zlo M L ω).im := ((Zlo_package M L hM hL).2.1 ω hωY).2.2.1 hωS
  exact ai_of_bound M L hM hL hζ (4 / d) (fun c₀ hc => by
    have := hbound c₀ hc
    rwa [hder] at this)

/-- The part of the upper channel of Ω₁ that the horizontal rays reach. -/
def Wup (R L : ℝ) : Set ℂ := {ω : ℂ | R ≤ ω.im ∧ ω.im ≤ L * π} ∪ {ω : ℂ | 0 ≤ ω.im ∧ ω.im ≤ R ∧ R ≤ ω.re}

theorem Wup_invariant (R L : ℝ) : ∀ ω ∈ Wup R L, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ Wup R L := by
  rintro ω (h | h) t ht
  · left; simpa using h
  · right; simp only [Set.mem_ofPred_eq, Complex.add_im, Complex.ofReal_im, add_zero, Complex.add_re,
      Complex.ofReal_re]
    exact ⟨h.1, h.2.1, by linarith [h.2.2]⟩

theorem Wup_mem (R L : ℝ) (hR : 0 < R) (hRL : R ≤ L * π) {ω : ℂ} (h : ω ∈ Wup R L) :
    R ≤ ‖ω‖ ∧ 0 ≤ ω.im ∧ ω.im ≤ L * π := by
  rcases h with h | h
  · exact ⟨le_trans h.1 (le_trans (le_abs_self _) (Complex.abs_im_le_norm ω)), by linarith [h.1], h.2⟩
  · exact ⟨le_trans h.2.2 (le_trans (le_abs_self _) (Complex.abs_re_le_norm ω)), h.1, by linarith [h.2.1]⟩

theorem norm_le_of_approach (W : Set ℂ) (f : ℂ → ℂ) (hf : ContinuousOn f W) (ω : ℂ) (hω : ω ∈ W)
    (ωk : ℕ → ℂ) (hk : ∀ k, ωk k ∈ W) (hlim : Tendsto ωk atTop (𝓝 ω)) (c : ℝ)
    (hb : ∀ k, ‖f (ωk k)‖ ≤ c) : ‖f ω‖ ≤ c := by
  have h1 : Tendsto (fun k => f (ωk k)) atTop (𝓝 (f ω)) :=
    (hf ω hω).tendsto.comp (tendsto_nhdsWithin_iff.2 ⟨hlim, Filter.Eventually.of_forall hk⟩)
  exact le_of_tendsto' ((continuous_norm.tendsto _).comp h1) hb

theorem Zup_ne_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ Yup L) : Zup M L ω - 1 ≠ 0 := by
  intro h
  have h1 : Zup M L ω = 1 := sub_eq_zero.1 h
  have h2 := ((Zup_package M L hM hL).2.1 ω hω).2.1
  rw [h1, omegaML_one M L hM hL] at h2
  exact hω.2.2 h2.symm

theorem ai_continuousOn (M L : ℝ) (hL : 0 < L) (Z : ℂ → ℂ) (W : Set ℂ) (hc : ContinuousOn Z W)
    (hne : ∀ ω ∈ W, Z ω - 1 ≠ 0) :
    ContinuousOn (fun ω => aOne M L (Z ω)) W ∧ ContinuousOn (fun ω => aTwo M L (Z ω)) W ∧
      ContinuousOn (fun ω => aThree L (Z ω)) W := by
  have hL' : (L : ℂ) ≠ 0 := by exact_mod_cast hL.ne'
  refine ⟨?_, ?_, ?_⟩
  · exact ContinuousOn.div (hc.mul (hc.add continuousOn_const))
      (continuousOn_const.mul ((hc.sub continuousOn_const).pow 2))
      (fun ω hω => mul_ne_zero hL' (pow_ne_zero 2 (hne ω hω)))
  · exact ContinuousOn.div (hc.add continuousOn_const) (continuousOn_const.mul (hc.sub continuousOn_const))
      (fun ω hω => mul_ne_zero hL' (hne ω hω))
  · exact ContinuousOn.div hc (continuousOn_const.mul (hc.sub continuousOn_const))
      (fun ω hω => mul_ne_zero hL' (hne ω hω))

theorem ai_differentiableOn (M L : ℝ) (hL : 0 < L) (Z : ℂ → ℂ) (U : Set ℂ) (hd : DifferentiableOn ℂ Z U)
    (hne : ∀ ω ∈ U, Z ω - 1 ≠ 0) :
    DifferentiableOn ℂ (fun ω => aOne M L (Z ω)) U ∧ DifferentiableOn ℂ (fun ω => aTwo M L (Z ω)) U ∧
      DifferentiableOn ℂ (fun ω => aThree L (Z ω)) U := by
  have hL' : (L : ℂ) ≠ 0 := by exact_mod_cast hL.ne'
  refine ⟨?_, ?_, ?_⟩
  · exact DifferentiableOn.div (hd.mul (hd.add_const _)) (((hd.sub_const 1).pow 2).const_mul _)
      (fun ω hω => mul_ne_zero hL' (pow_ne_zero 2 (hne ω hω)))
  · exact DifferentiableOn.div (hd.add_const _) ((hd.sub_const 1).const_mul _)
      (fun ω hω => mul_ne_zero hL' (hne ω hω))
  · exact DifferentiableOn.div hd ((hd.sub_const 1).const_mul _) (fun ω hω => mul_ne_zero hL' (hne ω hω))

theorem ai_real (M L : ℝ) {ζ : ℂ} (h : ζ.im = 0) :
    (aOne M L ζ).im = 0 ∧ (aTwo M L ζ).im = 0 ∧ (aThree L ζ).im = 0 := by
  have hc : (starRingEnd ℂ) ζ = ζ := Complex.conj_eq_iff_im.2 h
  refine ⟨Complex.conj_eq_iff_im.1 ?_, Complex.conj_eq_iff_im.1 ?_, Complex.conj_eq_iff_im.1 ?_⟩
  · unfold aOne; simp [map_mul, map_div₀, map_add, map_sub, hc, Complex.conj_ofReal]
  · unfold aTwo; simp [map_mul, map_div₀, map_sub, hc, Complex.conj_ofReal]
  · unfold aThree; simp [map_mul, map_div₀, map_sub, hc, Complex.conj_ofReal]

theorem Wup_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ Wup R L, ‖aOne M L (Zup M L ω)‖ ≤ 1 / 32 ∧ ‖aTwo M L (Zup M L ω)‖ ≤ 1 / 32 ∧
      ‖aThree L (Zup M L ω)‖ ≤ 1 / 32 := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hLπ : 2 * R ≤ L * π := by nlinarith
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hmem : ∀ ω ∈ Wup R L, ω ∈ Yup L := fun ω hω =>
    have := Wup_mem R L hR0 (by linarith) hω
    ⟨this.2.1, this.2.2, fun h => by rw [h] at this; simp at this; linarith [this.1]⟩
  have hc := (Zup_package M L hM hL).1
  have hcont := ai_continuousOn M L hL (Zup M L) (Wup R L) (hc.mono (fun ω hω => hmem ω hω))
    (fun ω hω => Zup_ne_one M L hM hL (hmem ω hω))
  have h4 : 4 / R ≤ 1 / 32 := by rw [div_le_div_iff₀ hR0 (by norm_num)]; linarith
  have hint : ∀ ω ∈ Wup R L, 0 < ω.im → ω.im < L * π →
      ‖aOne M L (Zup M L ω)‖ ≤ 1 / 32 ∧ ‖aTwo M L (Zup M L ω)‖ ≤ 1 / 32 ∧ ‖aThree L (Zup M L ω)‖ ≤ 1 / 32 := by
    intro ω hω h0 h1
    obtain ⟨a, b, c⟩ := ai_bound_up M L hM hL hR0 (Wup_mem R L hR0 (by linarith) hω).1 hLπ hMπ h0 h1
    exact ⟨a.trans h4, b.trans h4, c.trans h4⟩
  intro ω hω
  obtain ⟨-, h0, h1⟩ := Wup_mem R L hR0 (by linarith) hω
  by_cases hp : 0 < ω.im ∧ ω.im < L * π
  · exact hint ω hω hp.1 hp.2
  · have hb : ω.im = 0 ∨ ω.im = L * π := by
      by_contra hcon
      push Not at hcon
      exact hp ⟨lt_of_le_of_ne h0 (Ne.symm hcon.1), lt_of_le_of_ne h1 hcon.2⟩
    rcases hb with hb | hb
    · -- on the slit: approach from above
      have hre : R ≤ ω.re := by
        rcases hω with h | h
        · linarith [h.1]
        · exact h.2.2
      have hk : ∀ k, approach ω 1 R k ∈ Wup R L := by
        intro k
        right
        have hi := approach_im ω 1 R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        refine ⟨by rw [hi]; linarith, by rw [hi]; linarith, ?_⟩
        have hre' : (approach ω 1 R k).re = ω.re := by
          unfold approach
          simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re,
            Complex.I_im]
          ring
        rw [hre']; exact hre
      have hint' : ∀ k, 0 < (approach ω 1 R k).im ∧ (approach ω 1 R k).im < L * π := by
        intro k
        have hi := approach_im ω 1 R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      refine ⟨norm_le_of_approach (Wup R L) _ hcont.1 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).1),
        norm_le_of_approach (Wup R L) _ hcont.2.1 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.1),
        norm_le_of_approach (Wup R L) _ hcont.2.2 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.2)⟩
    · -- on the top line: approach from below
      have hk : ∀ k, approach ω (-1) R k ∈ Wup R L := by
        intro k
        left
        have hi := approach_im ω (-1) R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      have hint' : ∀ k, 0 < (approach ω (-1) R k).im ∧ (approach ω (-1) R k).im < L * π := by
        intro k
        have hi := approach_im ω (-1) R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      refine ⟨norm_le_of_approach (Wup R L) _ hcont.1 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).1),
        norm_le_of_approach (Wup R L) _ hcont.2.1 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.1),
        norm_le_of_approach (Wup R L) _ hcont.2.2 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.2)⟩

theorem Wup_dense (R L : ℝ) (hR : 0 < R) (hRL : 2 * R ≤ L * π) : Wup R L ⊆ closure (interior (Wup R L)) := by
  have hV1 : {ω : ℂ | R < ω.im ∧ ω.im < L * π} ⊆ interior (Wup R L) := by
    refine interior_maximal (fun ω h => Or.inl ⟨h.1.le, h.2.le⟩) ?_
    exact (isOpen_lt continuous_const Complex.continuous_im).inter
      (isOpen_lt Complex.continuous_im continuous_const)
  have hV2 : {ω : ℂ | 0 < ω.im ∧ ω.im < R ∧ R < ω.re} ⊆ interior (Wup R L) := by
    refine interior_maximal (fun ω h => Or.inr ⟨h.1.le, h.2.1.le, h.2.2.le⟩) ?_
    exact (isOpen_lt continuous_const Complex.continuous_im).inter
      ((isOpen_lt Complex.continuous_im continuous_const).inter (isOpen_lt continuous_const Complex.continuous_re))
  intro ω hω
  by_cases hA : R ≤ ω.im
  · have hLπ : ω.im ≤ L * π := by
      rcases hω with h | h
      · exact h.2
      · linarith [h.2.1]
    set C : ℝ := (L * π - R) / 4 with hC
    have hC0 : 0 < C := by rw [hC]; linarith
    by_cases hm : ω.im < R + 2 * C
    · refine mem_closure_of_tendsto (approach_tendsto ω 1 C) (Filter.Eventually.of_forall fun k => hV1 ?_)
      have hi := approach_im ω 1 C k
      have h1 := approach_pos C hC0 k
      have h2 := approach_le C hC0 k
      exact ⟨by rw [hi]; linarith, by rw [hi]; linarith [show L * π = R + 4 * C by rw [hC]; ring]⟩
    · refine mem_closure_of_tendsto (approach_tendsto ω (-1) C) (Filter.Eventually.of_forall fun k => hV1 ?_)
      have hi := approach_im ω (-1) C k
      have h1 := approach_pos C hC0 k
      have h2 := approach_le C hC0 k
      exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
  · push Not at hA
    have hre : R ≤ ω.re ∧ 0 ≤ ω.im := by
      rcases hω with h | h
      · linarith [h.1]
      · exact ⟨h.2.2, h.1⟩
    set δ : ℕ → ℝ := fun k => (R / 4) / ((k + 1 : ℕ) : ℝ) with hδ
    have hδ0 : ∀ k, 0 < δ k := fun k => approach_pos (R / 4) (by positivity) k
    have hδle : ∀ k, δ k ≤ R / 4 := fun k => approach_le (R / 4) (by positivity) k
    have hlim : ∀ σ : ℝ, Tendsto (fun k => ω + ((δ k : ℝ) : ℂ) * (1 + (σ : ℂ) * Complex.I)) atTop (𝓝 ω) := by
      intro σ
      have h0 : Tendsto δ atTop (𝓝 0) := by
        exact (tendsto_const_div_atTop_nhds_zero_nat (R / 4)).comp (tendsto_add_atTop_nat 1)
      have := (tendsto_const_nhds (x := ω)).add (((Complex.continuous_ofReal.tendsto 0).comp h0).mul_const
        (1 + (σ : ℂ) * Complex.I))
      simpa using this
    by_cases hm : ω.im < R / 2
    · refine mem_closure_of_tendsto (hlim 1) (Filter.Eventually.of_forall fun k => hV2 ?_)
      have := hδ0 k
      have := hδle k
      simp only [Set.mem_ofPred_eq, Complex.add_im, Complex.add_re, Complex.mul_im, Complex.mul_re,
        Complex.ofReal_re, Complex.ofReal_im, Complex.one_re, Complex.one_im, Complex.I_re, Complex.I_im]
      refine ⟨by nlinarith, by nlinarith, by nlinarith⟩
    · refine mem_closure_of_tendsto (hlim (-1)) (Filter.Eventually.of_forall fun k => hV2 ?_)
      have := hδ0 k
      have := hδle k
      push Not at hm
      simp only [Set.mem_ofPred_eq, Complex.add_im, Complex.add_re, Complex.mul_im, Complex.mul_re,
        Complex.ofReal_re, Complex.ofReal_im, Complex.one_re, Complex.one_im, Complex.I_re, Complex.I_im,
        Complex.neg_re, Complex.neg_im, Complex.ofReal_neg, Complex.ofReal_one]
      refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

theorem Wup_interior (R L : ℝ) (hR : 0 < R) (hRL : R ≤ L * π) {ω : ℂ} (h : ω ∈ interior (Wup R L)) :
    0 < ω.im ∧ ω.im < L * π := by
  obtain ⟨ε, hε, hball⟩ := Metric.mem_nhds_iff.1 (mem_interior_iff_mem_nhds.1 h)
  have hmem : ∀ δ : ℝ, |δ| < ε → ω + (δ : ℂ) * Complex.I ∈ Wup R L := by
    intro δ hδ
    apply hball
    rw [Metric.mem_ball, dist_eq_norm]
    simpa using hδ
  have h1 := Wup_mem R L hR hRL (hmem (ε / 2) (by rw [abs_of_pos (by positivity)]; linarith))
  have h2 := Wup_mem R L hR hRL (hmem (-(ε / 2)) (by rw [abs_neg, abs_of_pos (by positivity)]; linarith))
  simp only [Complex.add_im, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
    at h1 h2
  constructor <;> nlinarith [h1.2.2, h2.2.1]

theorem step2_upper (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ e : Wup R L →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧
      (∀ ω, e ω = Top (Wup R L) (Wup_invariant R L) (fun z => aOne M L (Zup M L z))
        (fun z => aTwo M L (Zup M L z)) (fun z => aThree L (Zup M L z)) e ω) ∧
      (∀ e' : Wup R L →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 →
        (∀ ω, e' ω = Top (Wup R L) (Wup_invariant R L) (fun z => aOne M L (Zup M L z))
          (fun z => aTwo M L (Zup M L z)) (fun z => aThree L (Zup M L z)) e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (Wup R L) e) (interior (Wup R L)) ∧
      (∀ ω ∈ interior (Wup R L), HasDerivAt (extW (Wup R L) e)
        (extW (Wup R L) e ω + DSS.EchoFreeContract.bfun (aOne M L (Zup M L ω)) (aTwo M L (Zup M L ω))
          (aThree L (Zup M L ω)) (extW (Wup R L) e ω)) ω) ∧
      (∀ e' : ℂ → ℂ, ContinuousOn e' (Wup R L) → (∀ ω ∈ Wup R L, ‖e' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ interior (Wup R L), HasDerivAt e' (e' ω + DSS.EchoFreeContract.bfun (aOne M L (Zup M L ω))
          (aTwo M L (Zup M L ω)) (aThree L (Zup M L ω)) (e' ω)) ω) →
        ∀ ω ∈ Wup R L, e' ω = extW (Wup R L) e ω) ∧
      ∀ ω : Wup R L, (ω.1.im = L * π ∨ ω.1.im = 0) → (e ω).im = 0 := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hRLπ : R ≤ L * π := by nlinarith
  have hmem : ∀ ω ∈ Wup R L, ω ∈ Yup L := fun ω hω =>
    have := Wup_mem R L hR0 hRLπ hω
    ⟨this.2.1, this.2.2, fun h => by rw [h] at this; simp at this; linarith [this.1]⟩
  obtain ⟨hcZ, hsp, hdZ⟩ := Zup_package M L hM hL
  have hcont := ai_continuousOn M L hL (Zup M L) (Wup R L) (hcZ.mono (fun ω hω => hmem ω hω))
    (fun ω hω => Zup_ne_one M L hM hL (hmem ω hω))
  have hb := Wup_ai_bound M L R hM hL hR hRL hRM
  have hMπ : 0 < M * π := by positivity
  have hint : ∀ ω ∈ interior (Wup R L), ω ∈ stripSet M L ∩ Yup L := by
    intro ω hω
    obtain ⟨h0, h1⟩ := Wup_interior R L hR0 hRLπ hω
    exact ⟨⟨⟨by linarith, h1⟩, fun h => by linarith [h.1]⟩, h0.le, h1.le, fun h => by rw [h] at h0; simp at h0⟩
  have hdiff := ai_differentiableOn M L hL (Zup M L) (interior (Wup R L))
    (hdZ.mono (fun ω hω => hint ω hω)) (fun ω hω => Zup_ne_one M L hM hL (hint ω hω).2)
  have hreal : ∀ c : ℝ, (∀ ω ∈ Wup R L, ω.im = c → ω ∉ stripSet M L) →
      ∀ ω ∈ Wup R L, ω.im = c → (aOne M L (Zup M L ω)).im = 0 ∧ (aTwo M L (Zup M L ω)).im = 0 ∧
        (aThree L (Zup M L ω)).im = 0 := by
    intro c hc ω hω hωc
    exact ai_real M L ((hsp ω (hmem ω hω)).2.2.2.1 (hc ω hω hωc))
  have hLine : ∀ ω ∈ Wup R L, ω.im = L * π → ω ∉ stripSet M L := fun ω _ h hS => by linarith [hS.1.2]
  have hSlit : ∀ ω ∈ Wup R L, ω.im = 0 → ω ∉ stripSet M L := by
    intro ω hω h hS
    have hre : R ≤ ω.re := by
      rcases hω with h' | h'
      · linarith [h'.1]
      · exact h'.2.2
    exact hS.2 ⟨h, by linarith⟩
  obtain ⟨e, hn, hf, hu, hh⟩ := step2_holomorphic (Wup R L) (Wup_invariant R L) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) hdiff.1 hdiff.2.1 hdiff.2.2
  obtain ⟨e2, hn2, hf2, -, hr2⟩ := step2_real (Wup R L) (Wup_invariant R L) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) (L * π)
    (fun ω hω h => (hreal _ hLine ω hω h).1) (fun ω hω h => (hreal _ hLine ω hω h).2.1)
    (fun ω hω h => (hreal _ hLine ω hω h).2.2)
  obtain ⟨e3, hn3, hf3, -, hr3⟩ := step2_real (Wup R L) (Wup_invariant R L) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) 0
    (fun ω hω h => (hreal _ hSlit ω hω h).1) (fun ω hω h => (hreal _ hSlit ω hω h).2.1)
    (fun ω hω h => (hreal _ hSlit ω hω h).2.2)
  have h2 : e2 = e := hu e2 hn2 hf2
  have h3 : e3 = e := hu e3 hn3 hf3
  have hode := step2_ode _ _ _ _ _ (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1)
    (fun ω hω => (hb ω hω).2.2) hdiff.1 hdiff.2.1 hdiff.2.2 e hn hf hh
  obtain ⟨e4, hn4, hf4, hun⟩ := step2_ode_unique (Wup R L) (Wup_invariant R L) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2)
    (Wup_dense R L hR0 (by nlinarith))
  have h4 : e4 = e := hu e4 hn4 hf4
  refine ⟨e, hn, hf, hu, hh, hode, fun e' hc' hb' hd' ω hω => ?_, ?_⟩
  · have := hun e' hc' hb' hd' ω hω
    rwa [h4] at this
  · rintro ⟨ω, hωW⟩ (hl | hl)
    · have := hr2 ⟨ω, hωW⟩ hl
      rwa [h2] at this
    · have := hr3 ⟨ω, hωW⟩ hl
      rwa [h3] at this

/-- The part of the lower channel of Ω_c that the horizontal rays reach. -/
def Wlo (R M : ℝ) : Set ℂ :=
  {ω : ℂ | -(M * π) ≤ ω.im ∧ ω.im ≤ -R} ∪ {ω : ℂ | -R ≤ ω.im ∧ ω.im ≤ 0 ∧ R ≤ ω.re}

theorem Wlo_invariant (R M : ℝ) : ∀ ω ∈ Wlo R M, ∀ t : ℝ, 0 ≤ t → ω + (t : ℂ) ∈ Wlo R M := by
  rintro ω (h | h) t ht
  · left; simpa using h
  · right; simp only [Set.mem_ofPred_eq, Complex.add_im, Complex.ofReal_im, add_zero, Complex.add_re,
      Complex.ofReal_re]
    exact ⟨h.1, h.2.1, by linarith [h.2.2]⟩

theorem Wlo_mem (R M : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) {ω : ℂ} (h : ω ∈ Wlo R M) :
    R ≤ ‖ω‖ ∧ -(M * π) ≤ ω.im ∧ ω.im ≤ 0 := by
  rcases h with h | h
  · refine ⟨?_, h.1, by linarith [h.2]⟩
    have := Complex.abs_im_le_norm ω
    have h2 : R ≤ |ω.im| := by rw [abs_of_nonpos (by linarith [h.2])]; linarith [h.2]
    linarith
  · exact ⟨le_trans h.2.2 (le_trans (le_abs_self _) (Complex.abs_re_le_norm ω)), by linarith [h.1], h.2.1⟩

theorem Zlo_ne_one (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ω : ℂ} (hω : ω ∈ Ylo M) : Zlo M L ω - 1 ≠ 0 := by
  intro h
  have h1 : Zlo M L ω = 1 := sub_eq_zero.1 h
  have h2 := ((Zlo_package M L hM hL).2.1 ω hω).2.1
  rw [h1, omegaML_one M L hM hL] at h2
  exact hω.2.2 h2.symm

theorem Wlo_ai_bound (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∀ ω ∈ Wlo R M, ‖aOne M L (Zlo M L ω)‖ ≤ 1 / 32 ∧ ‖aTwo M L (Zlo M L ω)‖ ≤ 1 / 32 ∧
      ‖aThree L (Zlo M L ω)‖ ≤ 1 / 32 := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hLπ : 2 * R ≤ L * π := by nlinarith
  have hMπ : 2 * R ≤ M * π := by nlinarith
  have hmem : ∀ ω ∈ Wlo R M, ω ∈ Ylo M := fun ω hω =>
    have := Wlo_mem R M hR0 (by linarith) hω
    ⟨this.2.1, this.2.2, fun h => by rw [h] at this; simp at this; linarith [this.1]⟩
  have hc := (Zlo_package M L hM hL).1
  have hcont := ai_continuousOn M L hL (Zlo M L) (Wlo R M) (hc.mono (fun ω hω => hmem ω hω))
    (fun ω hω => Zlo_ne_one M L hM hL (hmem ω hω))
  have h4 : 4 / R ≤ 1 / 32 := by rw [div_le_div_iff₀ hR0 (by norm_num)]; linarith
  have hint : ∀ ω ∈ Wlo R M, -(M * π) < ω.im → ω.im < 0 →
      ‖aOne M L (Zlo M L ω)‖ ≤ 1 / 32 ∧ ‖aTwo M L (Zlo M L ω)‖ ≤ 1 / 32 ∧ ‖aThree L (Zlo M L ω)‖ ≤ 1 / 32 := by
    intro ω hω h0 h1
    obtain ⟨a, b, c⟩ := ai_bound_lo M L hM hL hR0 (Wlo_mem R M hR0 (by linarith) hω).1 hLπ hMπ h0 h1
    exact ⟨a.trans h4, b.trans h4, c.trans h4⟩
  intro ω hω
  obtain ⟨-, h0, h1⟩ := Wlo_mem R M hR0 (by linarith) hω
  by_cases hp : -(M * π) < ω.im ∧ ω.im < 0
  · exact hint ω hω hp.1 hp.2
  · have hb : ω.im = 0 ∨ ω.im = -(M * π) := by
      by_contra hcon
      push Not at hcon
      exact hp ⟨lt_of_le_of_ne h0 (Ne.symm hcon.2), lt_of_le_of_ne h1 hcon.1⟩
    rcases hb with hb | hb
    · have hre : R ≤ ω.re := by
        rcases hω with h | h
        · linarith [h.2]
        · exact h.2.2
      have hk : ∀ k, approach ω (-1) R k ∈ Wlo R M := by
        intro k
        right
        have hi := approach_im ω (-1) R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        refine ⟨by rw [hi]; linarith, by rw [hi]; linarith, ?_⟩
        have hre' : (approach ω (-1) R k).re = ω.re := by
          unfold approach
          simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re,
            Complex.I_im]
          ring
        rw [hre']; exact hre
      have hint' : ∀ k, -(M * π) < (approach ω (-1) R k).im ∧ (approach ω (-1) R k).im < 0 := by
        intro k
        have hi := approach_im ω (-1) R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      refine ⟨norm_le_of_approach (Wlo R M) _ hcont.1 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).1),
        norm_le_of_approach (Wlo R M) _ hcont.2.1 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.1),
        norm_le_of_approach (Wlo R M) _ hcont.2.2 ω hω _ hk (approach_tendsto ω (-1) R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.2)⟩
    · have hk : ∀ k, approach ω 1 R k ∈ Wlo R M := by
        intro k
        left
        have hi := approach_im ω 1 R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      have hint' : ∀ k, -(M * π) < (approach ω 1 R k).im ∧ (approach ω 1 R k).im < 0 := by
        intro k
        have hi := approach_im ω 1 R k
        have h1' := approach_pos R hR0 k
        have h2' := approach_le R hR0 k
        exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
      refine ⟨norm_le_of_approach (Wlo R M) _ hcont.1 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).1),
        norm_le_of_approach (Wlo R M) _ hcont.2.1 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.1),
        norm_le_of_approach (Wlo R M) _ hcont.2.2 ω hω _ hk (approach_tendsto ω 1 R) _
        (fun k => (hint _ (hk k) (hint' k).1 (hint' k).2).2.2)⟩

theorem Wlo_dense (R M : ℝ) (hR : 0 < R) (hRM : 2 * R ≤ M * π) : Wlo R M ⊆ closure (interior (Wlo R M)) := by
  have hV1 : {ω : ℂ | -(M * π) < ω.im ∧ ω.im < -R} ⊆ interior (Wlo R M) := by
    refine interior_maximal (fun ω h => Or.inl ⟨h.1.le, h.2.le⟩) ?_
    exact (isOpen_lt continuous_const Complex.continuous_im).inter
      (isOpen_lt Complex.continuous_im continuous_const)
  have hV2 : {ω : ℂ | -R < ω.im ∧ ω.im < 0 ∧ R < ω.re} ⊆ interior (Wlo R M) := by
    refine interior_maximal (fun ω h => Or.inr ⟨h.1.le, h.2.1.le, h.2.2.le⟩) ?_
    exact (isOpen_lt continuous_const Complex.continuous_im).inter
      ((isOpen_lt Complex.continuous_im continuous_const).inter (isOpen_lt continuous_const Complex.continuous_re))
  intro ω hω
  by_cases hA : ω.im ≤ -R
  · have hMπ : -(M * π) ≤ ω.im := by
      rcases hω with h | h
      · exact h.1
      · linarith [h.1]
    set C : ℝ := (M * π - R) / 4 with hC
    have hC0 : 0 < C := by rw [hC]; linarith
    by_cases hm : -R - 2 * C < ω.im
    · refine mem_closure_of_tendsto (approach_tendsto ω (-1) C) (Filter.Eventually.of_forall fun k => hV1 ?_)
      have hi := approach_im ω (-1) C k
      have h1 := approach_pos C hC0 k
      have h2 := approach_le C hC0 k
      exact ⟨by rw [hi]; linarith [show M * π = R + 4 * C by rw [hC]; ring], by rw [hi]; linarith⟩
    · refine mem_closure_of_tendsto (approach_tendsto ω 1 C) (Filter.Eventually.of_forall fun k => hV1 ?_)
      have hi := approach_im ω 1 C k
      have h1 := approach_pos C hC0 k
      have h2 := approach_le C hC0 k
      push Not at hm
      exact ⟨by rw [hi]; linarith, by rw [hi]; linarith⟩
  · push Not at hA
    have hre : R ≤ ω.re ∧ ω.im ≤ 0 := by
      rcases hω with h | h
      · linarith [h.2]
      · exact ⟨h.2.2, h.2.1⟩
    set δ : ℕ → ℝ := fun k => (R / 4) / ((k + 1 : ℕ) : ℝ) with hδ
    have hδ0 : ∀ k, 0 < δ k := fun k => approach_pos (R / 4) (by positivity) k
    have hδle : ∀ k, δ k ≤ R / 4 := fun k => approach_le (R / 4) (by positivity) k
    have hlim : ∀ σ : ℝ, Tendsto (fun k => ω + ((δ k : ℝ) : ℂ) * (1 + (σ : ℂ) * Complex.I)) atTop (𝓝 ω) := by
      intro σ
      have h0 : Tendsto δ atTop (𝓝 0) :=
        (tendsto_const_div_atTop_nhds_zero_nat (R / 4)).comp (tendsto_add_atTop_nat 1)
      have := (tendsto_const_nhds (x := ω)).add (((Complex.continuous_ofReal.tendsto 0).comp h0).mul_const
        (1 + (σ : ℂ) * Complex.I))
      simpa using this
    by_cases hm : -(R / 2) < ω.im
    · refine mem_closure_of_tendsto (hlim (-1)) (Filter.Eventually.of_forall fun k => hV2 ?_)
      have := hδ0 k
      have := hδle k
      simp only [Set.mem_ofPred_eq, Complex.add_im, Complex.add_re, Complex.mul_im, Complex.mul_re,
        Complex.ofReal_re, Complex.ofReal_im, Complex.one_re, Complex.one_im, Complex.I_re, Complex.I_im,
        Complex.neg_re, Complex.neg_im, Complex.ofReal_neg, Complex.ofReal_one]
      refine ⟨by nlinarith, by nlinarith, by nlinarith⟩
    · refine mem_closure_of_tendsto (hlim 1) (Filter.Eventually.of_forall fun k => hV2 ?_)
      have := hδ0 k
      have := hδle k
      push Not at hm
      simp only [Set.mem_ofPred_eq, Complex.add_im, Complex.add_re, Complex.mul_im, Complex.mul_re,
        Complex.ofReal_re, Complex.ofReal_im, Complex.one_re, Complex.one_im, Complex.I_re, Complex.I_im]
      refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

theorem Wlo_interior (R M : ℝ) (hR : 0 < R) (hRM : R ≤ M * π) {ω : ℂ} (h : ω ∈ interior (Wlo R M)) :
    -(M * π) < ω.im ∧ ω.im < 0 := by
  obtain ⟨ε, hε, hball⟩ := Metric.mem_nhds_iff.1 (mem_interior_iff_mem_nhds.1 h)
  have hmem : ∀ δ : ℝ, |δ| < ε → ω + (δ : ℂ) * Complex.I ∈ Wlo R M := by
    intro δ hδ
    apply hball
    rw [Metric.mem_ball, dist_eq_norm]
    simpa using hδ
  have h1 := Wlo_mem R M hR hRM (hmem (ε / 2) (by rw [abs_of_pos (by positivity)]; linarith))
  have h2 := Wlo_mem R M hR hRM (hmem (-(ε / 2)) (by rw [abs_neg, abs_of_pos (by positivity)]; linarith))
  simp only [Complex.add_im, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
    at h1 h2
  constructor <;> nlinarith [h1.2.2, h2.2.1]

theorem step2_lower (M L R : ℝ) (hM : 0 < M) (hL : 0 < L) (hR : 128 ≤ R) (hRL : R ≤ L) (hRM : R ≤ M) :
    ∃ e : Wlo R M →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧
      (∀ ω, e ω = Top (Wlo R M) (Wlo_invariant R M) (fun z => aOne M L (Zlo M L z))
        (fun z => aTwo M L (Zlo M L z)) (fun z => aThree L (Zlo M L z)) e ω) ∧
      (∀ e' : Wlo R M →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 →
        (∀ ω, e' ω = Top (Wlo R M) (Wlo_invariant R M) (fun z => aOne M L (Zlo M L z))
          (fun z => aTwo M L (Zlo M L z)) (fun z => aThree L (Zlo M L z)) e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (Wlo R M) e) (interior (Wlo R M)) ∧
      (∀ ω ∈ interior (Wlo R M), HasDerivAt (extW (Wlo R M) e)
        (extW (Wlo R M) e ω + DSS.EchoFreeContract.bfun (aOne M L (Zlo M L ω)) (aTwo M L (Zlo M L ω))
          (aThree L (Zlo M L ω)) (extW (Wlo R M) e ω)) ω) ∧
      (∀ e' : ℂ → ℂ, ContinuousOn e' (Wlo R M) → (∀ ω ∈ Wlo R M, ‖e' ω‖ ≤ 1 / 2) →
        (∀ ω ∈ interior (Wlo R M), HasDerivAt e' (e' ω + DSS.EchoFreeContract.bfun (aOne M L (Zlo M L ω))
          (aTwo M L (Zlo M L ω)) (aThree L (Zlo M L ω)) (e' ω)) ω) →
        ∀ ω ∈ Wlo R M, e' ω = extW (Wlo R M) e ω) ∧
      ∀ ω : Wlo R M, (ω.1.im = -(M * π) ∨ ω.1.im = 0) → (e ω).im = 0 := by
  have hR0 : 0 < R := by linarith
  have hπ := Real.pi_gt_three
  have hRMπ : R ≤ M * π := by nlinarith
  have hLπ : 0 < L * π := by positivity
  have hmem : ∀ ω ∈ Wlo R M, ω ∈ Ylo M := fun ω hω =>
    have := Wlo_mem R M hR0 hRMπ hω
    ⟨this.2.1, this.2.2, fun h => by rw [h] at this; simp at this; linarith [this.1]⟩
  obtain ⟨hcZ, hsp, hdZ⟩ := Zlo_package M L hM hL
  have hcont := ai_continuousOn M L hL (Zlo M L) (Wlo R M) (hcZ.mono (fun ω hω => hmem ω hω))
    (fun ω hω => Zlo_ne_one M L hM hL (hmem ω hω))
  have hb := Wlo_ai_bound M L R hM hL hR hRL hRM
  have hint : ∀ ω ∈ interior (Wlo R M), ω ∈ stripSet M L ∩ Ylo M := by
    intro ω hω
    obtain ⟨h0, h1⟩ := Wlo_interior R M hR0 hRMπ hω
    exact ⟨⟨⟨h0, by linarith⟩, fun h => by linarith [h.1]⟩, h0.le, h1.le, fun h => by rw [h] at h1; simp at h1⟩
  have hdiff := ai_differentiableOn M L hL (Zlo M L) (interior (Wlo R M))
    (hdZ.mono (fun ω hω => hint ω hω)) (fun ω hω => Zlo_ne_one M L hM hL (hint ω hω).2)
  have hreal : ∀ c : ℝ, (∀ ω ∈ Wlo R M, ω.im = c → ω ∉ stripSet M L) →
      ∀ ω ∈ Wlo R M, ω.im = c → (aOne M L (Zlo M L ω)).im = 0 ∧ (aTwo M L (Zlo M L ω)).im = 0 ∧
        (aThree L (Zlo M L ω)).im = 0 := by
    intro c hc ω hω hωc
    exact ai_real M L ((hsp ω (hmem ω hω)).2.2.2.1 (hc ω hω hωc))
  have hLine : ∀ ω ∈ Wlo R M, ω.im = -(M * π) → ω ∉ stripSet M L := fun ω _ h hS => by linarith [hS.1.1]
  have hSlit : ∀ ω ∈ Wlo R M, ω.im = 0 → ω ∉ stripSet M L := by
    intro ω hω h hS
    have hre : R ≤ ω.re := by
      rcases hω with h' | h'
      · linarith [h'.2]
      · exact h'.2.2
    exact hS.2 ⟨h, by linarith⟩
  obtain ⟨e, hn, hf, hu, hh⟩ := step2_holomorphic (Wlo R M) (Wlo_invariant R M) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) hdiff.1 hdiff.2.1 hdiff.2.2
  obtain ⟨e2, hn2, hf2, -, hr2⟩ := step2_real (Wlo R M) (Wlo_invariant R M) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) (-(M * π))
    (fun ω hω h => (hreal _ hLine ω hω h).1) (fun ω hω h => (hreal _ hLine ω hω h).2.1)
    (fun ω hω h => (hreal _ hLine ω hω h).2.2)
  obtain ⟨e3, hn3, hf3, -, hr3⟩ := step2_real (Wlo R M) (Wlo_invariant R M) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2) 0
    (fun ω hω h => (hreal _ hSlit ω hω h).1) (fun ω hω h => (hreal _ hSlit ω hω h).2.1)
    (fun ω hω h => (hreal _ hSlit ω hω h).2.2)
  have h2 : e2 = e := hu e2 hn2 hf2
  have h3 : e3 = e := hu e3 hn3 hf3
  have hode := step2_ode _ _ _ _ _ (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1)
    (fun ω hω => (hb ω hω).2.2) hdiff.1 hdiff.2.1 hdiff.2.2 e hn hf hh
  obtain ⟨e4, hn4, hf4, hun⟩ := step2_ode_unique (Wlo R M) (Wlo_invariant R M) _ _ _ hcont.1 hcont.2.1 hcont.2.2
    (fun ω hω => (hb ω hω).1) (fun ω hω => (hb ω hω).2.1) (fun ω hω => (hb ω hω).2.2)
    (Wlo_dense R M hR0 (by nlinarith))
  have h4 : e4 = e := hu e4 hn4 hf4
  refine ⟨e, hn, hf, hu, hh, hode, fun e' hc' hb' hd' ω hω => ?_, ?_⟩
  · have := hun e' hc' hb' hd' ω hω
    rwa [h4] at this
  · rintro ⟨ω, hωW⟩ (hl | hl)
    · have := hr2 ⟨ω, hωW⟩ hl
      rwa [h2] at this
    · have := hr3 ⟨ω, hωW⟩ hl
      rwa [h3] at this

/-- Lemma 1 in the note's parameters, above the slit: `λ = nκ/(1 + κ)` (so `L ≥ λ/2`, `M ≥ λ/2`), `d = min(|ω|, πλ/4)`. -/
theorem lemma1_note_up (n κ lam : ℝ) (hn : 0 < n) (hκ : 0 < κ) (hlam : lam = n * κ / (1 + κ)) {ω : ℂ}
    (hω : ω ≠ 0) (h0 : 0 < ω.im) (h1 : ω.im < n * κ / 2 * π) :
    ‖aOne (n / 2) (n * κ / 2) (Zup (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aTwo (n / 2) (n * κ / 2) (Zup (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aThree (n * κ / 2) (Zup (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) := by
  have hlam0 : 0 < lam := by rw [hlam]; positivity
  have hl1 : lam ≤ n * κ := by
    rw [hlam, div_le_iff₀ (by positivity)]; nlinarith [mul_pos (mul_pos hn hκ) hκ]
  have hl2 : lam ≤ n := by
    rw [hlam, div_le_iff₀ (by positivity)]; nlinarith
  have hd : 0 < min ‖ω‖ (π * lam / 4) := lt_min (norm_pos_iff.2 hω) (by positivity)
  have hd1 : min ‖ω‖ (π * lam / 4) ≤ ‖ω‖ := min_le_left _ _
  have hd2 : min ‖ω‖ (π * lam / 4) ≤ π * lam / 4 := min_le_right _ _
  exact ai_bound_up (n / 2) (n * κ / 2) (by positivity) (by positivity) hd hd1
    (by nlinarith [Real.pi_pos]) (by nlinarith [Real.pi_pos]) h0 h1

theorem lemma1_note_lo (n κ lam : ℝ) (hn : 0 < n) (hκ : 0 < κ) (hlam : lam = n * κ / (1 + κ)) {ω : ℂ}
    (hω : ω ≠ 0) (h0 : -(n / 2 * π) < ω.im) (h1 : ω.im < 0) :
    ‖aOne (n / 2) (n * κ / 2) (Zlo (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aTwo (n / 2) (n * κ / 2) (Zlo (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) ∧
    ‖aThree (n * κ / 2) (Zlo (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * lam / 4) := by
  have hlam0 : 0 < lam := by rw [hlam]; positivity
  have hl1 : lam ≤ n * κ := by
    rw [hlam, div_le_iff₀ (by positivity)]; nlinarith [mul_pos (mul_pos hn hκ) hκ]
  have hl2 : lam ≤ n := by
    rw [hlam, div_le_iff₀ (by positivity)]; nlinarith
  have hd : 0 < min ‖ω‖ (π * lam / 4) := lt_min (norm_pos_iff.2 hω) (by positivity)
  have hd1 : min ‖ω‖ (π * lam / 4) ≤ ‖ω‖ := min_le_left _ _
  have hd2 : min ‖ω‖ (π * lam / 4) ≤ π * lam / 4 := min_le_right _ _
  exact ai_bound_lo (n / 2) (n * κ / 2) (by positivity) (by positivity) hd hd1
    (by nlinarith [Real.pi_pos]) (by nlinarith [Real.pi_pos]) h0 h1

/-- Where `Re ω ≤ 0`: `d = min(|ω|, πN/2)`, `N = n(1 + κ)/2`. -/
theorem lemma1_note_st (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) {ω : ℂ} (hω : ω ∈ slitStrip n κ) (hω0 : ω ≠ 0)
    (hre : ω.re ≤ 0) :
    ‖aOne (n / 2) (n * κ / 2) (Zst (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) ∧
    ‖aTwo (n / 2) (n * κ / 2) (Zst (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) ∧
    ‖aThree (n * κ / 2) (Zst (n / 2) (n * κ / 2) ω)‖ ≤ 4 / min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) := by
  have hd : 0 < min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) := lt_min (norm_pos_iff.2 hω0) (by positivity)
  have hd1 : min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) ≤ ‖ω‖ := min_le_left _ _
  have hd2 : min ‖ω‖ (π * (n * (1 + κ) / 2) / 2) ≤ π * (n * (1 + κ) / 2) / 2 := min_le_right _ _
  exact ai_bound_st (n / 2) (n * κ / 2) (by positivity) (by positivity) hd hd1
    (by nlinarith [Real.pi_pos]) hre hω

end DSS.Strip
