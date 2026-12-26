import DSS.StripDiagOp
import DSS.StripDiagInt
import DSS.StripDiagGlue

/-!
# The operator of step 2 on the whole of Ω₁ preserves holomorphy (#1329, leandiag)

`OmD R m l` is the part of the closed strip `−m ≤ Im ω ≤ l` that the note calls Ω₁: `Im ω ≥ R`, or `Re ω − Im ω ≤ −2R`,
or `0 ≤ Im ω ≤ R` and `Re ω ≥ R`.  `OiD R m l` is its open core, `UhorD` the part with horizontal rays and `OcdD` the open
diagonal part.

* `diagInv_OmD`: `OmD` is closed under the note's path (`DiagInv`).
* `TopD_eq_horizontal`: on `UhorD` the operator is `−∫ e^(−t) B(ω + t) dt`.
* `TopD_eq_Hd`: on the diagonal part it is `−e^ω Hd ω` for `G = e^(−z) B(z)`.
* `TopD_holo`: `TopD u` is holomorphic on `OiD` if `u` is: on `UhorD` by differentiation under the integral, on `OcdD`
  by `diag_hasDerivAt` (the Cauchy–Riemann equations), across the line `Im ω = R` by `glue_horizontal`.
-/

set_option autoImplicit false
set_option linter.unnecessarySeqFocus false

namespace DSS.Strip

open MeasureTheory Set Filter Topology BoundedContinuousFunction
open DSS.EchoFreeContract
open scoped Interval

/-- Ω₁ in the closed strip `−m ≤ Im ω ≤ l`. -/
def OmD (R m l : ℝ) : Set ℂ :=
  {ω | -m ≤ ω.im ∧ ω.im ≤ l ∧ (R ≤ ω.im ∨ ω.re - ω.im ≤ -2 * R ∨ (0 ≤ ω.im ∧ R ≤ ω.re))}

/-- The open core of Ω₁. -/
def OiD (R m l : ℝ) : Set ℂ :=
  {ω | -m < ω.im ∧ ω.im < l ∧ (R < ω.im ∨ ω.re - ω.im < -2 * R ∨ (0 < ω.im ∧ R < ω.re))}

/-- The part of the interior that horizontal rays reach. -/
def UhorD (R l : ℝ) : Set ℂ := {ω | 0 < ω.im ∧ ω.im < l ∧ (R < ω.im ∨ R < ω.re)}

/-- The open diagonal part below the line `Im ω = R`. -/
def OcdD (R m : ℝ) : Set ℂ := {ω | -m < ω.im ∧ ω.im < R ∧ ω.re - ω.im < -2 * R}

theorem OiD_isOpen (R m l : ℝ) : IsOpen (OiD R m l) := by
  unfold OiD
  simp only [ofPred_and, ofPred_or]
  refine (isOpen_lt continuous_const Complex.continuous_im).inter
    ((isOpen_lt Complex.continuous_im continuous_const).inter
      ((isOpen_lt continuous_const Complex.continuous_im).union
        ((isOpen_lt (Complex.continuous_re.sub Complex.continuous_im) continuous_const).union
          ((isOpen_lt continuous_const Complex.continuous_im).inter
            (isOpen_lt continuous_const Complex.continuous_re)))))

theorem UhorD_isOpen (R l : ℝ) : IsOpen (UhorD R l) := by
  unfold UhorD
  simp only [ofPred_and, ofPred_or]
  refine (isOpen_lt continuous_const Complex.continuous_im).inter
    ((isOpen_lt Complex.continuous_im continuous_const).inter
      ((isOpen_lt continuous_const Complex.continuous_im).union
        (isOpen_lt continuous_const Complex.continuous_re)))

theorem OcdD_isOpen (R m : ℝ) : IsOpen (OcdD R m) := by
  unfold OcdD
  simp only [ofPred_and]
  exact (isOpen_lt continuous_const Complex.continuous_im).inter
    ((isOpen_lt Complex.continuous_im continuous_const).inter
      (isOpen_lt (Complex.continuous_re.sub Complex.continuous_im) continuous_const))

theorem OiD_subset (R m l : ℝ) : OiD R m l ⊆ OmD R m l := by
  rintro ω ⟨h1, h2, h3 | h3 | h3⟩
  · exact ⟨h1.le, h2.le, Or.inl h3.le⟩
  · exact ⟨h1.le, h2.le, Or.inr (Or.inl h3.le)⟩
  · exact ⟨h1.le, h2.le, Or.inr (Or.inr ⟨h3.1.le, h3.2.le⟩)⟩

theorem UhorD_subset (R m l : ℝ) (hm : 0 ≤ m) : UhorD R l ⊆ OiD R m l := by
  rintro ω ⟨h1, h2, h3 | h3⟩
  · exact ⟨by linarith, h2, Or.inl h3⟩
  · exact ⟨by linarith, h2, Or.inr (Or.inr ⟨h1, h3⟩)⟩

theorem OcdD_subset (R m l : ℝ) (hRl : R ≤ l) : OcdD R m ⊆ OiD R m l := by
  rintro ω ⟨h1, h2, h3⟩
  exact ⟨h1, by linarith, Or.inr (Or.inl h3)⟩

theorem OiD_cases (R m l : ℝ) (hR : 0 < R) (_hRl : R < l) {ω : ℂ} (hω : ω ∈ OiD R m l) :
    ω ∈ UhorD R l ∨ ω ∈ OcdD R m ∨ (ω.im = R ∧ ω.re - ω.im < -2 * R) := by
  obtain ⟨h1, h2, h3 | h3 | h3⟩ := hω
  · exact Or.inl ⟨by linarith, h2, Or.inl h3⟩
  · rcases lt_trichotomy ω.im R with h | h | h
    · exact Or.inr (Or.inl ⟨h1, h, h3⟩)
    · exact Or.inr (Or.inr ⟨h, h3⟩)
    · exact Or.inl ⟨by linarith, h2, Or.inl h⟩
  · exact Or.inl ⟨h3.1, h2, Or.inr h3.2⟩

theorem tauR_cases (R : ℝ) (hR : 0 < R) (m l : ℝ) {ω : ℂ} (hω : ω ∈ OmD R m l) :
    (tauR R ω = 0 ∧ (R ≤ ω.im ∨ (0 ≤ ω.im ∧ R ≤ ω.re))) ∨
      (ω.im < R ∧ ω.re - ω.im ≤ -2 * R ∧ tauR R ω = R - ω.im) := by
  obtain ⟨h1, h2, h3⟩ := hω
  by_cases hy : R ≤ ω.im
  · left
    refine ⟨?_, Or.inl hy⟩
    unfold tauR
    exact max_eq_left ((min_le_left _ _).trans (by linarith))
  · push Not at hy
    by_cases hx : -R ≤ ω.re
    · left
      have hd : ¬ (ω.re - ω.im ≤ -2 * R) := by intro h; linarith
      have hh : 0 ≤ ω.im ∧ R ≤ ω.re := by
        rcases h3 with h | h | h
        · exact absurd h (not_le.2 hy)
        · exact absurd h hd
        · exact h
      refine ⟨?_, Or.inr hh⟩
      unfold tauR
      exact max_eq_left ((min_le_right _ _).trans (by linarith))
    · right
      push Not at hx
      have hd : ω.re - ω.im ≤ -2 * R := by
        rcases h3 with h | h | h
        · exact absurd h (not_le.2 hy)
        · exact h
        · exfalso; linarith [h.2]
      refine ⟨hy, hd, ?_⟩
      unfold tauR
      rw [min_eq_left (by linarith), max_eq_right (by linarith)]

theorem diagInv_OmD (R m l : ℝ) (hR : 0 < R) (hRl : R ≤ l) (hm : 0 ≤ m) : DiagInv R (OmD R m l) := by
  refine ⟨fun ω hω t ht => ?_, fun ω hω t ht0 ht => ?_⟩
  · rcases tauR_cases R hR m l hω with ⟨hτ, hh⟩ | ⟨hy, hd, hτ⟩
    · obtain ⟨h1, h2, -⟩ := hω
      rw [hτ]
      have hre : (ω + ((0 : ℝ) : ℂ) * cdir + (t : ℂ)).re = ω.re + t := by simp
      have him : (ω + ((0 : ℝ) : ℂ) * cdir + (t : ℂ)).im = ω.im := by simp
      refine ⟨by rw [him]; exact h1, by rw [him]; exact h2, ?_⟩
      rcases hh with h | h
      · exact Or.inl (by rw [him]; exact h)
      · exact Or.inr (Or.inr ⟨by rw [him]; exact h.1, by rw [hre]; linarith [h.2]⟩)
    · obtain ⟨h1, h2, -⟩ := hω
      rw [hτ]
      refine ⟨?_, ?_, Or.inl ?_⟩ <;> simp [cdir] <;> linarith
  · rcases tauR_cases R hR m l hω with ⟨hτ, hh⟩ | ⟨hy, hd, hτ⟩
    · have : t = 0 := le_antisymm (by linarith) ht0
      subst this
      simpa using hω
    · obtain ⟨h1, h2, -⟩ := hω
      rw [hτ] at ht
      refine ⟨?_, ?_, Or.inr (Or.inl ?_)⟩ <;> simp [cdir] <;> linarith

theorem integral_Ioi_shift (f : ℝ → ℂ) (a d : ℝ) :
    ∫ x in Ioi a, f (x + d) = ∫ x in Ioi (a + d), f x := by
  have := (measurePreserving_add_right volume d).setIntegral_preimage_emb (measurableEmbedding_addRight d) f
    (Ioi (a + d))
  rw [preimage_add_const_Ioi, add_sub_cancel_right] at this
  exact this

theorem TopD_eq_horizontal (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) (ω : ℂ)
    (hω : ω ∈ W) (hτ : tauR R ω = 0) :
    TopD R W hW a1 a2 a3 u ⟨ω, hω⟩ = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
      bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW W u (ω + t)) := by
  unfold TopD Tint
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
  have ht0 : 0 ≤ t := le_of_lt ht
  have hp := pathPt_zero R ω hτ t ht0
  have hW' : ω + (t : ℂ) ∈ W := by rw [← hp]; exact pathPt_mem R W hW ⟨ω, hω⟩ t
  have hpw : pathW R W hW ⟨ω, hω⟩ t = ⟨ω + (t : ℂ), hW'⟩ := Subtype.ext hp
  have hg : gph (tauR R ω) t = 1 := by
    unfold gph
    rw [hτ]; simp only [not_le.2 (show (0 : ℝ) < t from ht), ↓reduceIte]
    simp
  simp only [hp, hpw, hg, mul_one, extW, hW', dite_true]

theorem exp_neg_cdir (t : ℝ) :
    Complex.exp (-((t : ℂ) * cdir)) = ((Real.exp (-t) : ℝ) : ℂ) * Complex.exp (((-t : ℝ) : ℂ) * Complex.I) := by
  rw [Complex.ofReal_exp, ← Complex.exp_add]
  congr 1
  unfold cdir
  push_cast
  ring

/-- On the diagonal part the operator is `−e^ω` times the integral along the path. -/
theorem TopD_eq_Hd (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ)
    (h1 : ContinuousOn a1 W) (h2 : ContinuousOn a2 W) (h3 : ContinuousOn a3 W) (hu : Continuous u)
    (hb1 : ∀ ω ∈ W, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ W, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ W, ‖a3 ω‖ ≤ 1 / 32)
    (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) (ω : ℂ) (hω : ω ∈ W) (hy : ω.im ≤ R) (hτ : tauR R ω = R - ω.im) :
    TopD R W hW a1 a2 a3 u ⟨ω, hω⟩ = -(Complex.exp ω * Hd (fun z => Complex.exp (-z) *
      bfun (a1 z) (a2 z) (a3 z) (extW W u z)) R ω) := by
  set τ : ℝ := R - ω.im with hτdef
  set s : ℝ := ω.re - ω.im with hsdef
  set Bf : ℂ → ℂ := fun z => bfun (a1 z) (a2 z) (a3 z) (extW W u z) with hBf
  set G : ℂ → ℂ := fun z => Complex.exp (-z) * Bf z with hG
  have hτ0 : 0 ≤ τ := by rw [hτdef]; linarith
  have hB : ∀ t : ℝ, bfun (a1 (pathPt R ω t)) (a2 (pathPt R ω t)) (a3 (pathPt R ω t))
      (u (pathW R W hW ⟨ω, hω⟩ t)) = Bf (pathPt R ω t) := by
    intro t
    have hm := pathPt_mem R W hW ⟨ω, hω⟩ t
    simp only [hBf, extW, hm, ↓reduceDIte]
    rfl
  set Φ : ℝ → ℂ := fun t => ((Real.exp (-t) : ℝ) : ℂ) * (Bf (pathPt R ω t) * gph τ t) with hΦ
  have hTop : TopD R W hW a1 a2 a3 u ⟨ω, hω⟩ = -∫ t in Ioi (0 : ℝ), Φ t := by
    unfold TopD Tint
    simp only [hτ, hB, hΦ]
  have hΦint : IntegrableOn Φ (Ioi 0) := by
    have := TopD_integrable R W hW a1 a2 a3 u h1 h2 h3 hu hb1 hb2 hb3 hbu ⟨ω, hω⟩
    simp only [hτ, hB] at this
    exact this
  have hsplit : ∫ t in Ioi (0 : ℝ), Φ t = (∫ t in (0 : ℝ)..τ, Φ t) + ∫ t in Ioi τ, Φ t :=
    (intervalIntegral.integral_interval_add_Ioi hΦint (hΦint.mono_set (Ioi_subset_Ioi hτ0))).symm
  have hpath1 : ∀ t : ℝ, 0 ≤ t → t ≤ τ → pathPt R ω t = ω + (t : ℂ) * cdir := by
    intro t ht0 ht1
    unfold pathPt
    rw [hτ, max_eq_left ht0, min_eq_left ht1, max_eq_right (by linarith)]
    simp
  have hpath2 : ∀ t : ℝ, τ < t → pathPt R ω t = ω + (τ : ℂ) * cdir + ((t - τ : ℝ) : ℂ) := by
    intro t ht
    unfold pathPt
    rw [hτ, max_eq_left (by linarith), min_eq_right ht.le, max_eq_left (by linarith)]
  have hray : ∀ t : ℝ, ray s (ω.im + t) = ω + (t : ℂ) * cdir := by
    intro t
    apply Complex.ext <;> simp [ray_re, ray_im, cdir, hsdef] <;> ring
  -- the part along the ray
  have hJ : (∫ t in (0 : ℝ)..τ, Φ t) = Complex.exp ω * Jd G R ω := by
    have hsh := intervalIntegral.integral_comp_add_left (fun σ : ℝ => G (ray s σ) * cdir) (a := 0) (b := τ) ω.im
    have e1 : ω.im + τ = R := by rw [hτdef]; ring
    rw [add_zero, e1] at hsh
    calc (∫ t in (0 : ℝ)..τ, Φ t) = ∫ t in (0 : ℝ)..τ, Complex.exp ω * (G (ray s (ω.im + t)) * cdir) := by
          refine intervalIntegral.integral_congr (fun t ht => ?_)
          rw [uIcc_of_le hτ0] at ht
          have hp := hpath1 t ht.1 ht.2
          have hg : gph τ t = cdir * Complex.exp (((-t : ℝ) : ℂ) * Complex.I) := by
            unfold gph; simp only [ht.2, ↓reduceIte]
          have e : Complex.exp ω * Complex.exp (-(ω + (t : ℂ) * cdir)) =
              ((Real.exp (-t) : ℝ) : ℂ) * Complex.exp (((-t : ℝ) : ℂ) * Complex.I) := by
            rw [← Complex.exp_add, ← exp_neg_cdir]; congr 1; ring
          simp only [hΦ, hG, hp, hg, hray]
          linear_combination (Bf (ω + (t : ℂ) * cdir) * cdir) * (-e)
      _ = Complex.exp ω * ∫ t in (0 : ℝ)..τ, G (ray s (ω.im + t)) * cdir := intervalIntegral.integral_const_mul _ _
      _ = Complex.exp ω * Jd G R ω := by
          rw [hsh]; rfl
  -- the tail
  have hK : (∫ t in Ioi τ, Φ t) = Complex.exp ω * Kd G R (s + R) := by
    have hsh := integral_Ioi_shift (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) τ (s + R - τ)
    have e1 : τ + (s + R - τ) = s + R := by ring
    rw [e1] at hsh
    calc (∫ t in Ioi τ, Φ t) = ∫ t in Ioi τ, Complex.exp ω *
          G (((t + (s + R - τ) : ℝ) : ℂ) + (R : ℂ) * Complex.I) := by
          refine setIntegral_congr_fun measurableSet_Ioi (fun t ht => ?_)
          have ht' : τ < t := ht
          have hp := hpath2 t ht'
          have hg : gph τ t = Complex.exp (((-τ : ℝ) : ℂ) * Complex.I) := by
            unfold gph; simp only [not_le.2 ht', ↓reduceIte]
          have hq : (((t + (s + R - τ) : ℝ) : ℂ) + (R : ℂ) * Complex.I) = ω + (τ : ℂ) * cdir + ((t - τ : ℝ) : ℂ) := by
            apply Complex.ext <;> simp [cdir, hτdef, hsdef] <;> ring
          have e : Complex.exp ω * Complex.exp (-(ω + (τ : ℂ) * cdir + ((t - τ : ℝ) : ℂ))) =
              ((Real.exp (-t) : ℝ) : ℂ) * Complex.exp (((-τ : ℝ) : ℂ) * Complex.I) := by
            rw [← Complex.exp_add, Complex.ofReal_exp, ← Complex.exp_add]; congr 1
            unfold cdir; push_cast; ring
          simp only [hΦ, hG, hp, hg, hq]
          linear_combination (Bf (ω + (τ : ℂ) * cdir + ((t - τ : ℝ) : ℂ))) * (-e)
      _ = Complex.exp ω * ∫ t in Ioi τ, G (((t + (s + R - τ) : ℝ) : ℂ) + (R : ℂ) * Complex.I) :=
          integral_const_mul _ _
      _ = Complex.exp ω * Kd G R (s + R) := by
          rw [show (∫ t in Ioi τ, G (((t + (s + R - τ) : ℝ) : ℂ) + (R : ℂ) * Complex.I)) =
            ∫ t in Ioi τ, (fun σ : ℝ => G ((σ : ℂ) + (R : ℂ) * Complex.I)) (t + (s + R - τ)) from rfl, hsh]
          rfl
  rw [hTop, hsplit, hJ, hK]
  unfold Hd
  ring

theorem tauR_zero_of_hor (R l : ℝ) (hR : 0 < R) {ω : ℂ} (hω : ω ∈ UhorD R l) : tauR R ω = 0 := by
  obtain ⟨-, -, h | h⟩ := hω
  · unfold tauR; exact max_eq_left ((min_le_left _ _).trans (by linarith))
  · unfold tauR; exact max_eq_left ((min_le_right _ _).trans (by linarith))

theorem extW_of_mem (W : Set ℂ) (u : W → ℂ) (z : ℂ) (hz : z ∈ W) : extW W u z = u ⟨z, hz⟩ := by
  simp [extW, hz]

theorem extW_continuousOn (W : Set ℂ) (u : W → ℂ) (hu : Continuous u) : ContinuousOn (extW W u) W := by
  rw [continuousOn_iff_continuous_domRestrict]
  have : W.domRestrict (extW W u) = u := by
    funext ⟨z, hz⟩
    simp [extW, hz]
  rw [this]; exact hu

theorem extW_norm (W : Set ℂ) (u : W → ℂ) (c : ℝ) (hbu : ∀ x, ‖u x‖ ≤ c) (hc : 0 ≤ c) (z : ℂ) :
    ‖extW W u z‖ ≤ c := by
  unfold extW
  split_ifs with h
  · exact hbu _
  · simpa using hc

theorem G_differentiableOn (R m l : ℝ) (a1 a2 a3 : ℂ → ℂ)
    (d1 : DifferentiableOn ℂ a1 (OiD R m l)) (d2 : DifferentiableOn ℂ a2 (OiD R m l))
    (d3 : DifferentiableOn ℂ a3 (OiD R m l)) (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (f : ℂ → ℂ) (df : DifferentiableOn ℂ f (OiD R m l))
    (hbf : ∀ z ∈ OiD R m l, ‖f z‖ ≤ 1 / 2) :
    DifferentiableOn ℂ (fun z => Complex.exp (-z) * bfun (a1 z) (a2 z) (a3 z) (f z)) (OiD R m l) := by
  have hB := bfun_differentiableOn (OiD R m l) a1 a2 a3 f d1 d2 d3 df
    (fun z hz => hb1 z (OiD_subset R m l hz)) (fun z hz => hb3 z (OiD_subset R m l hz)) hbf
  exact (differentiableOn_id.neg.cexp).mul hB

theorem tauR_Ocd (R m : ℝ) (_hR : 0 < R) {ω : ℂ} (hω : ω ∈ OcdD R m) : tauR R ω = R - ω.im := by
  obtain ⟨-, h2, h3⟩ := hω
  unfold tauR
  rw [min_eq_left (by linarith), max_eq_right (by linarith)]

theorem bfun_bound_17 (a1 a2 a3 e : ℂ) (h1 : ‖a1‖ ≤ 1 / 32) (h2 : ‖a2‖ ≤ 1 / 32) (h3 : ‖a3‖ ≤ 1 / 32)
    (he : ‖e‖ ≤ 1 / 2) : ‖bfun a1 a2 a3 e‖ ≤ 17 / 64 := by
  have := bfun_bound (1 / 32) (by norm_num) le_rfl a1 a2 a3 e h1 h2 h3 he
  linarith

theorem Bf_continuousOn (R m l : ℝ) (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l))
    (h2 : ContinuousOn a2 (OmD R m l)) (h3 : ContinuousOn a3 (OmD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32)
    (u : OmD R m l → ℂ) (hu : Continuous u) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    ContinuousOn (fun z => bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) (OmD R m l) := by
  have hext : (fun x : (OmD R m l) => extW (OmD R m l) u x.1) = u := funext fun x => by simp [extW, x.2]
  have hc : ∀ {f : ℂ → ℂ}, ContinuousOn f (OmD R m l) → Continuous (fun x : (OmD R m l) => f x.1) := fun hf =>
    continuousOn_iff_continuous_domRestrict.1 hf
  have hBc : Continuous (fun x : (OmD R m l) => bfun (a1 x.1) (a2 x.1) (a3 x.1) (extW (OmD R m l) u x.1)) := by
    refine bfun_continuous (X := (OmD R m l)) _ _ _ _ (hc h1) (hc h2) (hc h3) ?_ (fun x => hb1 _ x.2) (fun x => hb3 _ x.2)
      (fun x => ?_)
    · rw [hext]; exact hu
    · rw [show extW (OmD R m l) u x.1 = u x by simp [extW, x.2] ]; exact hbu x
  exact continuousOn_iff_continuous_domRestrict.2 hBc

theorem G_line (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (_hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32)
    (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32) (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32)
    (u : OmD R m l → ℂ) (hu : Continuous u) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    (Continuous fun σ : ℝ => (fun z : ℂ => Complex.exp (-z) *
      bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) ((σ : ℂ) + (R : ℂ) * Complex.I)) ∧
    ∀ ξ : ℝ, IntegrableOn (fun σ : ℝ => (fun z : ℂ => Complex.exp (-z) *
      bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) ((σ : ℂ) + (R : ℂ) * Complex.I)) (Ioi ξ) := by
  have hline : ∀ σ : ℝ, (σ : ℂ) + (R : ℂ) * Complex.I ∈ (OmD R m l) := by
    intro σ
    refine ⟨?_, ?_, Or.inl ?_⟩ <;> simp <;> linarith
  have hBW : ContinuousOn (fun z => bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) (OmD R m l) :=
    Bf_continuousOn R m l a1 a2 a3 h1 h2 h3 hb1 hb3 u hu hbu
  have hGW : ContinuousOn (fun z : ℂ => Complex.exp (-z) * bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) (OmD R m l) :=
    (Complex.continuous_exp.comp continuous_neg).continuousOn.mul hBW
  have hcont : Continuous fun σ : ℝ => (fun z : ℂ => Complex.exp (-z) *
      bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) ((σ : ℂ) + (R : ℂ) * Complex.I) :=
    hGW.comp_continuous (by fun_prop) hline
  refine ⟨hcont, fun ξ => ?_⟩
  refine Integrable.mono' ((integrableOn_exp_neg_Ioi ξ).mul_const (17 / 64 : ℝ)) hcont.aestronglyMeasurable.restrict ?_
  refine (ae_restrict_iff' measurableSet_Ioi).2 (Filter.Eventually.of_forall fun σ _ => ?_)
  have hz := hline σ
  have hb := bfun_bound_17 _ _ _ _ (hb1 _ hz) (hb2 _ hz) (hb3 _ hz) (extW_norm (OmD R m l) u (1 / 2) hbu (by norm_num) ((σ : ℂ) + (R : ℂ) * Complex.I))
  simp only [norm_mul, Complex.norm_exp, Complex.neg_re, Complex.add_re, Complex.ofReal_re, Complex.mul_re,
    Complex.I_re, Complex.ofReal_im, Complex.I_im]
  have := Real.exp_pos (-σ)
  have h0 : Real.exp (-(σ + (R * 0 - 0 * 1))) = Real.exp (-σ) := by simp
  rw [h0]
  nlinarith [norm_nonneg (bfun (a1 ((σ : ℂ) + (R : ℂ) * Complex.I)) (a2 ((σ : ℂ) + (R : ℂ) * Complex.I))
    (a3 ((σ : ℂ) + (R : ℂ) * Complex.I)) (extW (OmD R m l) u ((σ : ℂ) + (R : ℂ) * Complex.I)))]

theorem extW_TopD_eq (R : ℝ) (W : Set ℂ) (hW : DiagInv R W) (a1 a2 a3 : ℂ → ℂ) (u : W → ℂ) {ω : ℂ} (hω : ω ∈ W) :
    extW W (TopD R W hW a1 a2 a3 u) ω = TopD R W hW a1 a2 a3 u ⟨ω, hω⟩ := by
  simp [extW, hω]

theorem TopD_holo (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (d1 : DifferentiableOn ℂ a1 (OiD R m l))
    (d2 : DifferentiableOn ℂ a2 (OiD R m l)) (d3 : DifferentiableOn ℂ a3 (OiD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (u : OmD R m l → ℂ) (hu : Continuous u)
    (hdu : DifferentiableOn ℂ (extW (OmD R m l) u) (OiD R m l)) (hbu : ∀ x, ‖u x‖ ≤ 1 / 2) :
    DifferentiableOn ℂ (extW (OmD R m l) (TopD R (OmD R m l) hW a1 a2 a3 u)) (OiD R m l) := by
  set T := TopD R (OmD R m l) hW a1 a2 a3 u with hT
  have hUW : (OiD R m l) ⊆ (OmD R m l) := OiD_subset R m l
  have hbE : ∀ z ∈ (OiD R m l), ‖extW (OmD R m l) u z‖ ≤ 1 / 2 := fun z _ => extW_norm (OmD R m l) u (1 / 2) hbu (by norm_num) z
  have hBd : DifferentiableOn ℂ (fun z => bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) (OiD R m l) :=
    bfun_differentiableOn (OiD R m l) a1 a2 a3 _ d1 d2 d3 hdu (fun z hz => hb1 z (hUW hz)) (fun z hz => hb3 z (hUW hz)) hbE
  have hBb : ∀ z ∈ (OiD R m l), ‖bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)‖ ≤ 17 / 64 := fun z hz =>
    bfun_bound_17 _ _ _ _ (hb1 z (hUW hz)) (hb2 z (hUW hz)) (hb3 z (hUW hz)) (hbE z hz)
  -- the horizontal part
  have hhor : DifferentiableOn ℂ (extW (OmD R m l) T) (UhorD R l) := by
    have hsub : UhorD R l ⊆ (OiD R m l) := UhorD_subset R m l hm
    have hinv : ∀ z ∈ UhorD R l, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ UhorD R l := by
      rintro z ⟨h1', h2', h3' | h3'⟩ t ht
      · exact ⟨by simpa using h1', by simpa using h2', Or.inl (by simpa using h3')⟩
      · exact ⟨by simpa using h1', by simpa using h2', Or.inr (by simp; linarith)⟩
    have hpi := param_integral_differentiableOn (UhorD R l) (UhorD_isOpen R l) hinv _ (hBd.mono hsub) (17 / 64)
      (fun z hz => hBb z (hsub hz))
    refine (hpi.neg).congr (fun ω hω => ?_)
    have hωW := hUW (hsub hω)
    rw [extW_TopD_eq R (OmD R m l) hW a1 a2 a3 u hωW]
    exact TopD_eq_horizontal R (OmD R m l) hW a1 a2 a3 u ω hωW (tauR_zero_of_hor R l hR hω)
  -- the diagonal part
  have hGd := G_differentiableOn R m l a1 a2 a3 d1 d2 d3 hb1 hb3 (extW (OmD R m l) u) hdu hbE
  obtain ⟨hlc, hlint⟩ := G_line R m l hR hRl hm hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3 u hu hbu
  have hcd : DifferentiableOn ℂ (extW (OmD R m l) T) (OcdD R m) := by
    have hsub : OcdD R m ⊆ (OiD R m l) := OcdD_subset R m l hRl.le
    have hder := diag_hasDerivAt (fun z => Complex.exp (-z) * bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) R (OiD R m l)
      (OcdD R m) (OiD_isOpen R m l) (OcdD_isOpen R m) hGd (fun ω hω => hω.2.1.le) (fun ω hω σ hσ => by
        obtain ⟨h1', h2', h3'⟩ := hω
        refine ⟨?_, ?_, Or.inr (Or.inl ?_)⟩ <;> simp only [ray_re, ray_im] <;> linarith [hσ.1, hσ.2]) hlc hlint
    have hF : DifferentiableOn ℂ (fun z => -(Complex.exp z * Hd (fun z => Complex.exp (-z) *
        bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) u z)) R z)) (OcdD R m) := by
      intro ω hω
      have := (hder ω hω).differentiableAt
      exact (((Complex.differentiableAt_exp).mul this).neg).differentiableWithinAt
    refine hF.congr (fun ω hω => ?_)
    have hωW := hUW (hsub hω)
    rw [extW_TopD_eq R (OmD R m l) hW a1 a2 a3 u hωW]
    exact TopD_eq_Hd R (OmD R m l) hW a1 a2 a3 u h1 h2 h3 hu hb1 hb2 hb3 hbu ω hωW hω.2.1.le (tauR_Ocd R m hR hω)
  -- the line
  have hlineN : IsOpen {ω : ℂ | -m < ω.im ∧ ω.im < l ∧ ω.re - ω.im < -2 * R} := by
    simp only [ofPred_and]
    exact (isOpen_lt continuous_const Complex.continuous_im).inter
      ((isOpen_lt Complex.continuous_im continuous_const).inter
        (isOpen_lt (Complex.continuous_re.sub Complex.continuous_im) continuous_const))
  have hNU : {ω : ℂ | -m < ω.im ∧ ω.im < l ∧ ω.re - ω.im < -2 * R} ⊆ (OiD R m l) := fun ω hω =>
    ⟨hω.1, hω.2.1, Or.inr (Or.inl hω.2.2)⟩
  have hext_c : ContinuousOn (extW (OmD R m l) T) (OmD R m l) := extW_continuousOn (OmD R m l) T (TopD_continuous R (OmD R m l) hW a1 a2 a3 u h1 h2 h3 hu hb1 hb2 hb3 hbu)
  have hglue : DifferentiableOn ℂ (extW (OmD R m l) T) {ω : ℂ | -m < ω.im ∧ ω.im < l ∧ ω.re - ω.im < -2 * R} := by
    refine glue_horizontal hlineN R (hext_c.mono (hNU.trans hUW)) ?_ ?_
    · refine hcd.mono ?_
      rintro ω ⟨⟨h1', h2', h3'⟩, h4⟩
      exact ⟨h1', h4, h3'⟩
    · refine hhor.mono ?_
      rintro ω ⟨⟨h1', h2', h3'⟩, h4⟩
      have h4' : R < ω.im := h4
      exact ⟨by linarith, h2', Or.inl h4⟩
  intro ω hω
  rcases OiD_cases R m l hR hRl hω with h | h | h
  · exact (hhor.differentiableAt ((UhorD_isOpen R l).mem_nhds h)).differentiableWithinAt
  · exact (hcd.differentiableAt ((OcdD_isOpen R m).mem_nhds h)).differentiableWithinAt
  · exact (hglue.differentiableAt (hlineN.mem_nhds ⟨hω.1, hω.2.1, h.2⟩)).differentiableWithinAt

theorem shift_im (ω : ℂ) (x : ℝ) : (ω + (x : ℂ) * Complex.I).im = ω.im + x := by simp

theorem shift_re (ω : ℂ) (x : ℝ) : (ω + (x : ℂ) * Complex.I).re = ω.re := by simp

theorem diag_ode (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (d1 : DifferentiableOn ℂ a1 (OiD R m l))
    (d2 : DifferentiableOn ℂ a2 (OiD R m l)) (d3 : DifferentiableOn ℂ a3 (OiD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) (e : OmD R m l →ᵇ ℂ) (hn : ‖e‖ ≤ 1 / 2)
    (hf : ∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω)
    (hh : DifferentiableOn ℂ (extW (OmD R m l) e) (OiD R m l)) :
    ∀ ω ∈ OiD R m l, HasDerivAt (extW (OmD R m l) e)
      (extW (OmD R m l) e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW (OmD R m l) e ω)) ω := by
  have hUW : (OiD R m l) ⊆ (OmD R m l) := OiD_subset R m l
  have hbe : ∀ x, ‖(e : (OmD R m l) → ℂ) x‖ ≤ 1 / 2 := fun x => (norm_coe_le_norm e x).trans hn
  have hbE : ∀ z ∈ (OiD R m l), ‖extW (OmD R m l) e z‖ ≤ 1 / 2 := fun z _ => extW_norm (OmD R m l) e (1 / 2) hbe (by norm_num) z
  have hBd : DifferentiableOn ℂ (fun z => bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) e z)) (OiD R m l) :=
    bfun_differentiableOn (OiD R m l) a1 a2 a3 _ d1 d2 d3 hh (fun z hz => hb1 z (hUW hz)) (fun z hz => hb3 z (hUW hz)) hbE
  have hBb : ∀ z ∈ (OiD R m l), ‖bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) e z)‖ ≤ 17 / 64 := fun z hz =>
    bfun_bound_17 _ _ _ _ (hb1 z (hUW hz)) (hb2 z (hUW hz)) (hb3 z (hUW hz)) (hbE z hz)
  have hfe : ∀ ω (hω : ω ∈ (OmD R m l)), extW (OmD R m l) e ω = TopD R (OmD R m l) hW a1 a2 a3 e ⟨ω, hω⟩ := by
    intro ω hω
    rw [show extW (OmD R m l) e ω = e ⟨ω, hω⟩ by simp [extW, hω] ]
    exact hf ⟨ω, hω⟩
  -- the horizontal part
  have hhor : ∀ ω ∈ UhorD R l, HasDerivAt (extW (OmD R m l) e) (extW (OmD R m l) e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW (OmD R m l) e ω)) ω := by
    intro ω₀ hω₀
    have hsub : UhorD R l ⊆ (OiD R m l) := UhorD_subset R m l hm
    have hinv : ∀ z ∈ UhorD R l, ∀ t : ℝ, 0 ≤ t → z + (t : ℂ) ∈ UhorD R l := by
      rintro z ⟨h1', h2', h3' | h3'⟩ t ht
      · exact ⟨by simpa using h1', by simpa using h2', Or.inl (by simpa using h3')⟩
      · exact ⟨by simpa using h1', by simpa using h2', Or.inr (by simp; linarith)⟩
    have hG := param_integral_ode (UhorD R l) (UhorD_isOpen R l) hinv _ (hBd.mono hsub) (17 / 64)
      (fun z hz => hBb z (hsub hz)) hω₀
    have hEq : ∀ ω ∈ UhorD R l, extW (OmD R m l) e ω = -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
        bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW (OmD R m l) e (ω + t)) := by
      intro ω hω
      have hωW := hUW (hsub hω)
      rw [hfe ω hωW]
      exact TopD_eq_horizontal R (OmD R m l) hW a1 a2 a3 e ω hωW (tauR_zero_of_hor R l hR hω)
    have hev : extW (OmD R m l) e =ᶠ[𝓝 ω₀] fun ω => -∫ t in Ioi (0 : ℝ), ((Real.exp (-t) : ℝ) : ℂ) *
        bfun (a1 (ω + t)) (a2 (ω + t)) (a3 (ω + t)) (extW (OmD R m l) e (ω + t)) := by
      filter_upwards [(UhorD_isOpen R l).mem_nhds hω₀] with ω hω
      exact hEq ω hω
    refine (hG.neg.congr_of_eventuallyEq hev).congr_deriv ?_
    rw [hEq ω₀ hω₀]
    ring
  -- the diagonal part
  have hGd := G_differentiableOn R m l a1 a2 a3 d1 d2 d3 hb1 hb3 (extW (OmD R m l) e) hh hbE
  obtain ⟨hlc, hlint⟩ := G_line R m l hR hRl hm hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3 e e.continuous hbe
  have hcd : ∀ ω ∈ OcdD R m, HasDerivAt (extW (OmD R m l) e) (extW (OmD R m l) e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW (OmD R m l) e ω)) ω := by
    intro ω₀ hω₀
    have hsub : OcdD R m ⊆ (OiD R m l) := OcdD_subset R m l hRl.le
    have hder := diag_hasDerivAt (fun z => Complex.exp (-z) * bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) e z)) R (OiD R m l)
      (OcdD R m) (OiD_isOpen R m l) (OcdD_isOpen R m) hGd (fun ω hω => hω.2.1.le) (fun ω hω σ hσ => by
        obtain ⟨h1', h2', h3'⟩ := hω
        refine ⟨?_, ?_, Or.inr (Or.inl ?_)⟩ <;> simp only [ray_re, ray_im] <;> linarith [hσ.1, hσ.2]) hlc hlint
      ω₀ hω₀
    have hEq : ∀ ω ∈ OcdD R m, extW (OmD R m l) e ω = -(Complex.exp ω * Hd (fun z => Complex.exp (-z) *
        bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) e z)) R ω) := by
      intro ω hω
      have hωW := hUW (hsub hω)
      rw [hfe ω hωW]
      exact TopD_eq_Hd R (OmD R m l) hW a1 a2 a3 e h1 h2 h3 e.continuous hb1 hb2 hb3 hbe ω hωW hω.2.1.le (tauR_Ocd R m hR hω)
    have hev : extW (OmD R m l) e =ᶠ[𝓝 ω₀] fun ω => -(Complex.exp ω * Hd (fun z => Complex.exp (-z) *
        bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) e z)) R ω) := by
      filter_upwards [(OcdD_isOpen R m).mem_nhds hω₀] with ω hω
      exact hEq ω hω
    have hD := ((Complex.hasDerivAt_exp ω₀).mul hder).neg
    refine (hD.congr_of_eventuallyEq hev).congr_deriv ?_
    have h := hEq ω₀ hω₀
    have : Complex.exp ω₀ * Complex.exp (-ω₀) = 1 := by rw [← Complex.exp_add]; simp
    linear_combination (bfun (a1 ω₀) (a2 ω₀) (a3 ω₀) (extW (OmD R m l) e ω₀)) * this - h
  intro ω₀ hω₀
  rcases OiD_cases R m l hR hRl hω₀ with h | h | h
  · exact hhor ω₀ h
  · exact hcd ω₀ h
  · have hdiff : DifferentiableAt ℂ (extW (OmD R m l) e) ω₀ := hh.differentiableAt ((OiD_isOpen R m l).mem_nhds hω₀)
    have hdc : ContinuousAt (deriv (extW (OmD R m l) e)) ω₀ :=
      ((hh.analyticOnNhd (OiD_isOpen R m l)).deriv.continuousOn).continuousAt ((OiD_isOpen R m l).mem_nhds hω₀)
    have hφ : ContinuousAt (fun z => extW (OmD R m l) e z + bfun (a1 z) (a2 z) (a3 z) (extW (OmD R m l) e z)) ω₀ :=
      ((hh.add hBd).continuousOn).continuousAt ((OiD_isOpen R m l).mem_nhds hω₀)
    set z : ℕ → ℂ := fun k => ω₀ + (((1 : ℝ) / ((k : ℝ) + 1) : ℝ) : ℂ) * Complex.I with hz
    have hzt : Tendsto z atTop (𝓝 ω₀) := by
      have h0 : Tendsto (fun k : ℕ => (((1 : ℝ) / ((k : ℝ) + 1) : ℝ) : ℂ) * Complex.I) atTop (𝓝 0) := by
        have := (Complex.continuous_ofReal.tendsto 0).comp tendsto_one_div_add_atTop_nhds_zero_nat
        simpa using this.mul_const Complex.I
      have h1 := h0.const_add ω₀
      rwa [add_zero] at h1
    have hev : ∀ᶠ k : ℕ in atTop, z k ∈ UhorD R l := by
      have := (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).eventually (gt_mem_nhds (sub_pos.2 hRl))
      filter_upwards [this] with k hk
      have hp : (0 : ℝ) < 1 / ((k : ℝ) + 1) := by positivity
      have e1 : (z k).im = ω₀.im + 1 / ((k : ℝ) + 1) := by simp only [hz]; exact shift_im _ _
      refine ⟨?_, ?_, Or.inl ?_⟩ <;> rw [e1] <;> linarith [h.1]
    have hlim1 : Tendsto (fun k => deriv (extW (OmD R m l) e) (z k)) atTop (𝓝 (deriv (extW (OmD R m l) e) ω₀)) :=
      hdc.tendsto.comp hzt
    have hlim2 : Tendsto (fun k => extW (OmD R m l) e (z k) + bfun (a1 (z k)) (a2 (z k)) (a3 (z k)) (extW (OmD R m l) e (z k)))
        atTop (𝓝 (extW (OmD R m l) e ω₀ + bfun (a1 ω₀) (a2 ω₀) (a3 ω₀) (extW (OmD R m l) e ω₀))) := hφ.tendsto.comp hzt
    have heq : (fun k => deriv (extW (OmD R m l) e) (z k)) =ᶠ[atTop] fun k => extW (OmD R m l) e (z k) +
        bfun (a1 (z k)) (a2 (z k)) (a3 (z k)) (extW (OmD R m l) e (z k)) := by
      filter_upwards [hev] with k hk
      exact (hhor _ hk).deriv
    exact hdiff.hasDerivAt.congr_deriv (tendsto_nhds_unique_of_eventuallyEq hlim1 hlim2 heq)

theorem diag_main (R m l : ℝ) (hR : 0 < R) (hRl : R < l) (hm : 0 ≤ m) (hW : DiagInv R (OmD R m l))
    (a1 a2 a3 : ℂ → ℂ) (h1 : ContinuousOn a1 (OmD R m l)) (h2 : ContinuousOn a2 (OmD R m l))
    (h3 : ContinuousOn a3 (OmD R m l)) (d1 : DifferentiableOn ℂ a1 (OiD R m l))
    (d2 : DifferentiableOn ℂ a2 (OiD R m l)) (d3 : DifferentiableOn ℂ a3 (OiD R m l))
    (hb1 : ∀ ω ∈ OmD R m l, ‖a1 ω‖ ≤ 1 / 32) (hb2 : ∀ ω ∈ OmD R m l, ‖a2 ω‖ ≤ 1 / 32)
    (hb3 : ∀ ω ∈ OmD R m l, ‖a3 ω‖ ≤ 1 / 32) :
    ∃ e : OmD R m l →ᵇ ℂ, ‖e‖ ≤ 1 / 2 ∧ (∀ ω, e ω = TopD R (OmD R m l) hW a1 a2 a3 e ω) ∧
      (∀ e' : OmD R m l →ᵇ ℂ, ‖e'‖ ≤ 1 / 2 → (∀ ω, e' ω = TopD R (OmD R m l) hW a1 a2 a3 e' ω) → e' = e) ∧
      DifferentiableOn ℂ (extW (OmD R m l) e) (OiD R m l) ∧
      ∀ ω ∈ OiD R m l, HasDerivAt (extW (OmD R m l) e)
        (extW (OmD R m l) e ω + bfun (a1 ω) (a2 ω) (a3 ω) (extW (OmD R m l) e ω)) ω := by
  obtain ⟨e, hnorm, hfix, huniq, s, hs0, hsb, hs, hlim⟩ := diag_fixed R (OmD R m l) hW a1 a2 a3 h1 h2 h3 hb1 hb2 hb3
  have hind : ∀ k, DifferentiableOn ℂ (extW (OmD R m l) (s k)) (OiD R m l) := by
    intro k
    induction k with
    | zero =>
      rw [hs0]
      have : extW (OmD R m l) ((0 : (OmD R m l) →ᵇ ℂ) : (OmD R m l) → ℂ) = fun _ => 0 := by
        funext z; simp [extW]
      rw [this]; exact differentiableOn_const 0
    | succ k ih =>
      have := TopD_holo R m l hR hRl hm hW a1 a2 a3 h1 h2 h3 d1 d2 d3 hb1 hb2 hb3 (s k) (s k).continuous ih
        (fun x => (norm_coe_le_norm (s k) x).trans (hsb k))
      refine this.congr (fun z hz => ?_)
      have hzW := OiD_subset R m l hz
      rw [extW_of_mem (OmD R m l) _ z hzW, extW_of_mem (OmD R m l) _ z hzW]
      exact hs k ⟨z, hzW⟩
  have hu : TendstoUniformly (fun k => ⇑(s k)) ⇑e atTop :=
    BoundedContinuousFunction.tendsto_iff_tendstoUniformly.1 hlim
  have hUW : TendstoUniformlyOn (fun k => extW (OmD R m l) (s k)) (extW (OmD R m l) e) atTop (OiD R m l) := by
    rw [Metric.tendstoUniformlyOn_iff]
    intro ε hε
    filter_upwards [Metric.tendstoUniformly_iff.1 hu ε hε] with k hk z hz
    have hzW := OiD_subset R m l hz
    rw [extW_of_mem (OmD R m l) _ z hzW, extW_of_mem (OmD R m l) _ z hzW]
    exact hk ⟨z, hzW⟩
  have hdiff : DifferentiableOn ℂ (extW (OmD R m l) e) (OiD R m l) :=
    hUW.tendstoLocallyUniformlyOn.differentiableOn (Filter.Eventually.of_forall hind) (OiD_isOpen R m l)
  exact ⟨e, hnorm, hfix, huniq, hdiff,
    diag_ode R m l hR hRl hm hW a1 a2 a3 h1 h2 h3 d1 d2 d3 hb1 hb2 hb3 e hnorm hfix hdiff⟩

end DSS.Strip
