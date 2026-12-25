import DSS.Koebe
import DSS.KoebeTopology
import DSS.KoebeAreaPolar
import DSS.KoebeAreaVol
import DSS.KoebeEllipse

/-!
# The area theorem (#1329, leankoebe; notes/NO_ECHO_LARGE_D.md, Lemma 1)

`areaThm : AreaThm`: if `τ` is holomorphic on the unit disc and `G z = z + s₁ + s₂/z + τ(1/z)/z²` is one to one on
`|z| > 1`, then `|s₂| ≤ 1`.

Proof, for `1 < r < R`: with `A = 1 − s₂/z²`, `B = z⁻³ κ(1/z)`, `κ = 2τ + uτ'`, one has `G' = A − B`.
* The area of `G` of the closed annulus `r ≤ |z| ≤ R` is `∫ |G'|²` (`vol_image_eq`, `G` one to one), and
  `|G'|² ≥ Re (conj A (A − 2B))`, whose integral is `π(R² − r²) + π|s₂|²(r⁻² − R⁻²)` (`annulus_integral_Q`: polar
  coordinates, the circle integrals of `KoebeFourier.lean`).
* The image lies in the ellipse `s₁ + {y + β conj y : |y| ≤ R'}`, `β = s₂/R²`, `R' = R + 2M/R²`, `M` a bound of `τ` on
  `|u| ≤ 1/2` (`G_image_subset`): the circle `|z| = R` lies in it (`circle_bound`), the exterior of the ellipse is
  connected and meets the image of `|z| > R`, so lies in it (`KoebeTopology.lean`), and `G` is one to one. Its area is
  `≤ π R'²` (`ellipse_volume`).
* So `π(R² − r²) + π|s₂|²(r⁻² − R⁻²) ≤ π(R + 2M/R²)²` (`area_ineq`); `R → ∞` gives `|s₂|² ≤ r⁴`
  (`area_limit_R`) and `r → 1` gives `|s₂| ≤ 1`.
-/

namespace DSS.Koebe

open Complex Set Metric MeasureTheory Filter Topology
open scoped Real ComplexConjugate

/-- `2 τ + u τ'`. -/
noncomputable def kap (τ : ℂ → ℂ) (u : ℂ) : ℂ := 2 * τ u + u * deriv τ u

theorem kap_diff {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) :
    DifferentiableOn ℂ (kap τ) (ball 0 1) := by
  have h := hτ.deriv isOpen_ball
  unfold kap
  exact (hτ.const_mul 2).add (differentiableOn_id.mul h)

theorem Gfun_hasDerivAt {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) (s₁ s₂ : ℂ) {z : ℂ}
    (hz : 1 < ‖z‖) : HasDerivAt (Gfun s₁ s₂ τ) (Acf s₂ z - Bcf (kap τ) z) z := by
  obtain ⟨hz0, hzb, -, -⟩ := outside_facts hz
  have hinv : HasDerivAt (fun z : ℂ => z⁻¹) (-(z ^ 2)⁻¹) z := hasDerivAt_inv hz0
  have hτd : HasDerivAt τ (deriv τ z⁻¹) z⁻¹ :=
    (hτ.differentiableAt (isOpen_ball.mem_nhds hzb)).hasDerivAt
  have hT : HasDerivAt (fun u : ℂ => u ^ 2 * τ u)
      (((2 : ℕ) : ℂ) * z⁻¹ ^ (2 - 1) * τ z⁻¹ + z⁻¹ ^ 2 * deriv τ z⁻¹) z⁻¹ :=
    (hasDerivAt_pow 2 z⁻¹).mul hτd
  have hcomp := hT.comp z hinv
  have h1 := (((hasDerivAt_id z).add_const s₁).add (hinv.const_mul s₂)).add hcomp
  convert h1 using 1
  · funext w
    simp only [Gfun, Pi.add_apply, Function.comp_apply, id]
  · simp only [Acf, Bcf, kap, ← inv_pow]
    norm_num
    ring

theorem Qc_re_le (A B : ℂ) : ((starRingEnd ℂ) A * (A - 2 * B)).re ≤ ‖A - B‖ ^ 2 := by
  rw [Complex.sq_norm, Complex.normSq_apply]
  simp only [Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.sub_re, Complex.sub_im,
    Complex.mul_im, Complex.re_ofNat, Complex.im_ofNat]
  nlinarith [sq_nonneg B.re, sq_nonneg B.im]

theorem Acf_continuousOn (s : ℂ) : ContinuousOn (Acf s) {z : ℂ | 1 < ‖z‖} := by
  have hinv : ContinuousOn (fun z : ℂ => z⁻¹) {z : ℂ | 1 < ‖z‖} := by
    refine continuousOn_inv₀.mono ?_
    intro z hz
    have : z ≠ 0 := by rintro rfl; simp at hz; linarith
    exact this
  exact continuousOn_const.sub (continuousOn_const.mul (hinv.pow 2))

theorem Bcf_continuousOn {κ : ℂ → ℂ} (hκ : DifferentiableOn ℂ κ (ball 0 1)) :
    ContinuousOn (Bcf κ) {z : ℂ | 1 < ‖z‖} := by
  have hinv : ContinuousOn (fun z : ℂ => z⁻¹) {z : ℂ | 1 < ‖z‖} := by
    refine continuousOn_inv₀.mono ?_
    intro z hz
    have : z ≠ 0 := by rintro rfl; simp at hz; linarith
    exact this
  have hmaps : MapsTo (fun z : ℂ => z⁻¹) {z : ℂ | 1 < ‖z‖} (ball 0 1) := by
    intro z hz
    have hz : 1 < ‖z‖ := hz
    simp only [mem_ball, dist_zero_right, norm_inv]
    exact inv_lt_one_of_one_lt₀ hz
  exact (hinv.pow 3).mul (hκ.continuousOn.comp hinv hmaps)

/-- The inverse of `y ↦ y + β conj y` (for `|β| < 1`). -/
noncomputable def mfun (β p : ℂ) : ℂ := (p - β * conj p) / ((1 - ‖β‖ ^ 2 : ℝ) : ℂ)

theorem mfun_denom {β : ℂ} (hβ : ‖β‖ < 1) : ((1 - ‖β‖ ^ 2 : ℝ) : ℂ) ≠ 0 := by
  have : 0 < 1 - ‖β‖ ^ 2 := by nlinarith [norm_nonneg β]
  exact_mod_cast this.ne'

theorem ell_mfun {β : ℂ} (hβ : ‖β‖ < 1) (p : ℂ) : mfun β p + β * conj (mfun β p) = p := by
  have hD := mfun_denom hβ
  have hββ : β * conj β = ((‖β‖ ^ 2 : ℝ) : ℂ) := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
  unfold mfun
  rw [map_div₀, Complex.conj_ofReal, map_sub, map_mul, Complex.conj_conj]
  push_cast at hD hββ ⊢
  field_simp
  linear_combination (-p) * hββ

theorem mfun_ell {β : ℂ} (hβ : ‖β‖ < 1) (y : ℂ) : mfun β (y + β * conj y) = y := by
  have hD := mfun_denom hβ
  have hββ : β * conj β = ((‖β‖ ^ 2 : ℝ) : ℂ) := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
  unfold mfun
  rw [map_add, map_mul, Complex.conj_conj]
  push_cast at hD hββ ⊢
  field_simp
  linear_combination (-y) * hββ

theorem mfun_add (β a b : ℂ) : mfun β (a + b) = mfun β a + mfun β b := by
  simp only [mfun, map_add]
  ring

theorem norm_mfun_le {β : ℂ} (hβ : ‖β‖ ≤ 1 / 2) (p : ℂ) : ‖mfun β p‖ ≤ 2 * ‖p‖ := by
  have hb := norm_nonneg β
  have hD : 0 < 1 - ‖β‖ ^ 2 := by nlinarith
  unfold mfun
  rw [norm_div, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hD, div_le_iff₀ hD]
  have h1 : ‖p - β * conj p‖ ≤ (1 + ‖β‖) * ‖p‖ := by
    calc ‖p - β * conj p‖ ≤ ‖p‖ + ‖β * conj p‖ := norm_sub_le _ _
      _ = (1 + ‖β‖) * ‖p‖ := by rw [norm_mul, Complex.norm_conj]; ring
  have h2 : (1 + ‖β‖) * ‖p‖ ≤ 2 * ‖p‖ * (1 - ‖β‖ ^ 2) := by
    have : 1 + ‖β‖ ≤ 2 * (1 - ‖β‖ ^ 2) := by nlinarith
    nlinarith [norm_nonneg p]
  linarith

theorem norm_le_mfun {β : ℂ} (hβ : ‖β‖ ≤ 1 / 2) (p : ℂ) : ‖p‖ ≤ 3 / 2 * ‖mfun β p‖ := by
  have hβ1 : ‖β‖ < 1 := by linarith
  have h := ell_mfun hβ1 p
  set y := mfun β p
  calc ‖p‖ = ‖y + β * conj y‖ := by rw [h]
    _ ≤ ‖y‖ + ‖β * conj y‖ := norm_add_le _ _
    _ = (1 + ‖β‖) * ‖y‖ := by rw [norm_mul, Complex.norm_conj]; ring
    _ ≤ 3 / 2 * ‖y‖ := by nlinarith [norm_nonneg y, norm_nonneg β]

theorem G_asymp {τ : ℂ → ℂ} {M : ℝ} (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ) {z : ℂ}
    (hz : 2 ≤ ‖z‖) : ‖Gfun s₁ s₂ τ z - (z + s₁ + s₂ * z⁻¹)‖ ≤ M / ‖z‖ ^ 2 := by
  have h0 : 0 < ‖z‖ := by linarith
  have e : Gfun s₁ s₂ τ z - (z + s₁ + s₂ * z⁻¹) = (z⁻¹) ^ 2 * τ z⁻¹ := by
    simp only [Gfun]; ring
  have hu : ‖z⁻¹‖ ≤ 1 / 2 := by
    rw [norm_inv]
    calc ‖z‖⁻¹ ≤ 2⁻¹ := inv_anti₀ (by norm_num) hz
      _ = 1 / 2 := by norm_num
  rw [e, norm_mul, norm_pow, norm_inv]
  have h1 := hM z⁻¹ hu
  calc ‖z‖⁻¹ ^ 2 * ‖τ z⁻¹‖ ≤ ‖z‖⁻¹ ^ 2 * M := by gcongr
    _ = M / ‖z‖ ^ 2 := by field_simp

theorem circle_bound {τ : ℂ → ℂ} {M : ℝ} (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ)
    {R : ℝ} (hR : 2 ≤ R) (hβ : ‖s₂ / (R : ℂ) ^ 2‖ ≤ 1 / 2) {z : ℂ} (hz : ‖z‖ = R) :
    ‖mfun (s₂ / (R : ℂ) ^ 2) (Gfun s₁ s₂ τ z - s₁)‖ ≤ R + 2 * (M / R ^ 2) := by
  have hz2 : 2 ≤ ‖z‖ := by rw [hz]; exact hR
  have hz0 : z ≠ 0 := by rintro rfl; simp at hz2; linarith
  have hR0 : (R : ℂ) ≠ 0 := by exact_mod_cast (by linarith : R ≠ 0)
  set β := s₂ / (R : ℂ) ^ 2 with hβdef
  have hzinv : s₂ * z⁻¹ = β * conj z := by
    rw [Complex.inv_def, Complex.normSq_eq_norm_sq, hz, hβdef]
    push_cast
    field_simp
  have e : Gfun s₁ s₂ τ z - s₁ = (z + β * conj z) + (Gfun s₁ s₂ τ z - (z + s₁ + s₂ * z⁻¹)) := by
    rw [← hzinv]; ring
  rw [e, mfun_add, mfun_ell (by linarith)]
  have h1 := G_asymp hM s₁ s₂ hz2
  rw [hz] at h1
  calc ‖z + mfun β (Gfun s₁ s₂ τ z - (z + s₁ + s₂ * z⁻¹))‖
      ≤ ‖z‖ + ‖mfun β (Gfun s₁ s₂ τ z - (z + s₁ + s₂ * z⁻¹))‖ := norm_add_le _ _
    _ ≤ R + 2 * (M / R ^ 2) := by
      have := norm_mfun_le hβ (Gfun s₁ s₂ τ z - (z + s₁ + s₂ * z⁻¹))
      rw [hz]; linarith

theorem G_lower {τ : ℂ → ℂ} {M : ℝ} (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ) {z : ℂ}
    (hz : 2 ≤ ‖z‖) : ‖z‖ - ‖s₁‖ - ‖s₂‖ - M ≤ ‖Gfun s₁ s₂ τ z‖ := by
  have h1 := G_asymp hM s₁ s₂ hz
  have h0 : 0 < ‖z‖ := by linarith
  have hM0 : 0 ≤ M := le_trans (norm_nonneg _) (hM 0 (by simp))
  have h2 : ‖z + s₁ + s₂ * z⁻¹‖ ≤ ‖Gfun s₁ s₂ τ z‖ + M / ‖z‖ ^ 2 := by
    have := norm_sub_norm_le (z + s₁ + s₂ * z⁻¹) (Gfun s₁ s₂ τ z)
    rw [norm_sub_rev] at this
    linarith
  have h3 : ‖z‖ - ‖s₁‖ - ‖s₂ * z⁻¹‖ ≤ ‖z + s₁ + s₂ * z⁻¹‖ := by
    have := norm_add_le (z + s₁) (s₂ * z⁻¹)
    have h4 := norm_sub_norm_le z (-s₁)
    have h5 : ‖z‖ - ‖s₁‖ ≤ ‖z + s₁‖ := by
      have := norm_sub_norm_le z (-s₁)
      simpa [sub_neg_eq_add, norm_neg] using this
    have h6 := norm_sub_norm_le (z + s₁) (-(s₂ * z⁻¹))
    simp only [sub_neg_eq_add, norm_neg] at h6
    linarith
  have h7 : ‖s₂ * z⁻¹‖ ≤ ‖s₂‖ := by
    rw [norm_mul, norm_inv]
    have : ‖z‖⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by linarith)
    nlinarith [norm_nonneg s₂]
  have h8 : M / ‖z‖ ^ 2 ≤ M := by
    rw [div_le_iff₀ (by positivity)]
    have h9 : 1 ≤ ‖z‖ ^ 2 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left h9 hM0]
  linarith

/-- The exterior of the ellipse, as the connected image of `{ρ > R'} × ℝ`. -/
noncomputable def Vset (s₁ β : ℂ) (R' : ℝ) : Set ℂ :=
  (fun q : ℝ × ℝ => s₁ + (((q.1 : ℂ) * Complex.exp (q.2 * I)) +
    β * conj ((q.1 : ℂ) * Complex.exp (q.2 * I)))) '' (Ioi R' ×ˢ univ)

theorem Vset_preconnected (s₁ β : ℂ) (R' : ℝ) : IsPreconnected (Vset s₁ β R') := by
  refine (isPreconnected_Ioi.prod isPreconnected_univ).image _ ?_
  exact (by fun_prop : Continuous (fun q : ℝ × ℝ => s₁ + (((q.1 : ℂ) * Complex.exp (q.2 * I)) +
    β * conj ((q.1 : ℂ) * Complex.exp (q.2 * I)))) ).continuousOn

theorem mem_Vset {s₁ β : ℂ} (hβ : ‖β‖ < 1) {R' : ℝ} {p : ℂ} (h : R' < ‖mfun β (p - s₁)‖) :
    p ∈ Vset s₁ β R' := by
  set y := mfun β (p - s₁) with hy
  refine ⟨(‖y‖, Complex.arg y), ⟨h, mem_univ _⟩, ?_⟩
  simp only
  rw [show ((‖y‖ : ℝ) : ℂ) * Complex.exp (Complex.arg y * I) = y from
    Complex.norm_mul_exp_arg_mul_I y, hy, ell_mfun hβ]
  ring

theorem Vset_norm {s₁ β : ℂ} (hβ : ‖β‖ < 1) {R' : ℝ} {p : ℂ} (h : p ∈ Vset s₁ β R') :
    R' < ‖mfun β (p - s₁)‖ := by
  obtain ⟨⟨ρ, θ⟩, ⟨hρ, -⟩, rfl⟩ := h
  simp only at hρ ⊢
  rw [add_sub_cancel_left, mfun_ell hβ, norm_mul, Complex.norm_real,
    Complex.norm_exp_ofReal_mul_I, mul_one, Real.norm_eq_abs]
  exact lt_of_lt_of_le hρ (le_abs_self ρ)

theorem G_image_subset {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) {M : ℝ}
    (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ)
    (hinj : InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖}) {r R : ℝ} (hr : 1 < r) (hR2 : 2 ≤ R)
    (hRs : 2 * ‖s₂‖ ≤ R ^ 2) (hRM : 2 * M ≤ R ^ 2) {z : ℂ} (hz1 : r ≤ ‖z‖) (hz2 : ‖z‖ ≤ R) :
    Gfun s₁ s₂ τ z ∈ (fun y : ℂ => s₁ + (y + (s₂ / (R : ℂ) ^ 2) * conj y)) ''
      closedBall (0 : ℂ) (R + 2 * (M / R ^ 2)) := by
  have hR0 : 0 < R := by linarith
  have hM0 : 0 ≤ M := le_trans (norm_nonneg _) (hM 0 (by simp))
  have hβ : ‖s₂ / (R : ℂ) ^ 2‖ ≤ 1 / 2 := by
    rw [norm_div, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hR0, div_le_iff₀ (by positivity)]
    linarith
  have hβ1 : ‖s₂ / (R : ℂ) ^ 2‖ < 1 := by linarith
  set β := s₂ / (R : ℂ) ^ 2 with hβdef
  set R' := R + 2 * (M / R ^ 2) with hR'
  have hR'1 : R' ≤ R + 1 := by
    have : 2 * (M / R ^ 2) ≤ 1 := by
      rw [← mul_div_assoc, div_le_one (by positivity)]; linarith
    linarith
  have hd : DifferentiableOn ℂ (Gfun s₁ s₂ τ) {z : ℂ | 1 < ‖z‖} := fun z hz =>
    (Gfun_hasDerivAt hτ s₁ s₂ hz).differentiableAt.differentiableWithinAt
  have hprop : ∀ B : ℝ, ∃ ρ : ℝ, ∀ z : ℂ, R ≤ ‖z‖ → ρ ≤ ‖z‖ → B ≤ ‖Gfun s₁ s₂ τ z‖ := by
    intro B
    refine ⟨B + ‖s₁‖ + ‖s₂‖ + M, fun z hRz hρ => ?_⟩
    have := G_lower hM s₁ s₂ (show 2 ≤ ‖z‖ by linarith)
    linarith
  have hcirc : ∀ z : ℂ, ‖z‖ = R → Gfun s₁ s₂ τ z ∉ Vset s₁ β R' := by
    intro z hz hV
    have h1 := Vset_norm hβ1 hV
    have h2 := circle_bound hM s₁ s₂ hR2 hβ hz
    linarith
  set t : ℝ := 2 * R + 2 * ‖s₁‖ + ‖s₂‖ + M + 2 with ht
  have ht2 : 2 ≤ ‖(t : ℂ)‖ := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by positivity)]
    nlinarith [norm_nonneg s₁, norm_nonneg s₂]
  have hmeet : ∃ z : ℂ, R < ‖z‖ ∧ Gfun s₁ s₂ τ z ∈ Vset s₁ β R' := by
    refine ⟨(t : ℂ), ?_, mem_Vset hβ1 ?_⟩
    · rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by positivity)]
      nlinarith [norm_nonneg s₁, norm_nonneg s₂]
    · have h1 := G_lower hM s₁ s₂ ht2
      have h2 := norm_le_mfun (β := β) hβ (Gfun s₁ s₂ τ t - s₁)
      have h3 : ‖Gfun s₁ s₂ τ t‖ - ‖s₁‖ ≤ ‖Gfun s₁ s₂ τ t - s₁‖ := by
        have := norm_sub_norm_le (Gfun s₁ s₂ τ t) s₁
        linarith
      have h4 : ‖(t : ℂ)‖ = t := by
        rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos (by positivity)]
      rw [h4] at h1
      nlinarith [norm_nonneg s₁, norm_nonneg s₂]
  have hV := annulus_image_disjoint (G := Gfun s₁ s₂ τ) (by linarith : 1 < R) hd hinj hprop
    (Vset_preconnected s₁ β R') hcirc hmeet
  rcases hz2.eq_or_lt with h | h
  · have := circle_bound hM s₁ s₂ hR2 hβ h
    exact ⟨mfun β (Gfun s₁ s₂ τ z - s₁), by simpa using this, by
      simp only [ell_mfun hβ1]; ring⟩
  · by_cases hc : ‖mfun β (Gfun s₁ s₂ τ z - s₁)‖ ≤ R'
    · exact ⟨mfun β (Gfun s₁ s₂ τ z - s₁), by simpa using hc, by simp only [ell_mfun hβ1]; ring⟩
    · exact absurd (mem_Vset hβ1 (not_le.1 hc)) (hV z (by linarith) h)

theorem area_ineq {τ : ℂ → ℂ} (hτ : DifferentiableOn ℂ τ (ball 0 1)) {M : ℝ}
    (hM : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M) (s₁ s₂ : ℂ)
    (hinj : InjOn (Gfun s₁ s₂ τ) {z | 1 < ‖z‖}) {r R : ℝ} (hr : 1 < r) (hrR : r < R)
    (hR2 : 2 ≤ R) (hRs : 2 * ‖s₂‖ ≤ R ^ 2) (hRM : 2 * M ≤ R ^ 2) :
    π * (R ^ 2 - r ^ 2) + π * ‖s₂‖ ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) ≤
      π * (R + 2 * (M / R ^ 2)) ^ 2 := by
  have hR0 : 0 < R := by linarith
  have hM0 : 0 ≤ M := le_trans (norm_nonneg _) (hM 0 (by simp))
  set Ā : Set ℂ := {z : ℂ | r ≤ ‖z‖ ∧ ‖z‖ ≤ R} with hĀ
  have hĀm : MeasurableSet Ā :=
    (measurableSet_le measurable_const measurable_norm).inter
      (measurableSet_le measurable_norm measurable_const)
  have hĀc : IsCompact Ā := by
    refine (isCompact_closedBall (0 : ℂ) R).of_isClosed_subset ?_ ?_
    · exact (isClosed_le continuous_const continuous_norm).inter
        (isClosed_le continuous_norm continuous_const)
    · intro z hz; simpa using hz.2
  have hĀ1 : Ā ⊆ {z : ℂ | 1 < ‖z‖} := fun z hz => lt_of_lt_of_le hr hz.1
  set G' : ℂ → ℂ := fun z => Acf s₂ z - Bcf (kap τ) z with hG'
  have hd : ∀ z ∈ Ā, HasDerivAt (Gfun s₁ s₂ τ) (G' z) z := fun z hz =>
    Gfun_hasDerivAt hτ s₁ s₂ (hĀ1 hz)
  have hvol := vol_image_eq hĀm hd (hinj.mono hĀ1)
  have hG'c : ContinuousOn G' {z : ℂ | 1 < ‖z‖} :=
    (Acf_continuousOn s₂).sub (Bcf_continuousOn (kap_diff hτ))
  have hfc : ContinuousOn (fun z => ‖G' z‖ ^ 2) Ā := (hG'c.mono hĀ1).norm.pow 2
  have hfi : IntegrableOn (fun z => ‖G' z‖ ^ 2) Ā := hfc.integrableOn_compact hĀc
  have hQc : ContinuousOn (fun z => (Qc s₂ (kap τ) z).re) Ā :=
    Complex.continuous_re.comp_continuousOn ((Qc_continuousOn (kap_diff hτ) s₂).mono hĀ1)
  have hQi : IntegrableOn (fun z => (Qc s₂ (kap τ) z).re) Ā := hQc.integrableOn_compact hĀc
  have hmono : ∫ z in Ā, (Qc s₂ (kap τ) z).re ≤ ∫ z in Ā, ‖G' z‖ ^ 2 := by
    refine setIntegral_mono_on hQi hfi hĀm (fun z hz => ?_)
    have := Qc_re_le (Acf s₂ z) (Bcf (kap τ) z)
    simpa [Qc, hG'] using this
  have hlow := annulus_integral_Q (kap_diff hτ) s₂ hr hrR
  have hlow' : ENNReal.ofReal (π * (R ^ 2 - r ^ 2) + π * ‖s₂‖ ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹)) ≤
      volume (Gfun s₁ s₂ τ '' Ā) := by
    rw [hvol, ← ofReal_integral_eq_lintegral_ofReal hfi (Eventually.of_forall (fun z => sq_nonneg _))]
    refine ENNReal.ofReal_le_ofReal ?_
    rw [← hlow]; exact hmono
  have hβ : ‖s₂ / (R : ℂ) ^ 2‖ ≤ 1 / 2 := by
    rw [norm_div, norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos hR0,
      div_le_iff₀ (by positivity)]
    linarith
  have hsub : Gfun s₁ s₂ τ '' Ā ⊆ (fun y : ℂ => s₁ + (y + (s₂ / (R : ℂ) ^ 2) * conj y)) ''
      closedBall (0 : ℂ) (R + 2 * (M / R ^ 2)) := by
    rintro _ ⟨z, hz, rfl⟩
    exact G_image_subset hτ hM s₁ s₂ hinj hr hR2 hRs hRM hz.1 hz.2
  have hR'0 : 0 ≤ R + 2 * (M / R ^ 2) := by positivity
  have hup : volume (Gfun s₁ s₂ τ '' Ā) ≤ ENNReal.ofReal (π * (R + 2 * (M / R ^ 2)) ^ 2) := by
    refine (measure_mono hsub).trans ?_
    rw [ellipse_volume s₁ _ (by linarith) hR'0]
    refine ENNReal.ofReal_le_ofReal ?_
    have h1 : 0 ≤ ‖s₂ / (R : ℂ) ^ 2‖ ^ 2 := sq_nonneg _
    nlinarith [mul_nonneg (mul_nonneg h1 (sq_nonneg (R + 2 * (M / R ^ 2)))) Real.pi_pos.le]
  have := hlow'.trans hup
  rwa [ENNReal.ofReal_le_ofReal_iff (by positivity)] at this

theorem area_limit_R {c M : ℝ} (r : ℝ) (hr : 1 < r)
    (h : ∀ᶠ R : ℝ in atTop, π * (R ^ 2 - r ^ 2) + π * c ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹) ≤
      π * (R + 2 * (M / R ^ 2)) ^ 2) : c ^ 2 ≤ r ^ 4 := by
  set P : ℝ → ℝ := fun x => c ^ 2 * ((r ^ 2)⁻¹ - x ^ 2) - r ^ 2 - 4 * M * x - 4 * M ^ 2 * x ^ 4
    with hP
  have hPc : Continuous P := by
    simp only [hP]; fun_prop
  have hlim : Tendsto (fun R : ℝ => P R⁻¹) atTop (𝓝 (P 0)) :=
    (hPc.tendsto 0).comp tendsto_inv_atTop_zero
  have hev : ∀ᶠ R : ℝ in atTop, P R⁻¹ ≤ 0 := by
    filter_upwards [h, eventually_gt_atTop 0] with R hR hR0
    have e : π * (R + 2 * (M / R ^ 2)) ^ 2 - (π * (R ^ 2 - r ^ 2) + π * c ^ 2 * ((r ^ 2)⁻¹ - (R ^ 2)⁻¹))
        = -(π * P R⁻¹) := by
      simp only [hP]
      field_simp
      ring
    have : 0 ≤ -(π * P R⁻¹) := by rw [← e]; linarith
    have hpi := Real.pi_pos
    by_contra hcon
    push Not at hcon
    nlinarith [mul_pos hpi hcon]
  have h0 : P 0 ≤ 0 := le_of_tendsto hlim hev
  simp only [hP] at h0
  have hr2 : 0 < r ^ 2 := by positivity
  have : c ^ 2 * (r ^ 2)⁻¹ ≤ r ^ 2 := by nlinarith
  rw [← div_eq_mul_inv, div_le_iff₀ hr2] at this
  nlinarith

theorem areaThm : AreaThm := by
  intro s₁ s₂ τ hτ hinj
  obtain ⟨M, hM⟩ := (isCompact_closedBall (0 : ℂ) (1 / 2)).exists_bound_of_continuousOn
    (hτ.continuousOn.mono (closedBall_subset_ball (by norm_num)))
  have hM' : ∀ u : ℂ, ‖u‖ ≤ 1 / 2 → ‖τ u‖ ≤ M := fun u hu => hM u (by simpa using hu)
  have hM0 : 0 ≤ M := le_trans (norm_nonneg _) (hM' 0 (by simp))
  have key : ∀ r : ℝ, 1 < r → ‖s₂‖ ^ 2 ≤ r ^ 4 := by
    intro r hr
    refine area_limit_R (M := M) r hr ?_
    filter_upwards [eventually_ge_atTop (max (max (r + 1) 2) (max (2 * ‖s₂‖) (2 * M)))] with R hR
    have h1 : r + 1 ≤ R := le_trans (le_trans (le_max_left _ _) (le_max_left _ _)) hR
    have h2 : 2 ≤ R := le_trans (le_trans (le_max_right _ _) (le_max_left _ _)) hR
    have h3 : 2 * ‖s₂‖ ≤ R := le_trans (le_trans (le_max_left _ _) (le_max_right _ _)) hR
    have h4 : 2 * M ≤ R := le_trans (le_trans (le_max_right _ _) (le_max_right _ _)) hR
    exact area_ineq hτ hM' s₁ s₂ hinj hr (by linarith) h2 (by nlinarith) (by nlinarith)
  have hlim : Tendsto (fun r : ℝ => r ^ 4) (𝓝[>] 1) (𝓝 1) := by
    have := (continuous_pow 4 : Continuous (fun r : ℝ => r ^ 4)).tendsto 1
    simpa using this.mono_left nhdsWithin_le_nhds
  have h1 : ‖s₂‖ ^ 2 ≤ 1 :=
    ge_of_tendsto hlim (eventually_nhdsWithin_of_forall (fun r hr => key r hr))
  nlinarith [norm_nonneg s₂]

end DSS.Koebe
