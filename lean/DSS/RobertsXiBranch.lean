import DSS.RobertsXi
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.FDeriv.Prod

/-!
# Row 26(b): ξ = t∂_t + r∂_r is −∂_τ at fixed x, and ξψ = −√n fβ ≠ 0 on the branch (notes/SUPERCRITICAL.md §4.2;
proof/FORMAL.md row 26(b); #1322)

**The coordinates.** For t < 0, r > 0 put τ = −ln(−t) and x = r/(−t). A field φ(t, r) = Φ(τ, x) with Φ differentiable
at (τ, x) has, pointwise,

    t ∂_t φ + r ∂_r φ = −∂_τ Φ                                    (`xi_eq_neg_dtau`).

So ξφ is minus the τ-derivative at fixed x. Also (−t)∂_t φ = (∂_τ + x∂_x)Φ (`dt_eq`), the note's form of the field
equation. With `RobertsXi.lean`, a field with ∂_τ Φ ≠ 0 at a point is not a function of t/r on any neighborhood of
the point (`not_ratio_near`; the earlier `not_ratio_of_xi_ne` needs the form on all r ≠ 0).

**The leading order.** With w = √(β²x² − 1), the leading order of §1 has y = √2 β x/w, c = f w, so that
c · y/(√2 x) = f β (`c_mul_pi`), the branch's c Π with Π = y/(√2 x) (EEG's Π, §1's map). The note's statement
"(∂_τ + x∂_x)ψ = (−t)αΠ̂ and §1, so ψ = √n fβ τ + O(n^(−1/2))" is used in this file as two hypotheses on a field
Ψ(τ, x) of the scalar field ψ: `h1`, (∂_τ + x∂_x)Ψ = √n · c · Π, and a bound on x∂_xΨ. Under them
`xi_psi` gives ξψ = −√n c Π + x∂_xΨ exactly, and `xi_psi_ne` that ξψ ≠ 0 once |x ∂_xΨ| < √n |c Π|. At the leading
order of §1 (c Π = fβ, x ∂_xΨ = 0) this is ξψ = −√n fβ ≠ 0 (`xi_psi_lo`).

What this does not contain: the note defines ψ only through "(∂_τ + x∂_x)ψ = (−t)αΠ̂" with α and Π̂ not defined in
it, and gives the normalization of ψ only at D = 4 (§4.4). `h1` is that relation with (−t)αΠ̂ = √n c Π, the
reading under which the note's claim holds; it is an hypothesis here, not a theorem about the model's equations.
The O(n^(−1/2)) of x ∂_xΨ and the O(ε) corrections to c Π are not quantified by the note, and are the second
hypothesis.
-/

namespace DSS.RobertsXi

noncomputable section

/-- τ = −ln(−t). -/
def tauOf (t : ℝ) : ℝ := -Real.log (-t)

/-- x = r/(−t). -/
def xOf (t r : ℝ) : ℝ := r / (-t)

/-- A field Φ(τ, x) as a field of (t, r). -/
def inTR (Φ : ℝ → ℝ → ℝ) (t r : ℝ) : ℝ := Φ (tauOf t) (xOf t r)

/-- Φ is differentiable at (τ, x) with partial derivatives Φ_τ and Φ_x. -/
def HasTX (Φ : ℝ → ℝ → ℝ) (Φτ Φx τ x : ℝ) : Prop :=
  HasFDerivAt (fun q : ℝ × ℝ => Φ q.1 q.2)
    (Φτ • ContinuousLinearMap.fst ℝ ℝ ℝ + Φx • ContinuousLinearMap.snd ℝ ℝ ℝ) (τ, x)

theorem hasDerivAt_tauOf {t : ℝ} (ht : t < 0) : HasDerivAt tauOf (-t⁻¹) t := by
  have h1 : HasDerivAt (fun t' : ℝ => -t') (-1) t := (hasDerivAt_neg t)
  have h2 := (Real.hasDerivAt_log (neg_ne_zero.mpr ht.ne)).comp t h1
  have h3 := h2.neg
  show HasDerivAt (fun t' => -Real.log (-t')) _ t
  exact h3.congr_deriv (by rw [inv_neg]; ring)

theorem hasDerivAt_xOf_t {t : ℝ} (ht : t < 0) (r : ℝ) : HasDerivAt (fun t' => xOf t' r) (r / t ^ 2) t := by
  have h1 : HasDerivAt (fun t' : ℝ => -t') (-1) t := (hasDerivAt_neg t)
  have h2 := (h1.inv (neg_ne_zero.mpr ht.ne)).const_mul r
  unfold xOf
  simp only [div_eq_mul_inv]
  convert h2 using 1
  field_simp

theorem hasDerivAt_xOf_r {t : ℝ} (_ht : t < 0) (r : ℝ) : HasDerivAt (fun r' => xOf t r') (-t⁻¹) r := by
  have h : HasDerivAt (fun r' : ℝ => r' / (-t)) (1 / (-t)) r := (hasDerivAt_id r).div_const (-t)
  have e : (-t⁻¹) = 1 / (-t) := by rw [one_div, inv_neg]
  rw [e]
  exact h

/-- t ∂_t φ + r ∂_r φ = −∂_τ Φ at t < 0, for φ(t, r) = Φ(τ, x). -/
theorem xi_eq_neg_dtau {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r = -Φτ := by
  have h1 : HasDerivAt (fun t' => (tauOf t', xOf t' r)) (-t⁻¹, r / t ^ 2) t :=
    (hasDerivAt_tauOf ht).prodMk (hasDerivAt_xOf_t ht r)
  have h2 : HasDerivAt (fun r' => (tauOf t, xOf t r')) (0, -t⁻¹) r :=
    (hasDerivAt_const r (tauOf t)).prodMk (hasDerivAt_xOf_r ht r)
  have e1 := (HasFDerivAt.comp_hasDerivAt (f := fun t' => (tauOf t', xOf t' r)) t hΦ h1).deriv
  have e2 := (HasFDerivAt.comp_hasDerivAt (f := fun r' => (tauOf t, xOf t r')) r hΦ h2).deriv
  have ht0 : t ≠ 0 := ht.ne
  simp only [inTR]
  rw [show (fun t' => Φ (tauOf t') (xOf t' r)) = (fun q : ℝ × ℝ => Φ q.1 q.2) ∘ (fun t' => (tauOf t', xOf t' r)) from rfl,
    show (fun r' => Φ (tauOf t) (xOf t r')) = (fun q : ℝ × ℝ => Φ q.1 q.2) ∘ (fun r' => (tauOf t, xOf t r')) from rfl,
    e1, e2]
  simp
  field_simp
  ring

/-- (−t) ∂_t φ = (∂_τ + x ∂_x) Φ. -/
theorem dt_eq {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) :
    (-t) * deriv (fun t' => inTR Φ t' r) t = Φτ + xOf t r * Φx := by
  have h1 : HasDerivAt (fun t' => (tauOf t', xOf t' r)) (-t⁻¹, r / t ^ 2) t :=
    (hasDerivAt_tauOf ht).prodMk (hasDerivAt_xOf_t ht r)
  have e1 := (HasFDerivAt.comp_hasDerivAt (f := fun t' => (tauOf t', xOf t' r)) t hΦ h1).deriv
  have ht0 : t ≠ 0 := ht.ne
  simp only [inTR]
  rw [show (fun t' => Φ (tauOf t') (xOf t' r)) = (fun q : ℝ × ℝ => Φ q.1 q.2) ∘ (fun t' => (tauOf t', xOf t' r)) from rfl,
    e1]
  simp [xOf]
  field_simp
  ring

/-- The local form of `xi_eq_zero_of_ratio`: φ(t', r') = g(t'/r') for (t', r') near (t, r). -/
theorem xi_eq_zero_of_ratio_near (φ : ℝ → ℝ → ℝ) (g : ℝ → ℝ) (t r : ℝ) (hr : r ≠ 0)
    (hg : DifferentiableAt ℝ g (t / r)) (hφ : ∀ᶠ q in nhds ((t, r) : ℝ × ℝ), φ q.1 q.2 = g (q.1 / q.2)) :
    t * deriv (fun t' => φ t' r) t + r * deriv (fun r' => φ t r') r = 0 := by
  have ht : Filter.Tendsto (fun t' : ℝ => (t', r)) (nhds t) (nhds ((t, r) : ℝ × ℝ)) :=
    (continuous_id.prodMk continuous_const).tendsto t
  have hr' : Filter.Tendsto (fun r' : ℝ => (t, r')) (nhds r) (nhds ((t, r) : ℝ × ℝ)) :=
    (continuous_const.prodMk continuous_id).tendsto r
  have e1 : (fun t' => φ t' r) =ᶠ[nhds t] fun t' => g (t' / r) := ht.eventually hφ
  have e2 : (fun r' => φ t r') =ᶠ[nhds r] fun r' => g (t / r') := hr'.eventually hφ
  rw [e1.deriv_eq, e2.deriv_eq]
  exact xi_ratio g t r hr hg

/-- A field with ∂_τ Φ ≠ 0 at (τ, x) is not a function of t/r near the point (t, r), t < 0, r ≠ 0. -/
theorem not_ratio_near {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) {r : ℝ} (hr : r ≠ 0)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) (hne : Φτ ≠ 0) :
    ¬ ∃ g : ℝ → ℝ, DifferentiableAt ℝ g (t / r) ∧
      ∀ᶠ q in nhds ((t, r) : ℝ × ℝ), inTR Φ q.1 q.2 = g (q.1 / q.2) := by
  rintro ⟨g, hg, hφ⟩
  have h0 := xi_eq_zero_of_ratio_near (inTR Φ) g t r hr hg hφ
  rw [xi_eq_neg_dtau ht r hΦ] at h0
  exact hne (neg_eq_zero.mp h0)

/-! ## The leading order of the branch -/

/-- w = √(β² x² − 1). -/
def wLO (β x : ℝ) : ℝ := Real.sqrt (β ^ 2 * x ^ 2 - 1)

/-- y = √2 β x/w, the leading order of p − m. -/
def yLO (β x : ℝ) : ℝ := Real.sqrt 2 * β * x / wLO β x

/-- c = f w, the leading order of c. -/
def cLO (f β x : ℝ) : ℝ := f * wLO β x

/-- Π = y/(√2 x) (EEG's Π; §1's map y = √2 x Π). -/
def piLO (β x : ℝ) : ℝ := yLO β x / (Real.sqrt 2 * x)

theorem c_mul_pi {f β x : ℝ} (hx : x ≠ 0) (hz : 1 < β ^ 2 * x ^ 2) : cLO f β x * piLO β x = f * β := by
  have hw : wLO β x ≠ 0 := (Real.sqrt_pos.mpr (by linarith)).ne'
  have h2 : Real.sqrt 2 ≠ 0 := by positivity
  unfold cLO piLO yLO
  field_simp

/-- ξψ from the field equation: with (∂_τ + x ∂_x)Ψ = √n c Π, ξψ = −√n c Π + x ∂_xΨ. -/
theorem xi_psi {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ) (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r))
    (n c Pi : ℝ) (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (c * Pi)) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r
      = -(Real.sqrt n * (c * Pi)) + xOf t r * Φx := by
  rw [xi_eq_neg_dtau ht r hΦ]
  linarith

/-- ξψ ≠ 0 once |x ∂_xΨ| < √n |c Π|. -/
theorem xi_psi_ne {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ) (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r))
    (n c Pi : ℝ) (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (c * Pi))
    (h2 : |xOf t r * Φx| < Real.sqrt n * |c * Pi|) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r ≠ 0 := by
  rw [xi_psi ht r hΦ n c Pi h1]
  intro h
  have hn : 0 ≤ Real.sqrt n := Real.sqrt_nonneg n
  have : Real.sqrt n * (c * Pi) = xOf t r * Φx := by linarith
  have h3 : |Real.sqrt n * (c * Pi)| = Real.sqrt n * |c * Pi| := by rw [abs_mul, abs_of_nonneg hn]
  rw [this] at h3
  linarith

/-- At the leading order of §1 (c Π = fβ, x ∂_xΨ = 0): ξψ = −√n f β, nonzero for n, f, β > 0. -/
theorem xi_psi_lo {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) (r : ℝ) (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r))
    {n f β : ℝ} (hn : 0 < n) (hf : 0 < f) (hβ : 0 < β) (hx : xOf t r ≠ 0) (hz : 1 < β ^ 2 * xOf t r ^ 2)
    (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (cLO f β (xOf t r) * piLO β (xOf t r))) (h2 : xOf t r * Φx = 0) :
    t * deriv (fun t' => inTR Φ t' r) t + r * deriv (fun r' => inTR Φ t r') r = -(Real.sqrt n * (f * β)) ∧
      -(Real.sqrt n * (f * β)) ≠ 0 := by
  refine ⟨?_, ?_⟩
  · rw [xi_psi ht r hΦ n _ _ h1, h2, c_mul_pi hx hz]
    ring
  · have := Real.sqrt_pos.mpr hn
    have := mul_pos hf hβ
    have := mul_pos ‹0 < Real.sqrt n› this
    exact neg_ne_zero.mpr this.ne'

/-- On the leading order of the branch, ψ is not a function of t/r near any point (t, r) with t < 0, r ≠ 0 and
β²x² > 1, x = r/(−t): Φ_τ = √n f β ≠ 0. -/
theorem not_ratio_branch {Φ : ℝ → ℝ → ℝ} {Φτ Φx : ℝ} {t : ℝ} (ht : t < 0) {r : ℝ} (hr : r ≠ 0)
    (hΦ : HasTX Φ Φτ Φx (tauOf t) (xOf t r)) {n f β : ℝ} (hn : 0 < n) (hf : 0 < f) (hβ : 0 < β)
    (hz : 1 < β ^ 2 * xOf t r ^ 2)
    (h1 : Φτ + xOf t r * Φx = Real.sqrt n * (cLO f β (xOf t r) * piLO β (xOf t r))) (h2 : xOf t r * Φx = 0) :
    ¬ ∃ g : ℝ → ℝ, DifferentiableAt ℝ g (t / r) ∧
      ∀ᶠ q in nhds ((t, r) : ℝ × ℝ), inTR Φ q.1 q.2 = g (q.1 / q.2) := by
  have hx : xOf t r ≠ 0 := div_ne_zero hr (neg_ne_zero.mpr ht.ne)
  have hτ : Φτ = Real.sqrt n * (f * β) := by
    rw [c_mul_pi hx hz] at h1
    linarith
  refine not_ratio_near ht hr hΦ ?_
  rw [hτ]
  have := Real.sqrt_pos.mpr hn
  have := mul_pos hf hβ
  exact (mul_pos ‹0 < Real.sqrt n› this).ne'

/-! ## Controls -/

/-- Control: ξφ = +∂_τ Φ is false. For Φ(τ, x) = τ at t = −1, r = 1 (τ = 0): ξφ = −1. -/
theorem control_xi_sign : ¬ (-1 : ℝ) * deriv (fun t' => inTR (fun τ _ => τ) t' 1) (-1) +
    1 * deriv (fun r' => inTR (fun τ _ => τ) (-1) r') 1 = 1 := by
  have hΦ : HasTX (fun τ (_ : ℝ) => τ) 1 0 (tauOf (-1)) (xOf (-1) 1) := by
    unfold HasTX
    have := (hasFDerivAt_fst (𝕜 := ℝ) (p := ((tauOf (-1), xOf (-1) 1) : ℝ × ℝ)))
    convert this using 1
    simp
  have := xi_eq_neg_dtau (Φ := fun τ (_ : ℝ) => τ) (t := -1) (by norm_num) 1 hΦ
  rw [this]
  norm_num

/-- Control: the regular branch's lapse c = f √(β²x² + 1) does not give c Π = fβ (β = x = f = 1, w² = 2 against 0). -/
theorem control_regular :
    ¬ ∀ f β x : ℝ, x ≠ 0 → f * Real.sqrt (β ^ 2 * x ^ 2 + 1) * (yLO β x / (Real.sqrt 2 * x)) = f * β := by
  intro h
  have h1 := h 1 2 1 one_ne_zero
  have hw : wLO 2 1 = Real.sqrt 3 := by unfold wLO; norm_num
  have h3 : Real.sqrt 3 ≠ 0 := by positivity
  have h5 : Real.sqrt 5 ≠ 0 := by positivity
  have h2 : Real.sqrt 2 ≠ 0 := by positivity
  unfold yLO at h1
  rw [hw] at h1
  have : Real.sqrt (2 ^ 2 * 1 ^ 2 + 1) = Real.sqrt 5 := by norm_num
  rw [this] at h1
  field_simp at h1
  have e5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have e3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have : Real.sqrt 5 = Real.sqrt 3 := by linarith
  have := congrArg (fun a => a ^ 2) this
  simp only [e5, e3] at this
  norm_num at this

end

end DSS.RobertsXi
