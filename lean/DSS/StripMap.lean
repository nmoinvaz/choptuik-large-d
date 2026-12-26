import Mathlib.Analysis.SpecialFunctions.Complex.Arg
import Mathlib.Analysis.SpecialFunctions.Complex.LogDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
import Mathlib.Analysis.Complex.OpenMapping
import Mathlib.Analysis.Complex.Convex
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Topology.Sequences
import Mathlib.Analysis.SpecialFunctions.Pow.Real

/-!
# Step 0 of Theorem A: the map ω(ζ) is one to one onto the slit strip (#1329, leanstrip)

notes/NO_ECHO_LARGE_D.md, step 0.  With `n, κ > 0`, `M = n/2`, `L = nκ/2` (so `Mκ = L`) and `N = M + L = n(1+κ)/2`

`ω(ζ) = N ln((ζ + κ)/(1 + κ)) − M ln ζ`  on the open upper half plane `ℍ`.

No argument principle is used.  With `α = arg(ζ + κ) < β = arg ζ` the pair `(α, β)` runs over the triangle
`0 < α < β < π`, `|ζ| = κ sin α / sin(β − α)`, `|ζ + κ| = κ sin β / sin(β − α)`, `Im ω = Nα − Mβ` is linear.  On a level
`Im ω = c` put `β` as parameter: `Re ω = U_c(β)` is explicit, and `U_c'(β) < 0` by `cot_key`
(`N² cot(a + b) − M² cot a − L² cot b < 0`, which is `−((M p − L q)² + N²)/(p + q)` in `p = cot a, q = cot b`).
So `U_c` is strictly decreasing on `b₀ < β < π`, `b₀ = max(−c/M, c/L)`, which gives injectivity, and its limits
(`−∞` at `π`; `+∞` at `b₀` if `b₀ > 0`, and `0` at `b₀ = 0`) give the image: the strip `−Mπ < Im ω < Lπ` without the half
line `ω ≥ 0`.  The inverse is holomorphic by `HasDerivAt.of_local_left_inverse` and the open mapping theorem.

Nothing here is a hypothesis.
-/

set_option autoImplicit false

namespace DSS.Strip

open Real Set Filter Topology

/-- The key inequality: `N² cot(a+b) < M² cot a + L² cot b` for `N = M + L`. -/
theorem cot_key (M L a b : ℝ) (hM : 0 < M) (hL : 0 < L) (ha : 0 < a) (hb : 0 < b) (hab : a + b < π) :
    (M + L) ^ 2 * (cos (a + b) / sin (a + b)) - M ^ 2 * (cos a / sin a) - L ^ 2 * (cos b / sin b) < 0 := by
  have hsa : 0 < sin a := sin_pos_of_pos_of_lt_pi ha (by linarith)
  have hsb : 0 < sin b := sin_pos_of_pos_of_lt_pi hb (by linarith)
  have hsab : 0 < sin (a + b) := sin_pos_of_pos_of_lt_pi (by linarith) hab
  rw [sin_add] at hsab ⊢
  rw [cos_add]
  obtain ⟨t, ht⟩ : ∃ t, t = sin a * cos b + cos a * sin b := ⟨_, rfl⟩
  rw [← ht] at hsab ⊢
  have key : (M + L) ^ 2 * ((cos a * cos b - sin a * sin b) / t) - M ^ 2 * (cos a / sin a)
      - L ^ 2 * (cos b / sin b)
      = ((M + L) ^ 2 * (cos a * cos b - sin a * sin b) * (sin a * sin b) - M ^ 2 * cos a * sin b * t
        - L ^ 2 * cos b * sin a * t) / (sin a * sin b * t) := by
    field_simp
  rw [key]
  have hpos : 0 < sin a * sin b * t := by positivity
  have hnum : (M + L) ^ 2 * (cos a * cos b - sin a * sin b) * (sin a * sin b) - M ^ 2 * cos a * sin b * t
        - L ^ 2 * cos b * sin a * t
      = -((M * cos a * sin b - L * cos b * sin a) ^ 2 + (M + L) ^ 2 * (sin a * sin b) ^ 2) := by
    rw [ht]; ring
  rw [hnum]
  have : 0 < (M + L) ^ 2 * (sin a * sin b) ^ 2 := by positivity
  exact div_neg_of_neg_of_pos (by nlinarith [sq_nonneg (M * cos a * sin b - L * cos b * sin a)]) hpos


/-- `ω` with `M = n/2`, `L = nκ/2` (so `κ = L/M`, `N = M + L`), arguments in `[0, π]` on the closed upper half plane. -/
noncomputable def omegaML (M L : ℝ) (ζ : ℂ) : ℂ :=
  ((M + L : ℝ) : ℂ) * (Complex.log (ζ + ((L / M : ℝ) : ℂ)) - ((Real.log (1 + L / M) : ℝ) : ℂ))
    - (M : ℂ) * Complex.log ζ

/-- `Re ω` on the level `Im ω = c` as a function of `β = arg ζ`. -/
noncomputable def Ufun (M L c β : ℝ) : ℝ :=
  (M + L) * Real.log (sin β) - M * Real.log (sin ((c + M * β) / (M + L)))
    - L * Real.log (sin ((L * β - c) / (M + L))) + (L * Real.log (L / M) - (M + L) * Real.log (1 + L / M))

/-- The triangle: `α = arg(ζ + κ) < β = arg ζ`, and the law of sines for the triangle `−κ, 0, ζ`. -/
theorem geom (κ : ℝ) (hκ : 0 < κ) (ζ : ℂ) (hζ : 0 < ζ.im) :
    0 < Complex.arg (ζ + κ) ∧ Complex.arg (ζ + κ) < Complex.arg ζ ∧ Complex.arg ζ < π ∧
    ‖ζ‖ * sin (Complex.arg ζ - Complex.arg (ζ + κ)) = κ * sin (Complex.arg (ζ + κ)) ∧
    ‖ζ + κ‖ * sin (Complex.arg ζ - Complex.arg (ζ + κ)) = κ * sin (Complex.arg ζ) := by
  have hz : ζ ≠ 0 := fun h => by simp [h] at hζ
  have himk : (ζ + (κ : ℂ)).im = ζ.im := by simp
  have hrek : (ζ + (κ : ℂ)).re = ζ.re + κ := by simp
  have hk : ζ + (κ : ℂ) ≠ 0 := fun h => by
    have := congrArg Complex.im h
    rw [himk] at this
    simp at this
    linarith
  have hn1 : 0 < ‖ζ‖ := norm_pos_iff.2 hz
  have hn2 : 0 < ‖ζ + (κ : ℂ)‖ := norm_pos_iff.2 hk
  have e1 := Complex.norm_mul_cos_arg ζ
  have e2 := Complex.norm_mul_sin_arg ζ
  have e3 := Complex.norm_mul_cos_arg (ζ + (κ : ℂ))
  have e4 := Complex.norm_mul_sin_arg (ζ + (κ : ℂ))
  rw [hrek] at e3
  rw [himk] at e4
  set α := Complex.arg (ζ + (κ : ℂ)) with hα
  set β := Complex.arg ζ with hβ
  have hsb : 0 < sin β := by
    rw [hβ, Complex.sin_arg]; exact div_pos hζ hn1
  have hsa : 0 < sin α := by
    rw [hα, Complex.sin_arg, himk]; exact div_pos hζ hn2
  have hα0 : 0 ≤ α := Complex.arg_nonneg_iff.2 (by rw [himk]; exact hζ.le)
  have hβ0 : 0 ≤ β := Complex.arg_nonneg_iff.2 hζ.le
  have hαpi : α ≤ π := Complex.arg_le_pi _
  have hβpi : β ≤ π := Complex.arg_le_pi _
  have hα1 : 0 < α := by
    rcases hα0.lt_or_eq with h | h
    · exact h
    · rw [← h] at hsa; simp at hsa
  have hβ1 : β < π := by
    rcases hβpi.lt_or_eq with h | h
    · exact h
    · rw [h] at hsb; simp at hsb
  have hE1 : ‖ζ‖ * sin (β - α) = κ * sin α := by
    rw [sin_sub]
    linear_combination (cos α) * e2 - (sin α) * e1 - (cos α) * e4 + (sin α) * e3
  have hE2 : ‖ζ + (κ : ℂ)‖ * sin (β - α) = κ * sin β := by
    rw [sin_sub]
    linear_combination (sin β) * e3 - (cos β) * e4 - (sin β) * e1 + (cos β) * e2
  have hsbα : 0 < sin (β - α) := by
    have h : 0 < ‖ζ‖ * sin (β - α) := by rw [hE1]; positivity
    exact pos_of_mul_pos_right h hn1.le
  have hαβ : α < β := by
    by_contra hcon
    have : sin (β - α) ≤ 0 := sin_nonpos_of_nonpos_of_neg_pi_le (by linarith) (by linarith)
    linarith
  exact ⟨hα1, hαβ, hβ1, hE1, hE2⟩


theorem omegaML_im (M L : ℝ) (ζ : ℂ) :
    (omegaML M L ζ).im = (M + L) * Complex.arg (ζ + ((L / M : ℝ) : ℂ)) - M * Complex.arg ζ := by
  simp [omegaML, Complex.log_im]

theorem omegaML_re (M L : ℝ) (hM : 0 < M) (hL : 0 < L) (ζ : ℂ) (hζ : 0 < ζ.im) :
    (omegaML M L ζ).re = Ufun M L ((M + L) * Complex.arg (ζ + ((L / M : ℝ) : ℂ)) - M * Complex.arg ζ)
      (Complex.arg ζ) := by
  have hκ : 0 < L / M := div_pos hL hM
  obtain ⟨hα, hαβ, hβ, hE1, hE2⟩ := geom (L / M) hκ ζ hζ
  set α := Complex.arg (ζ + ((L / M : ℝ) : ℂ)) with hαdef
  set β := Complex.arg ζ with hβdef
  have hsa : 0 < sin α := sin_pos_of_pos_of_lt_pi hα (by linarith)
  have hsb : 0 < sin β := sin_pos_of_pos_of_lt_pi (by linarith) hβ
  have hsd : 0 < sin (β - α) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hz : ζ ≠ 0 := fun h => by simp [h] at hζ
  have hk : ζ + ((L / M : ℝ) : ℂ) ≠ 0 := fun h => by
    have := congrArg Complex.im h
    simp at this
    linarith
  have hn1 : ‖ζ‖ = (L / M) * sin α / sin (β - α) := by
    rw [eq_div_iff hsd.ne']; exact hE1
  have hn2 : ‖ζ + ((L / M : ℝ) : ℂ)‖ = (L / M) * sin β / sin (β - α) := by
    rw [eq_div_iff hsd.ne']; exact hE2
  have l1 : Real.log ‖ζ‖ = Real.log (L / M) + Real.log (sin α) - Real.log (sin (β - α)) := by
    rw [hn1, Real.log_div (by positivity) hsd.ne', Real.log_mul hκ.ne' hsa.ne']
  have l2 : Real.log ‖ζ + ((L / M : ℝ) : ℂ)‖ =
      Real.log (L / M) + Real.log (sin β) - Real.log (sin (β - α)) := by
    rw [hn2, Real.log_div (by positivity) hsd.ne', Real.log_mul hκ.ne' hsb.ne']
  have e1 : (M + L) * α - M * β + M * β = (M + L) * α := by ring
  have hMpos : 0 < M + L := by linarith
  have a1 : ((M + L) * α - M * β + M * β) / (M + L) = α := by field_simp; ring
  have b1 : (L * β - ((M + L) * α - M * β)) / (M + L) = β - α := by field_simp; ring
  simp only [omegaML, Ufun, a1, b1, Complex.sub_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
    zero_mul, sub_zero, Complex.log_re]
  rw [l1, l2]
  ring


theorem Ic_pos (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) {x : ℝ}
    (hx : x ∈ Ioo (max (-c / M) (c / L)) π) :
    0 < (c + M * x) / (M + L) ∧ 0 < (L * x - c) / (M + L) := by
  have hN : 0 < M + L := by linarith
  have h1 : -c / M < x := lt_of_le_of_lt (le_max_left _ _) hx.1
  have h2 : c / L < x := lt_of_le_of_lt (le_max_right _ _) hx.1
  rw [div_lt_iff₀ hM] at h1
  rw [div_lt_iff₀ hL] at h2
  exact ⟨div_pos (by linarith) hN, div_pos (by linarith) hN⟩

theorem Ufun_deriv (M L c β : ℝ) (hM : 0 < M) (hL : 0 < L)
    (ha : 0 < (c + M * β) / (M + L)) (hb : 0 < (L * β - c) / (M + L)) (hβ : β < π) :
    ∃ d : ℝ, HasDerivAt (Ufun M L c) d β ∧ d < 0 := by
  have hN : 0 < M + L := by linarith
  have hab : (c + M * β) / (M + L) + (L * β - c) / (M + L) = β := by field_simp; ring
  have hsb : 0 < sin β := sin_pos_of_pos_of_lt_pi (by linarith) hβ
  have hsa : 0 < sin ((c + M * β) / (M + L)) := sin_pos_of_pos_of_lt_pi ha (by linarith)
  have hsc : 0 < sin ((L * β - c) / (M + L)) := sin_pos_of_pos_of_lt_pi hb (by linarith)
  have hA : HasDerivAt (fun x : ℝ => (c + M * x) / (M + L)) (M / (M + L)) β := by
    have := (((hasDerivAt_id β).const_mul M).const_add c).div_const (M + L)
    simpa using this
  have hB : HasDerivAt (fun x : ℝ => (L * x - c) / (M + L)) (L / (M + L)) β := by
    have := (((hasDerivAt_id β).const_mul L).sub_const c).div_const (M + L)
    simpa using this
  have d1 := ((hasDerivAt_sin β).log hsb.ne')
  have d2 := (hA.sin).log hsa.ne'
  have d3 := (hB.sin).log hsc.ne'
  have hU := (((d1.const_mul (M + L)).sub (d2.const_mul M)).sub (d3.const_mul L)).add_const
    (L * Real.log (L / M) - (M + L) * Real.log (1 + L / M))
  refine ⟨_, hU, ?_⟩
  have key := cot_key M L _ _ hM hL ha hb (by rw [hab]; exact hβ)
  rw [hab] at key
  set a := (c + M * β) / (M + L)
  set b := (L * β - c) / (M + L)
  have e : (M + L) * (cos β / sin β) - M * (cos a * (M / (M + L)) / sin a)
      - L * (cos b * (L / (M + L)) / sin b)
      = (M + L)⁻¹ * ((M + L) ^ 2 * (cos β / sin β) - M ^ 2 * (cos a / sin a) - L ^ 2 * (cos b / sin b)) := by
    field_simp
  rw [e]
  exact mul_neg_of_pos_of_neg (inv_pos.2 hN) key

theorem Ufun_strictAnti (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) :
    StrictAntiOn (Ufun M L c) (Ioo (max (-c / M) (c / L)) π) := by
  apply strictAntiOn_of_deriv_neg (convex_Ioo _ _)
  · intro x hx
    obtain ⟨ha, hb⟩ := Ic_pos M L c hM hL hx
    obtain ⟨d, hd, _⟩ := Ufun_deriv M L c x hM hL ha hb hx.2
    exact hd.continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioo] at hx
    obtain ⟨ha, hb⟩ := Ic_pos M L c hM hL hx
    obtain ⟨d, hd, hneg⟩ := Ufun_deriv M L c x hM hL ha hb hx.2
    rw [hd.deriv]
    exact hneg

/-- `ω` is one to one on the upper half plane. -/
theorem omegaML_injOn (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    InjOn (omegaML M L) {ζ : ℂ | 0 < ζ.im} := by
  intro z1 h1 z2 h2 h
  have hκ : 0 < L / M := div_pos hL hM
  have hN : 0 < M + L := by linarith
  obtain ⟨hα1, hαβ1, hβ1, hE11, hE12⟩ := geom (L / M) hκ z1 h1
  obtain ⟨hα2, hαβ2, hβ2, hE21, hE22⟩ := geom (L / M) hκ z2 h2
  set α1 := Complex.arg (z1 + ((L / M : ℝ) : ℂ))
  set α2 := Complex.arg (z2 + ((L / M : ℝ) : ℂ))
  set β1 := Complex.arg z1
  set β2 := Complex.arg z2
  have him := congrArg Complex.im h
  rw [omegaML_im, omegaML_im] at him
  have hre := congrArg Complex.re h
  rw [omegaML_re M L hM hL z1 h1, omegaML_re M L hM hL z2 h2] at hre
  set c := (M + L) * α1 - M * β1 with hc
  have hc2 : (M + L) * α2 - M * β2 = c := by rw [hc]; linarith
  rw [hc2] at hre
  have hmem : ∀ β α : ℝ, 0 < α → α < β → β < π → c = (M + L) * α - M * β →
      β ∈ Ioo (max (-c / M) (c / L)) π := by
    intro β α h0 h1 h2 hcα
    refine ⟨max_lt ?_ ?_, h2⟩
    · rw [div_lt_iff₀ hM]; rw [hcα]; nlinarith
    · rw [div_lt_iff₀ hL]; rw [hcα]; nlinarith
  have hb : β1 = β2 := (Ufun_strictAnti M L c hM hL).injOn (hmem β1 α1 hα1 hαβ1 hβ1 hc)
    (hmem β2 α2 hα2 hαβ2 hβ2 hc2.symm) hre
  have ha : α1 = α2 := by
    have : (M + L) * α1 = (M + L) * α2 := by rw [hb] at hc; linarith
    exact mul_left_cancel₀ hN.ne' this
  have hsd : 0 < sin (β1 - α1) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  have hn : ‖z1‖ = ‖z2‖ := by
    have e1 : ‖z1‖ * sin (β1 - α1) = (L / M) * sin α1 := hE11
    have e2 : ‖z2‖ * sin (β2 - α2) = (L / M) * sin α2 := hE21
    rw [hb, ha] at e1
    rw [hb, ha] at hsd
    have := e1.trans e2.symm
    exact mul_right_cancel₀ hsd.ne' this
  rw [← Complex.norm_mul_exp_arg_mul_I z1, ← Complex.norm_mul_exp_arg_mul_I z2, hn]
  show _ * Complex.exp (↑β1 * Complex.I) = _ * Complex.exp (↑β2 * Complex.I)
  rw [hb]


theorem Ufun_tendsto_pi (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : -(M * π) < c) (hc2 : c < L * π) :
    Tendsto (Ufun M L c) (𝓝[<] π) atBot := by
  have hN : 0 < M + L := by linarith
  have hsin : Tendsto sin (𝓝[<] π) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have := (Real.continuous_sin.tendsto π).mono_left (nhdsWithin_le_nhds (s := Iio π))
      simpa using this
    · filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < π from pi_pos)] with x hx
      exact sin_pos_of_pos_of_lt_pi hx.1 hx.2
  have h1 : Tendsto (fun x => (M + L) * Real.log (sin x)) (𝓝[<] π) atBot :=
    (Real.tendsto_log_nhdsGT_zero.comp hsin).const_mul_atBot hN
  have hsa : 0 < sin ((c + M * π) / (M + L)) :=
    sin_pos_of_pos_of_lt_pi (div_pos (by linarith) hN) (by rw [div_lt_iff₀ hN]; nlinarith [pi_pos])
  have hsb : 0 < sin ((L * π - c) / (M + L)) :=
    sin_pos_of_pos_of_lt_pi (div_pos (by linarith) hN) (by rw [div_lt_iff₀ hN]; nlinarith [pi_pos])
  have c1 : ContinuousAt (fun x : ℝ => Real.log (sin ((c + M * x) / (M + L)))) π :=
    ContinuousAt.log (by fun_prop) hsa.ne'
  have c2 : ContinuousAt (fun x : ℝ => Real.log (sin ((L * x - c) / (M + L)))) π :=
    ContinuousAt.log (by fun_prop) hsb.ne'
  have hrest : ContinuousAt (fun x : ℝ => -(M * Real.log (sin ((c + M * x) / (M + L))))
      - L * Real.log (sin ((L * x - c) / (M + L)))
      + (L * Real.log (L / M) - (M + L) * Real.log (1 + L / M))) π :=
    ((c1.const_mul M).neg.sub (c2.const_mul L)).add_const _
  have h2 := h1.atBot_add (hrest.tendsto.mono_left (nhdsWithin_le_nhds (s := Iio π)))
  refine h2.congr (fun x => ?_)
  simp only [Ufun]
  ring

theorem Ufun_tendsto_left (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : -(M * π) < c) (hc2 : c < 0) :
    Tendsto (Ufun M L c) (𝓝[>] (-c / M)) atTop := by
  have hN : 0 < M + L := by linarith
  set b0 := -c / M with hb0
  have hb0pos : 0 < b0 := div_pos (by linarith) hM
  have hb0pi : b0 < π := by rw [hb0, div_lt_iff₀ hM]; nlinarith
  have ha0 : (c + M * b0) / (M + L) = 0 := by rw [hb0]; field_simp; ring
  have hbb : (L * b0 - c) / (M + L) = b0 := by rw [hb0]; field_simp; ring
  have hsb : 0 < sin b0 := sin_pos_of_pos_of_lt_pi hb0pos hb0pi
  have hsc : 0 < sin ((L * b0 - c) / (M + L)) := by rw [hbb]; exact hsb
  have hcont : ∀ x : ℝ, (c + M * x) / (M + L) = M * (x - b0) / (M + L) := by
    intro x; rw [hb0]; field_simp; ring
  have hsin : Tendsto (fun x : ℝ => sin ((c + M * x) / (M + L))) (𝓝[>] b0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have h : ContinuousAt (fun x : ℝ => sin ((c + M * x) / (M + L))) b0 := by fun_prop
      have := h.tendsto
      rw [ha0, sin_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [Ioo_mem_nhdsGT hb0pi] with x hx
      have h1 : 0 < (c + M * x) / (M + L) := by
        rw [hcont]; exact div_pos (mul_pos hM (by linarith [hx.1])) hN
      have h2 : (c + M * x) / (M + L) < π := by
        rw [div_lt_iff₀ hN]; nlinarith [hx.1, hx.2, pi_pos]
      exact sin_pos_of_pos_of_lt_pi h1 h2
  have h1 : Tendsto (fun x : ℝ => -M * Real.log (sin ((c + M * x) / (M + L)))) (𝓝[>] b0) atTop :=
    (Real.tendsto_log_nhdsGT_zero.comp hsin).const_mul_atBot_of_neg (by linarith)
  have c1 : ContinuousAt (fun x : ℝ => Real.log (sin x)) b0 := ContinuousAt.log (by fun_prop) hsb.ne'
  have c2 : ContinuousAt (fun x : ℝ => Real.log (sin ((L * x - c) / (M + L)))) b0 :=
    ContinuousAt.log (by fun_prop) hsc.ne'
  have hrest : ContinuousAt (fun x : ℝ => (M + L) * Real.log (sin x)
      - L * Real.log (sin ((L * x - c) / (M + L)))
      + (L * Real.log (L / M) - (M + L) * Real.log (1 + L / M))) b0 :=
    ((c1.const_mul (M + L)).sub (c2.const_mul L)).add_const _
  have h2 := h1.atTop_add (hrest.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi b0)))
  refine h2.congr (fun x => ?_)
  simp only [Ufun]
  ring

theorem Ufun_tendsto_right (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : 0 < c) (hc2 : c < L * π) :
    Tendsto (Ufun M L c) (𝓝[>] (c / L)) atTop := by
  have hN : 0 < M + L := by linarith
  set b0 := c / L with hb0
  have hb0pos : 0 < b0 := div_pos hc1 hL
  have hb0pi : b0 < π := by rw [hb0, div_lt_iff₀ hL]; nlinarith
  have hb00 : (L * b0 - c) / (M + L) = 0 := by rw [hb0]; field_simp; ring
  have haa : (c + M * b0) / (M + L) = b0 := by rw [hb0]; field_simp; ring
  have hsb : 0 < sin b0 := sin_pos_of_pos_of_lt_pi hb0pos hb0pi
  have hsc : 0 < sin ((c + M * b0) / (M + L)) := by rw [haa]; exact hsb
  have hcont : ∀ x : ℝ, (L * x - c) / (M + L) = L * (x - b0) / (M + L) := by
    intro x; rw [hb0]; field_simp
  have hsin : Tendsto (fun x : ℝ => sin ((L * x - c) / (M + L))) (𝓝[>] b0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have h : ContinuousAt (fun x : ℝ => sin ((L * x - c) / (M + L))) b0 := by fun_prop
      have := h.tendsto
      rw [hb00, sin_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [Ioo_mem_nhdsGT hb0pi] with x hx
      have h1 : 0 < (L * x - c) / (M + L) := by
        rw [hcont]; exact div_pos (mul_pos hL (by linarith [hx.1])) hN
      have h2 : (L * x - c) / (M + L) < π := by
        rw [div_lt_iff₀ hN]; nlinarith [hx.1, hx.2, pi_pos]
      exact sin_pos_of_pos_of_lt_pi h1 h2
  have h1 : Tendsto (fun x : ℝ => -L * Real.log (sin ((L * x - c) / (M + L)))) (𝓝[>] b0) atTop :=
    (Real.tendsto_log_nhdsGT_zero.comp hsin).const_mul_atBot_of_neg (by linarith)
  have c1 : ContinuousAt (fun x : ℝ => Real.log (sin x)) b0 := ContinuousAt.log (by fun_prop) hsb.ne'
  have c2 : ContinuousAt (fun x : ℝ => Real.log (sin ((c + M * x) / (M + L)))) b0 :=
    ContinuousAt.log (by fun_prop) hsc.ne'
  have hrest : ContinuousAt (fun x : ℝ => (M + L) * Real.log (sin x)
      - M * Real.log (sin ((c + M * x) / (M + L)))
      + (L * Real.log (L / M) - (M + L) * Real.log (1 + L / M))) b0 :=
    ((c1.const_mul (M + L)).sub (c2.const_mul M)).add_const _
  have h2 := h1.atTop_add (hrest.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi b0)))
  refine h2.congr (fun x => ?_)
  simp only [Ufun]
  ring


theorem Ufun_tendsto_zero (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    Tendsto (Ufun M L 0) (𝓝[>] 0) (𝓝 0) := by
  have hN : 0 < M + L := by linarith
  set g : ℝ → ℝ → ℝ := fun k x => Real.log (Real.sinc (k * x)) with hg
  have hgc : ∀ k : ℝ, ContinuousAt (g k) 0 := by
    intro k
    refine ContinuousAt.log ?_ ?_
    · exact (Real.continuous_sinc.comp (continuous_const.mul continuous_id)).continuousAt
    · simp [Real.sinc_zero]
  set G : ℝ → ℝ := fun x => (M + L) * g 1 x - M * g (M / (M + L)) x - L * g (L / (M + L)) x with hG
  have hGc : ContinuousAt G 0 :=
    (((hgc 1).const_mul (M + L)).sub ((hgc _).const_mul M)).sub ((hgc _).const_mul L)
  have hG0 : G 0 = 0 := by simp [hG, hg, Real.sinc_zero]
  have hev : G =ᶠ[𝓝[>] 0] Ufun M L 0 := by
    filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < π from pi_pos)] with x hx
    have hx0 : 0 < x := hx.1
    have hsx : 0 < sin x := sin_pos_of_pos_of_lt_pi hx.1 hx.2
    have ha : 0 < M / (M + L) * x := by positivity
    have hb : 0 < L / (M + L) * x := by positivity
    have hlt1 : M / (M + L) * x < π := by
      have : M / (M + L) < 1 := by rw [div_lt_one hN]; linarith
      nlinarith [hx.2, pi_pos]
    have hlt2 : L / (M + L) * x < π := by
      have : L / (M + L) < 1 := by rw [div_lt_one hN]; linarith
      nlinarith [hx.2, pi_pos]
    have hsa : 0 < sin (M / (M + L) * x) := sin_pos_of_pos_of_lt_pi ha hlt1
    have hsb : 0 < sin (L / (M + L) * x) := sin_pos_of_pos_of_lt_pi hb hlt2
    have key : ∀ y : ℝ, 0 < y → 0 < sin y → Real.log (sin y) = Real.log y + Real.log (Real.sinc y) := by
      intro y hy hsy
      have : sin y = y * Real.sinc y := by
        rw [Real.sinc_of_ne_zero hy.ne']; field_simp
      have hsc : 0 < Real.sinc y := by
        rw [Real.sinc_of_ne_zero hy.ne']; exact div_pos hsy hy
      calc Real.log (sin y) = Real.log (y * Real.sinc y) := by rw [← this]
        _ = Real.log y + Real.log (Real.sinc y) := Real.log_mul hy.ne' hsc.ne'
    have e1 : (0 + M * x) / (M + L) = M / (M + L) * x := by ring
    have e2 : (L * x - 0) / (M + L) = L / (M + L) * x := by ring
    simp only [Ufun, hG, hg, e1, e2, one_mul]
    rw [key x hx0 hsx, key _ ha hsa, key _ hb hsb]
    have hl1 : Real.log (M / (M + L) * x) = Real.log M - Real.log (M + L) + Real.log x := by
      rw [Real.log_mul (by positivity) hx0.ne', Real.log_div hM.ne' hN.ne']
    have hl2 : Real.log (L / (M + L) * x) = Real.log L - Real.log (M + L) + Real.log x := by
      rw [Real.log_mul (by positivity) hx0.ne', Real.log_div hL.ne' hN.ne']
    have hl3 : Real.log (1 + L / M) = Real.log (M + L) - Real.log M := by
      have : 1 + L / M = (M + L) / M := by field_simp
      rw [this, Real.log_div hN.ne' hM.ne']
    have hl4 : Real.log (L / M) = Real.log L - Real.log M := Real.log_div hL.ne' hM.ne'
    rw [hl1, hl2, hl3, hl4]
    ring
  have h := hGc.tendsto
  rw [hG0] at h
  exact (h.mono_left nhdsWithin_le_nhds).congr' hev

theorem Ufun_continuousOn (M L c : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ContinuousOn (Ufun M L c) (Ioo (max (-c / M) (c / L)) π) := by
  intro x hx
  obtain ⟨ha, hb⟩ := Ic_pos M L c hM hL hx
  obtain ⟨d, hd, _⟩ := Ufun_deriv M L c x hM hL ha hb hx.2
  exact hd.continuousAt.continuousWithinAt

theorem Ufun_zero_neg (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {β : ℝ} (hβ : β ∈ Ioo 0 π) :
    Ufun M L 0 β < 0 := by
  have hI : Ioo (max (-0 / M) (0 / L)) π = Ioo 0 π := by simp
  have hanti := Ufun_strictAnti M L 0 hM hL
  rw [hI] at hanti
  have hh : β / 2 ∈ Ioo 0 π := ⟨by linarith [hβ.1], by linarith [hβ.2, hβ.1]⟩
  have h1 : Ufun M L 0 β < Ufun M L 0 (β / 2) := hanti hh hβ (by linarith [hβ.1])
  have h2 : Ufun M L 0 (β / 2) ≤ 0 := by
    refine ge_of_tendsto (Ufun_tendsto_zero M L hM hL) ?_
    filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < β / 2 by linarith [hβ.1])] with x hx
    exact (hanti ⟨hx.1, by linarith [hx.2, hβ.2, hβ.1]⟩ hh hx.2).le
  linarith

theorem Ufun_range (M L c x : ℝ) (hM : 0 < M) (hL : 0 < L) (hc1 : -(M * π) < c) (hc2 : c < L * π)
    (hx : c ≠ 0 ∨ x < 0) : ∃ β ∈ Ioo (max (-c / M) (c / L)) π, Ufun M L c β = x := by
  have hb0pi : max (-c / M) (c / L) < π := by
    refine max_lt ?_ ?_
    · rw [div_lt_iff₀ hM]; nlinarith
    · rw [div_lt_iff₀ hL]; nlinarith
  set b0 := max (-c / M) (c / L) with hb0
  have hanti := Ufun_strictAnti M L c hM hL
  have hcont := Ufun_continuousOn M L c hM hL
  have h1 : ∃ β1 ∈ Ioo b0 π, x < Ufun M L c β1 := by
    have hev : ∀ᶠ β in 𝓝[>] b0, x < Ufun M L c β := by
      rcases lt_trichotomy c 0 with hc | hc | hc
      · have hb : b0 = -c / M := max_eq_left (by
          have : c / L < 0 := div_neg_of_neg_of_pos hc hL
          have : 0 < -c / M := div_pos (by linarith) hM
          linarith)
        rw [hb]
        exact (Ufun_tendsto_left M L c hM hL hc1 hc).eventually (eventually_gt_atTop x)
      · subst hc
        have hb : b0 = 0 := by simp [hb0]
        rw [hb]
        have hxx : x < 0 := by
          rcases hx with h | h
          · exact absurd rfl h
          · exact h
        exact (Ufun_tendsto_zero M L hM hL).eventually (eventually_gt_nhds hxx)
      · have hb : b0 = c / L := max_eq_right (by
          have : -c / M < 0 := div_neg_of_neg_of_pos (by linarith) hM
          have : 0 < c / L := div_pos hc hL
          linarith)
        rw [hb]
        exact (Ufun_tendsto_right M L c hM hL hc hc2).eventually (eventually_gt_atTop x)
    exact ((hev.and (Ioo_mem_nhdsGT hb0pi)).exists).imp fun β hβ => ⟨hβ.2, hβ.1⟩
  have h2 : ∃ β2 ∈ Ioo b0 π, Ufun M L c β2 < x := by
    have hev : ∀ᶠ β in 𝓝[<] π, Ufun M L c β < x :=
      (Ufun_tendsto_pi M L c hM hL hc1 hc2).eventually (eventually_lt_atBot x)
    exact ((hev.and (Ioo_mem_nhdsLT hb0pi)).exists).imp fun β hβ => ⟨hβ.2, hβ.1⟩
  obtain ⟨β1, hβ1, hx1⟩ := h1
  obtain ⟨β2, hβ2, hx2⟩ := h2
  have hlt : β1 ≤ β2 := by
    by_contra hcon
    have := hanti.antitoneOn hβ2 hβ1 (le_of_lt (not_le.1 hcon))
    linarith
  have hsub : Icc β1 β2 ⊆ Ioo b0 π := fun y hy => ⟨lt_of_lt_of_le hβ1.1 hy.1, lt_of_le_of_lt hy.2 hβ2.2⟩
  have hivt := intermediate_value_Icc' hlt (hcont.mono hsub) ⟨hx2.le, hx1.le⟩
  obtain ⟨β, hβ, hβx⟩ := hivt
  exact ⟨β, hsub hβ, hβx⟩

theorem geom_inv (κ : ℝ) (hκ : 0 < κ) (α β : ℝ) (h0 : 0 < α) (h1 : α < β) (h2 : β < π) :
    ∃ ζ : ℂ, 0 < ζ.im ∧ Complex.arg (ζ + κ) = α ∧ Complex.arg ζ = β := by
  have hsa : 0 < sin α := sin_pos_of_pos_of_lt_pi h0 (by linarith)
  have hsb : 0 < sin β := sin_pos_of_pos_of_lt_pi (by linarith) h2
  have hsd : 0 < sin (β - α) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
  set r : ℝ := κ * sin α / sin (β - α) with hr
  set r' : ℝ := κ * sin β / sin (β - α) with hr'
  have hrpos : 0 < r := by positivity
  have hr'pos : 0 < r' := by positivity
  have hζ : ((r : ℂ) * (Complex.cos β + Complex.sin β * Complex.I)) + κ
      = (r' : ℂ) * (Complex.cos α + Complex.sin α * Complex.I) := by
    apply Complex.ext
    · simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
        Complex.cos_ofReal_re, Complex.sin_ofReal_re, Complex.I_re, Complex.I_im,
        Complex.sin_ofReal_im]
      rw [hr, hr']
      field_simp
      rw [sin_sub]
      have : sin β = sin (α + (β - α)) := by ring_nf
      rw [this, sin_add, sin_sub]
      ring
    · simp only [Complex.add_im, Complex.ofReal_re, Complex.ofReal_im,
        Complex.sin_ofReal_re, Complex.mul_im, Complex.I_re, Complex.I_im,
        Complex.cos_ofReal_im, Complex.sin_ofReal_im, Complex.ofReal_im]
      rw [hr, hr']
      field_simp
      ring
  refine ⟨(r : ℂ) * (Complex.cos β + Complex.sin β * Complex.I), ?_, ?_, ?_⟩
  · simp only [Complex.mul_im, Complex.add_im, Complex.add_re, Complex.mul_re, Complex.ofReal_re,
      Complex.ofReal_im, Complex.cos_ofReal_re, Complex.sin_ofReal_re, Complex.I_re, Complex.I_im,
      Complex.cos_ofReal_im, Complex.sin_ofReal_im]
    simp
    positivity
  · rw [hζ]
    exact Complex.arg_mul_cos_add_sin_mul_I hr'pos ⟨by linarith, by linarith⟩
  · exact Complex.arg_mul_cos_add_sin_mul_I hrpos ⟨by linarith, by linarith⟩

/-- The slit strip `−Mπ < Im w < Lπ`, without the half line `w ≥ 0`. -/
def stripSet (M L : ℝ) : Set ℂ :=
  {w : ℂ | -(M * π) < w.im ∧ w.im < L * π} \ {w : ℂ | w.im = 0 ∧ 0 ≤ w.re}

theorem omegaML_image (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    omegaML M L '' {ζ : ℂ | 0 < ζ.im} = stripSet M L := by
  have hN : 0 < M + L := by linarith
  have hκ : 0 < L / M := div_pos hL hM
  ext w
  constructor
  · rintro ⟨ζ, hζ, rfl⟩
    obtain ⟨hα, hαβ, hβ, -, -⟩ := geom (L / M) hκ ζ hζ
    have him := omegaML_im M L ζ
    set α := Complex.arg (ζ + ((L / M : ℝ) : ℂ))
    set β := Complex.arg ζ
    have h1 : 0 < (M + L) * α := mul_pos hN hα
    have h2 : M * β < M * π := mul_lt_mul_of_pos_left hβ hM
    have h3 : (M + L) * α < (M + L) * β := mul_lt_mul_of_pos_left hαβ hN
    have h4 : L * β < L * π := mul_lt_mul_of_pos_left hβ hL
    refine ⟨⟨?_, ?_⟩, ?_⟩
    · rw [him]; linarith
    · rw [him]; linarith
    · rintro ⟨h0, hre0⟩
      rw [him] at h0
      have hre := omegaML_re M L hM hL ζ hζ
      rw [h0] at hre
      have hneg : Ufun M L 0 β < 0 := Ufun_zero_neg M L hM hL ⟨by linarith, hβ⟩
      linarith
  · rintro ⟨⟨h1, h2⟩, h3⟩
    have hx : w.im ≠ 0 ∨ w.re < 0 := by
      by_cases hc : w.im = 0
      · right
        by_contra h
        exact h3 ⟨hc, not_lt.1 h⟩
      · left; exact hc
    obtain ⟨β, hβ, hU⟩ := Ufun_range M L w.im w.re hM hL h1 h2 hx
    obtain ⟨ha, hb⟩ := Ic_pos M L w.im hM hL hβ
    have hab : (w.im + M * β) / (M + L) + (L * β - w.im) / (M + L) = β := by field_simp; ring
    obtain ⟨ζ, hζ, hargα, hargβ⟩ := geom_inv (L / M) hκ ((w.im + M * β) / (M + L)) β ha
      (by linarith) hβ.2
    have hc : (M + L) * ((w.im + M * β) / (M + L)) - M * β = w.im := by field_simp; ring
    refine ⟨ζ, hζ, ?_⟩
    apply Complex.ext
    · rw [omegaML_re M L hM hL ζ hζ, hargα, hargβ, hc]; exact hU
    · rw [omegaML_im, hargα, hargβ, hc]


theorem omegaML_hasDerivAt (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) :
    HasDerivAt (omegaML M L) (L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ)))) ζ := by
  have hκ : 0 < L / M := div_pos hL hM
  have hz : ζ ≠ 0 := fun h => by simp [h] at hζ
  have hk : ζ + ((L / M : ℝ) : ℂ) ≠ 0 := fun h => by
    have := congrArg Complex.im h
    simp at this
    linarith
  have s1 : ζ ∈ Complex.slitPlane := Complex.mem_slitPlane_iff.2 (Or.inr hζ.ne')
  have s2 : ζ + ((L / M : ℝ) : ℂ) ∈ Complex.slitPlane :=
    Complex.mem_slitPlane_iff.2 (Or.inr (by simpa using hζ.ne'))
  have h1 : HasDerivAt (fun z : ℂ => z + ((L / M : ℝ) : ℂ)) 1 ζ := (hasDerivAt_id ζ).add_const _
  have h2 := h1.clog s2
  have h3 := (hasDerivAt_id' ζ).clog s1
  have h4 := (((h2.sub_const ((Real.log (1 + L / M) : ℝ) : ℂ)).const_mul ((M + L : ℝ) : ℂ)).sub
    (h3.const_mul (M : ℂ)))
  have h5 : HasDerivAt (omegaML M L) (((M + L : ℝ) : ℂ) * (1 / (ζ + ((L / M : ℝ) : ℂ)))
      - (M : ℂ) * (1 / ζ)) ζ := h4
  refine h5.congr_deriv ?_
  have hM' : (M : ℂ) ≠ 0 := by exact_mod_cast hM.ne'
  have hLc : (L : ℂ) = ((L / M : ℝ) : ℂ) * M := by
    push_cast; field_simp
  have hMc : (((M + L : ℝ)) : ℂ) = M + L := by push_cast; ring
  rw [hMc]
  generalize ((L / M : ℝ) : ℂ) = κ' at hk hLc ⊢
  rw [hLc]
  field_simp
  ring

theorem omegaML_deriv_ne (M L : ℝ) (hM : 0 < M) (hL : 0 < L) {ζ : ℂ} (hζ : 0 < ζ.im) :
    L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ))) ≠ 0 := by
  have hκ : 0 < L / M := div_pos hL hM
  have hz : ζ ≠ 0 := fun h => by simp [h] at hζ
  have hk : ζ + ((L / M : ℝ) : ℂ) ≠ 0 := fun h => by
    have := congrArg Complex.im h
    simp at this
    linarith
  have h1 : ζ - 1 ≠ 0 := fun h => by
    have := congrArg Complex.im h
    simp at this
    linarith
  have hL' : (L : ℂ) ≠ 0 := by exact_mod_cast hL.ne'
  exact div_ne_zero (mul_ne_zero hL' h1) (mul_ne_zero hz hk)

theorem stripSet_isOpen (M L : ℝ) : IsOpen (stripSet M L) := by
  unfold stripSet
  refine IsOpen.sdiff ?_ ?_
  · exact (isOpen_lt continuous_const Complex.continuous_im).inter
      (isOpen_lt Complex.continuous_im continuous_const)
  · exact (isClosed_eq Complex.continuous_im continuous_const).inter
      (isClosed_le continuous_const Complex.continuous_re)

theorem omegaML_inverse (M L : ℝ) (hM : 0 < M) (hL : 0 < L) :
    ∃ Z : ℂ → ℂ, DifferentiableOn ℂ Z (stripSet M L) ∧
      (∀ w ∈ stripSet M L, 0 < (Z w).im ∧ omegaML M L (Z w) = w) ∧
      (∀ ζ : ℂ, 0 < ζ.im → Z (omegaML M L ζ) = ζ) ∧
      (∀ ζ : ℂ, 0 < ζ.im → HasDerivAt Z (L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ))))⁻¹
        (omegaML M L ζ)) := by
  set H : Set ℂ := {ζ : ℂ | 0 < ζ.im} with hH
  have hHopen : IsOpen H := isOpen_lt continuous_const Complex.continuous_im
  have hinj := omegaML_injOn M L hM hL
  have himg := omegaML_image M L hM hL
  refine ⟨Function.invFunOn (omegaML M L) H, ?_⟩
  set Z := Function.invFunOn (omegaML M L) H with hZ
  have hZleft : ∀ ζ ∈ H, Z (omegaML M L ζ) = ζ := fun ζ hζ => hinj.leftInvOn_invFunOn hζ
  have hZmem : ∀ w ∈ stripSet M L, Z w ∈ H ∧ omegaML M L (Z w) = w := by
    intro w hw
    rw [← himg] at hw
    exact ⟨Function.invFunOn_mem hw, Function.invFunOn_eq hw⟩
  have hdiffH : DifferentiableOn ℂ (omegaML M L) H := fun ζ hζ =>
    (omegaML_hasDerivAt M L hM hL hζ).differentiableAt.differentiableWithinAt
  have hanal : AnalyticOnNhd ℂ (omegaML M L) H := hdiffH.analyticOnNhd hHopen
  have hopen : ∀ s ⊆ H, IsOpen s → IsOpen (omegaML M L '' s) := by
    rcases hanal.is_constant_or_isOpen (convex_halfSpace_im_gt (r := (0 : ℝ))).isPreconnected with
      ⟨w0, hc⟩ | h
    · exfalso
      have e1 : (Complex.I : ℂ) ∈ H := by simp [hH]
      have e2 : (2 * Complex.I : ℂ) ∈ H := by simp [hH]
      have := hinj e1 e2 ((hc _ e1).trans (hc _ e2).symm)
      have h' := congrArg Complex.im this
      simp at h'
    · exact h
  have hcont : ∀ ζ ∈ H, ContinuousAt Z (omegaML M L ζ) := by
    intro ζ hζ V hV
    rw [hZleft ζ hζ] at hV
    rw [Filter.mem_map]
    obtain ⟨ε, hε, hball⟩ := Metric.mem_nhds_iff.1 hV
    have hB : Metric.ball ζ ε ∩ H ⊆ H := inter_subset_right
    have hBo : IsOpen (Metric.ball ζ ε ∩ H) := Metric.isOpen_ball.inter hHopen
    have hO := hopen _ hB hBo
    refine Filter.mem_of_superset (hO.mem_nhds ⟨ζ, ⟨Metric.mem_ball_self hε, hζ⟩, rfl⟩) ?_
    rintro _ ⟨b, hb, rfl⟩
    show Z (omegaML M L b) ∈ V
    rw [hZleft b hb.2]
    exact hball hb.1
  have hder : ∀ ζ ∈ H, HasDerivAt Z (L * (ζ - 1) / (ζ * (ζ + ((L / M : ℝ) : ℂ))))⁻¹
      (omegaML M L ζ) := by
    intro ζ hζ
    have hSopen := stripSet_isOpen M L
    have hmem : omegaML M L ζ ∈ stripSet M L := by rw [← himg]; exact ⟨ζ, hζ, rfl⟩
    refine HasDerivAt.of_local_left_inverse (f := omegaML M L) (hcont ζ hζ) ?_
      (omegaML_deriv_ne M L hM hL hζ) ?_
    · rw [hZleft ζ hζ]; exact omegaML_hasDerivAt M L hM hL hζ
    · filter_upwards [hSopen.mem_nhds hmem] with y hy
      exact (hZmem y hy).2
  refine ⟨?_, fun w hw => ⟨(hZmem w hw).1, (hZmem w hw).2⟩, hZleft, hder⟩
  intro w hw
  have := hw
  rw [← himg] at this
  obtain ⟨ζ, hζ, rfl⟩ := this
  exact (hder ζ hζ).differentiableAt.differentiableWithinAt


/-- The note's `ω(ζ) = N ln((ζ + κ)/(1 + κ)) − (n/2) ln ζ`, `N = n(1 + κ)/2`, with arguments in `[0, π]`. -/
noncomputable def omega (n κ : ℝ) : ℂ → ℂ := omegaML (n / 2) (n * κ / 2)

/-- The slit strip `−nπ/2 < Im ω < Lπ`, `L = nκ/2`, without the half line `ω ≥ 0`. -/
def slitStrip (n κ : ℝ) : Set ℂ := stripSet (n / 2) (n * κ / 2)

theorem kappa_eq (n κ : ℝ) (hn : 0 < n) : (n * κ / 2) / (n / 2) = κ := by
  field_simp

/-- `omega` is the note's formula, with `ln((ζ + κ)/(1 + κ))` and `ln ζ` the principal logarithms. -/
theorem omega_eq_note (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) {ζ : ℂ} (hζ : 0 < ζ.im) :
    omega n κ ζ = ((n * (1 + κ) / 2 : ℝ) : ℂ) * Complex.log ((ζ + κ) / ((1 + κ : ℝ) : ℂ))
      - ((n / 2 : ℝ) : ℂ) * Complex.log ζ := by
  have hk1 : 0 < 1 + κ := by linarith
  have hz : ζ + (κ : ℂ) ≠ 0 := fun h => by
    have := congrArg Complex.im h
    simp at this
    linarith
  have e : (ζ + (κ : ℂ)) / ((1 + κ : ℝ) : ℂ) = ((1 + κ)⁻¹ : ℝ) * (ζ + (κ : ℂ)) := by
    push_cast; ring
  have hlog : Complex.log ((ζ + (κ : ℂ)) / ((1 + κ : ℝ) : ℂ))
      = Complex.log (ζ + (κ : ℂ)) - ((Real.log (1 + κ) : ℝ) : ℂ) := by
    rw [e, Complex.log_ofReal_mul (inv_pos.2 hk1) hz, Real.log_inv]
    push_cast; ring
  unfold omega omegaML
  rw [hlog, kappa_eq n κ hn]
  have : n / 2 + n * κ / 2 = n * (1 + κ) / 2 := by ring
  rw [this]

theorem omega_hasDerivAt (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) {ζ : ℂ} (hζ : 0 < ζ.im) :
    HasDerivAt (omega n κ) (((n * κ / 2 : ℝ) : ℂ) * (ζ - 1) / (ζ * (ζ + κ))) ζ := by
  have h := omegaML_hasDerivAt (n / 2) (n * κ / 2) (by linarith) (by positivity) hζ
  rw [kappa_eq n κ hn] at h
  exact h

theorem omega_injOn (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) :
    InjOn (omega n κ) {ζ : ℂ | 0 < ζ.im} :=
  omegaML_injOn (n / 2) (n * κ / 2) (by linarith) (by positivity)

theorem omega_image (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) :
    omega n κ '' {ζ : ℂ | 0 < ζ.im} = slitStrip n κ :=
  omegaML_image (n / 2) (n * κ / 2) (by linarith) (by positivity)

theorem omega_inverse (n κ : ℝ) (hn : 0 < n) (hκ : 0 < κ) :
    ∃ Z : ℂ → ℂ, DifferentiableOn ℂ Z (slitStrip n κ) ∧
      (∀ w ∈ slitStrip n κ, 0 < (Z w).im ∧ omega n κ (Z w) = w) ∧
      (∀ ζ : ℂ, 0 < ζ.im → Z (omega n κ ζ) = ζ) ∧
      (∀ ζ : ℂ, 0 < ζ.im → HasDerivAt Z (((n * κ / 2 : ℝ) : ℂ) * (ζ - 1) / (ζ * (ζ + κ)))⁻¹
        (omega n κ ζ)) := by
  obtain ⟨Z, h1, h2, h3, h4⟩ := omegaML_inverse (n / 2) (n * κ / 2) (by linarith) (by positivity)
  rw [kappa_eq n κ hn] at h4
  exact ⟨Z, h1, h2, h3, h4⟩

end DSS.Strip
