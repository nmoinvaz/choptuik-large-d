import DSS.DarbouxCoeff
import DSS.Proposition4

/-!
# Step (iii) of Proposition 4: Darboux's theorem for H (#1135, FORMAL.md row 8)

Here 0 < x < 1 with |Φ| < (√3/2)π, so that |τ₀| = |τ₋₁| < π (`Proposition4.norm_tau0_lt_pi_iff`), and
−1 < Re s < 1, so that α = (1 + s)/2 has 0 < Re α < 1. H = `Hg x s` is the function of step (ii), and p is any power
series of H at 0, so that H_m = `p.coeff m`. The file applies `DarbouxCoeff.darboux` to H:

1. Tools. `exists_log_ball`: a holomorphic function with no zero on a disc has a holomorphic logarithm there, with a
   given value at the centre (from a primitive of f′/f). `eventuallyEq_of_exp`: two continuous logarithms of the same
   function that agree at a point agree near it. `eq_on_segment`: holomorphic functions on an open set that agree near
   0 agree on a segment [0, a) inside it (identity theorem on the connected component of 0).
2. The factors on the disc of radius π. `w_factor`: 1 − z + ze^{−2τ} = (τ − τ₀)(τ − τ₋₁) wq(τ), with wq entire
   (`differentiable_wq`) and with no zero on the disc (`wq_ne_zero_ball`, from the simple zeros of `deriv_w_tau`).
   `q_ne_zero`: (1 − e^{−2τ})/τ has no zero on the disc.
3. `exists_E`: H = (1 − τ/τ₀)^{−α}(1 − τ/τ₋₁)^{−α}E near 0, with E holomorphic on the disc of radius π.
4. `consts`: E(τ_ℓ)(1 − τ_ℓ/τ_ℓ′)^{−α} = h_ℓ (`hcl`), for ℓ = 0, −1 with ℓ′ the other, from `h_limit` and the
   equality of H with the product on the segments [0, τ_ℓ) (`branch`, `const_of_ray`).
5. `step_iii`: |H_m − Σ_{ℓ=0,−1} h_ℓ Ring.choose(α + m − 1, m) τ_ℓ^{−m}| ≤ C m^{Re α − 2}|τ₀|^{−m} for m ≥ 1.
   `step_iii_paper`: the paper's form, H_m = Σ_ℓ h_ℓ Γ(m + α)/(Γ(α) m!) τ_ℓ^{−m}(1 + δ_ℓ(m)) with |δ_ℓ(m)| ≤ C/m for
   large m (`choose_eq_Gamma`, `DarbouxCoeff.A_lower`, `hcl_ne_zero`).

Not proved here: the case |Φ| > (√3/2)π, where the nearest singularities are ±iπ, and Binet's expansion of step (iv).
-/

open Complex Filter Topology Set Metric

noncomputable section

namespace DSS.DarbouxH

open DSS.Proposition4

/-- A holomorphic logarithm of a holomorphic function with no zero on a disc, with a given value at the centre. -/
theorem exists_log_ball {f : ℂ → ℂ} {r : ℝ} (hr : 0 < r) (hf : DifferentiableOn ℂ f (ball 0 r))
    (hne : ∀ t ∈ ball (0 : ℂ) r, f t ≠ 0) {c : ℂ} (hc : Complex.exp c = f 0) :
    ∃ L : ℂ → ℂ, DifferentiableOn ℂ L (ball 0 r) ∧ L 0 = c ∧
      ∀ t ∈ ball (0 : ℂ) r, Complex.exp (L t) = f t := by
  have hd : DifferentiableOn ℂ (fun t => deriv f t / f t) (ball 0 r) :=
    (hf.deriv isOpen_ball).div hf hne
  obtain ⟨G, hG0, hG⟩ := hd.isExactOn_ball.with_val_at 0 c
  have hderiv : ∀ t ∈ ball (0 : ℂ) r, HasDerivAt (fun y => f y * Complex.exp (-G y)) 0 t := by
    intro t ht
    have hft : HasDerivAt f (deriv f t) t :=
      (hf.differentiableAt (isOpen_ball.mem_nhds ht)).hasDerivAt
    convert hft.mul (hG t ht).neg.cexp using 1
    field_simp [hne t ht]
    ring
  have hconst : ∀ t ∈ ball (0 : ℂ) r, f t * Complex.exp (-G t) = f 0 * Complex.exp (-G 0) :=
    fun t ht => isOpen_ball.is_const_of_deriv_eq_zero (convex_ball _ _).isPreconnected
      (fun y hy => (hderiv y hy).differentiableAt.differentiableWithinAt)
      (fun y hy => (hderiv y hy).deriv) ht (mem_ball_self hr)
  refine ⟨G, fun t ht => (hG t ht).differentiableAt.differentiableWithinAt, hG0, fun t ht => ?_⟩
  have h1 := hconst t ht
  rw [hG0, ← hc, ← Complex.exp_add, add_neg_cancel, Complex.exp_zero] at h1
  have h2 := congrArg (· * Complex.exp (G t)) h1
  rw [mul_assoc, ← Complex.exp_add, neg_add_cancel, Complex.exp_zero, mul_one, one_mul] at h2
  exact h2.symm

/-- Two functions continuous at z, equal at z, with equal exponentials near z, are equal near z. -/
theorem eventuallyEq_of_exp {f g : ℂ → ℂ} {z : ℂ} (hf : ContinuousAt f z) (hg : ContinuousAt g z)
    (hz : f z = g z) (he : ∀ᶠ t in 𝓝 z, Complex.exp (f t) = Complex.exp (g t)) : f =ᶠ[𝓝 z] g := by
  have hc : Tendsto (fun t => f t - g t) (𝓝 z) (𝓝 (f z - g z)) := (hf.sub hg).tendsto
  rw [hz, sub_self] at hc
  have h2pi : (0 : ℝ) < 2 * Real.pi := by positivity
  have hsmall : ∀ᶠ t in 𝓝 z, ‖f t - g t‖ < 2 * Real.pi := by
    have := hc.norm
    rw [norm_zero] at this
    exact this.eventually (gt_mem_nhds h2pi)
  filter_upwards [he, hsmall] with t ht hs
  obtain ⟨n, hn⟩ := Complex.exp_eq_exp_iff_exists_int.1 ht
  have hd : f t - g t = n * (2 * Real.pi * I) := by rw [hn]; ring
  have hb := (abs_im_le_norm (f t - g t)).trans_lt hs
  have hi : ((n : ℂ) * (2 * Real.pi * I)).im = n * (2 * Real.pi) := by simp
  rw [hd, hi, abs_mul, abs_of_pos h2pi] at hb
  have h3 : |(n : ℝ)| < 1 := by nlinarith
  have h4 : n = 0 := Int.abs_lt_one_iff.1 (by exact_mod_cast h3)
  rw [hn, h4]; simp

/-- 1 − t/a lies in the right half plane, so off the cut, for ‖t‖ < ‖a‖. -/
lemma one_sub_div_mem_slitPlane {t a : ℂ} (h : ‖t‖ < ‖a‖) : 1 - t / a ∈ slitPlane := by
  rw [mem_slitPlane_iff]; left
  have ha : 0 < ‖a‖ := (norm_nonneg t).trans_lt h
  have : (t / a).re < 1 :=
    (re_le_norm _).trans_lt (by rw [norm_div, div_lt_one ha]; exact h)
  rw [Complex.sub_re, Complex.one_re]; linarith

/-- The identity theorem along a segment: f = g near 0 and both holomorphic on an open set W that holds the segment
[0, a) give f = g on the segment. -/
theorem eq_on_segment {f g : ℂ → ℂ} {W : Set ℂ} (hW : IsOpen W) (hf : DifferentiableOn ℂ f W)
    (hg : DifferentiableOn ℂ g W) (hfg : f =ᶠ[𝓝 0] g) {a : ℂ}
    (hseg : ∀ u : ℝ, 0 ≤ u → u < 1 → (u : ℂ) * a ∈ W) :
    ∀ u : ℝ, 0 ≤ u → u < 1 → f ((u : ℂ) * a) = g ((u : ℂ) * a) := by
  have h0 : (0 : ℂ) ∈ W := by simpa using hseg 0 le_rfl zero_lt_one
  set V := connectedComponentIn W 0
  have hVW : V ⊆ W := connectedComponentIn_subset W 0
  have hV : IsOpen V := hW.connectedComponentIn
  have hEq : EqOn f g V :=
    ((hf.mono hVW).analyticOnNhd hV).eqOn_of_preconnected_of_eventuallyEq
      ((hg.mono hVW).analyticOnNhd hV) isPreconnected_connectedComponentIn
      (mem_connectedComponentIn h0) hfg
  have hS : IsPreconnected ((fun u : ℝ => (u : ℂ) * a) '' Ico 0 1) :=
    isPreconnected_Ico.image _ (continuous_ofReal.mul continuous_const).continuousOn
  have hSV := hS.subset_connectedComponentIn (x := 0) ⟨0, ⟨le_rfl, zero_lt_one⟩, by simp⟩
    (by rintro _ ⟨u, hu, rfl⟩; exact hseg u hu.1 hu.2)
  intro u hu0 hu1
  exact hEq (hSV ⟨u, ⟨hu0, hu1⟩, rfl⟩)

/-! ## The factors of H on the disc of radius π -/

lemma tau_ne (x : ℝ) : tau x 0 ≠ tau x (-1) := by
  intro h
  have := congrArg Complex.im h
  rw [tau_im, tau_im] at this
  push_cast at this
  linarith [Real.pi_pos]

/-- w/((t − τ₀)(t − τ₋₁)), continued across τ₀ and τ₋₁. -/
def wq (x : ℝ) : ℂ → ℂ := dslope (dslope (w x) (tau x 0)) (tau x (-1))

lemma w_factor {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (t : ℂ) :
    w x t = (t - tau x 0) * ((t - tau x (-1)) * wq x t) := by
  have hA := sub_smul_dslope (w x) (tau x 0) t
  have hB := sub_smul_dslope (dslope (w x) (tau x 0)) (tau x (-1)) t
  have hC := sub_smul_dslope (w x) (tau x 0) (tau x (-1))
  rw [w_tau h0 h1, w_tau h0 h1, sub_zero, smul_eq_mul] at hC
  have hz : dslope (w x) (tau x 0) (tau x (-1)) = 0 := by
    rcases mul_eq_zero.1 hC with h | h
    · exact absurd (sub_eq_zero.1 h).symm (tau_ne x)
    · exact h
  rw [w_tau h0 h1, sub_zero, smul_eq_mul] at hA
  rw [hz, sub_zero, smul_eq_mul] at hB
  rw [wq, hB, hA]

lemma differentiable_wq (x : ℝ) : Differentiable ℂ (wq x) := by
  have dw : Differentiable ℂ (w x) := fun t => (hasDerivAt_w x t).differentiableAt
  rw [← differentiableOn_univ] at dw ⊢
  exact (differentiableOn_dslope Filter.univ_mem).2 ((differentiableOn_dslope Filter.univ_mem).2 dw)

/-- If f = (t − a)h with h differentiable at a and f′(a) ≠ 0, then h(a) ≠ 0. -/
lemma ne_zero_of_factor {f h : ℂ → ℂ} {a d : ℂ} (hfh : ∀ t, f t = (t - a) * h t)
    (hh : DifferentiableAt ℂ h a) (hd : HasDerivAt f d a) (hd0 : d ≠ 0) : h a ≠ 0 := by
  have h2 : HasDerivAt (fun t => (t - a) * h t) (1 * h a + (a - a) * deriv h a) a :=
    ((hasDerivAt_id' a).sub_const a).mul hh.hasDerivAt
  rw [sub_self, zero_mul, add_zero, one_mul, ← funext hfh] at h2
  rwa [hd.unique h2] at hd0

/-- wq has no zero off the τ_ℓ with ℓ ∉ {0, −1}. -/
lemma wq_ne_zero {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {t : ℂ}
    (ht : ∀ l : ℤ, l ≠ 0 → l ≠ -1 → t ≠ tau x l) : wq x t ≠ 0 := by
  have hd := differentiable_wq x
  by_cases hA : t = tau x 0
  · subst hA
    have := ne_zero_of_factor (f := w x) (h := fun t => (t - tau x (-1)) * wq x t)
      (w_factor h0 h1) (((differentiableAt_id.sub_const _).mul (hd _))) (deriv_w_tau h0 h1 0).1
      (deriv_w_tau h0 h1 0).2
    exact right_ne_zero_of_mul this
  by_cases hB : t = tau x (-1)
  · subst hB
    have := ne_zero_of_factor (f := w x) (h := fun t => (t - tau x 0) * wq x t)
      (fun t => by rw [w_factor h0 h1]; ring) (((differentiableAt_id.sub_const _).mul (hd _)))
      (deriv_w_tau h0 h1 (-1)).1 (deriv_w_tau h0 h1 (-1)).2
    exact right_ne_zero_of_mul this
  intro hz
  have hw : w x t = 0 := by rw [w_factor h0 h1, hz]; ring
  obtain ⟨l, hl⟩ := (w_eq_zero_iff h0 h1 t).1 hw
  by_cases l0 : l = 0
  · exact hA (by rw [hl, l0])
  by_cases l1 : l = -1
  · exact hB (by rw [hl, l1])
  exact ht l l0 l1 hl

lemma wq_ne_zero_ball {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {t : ℂ} (ht : ‖t‖ < Real.pi) : wq x t ≠ 0 :=
  wq_ne_zero h0 h1 fun l hl0 hl1 he => by
    have := norm_tau_ge x hl0 hl1
    rw [← he] at this
    linarith [Real.pi_pos]

/-- q has no zero on the disc of radius π. -/
lemma q_ne_zero {t : ℂ} (ht : ‖t‖ < Real.pi) : q t ≠ 0 := by
  by_cases h0 : t = 0
  · rw [h0, q_zero]; norm_num
  rw [q_of_ne h0, div_ne_zero_iff]
  refine ⟨fun hz => ?_, h0⟩
  obtain ⟨m, hm⟩ := (one_sub_exp_eq_zero_iff t).1 hz
  have hm0 : m ≠ 0 := by rintro rfl; apply h0; rw [hm]; simp
  have h1 : (1 : ℝ) ≤ |(m : ℝ)| := by exact_mod_cast Int.one_le_abs hm0
  rw [hm, norm_I_pi_int] at ht
  nlinarith [Real.pi_pos]

/-- The constant of a ray: if H(uτ_ℓ) = (1 − u)^{−α}G(uτ_ℓ) on the ray with G continuous at τ_ℓ, then
G(τ_ℓ) = h_ℓ. -/
theorem const_of_ray {x : ℝ} (h0 : 0 < x) (h1 : x < 1) {l : ℤ} (hl : l = 0 ∨ l = -1) (s : ℂ) {G : ℂ → ℂ}
    (hG : ContinuousAt G (tau x l))
    (heq : ∀ u : ℝ, 0 < u → u < 1 →
      Hg x s ((u : ℂ) * tau x l) = (((1 - u : ℝ)) : ℂ) ^ (-((1 + s) / 2)) * G ((u : ℂ) * tau x l)) :
    G (tau x l) = hcl x s l := by
  have hc : Tendsto (fun u : ℝ => (u : ℂ) * tau x l) (𝓝[<] 1) (𝓝 (tau x l)) := by
    have : Continuous (fun u : ℝ => (u : ℂ) * tau x l) := continuous_ofReal.mul continuous_const
    simpa using (this.tendsto 1).mono_left nhdsWithin_le_nhds
  refine tendsto_nhds_unique ((hG.tendsto.comp hc).congr' ?_) (h_limit h0 h1 hl s)
  filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with u hu
  have hne : (((1 - u : ℝ)) : ℂ) ≠ 0 := by
    exact_mod_cast (show (1 - u : ℝ) ≠ 0 by linarith [hu.2])
  have hp : (((1 - u : ℝ)) : ℂ) ^ ((1 + s) / 2) ≠ 0 := by
    rw [cpow_def_of_ne_zero hne]; exact Complex.exp_ne_zero _
  rw [Function.comp_apply, heq u hu.1 hu.2, cpow_neg]
  field_simp

/-! ## Step (iii) -/

lemma re_alpha (s : ℂ) : ((1 + s) / 2).re = (1 + s.re) / 2 := by simp

/-- The factor E: on the disc of radius π, H = (1 − t/τ₀)^{−α}(1 − t/τ₋₁)^{−α}E near 0, with E holomorphic. -/
theorem exists_E {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (hP : |Phi x| < Real.sqrt 3 / 2 * Real.pi) (s : ℂ) :
    ∃ E : ℂ → ℂ, DifferentiableOn ℂ E (ball 0 Real.pi) ∧
      Hg x s =ᶠ[𝓝 0] fun t => (1 - t / tau x 0) ^ (-((1 + s) / 2)) * (1 - t / tau x (-1)) ^ (-((1 + s) / 2))
        * E t := by
  have hpi := Real.pi_pos
  have hR : ‖tau x 0‖ < Real.pi := (norm_tau0_lt_pi_iff x).2 hP
  have hR1 : ‖tau x (-1)‖ = ‖tau x 0‖ := norm_tau_neg_one x
  have hτ0 : tau x 0 ≠ 0 := tau_ne_zero x 0
  have hτ1 : tau x (-1) ≠ 0 := tau_ne_zero x (-1)
  have hRpos : 0 < ‖tau x 0‖ := norm_pos_iff.2 hτ0
  have hqd : DifferentiableOn ℂ q (ball 0 Real.pi) := differentiable_q.differentiableOn
  obtain ⟨Lq, hLqd, hLq0, hLq⟩ := exists_log_ball hpi hqd (fun t ht => q_ne_zero (mem_ball_zero_iff.1 ht))
    (c := Complex.log 2) (by rw [q_zero, Complex.exp_log two_ne_zero])
  have hw0 : w x 0 = 1 := by simp [w]
  have hwt0 : tau x 0 * tau x (-1) * wq x 0 = 1 := by
    have := w_factor h0 h1 0
    rw [hw0] at this
    linear_combination -this
  obtain ⟨Lw, hLwd, hLw0, hLw⟩ := exists_log_ball (f := fun t => tau x 0 * tau x (-1) * wq x t) hpi
    ((differentiable_wq x).differentiableOn.const_mul _)
    (fun t ht => mul_ne_zero (mul_ne_zero hτ0 hτ1) (wq_ne_zero_ball h0 h1 (mem_ball_zero_iff.1 ht)))
    (c := 0) (by rw [Complex.exp_zero, hwt0])
  have hwf : ∀ t, w x t = (1 - t / tau x 0) * (1 - t / tau x (-1)) * (tau x 0 * tau x (-1) * wq x t) := by
    intro t; rw [w_factor h0 h1]; field_simp; ring
  refine ⟨fun t => Complex.exp ((1 + s) * t + s / 2 * Lq t - (1 + s) / 2 * Lw t),
    (((differentiableOn_id.const_mul _).add (hLqd.const_mul _)).sub (hLwd.const_mul _)).cexp, ?_⟩
  have hball : ball (0 : ℂ) ‖tau x 0‖ ∈ 𝓝 (0 : ℂ) := ball_mem_nhds 0 hRpos
  have hq2 : q 0 ∈ slitPlane := by rw [q_zero]; exact ofReal_mem_slitPlane.2 two_pos
  have hw1 : w x 0 ∈ slitPlane := by rw [hw0]; exact one_mem_slitPlane
  have hlogq : (fun t => Complex.log (q t)) =ᶠ[𝓝 0] Lq := by
    refine eventuallyEq_of_exp ((continuousAt_clog hq2).comp differentiable_q.continuous.continuousAt)
      (hLqd.differentiableAt (ball_mem_nhds 0 hpi)).continuousAt (by rw [hLq0, q_zero]) ?_
    filter_upwards [ball_mem_nhds (0 : ℂ) hpi] with t ht
    rw [hLq t ht, Complex.exp_log (q_ne_zero (mem_ball_zero_iff.1 ht))]
  have hsl : ∀ t ∈ ball (0 : ℂ) ‖tau x 0‖, 1 - t / tau x 0 ∈ slitPlane ∧ 1 - t / tau x (-1) ∈ slitPlane :=
    fun t ht => ⟨one_sub_div_mem_slitPlane (mem_ball_zero_iff.1 ht),
      one_sub_div_mem_slitPlane (by rw [hR1]; exact mem_ball_zero_iff.1 ht)⟩
  have hc1 : ∀ a : ℂ, ContinuousAt (fun t => Complex.log (1 - t / a)) 0 := fun a =>
    (continuousAt_clog (by simp)).comp
      (continuousAt_const.sub (continuousAt_id.div_const a))
  have hlogw : (fun t => Complex.log (w x t)) =ᶠ[𝓝 0]
      (fun t => Complex.log (1 - t / tau x 0) + Complex.log (1 - t / tau x (-1)) + Lw t) := by
    refine eventuallyEq_of_exp ((continuousAt_clog hw1).comp (hasDerivAt_w x 0).continuousAt)
      (((hc1 _).add (hc1 _)).add (hLwd.differentiableAt (ball_mem_nhds 0 hpi)).continuousAt)
      (by simp [hw0, hLw0]) ?_
    filter_upwards [ball_mem_nhds (0 : ℂ) hpi, hball] with t ht ht'
    have hne0 := slitPlane_ne_zero (hsl t ht').1
    have hne1 := slitPlane_ne_zero (hsl t ht').2
    have hnw : tau x 0 * tau x (-1) * wq x t ≠ 0 := by rw [← hLw t ht]; exact Complex.exp_ne_zero _
    have hwne : w x t ≠ 0 := by rw [hwf]; exact mul_ne_zero (mul_ne_zero hne0 hne1) hnw
    rw [Complex.exp_log hwne, Complex.exp_add, Complex.exp_add, Complex.exp_log hne0, Complex.exp_log hne1,
      hLw t ht, hwf]
  filter_upwards [hlogq, hlogw, hball] with t hq hw ht
  have hne0 := slitPlane_ne_zero (hsl t ht).1
  have hne1 := slitPlane_ne_zero (hsl t ht).2
  rw [Hg, hq, hw, cpow_def_of_ne_zero hne0, cpow_def_of_ne_zero hne1, ← Complex.exp_add, ← Complex.exp_add]
  congr 1; ring

/-- The constants: for such an E, (1 − τ₀/τ₋₁)^{−α}E(τ₀) = h₀ and (1 − τ₋₁/τ₀)^{−α}E(τ₋₁) = h₋₁. -/
theorem consts {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (hP : |Phi x| < Real.sqrt 3 / 2 * Real.pi) (s : ℂ)
    {E : ℂ → ℂ} (hEd : DifferentiableOn ℂ E (ball 0 Real.pi))
    (hHc : Hg x s =ᶠ[𝓝 0] fun t => (1 - t / tau x 0) ^ (-((1 + s) / 2))
      * (1 - t / tau x (-1)) ^ (-((1 + s) / 2)) * E t) :
    (1 - tau x 0 / tau x (-1)) ^ (-((1 + s) / 2)) * E (tau x 0) = hcl x s 0 ∧
      (1 - tau x (-1) / tau x 0) ^ (-((1 + s) / 2)) * E (tau x (-1)) = hcl x s (-1) := by
  have hR : ‖tau x 0‖ < Real.pi := (norm_tau0_lt_pi_iff x).2 hP
  have hR1 : ‖tau x (-1)‖ = ‖tau x 0‖ := norm_tau_neg_one x
  have hτ0 : tau x 0 ≠ 0 := tau_ne_zero x 0
  have hτ1 : tau x (-1) ≠ 0 := tau_ne_zero x (-1)
  have hRpos : 0 < ‖tau x 0‖ := norm_pos_iff.2 hτ0
  have hEc : ∀ t : ℂ, ‖t‖ < Real.pi → ContinuousAt E t := fun t ht =>
    (hEd.differentiableAt (isOpen_ball.mem_nhds (mem_ball_zero_iff.2 ht))).continuousAt
  have hcp : ∀ (a : ℂ) {t : ℂ}, 1 - t / a ∈ slitPlane →
      DifferentiableAt ℂ (fun t => (1 - t / a) ^ (-((1 + s) / 2))) t := fun a t hc =>
    ((differentiableAt_const _).sub (differentiableAt_id.div_const _)).cpow (differentiableAt_const _) hc
  have hHcd : DifferentiableOn ℂ (fun t => (1 - t / tau x 0) ^ (-((1 + s) / 2))
      * (1 - t / tau x (-1)) ^ (-((1 + s) / 2)) * E t) (ball 0 ‖tau x 0‖) := by
    intro t ht
    have ht' := mem_ball_zero_iff.1 ht
    have hA := hcp (tau x 0) (t := t) (one_sub_div_mem_slitPlane ht')
    have hB := hcp (tau x (-1)) (t := t) (one_sub_div_mem_slitPlane (by rw [hR1]; exact ht'))
    have hE := hEd.differentiableAt (isOpen_ball.mem_nhds (mem_ball_zero_iff.2 (ht'.trans hR)))
    exact ((hA.mul hB).mul hE).differentiableWithinAt
  have hU := branch h0 h1 s
  have hseg : ∀ l : ℤ, (l = 0 ∨ l = -1) → ∀ u : ℝ, 0 ≤ u → u < 1 →
      Hg x s ((u : ℂ) * tau x l) = (1 - (u : ℂ) * tau x l / tau x 0) ^ (-((1 + s) / 2))
        * (1 - (u : ℂ) * tau x l / tau x (-1)) ^ (-((1 + s) / 2)) * E ((u : ℂ) * tau x l) := by
    intro l hl
    refine eq_on_segment (hU.1.inter isOpen_ball) (hU.2.1.mono inter_subset_left)
      (hHcd.mono inter_subset_right) hHc fun u hu0 hu1 => ⟨hU.2.2.2.1 l hl u hu0 hu1, ?_⟩
    rw [mem_ball_zero_iff, norm_mul, Complex.norm_real, Real.norm_of_nonneg hu0]
    have : ‖tau x l‖ = ‖tau x 0‖ := by rcases hl with rfl | rfl; rfl; exact hR1
    rw [this]; nlinarith
  have hray : ∀ l : ℤ, ∀ u : ℝ, (1 - (u : ℂ) * tau x l / tau x l) = (((1 - u : ℝ)) : ℂ) := by
    intro l u
    rw [mul_div_assoc, div_self (tau_ne_zero x l), mul_one]; push_cast; ring
  have hsl : ∀ {a b : ℂ}, ‖a‖ = ‖b‖ → a ≠ b → 0 < ‖b‖ → 1 - a / b ∈ slitPlane := fun hab hne hb =>
    DSS.DarbouxCoeff.one_sub_mem_slitPlane (by rw [norm_div, hab, div_self hb.ne'])
      (fun h => hne ((div_eq_one_iff_eq (norm_pos_iff.1 hb)).1 h))
  refine ⟨?_, ?_⟩
  · refine const_of_ray h0 h1 (Or.inl rfl) s (G := fun t => (1 - t / tau x (-1)) ^ (-((1 + s) / 2)) * E t)
      (((continuousAt_const.sub (continuousAt_id.div_const _)).cpow continuousAt_const
        (hsl hR1.symm (tau_ne x) (by rw [hR1]; exact hRpos))).mul (hEc (tau x 0) hR)) fun u hu0 hu1 => ?_
    rw [hseg 0 (Or.inl rfl) u hu0.le hu1, hray 0 u, mul_assoc]
  · refine const_of_ray h0 h1 (Or.inr rfl) s (G := fun t => (1 - t / tau x 0) ^ (-((1 + s) / 2)) * E t)
      (((continuousAt_const.sub (continuousAt_id.div_const _)).cpow continuousAt_const
        (hsl hR1 (tau_ne x).symm hRpos)).mul (hEc (tau x (-1)) (by rw [hR1]; exact hR))) fun u hu0 hu1 => ?_
    rw [hseg (-1) (Or.inr rfl) u hu0.le hu1, hray (-1) u]; ring

/-- **Step (iii) of Proposition 4.** For 0 < x < 1 with |Φ| < (√3/2)π and −1 < Re s < 1, the Taylor coefficients
H_m of H = `Hg` at 0 are Darboux's two terms with the constants h_ℓ of `h_limit`, up to O(m^{Re α − 2}|τ₀|^{−m}),
α = (1 + s)/2. -/
theorem step_iii {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (hP : |Phi x| < Real.sqrt 3 / 2 * Real.pi) {s : ℂ}
    (hs0 : -1 < s.re) (hs1 : s.re < 1) {p : FormalMultilinearSeries ℂ ℂ ℂ}
    (hp : HasFPowerSeriesAt (Hg x s) p 0) :
    ∃ C : ℝ, ∀ m : ℕ, 1 ≤ m →
      ‖p.coeff m - (hcl x s 0 * Ring.choose ((1 + s) / 2 + m - 1) m * (tau x 0)⁻¹ ^ m
          + hcl x s (-1) * Ring.choose ((1 + s) / 2 + m - 1) m * (tau x (-1))⁻¹ ^ m)‖
        ≤ C * (m : ℝ) ^ (((1 + s) / 2).re - 2) * ‖tau x 0‖⁻¹ ^ m := by
  obtain ⟨E, hEd, hHc⟩ := exists_E h0 h1 hP s
  obtain ⟨hk0, hk1⟩ := consts h0 h1 hP s hEd hHc
  have hα0 : 0 < ((1 + s) / 2).re := by rw [re_alpha]; linarith
  have hα1 : ((1 + s) / 2).re < 1 := by rw [re_alpha]; linarith
  obtain ⟨K, hK⟩ := DSS.DarbouxCoeff.darboux (a := tau x 0) (b := tau x (-1)) (α := (1 + s) / 2)
    (R := ‖tau x 0‖) (R' := Real.pi) (E := E) rfl (norm_tau_neg_one x) (tau_ne x)
    ((norm_tau0_lt_pi_iff x).2 hP) hα0 hα1 hEd (hp.congr hHc)
  refine ⟨K, fun m hm => ?_⟩
  have h := hK m hm
  rw [hk0, hk1] at h
  rw [show ∀ A B : ℂ, p.coeff m - (A + B) = p.coeff m - (B + A) from fun A B => by ring]
  exact h

/-! ## The paper's form -/

/-- Ring.choose(α + m − 1, m) = Γ(α + m)/(Γ(α) m!) for Re α > 0. -/
lemma choose_eq_Gamma {c : ℂ} (hc : 0 < c.re) (m : ℕ) :
    Ring.choose (c + m - 1) m = Complex.Gamma (c + m) / (Complex.Gamma c * (m.factorial : ℂ)) := by
  rw [DSS.Proposition4Euler.choose_eq, DSS.Proposition4Euler.A, DSS.Proposition4Euler.Gamma_add_nat_eq hc m]
  have hG := Complex.Gamma_ne_zero_of_re_pos hc
  have hf : (m.factorial : ℂ) ≠ 0 := by exact_mod_cast m.factorial_ne_zero
  field_simp

/-- The ℓ-th term of step (iii): h_ℓ Γ(α + m)/(Γ(α) m!) τ_ℓ^{−m}, α = (1 + s)/2. -/
def term (x : ℝ) (s : ℂ) (l : ℤ) (m : ℕ) : ℂ :=
  hcl x s l * (Complex.Gamma ((1 + s) / 2 + m) / (Complex.Gamma ((1 + s) / 2) * (m.factorial : ℂ)))
    * (tau x l)⁻¹ ^ m

lemma hcl_ne_zero (x : ℝ) (s : ℂ) (l : ℤ) : hcl x s l ≠ 0 := Complex.exp_ne_zero _

lemma term_ne_zero (x : ℝ) {s : ℂ} (hs0 : -1 < s.re) (l : ℤ) (m : ℕ) : term x s l m ≠ 0 := by
  have hα : 0 < ((1 + s) / 2).re := by rw [re_alpha]; linarith
  have hf : (m.factorial : ℂ) ≠ 0 := by exact_mod_cast m.factorial_ne_zero
  exact mul_ne_zero (mul_ne_zero (hcl_ne_zero x s l)
    (div_ne_zero (Complex.Gamma_ne_zero_of_re_pos (DSS.Proposition4Euler.re_add_nat_pos hα m))
      (mul_ne_zero (Complex.Gamma_ne_zero_of_re_pos hα) hf)))
    (pow_ne_zero _ (inv_ne_zero (tau_ne_zero x l)))

lemma norm_term_ge (x : ℝ) {s : ℂ} (hs0 : -1 < s.re) (l : ℤ) {m : ℕ} {k : ℝ}
    (hk : k * (m : ℝ) ^ (((1 + s) / 2).re - 1) ≤ ‖DSS.Proposition4Euler.A ((1 + s) / 2) m‖) :
    ‖hcl x s l‖ * (k * (m : ℝ) ^ (((1 + s) / 2).re - 1)) * ‖tau x l‖⁻¹ ^ m ≤ ‖term x s l m‖ := by
  have hα : 0 < ((1 + s) / 2).re := by rw [re_alpha]; linarith
  rw [term, ← choose_eq_Gamma hα, DSS.Proposition4Euler.choose_eq, norm_mul, norm_mul, norm_pow, norm_inv]
  gcongr

/-- ‖E/(2T)‖ ≤ K/(2kh)/m from ‖E‖ ≤ K m^{a−2} r and ‖T‖ ≥ h k m^{a−1} r. -/
lemma delta_bound {E T : ℂ} {K k hn r a m : ℝ} (hm : 1 ≤ m) (hk : 0 < k) (hh : 0 < hn) (hr : 0 < r)
    (hE : ‖E‖ ≤ K * m ^ (a - 2) * r) (hT : hn * (k * m ^ (a - 1)) * r ≤ ‖T‖) :
    ‖E / (2 * T)‖ ≤ K / (2 * k * hn) / m := by
  have hm0 : 0 < m := by linarith
  have hP : 0 < m ^ (a - 1) := Real.rpow_pos_of_pos hm0 _
  have h2 : m ^ (a - 2) = m ^ (a - 1) / m := by
    rw [show a - 2 = (a - 1) - 1 by ring, Real.rpow_sub_one hm0.ne']
  have hD : 0 < hn * (k * m ^ (a - 1)) * r := by positivity
  rw [norm_div, norm_mul, show ‖(2 : ℂ)‖ = 2 by simp]
  calc ‖E‖ / (2 * ‖T‖) ≤ ‖E‖ / (2 * (hn * (k * m ^ (a - 1)) * r)) := by gcongr
    _ ≤ K * m ^ (a - 2) * r / (2 * (hn * (k * m ^ (a - 1)) * r)) := by gcongr
    _ = K / (2 * k * hn) / m := by
      rw [h2]; field_simp

/-- Step (iii) in the paper's form: H_m = Σ_{ℓ = 0, −1} h_ℓ Γ(m + α)/(Γ(α) m!) τ_ℓ^{−m} (1 + δ_ℓ(m)) with
δ_ℓ(m) = O(1/m), for 0 < x < 1 with |Φ| < (√3/2)π and −1 < Re s < 1. -/
theorem step_iii_paper {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (hP : |Phi x| < Real.sqrt 3 / 2 * Real.pi)
    {s : ℂ} (hs0 : -1 < s.re) (hs1 : s.re < 1) {p : FormalMultilinearSeries ℂ ℂ ℂ}
    (hp : HasFPowerSeriesAt (Hg x s) p 0) :
    ∃ C : ℝ, ∃ δ₀ δ₁ : ℕ → ℂ, (∀ᶠ m : ℕ in atTop, ‖δ₀ m‖ ≤ C / m ∧ ‖δ₁ m‖ ≤ C / m) ∧ ∀ m : ℕ,
      p.coeff m = hcl x s 0 * (Complex.Gamma ((1 + s) / 2 + m) / (Complex.Gamma ((1 + s) / 2)
          * (m.factorial : ℂ))) * (tau x 0)⁻¹ ^ m * (1 + δ₀ m)
        + hcl x s (-1) * (Complex.Gamma ((1 + s) / 2 + m) / (Complex.Gamma ((1 + s) / 2)
          * (m.factorial : ℂ))) * (tau x (-1))⁻¹ ^ m * (1 + δ₁ m) := by
  obtain ⟨K, hK⟩ := step_iii h0 h1 hP hs0 hs1 hp
  have hα0 : 0 < ((1 + s) / 2).re := by rw [re_alpha]; linarith
  have hα1 : ((1 + s) / 2).re < 1 := by rw [re_alpha]; linarith
  simp only [choose_eq_Gamma hα0] at hK
  have hc : ∀ m : ℕ, (1 + s) / 2 - 1 + m ≠ 0 := fun m => by
    have h := DSS.DarbouxCoeff.hc_sub hα0 hα1 0 m
    rwa [Nat.cast_zero, sub_zero] at h
  obtain ⟨k, hk, hkev⟩ := DSS.DarbouxCoeff.A_lower hc
  have hR : 0 < ‖tau x 0‖⁻¹ := inv_pos.2 (norm_pos_iff.2 (tau_ne_zero x 0))
  have h2 : ∀ T E : ℂ, T ≠ 0 → T * (1 + E / (2 * T)) = T + E / 2 := fun T E hT => by
    field_simp
  refine ⟨max (K / (2 * k * ‖hcl x s 0‖)) (K / (2 * k * ‖hcl x s (-1)‖)),
    fun m => (p.coeff m - (term x s 0 m + term x s (-1) m)) / (2 * term x s 0 m),
    fun m => (p.coeff m - (term x s 0 m + term x s (-1) m)) / (2 * term x s (-1) m), ?_, fun m => ?_⟩
  · filter_upwards [hkev, eventually_ge_atTop 1] with m hkm hm
    have hm' : (1 : ℝ) ≤ m := by exact_mod_cast hm
    have hm0 : (0 : ℝ) < m := by linarith
    have hE := hK m hm
    have hT1 := norm_term_ge x hs0 (-1) hkm
    rw [norm_tau_neg_one] at hT1
    constructor
    · exact (delta_bound hm' hk (norm_pos_iff.2 (hcl_ne_zero x s 0)) (pow_pos hR m) hE
        (norm_term_ge x hs0 0 hkm)).trans (div_le_div_of_nonneg_right (le_max_left _ _) hm0.le)
    · exact (delta_bound hm' hk (norm_pos_iff.2 (hcl_ne_zero x s (-1))) (pow_pos hR m) hE
        hT1).trans (div_le_div_of_nonneg_right (le_max_right _ _) hm0.le)
  · show p.coeff m = term x s 0 m * (1 + (p.coeff m - (term x s 0 m + term x s (-1) m)) / (2 * term x s 0 m))
      + term x s (-1) m * (1 + (p.coeff m - (term x s 0 m + term x s (-1) m)) / (2 * term x s (-1) m))
    rw [h2 _ _ (term_ne_zero x hs0 0 m), h2 _ _ (term_ne_zero x hs0 (-1) m)]
    ring

end DSS.DarbouxH
