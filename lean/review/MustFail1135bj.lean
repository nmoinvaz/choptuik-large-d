import DSS

/-!
#1135: 27 mutated statements under the proof scripts of the true ones in `DSS/Proposition4Binet.lean` (Binet's density;
Proposition 4 step (iv), FORMAL.md row 8). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135bj.lean      -- exit 1, with 29 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135bi.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Complex Filter Topology Set MeasureTheory Asymptotics

noncomputable section

namespace DSS.Proposition4Binet

/-- −e^{−t} in place of e^{−t}: false at every t, since derivatives are unique and e^{−t} ≠ 0. -/
theorem wrong_hasDerivAt_one_sub_exp_neg (t : ℂ) :
    HasDerivAt (fun t : ℂ => 1 - Complex.exp (-t)) (-Complex.exp (-t)) t := by
  convert ((hasDerivAt_neg t).cexp).const_sub 1 using 1; ring

/-- e^t in place of e^{−t}: false at t = 1, 1 − e^{−1} against 1 − e. -/
theorem wrong_E_of_ne {t : ℂ} (ht : t ≠ 0) : E t = (1 - Complex.exp t) / t := by
  rw [E, dslope_of_ne _ ht, slope_def_module]
  simp [div_eq_inv_mul]

/-- −1 in place of 1: false, since the slope of 1 − e^{−t} at 0 is e⁰ = 1. -/
theorem wrong_E_zero : E 0 = -1 := by
  rw [E, dslope_same, (hasDerivAt_one_sub_exp_neg 0).deriv]; simp

/-- the quotient in place of its slope: false at 0, where the quotient is 0 by Lean's x/0 = 0 and tends to 1. -/
theorem wrong_differentiable_E : Differentiable ℂ (fun z : ℂ => (1 - Complex.exp (-z)) / z) := by
  have hd : Differentiable ℂ (fun t : ℂ => 1 - Complex.exp (-t)) :=
    fun t => (hasDerivAt_one_sub_exp_neg t).differentiableAt
  rw [← differentiableOn_univ] at hd ⊢
  exact (differentiableOn_dslope Filter.univ_mem).2 hd

/-- ‖z‖ = 2π allowed: false at z = 2πi, where 1 − e^{−2πi} = 0. -/
theorem wrong_E_ne_zero {z : ℂ} (hz : ‖z‖ ≤ 2 * Real.pi) : E z ≠ 0 := by
  rcases eq_or_ne z 0 with rfl | hz0
  · simp [E_zero]
  rw [E_of_ne hz0, div_ne_zero_iff]
  refine ⟨fun h => ?_, hz0⟩
  obtain ⟨n, hn⟩ := Complex.exp_eq_one_iff.1 (sub_eq_zero.1 h).symm
  have hn0 : n ≠ 0 := by rintro rfl; apply hz0; simpa using hn
  have hzn : ‖z‖ = |(n : ℝ)| * (2 * Real.pi) := by
    rw [← norm_neg, hn]; simp [abs_of_pos Real.pi_pos]
  have h1 : (1 : ℝ) ≤ |(n : ℝ)| := by exact_mod_cast Int.one_le_abs hn0
  nlinarith [Real.pi_pos]

/-- t = 0 allowed: false at t = 0. -/
theorem wrong_exp_neg_lt_one {t : ℝ} (ht : 0 ≤ t) : Real.exp (-t) < 1 := by
  rw [← Real.exp_zero]; exact Real.exp_lt_exp.2 (by linarith)

/-- e^t in place of e^{−t} on the right: false at t = 1. -/
theorem wrong_one_sub_exp_ofReal {t : ℝ} : (1 : ℂ) - Complex.exp (-(t : ℂ)) = ((1 - Real.exp t : ℝ) : ℂ) := by
  rw [Complex.ofReal_sub, Complex.ofReal_one, Complex.ofReal_exp, Complex.ofReal_neg]

/-- ti in place of t: false at t = 2π, where E = 0. -/
theorem wrong_E_ofReal_ne_zero {t : ℝ} (ht : 0 < t) : E (t * Complex.I) ≠ 0 := by
  rw [E_of_ne (by exact_mod_cast ht.ne')]
  refine div_ne_zero ?_ (by exact_mod_cast ht.ne')
  rw [one_sub_exp_ofReal]
  exact_mod_cast (sub_pos.2 (exp_neg_lt_one ht)).ne'

/-- + in place of −: false at β = 1, t = 0, where the derivative is 0 against 2. -/
theorem wrong_hasDerivAt_Nn (β t : ℂ) :
    HasDerivAt (Nn β) (β * Complex.exp (β * t) + β * Complex.exp (-t)) t := by
  have h1 : HasDerivAt (fun t : ℂ => Complex.exp (β * t)) (Complex.exp (β * t) * β) t := by
    simpa using ((hasDerivAt_id' t).const_mul β).cexp
  have h2 := (hasDerivAt_one_sub_exp_neg t).const_mul β
  have h := (h1.sub_const 1).sub h2
  rw [show Complex.exp (β * t) * β - β * Complex.exp (-t) = β * Complex.exp (β * t) - β * Complex.exp (-t) by
    ring] at h
  exact h

/-- β in place of 0: false at β = 1. -/
theorem wrong_Nn_zero (β : ℂ) : Nn β 0 = β := by simp [Nn]

/-- N(t)/t² in place of N: false at β = 1, t = 0, where the quotient is 0 by Lean's x/0 = 0 and tends to (β² + β)/2 = 1.
-/
theorem wrong_differentiable_Nn (β : ℂ) : Differentiable ℂ (fun t => Nn β t / t ^ 2) := fun t =>
    (hasDerivAt_Nn β t).differentiableAt

/-- β in place of 0: false at β = 1, where the slope is N′(0) = β − β = 0. -/
theorem wrong_dslope_Nn_zero (β : ℂ) : dslope (Nn β) 0 0 = β := by
  rw [dslope_same, (hasDerivAt_Nn β 0).deriv]; simp

/-- t in place of t²: false at β = 1, t = 2, where N(2) = e² − 2 + e^{−2} ≠ 0 (`check_binet_mp.py --part=points`). -/
theorem wrong_M_of_ne (β : ℂ) {t : ℂ} (ht : t ≠ 0) : M β t = Nn β t / t := by
  rw [M, dslope_of_ne _ ht, slope_def_module, dslope_Nn_zero, dslope_of_ne _ ht, slope_def_module]
  simp only [sub_zero, smul_eq_mul, Nn_zero]
  field_simp

/-- M(t)/t in place of M: false at β = 1, t = 0, where the quotient is 0 by Lean's x/0 = 0 and M(0) = 1. -/
theorem wrong_differentiable_M (β : ℂ) : Differentiable ℂ (fun t => M β t / t) := by
  have h := differentiable_Nn β
  rw [← differentiableOn_univ] at h ⊢
  exact (differentiableOn_dslope Filter.univ_mem).2 ((differentiableOn_dslope Filter.univ_mem).2 h)

/-- β² − β in place of β² + β: false at β = t = 1, where the left side moves by βt² = 1. -/
theorem wrong_Nn_sub (β t : ℂ) : Nn β t - (β ^ 2 - β) / 2 * t ^ 2 =
    (Complex.exp (β * t) - ∑ m ∈ Finset.range 3, (β * t) ^ m / (m.factorial : ℂ)) +
      β * (Complex.exp (-t) - ∑ m ∈ Finset.range 3, (-t) ^ m / (m.factorial : ℂ)) := by
  simp only [Nn, Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial, Nat.cast_one,
    Nat.succ_eq_add_one, zero_add, Nat.mul_one]
  ring

/-- β² − β in place of β² + β: false at β = 1, 1 against 0. -/
theorem wrong_M_zero (β : ℂ) : M β 0 = (β ^ 2 - β) / 2 := by
  set K := ‖β‖ ^ 3 * Real.exp ‖β‖ + ‖β‖ * Real.exp 1 with hK
  have hb : ∀ t : ℂ, t ≠ 0 → ‖t‖ ≤ 1 → ‖M β t - (β ^ 2 + β) / 2‖ ≤ K * ‖t‖ := by
    intro t ht ht1
    have htn : 0 < ‖t‖ := norm_pos_iff.2 ht
    have e : M β t - (β ^ 2 + β) / 2 = (Nn β t - (β ^ 2 + β) / 2 * t ^ 2) / t ^ 2 := by
      rw [M_of_ne β ht]; field_simp
    rw [e, Nn_sub, norm_div, norm_pow, div_le_iff₀ (by positivity)]
    have h1 := Complex.norm_exp_sub_sum_le_norm_mul_exp (β * t) 3
    have h2 := Complex.norm_exp_sub_sum_le_norm_mul_exp (-t) 3
    rw [norm_mul] at h1
    rw [norm_neg] at h2
    have e1 : Real.exp (‖β‖ * ‖t‖) ≤ Real.exp ‖β‖ :=
      Real.exp_le_exp.2 (by nlinarith [norm_nonneg β])
    have e2 : Real.exp ‖t‖ ≤ Real.exp 1 := Real.exp_le_exp.2 ht1
    calc ‖(Complex.exp (β * t) - ∑ m ∈ Finset.range 3, (β * t) ^ m / (m.factorial : ℂ)) +
            β * (Complex.exp (-t) - ∑ m ∈ Finset.range 3, (-t) ^ m / (m.factorial : ℂ))‖
        ≤ ‖Complex.exp (β * t) - ∑ m ∈ Finset.range 3, (β * t) ^ m / (m.factorial : ℂ)‖ +
            ‖β‖ * ‖Complex.exp (-t) - ∑ m ∈ Finset.range 3, (-t) ^ m / (m.factorial : ℂ)‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ (‖β‖ * ‖t‖) ^ 3 * Real.exp ‖β‖ + ‖β‖ * (‖t‖ ^ 3 * Real.exp 1) := by
          gcongr
          · exact h1.trans (mul_le_mul_of_nonneg_left e1 (by positivity))
          · exact h2.trans (mul_le_mul_of_nonneg_left e2 (by positivity))
      _ = K * ‖t‖ * ‖t‖ ^ 2 := by rw [hK]; ring
  have hlim : Tendsto (M β) (𝓝[≠] 0) (𝓝 ((β ^ 2 + β) / 2)) := by
    refine tendsto_sub_nhds_zero_iff.1 (squeeze_zero_norm' (a := fun t => K * ‖t‖) ?_ ?_)
    · filter_upwards [self_mem_nhdsWithin,
        nhdsWithin_le_nhds (Metric.closedBall_mem_nhds (0 : ℂ) one_pos)] with t ht ht1
      exact hb t ht (mem_closedBall_zero_iff.1 ht1)
    · have : Tendsto (fun t : ℂ => K * ‖t‖) (𝓝 0) (𝓝 (K * ‖(0 : ℂ)‖)) :=
        (continuous_const.mul continuous_norm).tendsto 0
      simpa using this.mono_left nhdsWithin_le_nhds
  exact tendsto_nhds_unique
    ((differentiable_M β).continuous.continuousAt.tendsto.mono_left nhdsWithin_le_nhds) hlim

/-- without the factor 1/2: false at β = 1, 1 against 2. -/
theorem wrong_F_zero (β : ℂ) : F β 0 = β ^ 2 + β := by rw [F, M_zero, E_zero, div_one]

/-- M(z) ≠ 0 in place of E(z) ≠ 0: false at β = i, z = 2πi, where M ≠ 0 = E, so F = M/E is not continuous there (the
argument of `control_F_analytic`). -/
theorem wrong_differentiableAt_F (β : ℂ) {z : ℂ} (hz : M β z ≠ 0) : DifferentiableAt ℂ (F β) z :=
  ((differentiable_M β) z).div (differentiable_E z) hz

/-- ‖x‖²/2 in place of ‖x‖²e^{‖x‖}: false at x = 10, where e¹⁰ − 11 > 50. -/
theorem wrong_norm_exp_sub_one_sub_le (x : ℂ) : ‖Complex.exp x - 1 - x‖ ≤ ‖x‖ ^ 2 / 2 := by
  simpa [Finset.sum_range_succ, sub_sub] using Complex.norm_exp_sub_sum_le_norm_mul_exp x 2

/-- ‖x‖ in place of ‖x‖e^{‖x‖}: false at x = 1, where e − 1 > 1. -/
theorem wrong_norm_exp_sub_one_le' (x : ℂ) : ‖Complex.exp x - 1‖ ≤ ‖x‖ := by
  simpa using Complex.norm_exp_sub_sum_le_norm_mul_exp x 1

/-- e^t in place of e^{−t}: false at β = 1, t = 1, where N(1) ≠ 0 (`check_binet_mp.py --part=points`). -/
theorem wrong_F_ofReal (β : ℂ) {t : ℝ} (ht : 0 < t) :
    F β t = Nn β t / ((t * (1 - Real.exp t) : ℝ) : ℂ) := by
  have ht0 : (t : ℂ) ≠ 0 := by exact_mod_cast ht.ne'
  have hu : ((1 - Real.exp (-t) : ℝ) : ℂ) ≠ 0 := by
    exact_mod_cast (sub_pos.2 (exp_neg_lt_one ht)).ne'
  rw [F, M_of_ne β ht0, E_of_ne ht0, one_sub_exp_ofReal, Complex.ofReal_mul]
  field_simp

/-- a quarter of the bound: false at β = 1, t = 1/100, where ‖F‖ > 1 and the bound is e^{0.03}/2 (`check_binet_mp.py
--part=points`). -/
theorem wrong_norm_F_le (β : ℂ) {t : ℝ} (ht : 0 < t) :
    ‖F β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) / 4 * Real.exp ((‖β‖ + 2) * t) := by
  have hu : 0 < 1 - Real.exp (-t) := sub_pos.2 (exp_neg_lt_one ht)
  have hN : ‖Nn β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) * (t ^ 2 * Real.exp ((‖β‖ + 1) * t)) := by
    have e : Nn β t = (Complex.exp (β * t) - 1 - β * t) +
        β * (Complex.exp (-(t : ℂ)) - 1 - (-(t : ℂ))) := by unfold Nn; ring
    have h1 := norm_exp_sub_one_sub_le (β * t)
    have h2 := norm_exp_sub_one_sub_le (-(t : ℂ))
    rw [norm_mul, Complex.norm_of_nonneg ht.le] at h1
    rw [norm_neg, Complex.norm_of_nonneg ht.le] at h2
    have e1 : Real.exp (‖β‖ * t) ≤ Real.exp ((‖β‖ + 1) * t) := Real.exp_le_exp.2 (by nlinarith)
    have e2 : Real.exp t ≤ Real.exp ((‖β‖ + 1) * t) :=
      Real.exp_le_exp.2 (by nlinarith [norm_nonneg β])
    rw [e]
    calc ‖(Complex.exp (β * t) - 1 - β * t) + β * (Complex.exp (-(t : ℂ)) - 1 - (-(t : ℂ)))‖
        ≤ ‖Complex.exp (β * t) - 1 - β * t‖ + ‖β‖ * ‖Complex.exp (-(t : ℂ)) - 1 - (-(t : ℂ))‖ := by
          rw [← norm_mul]; exact norm_add_le _ _
      _ ≤ (‖β‖ * t) ^ 2 * Real.exp ((‖β‖ + 1) * t) + ‖β‖ * (t ^ 2 * Real.exp ((‖β‖ + 1) * t)) := by
          gcongr
          · exact h1.trans (mul_le_mul_of_nonneg_left e1 (by positivity))
          · exact h2.trans (mul_le_mul_of_nonneg_left e2 (by positivity))
      _ = _ := by ring
  have hkey : t ^ 2 * Real.exp (-t) ≤ t * (1 - Real.exp (-t)) := by
    have he : Real.exp (-t) * Real.exp t = 1 := by rw [← Real.exp_add]; simp
    have h3 : 0 ≤ t * Real.exp (-t) * (Real.exp t - 1 - t) :=
      mul_nonneg (mul_nonneg ht.le (Real.exp_pos _).le) (by linarith [Real.add_one_le_exp t])
    have h4 : t * Real.exp (-t) * (Real.exp t - 1 - t) = t * (1 - Real.exp (-t)) - t ^ 2 * Real.exp (-t) := by
      linear_combination t * he
    linarith
  rw [F_ofReal β ht, norm_div, Complex.norm_of_nonneg (mul_pos ht hu).le, div_le_iff₀ (mul_pos ht hu)]
  have hexp : Real.exp ((‖β‖ + 1) * t) = Real.exp ((‖β‖ + 2) * t) * Real.exp (-t) := by
    rw [← Real.exp_add]; ring_nf
  calc ‖Nn β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) * (t ^ 2 * Real.exp ((‖β‖ + 1) * t)) := hN
    _ = (‖β‖ ^ 2 + ‖β‖) * Real.exp ((‖β‖ + 2) * t) * (t ^ 2 * Real.exp (-t)) := by rw [hexp]; ring
    _ ≤ _ := by gcongr

/-- F(ti) in place of F(t): false at β = i, t = 2π, where M ≠ 0 = E. -/
theorem wrong_continuousOn_F (β : ℂ) : ContinuousOn (fun t : ℝ => F β (t * Complex.I)) (Ioi 0) := fun _ ht =>
  ((differentiableAt_F β (E_ofReal_ne_zero ht)).continuousAt.comp
    Complex.continuous_ofReal.continuousAt).continuousWithinAt

/-- e^{κt} in place of e^{−κt}: false at κ = t = 1. -/
theorem wrong_norm_cexp_neg_mul (κ t : ℝ) : ‖Complex.exp (-(κ : ℂ) * t)‖ = Real.exp (κ * t) := by
  rw [← Complex.ofReal_neg, ← Complex.ofReal_mul, Complex.norm_exp_ofReal]

/-- a quarter of the bound: false at β = 1, κ = 0, t = 1/100, as for `norm_F_le` (`check_binet_mp.py --part=points`). -/
theorem wrong_norm_exp_mul_F_le (β : ℂ) (κ : ℝ) {t : ℝ} (ht : 0 < t) :
    ‖Complex.exp (-(κ : ℂ) * t) * F β t‖ ≤ (‖β‖ ^ 2 + ‖β‖) / 4 * Real.exp (-(κ - (‖β‖ + 2)) * t) := by
  rw [norm_mul, norm_cexp_neg_mul]
  have he : Real.exp (-κ * t) * Real.exp ((‖β‖ + 2) * t) = Real.exp (-(κ - (‖β‖ + 2)) * t) := by
    rw [← Real.exp_add]; ring_nf
  calc Real.exp (-κ * t) * ‖F β t‖ ≤ Real.exp (-κ * t) * ((‖β‖ ^ 2 + ‖β‖) * Real.exp ((‖β‖ + 2) * t)) :=
        mul_le_mul_of_nonneg_left (norm_F_le β ht) (Real.exp_pos _).le
    _ = _ := by rw [mul_left_comm, he]

/-- ‖β‖ < κ + 2 in place of ‖β‖ + 2 < κ: false at β = 1, κ = 0, where F(t) grows like e^t/t. -/
theorem wrong_integrableOn_F {β : ℂ} {κ : ℝ} (hκ : ‖β‖ < κ + 2) :
    IntegrableOn (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * F β t) (Ioi 0) := by
  have hm : AEStronglyMeasurable (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * F β t)
      (volume.restrict (Ioi 0)) :=
    ((by fun_prop : Continuous fun t : ℝ => Complex.exp (-(κ : ℂ) * t)).continuousOn.mul
      (continuousOn_F β)).aestronglyMeasurable measurableSet_Ioi
  refine Integrable.mono' ((exp_neg_integrableOn_Ioi 0 (sub_pos.2 hκ)).const_mul (‖β‖ ^ 2 + ‖β‖)) hm ?_
  exact (ae_restrict_mem measurableSet_Ioi).mono fun t ht => norm_exp_mul_F_le β κ ht

/-- R = 2π allowed: false at β = i, R = 2π, whose closed disc holds 2πi, where M ≠ 0 = E. -/
theorem wrong_differentiableOn_H (β : ℂ) {R : ℝ} (hR : R ≤ 2 * Real.pi) :
    DifferentiableOn ℂ (H β) (Metric.closedBall 0 R) := fun z hz =>
  (((by fun_prop : Differentiable ℂ fun z : ℂ => Complex.exp (-z / 2)) z).mul
    (differentiableAt_F β (E_ne_zero (lt_of_le_of_lt (mem_closedBall_zero_iff.1 hz) hR)))).differentiableWithinAt

end DSS.Proposition4Binet

end
