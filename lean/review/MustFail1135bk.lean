import DSS

/-!
#1135: 26 mutated statements under the proof scripts of the true ones in `DSS/Proposition4Binet.lean` (Binet's
representation, Watson's lemma for H and the series of Q with its bound; Proposition 4 step (iv), FORMAL.md row 8). This
file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135bk.lean      -- exit 1, with 27 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its docstring
names. Made by the scratch script `mkreview1135bi.py`, which copies each true theorem and changes only its statement;
the controls are not copied.
-/

open Complex Filter Topology Set MeasureTheory Asymptotics

noncomputable section

namespace DSS.Proposition4Binet

/-- t^(k + 1) in place of t^k on the right: false at κ = 1, k = 0, t = 2. -/
theorem wrong_laplace_term (κ : ℝ) (k : ℕ) (t : ℝ) :
    Complex.exp (-(t : ℂ) / ((1 / κ : ℝ) : ℂ)) * (t : ℂ) ^ ((k : ℂ) + 1 - 1) =
      Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ (k + 1) := by
  rw [add_sub_cancel_right, Complex.cpow_natCast]
  congr 2
  push_cast; simp only [one_div, div_inv_eq_mul]; ring

/-- 1 in place of 0: false at k = 0. -/
theorem wrong_re_nat_add_one (k : ℕ) : 1 < ((k : ℂ) + 1).re := by
  rw [Complex.add_re, Complex.natCast_re, Complex.one_re]; positivity

/-- κ^k in place of κ^(k + 1): false at κ = 2, k = 0. -/
theorem wrong_laplace_nat {κ : ℝ} (hκ : 0 < κ) (k : ℕ) :
    ∫ t in Ioi (0 : ℝ), Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k = (k.factorial : ℂ) / (κ : ℂ) ^ k := by
  have h := DSS.Proposition4Watson.laplace_cpow (re_nat_add_one k) (ε := 1 / κ) (by positivity)
  simp_rw [laplace_term] at h
  rw [h, Complex.Gamma_nat_eq_factorial, show (k : ℂ) + 1 = ((k + 1 : ℕ) : ℂ) by push_cast; ring,
    Complex.cpow_natCast]
  push_cast
  ring

/-- κ = 0 allowed: false at κ = 0, k = 0, where the integrand is 1. -/
theorem wrong_integrableOn_laplace_nat {κ : ℝ} (hκ : 0 ≤ κ) (k : ℕ) :
    IntegrableOn (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k) (Ioi 0) :=
  (DSS.Proposition4Watson.integrableOn_laplace_cpow (re_nat_add_one k) (ε := 1 / κ)
    (by positivity)).congr_fun (fun t _ => laplace_term κ k t) measurableSet_Ioi

/-- κ^k in place of κ^(k + 1): false at κ = 2, k = 0. -/
theorem wrong_laplace_nat_real {κ : ℝ} (hκ : 0 < κ) (k : ℕ) :
    ∫ t in Ioi (0 : ℝ), Real.exp (-κ * t) * t ^ k = (k.factorial : ℝ) / κ ^ k := by
  have h := laplace_nat hκ k
  have e : ∀ t : ℝ, Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k = ((Real.exp (-κ * t) * t ^ k : ℝ) : ℂ) := by
    intro t; push_cast; ring
  simp_rw [e, integral_complex_ofReal] at h
  exact_mod_cast h

/-- log in place of −log: false by `control_frullani_sign`, at c = 1, κ = 2. -/
theorem wrong_frullani {c : ℂ} {κ : ℝ} (hc : ‖c‖ < κ) :
    ∫ t in Ioi (0 : ℝ), Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t) =
      Complex.log (1 - c / κ) := by
  have hκ : 0 < κ := (norm_nonneg c).trans_lt hc
  set f : ℕ → ℝ → ℂ := fun k t =>
    Complex.exp (-(κ : ℂ) * t) * (t : ℂ) ^ k * (c ^ (k + 1) / ((k + 1).factorial : ℂ)) with hf
  have hint : ∀ k, Integrable (f k) (volume.restrict (Ioi 0)) := fun k =>
    (integrableOn_laplace_nat hκ k).mul_const _
  have hI : ∀ k, ∫ t in Ioi (0 : ℝ), f k t = (c / κ) ^ (k + 1) / ((k + 1 : ℕ) : ℂ) := by
    intro k
    rw [integral_mul_const, laplace_nat hκ k, Nat.factorial_succ]
    have hk : (k.factorial : ℂ) ≠ 0 := by exact_mod_cast (Nat.factorial_pos k).ne'
    have hκ' : (κ : ℂ) ≠ 0 := by exact_mod_cast hκ.ne'
    push_cast
    field_simp
    rw [← mul_pow]; congr 1; field_simp
  have hN : ∀ k, ∫ t in Ioi (0 : ℝ), ‖f k t‖ = (‖c‖ / κ) ^ (k + 1) / ((k + 1 : ℕ) : ℝ) := by
    intro k
    have e : ∀ t ∈ Ioi (0 : ℝ), ‖f k t‖ =
        Real.exp (-κ * t) * t ^ k * (‖c‖ ^ (k + 1) / ((k + 1).factorial : ℝ)) := by
      intro t ht
      simp only [hf, norm_mul, norm_div, norm_pow, norm_cexp_neg_mul, Complex.norm_of_nonneg (le_of_lt ht),
        Complex.norm_natCast]
    rw [setIntegral_congr_fun measurableSet_Ioi e, integral_mul_const, laplace_nat_real hκ k, Nat.factorial_succ]
    have hk : (k.factorial : ℝ) ≠ 0 := by exact_mod_cast (Nat.factorial_pos k).ne'
    have hκ0 : κ ≠ 0 := hκ.ne'
    push_cast
    field_simp
    rw [← mul_pow]; congr 1; field_simp
  have hq : ‖c‖ / κ < 1 := (div_lt_one hκ).2 hc
  have hS : Summable fun k => ∫ t in Ioi (0 : ℝ), ‖f k t‖ := by
    simp_rw [hN]
    refine Summable.of_nonneg_of_le (fun k => by positivity) (fun k => ?_)
      ((summable_geometric_of_lt_one (by positivity) hq).mul_left (‖c‖ / κ))
    rw [← pow_succ']
    exact div_le_self (by positivity) (by norm_cast; omega)
  have hsum := integral_tsum_of_summable_integral_norm hint hS
  have hpt : ∀ t ∈ Ioi (0 : ℝ),
      ∑' k, f k t = Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t) := by
    intro t ht
    have ht0 : (t : ℂ) ≠ 0 := by exact_mod_cast (ne_of_gt ht)
    have h1 := NormedSpace.expSeries_div_hasSum_exp (c * (t : ℂ))
    rw [← Complex.exp_eq_exp_ℂ] at h1
    have h2 := (hasSum_nat_add_iff' 1).2 h1
    simp only [Finset.range_one, Finset.sum_singleton, pow_zero, Nat.factorial_zero, Nat.cast_one,
      div_one] at h2
    have h3 := h2.mul_left (Complex.exp (-(κ : ℂ) * t) / t)
    have h4 : HasSum (fun k => f k t) (Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t)) := by
      convert h3 using 1
      · funext k
        simp only [hf]
        rw [mul_pow, pow_succ (t : ℂ)]
        field_simp
      · ring
    exact h4.tsum_eq
  have hz : ‖c / (κ : ℂ)‖ < 1 := by
    rw [norm_div, Complex.norm_of_nonneg hκ.le]; exact hq
  have hlog : HasSum (fun k : ℕ => (c / κ) ^ (k + 1) / ((k + 1 : ℕ) : ℂ)) (-Complex.log (1 - c / κ)) := by
    have := (hasSum_nat_add_iff' 1).2 (Complex.hasSum_taylorSeries_neg_log hz)
    simpa using this
  rw [← setIntegral_congr_fun measurableSet_Ioi hpt, ← hsum]
  simp_rw [hI]
  exact hlog.tsum_eq

/-- ‖c‖ = κ allowed: false at c = κ = 1, where the integrand is (1 − e^{−t})/t. -/
theorem wrong_integrableOn_frullani {c : ℂ} {κ : ℝ} (hc : ‖c‖ ≤ κ) :
    IntegrableOn (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t)) (Ioi 0) := by
  have hm : AEStronglyMeasurable (fun t : ℝ => Complex.exp (-(κ : ℂ) * t) * ((Complex.exp (c * t) - 1) / t))
      (volume.restrict (Ioi 0)) := by
    refine ContinuousOn.aestronglyMeasurable ?_ measurableSet_Ioi
    refine ContinuousOn.mul (by fun_prop) (ContinuousOn.div (by fun_prop) (by fun_prop) fun t ht => ?_)
    exact_mod_cast (ne_of_gt ht)
  refine Integrable.mono' ((exp_neg_integrableOn_Ioi 0 (sub_pos.2 hc)).const_mul ‖c‖) hm ?_
  refine (ae_restrict_mem measurableSet_Ioi).mono fun t ht => ?_
  have ht' : (0 : ℝ) < t := ht
  rw [norm_mul, norm_cexp_neg_mul, norm_div, Complex.norm_of_nonneg ht'.le]
  have h1 := norm_exp_sub_one_le' (c * t)
  rw [norm_mul, Complex.norm_of_nonneg ht'.le] at h1
  have h2 : ‖Complex.exp (c * t) - 1‖ / t ≤ ‖c‖ * Real.exp (‖c‖ * t) := by
    rw [div_le_iff₀ ht']; exact h1.trans_eq (by ring)
  calc Real.exp (-κ * t) * (‖Complex.exp (c * t) - 1‖ / t) ≤ Real.exp (-κ * t) * (‖c‖ * Real.exp (‖c‖ * t)) :=
        mul_le_mul_of_nonneg_left h2 (Real.exp_pos _).le
    _ = ‖c‖ * Real.exp (-(κ - ‖c‖) * t) := by rw [mul_left_comm, ← Real.exp_add]; ring_nf

/-- κ² in place of κ − (‖β‖ + 2): false at β = 1, κ = 100, where I = 0.01005 and the bound is 2·10⁻⁴ (`check_binet_mp.py
--part=points`). -/
theorem wrong_norm_I_le {β : ℂ} {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    ‖I β κ‖ ≤ (‖β‖ ^ 2 + ‖β‖) / κ ^ 2 := by
  have ha : 0 < κ - (‖β‖ + 2) := sub_pos.2 hκ
  refine (norm_integral_le_of_norm_le ((exp_neg_integrableOn_Ioi 0 ha).const_mul (‖β‖ ^ 2 + ‖β‖))
    ((ae_restrict_mem measurableSet_Ioi).mono fun t ht => norm_exp_mul_F_le β κ ht)).trans_eq ?_
  rw [integral_const_mul, integral_exp_mul_Ioi (by linarith) 0, mul_zero, Real.exp_zero]
  field_simp

/-- without the factor β: false at β = 2, κ = 5, where the two sides differ by log(6/5) (`check_binet_mp.py
--part=points`). -/
theorem wrong_I_sub {β : ℂ} {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    I β κ - I β (κ + 1) = -Complex.log (1 - β / κ) + -Complex.log (1 - (-1) / κ) := by
  have hκ1 : ‖β‖ + 2 < κ + 1 := by linarith
  have h1 : ‖β‖ < κ := by linarith
  have h2 : ‖(-1 : ℂ)‖ < κ := by rw [norm_neg, norm_one]; linarith [norm_nonneg β]
  rw [I, I, ← integral_sub (integrableOn_F hκ) (integrableOn_F hκ1), ← frullani h1, ← frullani h2,
    ← integral_const_mul, ← integral_add (integrableOn_frullani h1) ((integrableOn_frullani h2).const_mul β)]
  refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
  have ht' : (0 : ℝ) < t := ht
  have ht0 : (t : ℂ) ≠ 0 := by exact_mod_cast ht'.ne'
  have hu : (1 : ℂ) - Complex.exp (-(t : ℂ)) ≠ 0 := by
    rw [one_sub_exp_ofReal]; exact_mod_cast (sub_pos.2 (exp_neg_lt_one ht')).ne'
  have he : Complex.exp (-((κ + 1 : ℝ) : ℂ) * t) = Complex.exp (-(κ : ℂ) * t) * Complex.exp (-(t : ℂ)) := by
    rw [← Complex.exp_add]; push_cast; ring_nf
  simp only [F, M_of_ne β ht0, E_of_ne ht0, Nn, he]
  field_simp
  ring

/-- without the factor (1 + 1/κ)^β: false by `control_step_term`, at β = 1, κ = 4. -/
theorem wrong_step_factor {β : ℂ} {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    Complex.exp (-(I β κ - I β (κ + 1))) = (1 - β * ((1 / κ : ℝ) : ℂ)) := by
  have hκ0 : 0 < κ := by linarith [norm_nonneg β]
  have hz : ‖β / (κ : ℂ)‖ < 1 := by
    rw [norm_div, Complex.norm_of_nonneg hκ0.le, div_lt_one hκ0]; linarith
  have hA : (1 : ℂ) - β / κ ≠ 0 := fun h => by
    rw [sub_eq_zero] at h; rw [← h, norm_one] at hz; exact lt_irrefl _ hz
  have eB : (1 : ℂ) - (-1) / κ = ((1 + 1 / κ : ℝ) : ℂ) := by push_cast; ring
  have hB : ((1 + 1 / κ : ℝ) : ℂ) ≠ 0 := by exact_mod_cast (by positivity : (0 : ℝ) < 1 + 1 / κ).ne'
  rw [I_sub hκ, eB, Complex.cpow_def_of_ne_zero hB,
    show -(-Complex.log (1 - β / κ) + β * -Complex.log ((1 + 1 / κ : ℝ) : ℂ)) =
      Complex.log (1 - β / κ) + Complex.log ((1 + 1 / κ : ℝ) : ℂ) * β by ring,
    Complex.exp_add, Complex.exp_log hA]
  push_cast; ring

/-- exp(I) in place of exp(−I): false at β = i, κ = 4, where g(4)² ≠ 1 (`check_binet_mp.py --part=points`). -/
theorem wrong_g_eq {β : ℂ} (hβ : β.im ≠ 0) {κ : ℝ} (hκ : ‖β‖ + 2 < κ) :
    Proposition4Rate.g β κ = Complex.exp (I β κ) := by
  set r : ℝ → ℂ := fun x => Proposition4Rate.g β x * Complex.exp (I β x) with hr
  have hstep : ∀ x, ‖β‖ + 2 < x → r x = r (x + 1) := by
    intro x hx
    have hx0 : 0 < x := by linarith [norm_nonneg β]
    simp only [hr]
    rw [Proposition4Rate.g_step hβ hx0, ← step_factor hx, mul_assoc, ← Complex.exp_add]
    congr 2; ring
  have hper : ∀ n : ℕ, r (κ + n) = r κ := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Nat.cast_succ, ← add_assoc, ← hstep (κ + n) (by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]), ih]
  have hlimI : Tendsto (fun n : ℕ => I β (κ + n)) atTop (𝓝 0) := by
    refine squeeze_zero_norm (fun n => norm_I_le (by linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)])) ?_
    have hg : Tendsto (fun n : ℕ => κ + (n : ℝ) - (‖β‖ + 2)) atTop atTop :=
      (tendsto_atTop_add_const_right _ (κ - (‖β‖ + 2)) tendsto_natCast_atTop_atTop).congr fun n => by ring
    exact tendsto_const_nhds.div_atTop hg
  have hlim : Tendsto (fun n : ℕ => r (κ + n)) atTop (𝓝 1) := by
    have := (Proposition4Rate.g_tendsto hβ (by linarith [norm_nonneg β] : 1 < κ)).mul
      ((Complex.continuous_exp.tendsto 0).comp hlimI)
    simp only [hr]
    simpa using this
  have hr1 : r κ = 1 := by
    simp_rw [hper] at hlim
    exact tendsto_nhds_unique tendsto_const_nhds hlim
  have hr1' : Proposition4Rate.g β κ * Complex.exp (I β κ) = 1 := hr1
  calc Proposition4Rate.g β κ = Proposition4Rate.g β κ * Complex.exp (I β κ) * Complex.exp (-I β κ) := by
        rw [mul_assoc, ← Complex.exp_add, add_neg_cancel, Complex.exp_zero, mul_one]
    _ = Complex.exp (-I β κ) := by rw [hr1', one_mul]

/-- radius 2R in place of R: false at β = i, R = 3π/2, since H would be analytic on the disc of radius 3π, which holds
2πi, where M ≠ 0 = E. -/
theorem wrong_hasFPowerSeriesOnBall_H (β : ℂ) {R : NNReal} (hR0 : 0 < R) (hR : (R : ℝ) < 2 * Real.pi) :
    HasFPowerSeriesOnBall (H β) (cauchyPowerSeries (H β) 0 R) 0 (2 * R) :=
  (differentiableOn_H β hR).hasFPowerSeriesOnBall hR0

/-- at 1 in place of 0: false at β = 2, where H(0) = 3 is the constant term and H(1) = 4.92 (`check_binet_mp.py
--part=points`). -/
theorem wrong_hasFPowerSeriesAt_H (β : ℂ) : HasFPowerSeriesAt (H β) (hser β) 1 := by
  have h := (hasFPowerSeriesOnBall_H β (R := 1) one_pos
    (by rw [NNReal.coe_one]; linarith [Real.pi_gt_three])).hasFPowerSeriesAt
  rwa [NNReal.coe_one] at h

/-- ε in place of 2ε: false at β = 1, ε = 1/10, where the left side is I(5.5) = 0.2007 and the right I(10.5) = 0.1001
(`check_binet_mp.py --part=points`). -/
theorem wrong_I_kap (β : ℂ) (ε : ℝ) :
    I β (Proposition4Rate.kap ε) = ∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ((ε : ℝ) : ℂ)) * H β τ := by
  rw [I]
  congr 1; funext τ
  rw [H, ← mul_assoc, ← Complex.exp_add]
  congr 2
  simp only [Proposition4Rate.kap]; push_cast; ring_nf

/-- ε^m in place of ε^(m + 1): false at β = 1, N = 1, where the difference tends to −H(0) = −1. -/
theorem wrong_watson_H (β : ℂ) (N : ℕ) :
    (fun ε : ℝ => (∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * H β τ) -
        ∑ m ∈ Finset.range N, (hser β).coeff m * Gamma (m + 1) * (ε : ℂ) ^ (m : ℂ))
      =O[𝓝[>] 0] fun ε : ℝ => ε ^ ((N : ℝ) + 1) := by
  have hb : 0 < ‖β‖ + 2 := by positivity
  have hx : ((‖β‖ : ℂ) + 2) ≠ 0 := by exact_mod_cast hb.ne'
  have hint : IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ((1 / (‖β‖ + 2) : ℝ) : ℂ)) * H β τ) (Ioi 0) := by
    refine (integrableOn_F (β := β) (κ := ‖β‖ + 2 + 1 / 2) (by linarith)).congr_fun (fun τ _ => ?_)
      measurableSet_Ioi
    rw [H, ← mul_assoc, ← Complex.exp_add]
    push_cast
    field_simp
    ring_nf
  have h := DSS.Proposition4Watson.watson (β := 1) (by simp) (hasFPowerSeriesAt_H β)
    (G := fun τ : ℝ => H β τ) (fun τ _ => by simp) (by positivity) hint N
  rw [Complex.one_re] at h
  exact h

/-- −2ε in place of 2ε: false, −2ε < 0. -/
theorem wrong_tendsto_two_mul : Tendsto (fun ε : ℝ => -2 * ε) (𝓝[>] 0) (𝓝[>] 0) := by
  refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
  · have h : Tendsto (fun ε : ℝ => 2 * ε) (𝓝 0) (𝓝 (2 * 0)) := (continuous_const.mul continuous_id).tendsto 0
    rw [mul_zero] at h
    exact h.mono_left nhdsWithin_le_nhds
  · filter_upwards [self_mem_nhdsWithin] with ε hε
    exact mul_pos two_pos (show (0 : ℝ) < ε from hε)

/-- 2ε in place of ε: false at β = 1, N = 1, where ℓ₁ = −2 and the difference is 2ε + O(ε²). -/
theorem wrong_L_asymp_succ (β : ℂ) (N : ℕ) :
    (fun ε : ℝ => -I β (Proposition4Rate.kap ε) - ∑ j ∈ Finset.range (N + 1), ell β j * (2 * ε : ℂ) ^ j)
      =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ (N + 1) := by
  have hpow : (fun ε : ℝ => (2 * ε) ^ ((N : ℝ) + 1)) =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ (N + 1) := by
    refine IsBigO.of_bound (2 ^ (N + 1)) (Eventually.of_forall fun ε => ?_)
    rw [show (N : ℝ) + 1 = ((N + 1 : ℕ) : ℝ) by push_cast; ring, Real.rpow_natCast, mul_pow, norm_mul,
      norm_pow 2, Real.norm_two]
  refine ((watson_H β N).comp_tendsto tendsto_two_mul).trans hpow |>.neg_left.congr'
    (Eventually.of_forall fun ε => ?_) EventuallyEq.rfl
  have hs : ∀ m ∈ Finset.range N, (hser β).coeff m * Gamma (m + 1) * (((2 * ε : ℝ) : ℂ)) ^ ((m : ℂ) + 1) =
      -(ell β (m + 1) * (ε : ℂ) ^ (m + 1)) := by
    intro m _
    rw [Complex.Gamma_nat_eq_factorial, show (m : ℂ) + 1 = ((m + 1 : ℕ) : ℂ) by push_cast; ring,
      Complex.cpow_natCast]
    simp only [ell]
    push_cast
    ring
  simp only [Function.comp_apply]
  rw [← I_kap, Finset.sum_congr rfl hs, Finset.sum_neg_distrib, Finset.sum_range_succ']
  simp only [ell, zero_mul, add_zero]
  ring

/-- ℓ_{j+1} in place of ℓ_j: false at β = 1, N = 1, where the difference tends to −ℓ₁ = 2. -/
theorem wrong_L_asymp (β : ℂ) (N : ℕ) :
    (fun ε : ℝ => -I β (Proposition4Rate.kap ε) - ∑ j ∈ Finset.range N, ell β (j + 1) * (ε : ℂ) ^ j)
      =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ N := by
  cases N with
  | zero =>
    have h := L_asymp_succ β 0
    simp only [zero_add, Finset.sum_range_one, ell, zero_mul, sub_zero] at h
    simp only [Finset.sum_range_zero, sub_zero]
    exact h.trans (pow_isBigO_pow (Nat.zero_le 1))
  | succ N => exact L_asymp_succ β N

/-- exp(I) in place of exp(−I): false at β = i, where I(κ) = (β² + β)/(2κ) + O(κ⁻²) is small and not 0, so exp(2I) ≠ 1.
-/
theorem wrong_Q_eventually {β : ℂ} (hβ : β.im ≠ 0) :
    (fun ε : ℝ => Proposition4Rate.Q β ε) =ᶠ[𝓝[>] (0 : ℝ)]
      fun ε => Complex.exp (I β (Proposition4Rate.kap ε)) := by
  have h0 : (0 : ℝ) < 1 / (2 * ‖β‖ + 3) := by positivity
  filter_upwards [Ioo_mem_nhdsGT h0] with ε hε
  have h1 : 2 * ‖β‖ + 3 < 1 / ε := (lt_one_div (by positivity) hε.1).2 hε.2
  rw [Proposition4Rate.Q_eq hβ hε.1, g_eq hβ]
  simp only [Proposition4Rate.kap]
  linarith

/-- ℓ in place of its exponential b: false at β = i, N = 1, where Q tends to 1 and ℓ₀ = 0. -/
theorem wrong_Q_asymp {β : ℂ} (hβ : β.im ≠ 0) (N : ℕ) :
    (fun ε : ℝ => Proposition4Rate.Q β ε - ∑ j ∈ Finset.range N, ell β j * (ε : ℂ) ^ j)
      =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ N := by
  refine (exp_asymp (L := fun ε => -I β (Proposition4Rate.kap ε)) (ℓ := ell β) rfl (L_asymp β) N).congr'
    ?_ EventuallyEq.rfl
  filter_upwards [Q_eventually hβ] with ε hε
  rw [hε]
  rfl

/-- 0 in place of 1: false at every β. -/
theorem wrong_bcoef_zero (β : ℂ) : bcoef β 0 = 0 := by
  simp [bcoef, pexp]

/-- without the factor 1/2: false at β = 1, where H(0) = F(0) = 1. -/
theorem wrong_hser_coeff_zero (β : ℂ) : (hser β).coeff 0 = β ^ 2 + β := by
  have h := (hasFPowerSeriesAt_H β).coeff_zero 1
  rw [FormalMultilinearSeries.coeff, h, H, F_zero]
  simp

/-- −β(β + 1)/2: false by `control_b1`, at β = i. -/
theorem wrong_bcoef_one (β : ℂ) : bcoef β 1 = -(β * (β + 1)) / 2 := by
  simp only [bcoef, pexp, Finset.sum_range_succ, Finset.sum_range_zero, zero_add, pow_zero, pow_one,
    PowerSeries.coeff_one, PowerSeries.coeff_mk, Nat.factorial, Nat.cast_one, div_one]
  simp only [ell, hser_coeff_zero]
  norm_num
  ring

/-- 2R in place of R/2: false at β = i, R = 3π/2, since H_m = −ℓ_{m+1}/(2^{m+1}m!) would make H's Taylor series converge
on the disc of radius 6π, while H is unbounded near 2πi. -/
theorem wrong_norm_ell_le (β : ℂ) {R : NNReal} (hR0 : 0 < R) (hR : (R : ℝ) < 2 * Real.pi) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ j, ‖ell β j‖ ≤ C * j.factorial / ((R : ℝ) * 2) ^ j := by
  have hRr : (0 : ℝ) < R := hR0
  have hRne : (R : ℝ) ≠ 0 := hRr.ne'
  have heq : hser β = cauchyPowerSeries (H β) 0 R :=
    (hasFPowerSeriesAt_H β).eq_formalMultilinearSeries (hasFPowerSeriesOnBall_H β hR0 hR).hasFPowerSeriesAt
  set K := max ((2 * Real.pi)⁻¹ * ∫ θ : ℝ in 0..2 * Real.pi, ‖H β (circleMap 0 R θ)‖) 0 with hK
  have hK0 : 0 ≤ K := le_max_right _ _
  have hc : ∀ m, ‖(hser β).coeff m‖ ≤ K * ((R : ℝ)⁻¹) ^ m := by
    intro m
    rw [← FormalMultilinearSeries.norm_apply_eq_norm_coef, heq]
    refine (norm_cauchyPowerSeries_le _ _ _ m).trans ?_
    rw [abs_of_pos hRr]
    gcongr
    exact le_max_left _ _
  refine ⟨K * R, by positivity, fun j => ?_⟩
  cases j with
  | zero => simp [ell]; positivity
  | succ m =>
    have hf : (m.factorial : ℝ) ≤ ((m + 1).factorial : ℝ) := by
      exact_mod_cast Nat.factorial_le (Nat.le_succ m)
    calc ‖ell β (m + 1)‖ = ‖(hser β).coeff m‖ * m.factorial * 2 ^ (m + 1) := by
          simp [ell, norm_neg, norm_pow]
      _ ≤ K * ((R : ℝ)⁻¹) ^ m * (m + 1).factorial * 2 ^ (m + 1) := by
          gcongr
          · exact hc m
      _ = K * R * (m + 1).factorial / ((R : ℝ) / 2) ^ (m + 1) := by
          rw [inv_pow, div_pow]
          field_simp
          ring

/-- r = 0 allowed: false at β = i, r = 0, where D · 1!/0 = 0 in Lean and b₁ = 1 − i (`bcoef_one`). -/
theorem wrong_bcoef_bound (β : ℂ) {r : ℝ} (hr : 0 ≤ r) (hrπ : r < Real.pi) :
    ∃ D : ℝ, ∀ j, ‖bcoef β j‖ ≤ D * j.factorial / r ^ j := by
  set R : NNReal := ⟨r + Real.pi, by positivity⟩
  have hR0 : 0 < R := by
    change (0 : ℝ) < r + Real.pi
    positivity
  obtain ⟨C, hC, hℓ⟩ := norm_ell_le β hR0 (show r + Real.pi < 2 * Real.pi by linarith)
  exact ⟨_, pexp_bound hC hr (show r < (r + Real.pi) / 2 by linarith) hℓ⟩

/-- −β(β + 1)/2: false by `control_b1`, at β = i. -/
theorem wrong_binet {β : ℂ} (hβ : β.im ≠ 0) :
    bcoef β 0 = 1 ∧ bcoef β 1 = -(β * (β + 1)) / 2 ∧
      (∀ N : ℕ, (fun ε : ℝ => Proposition4Rate.Q β ε - ∑ j ∈ Finset.range N, bcoef β j * (ε : ℂ) ^ j)
          =O[𝓝[>] (0 : ℝ)] fun ε : ℝ => ε ^ N) ∧
      ∀ r : ℝ, 0 < r → r < Real.pi → ∃ D : ℝ, ∀ j, ‖bcoef β j‖ ≤ D * j.factorial / r ^ j :=
  ⟨bcoef_zero β, bcoef_one β, Q_asymp hβ, fun _ hr hrπ => bcoef_bound β hr hrπ⟩

end DSS.Proposition4Binet

end
