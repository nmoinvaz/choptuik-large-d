import DSS.Proposition4Euler

/-!
# Proposition 4 of the math paper, step (ii): Watson's lemma (#1135, FORMAL.md row 8)

Γ is `Complex.Gamma`, every power of a complex number is Mathlib's principal `cpow`, and H_m = `p.coeff m` are the
coefficients of a power series p of H at 0. This file proves:

1. the Laplace transform of a power: ∫₀^∞ e^{−τ/ε}τ^{a−1} dτ = ε^aΓ(a) for Re a > 0 and ε > 0, with the integrand
   integrable (`laplace_cpow`, `integrableOn_laplace_cpow`; for real a, `laplace_rpow`);
2. Watson's lemma: if H has a power series p at 0, Re β > 0, G = τ^{β−1}H on τ > 0, and e^{−τ/ε₀}G is integrable on
   τ > 0 for one ε₀ > 0, then for every N, ∫₀^∞ e^{−τ/ε}G dτ − Σ_{m<N} H_mΓ(m + β)ε^{m+β} = O(ε^{N + Re β}) as
   ε → 0⁺ (`watson`). The remainder is split at a radius δ within which ‖H − Σ_{m<N} H_mτ^m‖ ≤ cτ^N
   (`local_bound`, `rem_bound`); past δ, e^{−τ/ε} ≤ e^{−δ(1/ε − 1/ε₀)}e^{−τ/ε₀} (`exp_split`), and e^{−δ/ε} is
   O(ε^p) for every p (`exp_neg_div_le`);
3. the hypotheses for the proposition's G, with z = x², 0 < x < 1, β = (2 + s)/2 and Re β > 0: Euler's integrand is
   integrable on (0, 1] (`integrableOn_eul`), so e^{−τ/ε}G is integrable on τ > 0 whenever Re β < κ
   (`integrableOn_tauI`, `integrableOn_G`), which holds for 0 < ε ≤ 1/(2 + |Re s|) (`exists_eps0`); and H = `Hg` is
   analytic at 0 (`analyticAt_Hg`, from `Proposition4.branch`);
4. step (ii): 2∫₀^∞ e^{−τ/ε}G dτ = 2Σ_{m<N} H_mΓ(m + β)ε^{m+β} + O(ε^{N + Re β}) for every N (`step_ii`), and with
   step (i), y = x P(κ)(2Σ_{m<N} H_mΓ(m + β)ε^{m+β} + R(ε)) for small ε > 0 with R = O(ε^{N + Re β}) (`y_watson`);
5. controls, false statements proved false: the Laplace transform of τ^{a−1} is not ε^{a−1}Γ(a) (`control_laplace`,
   at a = 1, ε = 2); the remainder is not O(ε^{N + Re β + 1}) in general (`control_rate`, at β = 1, H = G = 1,
   N = 0, where the integral is ε); e^{−δ/ε} ≤ ε^p fails at δ = 0 (`control_delta`).

The paper bounds |G| ≤ Ce^τ on τ > 0 (s = iμω); here the integrability of e^{−τ/ε₀}G for one ε₀ takes the place of
that bound, and it holds for every s with Re β > 0.

Not proved here: step (v). Binet's series of step (iv) is in `DSS/Proposition4Binet.lean`. Darboux's theorem
(step (iii)), which gives the growth of the H_m from the singularities τ₀ and τ₋₁, is in `DSS/DarbouxH.lean`.
-/

open Complex Filter Topology Set MeasureTheory Asymptotics

noncomputable section

namespace DSS.Proposition4Watson

open DSS.Proposition4 (w Hg q q_zero differentiableAt_Hg branch)
open DSS.Proposition4Euler (eul tauI G G_eq_Hg y_tau P tauI_kap subst_pt image_f hasDerivAt_f injOn_f
  binom_hasSum A summable_A)
open DSS.Proposition4Rate (kap)

/-! ## 1. The Laplace transform of a power -/

lemma laplace_cpow {a : ℂ} (ha : 0 < a.re) {ε : ℝ} (hε : 0 < ε) :
    ∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * (τ : ℂ) ^ (a - 1) = (ε : ℂ) ^ a * Gamma a := by
  have h := Complex.integral_cpow_mul_exp_neg_mul_Ioi ha (inv_pos.2 hε)
  have h1 : (1 / ((ε⁻¹ : ℝ) : ℂ)) = ε := by push_cast; rw [one_div, inv_inv]
  rw [h1] at h
  rw [← h]
  refine setIntegral_congr_fun measurableSet_Ioi (fun τ _ => ?_)
  rw [mul_comm]; congr 2; push_cast; ring

lemma cpow_ofReal_ne_zero {ε : ℝ} (hε : 0 < ε) (a : ℂ) : (ε : ℂ) ^ a ≠ 0 := by
  rw [cpow_def_of_ne_zero (by exact_mod_cast hε.ne')]; exact Complex.exp_ne_zero _

lemma integrableOn_laplace_cpow {a : ℂ} (ha : 0 < a.re) {ε : ℝ} (hε : 0 < ε) :
    IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ε) * (τ : ℂ) ^ (a - 1)) (Ioi 0) := by
  refine Integrable.of_integral_ne_zero ?_
  rw [laplace_cpow ha hε]
  exact mul_ne_zero (cpow_ofReal_ne_zero hε a) (Gamma_ne_zero_of_re_pos ha)

lemma laplace_rpow {a : ℝ} (ha : 0 < a) {ε : ℝ} (hε : 0 < ε) :
    ∫ τ in Ioi (0 : ℝ), Real.exp (-τ / ε) * τ ^ (a - 1) = ε ^ a * Real.Gamma a := by
  have h := Real.integral_rpow_mul_exp_neg_mul_Ioi ha (inv_pos.2 hε)
  rw [one_div, inv_inv] at h
  rw [← h]
  refine setIntegral_congr_fun measurableSet_Ioi (fun τ _ => ?_)
  rw [mul_comm]; congr 2; ring

lemma integrableOn_laplace_rpow {a : ℝ} (ha : 0 < a) {ε : ℝ} (hε : 0 < ε) :
    IntegrableOn (fun τ : ℝ => Real.exp (-τ / ε) * τ ^ (a - 1)) (Ioi 0) := by
  refine Integrable.of_integral_ne_zero ?_
  rw [laplace_rpow ha hε]
  exact mul_ne_zero (Real.rpow_pos_of_pos hε a).ne' (Real.Gamma_pos_of_pos ha).ne'

lemma exp_neg_div_le {δ : ℝ} (hδ : 0 < δ) (p : ℝ) :
    ∀ᶠ ε in 𝓝[>] (0 : ℝ), Real.exp (-δ / ε) ≤ ε ^ p := by
  have h := (tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero p δ hδ).comp tendsto_inv_nhdsGT_zero
  filter_upwards [h.eventually (gt_mem_nhds one_pos), self_mem_nhdsWithin] with ε hε hε0
  have hε0' : 0 < ε := hε0
  simp only [Function.comp] at hε
  rw [Real.inv_rpow hε0'.le] at hε
  have hp := Real.rpow_pos_of_pos hε0' p
  have := mul_lt_mul_of_pos_left hε hp
  rw [← mul_assoc, mul_inv_cancel₀ hp.ne', one_mul, mul_one] at this
  rw [show -δ / ε = -δ * ε⁻¹ by ring]
  exact this.le

/-! ## 2. Watson's lemma -/

lemma norm_exp_div (τ ε : ℝ) : ‖Complex.exp (-(τ : ℂ) / ε)‖ = Real.exp (-τ / ε) := by
  rw [show -(τ : ℂ) / ε = ((-τ / ε : ℝ) : ℂ) by push_cast; ring, Complex.norm_exp_ofReal]

/-- The partial sum `∑_{m<N} H_m y^m` of a power series. -/
def psum (p : FormalMultilinearSeries ℂ ℂ ℂ) (N : ℕ) (y : ℂ) : ℂ :=
  ∑ m ∈ Finset.range N, p.coeff m * y ^ m

lemma partialSum_eq (p : FormalMultilinearSeries ℂ ℂ ℂ) (N : ℕ) (y : ℂ) :
    p.partialSum N y = psum p N y := by
  simp only [FormalMultilinearSeries.partialSum, psum, FormalMultilinearSeries.apply_eq_pow_smul_coeff,
    smul_eq_mul, mul_comm]

lemma local_bound {H : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ} (hH : HasFPowerSeriesAt H p 0) (N : ℕ) :
    ∃ c > 0, ∃ δ > 0, ∀ y : ℂ, ‖y‖ < δ → ‖H y - psum p N y‖ ≤ c * ‖y‖ ^ N := by
  obtain ⟨c, hc, hw⟩ := (hH.isBigO_sub_partialSum_pow N).exists_pos
  obtain ⟨δ, hδ, h⟩ := Metric.eventually_nhds_iff.1 hw.bound
  refine ⟨c, hc, δ, hδ, fun y hy => ?_⟩
  have := h (y := y) (by rwa [dist_zero_right])
  rwa [zero_add, partialSum_eq, Real.norm_of_nonneg (by positivity)] at this

lemma rem_bound {β : ℂ} {H : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ}
    (hH : HasFPowerSeriesAt H p 0) {G : ℝ → ℂ} (hG : ∀ τ : ℝ, 0 < τ → G τ = (τ : ℂ) ^ (β - 1) * H τ)
    (N : ℕ) :
    ∃ K > 0, ∃ δ > 0, ∀ τ : ℝ, 0 < τ →
      (τ < δ → ‖G τ - (τ : ℂ) ^ (β - 1) * psum p N τ‖ ≤ K * τ ^ ((N : ℝ) + β.re - 1)) ∧
      (δ ≤ τ → ‖(τ : ℂ) ^ (β - 1) * psum p N τ‖ ≤ K * τ ^ ((N : ℝ) + β.re - 1)) := by
  obtain ⟨c, hc, δ, hδ, hloc⟩ := local_bound hH N
  set K₂ := ∑ m ∈ Finset.range N, ‖p.coeff m‖ / δ ^ (N - m) with hK₂_def
  have hK₂ : 0 ≤ K₂ := Finset.sum_nonneg (fun m _ => by positivity)
  have hexp : ∀ τ : ℝ, 0 < τ → ∀ C : ℝ, τ ^ (β.re - 1) * (C * τ ^ N) = C * τ ^ ((N : ℝ) + β.re - 1) := by
    intro τ hτ C
    rw [show ((N : ℝ) + β.re - 1) = (β.re - 1) + N by ring, Real.rpow_add hτ, Real.rpow_natCast]
    ring
  refine ⟨c + K₂, by linarith, δ, hδ, fun τ hτ => ⟨fun hlt => ?_, fun hge => ?_⟩⟩
  · have hn : ‖(τ : ℂ)‖ = τ := by rw [Complex.norm_real, Real.norm_of_nonneg hτ.le]
    have h1 := hloc τ (by rw [hn]; exact hlt)
    rw [hn] at h1
    rw [hG τ hτ, ← mul_sub, norm_mul, norm_cpow_eq_rpow_re_of_pos hτ, Complex.sub_re, Complex.one_re]
    calc τ ^ (β.re - 1) * ‖H τ - psum p N τ‖ ≤ τ ^ (β.re - 1) * (c * τ ^ N) :=
          mul_le_mul_of_nonneg_left h1 (by positivity)
      _ = c * τ ^ ((N : ℝ) + β.re - 1) := hexp τ hτ c
      _ ≤ (c + K₂) * τ ^ ((N : ℝ) + β.re - 1) :=
          mul_le_mul_of_nonneg_right (by linarith) (by positivity)
  · have hn : ‖(τ : ℂ)‖ = τ := by rw [Complex.norm_real, Real.norm_of_nonneg hτ.le]
    have hps : ‖psum p N τ‖ ≤ K₂ * τ ^ N := by
      calc ‖psum p N τ‖ ≤ ∑ m ∈ Finset.range N, ‖p.coeff m * (τ : ℂ) ^ m‖ := norm_sum_le _ _
        _ = ∑ m ∈ Finset.range N, ‖p.coeff m‖ * τ ^ m := by
            refine Finset.sum_congr rfl (fun m _ => ?_)
            rw [norm_mul, norm_pow, hn]
        _ ≤ ∑ m ∈ Finset.range N, ‖p.coeff m‖ / δ ^ (N - m) * τ ^ N := by
            refine Finset.sum_le_sum (fun m hm => ?_)
            have hm' : m ≤ N := (Finset.mem_range.1 hm).le
            have hpow : τ ^ m ≤ τ ^ N / δ ^ (N - m) := by
              rw [le_div_iff₀ (pow_pos hδ _)]
              calc τ ^ m * δ ^ (N - m) ≤ τ ^ m * τ ^ (N - m) :=
                    mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hδ.le hge _) (by positivity)
                _ = τ ^ N := by rw [← pow_add, Nat.add_sub_of_le hm']
            calc ‖p.coeff m‖ * τ ^ m ≤ ‖p.coeff m‖ * (τ ^ N / δ ^ (N - m)) :=
                  mul_le_mul_of_nonneg_left hpow (norm_nonneg _)
              _ = ‖p.coeff m‖ / δ ^ (N - m) * τ ^ N := by ring
        _ = K₂ * τ ^ N := by rw [hK₂_def, Finset.sum_mul]
    rw [norm_mul, norm_cpow_eq_rpow_re_of_pos hτ, Complex.sub_re, Complex.one_re]
    calc τ ^ (β.re - 1) * ‖psum p N τ‖ ≤ τ ^ (β.re - 1) * (K₂ * τ ^ N) :=
          mul_le_mul_of_nonneg_left hps (by positivity)
      _ = K₂ * τ ^ ((N : ℝ) + β.re - 1) := hexp τ hτ K₂
      _ ≤ (c + K₂) * τ ^ ((N : ℝ) + β.re - 1) :=
          mul_le_mul_of_nonneg_right (by linarith) (by positivity)

lemma exp_split {ε ε₀ δ τ : ℝ} (hε : 0 < ε) (hle : ε ≤ ε₀) (hδτ : δ ≤ τ) :
    Real.exp (-τ / ε) ≤ Real.exp (-δ * (1 / ε - 1 / ε₀)) * Real.exp (-τ / ε₀) := by
  have hd : 0 ≤ 1 / ε - 1 / ε₀ := sub_nonneg.2 (one_div_le_one_div_of_le hε hle)
  rw [← Real.exp_add, Real.exp_le_exp, ← sub_nonpos]
  have h : -τ / ε - (-δ * (1 / ε - 1 / ε₀) + -τ / ε₀) = -((τ - δ) * (1 / ε - 1 / ε₀)) := by ring
  rw [h]
  exact neg_nonpos.2 (mul_nonneg (sub_nonneg.2 hδτ) hd)

lemma integrableOn_shift {G : ℝ → ℂ} {ε₀ ε : ℝ} (hε : 0 < ε) (hle : ε ≤ ε₀)
    (hint : IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ε₀) * G τ) (Ioi 0)) :
    IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ε) * G τ) (Ioi 0) := by
  have hε₀ : 0 < ε₀ := hε.trans_le hle
  have hd : 0 ≤ 1 / ε - 1 / ε₀ := sub_nonneg.2 (one_div_le_one_div_of_le hε hle)
  have h := Integrable.bdd_mul (c := 1) (f := fun τ : ℝ => Complex.exp ((-(τ * (1 / ε - 1 / ε₀)) : ℝ)))
    hint (Continuous.aestronglyMeasurable (by fun_prop)) ?_
  · refine IntegrableOn.congr_fun h (fun τ _ => ?_) measurableSet_Ioi
    have h1 : (ε : ℂ) ≠ 0 := by exact_mod_cast hε.ne'
    have h2 : (ε₀ : ℂ) ≠ 0 := by exact_mod_cast hε₀.ne'
    rw [← mul_assoc, ← Complex.exp_add]
    congr 2
    push_cast
    field_simp
    ring
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with τ hτ
    rw [Complex.norm_exp_ofReal, Real.exp_le_one_iff]
    exact neg_nonpos.2 (mul_nonneg (le_of_lt hτ) hd)

lemma laplace_poly {β : ℂ} (hβ : 0 < β.re) (p : FormalMultilinearSeries ℂ ℂ ℂ) (N : ℕ) {ε : ℝ}
    (hε : 0 < ε) :
    IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ε) * ((τ : ℂ) ^ (β - 1) * psum p N τ)) (Ioi 0) ∧
    ∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * ((τ : ℂ) ^ (β - 1) * psum p N τ) =
      ∑ m ∈ Finset.range N, p.coeff m * Gamma (m + β) * (ε : ℂ) ^ (m + β) := by
  have hre : ∀ m : ℕ, 0 < ((m : ℂ) + β).re := fun m => by
    rw [Complex.add_re, Complex.natCast_re]; exact add_pos_of_nonneg_of_pos (Nat.cast_nonneg m) hβ
  have heq : EqOn (fun τ : ℝ => Complex.exp (-τ / ε) * ((τ : ℂ) ^ (β - 1) * psum p N τ))
      (fun τ : ℝ => ∑ m ∈ Finset.range N,
        p.coeff m * (Complex.exp (-τ / ε) * (τ : ℂ) ^ (((m : ℂ) + β) - 1))) (Ioi 0) := by
    intro τ hτ
    have hτ0 : (τ : ℂ) ≠ 0 := by exact_mod_cast (ne_of_gt hτ)
    simp only [psum, Finset.mul_sum]
    refine Finset.sum_congr rfl (fun m _ => ?_)
    rw [show ((m : ℂ) + β) - 1 = (β - 1) + m by ring, cpow_add _ _ hτ0, cpow_natCast]
    ring
  have hint : ∀ m ∈ Finset.range N, IntegrableOn
      (fun τ : ℝ => p.coeff m * (Complex.exp (-τ / ε) * (τ : ℂ) ^ (((m : ℂ) + β) - 1))) (Ioi 0) :=
    fun m _ => (integrableOn_laplace_cpow (hre m) hε).const_mul _
  have hsum := integrable_finsetSum (Finset.range N) hint
  refine ⟨IntegrableOn.congr_fun hsum heq.symm measurableSet_Ioi, ?_⟩
  rw [setIntegral_congr_fun measurableSet_Ioi heq, integral_finsetSum _ hint]
  refine Finset.sum_congr rfl (fun m _ => ?_)
  rw [integral_const_mul, laplace_cpow (hre m) hε]
  ring

/-- Watson's lemma (step (ii)): for `G τ = τ^(β-1) H τ` with `H` analytic at 0, `Re β > 0`, and
`e^{-τ/ε₀} G` integrable on `τ > 0`, the Laplace integral has the asymptotic series
`∑ H_m Γ(m+β) ε^(m+β)` with remainder `O(ε^(N + Re β))` as `ε → 0⁺`. -/
theorem watson {β : ℂ} (hβ : 0 < β.re) {H : ℂ → ℂ} {p : FormalMultilinearSeries ℂ ℂ ℂ}
    (hH : HasFPowerSeriesAt H p 0) {G : ℝ → ℂ} (hG : ∀ τ : ℝ, 0 < τ → G τ = (τ : ℂ) ^ (β - 1) * H τ)
    {ε₀ : ℝ} (hε₀ : 0 < ε₀) (hint : IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ε₀) * G τ) (Ioi 0))
    (N : ℕ) :
    (fun ε : ℝ => (∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * G τ) -
        ∑ m ∈ Finset.range N, p.coeff m * Gamma (m + β) * (ε : ℂ) ^ (m + β))
      =O[𝓝[>] 0] fun ε : ℝ => ε ^ ((N : ℝ) + β.re) := by
  obtain ⟨K, hK, δ, hδ, hb⟩ := rem_bound hH hG N
  have ha : 0 < (N : ℝ) + β.re := add_pos_of_nonneg_of_pos (Nat.cast_nonneg N) hβ
  obtain ⟨L, hL_def⟩ : ∃ L, ∫ τ in Ioi (0 : ℝ), ‖Complex.exp (-τ / ε₀) * G τ‖ = L := ⟨_, rfl⟩
  have hL : 0 ≤ L := hL_def ▸ integral_nonneg (fun _ => norm_nonneg _)
  refine IsBigO.of_bound (K * Real.Gamma ((N : ℝ) + β.re) + Real.exp (δ / ε₀) * L) ?_
  filter_upwards [Ioo_mem_nhdsGT hε₀, exp_neg_div_le hδ ((N : ℝ) + β.re)] with ε hε hexp
  obtain ⟨hε, hle⟩ := hε
  have hIG := integrableOn_shift hε hle.le hint
  obtain ⟨hIP, hSP⟩ := laplace_poly hβ p N hε
  rw [← hSP, ← integral_sub hIG hIP, Real.norm_of_nonneg (Real.rpow_nonneg hε.le _)]
  have hB1 : IntegrableOn (fun τ : ℝ => K * (Real.exp (-τ / ε) * τ ^ ((N : ℝ) + β.re - 1))) (Ioi 0) :=
    (integrableOn_laplace_rpow ha hε).const_mul K
  have hB2 : IntegrableOn
      (fun τ : ℝ => Real.exp (-δ * (1 / ε - 1 / ε₀)) * ‖Complex.exp (-τ / ε₀) * G τ‖) (Ioi 0) :=
    hint.norm.const_mul _
  refine (norm_integral_le_of_norm_le (g := fun τ : ℝ => K * (Real.exp (-τ / ε) * τ ^ ((N : ℝ) + β.re - 1)) +
      Real.exp (-δ * (1 / ε - 1 / ε₀)) * ‖Complex.exp (-τ / ε₀) * G τ‖) (hB1.add hB2) ?_).trans ?_
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with τ hτ
    have hτ' : (0 : ℝ) < τ := hτ
    rw [← mul_sub, norm_mul, norm_exp_div]
    by_cases hτδ : τ < δ
    · have h1 := (hb τ hτ').1 hτδ
      have h2 : 0 ≤ Real.exp (-δ * (1 / ε - 1 / ε₀)) * ‖Complex.exp (-τ / ε₀) * G τ‖ := by positivity
      calc Real.exp (-τ / ε) * ‖G τ - (τ : ℂ) ^ (β - 1) * psum p N τ‖
          ≤ Real.exp (-τ / ε) * (K * τ ^ ((N : ℝ) + β.re - 1)) :=
            mul_le_mul_of_nonneg_left h1 (Real.exp_pos _).le
        _ = K * (Real.exp (-τ / ε) * τ ^ ((N : ℝ) + β.re - 1)) := by ring
        _ ≤ _ := le_add_of_nonneg_right h2
    · replace hτδ := not_lt.1 hτδ
      have h1 := (hb τ hτ').2 hτδ
      have hs := exp_split hε hle.le hτδ
      have hG1 : Real.exp (-τ / ε) * ‖G τ‖ ≤
          Real.exp (-δ * (1 / ε - 1 / ε₀)) * ‖Complex.exp (-τ / ε₀) * G τ‖ := by
        rw [norm_mul, norm_exp_div, ← mul_assoc]
        exact mul_le_mul_of_nonneg_right hs (norm_nonneg _)
      have hP1 : Real.exp (-τ / ε) * ‖(τ : ℂ) ^ (β - 1) * psum p N τ‖ ≤
          K * (Real.exp (-τ / ε) * τ ^ ((N : ℝ) + β.re - 1)) := by
        calc Real.exp (-τ / ε) * ‖(τ : ℂ) ^ (β - 1) * psum p N τ‖
            ≤ Real.exp (-τ / ε) * (K * τ ^ ((N : ℝ) + β.re - 1)) :=
              mul_le_mul_of_nonneg_left h1 (Real.exp_pos _).le
          _ = K * (Real.exp (-τ / ε) * τ ^ ((N : ℝ) + β.re - 1)) := by ring
      calc Real.exp (-τ / ε) * ‖G τ - (τ : ℂ) ^ (β - 1) * psum p N τ‖
          ≤ Real.exp (-τ / ε) * (‖G τ‖ + ‖(τ : ℂ) ^ (β - 1) * psum p N τ‖) :=
            mul_le_mul_of_nonneg_left (norm_sub_le _ _) (Real.exp_pos _).le
        _ = Real.exp (-τ / ε) * ‖G τ‖ + Real.exp (-τ / ε) * ‖(τ : ℂ) ^ (β - 1) * psum p N τ‖ := by ring
        _ ≤ _ := by linarith
  · rw [integral_add hB1 hB2, integral_const_mul, integral_const_mul, laplace_rpow ha hε, hL_def]
    have he : Real.exp (-δ * (1 / ε - 1 / ε₀)) = Real.exp (δ / ε₀) * Real.exp (-δ / ε) := by
      rw [← Real.exp_add]; congr 1; ring
    rw [he]
    have h3 := mul_le_mul_of_nonneg_left hexp (mul_nonneg (Real.exp_pos (δ / ε₀)).le hL)
    nlinarith [h3]

/-! ## 3. The hypotheses for the proposition's G, and step (ii) -/

lemma integrableOn_eul {a b c z : ℂ} (hz : ‖z‖ < 1) (hb : 0 < b.re) (hcb : 0 < (c - b).re) :
    IntegrableOn (eul a b c z) (Ioc 0 1) := by
  have hg : IntegrableOn (fun t : ℝ => (t : ℂ) ^ (b - 1) * (1 - (t : ℂ)) ^ (c - b - 1)) (Ioc 0 1) :=
    (intervalIntegrable_iff_integrableOn_Ioc_of_le zero_le_one).1 (betaIntegral_convergent hb hcb)
  have hM := summable_A a (norm_nonneg z) hz
  show IntegrableOn (fun t : ℝ => ((t : ℂ) ^ (b - 1) * (1 - (t : ℂ)) ^ (c - b - 1)) * (1 - z * t) ^ (-a))
    (Ioc 0 1)
  refine Integrable.mul_bdd (c := ∑' n, ‖A a n‖ * ‖z‖ ^ n) hg
    (((by fun_prop : Measurable fun t : ℝ => 1 - z * (t : ℂ)).pow_const (-a)).aestronglyMeasurable) ?_
  refine (ae_restrict_iff' measurableSet_Ioc).2 (Eventually.of_forall fun t ht => ?_)
  have ht1 : ‖(t : ℂ)‖ ≤ 1 := by
    rw [Complex.norm_real, Real.norm_eq_abs, abs_of_pos ht.1]; exact ht.2
  have hzt1 : ‖z‖ * ‖(t : ℂ)‖ ≤ ‖z‖ := mul_le_of_le_one_right (norm_nonneg z) ht1
  have hzt : ‖z * t‖ < 1 := by rw [norm_mul]; exact hzt1.trans_lt hz
  refine (binom_hasSum a hzt).norm_le_of_bounded hM.hasSum (fun n => ?_)
  rw [norm_mul, norm_pow, norm_mul]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hzt1 n) (norm_nonneg _)

lemma integrableOn_tauI {a b c z : ℂ} (hz : ‖z‖ < 1) (hb : 0 < b.re) (hcb : 0 < (c - b).re) :
    IntegrableOn (tauI a b c z) (Ioi 0) := by
  have h := (integrableOn_eul (a := a) hz hb hcb).mono_set Ioo_subset_Ioc_self
  rw [← image_f, integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi
    (fun τ _ => (hasDerivAt_f τ).hasDerivWithinAt) injOn_f] at h
  refine IntegrableOn.congr_fun (h.const_mul (1 / 2 : ℂ)) (fun τ _ => ?_) measurableSet_Ioi
  simp only [subst_pt]
  ring

lemma integrableOn_G {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) {ε : ℝ} (hβ : 0 < ((2 + s) / 2).re)
    (hκ : ((2 + s) / 2).re < kap ε) :
    IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ε) * G x s τ) (Ioi 0) := by
  have hz : ‖(x : ℂ) ^ 2‖ < 1 := by
    rw [norm_pow, Complex.norm_real, Real.norm_eq_abs, abs_of_pos h0]; nlinarith
  have hcb : 0 < ((kap ε : ℂ) - (2 + s) / 2).re := by rw [sub_re, ofReal_re]; linarith
  exact IntegrableOn.congr_fun (integrableOn_tauI (a := (1 + s) / 2) hz hβ hcb)
    (fun τ _ => tauI_kap x s ε τ) measurableSet_Ioi

lemma re_beta (s : ℂ) : ((2 + s) / 2).re = 1 + s.re / 2 := by
  rw [Complex.div_ofNat_re, Complex.add_re]; norm_num; ring

lemma exists_eps0 (s : ℂ) : ∃ ε₀ > 0, ∀ ε : ℝ, 0 < ε → ε ≤ ε₀ → ((2 + s) / 2).re < kap ε := by
  refine ⟨1 / (2 + |s.re|), by positivity, fun ε hε hle => ?_⟩
  rw [le_div_iff₀ (by positivity)] at hle
  have h1 : 2 + |s.re| ≤ 1 / ε := by rw [le_div_iff₀ hε]; linarith
  rw [re_beta, kap]
  linarith [le_abs_self s.re]

lemma analyticAt_Hg {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) : AnalyticAt ℂ (Hg x s) 0 := by
  obtain ⟨hU, -, -, -, -⟩ := branch h0 h1 s
  have hw0 : w x 0 = 1 := by simp [w]
  have h0U : (0 : ℂ) ∈ DSS.Proposition4.U x := by
    refine ⟨?_, ?_⟩
    · rw [q_zero, mem_slitPlane_iff]; left; norm_num
    · rw [hw0]; exact one_mem_slitPlane
  exact Complex.analyticAt_iff_eventually_differentiableAt.2
    (Filter.mem_of_superset (hU.mem_nhds h0U) (fun t ht => differentiableAt_Hg x s ht.1 ht.2))

/-- Step (ii): H = τ^{1−β}G (`Hg`) has a power series at 0, and Watson's lemma gives
2∫₀^∞ e^{−τ/ε}G dτ = 2Σ_{m<N} H_m Γ(m + β) ε^{m+β} + O(ε^{N + Re β}) as ε → 0⁺, for every N. -/
theorem step_ii {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) (hβ : 0 < ((2 + s) / 2).re) :
    ∃ p : FormalMultilinearSeries ℂ ℂ ℂ, HasFPowerSeriesAt (Hg x s) p 0 ∧ ∀ N : ℕ,
      (fun ε : ℝ => 2 * (∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * G x s τ) -
          2 * ∑ m ∈ Finset.range N, p.coeff m * Gamma (m + (2 + s) / 2) * (ε : ℂ) ^ (m + (2 + s) / 2))
        =O[𝓝[>] 0] fun ε : ℝ => ε ^ ((N : ℝ) + ((2 + s) / 2).re) := by
  obtain ⟨p, hp⟩ := analyticAt_Hg h0 h1 s
  obtain ⟨ε₀, hε₀, hκ⟩ := exists_eps0 s
  have hint := integrableOn_G h0 h1 s hβ (hκ ε₀ hε₀ le_rfl)
  have hG : ∀ τ : ℝ, 0 < τ → G x s τ = (τ : ℂ) ^ ((2 + s) / 2 - 1) * Hg x s τ := fun τ hτ => by
    rw [show (2 + s) / 2 - 1 = s / 2 by ring]; exact G_eq_Hg h0 h1 s hτ
  exact ⟨p, hp, fun N => ((watson hβ hp hG hε₀ hint N).const_mul_left 2).congr_left
    (fun ε => mul_sub _ _ _)⟩

/-- Steps (i) and (ii) together: y = x P(κ) (2Σ_{m<N} H_m Γ(m + β) ε^{m+β} + R(ε)) for small ε > 0, with
R = O(ε^{N + Re β}). -/
theorem y_watson {x : ℝ} (h0 : 0 < x) (h1 : x < 1) (s : ℂ) (hβ : 0 < ((2 + s) / 2).re) :
    ∃ p : FormalMultilinearSeries ℂ ℂ ℂ, HasFPowerSeriesAt (Hg x s) p 0 ∧ ∀ N : ℕ, ∃ R : ℝ → ℂ,
      R =O[𝓝[>] 0] (fun ε : ℝ => ε ^ ((N : ℝ) + ((2 + s) / 2).re)) ∧
      ∀ᶠ ε in 𝓝[>] 0, (x : ℂ) * ₂F₁ ((1 + s) / 2) ((2 + s) / 2) (kap ε : ℂ) ((x : ℂ) ^ 2) =
        x * P ((2 + s) / 2) (kap ε) * (2 * ∑ m ∈ Finset.range N,
          p.coeff m * Gamma (m + (2 + s) / 2) * (ε : ℂ) ^ (m + (2 + s) / 2) + R ε) := by
  obtain ⟨p, hp, hO⟩ := step_ii h0 h1 s hβ
  obtain ⟨ε₀, hε₀, hκ⟩ := exists_eps0 s
  refine ⟨p, hp, fun N => ⟨_, hO N, ?_⟩⟩
  filter_upwards [Ioo_mem_nhdsGT hε₀] with ε hε
  rw [y_tau h0 h1 s hβ (hκ ε hε.1 hε.2.le)]
  ring

/-! ## 4. Controls -/

/-- Control: the Laplace transform of τ^{a−1} is not ε^{a−1}Γ(a) (a = 1, ε = 2, where it is 2). -/
theorem control_laplace : ¬ ∀ (a : ℂ) (ε : ℝ), 0 < a.re → 0 < ε →
    ∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * (τ : ℂ) ^ (a - 1) = (ε : ℂ) ^ (a - 1) * Gamma a := by
  intro h
  have h1 := h 1 2 (by norm_num) (by norm_num)
  rw [laplace_cpow (by norm_num) (by norm_num)] at h1
  simp only [cpow_one, sub_self, cpow_zero, Complex.Gamma_one] at h1
  norm_num at h1

/-- Control: Watson's remainder is not O(ε^{N + Re β + 1}) (β = 1, H = G = 1, N = 0, where the integral
is ε). -/
theorem control_rate : ¬ ∀ (β : ℂ), 0 < β.re → ∀ (H : ℂ → ℂ) (p : FormalMultilinearSeries ℂ ℂ ℂ),
    HasFPowerSeriesAt H p 0 → ∀ (G : ℝ → ℂ), (∀ τ : ℝ, 0 < τ → G τ = (τ : ℂ) ^ (β - 1) * H τ) →
    ∀ ε₀ : ℝ, 0 < ε₀ → IntegrableOn (fun τ : ℝ => Complex.exp (-τ / ε₀) * G τ) (Ioi 0) → ∀ N : ℕ,
    (fun ε : ℝ => (∫ τ in Ioi (0 : ℝ), Complex.exp (-τ / ε) * G τ) -
        ∑ m ∈ Finset.range N, p.coeff m * Gamma (m + β) * (ε : ℂ) ^ (m + β))
      =O[𝓝[>] 0] fun ε : ℝ => ε ^ ((N : ℝ) + β.re + 1) := by
  intro h
  have hre : 0 < (1 : ℂ).re := by norm_num
  have hint : IntegrableOn (fun τ : ℝ => Complex.exp (-τ / (1 : ℝ)) * (fun _ => (1 : ℂ)) τ) (Ioi 0) :=
    IntegrableOn.congr_fun (integrableOn_laplace_cpow hre one_pos) (fun τ _ => by simp) measurableSet_Ioi
  have h1 := h 1 hre (fun _ => 1) _ (hasFPowerSeriesAt_const (e := (0 : ℂ))) (fun _ => 1)
    (fun τ _ => by simp) 1 one_pos hint 0
  have hexp : ((0 : ℕ) : ℝ) + (1 : ℂ).re + 1 = 2 := by norm_num
  rw [hexp] at h1
  have h2 : (fun ε : ℝ => (ε : ℂ)) =O[𝓝[>] 0] fun ε : ℝ => ε ^ (2 : ℝ) := by
    refine h1.congr' ?_ EventuallyEq.rfl
    filter_upwards [self_mem_nhdsWithin] with ε hε
    have := laplace_cpow hre hε
    simp only [sub_self, cpow_zero, mul_one, cpow_one, Complex.Gamma_one] at this
    simp only [mul_one, Finset.range_zero, Finset.sum_empty, sub_zero, this]
  obtain ⟨c, hc, hw⟩ := h2.exists_pos
  obtain ⟨ε, ⟨hb, hε⟩⟩ := (hw.bound.and (Ioo_mem_nhdsGT (by positivity : (0 : ℝ) < 1 / (c + 1)))).exists
  rw [Complex.norm_real, Real.norm_of_nonneg hε.1.le, Real.norm_of_nonneg (Real.rpow_nonneg hε.1.le _),
    Real.rpow_two] at hb
  have h3 : ε * (c + 1) < 1 := (lt_div_iff₀ (by positivity)).1 hε.2
  nlinarith [hε.1]

/-- Control: exp(−δ/ε) ≤ ε^p fails at δ = 0 (p = 1, where it says 1 ≤ ε). -/
theorem control_delta : ¬ ∀ δ : ℝ, 0 ≤ δ → ∀ p : ℝ, ∀ᶠ ε in 𝓝[>] (0 : ℝ), Real.exp (-δ / ε) ≤ ε ^ p := by
  intro h
  obtain ⟨ε, h1, h2⟩ := ((h 0 le_rfl 1).and (Ioo_mem_nhdsGT one_pos)).exists
  simp only [neg_zero, zero_div, Real.exp_zero, Real.rpow_one] at h1
  linarith [h2.2]

end DSS.Proposition4Watson
