import Mathlib
import DSS.EchoFreeNode
import DSS.EchoFreeDecay

/-!
# Theorem 1, step 2: the center's curve at the node (proof/FORMAL.md row 69; #1329)

`DSS/EchoFreeNode.lean` shows that a plane solution next to the analytic slow curve ψ₀ differs from it by C w^N (1 + o(1)) when
|ψ − ψ₀| ≤ w. Here the tangency is replaced by what (S4) gives: `DSS/EchoFreeDecay.lean` has ψ_c² ≤ T w^(1+ε) for the center's curve
(ε = (n − 1)/(2(n + 1))), so z = ψ_c − ψ₀ has z² ≤ S w^(1+ε) and, with z′ = z H, |H − N/w| ≤ L w^(ε−1) (`Hf_bound_pow`), an integrable rate.
* `deviation_pow`: then r = z/w^N obeys r(v)² e^{−(2L/ε)(v^ε − w^ε)} ≤ r(w)² ≤ r(v)² e^{(2L/ε)(v^ε − w^ε)} for w < v and has a limit C at 0⁺.
* `center_curve_deviation`: for n > 1, N > n/2, N > 1 not whole, the plane solution of `center_reaches_cone` has (ψ_c − ψ₀)/w^N → C, with the two-sided
  bound (so C = 0 exactly when ψ_c = ψ₀ near the node, that is, exactly when the center's solution is analytic at the cone, in the plane variables).

No hypothesis beyond those of `center_reaches_cone`. Not in Lean: the continuity of C in N, Dulac's normal form with a parameter near a whole N,
the lift to x.
-/

namespace DSS.EchoFreeCapstone

open Finset PowerSeries DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeNode DSS.EchoFreeDecay DSS.EchoFreeCone DSS.EchoFreeSigns DSS.EchoFreeAlgebra
open scoped PowerSeries Topology
open Filter

noncomputable section

/-! ### The deviation with an integrable rate -/

theorem Hf_bound_pow {κ N M0 M' w u0 z ψ0' ζ : ℝ} (hκ : 0 ≤ κ) (hN0 : 0 < N) (hw : 0 < w) (hM0 : 0 ≤ M0)
    (hM' : 0 ≤ M') (hu0 : |u0| ≤ (1 + M0) * w) (hz : |z| ≤ ζ) (hp : |ψ0'| ≤ M') :
    |(2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w| ≤
      (N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M') / (2 * w ^ 2) := by
  have hζ0 : 0 ≤ ζ := (abs_nonneg z).trans hz
  have hD : 2 * w ≤ w * (w + 2) + κ * (u0 + z) ^ 2 := by
    nlinarith [mul_nonneg hκ (sq_nonneg (u0 + z))]
  have hD0 : 0 < w * (w + 2) + κ * (u0 + z) ^ 2 := by linarith
  have e : (2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w =
      (N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0') /
        (w * (w * (w + 2) + κ * (u0 + z) ^ 2)) := by
    field_simp
    ring
  rw [e, abs_div, abs_of_pos (mul_pos hw hD0)]
  have h1 : |u0 + z| ≤ (1 + M0) * w + ζ := (abs_add_le _ _).trans (by linarith)
  have h2 : |2 * u0 + z| ≤ 2 * (1 + M0) * w + ζ := by
    calc |2 * u0 + z| ≤ |2 * u0| + |z| := abs_add_le _ _
      _ = 2 * |u0| + |z| := by rw [abs_mul, abs_two]
      _ ≤ 2 * (1 + M0) * w + ζ := by nlinarith
  have hA : |N * w ^ 2| = N * w ^ 2 := abs_of_nonneg (by positivity)
  have hB : |N * κ * (u0 + z) ^ 2| ≤ N * κ * ((1 + M0) * w + ζ) ^ 2 := by
    rw [abs_mul, abs_sq, abs_of_nonneg (by positivity : 0 ≤ N * κ)]
    have h3 : (u0 + z) ^ 2 ≤ ((1 + M0) * w + ζ) ^ 2 := by
      rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) h1 2
    exact mul_le_mul_of_nonneg_left h3 (by positivity)
  have hC : |κ * w * (2 * u0 + z) * ψ0'| ≤ κ * w * (2 * (1 + M0) * w + ζ) * M' := by
    rw [abs_mul, abs_mul, abs_of_nonneg (by positivity : 0 ≤ κ * w)]
    exact mul_le_mul (mul_le_mul_of_nonneg_left h2 (by positivity)) hp (abs_nonneg _) (by positivity)
  have hnum : |N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0'| ≤
      N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M' := by
    calc _ ≤ |N * w ^ 2 - N * κ * (u0 + z) ^ 2| + |κ * w * (2 * u0 + z) * ψ0'| := abs_sub _ _
      _ ≤ |N * w ^ 2| + |N * κ * (u0 + z) ^ 2| + |κ * w * (2 * u0 + z) * ψ0'| := by
          gcongr; exact abs_sub _ _
      _ ≤ _ := by rw [hA]; linarith
  have hnn : 0 ≤ N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M' := by positivity
  have hden : 2 * w ^ 2 ≤ w * (w * (w + 2) + κ * (u0 + z) ^ 2) := by nlinarith
  calc |N * w ^ 2 - N * κ * (u0 + z) ^ 2 - κ * w * (2 * u0 + z) * ψ0'| / (w * (w * (w + 2) + κ * (u0 + z) ^ 2))
      ≤ (N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M') /
          (w * (w * (w + 2) + κ * (u0 + z) ^ 2)) := by gcongr
    _ ≤ _ := div_le_div_of_nonneg_left hnn (by positivity) hden

/-- **Curves next to the slow curve with an integrable rate.** As `deviation`, but the bound on h = H − N/w is L w^(ε−1)
(ε > 0): then r = (ψ − ψ₀)/w^N obeys r(v)² e^{−(2L/ε)(v^ε − w^ε)} ≤ r(w)² ≤ r(v)² e^{(2L/ε)(v^ε − w^ε)} for w < v and has a limit
at 0⁺. -/
theorem deviation_pow {κ N w1 ε L : ℝ} {ψ0 ψ0' ψ ψ' : ℝ → ℝ} (hN : 1 < N) (hε : 0 < ε) (hL : 0 ≤ L)
    (hw1 : 0 < w1)
    (h0 : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt ψ0 (ψ0' w) w)
    (e0 : ∀ w ∈ Set.Ioo 0 w1, (w * (w + 2) + κ * (w + ψ0 w) ^ 2) * ψ0' w = 2 * N * ((1 + w) * ψ0 w - w))
    (h1 : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt ψ (ψ' w) w)
    (e1 : ∀ w ∈ Set.Ioo 0 w1, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hD : ∀ w ∈ Set.Ioo 0 w1, 0 < w * (w + 2) + κ * (w + ψ w) ^ 2)
    (hb : ∀ w ∈ Set.Ioo 0 w1, |(2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
        (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2) - N / w| ≤ L * w ^ (ε - 1)) :
    (∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
        ((ψ v - ψ0 v) / v ^ N) ^ 2 * Real.exp (-(2 * (L / ε * (v ^ ε - w ^ ε)))) ≤ ((ψ w - ψ0 w) / w ^ N) ^ 2 ∧
        ((ψ w - ψ0 w) / w ^ N) ^ 2 ≤ ((ψ v - ψ0 v) / v ^ N) ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε)))) ∧
      ∃ C : ℝ, Filter.Tendsto (fun w => (ψ w - ψ0 w) / w ^ N) (𝓝[>] 0) (𝓝 C) := by
  have hN0 : 0 < N := by linarith
  set r : ℝ → ℝ := fun w => (ψ w - ψ0 w) / w ^ N with hr
  set h : ℝ → ℝ := fun w => (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
      (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2) - N / w with hh
  have hrd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt r (r w * h w) w := by
    intro w hw
    have hwp : 0 < w := hw.1
    have hz' := (h1 w hw).sub (h0 w hw)
    have hp := Real.hasDerivAt_rpow_const (p := N) (x := w) (Or.inl hwp.ne')
    have hA : 0 < w ^ N := Real.rpow_pos_of_pos hwp N
    have hq := hz'.div hp hA.ne'
    refine hq.congr_deriv ?_
    have hD1 : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2 := hD w hw
    have key : (w * (w + 2) + κ * (w + ψ w) ^ 2) * (ψ' w - ψ0' w) =
        (ψ w - ψ0 w) * (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) := by
      linear_combination (e1 w hw) - (e0 w hw)
    have hsum : (w + ψ0 w) + (ψ w - ψ0 w) = w + ψ w := by ring
    have hzp : ψ' w - ψ0' w = (ψ w - ψ0 w) * ((2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
        (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2)) := by
      rw [hsum, mul_div_assoc', eq_div_iff hD1.ne']
      linarith [key]
    have hpow : w ^ (N - 1) = w ^ N / w := Real.rpow_sub_one hwp.ne' N
    simp only [Pi.sub_apply, hh, hr]
    rw [hpow, show (ψ' w - ψ0' w) = _ from hzp]
    field_simp
  -- the weight W = (L/ε) w^ε
  have hWd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w : ℝ => L / ε * w ^ ε) (L * w ^ (ε - 1)) w := by
    intro w hw
    have h2 := (Real.hasDerivAt_rpow_const (p := ε) (x := w) (Or.inl hw.1.ne')).const_mul (L / ε)
    refine h2.congr_deriv ?_
    field_simp
  have hPd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w => r w ^ 2 * Real.exp (2 * (L / ε * w ^ ε)))
      (2 * (r w) ^ 2 * Real.exp (2 * (L / ε * w ^ ε)) * (h w + L * w ^ (ε - 1))) w := by
    intro w hw
    have h2 := ((hrd w hw).pow 2).mul (((hWd w hw).const_mul 2).exp)
    refine h2.congr_deriv ?_
    simp only [Pi.pow_apply]
    ring
  have hQd : ∀ w ∈ Set.Ioo 0 w1, HasDerivAt (fun w => r w ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε))))
      (2 * (r w) ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε))) * (h w - L * w ^ (ε - 1))) w := by
    intro w hw
    have h2 := ((hrd w hw).pow 2).mul ((((hWd w hw).const_mul 2).neg).exp)
    refine h2.congr_deriv ?_
    simp only [Pi.pow_apply, Pi.neg_apply]
    ring
  have hLw : ∀ w ∈ Set.Ioo 0 w1, 0 ≤ L * w ^ (ε - 1) := fun w hw => by
    have := Real.rpow_nonneg hw.1.le (ε - 1); positivity
  have hP : MonotoneOn (fun w => r w ^ 2 * Real.exp (2 * (L / ε * w ^ ε))) (Set.Ioo 0 w1) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 w1) (fun w hw => (hPd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hPd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hPd w hw).deriv]
      have h3 := (abs_le.mp (hb w hw)).1
      have : 0 ≤ h w + L * w ^ (ε - 1) := by simp only [hh]; linarith
      positivity
  have hQ : AntitoneOn (fun w => r w ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε)))) (Set.Ioo 0 w1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioo 0 w1) (fun w hw => (hQd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hQd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hQd w hw).deriv]
      have h3 := (abs_le.mp (hb w hw)).2
      have h4 : h w - L * w ^ (ε - 1) ≤ 0 := by simp only [hh]; linarith
      have h5 : 0 ≤ 2 * (r w) ^ 2 * Real.exp (-(2 * (L / ε * w ^ ε))) := by positivity
      exact mul_nonpos_of_nonneg_of_nonpos h5 h4
  have hbd : ∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
      r v ^ 2 * Real.exp (-(2 * (L / ε * (v ^ ε - w ^ ε)))) ≤ r w ^ 2 ∧
        r w ^ 2 ≤ r v ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε))) := by
    intro v hv w hw
    have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv.2⟩
    have hP1 := hP hw' hv hw.2.le
    have hQ1 := hQ hw' hv hw.2.le
    simp only at hP1 hQ1
    have E1 : 0 < Real.exp (2 * (L / ε * w ^ ε)) := Real.exp_pos _
    have E2 : 0 < Real.exp (-(2 * (L / ε * w ^ ε))) := Real.exp_pos _
    constructor
    · have : r v ^ 2 * Real.exp (-(2 * (L / ε * (v ^ ε - w ^ ε)))) =
          (r v ^ 2 * Real.exp (-(2 * (L / ε * v ^ ε)))) / Real.exp (-(2 * (L / ε * w ^ ε))) := by
        rw [mul_div_assoc, ← Real.exp_sub]; ring_nf
      rw [this, div_le_iff₀ E2]; exact hQ1
    · have : r v ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε))) =
          (r v ^ 2 * Real.exp (2 * (L / ε * v ^ ε))) / Real.exp (2 * (L / ε * w ^ ε)) := by
        rw [mul_div_assoc, ← Real.exp_sub]; ring_nf
      rw [this, le_div_iff₀ E1]; exact hP1
  refine ⟨fun v hv w hw => by simpa [hr, div_pow] using hbd v hv w hw, ?_⟩
  -- the limit
  set v0 := w1 / 2 with hv0
  have hv0m : v0 ∈ Set.Ioo 0 w1 := ⟨by positivity, by linarith⟩
  set R : ℝ := |r v0| * Real.exp (L / ε * v0 ^ ε) with hR
  have hR0 : 0 ≤ R := by positivity
  have hrR : ∀ w ∈ Set.Ioo 0 v0, |r w| ≤ R := by
    intro w hw
    have := (hbd v0 hv0m w hw).2
    have hwε : 0 ≤ w ^ ε := Real.rpow_nonneg hw.1.le ε
    have hex : Real.exp (2 * (L / ε * (v0 ^ ε - w ^ ε))) ≤ Real.exp (2 * (L / ε * v0 ^ ε)) := by
      apply Real.exp_le_exp.mpr
      have : 0 ≤ L / ε * w ^ ε := by positivity
      nlinarith
    have h2 : r w ^ 2 ≤ (|r v0| * Real.exp (L / ε * v0 ^ ε)) ^ 2 := by
      calc r w ^ 2 ≤ r v0 ^ 2 * Real.exp (2 * (L / ε * (v0 ^ ε - w ^ ε))) := this
        _ ≤ r v0 ^ 2 * Real.exp (2 * (L / ε * v0 ^ ε)) := mul_le_mul_of_nonneg_left hex (sq_nonneg _)
        _ = (|r v0| * Real.exp (L / ε * v0 ^ ε)) ^ 2 := by
            rw [mul_pow, sq_abs, ← Real.exp_nat_mul]; ring_nf
    exact abs_le.mpr (abs_le_of_sq_le_sq' h2 hR0)
  set g : ℝ → ℝ := fun w => r w + L / ε * R * w ^ ε with hg
  have hgd : ∀ w ∈ Set.Ioo 0 v0, HasDerivAt g (r w * h w + R * (L * w ^ (ε - 1))) w := by
    intro w hw
    have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv0m.2⟩
    have h2 := (Real.hasDerivAt_rpow_const (p := ε) (x := w) (Or.inl hw.1.ne')).const_mul (L / ε * R)
    have := (hrd w hw').add h2
    refine this.congr_deriv ?_
    field_simp
  have hgm : MonotoneOn g (Set.Ioo 0 v0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 v0) (fun w hw => (hgd w hw).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => (hgd w hw).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      rw [(hgd w hw).deriv]
      have hw' : w ∈ Set.Ioo 0 w1 := ⟨hw.1, hw.2.trans hv0m.2⟩
      have h1 := hb w hw'
      have h2 := hrR w hw
      have h3 : |r w * h w| ≤ R * (L * w ^ (ε - 1)) := by
        rw [abs_mul]
        exact mul_le_mul h2 h1 (abs_nonneg _) hR0
      have := (abs_le.mp h3).1
      linarith
  have hbdd : BddBelow (g '' Set.Ioo 0 v0) := by
    refine ⟨-R, ?_⟩
    rintro _ ⟨w, hw, rfl⟩
    have := (abs_le.mp (hrR w hw)).1
    have : 0 ≤ L / ε * R * w ^ ε := by
      have := Real.rpow_nonneg hw.1.le ε; positivity
    simp only [hg]; linarith
  have hlim := hgm.tendsto_nhdsWithin_Ioo_right (Set.nonempty_Ioo.mpr hv0m.1) hbdd
  refine ⟨sInf (g '' Set.Ioo 0 v0), ?_⟩
  have hlin : Filter.Tendsto (fun w : ℝ => L / ε * R * w ^ ε) (𝓝[>] 0) (𝓝 0) := by
    have h := (Real.continuousAt_rpow_const 0 ε (Or.inr hε.le)).tendsto
    rw [Real.zero_rpow hε.ne'] at h
    have := (h.const_mul (L / ε * R)).mono_left (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa using this
  have := hlim.sub hlin
  rw [sub_zero] at this
  refine this.congr' ?_
  filter_upwards with w
  simp [hg, hr]

/-- The algebra of the integrable bound: from |u₀| ≤ (1 + M₀) w, z² ≤ S w^(1+ε), |ψ₀′| ≤ M′ and w ≤ 1, ε ≤ 1. -/
theorem pow_bound {κ N M0 M' w u0 z ψ0' ε S : ℝ} (hκ : 0 ≤ κ) (hN0 : 0 < N) (hw : 0 < w) (hw1 : w ≤ 1)
    (hε1 : ε ≤ 1) (hM0 : 0 ≤ M0) (hM' : 0 ≤ M') (hS : 0 ≤ S) (hu0 : |u0| ≤ (1 + M0) * w)
    (hz2 : z ^ 2 ≤ S * w ^ (1 + ε)) (hp : |ψ0'| ≤ M') :
    |(2 * N * (1 + w) - κ * (2 * u0 + z) * ψ0') / (w * (w + 2) + κ * (u0 + z) ^ 2) - N / w| ≤
      ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2 +
        (2 * N * κ + κ * M' / 2) / 2 * S) * w ^ (ε - 1) := by
  set ζ : ℝ := Real.sqrt (S * w ^ (1 + ε)) with hζ
  have hζ2 : ζ ^ 2 = S * w ^ (1 + ε) := Real.sq_sqrt (by positivity)
  have hz : |z| ≤ ζ := Real.abs_le_sqrt hz2
  have hζ0 : 0 ≤ ζ := Real.sqrt_nonneg _
  refine (Hf_bound_pow hκ hN0 hw hM0 hM' hu0 hz hp).trans ?_
  have hrp : w ^ (ε - 1) * w ^ 2 = w ^ (1 + ε) := by
    rw [← Real.rpow_natCast, ← Real.rpow_add hw]; congr 1; push_cast; ring
  have hone : 1 ≤ w ^ (ε - 1) :=
    Real.one_le_rpow_of_pos_of_le_one_of_nonpos hw hw1 (by linarith)
  have hw2pos : 0 < w ^ 2 := by positivity
  rw [div_le_iff₀ (by positivity)]
  have hnum : N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M' ≤
      2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 +
        2 * ((2 * N * κ + κ * M' / 2) / 2) * ζ ^ 2 := by
    have h1 : ((1 + M0) * w + ζ) ^ 2 ≤ 2 * (1 + M0) ^ 2 * w ^ 2 + 2 * ζ ^ 2 := by
      nlinarith [sq_nonneg ((1 + M0) * w - ζ)]
    have h2 : w * (2 * (1 + M0) * w + ζ) ≤ 2 * (1 + M0) * w ^ 2 + (w ^ 2 + ζ ^ 2) / 2 := by
      nlinarith [sq_nonneg (w - ζ)]
    have h2' : κ * w * (2 * (1 + M0) * w + ζ) * M' ≤ κ * M' * (2 * (1 + M0) * w ^ 2 + (w ^ 2 + ζ ^ 2) / 2) := by
      calc κ * w * (2 * (1 + M0) * w + ζ) * M' = κ * M' * (w * (2 * (1 + M0) * w + ζ)) := by ring
        _ ≤ κ * M' * (2 * (1 + M0) * w ^ 2 + (w ^ 2 + ζ ^ 2) / 2) :=
            mul_le_mul_of_nonneg_left h2 (by positivity)
    have h3 : N * κ * ((1 + M0) * w + ζ) ^ 2 ≤ N * κ * (2 * (1 + M0) ^ 2 * w ^ 2 + 2 * ζ ^ 2) :=
      mul_le_mul_of_nonneg_left h1 (by positivity)
    nlinarith
  have hzS : 2 * ((2 * N * κ + κ * M' / 2) / 2) * ζ ^ 2 =
      2 * ((2 * N * κ + κ * M' / 2) / 2 * S) * (w ^ (ε - 1) * w ^ 2) := by rw [hζ2, hrp]; ring
  have hA0 : 0 ≤ 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 := by positivity
  have hAw : 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 ≤
      2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 * w ^ (ε - 1) := by
    nlinarith
  calc N * w ^ 2 + N * κ * ((1 + M0) * w + ζ) ^ 2 + κ * w * (2 * (1 + M0) * w + ζ) * M'
      ≤ 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 +
        2 * ((2 * N * κ + κ * M' / 2) / 2) * ζ ^ 2 := hnum
    _ ≤ 2 * ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2) * w ^ 2 * w ^ (ε - 1) +
        2 * ((2 * N * κ + κ * M' / 2) / 2 * S) * (w ^ (ε - 1) * w ^ 2) := by rw [hzS]; linarith
    _ = ((N + 2 * N * κ * (1 + M0) ^ 2 + κ * M' * (2 * (1 + M0) + 1 / 2)) / 2 +
        (2 * N * κ + κ * M' / 2) / 2 * S) * w ^ (ε - 1) * (2 * w ^ 2) := by ring

/-- The slow curve's sum is at most 2 B w for 0 < w ≤ ρ/2. -/
theorem slow_ev_bound {n N c w : ℝ} (hc : 0 < c) (hN : 1 < N) (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hw : 0 < w) (hwρ : w ≤ slowRho n N c / 2) : |ev (ser (echoA n N)) w| ≤ 2 * slowB N * w := by
  have hρ := slowRho_pos (n := n) hc hN
  have hcoef : ∀ i, |coeff i (ser (echoA n N))| * slowRho n N c ^ i ≤ slowB N * slowRho n N c := fun i => by
    rw [coeff_ser_eq]
    have := slow_bound (n := n) hc hN hden i
    have h2 : |echoA n N i| * slowRho n N c ^ i ≤ ∑ l ∈ range (i + 2), |echoA n N l| * slowRho n N c ^ l :=
      Finset.single_le_sum (f := fun l => |echoA n N l| * slowRho n N c ^ l) (fun l _ => by positivity)
        (mem_range.mpr (by omega))
    linarith
  have := abs_ev_le hρ (f := ser (echoA n N)) (by rw [coeff_ser_eq, echoA_zero]) hcoef (x := w)
    (by rw [abs_of_pos hw]; linarith)
  rw [abs_of_pos hw] at this
  calc _ ≤ 2 * (slowB N * slowRho n N c) * w / slowRho n N c := this
    _ = 2 * slowB N * w := by field_simp

/-- The plane form of a solution of dχ/dy = `fld` in the cone: ψ = 1 − χ(1 + w) solves the plane system and is positive. -/
theorem plane_from_cone {κ N b w2 : ℝ} {χ : ℝ → ℝ} (hκ0 : 0 ≤ κ) (hw2b : w2 ≤ b - 1)
    (hf : ∀ y ∈ Set.Ioc 1 b, HasDerivWithinAt χ (fld κ N y (χ y)) (Set.Ioc 1 b) y)
    (hcone : ∀ y ∈ Set.Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    (∀ w ∈ Set.Ioo 0 w2, HasDerivAt (fun w => 1 - χ (1 + w)) (-fld κ N (1 + w) (χ (1 + w))) w) ∧
    (∀ w ∈ Set.Ioo 0 w2, (w * (w + 2) + κ * (w + (1 - χ (1 + w))) ^ 2) * (-fld κ N (1 + w) (χ (1 + w))) =
      2 * N * ((1 + w) * (1 - χ (1 + w)) - w)) ∧
    (∀ w ∈ Set.Ioo 0 w2, 0 < 1 - χ (1 + w)) := by
  have hmem1 : ∀ w ∈ Set.Ioc 0 w2, 1 + w ∈ Set.Ioc 1 b := fun w hw =>
    ⟨by linarith [hw.1], by linarith [hw.2]⟩
  refine ⟨?_, ?_, ?_⟩
  · intro w hw
    have hw' : w ∈ Set.Ioc 0 w2 := ⟨hw.1, hw.2.le⟩
    have h1 : HasDerivWithinAt (fun w : ℝ => 1 + w) 1 (Set.Ioc 0 w2) w := (hasDerivWithinAt_id w _).const_add 1
    have hmaps : Set.MapsTo (fun w : ℝ => 1 + w) (Set.Ioc 0 w2) (Set.Ioc 1 b) := fun w hw => hmem1 w hw
    have h2 := (hf (1 + w) (hmem1 w hw')).scomp w h1 hmaps
    have h3 := h2.const_sub 1
    have h4 : HasDerivWithinAt (fun w => 1 - χ (1 + w)) (-fld κ N (1 + w) (χ (1 + w))) (Set.Ioc 0 w2) w := by
      refine h3.congr_deriv ?_
      simp
    exact h4.hasDerivAt (Ioc_mem_nhds hw.1 hw.2)
  · intro w hw
    have hwp : 0 < w := hw.1
    have hD : 0 < w * (w + 2) + κ * (w + (1 - χ (1 + w))) ^ 2 := by positivity
    have e := fld_eq κ N w (1 - χ (1 + w))
    have hχ : 1 - (1 - χ (1 + w)) = χ (1 + w) := by ring
    rw [hχ] at e
    rw [e]
    unfold planeField
    field_simp
  · intro w hw
    obtain ⟨h0, h1, -⟩ := hcone (1 + w) (hmem1 w ⟨hw.1, hw.2.le⟩)
    have hwp : 0 < w := hw.1
    nlinarith

/-- **The center's curve is C w^N away from the slow curve.** For n > 1, N > n/2, N > 1 not whole, the plane solution of
`center_reaches_cone` has ψ_c − ψ₀ = C w^N (1 + o(1)) at the node: (ψ_c − ψ₀)/w^N has a limit C at 0⁺ and is bounded between two
exponentials (so it vanishes nowhere or everywhere). ψ_c = 1 − χ(1 + w), ψ₀ the sum of the slow series. No tangency is assumed: it
comes from (S4) through `cone_s_decay`. -/
theorem center_curve_deviation {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k) :
    ∃ b : ℝ, 1 < b ∧ ∃ χ : ℝ → ℝ,
      (∀ y ∈ Set.Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Set.Ioc 1 b) y) ∧
      (∀ y ∈ Set.Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) ∧
      ∃ ε L w1 : ℝ, 0 < ε ∧ 0 ≤ L ∧ 0 < w1 ∧
        (∀ v ∈ Set.Ioo 0 w1, ∀ w ∈ Set.Ioo 0 v,
          (((1 - χ (1 + v)) - ev (ser (echoA n N)) v) / v ^ N) ^ 2 * Real.exp (-(2 * (L / ε * (v ^ ε - w ^ ε)))) ≤
              (((1 - χ (1 + w)) - ev (ser (echoA n N)) w) / w ^ N) ^ 2 ∧
          (((1 - χ (1 + w)) - ev (ser (echoA n N)) w) / w ^ N) ^ 2 ≤
              (((1 - χ (1 + v)) - ev (ser (echoA n N)) v) / v ^ N) ^ 2 * Real.exp (2 * (L / ε * (v ^ ε - w ^ ε)))) ∧
        ∃ C : ℝ, Filter.Tendsto (fun w => ((1 - χ (1 + w)) - ev (ser (echoA n N)) w) / w ^ N) (𝓝[>] 0) (𝓝 C) := by
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  obtain ⟨a, ha, h2a, x₁, hx₁, hρ, hcurve, χ, hχb, hode, hcone, hψ⟩ := center_reaches_cone hn hN
  have hb1 : 1 < yc n a x₁ := (hcurve x₁ ⟨hx₁, le_rfl⟩).1
  obtain ⟨T, w_a, hwa, hT⟩ := cone_s_decay hn hN hb1 hode hcone
  refine ⟨yc n a x₁, hb1, χ, hode, hcone, ?_⟩
  obtain ⟨c, hc, hcgap⟩ := exists_gap hN1 hint
  have hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j| := fun j _ => hcgap j
  have hκ0 : 0 ≤ 2 * N / n - 1 := by rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκ' : kap n N = 2 * N / n - 1 := rfl
  have hρ0 : 0 < slowRho n N c := slowRho_pos hc hN1
  have hε0 : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  have hε1 : (n - 1) / (2 * (n + 1)) ≤ 1 := by
    rw [div_le_one (by positivity)]; linarith
  have hB0 : 0 < slowB N := slowB_pos hN1
  obtain ⟨w2, hw2pos, hw2a, hw2b, hw2ρ, hw21⟩ : ∃ w2 : ℝ, 0 < w2 ∧ w2 ≤ w_a ∧ w2 ≤ yc n a x₁ - 1 ∧
      w2 ≤ slowRho n N c / 2 ∧ w2 ≤ 1 :=
    ⟨min (min w_a (yc n a x₁ - 1)) (min (slowRho n N c / 2) 1),
      lt_min (lt_min hwa (by linarith)) (lt_min (by positivity) one_pos),
      (min_le_left _ _).trans (min_le_left _ _), (min_le_left _ _).trans (min_le_right _ _),
      (min_le_right _ _).trans (min_le_left _ _), (min_le_right _ _).trans (min_le_right _ _)⟩
  obtain ⟨hΨd, hΨe, hΨpos⟩ := plane_from_cone (κ := 2 * N / n - 1) (N := N) hκ0 hw2b hode hcone
  have hcurve0 := fun w (hw : w ∈ Set.Ioo 0 w2) => slow_curve (n := n) hc hN1 hden
    (by rw [abs_of_pos hw.1]; linarith [hw.2] : |w| < slowRho n N c)
  have hb0 : ∀ w ∈ Set.Ioo 0 w2, |ev (ser (echoA n N)) w| ≤ 2 * slowB N * w := fun w hw =>
    slow_ev_bound hc hN1 hden hw.1 (hw.2.le.trans hw2ρ)
  have hzz : ∀ w ∈ Set.Ioo 0 w2, (1 - χ (1 + w) - ev (ser (echoA n N)) w) ^ 2 ≤
      (2 * |T| + 2 * (2 * slowB N) ^ 2) * w ^ (1 + (n - 1) / (2 * (n + 1))) := by
    intro w hw
    have hwp : 0 < w := hw.1
    have h1 := hT w ⟨hw.1, hw.2.le.trans hw2a⟩
    have h2 := hb0 w hw
    have hrp : w ^ (1 + (n - 1) / (2 * (n + 1))) = w * w ^ ((n - 1) / (2 * (n + 1))) := by
      rw [Real.rpow_add hwp, Real.rpow_one]
    have hwε : w ≤ w ^ ((n - 1) / (2 * (n + 1))) := by
      have := Real.rpow_le_rpow_of_exponent_ge hwp (hw.2.le.trans hw21) hε1
      simpa using this
    have hw2' : w ^ 2 ≤ w ^ (1 + (n - 1) / (2 * (n + 1))) := by rw [hrp]; nlinarith
    have hp0 : (ev (ser (echoA n N)) w) ^ 2 ≤ (2 * slowB N) ^ 2 * w ^ 2 := by
      rw [← sq_abs]
      calc |ev (ser (echoA n N)) w| ^ 2 ≤ (2 * slowB N * w) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) h2 2
        _ = (2 * slowB N) ^ 2 * w ^ 2 := by ring
    have hTle : T * w ^ (1 + (n - 1) / (2 * (n + 1))) ≤ |T| * w ^ (1 + (n - 1) / (2 * (n + 1))) :=
      mul_le_mul_of_nonneg_right (le_abs_self T) (Real.rpow_nonneg hwp.le _)
    have hsq : (1 - χ (1 + w) - ev (ser (echoA n N)) w) ^ 2 ≤
        2 * (1 - χ (1 + w)) ^ 2 + 2 * (ev (ser (echoA n N)) w) ^ 2 := by
      nlinarith [sq_nonneg (1 - χ (1 + w) + ev (ser (echoA n N)) w)]
    have hq : (2 * slowB N) ^ 2 * w ^ 2 ≤ (2 * slowB N) ^ 2 * w ^ (1 + (n - 1) / (2 * (n + 1))) :=
      mul_le_mul_of_nonneg_left hw2' (sq_nonneg _)
    nlinarith
  have hbd : ∀ w ∈ Set.Ioo 0 w2, |(2 * N * (1 + w) - (2 * N / n - 1) * (2 * (w + ev (ser (echoA n N)) w) +
        (1 - χ (1 + w) - ev (ser (echoA n N)) w)) * ev (d⁄dX (ser (echoA n N))) w) /
        (w * (w + 2) + (2 * N / n - 1) * ((w + ev (ser (echoA n N)) w) + (1 - χ (1 + w) - ev (ser (echoA n N)) w)) ^ 2) -
          N / w| ≤ ((N + 2 * N * (2 * N / n - 1) * (1 + 2 * slowB N) ^ 2 + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) *
            (2 * (1 + 2 * slowB N) + 1 / 2)) / 2 + (2 * N * (2 * N / n - 1) + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) / 2) / 2 *
            (2 * |T| + 2 * (2 * slowB N) ^ 2)) * w ^ ((n - 1) / (2 * (n + 1)) - 1) := by
    intro w hw
    have hwp : 0 < w := hw.1
    have hu0 : |w + ev (ser (echoA n N)) w| ≤ (1 + 2 * slowB N) * w := by
      calc |w + ev (ser (echoA n N)) w| ≤ |w| + |ev (ser (echoA n N)) w| := abs_add_le _ _
        _ ≤ w + 2 * slowB N * w := by rw [abs_of_pos hwp]; linarith [hb0 w hw]
        _ = (1 + 2 * slowB N) * w := by ring
    have he0 : (w * (w + 2) + (2 * N / n - 1) * (w + ev (ser (echoA n N)) w) ^ 2) *
        ev (d⁄dX (ser (echoA n N))) w = 2 * N * ((1 + w) * ev (ser (echoA n N)) w - w) := by
      have := (hcurve0 w hw).2; rwa [hκ'] at this
    have hp : |ev (d⁄dX (ser (echoA n N))) w| ≤ N * (2 * (2 * slowB N) + 1) := by
      have := deriv_bound hκ0 hwp (hb0 w hw) he0 hN0
      refine this.trans ?_
      have hw1' : w ≤ 1 := hw.2.le.trans hw21
      gcongr
      nlinarith
    exact pow_bound hκ0 hN0 hwp (hw.2.le.trans hw21) hε1 (by positivity) (by positivity) (by positivity) hu0
      (hzz w hw) hp
  have hC := deviation_pow (κ := 2 * N / n - 1) (N := N) (w1 := w2) (ε := (n - 1) / (2 * (n + 1)))
    (L := (N + 2 * N * (2 * N / n - 1) * (1 + 2 * slowB N) ^ 2 + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) *
            (2 * (1 + 2 * slowB N) + 1 / 2)) / 2 + (2 * N * (2 * N / n - 1) + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) / 2) / 2 *
            (2 * |T| + 2 * (2 * slowB N) ^ 2))
    (ψ0 := ev (ser (echoA n N))) (ψ0' := fun w => ev (d⁄dX (ser (echoA n N))) w)
    (ψ := fun w => 1 - χ (1 + w)) (ψ' := fun w => -fld (2 * N / n - 1) N (1 + w) (χ (1 + w))) hN1 hε0
    (by positivity) hw2pos
    (fun w hw => (hcurve0 w hw).1) (fun w hw => by have := (hcurve0 w hw).2; rwa [hκ'] at this)
    hΨd hΨe (fun w hw => by have := hw.1; positivity) hbd
  exact ⟨(n - 1) / (2 * (n + 1)), _, w2, hε0, by positivity, hw2pos, hC⟩

end

end DSS.EchoFreeCapstone
