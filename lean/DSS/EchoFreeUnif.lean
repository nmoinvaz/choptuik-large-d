import Mathlib
import DSS.EchoFreeCapstone
import DSS.EchoFreeZero
import DSS.EchoFreeFlow
import DSS.EchoFreeCont
import DSS.EchoFreeSlowCont

/-!
# Theorem 1, step 2: the center's constant C(N) is continuous between whole numbers (proof/FORMAL.md row 85; #1329)

C(N) is the limit at 0⁺ of r = (ψ_c − ψ₀)/w^N, where ψ_c = 1 − χ(1 + w) is the plane solution through the center's curve and ψ₀ the slow
series (`DSS/EchoFreeCapstone.lean`). It is defined here for every N > 1 not whole with N > n/2, and shown continuous there, by the
route of notes/NEW_MATH.md step 2: r_N(w) is continuous in N at each fixed w (the center series, the plane flow and the slow series are),
and |r_N(w) − C(N)| ≤ A w^ε uniformly in N near N₀ (ε = (n − 1)/(2 (n + 1))), so C is a uniform limit of continuous functions.

* Uniform constants near N₀ (item 1, each its own theorem): `slow_unif` (`DSS/EchoFreeSlowCont.lean`: one gap constant, one radius ρm of the
  slow series, one bound for `slowB`), `center_start_unif` (`DSS/EchoFreeCont.lean`: one start x₁ of the center's curve in the cone),
  `decay_unif` (one T in ψ² ≤ T w^(1+ε), from `s_decay_explicit`, `cone_s_decay_explicit`), `H_bound_explicit` (|H − N/w| ≤ L w^(ε−1) with
  L = `Lf n N T`), `Lf_cont`, `aof_cont`. They hold on a neighborhood of N₀, not on a whole compact interval.
* `rate_lemma`: r′ = r h with |h| ≤ L w^(ε−1) and |r| ≤ R gives a limit C and |r(w) − C| ≤ (L R/ε) w^ε.
* `dev_explicit`: the rate for the center's curve, with explicit constants. `rderiv`: r′ = r h for two solutions.
* `ValidCenter`, `valid_of_start`, `valid_agree`, `center_data_exists`: the data of the center's curve (the datum a, a start x₁ in the cone, the plane
  solution χ through its end point); two such data agree near y = 1 (Grönwall along the center's curve), so the limit does not depend on x₁.
* `CenterConstProp`, `center_const_exists`, `Cc`, `Cc_spec`: C(N) = `Cc n N`, the limit along every `ValidCenter`.
* `cont_of_rate`, `Cc_continuousAt`, `Cc_continuousOn_gap`: C is continuous at every N₀ > 1, N₀ > n/2, not whole (flow_cont, slow_unif,
  a uniform rate), hence on every (k, k + 1) with k ≥ 2, 1 < n < 4.

No hypothesis. The pole of C at the whole numbers (step 3) is in `DSS/EchoFreePole.lean`.
-/

namespace DSS.EchoFreeUnif

open Set PowerSeries DSS.CentreSeries DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeNode DSS.EchoFreeDecay DSS.EchoFreeCone DSS.EchoFreeSigns DSS.EchoFreeAlgebra DSS.EchoFreeCapstone
open scoped PowerSeries Topology
open Filter

noncomputable section

/-- **The rate of convergence of r.** If r′ = r h on (0, v₀) with |h| ≤ L w^(ε−1) and |r| ≤ R, then r has a limit C at 0⁺ and
|r(w) − C| ≤ (L R/ε) w^ε. -/
theorem rate_lemma {r h : ℝ → ℝ} {v0 ε L R : ℝ} (hε : 0 < ε) (hL : 0 ≤ L) (hR : 0 ≤ R) (hv0 : 0 < v0)
    (hd : ∀ w ∈ Set.Ioo 0 v0, HasDerivAt r (r w * h w) w) (hh : ∀ w ∈ Set.Ioo 0 v0, |h w| ≤ L * w ^ (ε - 1))
    (hr : ∀ w ∈ Set.Ioo 0 v0, |r w| ≤ R) :
    ∃ C : ℝ, Tendsto r (𝓝[>] 0) (𝓝 C) ∧ ∀ w ∈ Set.Ioo 0 v0, |r w - C| ≤ L * R / ε * w ^ ε := by
  set A : ℝ := L * R / ε with hA
  have hA0 : 0 ≤ A := by positivity
  have hWd : ∀ w ∈ Set.Ioo 0 v0, HasDerivAt (fun w : ℝ => A * w ^ ε) (L * R * w ^ (ε - 1)) w := by
    intro w hw
    have h2 := (Real.hasDerivAt_rpow_const (p := ε) (x := w) (Or.inl hw.1.ne')).const_mul A
    refine h2.congr_deriv ?_
    rw [hA]; field_simp
  have hpow : ∀ w ∈ Set.Ioo 0 v0, 0 ≤ L * R * w ^ (ε - 1) := fun w hw => by
    have := Real.rpow_nonneg hw.1.le (ε - 1); positivity
  have hbd : ∀ w ∈ Set.Ioo 0 v0, |r w * h w| ≤ L * R * w ^ (ε - 1) := by
    intro w hw
    rw [abs_mul]
    calc |r w| * |h w| ≤ R * (L * w ^ (ε - 1)) := mul_le_mul (hr w hw) (hh w hw) (abs_nonneg _) hR
      _ = L * R * w ^ (ε - 1) := by ring
  have hmono : MonotoneOn (fun w => r w + A * w ^ ε) (Set.Ioo 0 v0) := by
    refine monotoneOn_of_deriv_nonneg (convex_Ioo 0 v0)
      (fun w hw => ((hd w hw).add (hWd w hw)).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => ((hd w hw).add (hWd w hw)).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      have hdw : HasDerivAt (fun w => r w + A * w ^ ε) (r w * h w + L * R * w ^ (ε - 1)) w := (hd w hw).add (hWd w hw)
      rw [hdw.deriv]
      have := (abs_le.mp (hbd w hw)).1
      linarith
  have hanti : AntitoneOn (fun w => r w - A * w ^ ε) (Set.Ioo 0 v0) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioo 0 v0)
      (fun w hw => ((hd w hw).sub (hWd w hw)).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]; exact fun w hw => ((hd w hw).sub (hWd w hw)).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro w hw
      have hdw : HasDerivAt (fun w => r w - A * w ^ ε) (r w * h w - L * R * w ^ (ε - 1)) w := (hd w hw).sub (hWd w hw)
      rw [hdw.deriv]
      have := (abs_le.mp (hbd w hw)).2
      linarith
  have hbdd : BddBelow ((fun w => r w + A * w ^ ε) '' Set.Ioo 0 v0) := by
    refine ⟨-R, ?_⟩
    rintro _ ⟨w, hw, rfl⟩
    have := (abs_le.mp (hr w hw)).1
    have : 0 ≤ A * w ^ ε := by have := Real.rpow_nonneg hw.1.le ε; positivity
    simp only; linarith
  have hlim := hmono.tendsto_nhdsWithin_Ioo_right (Set.nonempty_Ioo.mpr hv0) hbdd
  have hlin : Tendsto (fun w : ℝ => A * w ^ ε) (𝓝[>] 0) (𝓝 0) := by
    have h := (Real.continuousAt_rpow_const 0 ε (Or.inr hε.le)).tendsto
    rw [Real.zero_rpow hε.ne'] at h
    have := (h.const_mul A).mono_left (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa using this
  have hrlim : Tendsto r (𝓝[>] 0) (𝓝 (sInf ((fun w => r w + A * w ^ ε) '' Set.Ioo 0 v0))) := by
    have := hlim.sub hlin
    rw [sub_zero] at this
    refine this.congr' ?_
    filter_upwards with w
    simp
  refine ⟨_, hrlim, fun w hw => ?_⟩
  set C := sInf ((fun w => r w + A * w ^ ε) '' Set.Ioo 0 v0) with hC
  have e1 : ∀ᶠ w' in 𝓝[>] (0 : ℝ), r w' + A * w' ^ ε ≤ r w + A * w ^ ε ∧ r w - A * w ^ ε ≤ r w' - A * w' ^ ε := by
    filter_upwards [Ioo_mem_nhdsGT hw.1] with w' hw'
    have hw'' : w' ∈ Set.Ioo 0 v0 := ⟨hw'.1, hw'.2.trans hw.2⟩
    exact ⟨hmono hw'' hw hw'.2.le, hanti hw'' hw hw'.2.le⟩
  have hup : Tendsto (fun w' => r w + A * w ^ ε - A * w' ^ ε) (𝓝[>] 0) (𝓝 (r w + A * w ^ ε - 0)) := tendsto_const_nhds.sub hlin
  have hlo : Tendsto (fun w' => r w - A * w ^ ε + A * w' ^ ε) (𝓝[>] 0) (𝓝 (r w - A * w ^ ε + 0)) := tendsto_const_nhds.add hlin
  have c1 : C ≤ r w + A * w ^ ε - 0 :=
    le_of_tendsto_of_tendsto hrlim hup (e1.mono fun w' h => by linarith [h.1])
  have c2 : r w - A * w ^ ε + 0 ≤ C :=
    le_of_tendsto_of_tendsto hlo hrlim (e1.mono fun w' h => by linarith [h.2])
  rw [abs_le]
  constructor <;> linarith

/-- `s_decay` with its constant: ψ² ≤ max (ψ(w₁)²/w₁^(1+ε), Y²) w^(1+ε). -/
theorem s_decay_explicit {n N κ w1 : ℝ} {ψ ψ' : ℝ → ℝ} (hn : 1 < n) (hN : 0 < N) (hκ : κ = 2 * N / n - 1) (hκ0 : 0 ≤ κ)
    (hw11 : w1 ≤ 1)
    (hs : ∀ w ∈ Ioc 0 w1, (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w)) ≤
      2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)))
    (hd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt ψ (ψ' w) (Ioc 0 w1) w)
    (hode : ∀ w ∈ Ioc 0 w1, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hpos : ∀ w ∈ Ioc 0 w1, 0 < ψ w) (hg : ∀ w ∈ Ioc 0 w1, ψ w ^ 2 < 2 * w) :
    ∀ w ∈ Ioc 0 w1, ψ w ^ 2 ≤ max (ψ w1 ^ 2 / w1 ^ (1 + (n - 1) / (2 * (n + 1)))) ((4 * n * (n + 1) / ((2 * n + 1) * (n - 1))) ^ 2) *
      w ^ (1 + (n - 1) / (2 * (n + 1))) := by
  have hn0 : 0 < n := by linarith
  have hn1 : 0 < n - 1 := by linarith
  set ε : ℝ := (n - 1) / (2 * (n + 1)) with hε
  have hε0 : 0 < ε := by rw [hε]; positivity
  have hε1 : ε < 1 := by rw [hε, div_lt_one (by positivity)]; linarith
  set Y : ℝ := 4 * n * (n + 1) / ((2 * n + 1) * (n - 1)) with hY
  have hY0 : 0 < Y := by rw [hY]; positivity
  set f : ℝ → ℝ := fun w => ψ w ^ 2 / w ^ (1 + ε) with hf
  set f' : ℝ → ℝ := fun w =>
    (2 * ψ w * ψ' w * w ^ (1 + ε) - ψ w ^ 2 * ((1 + ε) * w ^ ε)) / (w ^ (1 + ε)) ^ 2 with hf'
  have hfd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt f (f' w) (Ioc 0 w1) w := by
    intro w hw
    have hwp : 0 < w := hw.1
    have h1 := ((hd w hw).pow 2)
    have h2 := (Real.hasDerivAt_rpow_const (p := 1 + ε) (x := w) (Or.inl hwp.ne')).hasDerivWithinAt (s := Ioc 0 w1)
    have hA : 0 < w ^ (1 + ε) := Real.rpow_pos_of_pos hwp _
    have h3 := h1.div h2 hA.ne'
    refine h3.congr_deriv ?_
    have : w ^ (1 + ε - 1) = w ^ ε := by congr 1; ring
    simp only [hf', this, Pi.pow_apply]
    push_cast
    ring
  set T0 : ℝ := max (f w1) (Y ^ 2) with hT0
  have h1 : f w1 ≤ T0 := le_max_left _ _
  have hmain : ∀ w ∈ Ioc 0 w1, f w ≤ T0 := by
    refine barrier_down hfd h1 ?_
    intro w hw hlt
    have hwp : 0 < w := hw.1
    have hwA : 0 < w ^ (1 + ε) := Real.rpow_pos_of_pos hwp _
    have hψp := hpos w hw
    -- ψ > Y w
    have hrp : w ^ (1 + ε) = w * w ^ ε := by rw [Real.rpow_add hwp, Real.rpow_one]
    have hwε : w ≤ w ^ ε := by
      have := Real.rpow_le_rpow_of_exponent_ge hwp (hw.2.trans hw11) hε1.le
      simpa using this
    have hlt2 : Y ^ 2 < f w := lt_of_le_of_lt (le_max_right _ _) hlt
    have hlt3 : Y ^ 2 * w ^ (1 + ε) < ψ w ^ 2 := by
      simp only [hf] at hlt2
      rwa [lt_div_iff₀ hwA] at hlt2
    have hψY : Y * w < ψ w := by
      by_contra hcon
      push Not at hcon
      have hsq : ψ w ^ 2 ≤ Y ^ 2 * w ^ 2 := by nlinarith
      have : Y ^ 2 * w ^ 2 ≤ Y ^ 2 * w ^ (1 + ε) := by
        rw [hrp]
        have : w ^ 2 ≤ w * w ^ ε := by nlinarith
        exact mul_le_mul_of_nonneg_left this (sq_nonneg _)
      linarith
    -- the small condition
    have hψs : ψ w < Real.sqrt (2 * w) := by
      rw [Real.lt_sqrt hψp.le]; exact hg w hw
    have hsm : (1 + ε) * ((1 + κ) * w + 2 * κ * ψ w) ≤ 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by
      have h1 := hs w hw
      have h2 : 2 * κ * ψ w ≤ 2 * κ * Real.sqrt (2 * w) :=
        mul_le_mul_of_nonneg_left hψs.le (by positivity)
      have h3 : 0 < 1 + ε := by linarith
      nlinarith
    have hineq := decay_ineq hn hN hκ hκ0 hε hY hwp hψY (hg w hw) hsm
    have hD : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2 := by positivity
    have hode' := hode w hw
    have h4 : (1 + ε) * ψ w ≤ 2 * w * ψ' w := by
      have : (1 + ε) * ψ w * (w * (w + 2) + κ * (w + ψ w) ^ 2) ≤
          2 * w * ψ' w * (w * (w + 2) + κ * (w + ψ w) ^ 2) := by
        have := hineq
        nlinarith
      exact le_of_mul_le_mul_right this hD
    simp only [hf']
    apply div_nonneg _ (by positivity)
    have e : 2 * ψ w * ψ' w * w ^ (1 + ε) - ψ w ^ 2 * ((1 + ε) * w ^ ε) =
        ψ w * w ^ ε * (2 * w * ψ' w - (1 + ε) * ψ w) := by rw [hrp]; ring
    rw [e]
    have : 0 ≤ 2 * w * ψ' w - (1 + ε) * ψ w := by linarith
    positivity
  intro w hw
  have hwA : 0 < w ^ (1 + ε) := Real.rpow_pos_of_pos hw.1 _
  have := hmain w hw
  simp only [hf] at this
  rw [div_le_iff₀ hwA] at this
  exact this


/-- r = (ψ − ψ₀)/w^N has r′ = r h for two solutions of the plane system, with h = H − N/w. -/
theorem rderiv {κ N w : ℝ} {ψ0 ψ0' ψ ψ' : ℝ → ℝ} (hwp : 0 < w) (h0 : HasDerivAt ψ0 (ψ0' w) w)
    (e0 : (w * (w + 2) + κ * (w + ψ0 w) ^ 2) * ψ0' w = 2 * N * ((1 + w) * ψ0 w - w))
    (h1 : HasDerivAt ψ (ψ' w) w)
    (e1 : (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hD1 : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2) :
    HasDerivAt (fun w => (ψ w - ψ0 w) / w ^ N)
      (((ψ w - ψ0 w) / w ^ N) * ((2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
        (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2) - N / w)) w := by
  have hz' := h1.sub h0
  have hp := Real.hasDerivAt_rpow_const (p := N) (x := w) (Or.inl hwp.ne')
  have hA : 0 < w ^ N := Real.rpow_pos_of_pos hwp N
  have hq := hz'.div hp hA.ne'
  refine hq.congr_deriv ?_
  have key : (w * (w + 2) + κ * (w + ψ w) ^ 2) * (ψ' w - ψ0' w) =
      (ψ w - ψ0 w) * (2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) := by
    linear_combination e1 - e0
  have hsum : (w + ψ0 w) + (ψ w - ψ0 w) = w + ψ w := by ring
  have hzp : ψ' w - ψ0' w = (ψ w - ψ0 w) * ((2 * N * (1 + w) - κ * (2 * (w + ψ0 w) + (ψ w - ψ0 w)) * ψ0' w) /
      (w * (w + 2) + κ * ((w + ψ0 w) + (ψ w - ψ0 w)) ^ 2)) := by
    rw [hsum, mul_div_assoc', eq_div_iff hD1.ne']
    linarith [key]
  have hpow : w ^ (N - 1) = w ^ N / w := Real.rpow_sub_one hwp.ne' N
  simp only [Pi.sub_apply]
  rw [hpow, show (ψ' w - ψ0' w) = _ from hzp]
  field_simp

/-- The constant L of `center_curve_deviation`, as a function of (n, N, T). -/
def Lf (n N T : ℝ) : ℝ :=
  (N + 2 * N * (2 * N / n - 1) * (1 + 2 * slowB N) ^ 2 + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) *
    (2 * (1 + 2 * slowB N) + 1 / 2)) / 2 + (2 * N * (2 * N / n - 1) + (2 * N / n - 1) * (N * (2 * (2 * slowB N) + 1)) / 2) / 2 *
    (2 * |T| + 2 * (2 * slowB N) ^ 2)

/-- r = (ψ − ψ₀)/w^N for the plane solution ψ = 1 − χ(1 + w) and the slow curve ψ₀. -/
def rr (n N : ℝ) (χ : ℝ → ℝ) (w : ℝ) : ℝ := ((1 - χ (1 + w)) - ev (ser (echoA n N)) w) / w ^ N

/-- **|H − N/w| ≤ L w^(ε−1), with L = `Lf n N T`.** -/
theorem H_bound_explicit {n N T wa c w2 : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hc : 0 < c)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hT : ∀ w ∈ Ioc 0 wa, (1 - χ (1 + w)) ^ 2 ≤ T * w ^ (1 + (n - 1) / (2 * (n + 1))))
    (hw2 : 0 < w2) (hw2a : w2 ≤ wa) (hw2ρ : w2 ≤ slowRho n N c / 2) (hw21 : w2 ≤ 1) :
    ∀ w ∈ Set.Ioo 0 w2, |(2 * N * (1 + w) - (2 * N / n - 1) * (2 * (w + ev (ser (echoA n N)) w) +
        (1 - χ (1 + w) - ev (ser (echoA n N)) w)) * ev (d⁄dX (ser (echoA n N))) w) /
        (w * (w + 2) + (2 * N / n - 1) * ((w + ev (ser (echoA n N)) w) + (1 - χ (1 + w) - ev (ser (echoA n N)) w)) ^ 2) -
          N / w| ≤ Lf n N T * w ^ ((n - 1) / (2 * (n + 1)) - 1) := by
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  have hκ0 : 0 ≤ 2 * N / n - 1 := by rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκ' : kap n N = 2 * N / n - 1 := rfl
  have hρ0 : 0 < slowRho n N c := slowRho_pos hc hN1
  have hε0 : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  have hε1 : (n - 1) / (2 * (n + 1)) ≤ 1 := by
    rw [div_le_one (by positivity)]; linarith
  have hB0 : 0 < slowB N := slowB_pos hN1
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

/-- **The center's curve next to the slow curve, with explicit constants.** For a cone solution χ on (1, b] with ψ² ≤ T w^(1+ε) on
(0, w_a], the quotient r = (ψ − ψ₀)/w^N has a limit C at 0⁺ and |r(w) − C| ≤ (L/ε) (|r(v)| e^((L/ε) v^ε)) w^ε for 0 < w < v < w₂,
with L = `Lf n N T`, whenever w₂ ≤ w_a, b − 1, ρ/2, 1 (ρ = `slowRho n N c`). -/
theorem dev_explicit {n N b T wa c w2 : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hc : 0 < c)
    (hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|)
    (hode : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y))
    (hT : ∀ w ∈ Ioc 0 wa, (1 - χ (1 + w)) ^ 2 ≤ T * w ^ (1 + (n - 1) / (2 * (n + 1))))
    (hw2 : 0 < w2) (hw2a : w2 ≤ wa) (hw2b : w2 ≤ b - 1) (hw2ρ : w2 ≤ slowRho n N c / 2) (hw21 : w2 ≤ 1) :
    ∃ C : ℝ, Tendsto (rr n N χ) (𝓝[>] 0) (𝓝 C) ∧ ∀ v ∈ Set.Ioo 0 w2, ∀ w ∈ Set.Ioo 0 v,
      |rr n N χ w - C| ≤ Lf n N T / ((n - 1) / (2 * (n + 1))) *
        (|rr n N χ v| * Real.exp (Lf n N T / ((n - 1) / (2 * (n + 1))) * v ^ ((n - 1) / (2 * (n + 1))))) *
        w ^ ((n - 1) / (2 * (n + 1))) := by
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  have hκ0 : 0 ≤ 2 * N / n - 1 := by rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hκ' : kap n N = 2 * N / n - 1 := rfl
  have hρ0 : 0 < slowRho n N c := slowRho_pos hc hN1
  have hε0 : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  have hε1 : (n - 1) / (2 * (n + 1)) ≤ 1 := by
    rw [div_le_one (by positivity)]; linarith
  have hB0 : 0 < slowB N := slowB_pos hN1
  obtain ⟨hΨd, hΨe, hΨpos⟩ := plane_from_cone (κ := 2 * N / n - 1) (N := N) hκ0 hw2b hode hcone
  have hcurve0 := fun w (hw : w ∈ Set.Ioo 0 w2) => slow_curve (n := n) hc hN1 hden
    (by rw [abs_of_pos hw.1]; linarith [hw.2] : |w| < slowRho n N c)
  have hbd := H_bound_explicit (n := n) (N := N) (T := T) (wa := wa) (c := c) (w2 := w2) (χ := χ) hn hN hN1 hc hden hT hw2 hw2a hw2ρ hw21
  have hC := deviation_pow (κ := 2 * N / n - 1) (N := N) (w1 := w2) (ε := (n - 1) / (2 * (n + 1)))
    (L := Lf n N T)
    (ψ0 := ev (ser (echoA n N))) (ψ0' := fun w => ev (d⁄dX (ser (echoA n N))) w)
    (ψ := fun w => 1 - χ (1 + w)) (ψ' := fun w => -fld (2 * N / n - 1) N (1 + w) (χ (1 + w))) hN1 hε0
    (by unfold Lf; positivity) hw2
    (fun w hw => (hcurve0 w hw).1) (fun w hw => by have := (hcurve0 w hw).2; rwa [hκ'] at this)
    hΨd hΨe (fun w hw => by have := hw.1; positivity) hbd
  obtain ⟨hC1, C, hC2⟩ := hC
  have hD : ∀ w ∈ Set.Ioo 0 w2, 0 < w * (w + 2) + (2 * N / n - 1) * (w + (1 - χ (1 + w))) ^ 2 := fun w hw => by
    have := hw.1; positivity
  have hrd : ∀ w ∈ Set.Ioo 0 w2, HasDerivAt (rr n N χ) (rr n N χ w *
      ((2 * N * (1 + w) - (2 * N / n - 1) * (2 * (w + ev (ser (echoA n N)) w) + (1 - χ (1 + w) - ev (ser (echoA n N)) w)) *
        ev (d⁄dX (ser (echoA n N))) w) /
        (w * (w + 2) + (2 * N / n - 1) * ((w + ev (ser (echoA n N)) w) + (1 - χ (1 + w) - ev (ser (echoA n N)) w)) ^ 2) - N / w)) w := by
    intro w hw
    have := rderiv (κ := 2 * N / n - 1) (N := N) (ψ0 := ev (ser (echoA n N))) (ψ0' := fun w => ev (d⁄dX (ser (echoA n N))) w)
      (ψ := fun w => 1 - χ (1 + w)) (ψ' := fun w => -fld (2 * N / n - 1) N (1 + w) (χ (1 + w))) hw.1
      (hcurve0 w hw).1 (by have := (hcurve0 w hw).2; rwa [hκ'] at this) (hΨd w hw) (hΨe w hw) (hD w hw)
    exact this
  refine ⟨C, hC2, fun v hv w hw => ?_⟩
  set Λ : ℝ := Lf n N T / ((n - 1) / (2 * (n + 1))) with hΛ
  have hL0 : 0 ≤ Lf n N T := by unfold Lf; positivity
  have hΛ0 : 0 ≤ Λ := by rw [hΛ]; positivity
  set R : ℝ := |rr n N χ v| * Real.exp (Λ * v ^ ((n - 1) / (2 * (n + 1)))) with hR
  have hR0 : 0 ≤ R := by positivity
  have hvw : ∀ w' ∈ Set.Ioo 0 v, |rr n N χ w'| ≤ R := by
    intro w' hw'
    have h2 := (hC1 v hv w' hw').2
    have hwε : 0 ≤ w' ^ ((n - 1) / (2 * (n + 1))) := Real.rpow_nonneg hw'.1.le _
    have hex : Real.exp (2 * (Λ * (v ^ ((n - 1) / (2 * (n + 1))) - w' ^ ((n - 1) / (2 * (n + 1)))))) ≤
        Real.exp (2 * (Λ * v ^ ((n - 1) / (2 * (n + 1))))) := by
      apply Real.exp_le_exp.mpr
      have : 0 ≤ Λ * w' ^ ((n - 1) / (2 * (n + 1))) := by positivity
      nlinarith
    have h3 : rr n N χ w' ^ 2 ≤ R ^ 2 := by
      calc rr n N χ w' ^ 2 ≤ rr n N χ v ^ 2 * Real.exp (2 * (Λ * (v ^ ((n - 1) / (2 * (n + 1))) - w' ^ ((n - 1) / (2 * (n + 1)))))) := by
            simpa [rr, div_pow] using h2
        _ ≤ rr n N χ v ^ 2 * Real.exp (2 * (Λ * v ^ ((n - 1) / (2 * (n + 1))))) :=
            mul_le_mul_of_nonneg_left hex (sq_nonneg _)
        _ = R ^ 2 := by rw [hR, mul_pow, sq_abs, ← Real.exp_nat_mul]; push_cast; ring_nf
    exact abs_le_of_sq_le_sq' h3 hR0 |> fun h => abs_le.mpr h
  have hvsub : ∀ w' ∈ Set.Ioo 0 v, w' ∈ Set.Ioo 0 w2 := fun w' hw' => ⟨hw'.1, hw'.2.trans hv.2⟩
  obtain ⟨C', hC'1, hC'2⟩ := rate_lemma (r := rr n N χ)
    (h := fun w' => (2 * N * (1 + w') - (2 * N / n - 1) * (2 * (w' + ev (ser (echoA n N)) w') + (1 - χ (1 + w') - ev (ser (echoA n N)) w')) *
        ev (d⁄dX (ser (echoA n N))) w') /
        (w' * (w' + 2) + (2 * N / n - 1) * ((w' + ev (ser (echoA n N)) w') + (1 - χ (1 + w') - ev (ser (echoA n N)) w')) ^ 2) - N / w')
    (v0 := v) (ε := (n - 1) / (2 * (n + 1))) (L := Lf n N T) (R := R) hε0 hL0 hR0 hv.1
    (fun w' hw' => hrd w' (hvsub w' hw')) (fun w' hw' => hbd w' (hvsub w' hw')) hvw
  have hCC : C' = C := tendsto_nhds_unique hC'1 hC2
  rw [← hCC]
  refine (hC'2 w hw).trans (le_of_eq ?_)
  rw [hΛ]; ring

/-- **`cone_s_decay` with its constant.** For a cone solution χ on (1, b] with g > 0 and w₁ ≤ 1, b − 1 small enough that
(1 + ε)((1 + κ) w + 2 κ √(2 w)) ≤ M₂ on (0, w₁]: ψ² ≤ max (2/w₁^ε, Y²) w^(1+ε) on (0, w₁]. -/
theorem cone_s_decay_explicit {n N b w1 : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : 0 < N) (hκ0 : 0 ≤ 2 * N / n - 1)
    (hw1 : 0 < w1) (hw11 : w1 ≤ 1) (hw1b : w1 ≤ b - 1)
    (hs : ∀ w ∈ Ioc 0 w1, (1 + (n - 1) / (2 * (n + 1))) * ((1 + (2 * N / n - 1)) * w + 2 * (2 * N / n - 1) * Real.sqrt (2 * w)) ≤
      2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)))
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    ∀ w ∈ Ioc 0 w1, (1 - χ (1 + w)) ^ 2 ≤
      max (2 / w1 ^ ((n - 1) / (2 * (n + 1)))) ((4 * n * (n + 1) / ((2 * n + 1) * (n - 1))) ^ 2) *
        w ^ (1 + (n - 1) / (2 * (n + 1))) := by
  have hn0 : 0 < n := by linarith
  set κ : ℝ := 2 * N / n - 1 with hκdef
  have hmem : ∀ w ∈ Ioc 0 w1, 1 + w ∈ Ioc 1 b := fun w hw =>
    ⟨by linarith [hw.1], by linarith [hw.2]⟩
  set ψ : ℝ → ℝ := fun w => 1 - χ (1 + w) with hψ
  set ψ' : ℝ → ℝ := fun w => -fld κ N (1 + w) (χ (1 + w)) with hψ'
  have hd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt ψ (ψ' w) (Ioc 0 w1) w := by
    intro w hw
    have h1 : HasDerivWithinAt (fun w : ℝ => 1 + w) 1 (Ioc 0 w1) w := (hasDerivWithinAt_id w _).const_add 1
    have hmaps : MapsTo (fun w : ℝ => 1 + w) (Ioc 0 w1) (Ioc 1 b) := fun w hw => hmem w hw
    have h2 := (hf (1 + w) (hmem w hw)).scomp w h1 hmaps
    have h3 := h2.const_sub 1
    refine h3.congr_deriv ?_
    simp [hψ']
  have hode : ∀ w ∈ Ioc 0 w1, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w) := by
    intro w hw
    have hwp : 0 < w := hw.1
    have hD : 0 < w * (w + 2) + κ * (w + ψ w) ^ 2 := by positivity
    have e := fld_eq κ N w (ψ w)
    have hχ : 1 - ψ w = χ (1 + w) := by simp [hψ]
    rw [hχ] at e
    have : ψ' w = planeField κ N w (ψ w) := by
      simp only [hψ']; rw [e]; ring
    rw [this]
    unfold planeField
    field_simp
  have hpos : ∀ w ∈ Ioc 0 w1, 0 < ψ w := by
    intro w hw
    obtain ⟨h0, h1, -⟩ := hcone (1 + w) (hmem w hw)
    have hwp : 0 < w := hw.1
    simp only [hψ]
    nlinarith
  have hg : ∀ w ∈ Ioc 0 w1, ψ w ^ 2 < 2 * w := by
    intro w hw
    obtain ⟨h0, h1, h2⟩ := hcone (1 + w) (hmem w hw)
    have hwp : 0 < w := hw.1
    have hχ1 : χ (1 + w) < 1 := by nlinarith
    unfold gg at h2
    simp only [hψ]
    nlinarith
  have hmain := s_decay_explicit (n := n) (N := N) (κ := κ) (w1 := w1) hn hN hκdef hκ0 hw11 hs hd hode hpos hg
  intro w hw
  refine (hmain w hw).trans ?_
  have hε0 : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  have hwA : 0 < w ^ (1 + (n - 1) / (2 * (n + 1))) := Real.rpow_pos_of_pos hw.1 _
  refine mul_le_mul_of_nonneg_right (max_le_max ?_ le_rfl) hwA.le
  have h1w : ψ w1 ^ 2 < 2 * w1 := hg w1 ⟨hw1, le_rfl⟩
  have hw1A : 0 < w1 ^ (1 + (n - 1) / (2 * (n + 1))) := Real.rpow_pos_of_pos hw1 _
  rw [div_le_div_iff₀ hw1A (Real.rpow_pos_of_pos hw1 _)]
  have : w1 ^ (1 + (n - 1) / (2 * (n + 1))) = w1 * w1 ^ ((n - 1) / (2 * (n + 1))) := by
    rw [Real.rpow_add hw1, Real.rpow_one]
  rw [this]
  nlinarith [Real.rpow_pos_of_pos hw1 ((n - 1) / (2 * (n + 1)))]

/-- **The plane solution from a start in the cone with g > 0.** -/
theorem plane_sol {n N y₁ χ₁ : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hy : 1 < y₁) (h0 : 0 < χ₁) (h1 : y₁ * χ₁ < 1)
    (hg : 0 < gg y₁ χ₁) :
    ∃ χ : ℝ → ℝ, χ y₁ = χ₁ ∧
      (∀ y ∈ Ioc 1 y₁, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 y₁) y) ∧
      (∀ y ∈ Ioc 1 y₁, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) := by
  have hN0 : 0 < N := by linarith
  have hκ0 : 0 ≤ 2 * N / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ (by linarith)]; linarith
  have hκN : 1 + (2 * N / n - 1) < 2 * N := by
    have : 2 * N / n < 2 * N := by
      rw [div_lt_iff₀ (by linarith)]; nlinarith
    linarith
  obtain ⟨χ, hχb, hode, hcone⟩ := cone_exists_Ioc (κ := 2 * N / n - 1) (N := N) hκ0 hN0 hy h0 h1
  have hg0 : 0 < gg y₁ (χ y₁) := by rw [hχb]; exact hg
  have hS4 := S4_invariant_Ioc hκ0 hκN hode hcone hg0
  exact ⟨χ, hχb, hode, fun y hy => ⟨(hcone y hy).1, (hcone y hy).2, hS4 y hy⟩⟩

/-- The data of the center's curve for the parameter N: the datum a with 2a² = 1 − n/(2N), a start x₁ in the cone (x < c, 0 < χ,
y χ < 1, g > 0, y strictly decreasing in x on (0, x₁]) and the plane solution χ through its end point (y(x₁), χ(x₁)). -/
def ValidCenter (n N a x₁ : ℝ) (χ : ℝ → ℝ) : Prop :=
  0 < a ∧ 2 * a ^ 2 = 1 - n / (2 * N) ∧ 0 < x₁ ∧ x₁ < rho0 n a ∧
  (∀ x ∈ Ioc 0 x₁, x < ev (cS n a) x ∧ 0 < chic n a x ∧ yc n a x * chic n a x < 1 ∧
    0 < gg (yc n a x) (chic n a x) ∧ dyc n a x < 0) ∧
  χ (yc n a x₁) = chic n a x₁ ∧
  (∀ y ∈ Ioc 1 (yc n a x₁), HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 (yc n a x₁)) y) ∧
  (∀ y ∈ Ioc 1 (yc n a x₁), 0 < χ y ∧ y * χ y < 1)

/-- A start from `center_start_unif` and the plane solution through its end point give a `ValidCenter`. -/
theorem valid_of_start {n N a x₁ : ℝ} (hn : 1 < n) (hN : n / 2 < N) (ha : 0 < a) (h2a : 2 * a ^ 2 = 1 - n / (2 * N))
    (hx₁ : 0 < x₁) (hρ : x₁ < rho0 n a)
    (hst : ∀ x ∈ Ioc 0 x₁, x < ev (cS n a) x ∧ 0 < chic n a x ∧ yc n a x * chic n a x < 1 ∧
      0 < gg (yc n a x) (chic n a x) ∧ dyc n a x < 0) :
    ∃ χ : ℝ → ℝ, ValidCenter n N a x₁ χ ∧ ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y) := by
  obtain ⟨hxc, hχ1, hyχ1, hg1, -⟩ := hst x₁ ⟨hx₁, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁]; linarith
  obtain ⟨χ, hχb, hode, hcone⟩ := plane_sol hn hN hy1 hχ1 hyχ1 hg1
  exact ⟨χ, ⟨ha, h2a, hx₁, hρ, hst, hχb, hode, fun y hy => ⟨(hcone y hy).1, (hcone y hy).2.1⟩⟩,
    fun y hy => (hcone y hy).2.2⟩

/-- **The plane solution does not depend on the start x₁.** Two `ValidCenter` data with the same N and a agree on (1, y(x₁)] for
x₂ ≤ x₁: along the center's curve both are solutions of dχ/dx = fld · dy/dx (y strictly decreasing), so they agree from x₂ to x₁
(Grönwall), and then by `cone_unique`. -/
theorem valid_agree {n N a x₁ x₂ : ℝ} {χ χ₂ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N)
    (h₁ : ValidCenter n N a x₁ χ) (h₂ : ValidCenter n N a x₂ χ₂) (hx : x₂ ≤ x₁) :
    ∀ y ∈ Ioc 1 (yc n a x₁), χ y = χ₂ y := by
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst₁, hb₁, hd₁, hc₁⟩ := h₁
  obtain ⟨-, -, hx₂0, hρ₂, hst₂, hb₂, hd₂, hc₂⟩ := h₂
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  have hnN : 0 < n / (2 * N) := by positivity
  have ha2 : 2 * a ^ 2 < 1 := by rw [h2a]; linarith
  have hκ0 : 0 ≤ 2 * N / n - 1 := by rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have h1a : 1 - 2 * a ^ 2 = n / (2 * N) := by linarith
  have hNa : Nof n a = N := by unfold Nof; rw [h1a]; field_simp
  have hka : kof a = 2 * N / n - 1 := by
    unfold kof; rw [h1a, h2a]; field_simp
  have hρ : ∀ x ∈ Ioc 0 x₁, |x| < rho0 n a := fun x hx => by
    rw [abs_of_pos hx.1]; exact lt_of_le_of_lt hx.2 hρ₁
  have hder : ∀ x ∈ Ioc 0 x₁, HasDerivAt (yc n a) (dyc n a x) x ∧
      HasDerivAt (chic n a) (fld (2 * N / n - 1) N (yc n a x) (chic n a x) * dyc n a x) x := by
    intro x hx
    obtain ⟨hy', hχ'⟩ := center_curve_ode hn ha ha2 (hρ x hx) hx.1 (hst₁ x hx).1
    rw [hka, hNa] at hχ'
    exact ⟨hy', hχ'⟩
  have hy1 : ∀ x ∈ Ioc 0 x₁, 1 < yc n a x := fun x hx => by
    unfold yc; rw [lt_div_iff₀ hx.1]; linarith [(hst₁ x hx).1]
  have hanti : StrictAntiOn (yc n a) (Ioc 0 x₁) := by
    refine strictAntiOn_of_deriv_neg (convex_Ioc 0 x₁) (fun x hx => (hder x hx).1.continuousAt.continuousWithinAt)
      (fun x hx => ?_)
    rw [interior_Ioc] at hx
    rw [(hder x ⟨hx.1, hx.2.le⟩).1.deriv]
    exact (hst₁ x ⟨hx.1, hx.2.le⟩).2.2.2.2
  have hI : Icc x₂ x₁ ⊆ Ioc 0 x₁ := fun x hx => ⟨lt_of_lt_of_le hx₂0 hx.1, hx.2⟩
  have hyle : ∀ x ∈ Icc x₂ x₁, yc n a x₁ ≤ yc n a x ∧ yc n a x ≤ yc n a x₂ := fun x hxx =>
    ⟨hanti.antitoneOn (hI hxx) ⟨hx₁0, le_rfl⟩ hxx.2, hanti.antitoneOn ⟨hx₂0, hx⟩ (hI hxx) hxx.1⟩
  have hyx₂1 : yc n a x₁ ≤ yc n a x₂ := (hyle x₂ ⟨le_rfl, hx⟩).1
  have hy11 : 1 < yc n a x₁ := hy1 x₁ ⟨hx₁0, le_rfl⟩
  -- the bound on dy/dx
  have hdycc : ContinuousOn (dyc n a) (Icc x₂ x₁) := by
    obtain ⟨hb, hc, hp, hm⟩ := ok_built (a := a) hn
    intro x hx
    have hxρ := hρ x (hI hx)
    have c1 : ContinuousAt (ev (d⁄dX (cS n a))) x := (hasDerivAt_ev hc.deriv hxρ).continuousAt
    have c2 : ContinuousAt (ev (cS n a)) x := (hasDerivAt_ev hc hxρ).continuousAt
    have hx0 : x ≠ 0 := (hI hx).1.ne'
    unfold dyc
    exact (((c1.mul continuousAt_id).sub c2).div (continuousAt_id.pow 2) (pow_ne_zero 2 hx0)).continuousWithinAt
  obtain ⟨D, hD⟩ := isCompact_Icc.exists_bound_of_continuousOn hdycc
  obtain ⟨K, hK⟩ := clField_lipschitz (κ := 2 * N / n - 1) (N := N) (a := yc n a x₁) (b := yc n a x₂) hκ0 hy11
  have hlip : ∀ y ∈ Icc (yc n a x₁) (yc n a x₂), ∀ u v : ℝ, 0 < u → y * u < 1 → 0 < v → y * v < 1 →
      |fld (2 * N / n - 1) N y u - fld (2 * N / n - 1) N y v| ≤ K * |u - v| := by
    intro y hy u v hu hu1 hv hv1
    have hyp : 0 < y := by linarith [hy.1]
    have hmem : ∀ {w : ℝ}, 0 < w → y * w < 1 → w ∈ Icc 0 (1 / y) := fun {w} h0 h1 =>
      ⟨h0.le, by rw [le_div_iff₀ hyp]; linarith⟩
    have h := (hK y hy).dist_le_mul u v
    have ex : clField (2 * N / n - 1) N y u = fld (2 * N / n - 1) N y u := by
      unfold clField; rw [cl_of_mem (hmem hu hu1).1 (hmem hu hu1).2]
    have ey : clField (2 * N / n - 1) N y v = fld (2 * N / n - 1) N y v := by
      unfold clField; rw [cl_of_mem (hmem hv hv1).1 (hmem hv hv1).2]
    rw [ex, ey] at h
    simpa [Real.dist_eq] using h
  set f : ℝ → ℝ := fun x => χ₂ (yc n a x) with hf
  set g : ℝ → ℝ := chic n a with hg
  have hcm : ∀ x ∈ Icc x₂ x₁, yc n a x ∈ Ioc 1 (yc n a x₂) := fun x hx => ⟨hy1 x (hI hx), (hyle x hx).2⟩
  have hfd : ∀ x ∈ Icc x₂ x₁, HasDerivWithinAt f (dyc n a x * fld (2 * N / n - 1) N (yc n a x) (f x)) (Icc x₂ x₁) x := by
    intro x hx
    have h1 := hd₂ (yc n a x) (hcm x hx)
    have h2 := (hder x (hI hx)).1.hasDerivWithinAt (s := Icc x₂ x₁)
    have h3 : HasDerivWithinAt (fun x => χ₂ (yc n a x)) (dyc n a x • fld (2 * N / n - 1) N (yc n a x) (χ₂ (yc n a x)))
        (Icc x₂ x₁) x := h1.scomp x h2 (fun x' hx' => hcm x' hx')
    rw [smul_eq_mul] at h3
    exact h3
  have hgd : ∀ x ∈ Icc x₂ x₁, HasDerivAt g (fld (2 * N / n - 1) N (yc n a x) (g x) * dyc n a x) x := fun x hx =>
    (hder x (hI hx)).2
  have hΔ0 : ∀ x ∈ Icc x₂ x₁, g x - f x = 0 := by
    refine eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right (f := fun x => g x - f x)
      (f' := fun x => fld (2 * N / n - 1) N (yc n a x) (g x) * dyc n a x - dyc n a x * fld (2 * N / n - 1) N (yc n a x) (f x))
      (K := |D| * K) (a := x₂) (b := x₁) ?_ ?_ ?_ ?_
    · intro x hx
      exact ((hgd x hx).continuousAt.continuousWithinAt).sub (hfd x hx).continuousWithinAt
    · intro x hx
      have hnh : Icc x₂ x₁ ∈ 𝓝[Ici x] x :=
        mem_nhdsGE_iff_exists_Icc_subset.2 ⟨x₁, hx.2, Icc_subset_Icc hx.1 le_rfl⟩
      exact ((hgd x ⟨hx.1, hx.2.le⟩).hasDerivWithinAt.sub (hfd x ⟨hx.1, hx.2.le⟩)).mono_of_mem_nhdsWithin hnh
    · simp only [hf, hg]; rw [hb₂]; ring
    · intro x hx
      have hxI : x ∈ Icc x₂ x₁ := ⟨hx.1, hx.2.le⟩
      have hyI : yc n a x ∈ Icc (yc n a x₁) (yc n a x₂) := hyle x hxI
      have hcf := hc₂ (yc n a x) (hcm x hxI)
      have hcg := hst₁ x (hI hxI)
      have hgy : yc n a x * g x < 1 := hcg.2.2.1
      have := hlip (yc n a x) hyI (g x) (f x) hcg.2.1 hgy hcf.1 hcf.2
      rw [Real.norm_eq_abs, Real.norm_eq_abs, show fld (2 * N / n - 1) N (yc n a x) (g x) * dyc n a x -
        dyc n a x * fld (2 * N / n - 1) N (yc n a x) (f x) = dyc n a x * (fld (2 * N / n - 1) N (yc n a x) (g x) -
        fld (2 * N / n - 1) N (yc n a x) (f x)) by ring, abs_mul]
      have hdD0 : ‖dyc n a x‖ ≤ D := hD x hxI
      have hdD : |dyc n a x| ≤ |D| := by rw [Real.norm_eq_abs] at hdD0; exact hdD0.trans (le_abs_self D)
      calc |dyc n a x| * |fld (2 * N / n - 1) N (yc n a x) (g x) - fld (2 * N / n - 1) N (yc n a x) (f x)|
          ≤ |D| * (K * |g x - f x|) := mul_le_mul hdD this (abs_nonneg _) (abs_nonneg _)
        _ = |D| * K * |g x - f x| := by ring
  have hx1 : g x₁ = f x₁ := by have := hΔ0 x₁ ⟨hx, le_rfl⟩; linarith
  have hχeq : χ₂ (yc n a x₁) = χ (yc n a x₁) := by
    have : chic n a x₁ = χ₂ (yc n a x₁) := hx1
    rw [← this, hb₁]
  intro y hy
  have hay : (1 + y) / 2 < y := by linarith [hy.1]
  have ha' : 1 < (1 + y) / 2 := by linarith [hy.1]
  have hsub1 : Icc ((1 + y) / 2) (yc n a x₁) ⊆ Ioc 1 (yc n a x₁) := fun z hz => ⟨by linarith [hz.1], hz.2⟩
  have hsub2 : Icc ((1 + y) / 2) (yc n a x₁) ⊆ Ioc 1 (yc n a x₂) := fun z hz => ⟨by linarith [hz.1], hz.2.trans hyx₂1⟩
  exact cone_unique (κ := 2 * N / n - 1) (N := N) (a := (1 + y) / 2) (b := yc n a x₁) (χ₁ := χ) (χ₂ := χ₂) hκ0 ha'
    (fun z hz => (hd₁ z (hsub1 hz)).mono hsub1) (fun z hz => hc₁ z (hsub1 hz))
    (fun z hz => (hd₂ z (hsub2 hz)).mono hsub2) (fun z hz => hc₂ z (hsub2 hz)) hχeq.symm ⟨hay.le, hy.2⟩


/-- **One T for all N in a range.** For N between Nlo and Nhi, n/2 < N, wd ≤ min (wd₀, 1, b − 1) with wd₀ small enough for (Nlo, κhi),
a cone solution χ on (1, b] with g > 0 has ψ² ≤ max (2/wd^ε, Y²) w^(1+ε) on (0, wd], T = max (2/wd^ε, Y²) independent of N. -/
theorem decay_unif {n Nlo Nhi N wd0 wd b : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : Nlo ≤ N) (hN' : N ≤ Nhi)
    (hNn : n / 2 < N)
    (hsm : ∀ w ∈ Ioc 0 wd0, (1 + (n - 1) / (2 * (n + 1))) * ((1 + (2 * Nhi / n - 1)) * w +
      2 * (2 * Nhi / n - 1) * Real.sqrt (2 * w)) ≤ 2 * Nlo * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)))
    (hwd : 0 < wd) (hwd0 : wd ≤ wd0) (hwd1 : wd ≤ 1) (hwb : wd ≤ b - 1)
    (hd : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    ∀ w ∈ Ioc 0 wd, (1 - χ (1 + w)) ^ 2 ≤
      max (2 / wd ^ ((n - 1) / (2 * (n + 1)))) ((4 * n * (n + 1) / ((2 * n + 1) * (n - 1))) ^ 2) *
        w ^ (1 + (n - 1) / (2 * (n + 1))) := by
  have hn0 : 0 < n := by linarith
  have hN0' : 0 < N := by linarith
  have hκ0 : 0 ≤ 2 * N / n - 1 := by rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hs : ∀ w ∈ Ioc 0 wd, (1 + (n - 1) / (2 * (n + 1))) * ((1 + (2 * N / n - 1)) * w +
      2 * (2 * N / n - 1) * Real.sqrt (2 * w)) ≤ 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by
    intro w hw
    have h0 := hsm w ⟨hw.1, hw.2.trans hwd0⟩
    have hκle : 2 * N / n - 1 ≤ 2 * Nhi / n - 1 := by
      have : 2 * N / n ≤ 2 * Nhi / n := by gcongr
      linarith
    have h1 : (1 + (2 * N / n - 1)) * w + 2 * (2 * N / n - 1) * Real.sqrt (2 * w) ≤
        (1 + (2 * Nhi / n - 1)) * w + 2 * (2 * Nhi / n - 1) * Real.sqrt (2 * w) := by
      have := Real.sqrt_nonneg (2 * w)
      nlinarith [hw.1]
    have h2 : 2 * Nlo * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) ≤ 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by
      have hn1 : 0 < n - 1 := by linarith
      gcongr
    have hε1' : 0 < 1 + (n - 1) / (2 * (n + 1)) := by
      have : 0 < n - 1 := by linarith
      positivity
    calc _ ≤ (1 + (n - 1) / (2 * (n + 1))) * ((1 + (2 * Nhi / n - 1)) * w + 2 * (2 * Nhi / n - 1) * Real.sqrt (2 * w)) :=
          mul_le_mul_of_nonneg_left h1 hε1'.le
      _ ≤ _ := h0.trans h2
  exact cone_s_decay_explicit (n := n) (N := N) (b := b) (w1 := wd) (χ := χ) hn hN0' hκ0 hwd hwd1 hwb hs hd hcone


/-- **A uniform rate gives continuity.** If r(N, w) is continuous in N at N₀ for each w in (0, v₀) and |r(N, w) − C(N)| ≤ A w^ε
for all N near N₀ and w in (0, v₀), then C is continuous at N₀. -/
theorem cont_of_rate {r : ℝ → ℝ → ℝ} {C : ℝ → ℝ} {N₀ v0 A ε : ℝ} (hε : 0 < ε) (hv0 : 0 < v0)
    (hr : ∀ w ∈ Set.Ioo 0 v0, ContinuousAt (fun N => r N w) N₀)
    (hrate : ∀ᶠ N in 𝓝 N₀, ∀ w ∈ Set.Ioo 0 v0, |r N w - C N| ≤ A * w ^ ε) : ContinuousAt C N₀ := by
  rw [Metric.continuousAt_iff]
  intro η hη
  -- a w in (0, v0) with |A| w^ε < η / 3
  have hlim : Tendsto (fun w : ℝ => |A| * w ^ ε) (𝓝[>] 0) (𝓝 0) := by
    have h := (Real.continuousAt_rpow_const 0 ε (Or.inr hε.le)).tendsto
    rw [Real.zero_rpow hε.ne'] at h
    have := (h.const_mul |A|).mono_left (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa using this
  obtain ⟨w, hw1, hw2⟩ : ∃ w ∈ Set.Ioo 0 v0, |A| * w ^ ε < η / 3 := by
    have e1 : ∀ᶠ w in 𝓝[>] (0 : ℝ), |A| * w ^ ε < η / 3 := hlim.eventually (gt_mem_nhds (by linarith))
    have e2 : ∀ᶠ w in 𝓝[>] (0 : ℝ), w ∈ Set.Ioo 0 v0 := by
      filter_upwards [Ioo_mem_nhdsGT hv0] with w hw using hw
    exact (e1.and e2).exists.imp fun w h => ⟨h.2, h.1⟩
  have hwε : 0 ≤ w ^ ε := Real.rpow_nonneg hw1.1.le ε
  have hAw : A * w ^ ε ≤ |A| * w ^ ε := mul_le_mul_of_nonneg_right (le_abs_self A) hwε
  have hrN := Metric.continuousAt_iff.mp (hr w hw1) (η / 3) (by linarith)
  obtain ⟨δ1, hδ1, hδ1'⟩ := hrN
  obtain ⟨δ2, hδ2, hδ2'⟩ := Metric.eventually_nhds_iff.mp hrate
  refine ⟨min δ1 δ2, lt_min hδ1 hδ2, fun N hN => ?_⟩
  have hN1 : dist N N₀ < δ1 := lt_of_lt_of_le hN (min_le_left _ _)
  have hN2 : dist N N₀ < δ2 := lt_of_lt_of_le hN (min_le_right _ _)
  have h1 := hδ2' hN2 w hw1
  have h0 : |r N₀ w - C N₀| ≤ A * w ^ ε := hδ2' (by simpa using hδ2) w hw1
  have h2 := hδ1' hN1
  rw [Real.dist_eq] at h2 ⊢
  have e : C N - C N₀ = -(r N w - C N) + (r N w - r N₀ w) + (r N₀ w - C N₀) := by ring
  rw [e]
  calc |-(r N w - C N) + (r N w - r N₀ w) + (r N₀ w - C N₀)|
      ≤ |-(r N w - C N) + (r N w - r N₀ w)| + |r N₀ w - C N₀| := abs_add_le _ _
    _ ≤ |-(r N w - C N)| + |r N w - r N₀ w| + |r N₀ w - C N₀| := by gcongr; exact abs_add_le _ _
    _ < η := by rw [abs_neg]; linarith


/-- A `ValidCenter` exists for every n > 1, N > n/2. -/
theorem center_data_exists {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    ∃ a x₁ : ℝ, ∃ χ : ℝ → ℝ, ValidCenter n N a x₁ χ ∧ ∀ y ∈ Ioc 1 (yc n a x₁), 0 < gg y (χ y) := by
  obtain ⟨ha, h2a, -, -⟩ := aof_spec hn hN
  obtain ⟨δ, x₁, hδ, hx₁, hst, -, -⟩ := DSS.EchoFreeCont.center_start_unif hn ha
  obtain ⟨-, hρ, hst'⟩ := hst (aof n N) (by simpa using hδ)
  obtain ⟨χ, hχ⟩ := valid_of_start hn hN ha h2a hx₁ hρ hst'
  exact ⟨aof n N, x₁, χ, hχ⟩

/-- The limit of r along any `ValidCenter` exists, for N > 1 not whole. -/
theorem limit_exists_valid {n N a x₁ : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N)
    (hint : ∀ k : ℕ, N ≠ k) (h : ValidCenter n N a x₁ χ) : ∃ C : ℝ, Tendsto (rr n N χ) (𝓝[>] 0) (𝓝 C) := by
  obtain ⟨c, hc, hgap⟩ := exists_gap hN1 hint
  have hden : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j| := fun j _ => hgap j
  obtain ⟨ha, h2a, hx₁0, hρ₁, hst₁, hb₁, hd₁, hc₁⟩ := h
  have hN0 : 0 < N := by linarith
  have hκ0 : 0 ≤ 2 * N / n - 1 := by
    rw [sub_nonneg, le_div_iff₀ (by linarith)]; linarith
  have hκN : 1 + (2 * N / n - 1) < 2 * N := by
    have : 2 * N / n < 2 * N := by
      rw [div_lt_iff₀ (by linarith)]; nlinarith
    linarith
  obtain ⟨hxc, hχ1, hyχ1, hg1, -⟩ := hst₁ x₁ ⟨hx₁0, le_rfl⟩
  have hy1 : 1 < yc n a x₁ := by unfold yc; rw [lt_div_iff₀ hx₁0]; linarith
  have hg0 : 0 < gg (yc n a x₁) (χ (yc n a x₁)) := by rw [hb₁]; exact hg1
  have hS4 := S4_invariant_Ioc hκ0 hκN hd₁ hc₁ hg0
  have hcone : ∀ y ∈ Ioc 1 (yc n a x₁), 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y) :=
    fun y hy => ⟨(hc₁ y hy).1, (hc₁ y hy).2, hS4 y hy⟩
  obtain ⟨T, wa, hwa, hT⟩ := cone_s_decay hn hN hy1 hd₁ hcone
  have hρ0 : 0 < slowRho n N c := slowRho_pos hc hN1
  obtain ⟨C, hC, -⟩ := dev_explicit (n := n) (N := N) (b := yc n a x₁) (T := T) (wa := wa) (c := c)
    (w2 := min (min wa (yc n a x₁ - 1)) (min (slowRho n N c / 2) 1)) hn hN hN1 hc hden hd₁ hcone hT
    (lt_min (lt_min hwa (by linarith)) (lt_min (by positivity) one_pos))
    ((min_le_left _ _).trans (min_le_left _ _)) ((min_le_left _ _).trans (min_le_right _ _))
    ((min_le_right _ _).trans (min_le_left _ _)) ((min_le_right _ _).trans (min_le_right _ _))
  exact ⟨C, hC⟩

/-- **The center's constant, as a property of N.** Along every `ValidCenter` datum, r = (ψ_c − ψ₀)/w^N has the limit C at 0⁺. -/
def CenterConstProp (n N C : ℝ) : Prop :=
  ∀ a x₁ : ℝ, ∀ χ : ℝ → ℝ, ValidCenter n N a x₁ χ → Tendsto (rr n N χ) (𝓝[>] 0) (𝓝 C)

/-- The limit does not depend on the datum: C(N) exists for N > 1 not whole, N > n/2. -/
theorem center_const_exists {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k) :
    ∃ C : ℝ, CenterConstProp n N C := by
  obtain ⟨a₀, x₀, χ₀, hv₀, -⟩ := center_data_exists hn hN
  obtain ⟨C, hC⟩ := limit_exists_valid hn hN hN1 hint hv₀
  refine ⟨C, fun a x₂ χ hv => ?_⟩
  have haa : a = a₀ := by
    have h1 := hv.2.1
    have h2 := hv₀.2.1
    have ha := hv.1
    have ha0 := hv₀.1
    nlinarith [sq_nonneg (a - a₀), sq_nonneg (a + a₀)]
  subst haa
  have hev : ∀ {x₃ x₄ : ℝ} {χ₃ χ₄ : ℝ → ℝ}, ValidCenter n N a x₃ χ₃ → ValidCenter n N a x₄ χ₄ → x₄ ≤ x₃ →
      rr n N χ₃ =ᶠ[𝓝[>] 0] rr n N χ₄ := by
    intro x₃ x₄ χ₃ χ₄ h3 h4 hle
    have hagree := valid_agree hn hN h3 h4 hle
    have hy1 : 1 < yc n a x₃ := by
      obtain ⟨hxc, -⟩ := h3.2.2.2.2.1 x₃ ⟨h3.2.2.1, le_rfl⟩
      unfold yc; rw [lt_div_iff₀ h3.2.2.1]; linarith
    filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < yc n a x₃ - 1 by linarith)] with w hw
    unfold rr
    rw [hagree (1 + w) ⟨by linarith [hw.1], by linarith [hw.2]⟩]
  rcases le_total x₂ x₀ with h | h
  · exact hC.congr' (hev hv₀ hv h)
  · exact hC.congr' (hev hv hv₀ h).symm



open Classical in
/-- **C(N), the center's constant** (0 where it is not defined). -/
def Cc (n N : ℝ) : ℝ := if h : ∃ C, CenterConstProp n N C then Classical.choose h else 0

theorem Cc_spec {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) (hN1 : 1 < N) (hint : ∀ k : ℕ, N ≠ k) :
    CenterConstProp n N (Cc n N) := by
  have h := center_const_exists hn hN hN1 hint
  unfold Cc
  split_ifs
  exact Classical.choose_spec h

theorem Lf_cont {n N₀ T : ℝ} (hN1 : 1 < N₀) : ContinuousAt (fun N => Lf n N T) N₀ := by
  have hB : ContinuousAt slowB N₀ := by
    unfold slowB
    exact continuousAt_const.mul (continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith))
  have hκ : ContinuousAt (fun N : ℝ => 2 * N / n - 1) N₀ :=
    ((continuousAt_const.mul continuousAt_id).div_const n).sub continuousAt_const
  unfold Lf
  have h1 : ContinuousAt (fun N : ℝ => 2 * slowB N) N₀ := continuousAt_const.mul hB
  fun_prop


theorem aof_cont {n N₀ : ℝ} (hn : 1 < n) (hN : n / 2 < N₀) : ContinuousAt (aof n) N₀ := by
  have hN0 : 0 < N₀ := by linarith
  unfold aof
  refine Real.continuous_sqrt.continuousAt.comp (f := fun N : ℝ => (2 * N - n) / (4 * N)) ?_
  exact ((continuousAt_const.mul continuousAt_id).sub continuousAt_const).div (continuousAt_const.mul continuousAt_id)
    (by show 4 * N₀ ≠ 0; positivity)

/-- **C is continuous at every N₀ > 1 not whole with N₀ > n/2.** -/
theorem Cc_continuousAt {n N₀ : ℝ} (hn : 1 < n) (hN : n / 2 < N₀) (hN1 : 1 < N₀) (hint : ∀ k : ℕ, N₀ ≠ k) :
    ContinuousAt (Cc n) N₀ := by
  have hN0 : 0 < N₀ := by linarith
  have hn0 : 0 < n := by linarith
  set ε : ℝ := (n - 1) / (2 * (n + 1)) with hε
  have hε0 : 0 < ε := by rw [hε]; have : 0 < n - 1 := by linarith
                         positivity
  have hε1 : ε ≤ 1 := by rw [hε, div_le_one (by positivity)]; linarith
  obtain ⟨c, ρm, Bm, hc, hρm, t, htopen, ht0, htp, hslowcont⟩ := DSS.EchoFreeSlowCont.slow_unif (n := n) hN1 hint
  obtain ⟨hA0, h2A0, hNA0, -⟩ := aof_spec hn hN
  obtain ⟨δ, x₁, hδ, hx₁, hst, hycont, hchicont⟩ := DSS.EchoFreeCont.center_start_unif hn hA0
  have haofc : ContinuousAt (aof n) N₀ := aof_cont hn hN
  have hY : ContinuousAt (fun N => yc n (aof n N) x₁) N₀ := hycont.comp haofc
  have hX : ContinuousAt (fun N => chic n (aof n N) x₁) N₀ := hchicont.comp haofc
  have hY0 : 1 < yc n (aof n N₀) x₁ := by
    obtain ⟨-, -, hst'⟩ := hst (aof n N₀) (by simpa using hδ)
    obtain ⟨hxc, -⟩ := hst' x₁ ⟨hx₁, le_rfl⟩
    unfold yc; rw [lt_div_iff₀ hx₁]; linarith
  set Ymin : ℝ := (1 + yc n (aof n N₀) x₁) / 2 with hYmin
  have hYminlt : Ymin < yc n (aof n N₀) x₁ := by rw [hYmin]; linarith
  have hYmin1 : 1 < Ymin := by rw [hYmin]; linarith
  have hgood : ∀ᶠ N in 𝓝 N₀, N ∈ t ∧ n / 2 < N ∧ N₀ / 2 < N ∧ N < 2 * N₀ ∧ |aof n N - aof n N₀| < δ ∧
      Ymin < yc n (aof n N) x₁ := by
    have e1 : ∀ᶠ N in 𝓝 N₀, N ∈ t := htopen.mem_nhds ht0
    have e2 : ∀ᶠ N in 𝓝 N₀, n / 2 < N := lt_mem_nhds hN
    have e3 : ∀ᶠ N in 𝓝 N₀, N₀ / 2 < N := lt_mem_nhds (by linarith)
    have e4 : ∀ᶠ N in 𝓝 N₀, N < 2 * N₀ := gt_mem_nhds (by linarith)
    have e5 : ∀ᶠ N in 𝓝 N₀, |aof n N - aof n N₀| < δ :=
      (haofc.sub continuousAt_const).abs.eventually (gt_mem_nhds (by simpa using hδ))
    have e6 : ∀ᶠ N in 𝓝 N₀, Ymin < yc n (aof n N) x₁ := hY.eventually (lt_mem_nhds hYminlt)
    exact e1.and (e2.and (e3.and (e4.and (e5.and e6))))
  have hex : ∀ N : ℝ, (n / 2 < N ∧ |aof n N - aof n N₀| < δ) → ∃ χ : ℝ → ℝ,
      ValidCenter n N (aof n N) x₁ χ ∧ ∀ y ∈ Ioc 1 (yc n (aof n N) x₁), 0 < gg y (χ y) := by
    intro N ⟨hNn, hNδ⟩
    obtain ⟨hapos, hρ, hst'⟩ := hst (aof n N) hNδ
    obtain ⟨-, h2a, -, -⟩ := aof_spec hn hNn
    exact valid_of_start hn hNn hapos h2a hx₁ hρ hst'
  choose! χ hχ using hex
  set κhi : ℝ := 2 * (2 * N₀) / n - 1 with hκhi
  obtain ⟨wd0, hwd0, hwd01, hsm⟩ := exists_small (n := n) (N := N₀ / 2) (κ := κhi) hn (by positivity)
  set wd : ℝ := min wd0 (Ymin - 1) with hwd
  have hwd_pos : 0 < wd := lt_min hwd0 (by linarith)
  have hwd1 : wd ≤ 1 := (min_le_left _ _).trans hwd01
  have hwd_Y : wd ≤ Ymin - 1 := min_le_right _ _
  set Yc : ℝ := 4 * n * (n + 1) / ((2 * n + 1) * (n - 1)) with hYc
  set Tb : ℝ := max (2 / wd ^ ε) (Yc ^ 2) with hTb
  set w2 : ℝ := min wd (min (ρm / 2) 1) with hw2
  have hw2pos : 0 < w2 := lt_min hwd_pos (lt_min (by positivity) one_pos)
  set v0 : ℝ := w2 / 2 with hv0
  have hv0pos : 0 < v0 := by positivity
  have hv0w2 : v0 < w2 := by rw [hv0]; linarith
  have hw2ρ : w2 ≤ ρm / 2 := (min_le_right _ _).trans (min_le_left _ _)
  have hw2wd : w2 ≤ wd := min_le_left _ _
  have hw21 : w2 ≤ 1 := (min_le_right _ _).trans (min_le_right _ _)
  -- the solutions are valid, in the cone with g > 0, and their ψ² decays with the uniform constant
  have hκN : ∀ N, n / 2 < N → 0 ≤ 2 * N / n - 1 := fun N hNn => by
    rw [sub_nonneg, le_div_iff₀ hn0]; linarith
  have hdecay : ∀ N, (N ∈ t ∧ n / 2 < N ∧ N₀ / 2 < N ∧ N < 2 * N₀ ∧ |aof n N - aof n N₀| < δ ∧
      Ymin < yc n (aof n N) x₁) → ∀ w ∈ Ioc 0 wd, (1 - χ N (1 + w)) ^ 2 ≤ Tb * w ^ (1 + ε) := by
    intro N ⟨hNt, hNn, hNlo, hNhi, hNδ, hNY⟩
    obtain ⟨hv, hg⟩ := hχ N ⟨hNn, hNδ⟩
    obtain ⟨-, -, -, -, -, -, hd, hc⟩ := hv
    exact decay_unif (n := n) (Nlo := N₀ / 2) (Nhi := 2 * N₀) (wd0 := wd0) (b := yc n (aof n N) x₁) hn
      hNlo.le hNhi.le hNn hsm hwd_pos (min_le_left _ _) hwd1 (by linarith) hd (fun y hy => ⟨(hc y hy).1, (hc y hy).2, hg y hy⟩)
  have hrateN : ∀ N, (N ∈ t ∧ n / 2 < N ∧ N₀ / 2 < N ∧ N < 2 * N₀ ∧ |aof n N - aof n N₀| < δ ∧
      Ymin < yc n (aof n N) x₁) → ∀ w ∈ Set.Ioo 0 v0,
      |rr n N (χ N) w - Cc n N| ≤ Lf n N Tb / ε * (|rr n N (χ N) v0| * Real.exp (Lf n N Tb / ε * v0 ^ ε)) * w ^ ε := by
    intro N hN'
    obtain ⟨hNt, hNn, hNlo, hNhi, hNδ, hNY⟩ := hN'
    obtain ⟨hN1', hden, hρN, -, hint'⟩ := htp N hNt
    obtain ⟨hv, hg⟩ := hχ N ⟨hNn, hNδ⟩
    have hv' := hv
    obtain ⟨-, -, -, -, -, -, hd, hcn⟩ := hv
    have hN0' : 0 < N := by linarith
    have hκ0 := hκN N hNn
    have hmain := dev_explicit (n := n) (N := N) (b := yc n (aof n N) x₁) (T := Tb) (wa := wd) (c := c) (w2 := w2)
      (χ := χ N) hn hNn hN1' hc hden hd (fun y hy => ⟨(hcn y hy).1, (hcn y hy).2, hg y hy⟩)
      (hdecay N ⟨hNt, hNn, hNlo, hNhi, hNδ, hNY⟩) hw2pos hw2wd (by linarith) (by linarith) hw21
    obtain ⟨C, hC, hrate⟩ := hmain
    have hCC : C = Cc n N := tendsto_nhds_unique hC (Cc_spec hn hNn hN1' hint' _ _ _ hv')
    intro w hw
    rw [← hCC]
    exact hrate v0 ⟨hv0pos, hv0w2⟩ w hw
  have hsol : ∀ᶠ N in 𝓝 N₀, n / 2 < N ∧
      (∀ y ∈ Ioc 1 (yc n (aof n N) x₁), HasDerivWithinAt (χ N) (fld (2 * N / n - 1) N y (χ N y)) (Ioc 1 (yc n (aof n N) x₁)) y) ∧
      (∀ y ∈ Ioc 1 (yc n (aof n N) x₁), 0 < χ N y ∧ y * χ N y < 1) ∧ χ N (yc n (aof n N) x₁) = chic n (aof n N) x₁ := by
    filter_upwards [hgood] with N hN'
    obtain ⟨-, hNn, -, -, hNδ, -⟩ := hN'
    obtain ⟨hv, -⟩ := hχ N ⟨hNn, hNδ⟩
    obtain ⟨-, -, -, -, -, hb, hd, hcn⟩ := hv
    exact ⟨hNn, hd, hcn, hb⟩
  have hflow : ∀ y0, 1 < y0 → y0 < yc n (aof n N₀) x₁ → ContinuousAt (fun N => χ N y0) N₀ := fun y0 h1 h2 =>
    DSS.EchoFreeFlow.flow_cont (n := n) (N0 := N₀) (y0 := y0) (Y := fun N => yc n (aof n N) x₁)
      (X := fun N => chic n (aof n N) x₁) (χ := χ) hn hN0 hY hX h1 h2 hsol
  have hrc : ∀ w ∈ Set.Ioc 0 v0, ContinuousAt (fun N => rr n N (χ N) w) N₀ := by
    intro w hw
    have hwρ : w < ρm := by linarith [hw.2, hv0w2, hw2ρ, hρm]
    have h1 : w < yc n (aof n N₀) x₁ - 1 := by linarith [hw.2, hv0w2, hw2wd, hwd_Y, hYminlt]
    unfold rr
    refine ((continuousAt_const.sub (hflow (1 + w) (by linarith [hw.1]) (by linarith))).sub
      (hslowcont w hw.1 hwρ)).div ?_ ?_
    · exact Real.continuousAt_const_rpow hw.1.ne'
    · exact (Real.rpow_pos_of_pos hw.1 _).ne'
  set Lb : ℝ := Lf n N₀ Tb + 1 with hLb
  have hLev : ∀ᶠ N in 𝓝 N₀, Lf n N Tb < Lb := (Lf_cont hN1).eventually (gt_mem_nhds (by rw [hLb]; linarith))
  set R0 : ℝ := |rr n N₀ (χ N₀) v0| with hR0
  have hRev : ∀ᶠ N in 𝓝 N₀, |rr n N (χ N) v0| < R0 + 1 :=
    ((hrc v0 ⟨hv0pos, le_rfl⟩).abs).eventually (gt_mem_nhds (by linarith))
  set A : ℝ := Lb / ε * ((R0 + 1) * Real.exp (Lb / ε * v0 ^ ε)) with hA
  have hrate : ∀ᶠ N in 𝓝 N₀, ∀ w ∈ Set.Ioo 0 v0, |rr n N (χ N) w - Cc n N| ≤ A * w ^ ε := by
    filter_upwards [hgood, hLev, hRev] with N hN' hL hR w hw
    refine (hrateN N hN' w hw).trans ?_
    obtain ⟨hNt, hNn, hNlo, hNhi, hNδ, hNY⟩ := hN'
    obtain ⟨hN1', -, -, -, -⟩ := htp N hNt
    have hB0 := slowB_pos hN1'
    have hκ0 := hκN N hNn
    have hNp : 0 < N := by linarith
    have hLf0 : 0 ≤ Lf n N Tb := by unfold Lf; positivity
    have hΛ : Lf n N Tb / ε ≤ Lb / ε := div_le_div_of_nonneg_right hL.le hε0.le
    have hΛ0 : 0 ≤ Lf n N Tb / ε := by positivity
    have hwε : 0 ≤ w ^ ε := Real.rpow_nonneg hw.1.le ε
    have hv0ε : 0 ≤ v0 ^ ε := Real.rpow_nonneg hv0pos.le ε
    refine mul_le_mul_of_nonneg_right ?_ hwε
    rw [hA]
    refine mul_le_mul hΛ (mul_le_mul hR.le ?_ (Real.exp_pos _).le (by linarith [abs_nonneg (rr n N₀ (χ N₀) v0)]))
      (by positivity) (hΛ0.trans hΛ)
    exact Real.exp_le_exp.mpr (mul_le_mul_of_nonneg_right hΛ hv0ε)
  exact cont_of_rate (r := fun N w => rr n N (χ N) w) (C := Cc n) hε0 hv0pos
    (fun w hw => hrc w ⟨hw.1, hw.2.le⟩) hrate


/-- **C is continuous on every gap (k, k + 1) with k ≥ 2, for 1 < n < 4.** -/
theorem Cc_continuousOn_gap {n : ℝ} (hn : 1 < n) (h4 : n < 4) {k : ℕ} (hk : 2 ≤ k) :
    ContinuousOn (Cc n) (Ioo (k : ℝ) (k + 1)) := by
  intro N hN
  have hk2 : (2 : ℝ) ≤ k := by exact_mod_cast hk
  have hint : ∀ j : ℕ, N ≠ j := by
    intro j hj
    rcases le_or_gt j k with h | h
    · have : (j : ℝ) ≤ k := by exact_mod_cast h
      linarith [hN.1]
    · have : (k : ℝ) + 1 ≤ j := by exact_mod_cast h
      linarith [hN.2]
  exact (Cc_continuousAt hn (by linarith [hN.1]) (by linarith [hN.1]) hint).continuousWithinAt


end

end DSS.EchoFreeUnif
