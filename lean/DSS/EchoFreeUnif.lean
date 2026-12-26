import Mathlib
import DSS.EchoFreeCapstone
import DSS.EchoFreeFlow
import DSS.EchoFreeCont

/-!
# Theorem 1, step 2: C(N) is continuous between whole numbers (proof/FORMAL.md row 85; #1329) — work in progress
-/

namespace DSS.EchoFreeUnif

open Set PowerSeries DSS.EchoFreeCenter DSS.EchoFreeStart DSS.EchoFreeNode DSS.EchoFreeDecay DSS.EchoFreeCone DSS.EchoFreeSigns DSS.EchoFreeAlgebra DSS.EchoFreeCapstone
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
          N / w| ≤ Lf n N T * w ^ ((n - 1) / (2 * (n + 1)) - 1) := by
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

end

end DSS.EchoFreeUnif


