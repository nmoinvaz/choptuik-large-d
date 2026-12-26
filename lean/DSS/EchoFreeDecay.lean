import Mathlib
import DSS.EchoFreeStart

/-!
# Theorem 1 of notes/NEW_MATH.md, step 1: ψ²/w → 0 at the cone (proof/FORMAL.md row 68; #1329)

With κ = 2N/n − 1 ≥ 0 and n > 1, a solution ψ > 0 of the plane system (w (w + 2) + κ (w + ψ)²) ψ′ = 2N ((1 + w) ψ − w) that
satisfies (S4), ψ² < 2 w, has ψ² ≤ T w^(1+ε) with ε = (n − 1)/(2 (n + 1)), so s = ψ²/w → 0: q → Q and 1 − q → 1 − Q at the cone
(the note's step 1 states it, with x finite there).

* `decay_ineq`: for ψ > Y w, Y = 4n (n + 1)/((2n + 1)(n − 1)), w small, (1 + ε) ψ D ≤ 4N w ((1 + w) ψ − w), D the bracket.
  It says d/dw (ψ²/w^(1+ε)) ≥ 0 there, with the margin 4N/(2 + 2κ) − 1 = n − 1 of 1 + κ = 2N/n.
* `barrier_down`: a function ≤ T₀ at w₁ with f′ ≥ 0 wherever it exceeds T₀ stays ≤ T₀ on (0, w₁] (first-exit argument).
  Where ψ ≤ Y w, ψ²/w^(1+ε) ≤ Y² w^(1-ε) ≤ Y², so T₀ = max (f(w₁), Y²).
* `s_decay`: ψ² ≤ T w^(1+ε) on (0, w₁] (w₁ ≤ 1 with the smallness `exists_small`).
* `cone_s_decay`, `cone_s_tendsto`: the same for a solution χ of dχ/dy = `fld` in the cone with g > 0 (ψ = 1 − χ(1 + w));
  `center_s_decay`: for the center's solution of `center_reaches_cone`, (1 − χ(1 + w))²/w → 0 as w → 0.

Not in Lean: q itself (q W (W + 2) = 2β² g gives q → Q from s → 0 and χ → 1, not stated here) and the lift to x.
-/

namespace DSS.EchoFreeDecay

open Set Filter Topology DSS.EchoFreeCone DSS.EchoFreeStart

noncomputable section


/-- A function that exceeds T₀ at some point w₀ of (0, w₁], while it is ≤ T₀ at w₁ and has f′ ≥ 0 wherever it exceeds
T₀, cannot exist: such an f stays ≤ T₀ on (0, w₁]. -/
theorem barrier_down {f f' : ℝ → ℝ} {w1 T0 : ℝ}
    (hd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt f (f' w) (Ioc 0 w1) w) (h1 : f w1 ≤ T0)
    (hpos : ∀ w ∈ Ioc 0 w1, T0 < f w → 0 ≤ f' w) : ∀ w ∈ Ioc 0 w1, f w ≤ T0 := by
  intro w0 hw0
  by_contra hcon
  push Not at hcon
  have hw0w1 : w0 < w1 := lt_of_le_of_ne hw0.2 (fun h => by rw [h] at hcon; linarith)
  have hcont : ContinuousOn f (Icc w0 w1) := fun x hx =>
    ((hd x ⟨lt_of_lt_of_le hw0.1 hx.1, hx.2⟩).continuousWithinAt).mono
      (fun y hy => ⟨lt_of_lt_of_le hw0.1 hy.1, hy.2⟩)
  set S : Set ℝ := Icc w0 w1 ∩ {x | f x ≤ T0} with hS
  have hSc : IsClosed S := hcont.preimage_isClosed_of_isClosed isClosed_Icc isClosed_Iic
  have hSk : IsCompact S := isCompact_Icc.of_isClosed_subset hSc inter_subset_left
  have hSne : S.Nonempty := ⟨w1, ⟨hw0w1.le, le_rfl⟩, h1⟩
  have hsS : sInf S ∈ S := hSk.sInf_mem hSne
  set u := sInf S with hu
  have huI : u ∈ Icc w0 w1 := hsS.1
  have huf : f u ≤ T0 := hsS.2
  have hu0 : w0 < u := by
    rcases lt_or_eq_of_le huI.1 with h | h
    · exact h
    · exfalso; rw [← h] at huf; linarith
  have hbelow : ∀ x ∈ Ico w0 u, T0 < f x := by
    intro x hx
    by_contra hle
    push Not at hle
    have : x ∈ S := ⟨⟨hx.1, hx.2.le.trans huI.2⟩, hle⟩
    have := csInf_le hSk.bddBelow this
    linarith [hx.2]
  have hmono : MonotoneOn f (Icc w0 u) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc w0 u) (hcont.mono (Icc_subset_Icc le_rfl huI.2)) ?_ ?_
    · rw [interior_Icc]
      intro x hx
      have hxI : x ∈ Ioc 0 w1 := ⟨lt_trans hw0.1 hx.1, hx.2.le.trans huI.2⟩
      exact ((hd x hxI).hasDerivAt (Ioc_mem_nhds (lt_trans hw0.1 hx.1) (hx.2.trans_le huI.2))).differentiableAt
        |>.differentiableWithinAt
    · rw [interior_Icc]
      intro x hx
      have hxI : x ∈ Ioc 0 w1 := ⟨lt_trans hw0.1 hx.1, hx.2.le.trans huI.2⟩
      have hder := (hd x hxI).hasDerivAt (Ioc_mem_nhds (lt_trans hw0.1 hx.1) (hx.2.trans_le huI.2))
      rw [hder.deriv]
      exact hpos x hxI (hbelow x ⟨hx.1.le, hx.2⟩)
  have := hmono ⟨le_rfl, hu0.le⟩ ⟨hu0.le, le_rfl⟩ hu0.le
  linarith [hbelow w0 ⟨le_rfl, hu0⟩]

/-- The polynomial inequality behind the decay of ψ²/w along the plane flow: for ψ > Y w, ψ² < 2 w and w, ψ small,
(1 + ε) ψ D ≤ 4 N w ((1 + w) ψ − w) with D = w (w + 2) + κ (w + ψ)². -/
theorem decay_ineq {n N κ ε Y w ψ : ℝ} (hn : 1 < n) (hN : 0 < N) (hκ : κ = 2 * N / n - 1) (hκ0 : 0 ≤ κ)
    (hε : ε = (n - 1) / (2 * (n + 1))) (hY : Y = 4 * n * (n + 1) / ((2 * n + 1) * (n - 1)))
    (hw : 0 < w) (hψ : Y * w < ψ) (hg : ψ ^ 2 < 2 * w)
    (hsmall : (1 + ε) * ((1 + κ) * w + 2 * κ * ψ) ≤ 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1))) :
    (1 + ε) * ψ * (w * (w + 2) + κ * (w + ψ) ^ 2) ≤ 4 * N * w * ((1 + w) * ψ - w) := by
  have hn0 : 0 < n := by linarith
  have hn1 : 0 < n - 1 := by linarith
  set M2 : ℝ := 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) with hM2
  have hM2pos : 0 < M2 := by positivity
  have hI1 : 4 * N - (1 + ε) * (4 * N / n) = 2 * M2 := by
    rw [hε, hM2]; field_simp; ring
  have hI2 : Y * M2 = 4 * N := by
    rw [hY, hM2]; field_simp
  have hk1 : 1 + κ = 2 * N / n := by rw [hκ]; ring
  set y := ψ / w with hy
  have hyψ : ψ = y * w := by rw [hy]; field_simp
  have hyY : Y < y := by
    rw [hyψ] at hψ
    exact lt_of_mul_lt_mul_right hψ hw.le
  have hy2 : y ^ 2 * w < 2 := by
    rw [hyψ] at hg
    have : w * (y ^ 2 * w) < w * 2 := by nlinarith
    exact lt_of_mul_lt_mul_left this hw.le
  have hy0 : 0 < y := lt_trans (by rw [hY]; positivity) hyY
  have hε0 : 0 < ε := by rw [hε]; positivity
  -- B ≥ 0
  have hk2 : κ * w * (1 + y) ^ 2 ≤ κ * (w + 2 * w * y + 2) := by
    have : w * (1 + y) ^ 2 ≤ w + 2 * w * y + 2 := by nlinarith
    calc κ * w * (1 + y) ^ 2 = κ * (w * (1 + y) ^ 2) := by ring
      _ ≤ κ * (w + 2 * w * y + 2) := mul_le_mul_of_nonneg_left this hκ0
  have hk3 : (1 + ε) * y * (κ * w * (1 + y) ^ 2) ≤ (1 + ε) * y * (κ * (w + 2 * w * y + 2)) :=
    mul_le_mul_of_nonneg_left hk2 (by positivity)
  have hΩ : M2 ≤ 4 * N * (1 + w) - (1 + ε) * (2 * (1 + κ)) - (1 + ε) * ((1 + κ) * w + 2 * κ * ψ) := by
    have h2 : (1 + ε) * (2 * (1 + κ)) = (1 + ε) * (4 * N / n) := by rw [hk1]; ring
    nlinarith [hsmall, mul_nonneg hw.le (by positivity : (0 : ℝ) ≤ 4 * N)]
  have hB : 0 ≤ 4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2) := by
    have e : 4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2) =
        y * (4 * N * (1 + w)) - 4 * N - (1 + ε) * y * (w + 2) - (1 + ε) * y * (κ * w * (1 + y) ^ 2) := by ring
    rw [e]
    have e2 : y * (4 * N * (1 + w) - (1 + ε) * (2 * (1 + κ)) - (1 + ε) * ((1 + κ) * w + 2 * κ * ψ)) ≥ y * M2 :=
      mul_le_mul_of_nonneg_left hΩ hy0.le
    have e3 : (1 + ε) * y * (κ * (w + 2 * w * y + 2)) = (1 + ε) * y * (κ * w + κ * 2 * w * y + 2 * κ) := by ring
    have e4 : y * M2 > Y * M2 := mul_lt_mul_of_pos_right hyY hM2pos
    rw [hyψ] at e2
    nlinarith [hk3, e2, e4, hI2]
  have hfin : 4 * N * w * ((1 + w) * ψ - w) - (1 + ε) * ψ * (w * (w + 2) + κ * (w + ψ) ^ 2) =
      w ^ 2 * (4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2)) := by
    rw [hyψ]; ring
  have : 0 ≤ w ^ 2 * (4 * N * ((1 + w) * y - 1) - (1 + ε) * y * ((w + 2) + κ * w * (1 + y) ^ 2)) :=
    mul_nonneg (sq_nonneg w) hB
  linarith

/-- **ψ² decays faster than w along the plane flow inside (S4).** Let κ = 2N/n − 1 ≥ 0, n > 1, and ψ > 0 a solution of
(w (w + 2) + κ (w + ψ)²) ψ′ = 2N ((1 + w) ψ − w) on (0, w₁], w₁ ≤ 1, with ψ² < 2 w and w₁ small enough that
(1 + ε)((1 + κ) w + 2 κ √(2 w)) ≤ M₂ on (0, w₁] (ε = (n − 1)/(2(n + 1))). Then ψ² ≤ T w^(1+ε) for some T, so s = ψ²/w → 0. -/
theorem s_decay {n N κ w1 : ℝ} {ψ ψ' : ℝ → ℝ} (hn : 1 < n) (hN : 0 < N) (hκ : κ = 2 * N / n - 1) (hκ0 : 0 ≤ κ)
    (hw11 : w1 ≤ 1)
    (hs : ∀ w ∈ Ioc 0 w1, (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w)) ≤
      2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)))
    (hd : ∀ w ∈ Ioc 0 w1, HasDerivWithinAt ψ (ψ' w) (Ioc 0 w1) w)
    (hode : ∀ w ∈ Ioc 0 w1, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w))
    (hpos : ∀ w ∈ Ioc 0 w1, 0 < ψ w) (hg : ∀ w ∈ Ioc 0 w1, ψ w ^ 2 < 2 * w) :
    ∃ T : ℝ, ∀ w ∈ Ioc 0 w1, ψ w ^ 2 ≤ T * w ^ (1 + (n - 1) / (2 * (n + 1))) := by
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
  refine ⟨T0, fun w hw => ?_⟩
  have hwA : 0 < w ^ (1 + ε) := Real.rpow_pos_of_pos hw.1 _
  have := hmain w hw
  simp only [hf] at this
  rw [div_le_iff₀ hwA] at this
  exact this

theorem exists_small {n N κ : ℝ} (hn : 1 < n) (hN : 0 < N) :
    ∃ w1 : ℝ, 0 < w1 ∧ w1 ≤ 1 ∧ ∀ w ∈ Ioc 0 w1,
      (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w)) ≤
        2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by
  have hn1 : 0 < n - 1 := by linarith
  have hM : 0 < 2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by positivity
  have hc : ContinuousAt (fun w : ℝ => (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w))) 0 := by
    fun_prop
  have h0 : (fun w : ℝ => (1 + (n - 1) / (2 * (n + 1))) * ((1 + κ) * w + 2 * κ * Real.sqrt (2 * w))) 0 <
      2 * N * (2 * n + 1) * (n - 1) / (2 * n * (n + 1)) := by simpa using hM
  have hev := hc.eventually_lt continuousAt_const h0
  rw [Metric.eventually_nhds_iff] at hev
  obtain ⟨δ, hδ, hall⟩ := hev
  refine ⟨min 1 (δ / 2), lt_min one_pos (by positivity), min_le_left _ _, fun w hw => ?_⟩
  have hwδ : dist w 0 < δ := by
    rw [Real.dist_eq, sub_zero, abs_of_pos hw.1]
    exact lt_of_le_of_lt (hw.2.trans (min_le_right _ _)) (by linarith)
  exact (hall hwδ).le

/-- **ψ²/w decays like a power along the plane flow, from g > 0.** For n > 1, N > n/2 and a solution χ of dχ/dy = `fld`
on (1, b] in the cone with g > 0, ψ = 1 − χ(1 + w) obeys ψ² ≤ T w^(1+ε) on (0, w₁], ε = (n − 1)/(2 (n + 1)). -/
theorem cone_s_decay {n N b : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hb : 1 < b)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    ∃ T w1 : ℝ, 0 < w1 ∧ ∀ w ∈ Ioc 0 w1, (1 - χ (1 + w)) ^ 2 ≤ T * w ^ (1 + (n - 1) / (2 * (n + 1))) := by
  have hN0 : 0 < N := by linarith
  have hn0 : 0 < n := by linarith
  set κ : ℝ := 2 * N / n - 1 with hκdef
  have hκ0 : 0 ≤ κ := by
    rw [hκdef, sub_nonneg, le_div_iff₀ hn0]; linarith
  obtain ⟨w1, hw1, hw11, hs⟩ := exists_small (n := n) (N := N) (κ := κ) hn hN0
  set w2 := min w1 (b - 1) with hw2
  have hw2pos : 0 < w2 := lt_min hw1 (by linarith)
  have hw2le : w2 ≤ 1 := (min_le_left _ _).trans hw11
  have hmem : ∀ w ∈ Ioc 0 w2, 1 + w ∈ Ioc 1 b := fun w hw =>
    ⟨by linarith [hw.1], by linarith [hw.2, min_le_right w1 (b - 1)]⟩
  set ψ : ℝ → ℝ := fun w => 1 - χ (1 + w) with hψ
  set ψ' : ℝ → ℝ := fun w => -fld κ N (1 + w) (χ (1 + w)) with hψ'
  have hd : ∀ w ∈ Ioc 0 w2, HasDerivWithinAt ψ (ψ' w) (Ioc 0 w2) w := by
    intro w hw
    have h1 : HasDerivWithinAt (fun w : ℝ => 1 + w) 1 (Ioc 0 w2) w := (hasDerivWithinAt_id w _).const_add 1
    have hmaps : MapsTo (fun w : ℝ => 1 + w) (Ioc 0 w2) (Ioc 1 b) := fun w hw => hmem w hw
    have h2 := (hf (1 + w) (hmem w hw)).scomp w h1 hmaps
    have h3 := h2.const_sub 1
    refine h3.congr_deriv ?_
    simp [hψ']
  have hode : ∀ w ∈ Ioc 0 w2, (w * (w + 2) + κ * (w + ψ w) ^ 2) * ψ' w = 2 * N * ((1 + w) * ψ w - w) := by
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
  have hpos : ∀ w ∈ Ioc 0 w2, 0 < ψ w := by
    intro w hw
    obtain ⟨h0, h1, -⟩ := hcone (1 + w) (hmem w hw)
    have hwp : 0 < w := hw.1
    simp only [hψ]
    nlinarith
  have hg : ∀ w ∈ Ioc 0 w2, ψ w ^ 2 < 2 * w := by
    intro w hw
    obtain ⟨h0, h1, h2⟩ := hcone (1 + w) (hmem w hw)
    have hwp : 0 < w := hw.1
    have hχ1 : χ (1 + w) < 1 := by nlinarith
    unfold gg at h2
    simp only [hψ]
    nlinarith
  obtain ⟨T, hT⟩ := s_decay (n := n) (N := N) (κ := κ) (w1 := w2) hn hN0 hκdef hκ0 hw2le
    (fun w hw => hs w ⟨hw.1, hw.2.trans (min_le_left _ _)⟩) hd hode hpos hg
  exact ⟨T, w2, hw2pos, fun w hw => hT w hw⟩

theorem cone_s_tendsto {n N b : ℝ} {χ : ℝ → ℝ} (hn : 1 < n) (hN : n / 2 < N) (hb : 1 < b)
    (hf : ∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y)
    (hcone : ∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) :
    Tendsto (fun w => (1 - χ (1 + w)) ^ 2 / w) (𝓝[>] 0) (𝓝 0) := by
  obtain ⟨T, w1, hw1, hT⟩ := cone_s_decay hn hN hb hf hcone
  have hε : 0 < (n - 1) / (2 * (n + 1)) := by
    have : 0 < n - 1 := by linarith
    positivity
  have hlim : Tendsto (fun w : ℝ => |T| * w ^ ((n - 1) / (2 * (n + 1)))) (𝓝[>] 0) (𝓝 0) := by
    have h := (Real.continuousAt_rpow_const 0 ((n - 1) / (2 * (n + 1))) (Or.inr hε.le)).tendsto
    rw [Real.zero_rpow hε.ne'] at h
    have := (h.const_mul |T|).mono_left (nhdsWithin_le_nhds : 𝓝[>] (0 : ℝ) ≤ 𝓝 0)
    simpa using this
  refine squeeze_zero' ?_ ?_ hlim
  · filter_upwards [self_mem_nhdsWithin] with w hw
    have hwp : (0 : ℝ) < w := hw
    positivity
  · filter_upwards [Ioo_mem_nhdsGT hw1] with w hw
    have hwp : 0 < w := hw.1
    have h1 := hT w ⟨hw.1, hw.2.le⟩
    have h2 : w ^ (1 + (n - 1) / (2 * (n + 1))) = w * w ^ ((n - 1) / (2 * (n + 1))) := by
      rw [Real.rpow_add hwp, Real.rpow_one]
    rw [h2] at h1
    rw [div_le_iff₀ hwp]
    have h3 : T * (w * w ^ ((n - 1) / (2 * (n + 1)))) ≤ |T| * w ^ ((n - 1) / (2 * (n + 1))) * w := by
      have : 0 ≤ w ^ ((n - 1) / (2 * (n + 1))) := Real.rpow_nonneg hwp.le _
      nlinarith [le_abs_self T, mul_nonneg this hwp.le]
    linarith

/-- **The solution from the center: ψ²/w → 0 at the cone** (so q → Q = 2a², 1 − q → 1 − Q: the end point of the note's step 1). -/
theorem center_s_decay {n N : ℝ} (hn : 1 < n) (hN : n / 2 < N) :
    ∃ b : ℝ, 1 < b ∧ ∃ χ : ℝ → ℝ,
      (∀ y ∈ Ioc 1 b, HasDerivWithinAt χ (fld (2 * N / n - 1) N y (χ y)) (Ioc 1 b) y) ∧
      (∀ y ∈ Ioc 1 b, 0 < χ y ∧ y * χ y < 1 ∧ 0 < gg y (χ y)) ∧
      Tendsto (fun y => 1 - χ y) (𝓝[>] 1) (𝓝 0) ∧
      Tendsto (fun w => (1 - χ (1 + w)) ^ 2 / w) (𝓝[>] 0) (𝓝 0) := by
  obtain ⟨a, ha, h2a, x₁, hx₁, hρ, hcurve, χ, hχb, hode, hcone, hψ⟩ := center_reaches_cone hn hN
  have hb1 : 1 < yc n a x₁ := (hcurve x₁ ⟨hx₁, le_rfl⟩).1
  exact ⟨yc n a x₁, hb1, χ, hode, hcone, hψ, cone_s_tendsto hn hN hb1 hode hcone⟩

end

end DSS.EchoFreeDecay
