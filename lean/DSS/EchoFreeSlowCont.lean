import Mathlib
import DSS.EchoFreeCapstone

/-!
# Theorem 1, step 2: the slow curve depends continuously on N, with one radius near a non-whole N₀ (proof/FORMAL.md row 85; #1329)

* `Rj_cont`, `echoA_cont`: the coefficients a_j(N) of the slow series (`echoA`, `DSS/EchoFreeSigns.lean`) are continuous in N at every
  N₀ > 1 that is not whole (the recursion divides by 2 (N − j), j ≥ 2, and N₀ ≠ j).
* `slow_unif`: for such N₀ there are one gap constant c, one lower bound ρm for the radius `slowRho n N c`, and one upper bound for `slowB N`
  on an open neighborhood of N₀, and for 0 < w < ρm the sum ψ₀(w; N) of the slow series is continuous in N at N₀
  (`continuousOn_tsum` with the bound |a_j| w^j ≤ (B + 1) c (w/ρm)^j from `slow_bound`).

No hypothesis.
-/

namespace DSS.EchoFreeSlowCont

open Set PowerSeries DSS.EchoFreeCenter DSS.EchoFreeNode DSS.EchoFreeSigns DSS.EchoFreeAlgebra
open scoped PowerSeries Topology
open Filter

noncomputable section

theorem Rj_cont {n N₀ : ℝ} {a : ℕ → ℝ → ℝ} {J : ℕ} (hJ : 1 ≤ J) (ha : ∀ i < J, ContinuousAt (fun N => a i N) N₀) :
    ContinuousAt (fun N => Rj n N (fun i => a i N) J) N₀ := by
  have cfs : ∀ (s : Finset ℕ) (f : ℕ → ℝ → ℝ), (∀ i ∈ s, ContinuousAt (f i) N₀) →
      ContinuousAt (fun y => ∑ i ∈ s, f i y) N₀ := fun s f h => tendsto_finsetSum s h
  unfold Rj kap cub sq2 DSS.EchoFreeSigns.tt
  refine ContinuousAt.add ?_ ?_
  · exact (continuousAt_const.sub (continuousAt_const.mul continuousAt_id)).mul (ha (J - 1) (by omega))
  · refine ContinuousAt.mul ?_ ?_
    · exact ((continuousAt_const.mul continuousAt_id).div_const n).sub continuousAt_const
    · refine cfs _ _ fun m hm => ?_
      rw [Finset.mem_Icc] at hm
      refine ContinuousAt.mul ?_ (continuousAt_const.mul (ha (J - m + 1) (by omega)))
      refine cfs _ _ fun i hi => ?_
      rw [Finset.mem_Ioo] at hi
      exact ((ha i (by omega)).add continuousAt_const).mul ((ha (m - i) (by omega)).add continuousAt_const)

theorem echoA_cont {n N₀ : ℝ} (hN1 : 1 < N₀) (hint : ∀ k : ℕ, N₀ ≠ k) (j : ℕ) :
    ContinuousAt (fun N => echoA n N j) N₀ := by
  induction j using Nat.strong_induction_on with
  | _ j ih =>
    match j with
    | 0 => exact continuousAt_const
    | 1 =>
      simp only [echoA_one]
      exact continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith)
    | j + 2 =>
      have e : (fun N => echoA n N (j + 2)) = fun N => stepA n N (echoA n N) (j + 2) :=
        funext fun N => echoA_eq_step n N (j + 1)
      rw [e]
      simp only [stepA]
      refine ContinuousAt.div ?_ (continuousAt_const.mul (continuousAt_id.sub continuousAt_const)) ?_
      · exact Rj_cont (a := fun i N => echoA n N i) (by omega) (fun i hi => ih i (by omega))
      · have := hint (j + 2)
        show 2 * (N₀ - ((j + 2 : ℕ) : ℝ)) ≠ 0
        intro h; apply this; linarith

/-- **The slow curve, uniformly in N near a non-whole N₀.** One gap constant c, one lower bound ρm for the radius `slowRho`, and
one upper bound for `slowB` hold on an open neighborhood t of N₀, and for 0 < w < ρm the sum ψ₀(w; N) is continuous in N at N₀. -/
theorem slow_unif {n N₀ : ℝ} (hN1 : 1 < N₀) (hint : ∀ k : ℕ, N₀ ≠ k) :
    ∃ c ρm Bm : ℝ, 0 < c ∧ 0 < ρm ∧ ∃ t : Set ℝ, IsOpen t ∧ N₀ ∈ t ∧
      (∀ N ∈ t, 1 < N ∧ (∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) ∧ ρm < slowRho n N c ∧ slowB N < Bm ∧ ∀ k : ℕ, N ≠ k) ∧
      ∀ w : ℝ, 0 < w → w < ρm → ContinuousAt (fun N => ev (ser (echoA n N)) w) N₀ := by
  obtain ⟨c₀, hc₀, hgap⟩ := exists_gap hN1 hint
  set c : ℝ := c₀ / 2 with hc
  have hc0 : 0 < c := by positivity
  have hρ0 : 0 < slowRho n N₀ c := slowRho_pos hc0 hN1
  have hρc : ContinuousAt (fun N => slowRho n N c) N₀ := by
    unfold slowRho slowB kap
    have hB : ContinuousAt (fun N : ℝ => 2 * (N / (N - 1))) N₀ :=
      continuousAt_const.mul (continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith))
    refine continuousAt_const.div ?_ ?_
    · refine (continuousAt_const.add continuousAt_id).add ?_
      refine ContinuousAt.mul ?_ ((continuousAt_const.add hB).pow 2)
      exact (((continuousAt_const.mul continuousAt_id).div_const n).sub continuousAt_const).abs
    · have := slowB_pos hN1
      have h : 0 < (1 + N₀) + |kap n N₀| * (1 + slowB N₀) ^ 2 := by positivity
      exact h.ne'
  have hBc : ContinuousAt slowB N₀ := by
    unfold slowB
    exact continuousAt_const.mul (continuousAt_id.div (continuousAt_id.sub continuousAt_const) (by show N₀ - 1 ≠ 0; intro h; linarith))
  have e1 : ∀ᶠ N in 𝓝 N₀, 1 < N := lt_mem_nhds hN1
  have e2 : ∀ᶠ N in 𝓝 N₀, |N - N₀| < c₀ := by
    have : ContinuousAt (fun N : ℝ => |N - N₀|) N₀ := (continuousAt_id.sub continuousAt_const).abs
    exact this.eventually (gt_mem_nhds (by simp [hc₀]))
  have e3 : ∀ᶠ N in 𝓝 N₀, slowRho n N₀ c / 2 < slowRho n N c := hρc.eventually (lt_mem_nhds (by linarith))
  have e4 : ∀ᶠ N in 𝓝 N₀, slowB N < slowB N₀ + 1 := hBc.eventually (gt_mem_nhds (by linarith))
  have e5 : ∀ᶠ N : ℝ in 𝓝 N₀, 1 < N ∧ (∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j|) ∧ slowRho n N₀ c / 2 < slowRho n N c ∧
      slowB N < slowB N₀ + 1 ∧ ∀ k : ℕ, N ≠ k := by
    filter_upwards [e1, e2, e3, e4] with N h1 h2 h3 h4
    have hgapN : ∀ j : ℕ, 2 ≤ j → c * j ≤ |N - j| := by
      intro j hj
      have hj' : (2 : ℝ) ≤ j := by exact_mod_cast hj
      have := hgap j
      have h5 : |N₀ - j| ≤ |N₀ - N| + |N - j| := abs_sub_le N₀ N j
      rw [abs_sub_comm N₀ N] at h5
      rw [hc]; nlinarith
    refine ⟨h1, hgapN, h3, h4, fun k hk => ?_⟩
    rcases Nat.lt_or_ge k 2 with hk2 | hk2
    · have : (k : ℝ) ≤ 1 := by exact_mod_cast Nat.lt_succ_iff.mp hk2
      linarith
    · have := hgapN k hk2
      have hk0 : (2 : ℝ) ≤ k := by exact_mod_cast hk2
      rw [hk, sub_self, abs_zero] at this
      nlinarith
  obtain ⟨t, ht, hto, ht0⟩ := eventually_nhds_iff.mp e5
  refine ⟨c, slowRho n N₀ c / 2, slowB N₀ + 1, hc0, by positivity, t, hto, ht0, fun N hN => ?_, ?_⟩
  · obtain ⟨a1, a2, a3, a4, a5⟩ := ht N hN
    exact ⟨a1, a2, a3, a4, a5⟩
  · intro w hw hwρ
    have hρm0 : 0 < slowRho n N₀ c / 2 := by positivity
    have hq : w / (slowRho n N₀ c / 2) < 1 := (div_lt_one hρm0).2 hwρ
    have hq0 : 0 ≤ w / (slowRho n N₀ c / 2) := by positivity
    have hsum : Summable fun j : ℕ => (slowB N₀ + 1) * c * (w / (slowRho n N₀ c / 2)) ^ j :=
      (summable_geometric_of_lt_one hq0 hq).mul_left _
    have hcont : ContinuousOn (fun N => ∑' j, coeff j (ser (echoA n N)) * w ^ j) t := by
      refine continuousOn_tsum (u := fun j => (slowB N₀ + 1) * c * (w / (slowRho n N₀ c / 2)) ^ j) (fun j => ?_) hsum
        (fun j N hN => ?_)
      · intro N hN
        obtain ⟨a1, -, -, -, a5⟩ := ht N hN
        simp only [coeff_ser_eq]
        exact ((echoA_cont (n := n) a1 a5 j).mul continuousAt_const).continuousWithinAt
      · obtain ⟨a1, a2, a3, a4, a5⟩ := ht N hN
        have hρN := slowRho_pos (n := n) hc0 a1
        have hb := slow_bound (n := n) hc0 a1 a2 j
        have hsingle : |echoA n N j| * slowRho n N c ^ j ≤ slowB N * slowRho n N c := by
          refine le_trans ?_ (hb)
          exact Finset.single_le_sum (f := fun l => |echoA n N l| * slowRho n N c ^ l) (fun l _ => by positivity)
            (Finset.mem_range.mpr (by omega))
        have hρle : slowRho n N c ≤ c := by
          have := slowRho_mul (n := n) hc0 a1
          have hD : 1 ≤ (1 + N) + |kap n N| * (1 + slowB N) ^ 2 := by
            have : 0 ≤ |kap n N| * (1 + slowB N) ^ 2 := by positivity
            linarith
          nlinarith
        rw [Real.norm_eq_abs, coeff_ser_eq, abs_mul, abs_pow, abs_of_pos hw]
        have hw' : w ^ j = (w / slowRho n N c) ^ j * slowRho n N c ^ j := by
          rw [← mul_pow]; field_simp
        have hratio : w / slowRho n N c ≤ w / (slowRho n N₀ c / 2) :=
          div_le_div_of_nonneg_left hw.le hρm0 a3.le
        have hB : slowB N ≤ slowB N₀ + 1 := a4.le
        calc |echoA n N j| * w ^ j = (|echoA n N j| * slowRho n N c ^ j) * (w / slowRho n N c) ^ j := by
              rw [hw']; ring
          _ ≤ (slowB N * slowRho n N c) * (w / (slowRho n N₀ c / 2)) ^ j := by
              have := (slowB_pos a1).le
              have hpos : 0 ≤ slowB N * slowRho n N c := by positivity
              exact mul_le_mul hsingle (pow_le_pow_left₀ (by positivity) hratio j) (by positivity) hpos
          _ ≤ ((slowB N₀ + 1) * c) * (w / (slowRho n N₀ c / 2)) ^ j := by
              have := slowB_pos hN1
              refine mul_le_mul_of_nonneg_right (mul_le_mul hB hρle hρN.le (by linarith)) (by positivity)
    exact hcont.continuousAt (hto.mem_nhds ht0)

end

end DSS.EchoFreeSlowCont
