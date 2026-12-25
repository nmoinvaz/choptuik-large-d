import Mathlib
import DSS.EchoFreeSigns

/-!
# Theorem 1 of notes/NEW_MATH.md, step 3's conclusion: a zero of C between two integers (proof/FORMAL.md row 57; #1329)

C(N) is the constant of the rough part of the center's solution at the light cone (notes/NEW_MATH.md step 2): the
solution is smooth at the cone exactly where C(N) = 0. Step 3 says that near an integer k, C(N) (N − k) → −R_k/2 as
N → k from above and C(N) (N − k − 1) → −R_(k+1)/2 as N → (k + 1) from below.

* `zero_between`: if C is continuous on (k, k + 1) and the two limits hold with R_k, R_(k+1) > 0, then C has a zero in
  (k, k + 1) (C goes from −∞ to +∞).
* `NormalForm n C k₀`: **the one named hypothesis.** It stands for step 2 and 3's use of Poincaré's and Dulac's normal
  form at the node (analytic coordinates in which the field is linear up to the one resonant term ρ(N) ξ^k, with ρ
  analytic in N on a neighborhood of k, ρ(k) = −R_k): for every whole k ≥ k₀, C is continuous on (k, k + 1) and has
  the two limits above, with R_k = `Rj n k (echoA n k) k` of `DSS/EchoFreeSigns.lean`. Not proved in Lean.
* `echoFree_zeros`: for 1 < n < 4, k₀ > 1 and k₀ > 2/(4 − n), `NormalForm n C k₀` gives a zero N_k of C in
  (k, k + 1) for every whole k ≥ k₀, strictly increasing and unbounded.
* `echoFree_rsq`: with Q = 1 − n/(2N) and r² = n Q, r² at the zeros tends to n from below.

Each has a control: a C without the second limit has no zero (`zero_between_control`), and the sign of R matters.
-/

namespace DSS.EchoFreeZero

open Filter Topology Set

noncomputable section

/-- **Step 3's conclusion.** -/
theorem zero_between {C : ℝ → ℝ} {k Rk Rk1 : ℝ} (hC : ContinuousOn C (Ioo k (k + 1)))
    (hR : 0 < Rk) (hR1 : 0 < Rk1)
    (h0 : Tendsto (fun N => C N * (N - k)) (𝓝[>] k) (𝓝 (-Rk / 2)))
    (h1 : Tendsto (fun N => C N * (N - (k + 1))) (𝓝[<] (k + 1)) (𝓝 (-Rk1 / 2))) :
    ∃ N ∈ Ioo k (k + 1), C N = 0 := by
  -- a point just above k where C < 0
  have e0 : ∀ᶠ N in 𝓝[>] k, C N * (N - k) < 0 := h0.eventually (gt_mem_nhds (by linarith))
  have e0' : ∀ᶠ N in 𝓝[>] k, N < k + 1 := by
    have : Iio (k + 1) ∈ 𝓝[>] k := mem_nhdsWithin_of_mem_nhds (Iio_mem_nhds (by linarith))
    exact this
  obtain ⟨a, ha⟩ := (e0.and (e0'.and self_mem_nhdsWithin)).exists
  -- a point just below k + 1 where C > 0
  have e1 : ∀ᶠ N in 𝓝[<] (k + 1), C N * (N - (k + 1)) < 0 := h1.eventually (gt_mem_nhds (by linarith))
  have e1' : ∀ᶠ N in 𝓝[<] (k + 1), k < N := by
    have : Ioi k ∈ 𝓝[<] (k + 1) := mem_nhdsWithin_of_mem_nhds (Ioi_mem_nhds (by linarith))
    exact this
  obtain ⟨b, hb⟩ := (e1.and (e1'.and self_mem_nhdsWithin)).exists
  obtain ⟨ha1, ha2, ha3⟩ := ha
  obtain ⟨hb1, hb2, hb3⟩ := hb
  have hak : 0 < a - k := by have : k < a := ha3; linarith
  have hbk : b - (k + 1) < 0 := by have : b < k + 1 := hb3; linarith
  have Ca : C a < 0 := by
    by_contra h; push Not at h; nlinarith
  have Cb : 0 < C b := by
    by_contra h; push Not at h; nlinarith
  have hsub : uIcc a b ⊆ Ioo k (k + 1) := by
    intro x hx
    rw [mem_uIcc] at hx
    have : k < a := ha3
    have : b < k + 1 := hb3
    have : a < k + 1 := ha2
    have : k < b := hb2
    constructor <;> rcases hx with hx | hx <;> linarith [hx.1, hx.2]
  obtain ⟨c, hc, hc0⟩ := intermediate_value_uIcc (hC.mono hsub) (show (0 : ℝ) ∈ uIcc (C a) (C b) from
    mem_uIcc.2 (Or.inl ⟨Ca.le, Cb.le⟩))
  exact ⟨c, hsub hc, hc0⟩

/-- The obstruction R_k of `DSS/EchoFreeSigns.lean` at N = k. -/
def Rk (n : ℝ) (k : ℕ) : ℝ := DSS.EchoFreeSigns.Rj n k (DSS.EchoFreeSigns.echoA n k) k

/-- **The named hypothesis** (the normal form near each integer k ≥ k₀; see the file's docstring). -/
structure NormalForm (n : ℝ) (C : ℝ → ℝ) (k₀ : ℕ) : Prop where
  cont : ∀ k : ℕ, k₀ ≤ k → ContinuousOn C (Ioo (k : ℝ) (k + 1))
  below : ∀ k : ℕ, k₀ ≤ k →
    Tendsto (fun N => C N * (N - k)) (𝓝[>] (k : ℝ)) (𝓝 (-(Rk n k) / 2))
  above : ∀ k : ℕ, k₀ ≤ k →
    Tendsto (fun N => C N * (N - (k + 1))) (𝓝[<] ((k : ℝ) + 1)) (𝓝 (-(Rk n (k + 1)) / 2))

/-- One zero in each (k, k + 1), k ≥ k₀. -/
theorem zero_in_gap {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀)
    (hk : 2 / (4 - n) < k₀) (H : NormalForm n C k₀) {k : ℕ} (hkk : k₀ ≤ k) :
    ∃ N ∈ Ioo (k : ℝ) (k + 1), C N = 0 := by
  have hkR : 2 / (4 - n) < k := lt_of_lt_of_le hk (by exact_mod_cast hkk)
  have hkR1 : 2 / (4 - n) < ((k + 1 : ℕ) : ℝ) := by push_cast; linarith
  have p0 : 0 < Rk n k := DSS.EchoFreeSigns.echoR_pos h1 h4 (by omega) hkR
  have p1 : 0 < Rk n (k + 1) := DSS.EchoFreeSigns.echoR_pos h1 h4 (by omega) hkR1
  exact zero_between (H.cont k hkk) p0 p1 (H.below k hkk) (H.above k hkk)

/-- **Theorem 1 (b), given the normal form:** infinitely many zeros of C, one in each (k, k + 1) for k ≥ k₀, strictly
increasing and unbounded, and `C` vanishes at each. -/
theorem echoFree_zeros {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀)
    (hk : 2 / (4 - n) < k₀) (H : NormalForm n C k₀) :
    ∃ N : ℕ → ℝ, StrictMono N ∧ Tendsto N atTop atTop ∧
      ∀ j : ℕ, C (N j) = 0 ∧ ((k₀ + j : ℕ) : ℝ) < N j ∧ N j < ((k₀ + j : ℕ) : ℝ) + 1 := by
  choose f hf using fun j : ℕ => zero_in_gap h1 h4 hk1 hk H (k := k₀ + j) (by omega)
  refine ⟨f, ?_, ?_, fun j => ⟨(hf j).2, (hf j).1.1, (hf j).1.2⟩⟩
  · refine strictMono_nat_of_lt_succ fun j => ?_
    have a := (hf j).1.2
    have b := (hf (j + 1)).1.1
    have : ((k₀ + (j + 1) : ℕ) : ℝ) = ((k₀ + j : ℕ) : ℝ) + 1 := by push_cast; ring
    linarith
  · refine tendsto_atTop_mono (fun j => (hf j).1.1.le) ?_
    have : Tendsto (fun j : ℕ => ((k₀ + j : ℕ) : ℝ)) atTop atTop :=
      tendsto_natCast_atTop_atTop.comp (tendsto_atTop_mono (fun j => Nat.le_add_left j k₀) tendsto_id)
    exact this

/-- r² = n Q with Q = 1 − n/(2N) (N = n/(2(1 − Q))): at the zeros it tends to n, from below. -/
theorem echoFree_rsq {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (h1 : 1 < n) (h4 : n < 4) (hk1 : 1 < k₀)
    (hk : 2 / (4 - n) < k₀) (H : NormalForm n C k₀) :
    ∃ N : ℕ → ℝ, (∀ j, C (N j) = 0 ∧ n / 2 < N j) ∧ StrictMono N ∧
      Tendsto (fun j => n * (1 - n / (2 * N j))) atTop (𝓝 n) ∧
      ∀ j, n * (1 - n / (2 * N j)) < n := by
  obtain ⟨N, hmono, hN, hj⟩ := echoFree_zeros h1 h4 hk1 hk H
  have hpos : ∀ j, 0 < N j := by
    intro j
    have := (hj j).2.1
    have : (0 : ℝ) ≤ ((k₀ + j : ℕ) : ℝ) := Nat.cast_nonneg _
    linarith
  have hhalf : ∀ j, n / 2 < N j := by
    intro j
    have h := (hj j).2.1
    have hk0 : (n / 2 : ℝ) ≤ 2 / (4 - n) := by
      have h4n : 0 < 4 - n := by linarith
      rw [le_div_iff₀ h4n]; nlinarith [sq_nonneg (n - 2)]
    have : (k₀ : ℝ) ≤ ((k₀ + j : ℕ) : ℝ) := by exact_mod_cast Nat.le_add_right _ _
    linarith
  refine ⟨N, fun j => ⟨(hj j).1, hhalf j⟩, hmono, ?_, fun j => ?_⟩
  · have h0 : Tendsto (fun j => n / (2 * N j)) atTop (𝓝 0) :=
      tendsto_const_nhds.div_atTop (hN.const_mul_atTop (by norm_num : (0 : ℝ) < 2))
    have := (tendsto_const_nhds (x := (1 : ℝ))).sub h0
    simpa using this.const_mul n
  · have : 0 < n / (2 * N j) := by have := hpos j; positivity
    nlinarith

/-- Control: with R_k = 1 and R_(k+1) = −1 (opposite signs) the conclusion fails: C(N) = 1/(2 N (N − 1)) has the two
limits at k = 0 and no zero in (0, 1). -/
theorem zero_between_control : ¬ ∀ (C : ℝ → ℝ), ContinuousOn C (Ioo (0 : ℝ) (0 + 1)) →
    Tendsto (fun N => C N * (N - 0)) (𝓝[>] (0 : ℝ)) (𝓝 (-1 / 2)) →
    Tendsto (fun N => C N * (N - (0 + 1))) (𝓝[<] ((0 : ℝ) + 1)) (𝓝 (-(-1) / 2)) →
    ∃ N ∈ Ioo (0 : ℝ) (0 + 1), C N = 0 := by
  intro h
  have hc : ContinuousOn (fun N : ℝ => 1 / (2 * N * (N - 1))) (Ioo (0 : ℝ) (0 + 1)) := by
    refine ContinuousOn.div continuousOn_const (by fun_prop) fun N hN => ?_
    have h0 : 0 < N := hN.1
    have h1 : N < 1 := by simpa using hN.2
    have : 2 * N * (N - 1) < 0 := by nlinarith
    exact this.ne
  have l0 : Tendsto (fun N : ℝ => 1 / (2 * N * (N - 1)) * (N - 0)) (𝓝[>] (0 : ℝ)) (𝓝 (-1 / 2)) := by
    have e : (fun N : ℝ => 1 / (2 * N * (N - 1)) * (N - 0)) =ᶠ[𝓝[>] (0 : ℝ)] fun N => 1 / (2 * (N - 1)) := by
      filter_upwards [Ioo_mem_nhdsGT (show (0 : ℝ) < 1 by norm_num)] with N hN
      have h1 : N - 1 ≠ 0 := by linarith [hN.2]
      have h0 : N ≠ 0 := hN.1.ne'
      simp only [sub_zero]; field_simp
    refine Tendsto.congr' e.symm ?_
    have hc : ContinuousAt (fun N : ℝ => 1 / (2 * (N - 1))) 0 :=
      ContinuousAt.div continuousAt_const (by fun_prop) (by norm_num)
    have := hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Ioi (0 : ℝ)))
    convert this using 2; norm_num
  have l1 : Tendsto (fun N : ℝ => 1 / (2 * N * (N - 1)) * (N - (0 + 1))) (𝓝[<] ((0 : ℝ) + 1))
      (𝓝 (-(-1) / 2)) := by
    have e : (fun N : ℝ => 1 / (2 * N * (N - 1)) * (N - (0 + 1))) =ᶠ[𝓝[<] ((0 : ℝ) + 1)]
        fun N => 1 / (2 * N) := by
      filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < 0 + 1 by norm_num)] with N hN
      have h1 : N - 1 ≠ 0 := by linarith [hN.2]
      have h0 : N ≠ 0 := hN.1.ne'
      simp only [zero_add]; field_simp
    refine Tendsto.congr' e.symm ?_
    have hc : ContinuousAt (fun N : ℝ => 1 / (2 * N)) (0 + 1) :=
      ContinuousAt.div continuousAt_const (by fun_prop) (by norm_num)
    have := hc.tendsto.mono_left (nhdsWithin_le_nhds (s := Iio ((0 : ℝ) + 1)))
    convert this using 2; norm_num
  obtain ⟨N, hN, hC⟩ := h (fun N => 1 / (2 * N * (N - 1))) hc l0 l1
  have h0 : 0 < N := hN.1
  have h1 : N < 1 := by simpa using hN.2
  have : 2 * N * (N - 1) < 0 := by nlinarith
  have : 1 / (2 * N * (N - 1)) < 0 := by
    rw [one_div]; exact inv_lt_zero.2 this
  linarith

end

end DSS.EchoFreeZero
