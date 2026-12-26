import Mathlib
import DSS.EchoFreeSigns

/-!
# Theorem 1 of notes/NEW_MATH.md, step 3's conclusion: a zero of C between two integers (proof/FORMAL.md row 57; #1329)

C(N) is the constant of the rough part of the center's solution at the light cone (notes/NEW_MATH.md step 2): the
solution is smooth at the cone exactly where C(N) = 0. Step 3 says that near an integer k, C(N) (N − k) → −R_k/2 as
N → k from above and C(N) (N − k − 1) → −R_(k+1)/2 as N → (k + 1) from below.

* `zero_between`: if C is continuous on (k, k + 1) and the two limits hold with R_k, R_(k+1) > 0, then C has a zero in
  (k, k + 1) (C goes from −∞ to +∞).
* `NormalForm n C k₀`: C continuous on every (k, k + 1) with k ≥ k₀ and the two limits, with R_k = `Rj n k (echoA n k) k`
  of `DSS/EchoFreeSigns.lean`.
* `normal_form_solution`, `const_of_curve`: in the normal form ξ′ = 2ξ, η′ = 2Nη + ρ ξ^k the curve η = ρ ξ^k/(2 (k − N)) +
  C ξ^N solves the system, and the curve through η₀ at ξ₀ has C = ξ₀^(−N) η₀ − ρ ξ₀^(k−N)/(2 (k − N)) (step 3's formula).
* `NormalFormData n C k₀`: **the one named hypothesis.** For every whole k ≥ k₀: C is continuous on (k, k + 1), and near
  k it has step 3's form C(N) = ξ₀^(−N) η(N) − ρ(N) ξ₀^(k−N)/(2 (k − N)), η bounded, ρ continuous at k with ρ(k) = −R_k.
  It stands for the analytic coordinates at the node (Poincaré's theorem for N not whole, Dulac's with a parameter near
  a whole N, step 2 and 3) and for the continuity of C in N. `normalFormData_Cc` (`DSS/EchoFreePole.lean`) proves it for
  the center's constant, by a comparison curve in place of those coordinates. `limit_of_rep` and
  `normalForm_of_data` derive `NormalForm` from it.
* `Cmodel`, `Cmodel_data`: C(N) = −R_k/(2 (N − k)) + R_(k+1)/(2 (k + 1 − N)) on (k, k + 1) satisfies `NormalFormData` for
  every n and k₀ (the hypothesis is not empty; it is the shape of step 3, not the center's constant).
* `echoFree_zeros`: for 1 < n < 4, k₀ > 1 and k₀ > 2/(4 − n), `NormalFormData n C k₀` gives a zero N_j of C in
  (k₀ + j, k₀ + j + 1) for every j, strictly increasing and unbounded.
* `echoFree_rsq`: with Q = 1 − n/(2N) and r² = n Q, r² at the zeros tends to n from below.

Each has a control: opposite signs of R_k and R_(k+1) give a C with no zero (`zero_between_control`).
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

theorem xi_pow (ξ₀ : ℝ) (k : ℕ) (t : ℝ) : (ξ₀ * Real.exp (2 * t)) ^ k = ξ₀ ^ k * Real.exp (2 * k * t) := by
  rw [mul_pow, ← Real.exp_nat_mul]
  ring_nf

/-- **Step 3's integration.** In the normal form ξ′ = 2ξ, η′ = 2Nη + ρ ξ^k the curve through ξ(t) = ξ₀ e^(2t) with
η(t) = ρ ξ(t)^k/(2 (k − N)) + C ξ₀^N e^(2Nt) solves the system (`xi_pow`: ξ(t)^k = ξ₀^k e^(2kt)): the analytic curve is
η = ρ ξ^k/(2 (k − N)) and the general one adds C ξ^N. -/
theorem normal_form_solution {N ρ C ξ₀ : ℝ} {k : ℕ} (hk : (k : ℝ) ≠ N) (t : ℝ) :
    HasDerivAt (fun t => ξ₀ * Real.exp (2 * t)) (2 * (ξ₀ * Real.exp (2 * t))) t ∧
    HasDerivAt (fun t => ρ * ξ₀ ^ k * Real.exp (2 * k * t) / (2 * ((k : ℝ) - N)) + C * ξ₀ ^ N * Real.exp (2 * N * t))
      (2 * N * (ρ * ξ₀ ^ k * Real.exp (2 * k * t) / (2 * ((k : ℝ) - N)) + C * ξ₀ ^ N * Real.exp (2 * N * t)) +
        ρ * ξ₀ ^ k * Real.exp (2 * k * t)) t := by
  have h1 : ∀ c : ℝ, HasDerivAt (fun t : ℝ => Real.exp (c * t)) (c * Real.exp (c * t)) t := by
    intro c
    have := ((hasDerivAt_id t).const_mul c).exp
    simpa [mul_comm] using this
  refine ⟨?_, ?_⟩
  · have := (h1 2).const_mul ξ₀
    exact this.congr_deriv (by ring)
  · have hp := ((h1 (2 * k)).const_mul (ρ * ξ₀ ^ k)).div_const (2 * ((k : ℝ) - N))
    have hq := (h1 (2 * N)).const_mul (C * ξ₀ ^ N)
    have h := hp.add hq
    have hk' : (k : ℝ) - N ≠ 0 := sub_ne_zero.2 hk
    refine h.congr_deriv ?_
    field_simp
    ring

/-- The constant of integration: the curve with η = η₀ at ξ = ξ₀ has C = ξ₀^(−N) η₀ − ρ ξ₀^(k − N)/(2 (k − N)), the
formula of step 3 and of `NormalFormData`. -/
theorem const_of_curve {N ρ η₀ ξ₀ C : ℝ} {k : ℕ} (hξ : 0 < ξ₀) :
    η₀ = ρ * ξ₀ ^ k / (2 * ((k : ℝ) - N)) + C * ξ₀ ^ N ↔
      C = ξ₀ ^ (-N) * η₀ - ρ * ξ₀ ^ ((k : ℝ) - N) / (2 * ((k : ℝ) - N)) := by
  have e1 : ξ₀ ^ (-N) * ξ₀ ^ N = 1 := by rw [← Real.rpow_add hξ]; simp
  have e2 : ξ₀ ^ ((k : ℝ) - N) = ξ₀ ^ k * ξ₀ ^ (-N) := by
    rw [sub_eq_add_neg, Real.rpow_add hξ, Real.rpow_natCast]
  rw [e2]
  generalize ξ₀ ^ (-N) = b at *
  generalize ξ₀ ^ N = a at *
  constructor
  · intro h
    linear_combination (-b) * h - C * e1
  · intro h
    linear_combination (-a) * h - (η₀ - ρ * ξ₀ ^ k / (2 * ((k : ℝ) - N))) * e1

/-- **The named hypothesis, in the form of step 3's formula.** For every whole k ≥ k₀: C is continuous on (k, k + 1),
and near N = k, N ≠ k, the center's constant has the form of step 3,
C(N) = ξ₀^(−N) η(N) − ρ(N) ξ₀^(k − N) / (2 (k − N)),
with ξ₀ > 0 fixed (where the center's curve crosses), η bounded near k (the center's curve at ξ₀), and ρ continuous at k
with ρ(k) = −R_k (the resonant coefficient of the normal form ξ′ = 2ξ, η′ = 2Nη + ρ(N) ξ^k, step 3 and (S7)). It stands for
the analytic coordinates at the node (Poincaré's theorem for N not whole, Dulac's with a parameter near whole N) and for
the continuity of C between integers. `DSS/EchoFreePole.lean` proves it for the center's constant (`normalFormData_Cc`). `normalForm_of_data`
derives `NormalForm` from it. -/
structure NormalFormData (n : ℝ) (C : ℝ → ℝ) (k₀ : ℕ) : Prop where
  cont : ∀ k : ℕ, k₀ ≤ k → ContinuousOn C (Ioo (k : ℝ) (k + 1))
  rep : ∀ k : ℕ, k₀ ≤ k → ∃ (ξ₀ M : ℝ) (η ρ : ℝ → ℝ), 0 < ξ₀ ∧ ContinuousAt ρ k ∧ ρ k = -(Rk n k) ∧
    (∀ᶠ N in 𝓝 (k : ℝ), |η N| ≤ M) ∧
    ∀ᶠ N in 𝓝[≠] (k : ℝ), C N = ξ₀ ^ (-N) * η N - ρ N * ξ₀ ^ ((k : ℝ) - N) / (2 * ((k : ℝ) - N))

/-- The two limits of step 3 from the formula: C(N)(N − j) → ρ(j)/2 = −R_j/2 as N → j (N ≠ j). -/
theorem limit_of_rep {C η ρ : ℝ → ℝ} {ξ₀ M j R : ℝ} (hξ : 0 < ξ₀) (hρ : ContinuousAt ρ j) (hρj : ρ j = -R)
    (hη : ∀ᶠ N in 𝓝 j, |η N| ≤ M)
    (hC : ∀ᶠ N in 𝓝[≠] j, C N = ξ₀ ^ (-N) * η N - ρ N * ξ₀ ^ (j - N) / (2 * (j - N))) :
    Tendsto (fun N => C N * (N - j)) (𝓝[≠] j) (𝓝 (-R / 2)) := by
  have hpow' : ContinuousAt (fun N : ℝ => ξ₀ ^ (-N)) j :=
    ContinuousAt.rpow continuousAt_const continuousAt_id.neg (Or.inl hξ.ne')
  have hpow : ContinuousAt (fun N : ℝ => ξ₀ ^ (j - N)) j :=
    ContinuousAt.rpow continuousAt_const (continuousAt_const.sub continuousAt_id) (Or.inl hξ.ne')
  -- the second term tends to ρ(j)/2
  have h2 : Tendsto (fun N => ρ N * ξ₀ ^ (j - N) / 2) (𝓝[≠] j) (𝓝 (-R / 2)) := by
    have hc : ContinuousAt (fun N => ρ N * ξ₀ ^ (j - N) / 2) j := (hρ.mul hpow).div_const 2
    have hv : ρ j * ξ₀ ^ (j - j) / 2 = -R / 2 := by rw [sub_self, Real.rpow_zero, mul_one, hρj]
    rw [← hv]
    exact hc.tendsto.mono_left nhdsWithin_le_nhds
  -- the first term tends to 0: bounded times (N − j)
  have h1 : Tendsto (fun N => ξ₀ ^ (-N) * η N * (N - j)) (𝓝[≠] j) (𝓝 0) := by
    have hK : ∀ᶠ N in 𝓝 j, ξ₀ ^ (-N) ≤ ξ₀ ^ (-j) + 1 := by
      have := hpow'.eventually (gt_mem_nhds (show ξ₀ ^ (-j) < ξ₀ ^ (-j) + 1 by linarith))
      filter_upwards [this] with N hN using hN.le
    have hlin : Tendsto (fun N : ℝ => N - j) (𝓝[≠] j) (𝓝 0) := by
      have : Tendsto (fun N : ℝ => N - j) (𝓝 j) (𝓝 (j - j)) :=
        (continuous_id.sub continuous_const).tendsto j
      simpa using this.mono_left nhdsWithin_le_nhds
    have hlin' : Tendsto (fun N : ℝ => (ξ₀ ^ (-j) + 1) * |M| * |N - j|) (𝓝[≠] j) (𝓝 0) := by
      have := (continuous_abs.tendsto (0 : ℝ)).comp hlin
      simpa using this.const_mul ((ξ₀ ^ (-j) + 1) * |M|)
    refine squeeze_zero_norm' ?_ hlin'
    filter_upwards [nhdsWithin_le_nhds hK, nhdsWithin_le_nhds hη] with N hN hηN
    have hpos : 0 < ξ₀ ^ (-N) := Real.rpow_pos_of_pos hξ _
    rw [Real.norm_eq_abs, abs_mul, abs_mul, abs_of_pos hpos]
    have : |η N| ≤ |M| := hηN.trans (le_abs_self M)
    have h3 : 0 ≤ |N - j| := abs_nonneg _
    have hA : ξ₀ ^ (-N) * |η N| ≤ (ξ₀ ^ (-j) + 1) * |M| :=
      mul_le_mul hN this (abs_nonneg _) (hpos.le.trans hN)
    exact mul_le_mul_of_nonneg_right hA h3
  have h3 := Filter.Tendsto.add h1 h2
  rw [zero_add] at h3
  refine h3.congr' ?_
  filter_upwards [hC, self_mem_nhdsWithin] with N hN hne
  have hne' : N - j ≠ 0 := sub_ne_zero.2 hne
  have hne'' : j - N ≠ 0 := sub_ne_zero.2 (Ne.symm hne)
  rw [hN]
  field_simp
  ring

/-- `NormalFormData` gives `NormalForm`. -/
theorem normalForm_of_data {n : ℝ} {C : ℝ → ℝ} {k₀ : ℕ} (H : NormalFormData n C k₀) : NormalForm n C k₀ := by
  refine ⟨H.cont, fun k hk => ?_, fun k hk => ?_⟩
  · obtain ⟨ξ₀, M, η, ρ, hξ, hρ, hρk, hη, hC⟩ := H.rep k hk
    exact (limit_of_rep hξ hρ hρk hη hC).mono_left (nhdsWithin_mono _ (fun x hx => ne_of_gt hx))
  · obtain ⟨ξ₀, M, η, ρ, hξ, hρ, hρk, hη, hC⟩ := H.rep (k + 1) (by omega)
    have := limit_of_rep hξ hρ hρk hη hC
    push_cast at this
    exact this.mono_left (nhdsWithin_mono _ (fun x hx => ne_of_lt hx))

/-- A model with the two poles of step 3: C(N) = −R_k/(2 (N − k)) + R_(k+1)/(2 (k + 1 − N)) for k = ⌊N⌋. -/
def Cmodel (n N : ℝ) : ℝ :=
  -(Rk n ⌊N⌋₊) / (2 * (N - ⌊N⌋₊)) + Rk n (⌊N⌋₊ + 1) / (2 * ((⌊N⌋₊ : ℝ) + 1 - N))

theorem Cmodel_of_mem {n N : ℝ} {k : ℕ} (h0 : (k : ℝ) ≤ N) (h1 : N < k + 1) :
    Cmodel n N = -(Rk n k) / (2 * (N - k)) + Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)) := by
  have hf : ⌊N⌋₊ = k := (Nat.floor_eq_iff (le_trans (Nat.cast_nonneg k) h0)).2 ⟨h0, h1⟩
  simp [Cmodel, hf]

/-- **Non-vacuity.** `Cmodel` satisfies `NormalFormData` for every n and k₀ (with ξ₀ = 1, ρ = −R_k and η the rest). -/
theorem Cmodel_data (n : ℝ) (k₀ : ℕ) : NormalFormData n (Cmodel n) k₀ := by
  refine ⟨fun k _ => ?_, fun k _ => ?_⟩
  · have hon : EqOn (Cmodel n) (fun N => -(Rk n k) / (2 * (N - k)) + Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)))
        (Ioo (k : ℝ) (k + 1)) := fun N hN => Cmodel_of_mem hN.1.le hN.2
    refine ContinuousOn.congr ?_ hon
    refine ContinuousOn.add (ContinuousOn.div continuousOn_const (by fun_prop) fun N hN => ?_)
      (ContinuousOn.div continuousOn_const (by fun_prop) fun N hN => ?_)
    · have := hN.1; intro h; linarith
    · have := hN.2; intro h; linarith
  · refine ⟨1, |Rk n (k + 1)| + |Rk n (k - 1)|, fun N => Cmodel n N - Rk n k / (2 * ((k : ℝ) - N)),
      fun _ => -(Rk n k), one_pos, continuousAt_const, rfl, ?_, ?_⟩
    · filter_upwards [Ioo_mem_nhds (show (k : ℝ) - 1 / 2 < k by linarith) (show (k : ℝ) < k + 1 / 2 by linarith)]
        with N hN
      have hA : 0 ≤ |Rk n (k + 1)| := abs_nonneg _
      have hB : 0 ≤ |Rk n (k - 1)| := abs_nonneg _
      by_cases hge : (k : ℝ) ≤ N
      · rw [Cmodel_of_mem hge (by linarith [hN.2])]
        have e : -(Rk n k) / (2 * (N - k)) + Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)) -
            Rk n k / (2 * ((k : ℝ) - N)) = Rk n (k + 1) / (2 * ((k : ℝ) + 1 - N)) := by
          rcases eq_or_lt_of_le hge with h | h
          · rw [← h]; simp
          · have h1 : N - k ≠ 0 := by linarith
            have h2 : (k : ℝ) - N ≠ 0 := by linarith
            field_simp
            ring
        rw [e, abs_div]
        have hd : 1 ≤ |2 * ((k : ℝ) + 1 - N)| := by
          rw [abs_of_pos (by linarith [hN.2])]; linarith [hN.2]
        calc |Rk n (k + 1)| / |2 * ((k : ℝ) + 1 - N)| ≤ |Rk n (k + 1)| := div_le_self hA hd
          _ ≤ _ := by linarith
      · push Not at hge
        rcases Nat.eq_zero_or_pos k with hk0 | hk0
        · subst hk0
          have hN0 : N ≤ 0 := by simpa using hge.le
          have hf : ⌊N⌋₊ = 0 := Nat.floor_of_nonpos hN0
          have e : Cmodel n N - Rk n 0 / (2 * (((0 : ℕ) : ℝ) - N)) = Rk n (0 + 1) / (2 * (1 - N)) := by
            simp only [Cmodel, hf, Nat.cast_zero, zero_add, zero_sub, sub_zero]
            have h1 : N ≠ 0 := by
              intro h; simp at hge; linarith
            field_simp
            ring
          rw [e, abs_div]
          have hd : 1 ≤ |2 * (1 - N)| := by rw [abs_of_pos (by linarith)]; linarith
          calc |Rk n (0 + 1)| / |2 * (1 - N)| ≤ |Rk n (0 + 1)| := div_le_self hA hd
            _ ≤ _ := by linarith [hB]
        · have hkr : ((k - 1 : ℕ) : ℝ) = (k : ℝ) - 1 := by
            rw [Nat.cast_sub hk0]; simp
          have h0 : ((k - 1 : ℕ) : ℝ) ≤ N := by rw [hkr]; linarith [hN.1]
          have h1 : N < ((k - 1 : ℕ) : ℝ) + 1 := by rw [hkr]; linarith
          have hk1 : k - 1 + 1 = k := by omega
          have e : Cmodel n N - Rk n k / (2 * ((k : ℝ) - N)) = -(Rk n (k - 1)) / (2 * (N - ((k - 1 : ℕ) : ℝ))) := by
            rw [Cmodel_of_mem h0 h1, hk1, hkr]
            have h2 : (k : ℝ) - N ≠ 0 := by linarith
            have h3 : ((k : ℝ) - 1 + 1 - N) = (k : ℝ) - N := by ring
            rw [h3]
            ring
          rw [e, abs_div, abs_neg]
          have hd : 1 ≤ |2 * (N - ((k - 1 : ℕ) : ℝ))| := by
            rw [hkr, abs_of_pos (by linarith [hN.1])]; linarith [hN.1]
          calc |Rk n (k - 1)| / |2 * (N - ((k - 1 : ℕ) : ℝ))| ≤ |Rk n (k - 1)| := div_le_self hB hd
            _ ≤ _ := by linarith
    · exact Filter.Eventually.of_forall fun N => by simp only [Real.one_rpow]; ring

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
    (hk : 2 / (4 - n) < k₀) (H : NormalFormData n C k₀) :
    ∃ N : ℕ → ℝ, StrictMono N ∧ Tendsto N atTop atTop ∧
      ∀ j : ℕ, C (N j) = 0 ∧ ((k₀ + j : ℕ) : ℝ) < N j ∧ N j < ((k₀ + j : ℕ) : ℝ) + 1 := by
  choose f hf using fun j : ℕ => zero_in_gap h1 h4 hk1 hk (normalForm_of_data H) (k := k₀ + j) (by omega)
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
    (hk : 2 / (4 - n) < k₀) (H : NormalFormData n C k₀) :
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
