import DSS.CssConstraint

/-!
# Theorem 1, the converse, step 1: a smooth function with a non-integer power law is zero to that order (proof/FORMAL.md row 98; #1329)

`flat_zero`: if z is C^M at 0, N is not a whole number, N < M, and z (w)/w^N → C as w → 0⁺, then C = 0. By Taylor's theorem
(Peano's remainder, `taylor_isLittleO`) the low Taylor coefficients of z vanish, since z/w^i = (z/w^N) w^(N − i) → 0 for i < N, and
then z/w^M tends to a finite limit, so z/w^N = (z/w^M) w^(M − N) → 0.

Not in Lean: that E1–E4 are the Einstein–scalar equations.
-/

namespace DSS.EchoFreeLiftFlat

open Set Filter Topology Asymptotics

noncomputable section

/-- Taylor at 0: if the Taylor coefficients of order < i vanish, then z (w)/w^i tends to d_i/i! at 0⁺. -/
theorem taylor_lim {z : ℝ → ℝ} {M i : ℕ} {ε : ℝ} (hε : 0 < ε) (hz : ContDiffOn ℝ M z (Ioo (-ε) ε)) (hi : i ≤ M)
    (hlow : ∀ k < i, iteratedDerivWithin k z (Ioo (-ε) ε) 0 = 0) :
    Tendsto (fun w => z w / w ^ i) (𝓝[>] 0) (𝓝 (iteratedDerivWithin i z (Ioo (-ε) ε) 0 / (i.factorial : ℝ))) := by
  have h0 : (0 : ℝ) ∈ Ioo (-ε) ε := ⟨by linarith, hε⟩
  have hlo := taylor_isLittleO (convex_Ioo (-ε) ε) h0 (hz.of_le (by exact_mod_cast hi))
  have hT : ∀ w : ℝ, taylorWithinEval z i (Ioo (-ε) ε) 0 w =
      (((i.factorial : ℝ))⁻¹ * w ^ i) * iteratedDerivWithin i z (Ioo (-ε) ε) 0 := by
    intro w
    rw [taylor_within_apply, Finset.sum_range_succ, Finset.sum_eq_zero]
    · simp
    · intro k hk
      rw [hlow k (Finset.mem_range.1 hk)]; simp
  have hmem : Ioo (-ε) ε ∈ 𝓝 (0 : ℝ) := isOpen_Ioo.mem_nhds h0
  have hlo' : (fun w => z w - taylorWithinEval z i (Ioo (-ε) ε) 0 w) =o[𝓝[>] 0] fun w => (w - 0) ^ i :=
    hlo.mono (by rw [nhdsWithin_eq_nhds.2 hmem]; exact nhdsWithin_le_nhds)
  have hq : Tendsto (fun w => (z w - taylorWithinEval z i (Ioo (-ε) ε) 0 w) / w ^ i) (𝓝[>] 0) (𝓝 0) := by
    have := hlo'.tendsto_div_nhds_zero
    simpa using this
  have hev : (fun w => z w / w ^ i) =ᶠ[𝓝[>] 0] fun w =>
      (z w - taylorWithinEval z i (Ioo (-ε) ε) 0 w) / w ^ i +
        iteratedDerivWithin i z (Ioo (-ε) ε) 0 / (i.factorial : ℝ) := by
    filter_upwards [self_mem_nhdsWithin] with w hw
    have hw0 : (0 : ℝ) < w := hw
    have : w ^ i ≠ 0 := (pow_pos hw0 i).ne'
    rw [hT w]
    field_simp
    ring
  refine Tendsto.congr' hev.symm ?_
  simpa using hq.add_const (iteratedDerivWithin i z (Ioo (-ε) ε) 0 / (i.factorial : ℝ))

theorem rpow_split {w N : ℝ} (hw : 0 < w) (i : ℕ) : w ^ N = w ^ i * w ^ (N - i) := by
  rw [← Real.rpow_natCast, ← Real.rpow_add hw]; congr 1; ring

theorem tendsto_rpow_zero {e : ℝ} (he : 0 < e) : Tendsto (fun w : ℝ => w ^ e) (𝓝[>] 0) (𝓝 0) := by
  have := (Real.continuousAt_rpow_const 0 e (Or.inr he.le)).tendsto
  rw [Real.zero_rpow he.ne'] at this
  exact this.mono_left nhdsWithin_le_nhds

/-- If z (w)/w^N → C and N > i, then z (w)/w^i → 0. -/
theorem lim_lower {z : ℝ → ℝ} {N C : ℝ} {i : ℕ} (hi : (i : ℝ) < N)
    (hlim : Tendsto (fun w => z w / w ^ N) (𝓝[>] 0) (𝓝 C)) : Tendsto (fun w => z w / w ^ i) (𝓝[>] 0) (𝓝 0) := by
  have h := hlim.mul (tendsto_rpow_zero (e := N - i) (by linarith))
  rw [mul_zero] at h
  refine h.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with w hw
  have hw0 : (0 : ℝ) < w := hw
  have : w ^ N = w ^ i * w ^ (N - i) := rpow_split hw0 i
  have h1 : w ^ i ≠ 0 := (pow_pos hw0 i).ne'
  have h2 : w ^ (N - (i : ℝ)) ≠ 0 := (Real.rpow_pos_of_pos hw0 _).ne'
  rw [this]
  field_simp

/-- **Flatness.** A function that is C^M at 0, with z (w)/w^N → C at 0⁺ for a non-whole N < M, has C = 0. -/
theorem flat_zero {z : ℝ → ℝ} {N C : ℝ} {M : ℕ} (hN0 : 0 < N) (hnw : ∀ k : ℕ, N ≠ k) (hNM : N < M)
    (hz : ContDiffAt ℝ M z 0) (hlim : Tendsto (fun w => z w / w ^ N) (𝓝[>] 0) (𝓝 C)) : C = 0 := by
  have hev := hz.eventually (by simp)
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.1 hev
  have hon : ContDiffOn ℝ M z (Ioo (-ε) ε) := fun y hy =>
    (hball (by rw [Real.dist_eq, sub_zero, abs_lt]; exact ⟨hy.1, hy.2⟩)).contDiffWithinAt
  set d : ℕ → ℝ := fun k => iteratedDerivWithin k z (Ioo (-ε) ε) 0 with hd
  have hfl : (⌊N⌋₊ : ℝ) < N := by
    have h1 : (⌊N⌋₊ : ℝ) ≤ N := Nat.floor_le hN0.le
    exact lt_of_le_of_ne h1 (fun h => hnw _ h.symm)
  have hfM : ⌊N⌋₊ < M := by
    have : (⌊N⌋₊ : ℝ) < M := hfl.trans hNM
    exact_mod_cast this
  have hzero : ∀ i, i ≤ ⌊N⌋₊ → d i = 0 := by
    intro i
    induction i using Nat.strong_induction_on with
    | _ i ih =>
      intro hi
      have hlow : ∀ k < i, iteratedDerivWithin k z (Ioo (-ε) ε) 0 = 0 := fun k hk => ih k hk (by omega)
      have h1 := taylor_lim hε hon (by omega : i ≤ M) hlow
      have h2 := lim_lower (z := z) (i := i) (by exact lt_of_le_of_lt (by exact_mod_cast hi) hfl) hlim
      have h3 := tendsto_nhds_unique h1 h2
      have hf : (i.factorial : ℝ) ≠ 0 := by positivity
      exact (div_eq_zero_iff.1 h3).resolve_right hf
  have hlow : ∀ k < ⌊N⌋₊ + 1, iteratedDerivWithin k z (Ioo (-ε) ε) 0 = 0 := fun k hk => hzero k (by omega)
  have h1 := taylor_lim hε hon (by omega : ⌊N⌋₊ + 1 ≤ M) hlow
  have hNm : N < ((⌊N⌋₊ + 1 : ℕ) : ℝ) := by push_cast; exact Nat.lt_floor_add_one N
  have h3 := h1.mul (tendsto_rpow_zero (e := ((⌊N⌋₊ + 1 : ℕ) : ℝ) - N) (by linarith))
  rw [mul_zero] at h3
  have h4 : Tendsto (fun w => z w / w ^ N) (𝓝[>] 0) (𝓝 0) := by
    refine h3.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with w hw
    have hw0 : (0 : ℝ) < w := hw
    have hsp : w ^ (((⌊N⌋₊ + 1 : ℕ) : ℝ)) = w ^ N * w ^ (((⌊N⌋₊ + 1 : ℕ) : ℝ) - N) := by
      rw [← Real.rpow_add hw0]; congr 1; ring
    rw [Real.rpow_natCast] at hsp
    have h5 : w ^ N ≠ 0 := (Real.rpow_pos_of_pos hw0 _).ne'
    have h6 : w ^ (((⌊N⌋₊ + 1 : ℕ) : ℝ) - N) ≠ 0 := (Real.rpow_pos_of_pos hw0 _).ne'
    rw [hsp]
    field_simp
  exact tendsto_nhds_unique hlim h4

end

end DSS.EchoFreeLiftFlat
