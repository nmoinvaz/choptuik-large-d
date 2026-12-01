import DSS

/-!
#1135: 31 mutated statements under the proof scripts of the true ones in `DSS/LemmaB6P.lean` (row 15 of
proof/FORMAL.md, Lemma B6′ of proof/C_selection.md §12: the phase, the transport, the Laplace bound and the Gronwall
bounds; the controls are not copied). This file must NOT compile. From `lean/`:

    lake env lean review/MustFail1135s.lean      -- exit 1, with 41 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135s.py`, which copies each true theorem and
changes only its statement.
-/

namespace DSS.LemmaB6P

open Real Filter Topology Set

noncomputable section

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- 1 + x² in place of 1 − x²: false at x = 1/2, where Φ′ = 8/3 and the changed value is 8/5. -/
theorem wrong_hasDerivAt_PhiR {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    HasDerivAt PhiR (1 / (x * (1 + x ^ 2))) x := by
  have hq : 0 < 1 - x ^ 2 := by nlinarith
  have h := (Real.hasDerivAt_log h0.ne').sub
    (((((hasDerivAt_id x).pow 2).const_sub 1).log hq.ne').div_const 2)
  convert h using 1
  · ext y; simp [PhiR]
  · simp only [Pi.pow_apply, id]; field_simp; ring

/-- 1 + (1 − t)² in place of 1 − (1 − t)²: false at t = 1/2, where the sides are 4/5 and ℓ = 4/3. -/
theorem wrong_ell_eq_PhiR {t : ℝ} (h0 : 0 < t) (h1 : t < 1) :
    t * (1 / ((1 - t) * (1 + (1 - t) ^ 2))) = ell t := by
  have ha : 1 - t ≠ 0 := by linarith
  have hb : 2 - t ≠ 0 := by linarith
  rw [ell, show 1 - (1 - t) ^ 2 = t * (2 - t) by ring]
  field_simp

/-- +Φ in place of −Φ: false at t = 1/2, where ψ = (ln 3)/2 > 0 (`control_psi_sign`). -/
theorem wrong_psi_eq {t : ℝ} (h0 : 0 < t) (h1 : t < 1) : psi t = PhiR (1 - t) := by
  rw [psi, PhiR, show 1 - (1 - t) ^ 2 = t * (2 - t) by ring,
    Real.log_mul h0.ne' (by linarith : (2 : ℝ) - t ≠ 0)]
  ring

/-- ℓ in place of ℓ/t: false at t = 1/2, where ℓ/t = 8/3 and ℓ = 4/3. -/
theorem wrong_hasDerivAt_psi {t : ℝ} (h0 : 0 < t) (h1 : t < 1) : HasDerivAt psi (ell t) t := by
  have ha : 0 < 1 - t := by linarith
  have hb : 0 < 2 - t := by linarith
  have h := (((Real.hasDerivAt_log h0.ne').div_const 2).sub
    (((hasDerivAt_id t).const_sub 1).log ha.ne')).add
    ((((hasDerivAt_id t).const_sub 2).log hb.ne').div_const 2)
  convert h using 1
  · ext y; simp [psi]
  · simp only [id, ell]; field_simp; ring

/-- 1 in place of 1/2: false (`control_ell_one`). -/
theorem wrong_ell_zero : ell 0 = 1 := by norm_num [ell]

/-- t < 3 in place of t < 1: false at t = 3/2, where ℓ = −4. -/
theorem wrong_ell_pos {t : ℝ} (h1 : t < 3) : 0 < ell t := by
  have : 0 < (1 - t) * (2 - t) := mul_pos (by linarith) (by linarith)
  rw [ell]; positivity

/-- −1 ≤ t in place of 0 ≤ t: false at t = −1, where ℓ = 1/6. -/
theorem wrong_half_le_ell {t : ℝ} (h0 : -1 ≤ t) (h1 : t < 1) : 1 / 2 ≤ ell t := by
  have hp : 0 < (1 - t) * (2 - t) := mul_pos (by linarith) (by linarith)
  rw [ell, div_le_div_iff₀ (by norm_num) hp]
  nlinarith

/-- [0, 3) in place of [0, 1): false at 0 < 3/2, where ℓ = 1/2 and −4. -/
theorem wrong_ell_monotoneOn : MonotoneOn ell (Ico 0 3) := by
  intro a ha b hb hab
  have hpa : 0 < (1 - a) * (2 - a) := mul_pos (by linarith [ha.2]) (by linarith [ha.2])
  have hpb : 0 < (1 - b) * (2 - b) := mul_pos (by linarith [hb.2]) (by linarith [hb.2])
  rw [ell, ell, div_le_div_iff₀ hpa hpb]
  nlinarith [ha.1, hb.2]

/-- decreasing in place of increasing: false, since ψ′ = ℓ/t > 0 at t = 1/2. -/
theorem wrong_psi_strictMonoOn : StrictAntiOn psi (Ioo 0 1) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioo 0 1)
  · intro x hx
    exact (hasDerivAt_psi hx.1 hx.2).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioo] at hx
    rw [(hasDerivAt_psi hx.1 hx.2).deriv]
    exact div_pos (ell_pos hx.2) hx.1

/-- k = 1 in place of 0: false at n = 0, t = 1/2, where the sides are 1 and 1/2. -/
theorem wrong_exp_npsi (n : ℝ) {t : ℝ} (h0 : 0 < t) (h1 : t < 1) : Real.exp (n * psi t) = wt n 1 t := by
  have ha : 0 < 1 - t := by linarith
  have hb : 0 < 2 - t := by linarith
  rw [wt, add_zero, Real.rpow_def_of_pos h0, Real.rpow_def_of_pos hb, Real.rpow_def_of_pos ha, ← Real.exp_sub,
    ← Real.exp_add, psi]
  congr 1
  ring

/-- s^(k+1) in place of s^k: false at n = k = 0, s = 1/2, where the sides are 1 and 1/2. -/
theorem wrong_wt_eq (n k : ℝ) {s : ℝ} (h0 : 0 < s) (h1 : s < 1) : wt n k s = Real.exp (n * psi s) * s ^ (k + 1) := by
  rw [exp_npsi n h0 h1, wt, wt, add_zero, Real.rpow_add h0]
  ring

/-- s^(2j) in place of s^j: false at n = k = 0, j = 1, s = 1/2, where the sides are 1/2 and 1/4. -/
theorem wrong_wt_add (n k j : ℝ) {s : ℝ} (h0 : 0 < s) : wt n (k + j) s = s ^ (2 * j) * wt n k s := by
  rw [wt, wt, ← add_assoc, Real.rpow_add h0]
  ring

/-- 0 ≤ n/2 + k in place of 0 < n/2 + k: false at n = k = 0, where wt = 0⁰ = 1. -/
theorem wrong_wt_zero {n k : ℝ} (h : 0 ≤ n / 2 + k) : wt n k 0 = 0 := by
  rw [wt, Real.zero_rpow h.ne', zero_mul]

/-- s < 3 in place of s < 1: false at n = 1, k = 0, s = 3/2, where (1 − s)^n = −1/2 and wt = −√3. -/
theorem wrong_wt_nonneg (n k : ℝ) {s : ℝ} (h0 : 0 ≤ s) (h1 : s < 3) : 0 ≤ wt n k s := by
  have ha : 0 ≤ 1 - s := by linarith
  have hb : 0 ≤ 2 - s := by linarith
  rw [wt]; positivity

/-- −1 ≤ n/2 + k in place of 0 ≤ n/2 + k: false at n = 0, k = −1, s = 0, where wt = s⁻¹ away from 0 and 0 at 0. -/
theorem wrong_continuousAt_wt {n k s : ℝ} (h : -1 ≤ n / 2 + k) (h1 : s < 1) : ContinuousAt (wt n k) s := by
  have ha : 1 - s ≠ 0 := by linarith
  have hb : 2 - s ≠ 0 := by linarith
  have h2 : ContinuousAt (fun x : ℝ => (2 - x) ^ (n / 2)) s :=
    (continuousAt_const.sub continuousAt_id).rpow_const (Or.inl hb)
  have h3 : ContinuousAt (fun x : ℝ => (1 - x) ^ n) s :=
    (continuousAt_const.sub continuousAt_id).rpow_const (Or.inl ha)
  have h4 : (1 - s) ^ n ≠ 0 := (Real.rpow_pos_of_pos (by linarith) n).ne'
  exact (continuousAt_id.rpow_const (Or.inr h)).mul (h2.div h3 h4)

/-- −1 ≤ n/2 + k in place of 0 ≤ n/2 + k: false at n = 0, k = −1, t = 1/2, where wt = s⁻¹ on (0, 1/2] and 0 at 0. -/
theorem wrong_continuousOn_wt {n k t : ℝ} (h : -1 ≤ n / 2 + k) (h1 : t < 1) : ContinuousOn (wt n k) (Icc 0 t) :=
  fun _ hx => (continuousAt_wt h (lt_of_le_of_lt hx.2 h1)).continuousWithinAt

/-- 0 ≤ n in place of 0 < n: false at n = 0, where e^{nψ} = 1. -/
theorem wrong_tendsto_exp_npsi {n : ℝ} (hn : 0 ≤ n) :
    Tendsto (fun t => Real.exp (n * psi t)) (𝓝[>] 0) (𝓝 0) := by
  have hc : Tendsto (wt n 0) (𝓝 0) (𝓝 0) := by
    have := (continuousAt_wt (n := n) (k := 0) (by linarith) (by norm_num : (0 : ℝ) < 1)).tendsto
    rwa [wt_zero (by linarith)] at this
  refine (tendsto_nhdsWithin_of_tendsto_nhds hc).congr' ?_
  filter_upwards [Ioo_mem_nhdsGT (by norm_num : (0 : ℝ) < 1)] with x hx
  exact (exp_npsi n hx.1 hx.2).symm

/-- nℓ in place of nℓ/t: false at n = 1, t = 1/2. -/
theorem wrong_hasDerivAt_exp_npsi (n : ℝ) {t : ℝ} (h0 : 0 < t) (h1 : t < 1) :
    HasDerivAt (fun s => Real.exp (n * psi s)) (n * ell t * Real.exp (n * psi t)) t := by
  convert ((hasDerivAt_psi h0 h1).const_mul n).exp using 1
  ring

/-- n/2 in place of nℓ: false at n = 1, k = 0, s = 1/2, where ℓ = 4/3 and wt > 0. -/
theorem wrong_hasDerivAt_wt (n k : ℝ) {s : ℝ} (h0 : 0 < s) (h1 : s < 1) :
    HasDerivAt (wt n (k + 1)) (wt n k s * (k + 1 + n / 2)) s := by
  have hd := (hasDerivAt_exp_npsi n h0 h1).mul (Real.hasDerivAt_rpow_const (p := k + 1) (Or.inl h0.ne'))
  have he : wt n (k + 1) =ᶠ[𝓝 s] fun x => Real.exp (n * psi x) * x ^ (k + 1) := by
    filter_upwards [Ioo_mem_nhds h0 h1] with x hx
    exact wt_eq n (k + 1) hx.1 hx.2
  refine (hd.congr_of_eventuallyEq he).congr_deriv ?_
  rw [wt_eq n k h0 h1, add_sub_cancel_right, Real.rpow_add_one h0.ne']
  field_simp
  ring

/-- t < 3 in place of t < 1: false at t = 1, where ℓ has a pole and Lean's ℓ(1) is 0. -/
theorem wrong_continuousAt_ell {t : ℝ} (h1 : t < 3) : ContinuousAt ell t := by
  have hp : (1 - t) * (2 - t) ≠ 0 := (mul_pos (by linarith) (by linarith)).ne'
  exact continuousAt_const.div ((continuousAt_const.sub continuousAt_id).mul
    (continuousAt_const.sub continuousAt_id)) hp

/-- no term E U w′: false at V = ℝ, E = 1, U = id, w(s) = s, where the derivative is 1. -/
theorem wrong_hasDerivAt_ansatz {E : ℝ → ℝ} {U : ℝ → V →L[ℝ] V} {w : ℝ → V} {t E' : ℝ} {U' : V →L[ℝ] V} {w' : V}
    (hE : HasDerivAt E E' t) (hU : HasDerivAt U U' t) (hw : HasDerivAt w w' t) :
    HasDerivAt (fun s => E s • U s (w s)) (E' • U t (w t) + E t • U' (w t)) t :=
  (hE.smul (hU.clm_apply hw)).congr_deriv (add_comm _ _)

/-- q in place of E⁻¹q: false at V = ℝ, n = 0, E = 2, U = id, T = 0, w(s) = s/2, q = 1, t = 1, where both sides of the
old equivalence hold and U w′ = 1/2. -/
theorem wrong_transport_cancel {E : ℝ → ℝ} {U : ℝ → V →L[ℝ] V} {w : ℝ → V} {T U' : V →L[ℝ] V} {n t : ℝ}
    {w' a' q : V} (ht : t ≠ 0) (hE0 : E t ≠ 0) (hE : HasDerivAt E (n * ell t / t * E t) t)
    (hU : HasDerivAt U U' t) (hT : t • U' = T.comp (U t)) (hw : HasDerivAt w w' t)
    (ha : HasDerivAt (fun s => E s • U s (w s)) a' t) :
    t • a' = (n * ell t) • (E t • U t (w t)) + T (E t • U t (w t)) + t • q ↔ U t w' = q := by
  rw [ha.unique (hasDerivAt_ansatz hE hU hw)]
  have hTw : T (U t (w t)) = t • U' (w t) := by
    simpa using (DFunLike.congr_fun hT (w t)).symm
  have hc : t * (n * ell t / t * E t) = n * ell t * E t := by field_simp
  have expand : t • ((n * ell t / t * E t) • U t (w t) + E t • (U' (w t) + U t w'))
      = ((n * ell t * E t) • U t (w t) + (t * E t) • U' (w t)) + (t * E t) • U t w' := by
    rw [smul_add, smul_smul, hc, smul_add, smul_add, smul_smul, smul_smul, add_assoc]
  have rhs : (n * ell t) • (E t • U t (w t)) + T (E t • U t (w t))
      = (n * ell t * E t) • U t (w t) + (t * E t) • U' (w t) := by
    rw [map_smul, hTw, smul_smul, smul_smul, mul_comm (E t) t]
  rw [expand, rhs]
  have htE : t * E t ≠ 0 := mul_ne_zero ht hE0
  constructor
  · intro h
    have h2 : (t * E t) • U t w' = t • q := add_left_cancel h
    calc U t w' = (t * E t)⁻¹ • ((t * E t) • U t w') := by rw [smul_smul, inv_mul_cancel₀ htE, one_smul]
      _ = (E t)⁻¹ • q := by rw [h2, smul_smul]; congr 1; field_simp
  · intro h
    rw [h, smul_smul, show t * E t * (E t)⁻¹ = t by field_simp]

/-- n in place of n/2: false at n = 2, k = 0, t = 1/10, where the integral is 0.01111 and the changed bound 0.00782. -/
theorem wrong_laplace {n k t : ℝ} (hn : 0 ≤ n) (hk : 0 ≤ n / 2 + k) (ht0 : 0 ≤ t) (ht1 : t < 1) :
    ∫ s in (0)..t, wt n k s ≤ wt n (k + 1) t / (n + k + 1) := by
  have hpos : 0 < n / 2 + k + 1 := by linarith
  have hg : ContinuousOn (wt n (k + 1)) (Icc 0 t) := continuousOn_wt (by linarith) ht1
  have hwc : ContinuousOn (wt n k) (Icc 0 t) := continuousOn_wt hk ht1
  have hellc : ContinuousOn ell (Icc 0 t) :=
    fun x hx => (continuousAt_ell (lt_of_le_of_lt hx.2 ht1)).continuousWithinAt
  have hg'c : ContinuousOn (fun s => wt n k s * (k + 1 + n * ell s)) (Icc 0 t) :=
    hwc.mul (continuousOn_const.add (continuousOn_const.mul hellc))
  have hint := hg'c.intervalIntegrable_of_Icc (μ := MeasureTheory.volume) ht0
  have hftc := intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le ht0 hg
    (fun x hx => hasDerivAt_wt n k hx.1 (by linarith [hx.2])) hint
  rw [wt_zero (by linarith), sub_zero] at hftc
  have hmono : ∫ s in (0)..t, (n / 2 + k + 1) * wt n k s
      ≤ ∫ s in (0)..t, wt n k s * (k + 1 + n * ell s) := by
    refine intervalIntegral.integral_mono_on ht0 ((hwc.intervalIntegrable_of_Icc ht0).const_mul _) hint ?_
    intro x hx
    have hw := wt_nonneg n k hx.1 (lt_of_le_of_lt hx.2 ht1)
    have hl : n / 2 ≤ n * ell x := by
      have := mul_le_mul_of_nonneg_left (half_le_ell hx.1 (lt_of_le_of_lt hx.2 ht1)) hn
      linarith
    calc (n / 2 + k + 1) * wt n k x ≤ (k + 1 + n * ell x) * wt n k x :=
          mul_le_mul_of_nonneg_right (by linarith) hw
      _ = wt n k x * (k + 1 + n * ell x) := mul_comm _ _
  rw [intervalIntegral.integral_const_mul, hftc] at hmono
  rw [le_div_iff₀ hpos]
  linarith

/-- s^(k+1) in place of s^k: false at n = k = 0, t = 1/2, where the sides are 1/8 and 1/2. -/
theorem wrong_integral_wt_eq (n k : ℝ) {t : ℝ} (ht0 : 0 ≤ t) (ht1 : t < 1) :
    ∫ s in (0)..t, Real.exp (n * psi s) * s ^ (k + 1) = ∫ s in (0)..t, wt n k s := by
  refine intervalIntegral.integral_congr_ae (Eventually.of_forall fun s hs => ?_)
  rw [uIoc_of_le ht0] at hs
  exact (wt_eq n k hs.1 (lt_of_le_of_lt hs.2 ht1)).symm

/-- n in place of n/2: false at n = 2, k = 0, t = 1/10, where the integral is 0.01111 and the changed bound 0.00782. -/
theorem wrong_laplace_exp {n k t : ℝ} (hn : 0 ≤ n) (hk : 0 ≤ n / 2 + k) (ht0 : 0 < t) (ht1 : t < 1) :
    ∫ s in (0)..t, Real.exp (n * psi s) * s ^ k ≤ Real.exp (n * psi t) * t ^ (k + 1) / (n + k + 1) := by
  rw [integral_wt_eq n k ht0.le ht1, ← wt_eq n (k + 1) ht0 ht1]
  exact laplace hn hk ht0.le ht1

/-- n in place of n/2: false at V = ℝ, f = e^{nψ}, γ = 1, n = 2, t = 1/10, where the integral is 0.01111 and the changed
bound 0.00782. -/
theorem wrong_v_bound {f : ℝ → V} {n γ t : ℝ} (hn : 0 ≤ n) (hγ : 0 ≤ γ) (ht0 : 0 < t) (ht1 : t < 1)
    (hf : ∀ s ∈ Ioc 0 t, ‖f s‖ ≤ γ * Real.exp (n * psi s)) :
    ‖∫ s in (0)..t, f s‖ ≤ γ * Real.exp (n * psi t) * t / (n + 1) := by
  have hwc : ContinuousOn (wt n 0) (Icc 0 t) := continuousOn_wt (by linarith) ht1
  have h1 : ‖∫ s in (0)..t, f s‖ ≤ ∫ s in (0)..t, γ * wt n 0 s := by
    refine intervalIntegral.norm_integral_le_of_norm_le ht0.le (Eventually.of_forall fun s hs => ?_)
      ((hwc.intervalIntegrable_of_Icc ht0.le).const_mul γ)
    rw [← exp_npsi n hs.1 (lt_of_le_of_lt hs.2 ht1)]
    exact hf s hs
  have h2 := laplace (k := 0) hn (by linarith) ht0.le ht1
  rw [zero_add, add_zero, wt_eq n 1 ht0 ht1, Real.rpow_one] at h2
  rw [intervalIntegral.integral_const_mul] at h1
  calc ‖∫ s in (0)..t, f s‖ ≤ γ * ∫ s in (0)..t, wt n 0 s := h1
    _ ≤ γ * (Real.exp (n * psi t) * t / (n / 2 + 1)) := mul_le_mul_of_nonneg_left h2 hγ
    _ = γ * Real.exp (n * psi t) * t / (n / 2 + 1) := by ring

/-- ‖r(0)‖ ≤ 1 in place of r(0) = 0: false at V = ℝ, r = 1, A = 0, K = T = 1, t = 0 (`control_unpinned`). -/
theorem wrong_gronwall_history {r r' : ℝ → V} {A K T : ℝ} (hA : 0 ≤ A) (hK : 0 ≤ K)
    (hr : ContinuousOn r (Icc 0 T)) (hr0 : ‖r 0‖ ≤ 1) (hd : ∀ τ ∈ Ioo 0 T, HasDerivAt r (r' τ) τ)
    (hb : ∀ τ ∈ Ioo 0 T, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) → ‖r' τ‖ ≤ K * (A + M)) :
    ∀ t ∈ Icc 0 T, ‖r t‖ ≤ A * (Real.exp (K * t) - 1) := by
  have key : ∀ ε > 0, ∀ t ∈ Icc 0 T, ‖r t‖ < (A + ε) * Real.exp (K * t) - A := by
    intro ε hε
    set φ : ℝ → ℝ := fun t => (A + ε) * Real.exp (K * t) - A with hφ
    have hφmono : Monotone φ := fun a b hab => by
      have := Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left hab hK)
      exact sub_le_sub_right (mul_le_mul_of_nonneg_left this (by linarith)) A
    have hφ0 : φ 0 = ε := by simp [hφ]
    have hφd : ∀ x, HasDerivAt φ ((A + ε) * (K * Real.exp (K * x))) x := fun x =>
      ((((hasDerivAt_id x).const_mul K).exp.const_mul (A + ε)).sub_const A).congr_deriv
        (by simp only [id, mul_one]; ring)
    have hφc : Continuous φ := continuous_iff_continuousAt.2 fun x => (hφd x).continuousAt
    by_contra hcon
    push Not at hcon
    obtain ⟨t1, ht1, hle⟩ := hcon
    set F := Icc 0 T ∩ (fun t => ‖r t‖ - φ t) ⁻¹' Ici 0 with hF
    have hFc : IsClosed F :=
      (hr.norm.sub hφc.continuousOn).preimage_isClosed_of_isClosed isClosed_Icc isClosed_Ici
    have hFne : F.Nonempty := ⟨t1, ht1, by simp only [mem_preimage, mem_Ici]; linarith⟩
    have hFb : BddBelow F := ⟨0, fun x hx => hx.1.1⟩
    have hts : sInf F ∈ F := hFc.csInf_mem hFne hFb
    have hbelow : ∀ s ∈ Icc 0 T, s < sInf F → ‖r s‖ < φ s := by
      intro s hs hlt
      by_contra h
      push Not at h
      exact absurd (csInf_le hFb ⟨hs, by simp only [mem_preimage, mem_Ici]; linarith⟩) (not_le.2 hlt)
    have hT0 : 0 ≤ T := hts.1.1.trans hts.1.2
    have hts0 : 0 < sInf F := by
      rcases hts.1.1.lt_or_eq with h | h
      · exact h
      · exfalso
        have h3 := hts.2
        rw [← h] at h3
        simp only [mem_preimage, mem_Ici, hr0, norm_zero, hφ0] at h3
        linarith
    obtain ⟨δ, hδ, hδr⟩ := Metric.continuousWithinAt_iff.1 (hr 0 ⟨le_refl 0, hT0⟩) ε hε
    set d := min (δ / 2) (sInf F / 2) with hd_def
    have hd0 : 0 < d := lt_min (by linarith) (by linarith)
    have hdts : d < sInf F := lt_of_le_of_lt (min_le_right _ _) (by linarith)
    have hdδ : d < δ := lt_of_le_of_lt (min_le_left _ _) (by linarith)
    have hdT : d ∈ Icc 0 T := ⟨hd0.le, hdts.le.trans hts.1.2⟩
    have hrd : ‖r d‖ < ε := by
      have := hδr hdT (by rw [Real.dist_eq, sub_zero, abs_of_pos hd0]; exact hdδ)
      rwa [hr0, dist_zero_right] at this
    have hmv := image_norm_le_of_norm_deriv_right_le_deriv_boundary' (f := fun x => r x - r d) (f' := r')
      (a := d) (b := sInf F) ((hr.mono (Icc_subset_Icc hd0.le hts.1.2)).sub continuousOn_const)
      (fun x hx => ((hd x ⟨lt_of_lt_of_le hd0 hx.1, lt_of_lt_of_le hx.2 hts.1.2⟩).sub_const
        (r d)).hasDerivWithinAt)
      (B := fun x => φ x - φ d) (B' := fun x => (A + ε) * (K * Real.exp (K * x)))
      (by simp) ((hφc.sub continuous_const).continuousOn)
      (fun x _ => ((hφd x).sub_const (φ d)).hasDerivWithinAt)
      (fun x hx => by
        have hx0 : 0 < x := lt_of_lt_of_le hd0 hx.1
        have hxT : x < T := lt_of_lt_of_le hx.2 hts.1.2
        have := hb x ⟨hx0, hxT⟩ (φ x) (fun s hs => (hbelow s ⟨hs.1.le, hs.2.trans hxT.le⟩
          (lt_of_le_of_lt hs.2 hx.2)).le.trans (hφmono hs.2))
        calc ‖r' x‖ ≤ K * (A + φ x) := this
          _ = (A + ε) * (K * Real.exp (K * x)) := by simp only [hφ]; ring)
      (right_mem_Icc.2 hdts.le)
    have h1 : ‖r (sInf F)‖ ≤ ‖r d‖ + (φ (sInf F) - φ d) := by
      calc ‖r (sInf F)‖ = ‖(r (sInf F) - r d) + r d‖ := by rw [sub_add_cancel]
        _ ≤ ‖r (sInf F) - r d‖ + ‖r d‖ := norm_add_le _ _
        _ ≤ ‖r d‖ + (φ (sInf F) - φ d) := by linarith [hmv]
    have h2 : ε ≤ φ d := hφ0 ▸ hφmono hd0.le
    have h3 := hts.2
    simp only [mem_preimage, mem_Ici] at h3
    linarith
  intro t ht
  apply le_of_forall_pos_lt_add
  intro η hη
  have hE : 0 < Real.exp (K * t) := Real.exp_pos _
  have := key (η / Real.exp (K * t)) (div_pos hη hE) t ht
  calc ‖r t‖ < (A + η / Real.exp (K * t)) * Real.exp (K * t) - A := this
    _ = A * (Real.exp (K * t) - 1) + η := by field_simp; ring

/-- T^(k+3) in place of T^(k+2): false at V = ℝ, n = k = 0, k₀ = A = 1, T = 1/4, r = e^{t²/2} − 1, t = T, where r =
e^{1/32} − 1 and the changed bound is e^{1/64} − 1. -/
theorem wrong_remainder_bound {r r' : ℝ → V} {A k₀ n k T : ℝ} (hA : 0 ≤ A) (hk₀ : 0 ≤ k₀) (hn : 0 ≤ n)
    (hk : 0 ≤ n / 2 + k) (hk1 : 0 ≤ k + 1) (hT0 : 0 < T) (hT1 : T < 1)
    (hr : ContinuousOn r (Icc 0 T)) (hr0 : r 0 = 0) (hd : ∀ τ ∈ Ioo 0 T, HasDerivAt r (r' τ) τ)
    (hb : ∀ τ ∈ Ioo 0 T, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) →
      ‖r' τ‖ ≤ k₀ * (Real.exp (n * psi τ))⁻¹ * (∫ s in (0)..τ, Real.exp (n * psi s) * s ^ k) * (A + M)) :
    ∀ t ∈ Icc 0 T, ‖r t‖ ≤ A * (Real.exp (k₀ * T ^ (k + 3) / (n / 2 + k + 1)) - 1) := by
  have hpos : 0 < n / 2 + k + 1 := by linarith
  set K := k₀ * T ^ (k + 1) / (n / 2 + k + 1) with hK_def
  have hK : 0 ≤ K := by positivity
  have hb' : ∀ τ ∈ Ioo 0 T, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) → ‖r' τ‖ ≤ K * (A + M) := by
    intro τ hτ M hM
    have hM0 : 0 ≤ A + M := by linarith [(norm_nonneg _).trans (hM τ ⟨hτ.1, le_refl τ⟩)]
    have hl := laplace_exp hn hk hτ.1 (hτ.2.trans hT1)
    have he : 0 < Real.exp (n * psi τ) := Real.exp_pos _
    have hτT : τ ^ (k + 1) ≤ T ^ (k + 1) := Real.rpow_le_rpow hτ.1.le hτ.2.le hk1
    have hc : k₀ * (Real.exp (n * psi τ))⁻¹ * (∫ s in (0)..τ, Real.exp (n * psi s) * s ^ k) ≤ K := by
      calc k₀ * (Real.exp (n * psi τ))⁻¹ * (∫ s in (0)..τ, Real.exp (n * psi s) * s ^ k)
          ≤ k₀ * (Real.exp (n * psi τ))⁻¹ * (Real.exp (n * psi τ) * τ ^ (k + 1) / (n / 2 + k + 1)) :=
            mul_le_mul_of_nonneg_left hl (by positivity)
        _ = k₀ * τ ^ (k + 1) / (n / 2 + k + 1) := by field_simp
        _ ≤ K := by rw [hK_def]; gcongr
    exact (hb τ hτ M hM).trans (mul_le_mul_of_nonneg_right hc hM0)
  intro t ht
  refine (gronwall_history hA hK hr hr0 hd hb' t ht).trans (mul_le_mul_of_nonneg_left ?_ hA)
  have : K * t ≤ k₀ * T ^ (k + 2) / (n / 2 + k + 1) := by
    calc K * t ≤ K * T := mul_le_mul_of_nonneg_left ht.2 hK
      _ = k₀ * T ^ (k + 2) / (n / 2 + k + 1) := by
        have hT2 : T ^ (k + 2) = T ^ (k + 1) * T := by
          rw [← Real.rpow_add_one hT0.ne']; congr 1; ring
        rw [hK_def, hT2]
        ring
  linarith [Real.exp_le_exp.2 this]

/-- x in place of x eˣ: false at x = 1, where e − 1 > 1. -/
theorem wrong_exp_sub_one_le_mul_exp {x : ℝ} : Real.exp x - 1 ≤ x := by
  have h := Real.add_one_le_exp (-x)
  have he : Real.exp (-x) * Real.exp x = 1 := by rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
  nlinarith [Real.exp_pos x]

/-- 0 ≤ n in place of 1 ≤ n: false at V = ℝ, n = k = 0, k₀ = A = 1, T = 1/2, r = e^{t²/2} − 1, t = 1/2, where Lean's
CA/0 is 0 and r > 0. -/
theorem wrong_lemmaB6P_remainder {r r' : ℝ → V} {A k₀ n k T : ℝ} (hA : 0 ≤ A) (hk₀ : 0 ≤ k₀) (hn : 0 ≤ n)
    (hk : 0 ≤ n / 2 + k) (hk1 : 0 ≤ k + 1) (hT0 : 0 < T) (hT1 : T < 1)
    (hr : ContinuousOn r (Icc 0 T)) (hr0 : r 0 = 0) (hd : ∀ τ ∈ Ioo 0 T, HasDerivAt r (r' τ) τ)
    (hb : ∀ τ ∈ Ioo 0 T, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) →
      ‖r' τ‖ ≤ k₀ * (Real.exp (n * psi τ))⁻¹ * (∫ s in (0)..τ, Real.exp (n * psi s) * s ^ k) * (A + M)) :
    ∀ t ∈ Icc 0 T,
      ‖r t‖ ≤ 2 * k₀ * T ^ (k + 2) * Real.exp (2 * k₀ * T ^ (k + 2)) * A / n := by
  intro t ht
  have hpos : 0 < n / 2 + k + 1 := by linarith
  have h := remainder_bound hA hk₀ (by linarith) hk hk1 hT0 hT1 hr hr0 hd hb t ht
  set z := 2 * k₀ * T ^ (k + 2) with hz
  have hz0 : 0 ≤ z := by positivity
  set x := k₀ * T ^ (k + 2) / (n / 2 + k + 1) with hx
  have hx0 : 0 ≤ x := by positivity
  have hxz : x ≤ z / n := by
    rw [hx, hz, div_le_div_iff₀ hpos (by linarith)]
    nlinarith [mul_nonneg hk₀ (Real.rpow_nonneg hT0.le (k + 2))]
  have hzn : z / n ≤ z := div_le_self hz0 hn
  have hex : Real.exp x ≤ Real.exp z := Real.exp_le_exp.2 (hxz.trans hzn)
  calc ‖r t‖ ≤ A * (Real.exp x - 1) := h
    _ ≤ A * (x * Real.exp x) := mul_le_mul_of_nonneg_left exp_sub_one_le_mul_exp hA
    _ ≤ A * (z / n * Real.exp z) := by
        gcongr
    _ = z * Real.exp z * A / n := by ring

/-- 2 − KT in place of 1 − KT: false at V = ℝ, K = A = 1, T = 1/2, r = 1 − 2t, t = 1/10, where r = 4/5 and the changed
bound is 1/3. -/
theorem wrong_sup_bound_end {r r' : ℝ → V} {A K T m₀ : ℝ} (hA : 0 ≤ A) (hK : 0 ≤ K) (hT : 0 < T) (hKT : K * T < 1)
    (hr : ContinuousOn r (Ioc 0 T)) (hrT : r T = 0) (hm₀ : ∀ s ∈ Ioc 0 T, ‖r s‖ ≤ m₀)
    (hd : ∀ τ ∈ Ioo 0 T, HasDerivAt r (r' τ) τ)
    (hb : ∀ τ ∈ Ioo 0 T, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) → ‖r' τ‖ ≤ K * (A + M)) :
    ∀ t ∈ Ioc 0 T, ‖r t‖ ≤ K * T * A / (2 - K * T) := by
  set S := (fun s => ‖r s‖) '' Ioc 0 T with hS
  have hSne : S.Nonempty := ⟨_, mem_image_of_mem _ (right_mem_Ioc.2 hT)⟩
  have hSb : BddAbove S := ⟨m₀, by rintro _ ⟨s, hs, rfl⟩; exact hm₀ s hs⟩
  have hle : ∀ s ∈ Ioc 0 T, ‖r s‖ ≤ sSup S := fun s hs => le_csSup hSb (mem_image_of_mem _ hs)
  have hm0 : 0 ≤ sSup S := (norm_nonneg _).trans (hle T (right_mem_Ioc.2 hT))
  have each : ∀ t ∈ Ioc 0 T, ‖r t‖ ≤ K * T * (A + sSup S) := by
    intro t ht
    have hmv := norm_image_sub_le_of_norm_deriv_right_le_segment (f := r) (f' := r') (a := t) (b := T)
      (C := K * (A + sSup S)) (hr.mono fun x hx => ⟨lt_of_lt_of_le ht.1 hx.1, hx.2⟩)
      (fun x hx => (hd x ⟨lt_of_lt_of_le ht.1 hx.1, hx.2⟩).hasDerivWithinAt)
      (fun x hx => hb x ⟨lt_of_lt_of_le ht.1 hx.1, hx.2⟩ (sSup S)
        (fun s hs => hle s ⟨hs.1, hs.2.trans hx.2.le⟩)) T (right_mem_Icc.2 ht.2)
    rw [hrT, zero_sub, norm_neg] at hmv
    have hc : 0 ≤ K * (A + sSup S) := mul_nonneg hK (by linarith)
    nlinarith [ht.1]
  have hmle : sSup S ≤ K * T * (A + sSup S) := csSup_le hSne (by rintro _ ⟨s, hs, rfl⟩; exact each s hs)
  intro t ht
  rw [le_div_iff₀ (by linarith)]
  have h1 := mul_le_mul_of_nonneg_right (hle t ht) (by linarith : (0 : ℝ) ≤ 1 - K * T)
  nlinarith

end

end DSS.LemmaB6P
