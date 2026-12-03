import Mathlib

/-!
# Lemma B6′ of proof/C_selection.md §12, the Volterra bound (#1135, FORMAL.md row 15)

Work on t ∈ (0, t₀] with t₀ < 1. The fast components obey t a′ = (nℓ(t)I + 𝓣₀ + t𝓣₁(t))a + tQ(t)v and the slow
ones v′ = R(t)a + S(t)v, with ℓ(t) = tΦ′(1 − t) and Φ = ln x − ½ ln(1 − x²). The lemma writes a = e^{nψ}U(c + r),
ψ′ = ℓ/t, tU′ = (𝓣₀ + t𝓣₁)U, and bounds v and r. Here n is real and n ≥ 0; the paper's n is a positive integer.

1. The phase.
- `hasDerivAt_PhiR`, `ell_eq_PhiR`: ℓ(t) = tΦ′(1 − t) = 1/((1 − t)(2 − t)).
- `psi_eq`: ψ(t) = ½ ln t − ln(1 − t) + ½ ln(2 − t) = −Φ(1 − t). `hasDerivAt_psi`: ψ′ = ℓ/t.
- `ell_zero`, `half_le_ell`, `ell_monotoneOn`, `ell_pos`: ℓ(0) = ½, and ℓ ≥ ½ rises on [0, 1).
- `psi_strictMonoOn`: ψ is increasing on (0, 1), step 1 of the proof.
- `wt n k s = s^(n/2 + k)(2 − s)^(n/2)/(1 − s)^n`. `exp_npsi`, `wt_eq`: e^{nψ(s)}s^k = wt n k s on (0, 1), so
  e^{nψ} = (t(2 − t))^(n/2)/(1 − t)^n. `tendsto_exp_npsi`: e^{nψ} → 0 as t → 0⁺ for n > 0.
- `hasDerivAt_wt`: (s^(k+1)e^{nψ})′ = e^{nψ}s^k(nℓ + k + 1).

2. The transport cancels (step 3). `transport_cancel`: if E′ = (nℓ/t)E, tU′ = 𝓣U and a = E U w, then
t a′ = (nℓ + 𝓣)a + t q holds exactly when U w′ = E⁻¹q. With w = c + r and q = Qv this is r′ = e^{−nψ}U⁻¹Qv.

3. The Laplace bound (step 2). `laplace`: ∫₀ᵗ e^{nψ(s)}s^k ds ≤ e^{nψ(t)}t^(k+1)/(n/2 + k + 1) for
n/2 + k ≥ 0, from the derivative of s^(k+1)e^{nψ} and ℓ ≥ ½ (`laplace_exp`). `v_bound`: an integrand bounded by
γe^{nψ(s)} has an integral bounded by γe^{nψ(t)}t/(n/2 + 1), so v = e^{nψ}O(t/n).

4. Gronwall (step 4), with r fixed at t = 0.
- `gronwall_history`: if r(0) = 0 and, for every τ, ‖r′(τ)‖ ≤ K(A + M) whenever ‖r‖ ≤ M on (0, τ], then
  ‖r(t)‖ ≤ A(e^{Kt} − 1). The bound on r′ may use r over all of (0, τ], as the one that steps 2–3 give does,
  since v(τ) is an integral over (0, τ].
- `remainder_bound`: if ‖r′(τ)‖ ≤ k₀e^{−nψ(τ)}∫₀^τ e^{nψ(s)}s^k ds (A + M) under the same condition, with k + 1 ≥ 0,
  then ‖r(t)‖ ≤ A(e^{k₀t₀^(k+2)/(n/2 + k + 1)} − 1). With k = −ρ this is step 4's bound.
- `lemmaB6P_remainder`: hence ‖r(t)‖ ≤ C A/n for n ≥ 1, with C = 2k₀t₀^(k+2)e^{2k₀t₀^(k+2)}.
- `sup_bound_end`: the other repair, which keeps r(t₀) = 0. For a bounded r with Kt₀ < 1, the same bound on r′ gives
  ‖r‖ ≤ Kt₀A/(1 − Kt₀). With K = k₀t₀^(k+1)/(n/2 + k + 1) this needs n large.

`DSS.LemmaB6PSolve` (`lemmaB6P_full`) proves the rest of the lemma for 𝓣₀ diagonalizable, with the real parts of
its eigenvalues in [a, a + ρ], a ≥ 0 and ρ < 1: the solution exists, U = t^{𝓣₀}(I + O(t^(1−ρ))), and ‖r‖ ≤ C‖c‖/n,
‖v‖ ≤ Ce^{nψ}t‖c‖/n with one C for every n ≥ 1. The form U = t^{𝓣₀}(I + O(t)) is false for 0 < ρ < 1
(`control_frobenius_order` there).

Not proved here:
- the block splitting into fast and slow components;
- the consequence for B6 (the Frobenius branch, non-resonance, the block-diagonalization).

Controls, false statements proved false: `control_psi_sign` (ψ ≠ +Φ(1 − t) at t = ½), `control_ell_one` (ℓ(0) < 1,
so the Laplace denominator is n/2 + k + 1, not n + k + 1), `control_unpinned` (without r(0) = 0 the Gronwall bound
fails), and `control_backward`: with r fixed at t₀ = ½ instead, as step 4 has it, a bound on r′ that uses r over
(0, τ] (ρ = 0 and C₂/n = 7: ‖r′(τ)‖ ≤ 7τ(1 + M)) admits r = 7 − 28t², which breaks step 4's bound
‖r‖ ≤ e^{C₂t₀²/n} − 1 at t = 1/10.
-/

open Real Filter Topology Set

noncomputable section

namespace DSS.LemmaB6P

/-! ## 1. The phase -/

/-- ℓ(t) = tΦ′(1 − t). -/
def ell (t : ℝ) : ℝ := 1 / ((1 - t) * (2 - t))

/-- Φ = ln x − ½ ln(1 − x²) on (0, 1). -/
def PhiR (x : ℝ) : ℝ := Real.log x - Real.log (1 - x ^ 2) / 2

/-- ψ = ∫^t ℓ(s) ds/s. -/
def psi (t : ℝ) : ℝ := Real.log t / 2 - Real.log (1 - t) + Real.log (2 - t) / 2

theorem hasDerivAt_PhiR {x : ℝ} (h0 : 0 < x) (h1 : x < 1) :
    HasDerivAt PhiR (1 / (x * (1 - x ^ 2))) x := by
  have hq : 0 < 1 - x ^ 2 := by nlinarith
  have h := (Real.hasDerivAt_log h0.ne').sub
    (((((hasDerivAt_id x).pow 2).const_sub 1).log hq.ne').div_const 2)
  convert h using 1
  · ext y; simp [PhiR]
  · simp only [Pi.pow_apply, id]; field_simp; ring

theorem ell_eq_PhiR {t : ℝ} (h0 : 0 < t) (h1 : t < 1) :
    t * (1 / ((1 - t) * (1 - (1 - t) ^ 2))) = ell t := by
  have ha : 1 - t ≠ 0 := by linarith
  have hb : 2 - t ≠ 0 := by linarith
  rw [ell, show 1 - (1 - t) ^ 2 = t * (2 - t) by ring]
  field_simp

theorem psi_eq {t : ℝ} (h0 : 0 < t) (h1 : t < 1) : psi t = -PhiR (1 - t) := by
  rw [psi, PhiR, show 1 - (1 - t) ^ 2 = t * (2 - t) by ring,
    Real.log_mul h0.ne' (by linarith : (2 : ℝ) - t ≠ 0)]
  ring

theorem hasDerivAt_psi {t : ℝ} (h0 : 0 < t) (h1 : t < 1) : HasDerivAt psi (ell t / t) t := by
  have ha : 0 < 1 - t := by linarith
  have hb : 0 < 2 - t := by linarith
  have h := (((Real.hasDerivAt_log h0.ne').div_const 2).sub
    (((hasDerivAt_id t).const_sub 1).log ha.ne')).add
    ((((hasDerivAt_id t).const_sub 2).log hb.ne').div_const 2)
  convert h using 1
  · ext y; simp [psi]
  · simp only [id, ell]; field_simp; ring

theorem ell_zero : ell 0 = 1 / 2 := by norm_num [ell]

theorem ell_pos {t : ℝ} (h1 : t < 1) : 0 < ell t := by
  have : 0 < (1 - t) * (2 - t) := mul_pos (by linarith) (by linarith)
  rw [ell]; positivity

theorem half_le_ell {t : ℝ} (h0 : 0 ≤ t) (h1 : t < 1) : 1 / 2 ≤ ell t := by
  have hp : 0 < (1 - t) * (2 - t) := mul_pos (by linarith) (by linarith)
  rw [ell, div_le_div_iff₀ (by norm_num) hp]
  nlinarith

theorem ell_monotoneOn : MonotoneOn ell (Ico 0 1) := by
  intro a ha b hb hab
  have hpa : 0 < (1 - a) * (2 - a) := mul_pos (by linarith [ha.2]) (by linarith [ha.2])
  have hpb : 0 < (1 - b) * (2 - b) := mul_pos (by linarith [hb.2]) (by linarith [hb.2])
  rw [ell, ell, div_le_div_iff₀ hpa hpb]
  nlinarith [ha.1, hb.2]

theorem psi_strictMonoOn : StrictMonoOn psi (Ioo 0 1) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioo 0 1)
  · intro x hx
    exact (hasDerivAt_psi hx.1 hx.2).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioo] at hx
    rw [(hasDerivAt_psi hx.1 hx.2).deriv]
    exact div_pos (ell_pos hx.2) hx.1

/-- The weight s^(n/2 + k)(2 − s)^(n/2)/(1 − s)^n, which is e^{nψ(s)}s^k on (0, 1). -/
def wt (n k s : ℝ) : ℝ := s ^ (n / 2 + k) * ((2 - s) ^ (n / 2) / (1 - s) ^ n)

theorem exp_npsi (n : ℝ) {t : ℝ} (h0 : 0 < t) (h1 : t < 1) : Real.exp (n * psi t) = wt n 0 t := by
  have ha : 0 < 1 - t := by linarith
  have hb : 0 < 2 - t := by linarith
  rw [wt, add_zero, Real.rpow_def_of_pos h0, Real.rpow_def_of_pos hb, Real.rpow_def_of_pos ha, ← Real.exp_sub,
    ← Real.exp_add, psi]
  congr 1
  ring

theorem wt_eq (n k : ℝ) {s : ℝ} (h0 : 0 < s) (h1 : s < 1) : wt n k s = Real.exp (n * psi s) * s ^ k := by
  rw [exp_npsi n h0 h1, wt, wt, add_zero, Real.rpow_add h0]
  ring

theorem wt_add (n k j : ℝ) {s : ℝ} (h0 : 0 < s) : wt n (k + j) s = s ^ j * wt n k s := by
  rw [wt, wt, ← add_assoc, Real.rpow_add h0]
  ring

theorem wt_zero {n k : ℝ} (h : 0 < n / 2 + k) : wt n k 0 = 0 := by
  rw [wt, Real.zero_rpow h.ne', zero_mul]

theorem wt_nonneg (n k : ℝ) {s : ℝ} (h0 : 0 ≤ s) (h1 : s < 1) : 0 ≤ wt n k s := by
  have ha : 0 ≤ 1 - s := by linarith
  have hb : 0 ≤ 2 - s := by linarith
  rw [wt]; positivity

theorem continuousAt_wt {n k s : ℝ} (h : 0 ≤ n / 2 + k) (h1 : s < 1) : ContinuousAt (wt n k) s := by
  have ha : 1 - s ≠ 0 := by linarith
  have hb : 2 - s ≠ 0 := by linarith
  have h2 : ContinuousAt (fun x : ℝ => (2 - x) ^ (n / 2)) s :=
    (continuousAt_const.sub continuousAt_id).rpow_const (Or.inl hb)
  have h3 : ContinuousAt (fun x : ℝ => (1 - x) ^ n) s :=
    (continuousAt_const.sub continuousAt_id).rpow_const (Or.inl ha)
  have h4 : (1 - s) ^ n ≠ 0 := (Real.rpow_pos_of_pos (by linarith) n).ne'
  exact (continuousAt_id.rpow_const (Or.inr h)).mul (h2.div h3 h4)

theorem continuousOn_wt {n k t : ℝ} (h : 0 ≤ n / 2 + k) (h1 : t < 1) : ContinuousOn (wt n k) (Icc 0 t) :=
  fun _ hx => (continuousAt_wt h (lt_of_le_of_lt hx.2 h1)).continuousWithinAt

theorem tendsto_exp_npsi {n : ℝ} (hn : 0 < n) :
    Tendsto (fun t => Real.exp (n * psi t)) (𝓝[>] 0) (𝓝 0) := by
  have hc : Tendsto (wt n 0) (𝓝 0) (𝓝 0) := by
    have := (continuousAt_wt (n := n) (k := 0) (by linarith) (by norm_num : (0 : ℝ) < 1)).tendsto
    rwa [wt_zero (by linarith)] at this
  refine (tendsto_nhdsWithin_of_tendsto_nhds hc).congr' ?_
  filter_upwards [Ioo_mem_nhdsGT (by norm_num : (0 : ℝ) < 1)] with x hx
  exact (exp_npsi n hx.1 hx.2).symm

theorem hasDerivAt_exp_npsi (n : ℝ) {t : ℝ} (h0 : 0 < t) (h1 : t < 1) :
    HasDerivAt (fun s => Real.exp (n * psi s)) (n * ell t / t * Real.exp (n * psi t)) t := by
  convert ((hasDerivAt_psi h0 h1).const_mul n).exp using 1
  ring

theorem hasDerivAt_wt (n k : ℝ) {s : ℝ} (h0 : 0 < s) (h1 : s < 1) :
    HasDerivAt (wt n (k + 1)) (wt n k s * (k + 1 + n * ell s)) s := by
  have hd := (hasDerivAt_exp_npsi n h0 h1).mul (Real.hasDerivAt_rpow_const (p := k + 1) (Or.inl h0.ne'))
  have he : wt n (k + 1) =ᶠ[𝓝 s] fun x => Real.exp (n * psi x) * x ^ (k + 1) := by
    filter_upwards [Ioo_mem_nhds h0 h1] with x hx
    exact wt_eq n (k + 1) hx.1 hx.2
  refine (hd.congr_of_eventuallyEq he).congr_deriv ?_
  rw [wt_eq n k h0 h1, add_sub_cancel_right, Real.rpow_add_one h0.ne']
  field_simp
  ring

theorem continuousAt_ell {t : ℝ} (h1 : t < 1) : ContinuousAt ell t := by
  have hp : (1 - t) * (2 - t) ≠ 0 := (mul_pos (by linarith) (by linarith)).ne'
  exact continuousAt_const.div ((continuousAt_const.sub continuousAt_id).mul
    (continuousAt_const.sub continuousAt_id)) hp

/-! ## 2. The transport cancels -/

section transport

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- The derivative of a = E U w, by the product rule. -/
theorem hasDerivAt_ansatz {E : ℝ → ℝ} {U : ℝ → V →L[ℝ] V} {w : ℝ → V} {t E' : ℝ} {U' : V →L[ℝ] V} {w' : V}
    (hE : HasDerivAt E E' t) (hU : HasDerivAt U U' t) (hw : HasDerivAt w w' t) :
    HasDerivAt (fun s => E s • U s (w s)) (E' • U t (w t) + E t • (U' (w t) + U t w')) t :=
  (hE.smul (hU.clm_apply hw)).congr_deriv (add_comm _ _)

/-- Step 3: if E′ = (nℓ/t)E and tU′ = 𝓣U, then a = E U w solves t a′ = (nℓ + 𝓣)a + t q exactly when
U w′ = E⁻¹q. -/
theorem transport_cancel {E : ℝ → ℝ} {U : ℝ → V →L[ℝ] V} {w : ℝ → V} {T U' : V →L[ℝ] V} {n t : ℝ}
    {w' a' q : V} (ht : t ≠ 0) (hE0 : E t ≠ 0) (hE : HasDerivAt E (n * ell t / t * E t) t)
    (hU : HasDerivAt U U' t) (hT : t • U' = T.comp (U t)) (hw : HasDerivAt w w' t)
    (ha : HasDerivAt (fun s => E s • U s (w s)) a' t) :
    t • a' = (n * ell t) • (E t • U t (w t)) + T (E t • U t (w t)) + t • q ↔ U t w' = (E t)⁻¹ • q := by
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

end transport

/-! ## 3. The Laplace bound -/

theorem laplace {n k t : ℝ} (hn : 0 ≤ n) (hk : 0 ≤ n / 2 + k) (ht0 : 0 ≤ t) (ht1 : t < 1) :
    ∫ s in (0)..t, wt n k s ≤ wt n (k + 1) t / (n / 2 + k + 1) := by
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

theorem integral_wt_eq (n k : ℝ) {t : ℝ} (ht0 : 0 ≤ t) (ht1 : t < 1) :
    ∫ s in (0)..t, Real.exp (n * psi s) * s ^ k = ∫ s in (0)..t, wt n k s := by
  refine intervalIntegral.integral_congr_ae (Eventually.of_forall fun s hs => ?_)
  rw [uIoc_of_le ht0] at hs
  exact (wt_eq n k hs.1 (lt_of_le_of_lt hs.2 ht1)).symm

/-- ∫₀ᵗ e^{nψ(s)}s^k ds ≤ e^{nψ(t)}t^(k+1)/(n/2 + k + 1). -/
theorem laplace_exp {n k t : ℝ} (hn : 0 ≤ n) (hk : 0 ≤ n / 2 + k) (ht0 : 0 < t) (ht1 : t < 1) :
    ∫ s in (0)..t, Real.exp (n * psi s) * s ^ k ≤ Real.exp (n * psi t) * t ^ (k + 1) / (n / 2 + k + 1) := by
  rw [integral_wt_eq n k ht0.le ht1, ← wt_eq n (k + 1) ht0 ht1]
  exact laplace hn hk ht0.le ht1

section vbound

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- Step 2's bound: an integrand bounded by γe^{nψ(s)} has ‖∫₀ᵗ‖ ≤ γe^{nψ(t)}t/(n/2 + 1). -/
theorem v_bound {f : ℝ → V} {n γ t : ℝ} (hn : 0 ≤ n) (hγ : 0 ≤ γ) (ht0 : 0 < t) (ht1 : t < 1)
    (hf : ∀ s ∈ Ioc 0 t, ‖f s‖ ≤ γ * Real.exp (n * psi s)) :
    ‖∫ s in (0)..t, f s‖ ≤ γ * Real.exp (n * psi t) * t / (n / 2 + 1) := by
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

end vbound

/-! ## 4. Gronwall, with r fixed at t = 0 -/

section gronwall

variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- If r(0) = 0 and ‖r′(τ)‖ ≤ K(A + M) whenever ‖r‖ ≤ M on (0, τ], then ‖r(t)‖ ≤ A(e^{Kt} − 1). -/
theorem gronwall_history {r r' : ℝ → V} {A K T : ℝ} (hA : 0 ≤ A) (hK : 0 ≤ K)
    (hr : ContinuousOn r (Icc 0 T)) (hr0 : r 0 = 0) (hd : ∀ τ ∈ Ioo 0 T, HasDerivAt r (r' τ) τ)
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

/-- Step 4 with the bound of steps 2–3: ‖r′(τ)‖ ≤ k₀e^{−nψ(τ)}∫₀^τ e^{nψ(s)}s^k ds (A + M) whenever ‖r‖ ≤ M on
(0, τ] gives ‖r(t)‖ ≤ A(e^{k₀t₀^(k+2)/(n/2 + k + 1)} − 1). -/
theorem remainder_bound {r r' : ℝ → V} {A k₀ n k T : ℝ} (hA : 0 ≤ A) (hk₀ : 0 ≤ k₀) (hn : 0 ≤ n)
    (hk : 0 ≤ n / 2 + k) (hk1 : 0 ≤ k + 1) (hT0 : 0 < T) (hT1 : T < 1)
    (hr : ContinuousOn r (Icc 0 T)) (hr0 : r 0 = 0) (hd : ∀ τ ∈ Ioo 0 T, HasDerivAt r (r' τ) τ)
    (hb : ∀ τ ∈ Ioo 0 T, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) →
      ‖r' τ‖ ≤ k₀ * (Real.exp (n * psi τ))⁻¹ * (∫ s in (0)..τ, Real.exp (n * psi s) * s ^ k) * (A + M)) :
    ∀ t ∈ Icc 0 T, ‖r t‖ ≤ A * (Real.exp (k₀ * T ^ (k + 2) / (n / 2 + k + 1)) - 1) := by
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

theorem exp_sub_one_le_mul_exp {x : ℝ} : Real.exp x - 1 ≤ x * Real.exp x := by
  have h := Real.add_one_le_exp (-x)
  have he : Real.exp (-x) * Real.exp x = 1 := by rw [← Real.exp_add, neg_add_cancel, Real.exp_zero]
  nlinarith [Real.exp_pos x]

/-- B6′: sup ‖r‖ ≤ C A/n for n ≥ 1, with C = 2k₀t₀^(k+2)e^{2k₀t₀^(k+2)}, which depends only on k₀, k and t₀. -/
theorem lemmaB6P_remainder {r r' : ℝ → V} {A k₀ n k T : ℝ} (hA : 0 ≤ A) (hk₀ : 0 ≤ k₀) (hn : 1 ≤ n)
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

/-- The repair that keeps r(t₀) = 0: for a bounded r with Kt₀ < 1, the bound on r′ by K(A + sup‖r‖) gives
‖r‖ ≤ Kt₀A/(1 − Kt₀), by a bound on sup‖r‖ rather than a pointwise Gronwall. -/
theorem sup_bound_end {r r' : ℝ → V} {A K T m₀ : ℝ} (hA : 0 ≤ A) (hK : 0 ≤ K) (hT : 0 < T) (hKT : K * T < 1)
    (hr : ContinuousOn r (Ioc 0 T)) (hrT : r T = 0) (hm₀ : ∀ s ∈ Ioc 0 T, ‖r s‖ ≤ m₀)
    (hd : ∀ τ ∈ Ioo 0 T, HasDerivAt r (r' τ) τ)
    (hb : ∀ τ ∈ Ioo 0 T, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) → ‖r' τ‖ ≤ K * (A + M)) :
    ∀ t ∈ Ioc 0 T, ‖r t‖ ≤ K * T * A / (1 - K * T) := by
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

end gronwall

/-! ## 5. Controls -/

/-- ψ = −Φ(1 − t), not +Φ(1 − t): ψ(½) = (ln 3)/2 > 0. -/
theorem control_psi_sign : ¬ psi (1 / 2) = PhiR (1 - 1 / 2) := by
  intro h
  have h2 := psi_eq (t := 1 / 2) (by norm_num) (by norm_num)
  have hpos : 0 < psi (1 / 2) := by
    have a : Real.log (1 / 2) < 0 := Real.log_neg (by norm_num) (by norm_num)
    have b : 0 < Real.log (2 - 1 / 2) := Real.log_pos (by norm_num)
    unfold psi
    rw [show (1 : ℝ) - 1 / 2 = 1 / 2 by norm_num]
    linarith
  linarith

/-- The Laplace rate is n/2, not n: ℓ(0) = ½. -/
theorem control_ell_one : ¬ ∀ t ∈ Ico (0 : ℝ) 1, 1 ≤ ell t := by
  intro h
  have := h 0 ⟨le_refl 0, zero_lt_one⟩
  rw [ell_zero] at this
  norm_num at this

/-- `gronwall_history` needs r(0) = 0: the constant r = 1 meets every other hypothesis. -/
theorem control_unpinned : ¬ ∀ r r' : ℝ → ℝ, ContinuousOn r (Icc 0 1) →
    (∀ τ ∈ Ioo (0 : ℝ) 1, HasDerivAt r (r' τ) τ) →
    (∀ τ ∈ Ioo (0 : ℝ) 1, ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) → ‖r' τ‖ ≤ 1 * (0 + M)) →
    ∀ t ∈ Icc (0 : ℝ) 1, ‖r t‖ ≤ 0 * (Real.exp (1 * t) - 1) := by
  intro h
  have := h (fun _ => 1) (fun _ => 0) continuousOn_const (fun τ _ => hasDerivAt_const τ 1)
    (fun τ hτ M hM => by
      have h1 := hM τ ⟨hτ.1, le_refl τ⟩
      simp only [norm_zero, norm_one, one_mul, zero_add] at h1 ⊢
      linarith) 0 ⟨le_refl 0, zero_le_one⟩
  norm_num at this

/-- Steps 3–4 as written, with ρ = 0, t₀ = ½ and C₂/n = 7: pinning r(t₀) = 0 under the bound that step 2 gives,
‖r′(τ)‖ ≤ 7τ(1 + M) whenever ‖r‖ ≤ M on (0, τ], does not give ‖r‖ ≤ e^{7t₀²} − 1; r = 7 − 28t² meets it. -/
theorem control_backward : ¬ ∀ r r' : ℝ → ℝ, r (1 / 2) = 0 →
    (∀ τ ∈ Ioo (0 : ℝ) (1 / 2), HasDerivAt r (r' τ) τ) →
    (∀ τ ∈ Ioo (0 : ℝ) (1 / 2), ∀ M, (∀ s ∈ Ioc 0 τ, ‖r s‖ ≤ M) → ‖r' τ‖ ≤ 7 * τ * (1 + M)) →
    ∀ t ∈ Ioc (0 : ℝ) (1 / 2), ‖r t‖ ≤ 1 * (Real.exp (7 * (1 / 2) ^ 2) - 1) := by
  intro h
  have hb := h (fun t => 7 - 28 * t ^ 2) (fun t => -56 * t) (by norm_num)
    (fun τ _ => (((hasDerivAt_pow 2 τ).const_mul 28).const_sub 7).congr_deriv (by norm_num; ring))
    (fun τ hτ M hM => by
      have hM7 : 7 ≤ M := by
        by_contra hlt
        push Not at hlt
        have hs0 : 0 < min τ ((7 - M) / 56) := lt_min hτ.1 (by linarith)
        have hs1 : min τ ((7 - M) / 56) ≤ τ := min_le_left _ _
        have hs2 : min τ ((7 - M) / 56) ≤ (7 - M) / 56 := min_le_right _ _
        have hsq : 28 * min τ ((7 - M) / 56) ^ 2 ≤ 14 * min τ ((7 - M) / 56) := by
          nlinarith [hτ.2]
        have h1 := hM _ ⟨hs0, hs1⟩
        simp only [Real.norm_eq_abs] at h1
        rw [abs_of_nonneg (by nlinarith)] at h1
        nlinarith
      simp only [Real.norm_eq_abs, abs_mul, abs_neg, abs_of_pos hτ.1]
      norm_num
      nlinarith [hτ.1])
    (1 / 10) ⟨by norm_num, by norm_num⟩
  norm_num at hb
  have he : Real.exp (7 / 4) < Real.exp 2 := Real.exp_lt_exp.2 (by norm_num)
  have h2 : Real.exp 2 = Real.exp 1 * Real.exp 1 := by rw [← Real.exp_add]; norm_num
  nlinarith [Real.exp_one_lt_d9, Real.exp_pos 1]

end DSS.LemmaB6P
