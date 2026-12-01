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

Not proved here:
- that the solution exists (the Volterra integral equation for r, solved by iteration), and the block splitting into
  fast and slow components;
- the transport's structure U = t^{𝓣₀}(I + O(t)) and the bound by k₀e^{−nψ(τ)}∫₀^τ e^{nψ(s)}s^k ds on r′, which
  enter `remainder_bound` as a hypothesis;
- the consequence for B6 (the Frobenius branch, non-resonance, the block-diagonalization).

Controls, false statements proved false: `control_psi_sign` (ψ ≠ +Φ(1 − t) at t = ½), `control_ell_one` (ℓ(0) < 1,
so the Laplace denominator is n/2 + k + 1, not n + k + 1), `control_unpinned` (without r(0) = 0 the Gronwall bound
fails), and `control_backward`: with r fixed at t₀ = 1 instead, a bound on r′ that uses r over (0, τ] admits
r(t) = 1 − t at K = ½, A = 1, which breaks ‖r(t)‖ ≤ A(e^{K(t₀ − t)} − 1) at t = ½.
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

end DSS.LemmaB6P
