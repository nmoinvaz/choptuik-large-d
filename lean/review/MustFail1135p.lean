import DSS

/-!
#1135: 42 mutated statements under the proof scripts of the true ones in `DSS/HeatForm.lean` (row 9 of
proof/FORMAL.md, the heat form of the inner problem, GAMMA.md §3; the controls are not copied). This file must
NOT compile. From `lean/`:

    lake env lean review/MustFail1135p.lean      -- exit 1, with 47 errors (a script can fail at several steps)

It shows that those proof scripts do not close a false goal. Each mutated statement is false at the point its
docstring names. Made by the scratch script `mkmustfail1135p.py`, which copies each true theorem and
changes only its statement.
-/

open DSS.L2Operator (ps pt)
open DSS.L2Forcing (U2 line_s line_t)
open Real Set Filter Topology

noncomputable section

namespace DSS.HeatForm

/-- 0 ≤ s in place of 0 < s: false at s = 0, where ρ = 0. -/
theorem wrong_rho_pos {s : ℝ} (hs : 0 ≤ s) : 0 < rho s := Real.sqrt_pos.2 (by positivity)

/-- s in place of 2s: false at s = 1, 2 against 1. -/
theorem wrong_rho_sq {s : ℝ} (hs : 0 ≤ s) : rho s ^ 2 = s := Real.sq_sqrt (by positivity)

/-- 2 in place of √2: false at s = 1, √2 against 2. -/
theorem wrong_rho_eq {s : ℝ} : rho s = 2 * √s := Real.sqrt_mul (by norm_num) s

/-- t ≤ 0 in place of t < 0: false at s = 1, t = 0, where ξ = ρ/0 = 0. -/
theorem wrong_xi_pos {s t : ℝ} (hs : 0 < s) (ht : t ≤ 0) : 0 < xi s t := div_pos (rho_pos hs) (neg_pos.2 ht)

/-- 2/ρ in place of 1/ρ: false at s = ½, 2 against 1. -/
theorem wrong_hasDerivAt_rho {s : ℝ} (hs : 0 < s) : HasDerivAt rho (2 / rho s) s := by
  have h := ((hasDerivAt_id' s).const_mul 2).sqrt (by positivity)
  exact h.congr_deriv (by unfold rho; ring)

/-- −ρ/t² in place of ρ/t²: false at s = ½, t = −1, −1 against 1. -/
theorem wrong_hasDerivAt_xi_t {s t : ℝ} (ht : t < 0) : HasDerivAt (fun x => xi s x) (-rho s / t ^ 2) t := by
  have h := (hasDerivAt_const t (rho s)).div (hasDerivAt_neg t) (neg_ne_zero.2 ht.ne)
  exact h.congr_deriv (by ring)

/-- 1/(ρt) in place of 1/(−ρt): false at s = ½, t = −1, −1 against 1. -/
theorem wrong_hasDerivAt_xi_s {s t : ℝ} (hs : 0 < s) : HasDerivAt (fun x => xi x t) (1 / (rho s * t)) s := by
  have h := (hasDerivAt_rho hs).div_const (-t)
  exact h.congr_deriv (by ring)

/-- ω/t in place of −ω/t: false at ω = 1, t = −1, −1 against 1. -/
theorem wrong_hasDerivAt_th (ω : ℝ) {t : ℝ} (ht : t < 0) : HasDerivAt (fun x => th ω x) (ω / t) t := by
  have h := ((hasDerivAt_neg t).log (neg_ne_zero.2 ht.ne)).const_mul (-ω)
  exact h.congr_deriv (by ring)

/-- the partials swapped: false at f = ξ, a = 1, b = 0, 0 against 1. -/
theorem wrong_fderiv_apply {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hf : DifferentiableAt ℝ (U2 f) (ξ, θ)) (a b : ℝ) :
    fderiv ℝ (U2 f) (ξ, θ) (a, b) = a * pt f ξ θ + b * ps f ξ θ := by
  have e : ((a, b) : ℝ × ℝ) = a • ((1 : ℝ), (0 : ℝ)) + b • ((0 : ℝ), (1 : ℝ)) := by ext <;> simp
  rw [show ps f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (1, 0) from (line_s hf).deriv,
    show pt f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (0, 1) from (line_t hf).deriv, e, map_add, map_smul, map_smul,
    smul_eq_mul, smul_eq_mul]

/-- +ω/t in place of −ω/t: false at f = θ, ω = 1, t = −1, −1 against 1. -/
theorem wrong_hasDerivAt_comp_t (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    HasDerivAt (fun x => f (xi s x) (th ω x))
      (rho s / t ^ 2 * ps f (xi s t) (th ω t) + ω / t * pt f (xi s t) (th ω t)) t := by
  have h := hf.hasFDerivAt.comp_hasDerivAt t ((hasDerivAt_xi_t ht).prodMk (hasDerivAt_th ω ht))
  rw [fderiv_apply hf] at h
  exact h

/-- 1/(ρt) in place of 1/(−ρt): false at f = ξ, s = ½, t = −1, −1 against 1. -/
theorem wrong_hasDerivAt_comp_s (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    HasDerivAt (fun x => f (xi x t) (th ω t)) (ps f (xi s t) (th ω t) / (rho s * t)) s := by
  have h := hf.hasFDerivAt.comp_hasDerivAt s ((hasDerivAt_xi_s hs).prodMk (hasDerivAt_const s (th ω t)))
  rw [fderiv_apply hf] at h
  exact h.congr_deriv (by ring)

/-- −L in place of L: false at f = θ, ω = 1, s = ½, t = −1, where L f = ωξ = 1. -/
theorem wrong_L_eq_rho_dt (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    rho s * deriv (fun x => f (xi s x) (th ω x)) t = -L ω f (xi s t) (th ω t) := by
  rw [(hasDerivAt_comp_t ω ht hf).deriv, L, xi]
  ring

/-- s∂_s in place of 2s∂_s: false at f = ξ, s = ½, t = −1, ½ against 1 (`control_s_scale`). -/
theorem wrong_xi_dxi_eq (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    s * deriv (fun x => f (xi x t) (th ω t)) s = xi s t * ps f (xi s t) (th ω t) := by
  rw [(hasDerivAt_comp_s ω hs hf).deriv, xi, ← rho_sq hs.le]
  have := (rho_pos hs).ne'
  field_simp [ht.ne]

/-- 1/s in place of 1/√s: false at y = θ, ω = 1, s = 4, t = −1, ¼ against ½. -/
theorem wrong_pt_Yh (ω : ℝ) {y : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0) (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) :
    pt (Yh ω y) s t = deriv (fun x => y (xi s x) (th ω x)) t / s :=
  (hasDerivAt_comp_t ω ht hy).differentiableAt.hasDerivAt.div_const (√s) |>.deriv

/-- 2s in place of √2 s: false at σ = θ, ω = 1, s = 1, t = −1, ½ against 1/√2. -/
theorem wrong_pt_Sh (ω : ℝ) {σ : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0) (hσ : DifferentiableAt ℝ (U2 σ) (xi s t, th ω t)) :
    pt (Sh ω σ) s t = deriv (fun x => σ (xi s x) (th ω x)) t / (2 * s) :=
  (hasDerivAt_comp_t ω ht hσ).differentiableAt.hasDerivAt.div_const (√2 * s) |>.deriv

/-- ∂_t in place of ∂_s: false at c = ξ, s = 2, t = −1, where ∂_t ξ = 2 and ∂_s ξ = ½. -/
theorem wrong_ps_Ch (ω : ℝ) {c : ℝ → ℝ → ℝ} {s t : ℝ} :
    pt (Ch ω c) s t = deriv (fun x => c (xi x t) (th ω t)) s := rfl

/-- 1/√s in place of 1/(2√s): false at y = 1, s = 1, t = −1, −1 against −½. -/
theorem wrong_ps_Yh (ω : ℝ) {y : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) :
    ps (Yh ω y) s t = (deriv (fun x => y (xi x t) (th ω t)) s * √s - y (xi s t) (th ω t) * (1 / √s))
      / √s ^ 2 :=
  ((hasDerivAt_comp_s ω hs hy).differentiableAt.hasDerivAt.div (Real.hasDerivAt_sqrt hs.ne')
    (Real.sqrt_pos.2 hs).ne').deriv

/-- s in place of √2 s: false at y = 0, σ = c = 1, s = 1, t = −1, where E1 = −1 and A1 = −1/√2. -/
theorem wrong_E1_eq (ω : ℝ) {y σ c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) :
    E1 ω y σ c (xi s t) (th ω t) = s * A1 (Yh ω y) (Sh ω σ) (Ch ω c) s t := by
  rw [E1, A1, pt_Yh ω ht hy, ← L_eq_rho_dt ω ht hy, rho_eq, Sh, Ch]
  have h2 := (Real.sqrt_pos.2 (by norm_num : (0 : ℝ) < 2)).ne'
  have hs' := (Real.sqrt_pos.2 hs).ne'
  have hss : √s ^ 2 = s := Real.sq_sqrt hs.le
  field_simp
  linear_combination (√2 * deriv (fun x => y (xi s x) (th ω x)) t) * hss

/-- 2s in place of 2s√s: false at y = ξ, σ = 0, c = 1, ω = 1, s = ½, t = −1, where E2 = −ξ³/2 = −½ ≠ 0. -/
theorem wrong_E2_eq (ω : ℝ) {y σ c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) (hσ : DifferentiableAt ℝ (U2 σ) (xi s t, th ω t)) :
    E2 ω y σ c (xi s t) (th ω t) = 2 * s * A2 (Yh ω y) (Sh ω σ) (Ch ω c) s t := by
  rw [E2, A2, ← L_eq_rho_dt ω ht hσ, ← xi_dxi_eq ω hs ht hy, pt_Sh ω ht hσ, ps_Yh ω hs hy, rho_eq, Yh, Ch]
  obtain ⟨u, hu, rfl⟩ : ∃ u, 0 < u ∧ s = u ^ 2 := ⟨√s, Real.sqrt_pos.2 hs, (Real.sq_sqrt hs.le).symm⟩
  rw [Real.sqrt_sq hu.le]
  have h2 : √2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h2' := (Real.sqrt_pos.2 (by norm_num : (0 : ℝ) < 2)).ne'
  have hu' := hu.ne'
  field_simp
  linear_combination (8 * u * deriv (fun x => σ (xi (u ^ 2) x) (th ω x)) t) * h2

/-- s in place of 2s: false at y = 0, c = ξ, s = ½, t = −1, where E3 = 1 (`control_s_scale`). -/
theorem wrong_E3_eq (ω : ℝ) {y c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hc : DifferentiableAt ℝ (U2 c) (xi s t, th ω t)) :
    E3 y c (xi s t) (th ω t) = s * A3 (Yh ω y) (Ch ω c) s t := by
  rw [E3, A3, ← xi_dxi_eq ω hs ht hc, ps_Ch, Yh, Ch, div_pow, Real.sq_sqrt hs.le]
  field_simp
  ring

/-- A3 = 1 in place of A3 = 0: false at y = σ = c = 0, where every residual is 0. -/
theorem wrong_inner_iff_heat_at (ω : ℝ) {y σ c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) (hσ : DifferentiableAt ℝ (U2 σ) (xi s t, th ω t))
    (hc : DifferentiableAt ℝ (U2 c) (xi s t, th ω t)) :
    (E1 ω y σ c (xi s t) (th ω t) = 0 ∧ E2 ω y σ c (xi s t) (th ω t) = 0 ∧ E3 y c (xi s t) (th ω t) = 0) ↔
      (A1 (Yh ω y) (Sh ω σ) (Ch ω c) s t = 0 ∧ A2 (Yh ω y) (Sh ω σ) (Ch ω c) s t = 0 ∧
        A3 (Yh ω y) (Ch ω c) s t = 1) := by
  rw [E1_eq ω hs ht hy, E2_eq ω hs ht hy hσ, E3_eq ω hs ht hc]
  simp [hs.ne', (Real.sqrt_pos.2 hs).ne']

/-- −1 in place of 0: false at θ = 0, where t = −1. -/
theorem wrong_tq_neg (ω θ : ℝ) : tq ω θ < -1 := neg_lt_zero.2 (Real.exp_pos _)

/-- 0 ≤ ξ in place of 0 < ξ: false at ξ = 0, where s = 0. -/
theorem wrong_sq_pos (ω : ℝ) {ξ : ℝ} (θ : ℝ) (hξ : 0 ≤ ξ) : 0 < sq ω ξ θ := by unfold sq; positivity

/-- ω ≠ 1 in place of ω ≠ 0: false at ω = 0, θ = 1, where θ(t) = 0 (`control_omega_zero`). -/
theorem wrong_th_tq {ω : ℝ} (hω : ω ≠ 1) (θ : ℝ) : th ω (tq ω θ) = θ := by
  rw [th, tq, neg_neg, Real.log_exp]
  field_simp

/-- ξ ≠ 0 in place of 0 < ξ: false at ξ = −1, where ξ(s, t) = |ξ| = 1. -/
theorem wrong_xi_sq (ω : ℝ) {ξ : ℝ} (θ : ℝ) (hξ : ξ ≠ 0) : xi (sq ω ξ θ) (tq ω θ) = ξ := by
  rw [xi, rho, sq, tq, neg_neg, show 2 * ((ξ * Real.exp (-θ / ω)) ^ 2 / 2) = (ξ * Real.exp (-θ / ω)) ^ 2 by ring,
    Real.sqrt_sq (by positivity)]
  field_simp

/-- t ≠ 0 in place of t < 0: false at ω = 1, t = 1, where θ = 0 and t(θ) = −1. -/
theorem wrong_tq_th {ω t : ℝ} (hω : ω ≠ 0) (ht : t ≠ 0) : tq ω (th ω t) = t := by
  rw [tq, th, show -(-ω * Real.log (-t)) / ω = Real.log (-t) by field_simp, Real.exp_log (neg_pos.2 ht), neg_neg]

/-- 2s in place of s: false at ω = 1, s = 1, t = −1. -/
theorem wrong_sq_xi {ω s t : ℝ} (hω : ω ≠ 0) (hs : 0 < s) (ht : t < 0) : sq ω (xi s t) (th ω t) = 2 * s := by
  rw [sq, th, show -(-ω * Real.log (-t)) / ω = Real.log (-t) by field_simp, Real.exp_log (neg_pos.2 ht), xi,
    div_mul_cancel₀ _ (neg_ne_zero.2 ht.ne), rho_sq hs.le]
  ring

/-- ω ≠ 1 in place of ω ≠ 0: false at ω = 0, y = σ = 0, c = θξ (`control_omega_zero`). -/
theorem wrong_inner_iff_heat {ω : ℝ} (hω : ω ≠ 1) {y σ c : ℝ → ℝ → ℝ} (hy : DiffInn y) (hσ : DiffInn σ)
    (hc : DiffInn c) : Inner ω y σ c ↔ Heat (Yh ω y) (Sh ω σ) (Ch ω c) := by
  constructor
  · intro h s t hs ht
    have hξ := xi_pos hs ht
    exact (inner_iff_heat_at ω hs ht (hy _ _ hξ) (hσ _ _ hξ) (hc _ _ hξ)).1 (h _ _ hξ)
  · intro h ξ θ hξ
    have e : (xi (sq ω ξ θ) (tq ω θ), th ω (tq ω θ)) = (ξ, θ) := by rw [xi_sq ω θ hξ, th_tq hω]
    have := (inner_iff_heat_at ω (sq_pos ω θ hξ) (tq_neg ω θ) (e ▸ hy _ _ hξ) (e ▸ hσ _ _ hξ)
      (e ▸ hc _ _ hξ)).2 (h _ _ (sq_pos ω θ hξ) (tq_neg ω θ))
    rwa [xi_sq ω θ hξ, th_tq hω] at this

/-- s ≠ 0 in place of 0 < s: false at Y = 1, ω = 1, s = −1, t = −1, where Y/√s = Y/0 = 0. -/
theorem wrong_Yh_toY {ω : ℝ} (hω : ω ≠ 0) (Y : ℝ → ℝ → ℝ) {s t : ℝ} (hs : s ≠ 0) (ht : t < 0) :
    Yh ω (toY ω Y) s t = Y s t := by
  rw [Yh, toY, sq_xi hω hs ht, tq_th hω ht]
  have := (Real.sqrt_pos.2 hs).ne'
  field_simp

/-- ω ≠ 1 in place of ω ≠ 0: false at ω = 0, S = t, s = 1, t = −2, where the composition gives −1/t² = −¼. -/
theorem wrong_Sh_toS {ω : ℝ} (hω : ω ≠ 1) (S : ℝ → ℝ → ℝ) {s t : ℝ} (hs : 0 < s) (ht : t < 0) :
    Sh ω (toS ω S) s t = S s t := by
  rw [Sh, toS, sq_xi hω hs ht, tq_th hω ht]
  have := hs.ne'
  field_simp

/-- t ≠ 0 in place of t < 0: false at C = t, ω = 1, s = 1, t = 1, where the composition gives C(s, −1) = −1. -/
theorem wrong_Ch_toC {ω : ℝ} (hω : ω ≠ 0) (C : ℝ → ℝ → ℝ) {s t : ℝ} (hs : 0 < s) (ht : t ≠ 0) :
    Ch ω (toC ω C) s t = C s t := by
  rw [Ch, toC, sq_xi hω hs ht, tq_th hω ht]

/-- t(|θ|) in place of t(θ): false at ω = 1, θ = 0, a corner of −e^{−|θ|}. -/
theorem wrong_diff_Psi (ω ξ θ : ℝ) :
    DifferentiableAt ℝ (fun p : ℝ × ℝ => (sq ω p.1 p.2, tq ω |p.2|)) (ξ, θ) := by
  unfold sq tq
  fun_prop

/-- √s in place of s: false at ξ = 0, where √s = |ξ|e^{−θ/ω}/√2. -/
theorem wrong_diff_sq (ω ξ θ : ℝ) : DifferentiableAt ℝ (fun p : ℝ × ℝ => √(sq ω p.1 p.2)) (ξ, θ) := by
  unfold sq
  fun_prop

/-- 0 ≤ ξ in place of 0 < ξ: false at F = √s, ξ = 0. -/
theorem wrong_diff_comp {ω : ℝ} {F : ℝ → ℝ → ℝ} (hF : DiffQ F) {ξ θ : ℝ} (hξ : 0 ≤ ξ) :
    DifferentiableAt ℝ (fun p : ℝ × ℝ => F (sq ω p.1 p.2) (tq ω p.2)) (ξ, θ) := by
  have h := (hF _ _ (sq_pos ω θ hξ) (tq_neg ω θ)).comp (ξ, θ) (diff_Psi ω ξ θ)
  exact h

/-- no hypothesis on Y: false at Y = |s − 1|, ω = 1, ξ = √2, θ = 0, where s = 1. -/
theorem wrong_toY_diff {ω : ℝ} {Y : ℝ → ℝ → ℝ} (hY : True) : DiffInn (toY ω Y) := fun ξ θ hξ =>
  ((diff_sq ω ξ θ).sqrt (sq_pos ω θ hξ).ne').mul (diff_comp hY hξ)

/-- no hypothesis on S: false at S = |s − 1|, ω = 1, ξ = √2, θ = 0, where s = 1. -/
theorem wrong_toS_diff {ω : ℝ} {S : ℝ → ℝ → ℝ} (hS : True) : DiffInn (toS ω S) := fun ξ θ hξ =>
  ((diff_sq ω ξ θ).const_mul √2).mul (diff_comp hS hξ)

/-- no hypothesis on C: false at C = |s − 1|, ω = 1, ξ = √2, θ = 0, where s = 1. -/
theorem wrong_toC_diff {ω : ℝ} {C : ℝ → ℝ → ℝ} (hC : True) : DiffInn (toC ω C) := fun _ _ hξ => diff_comp hC hξ

/-- 0 ≤ s in place of 0 < s: false at f = max(s, 0), g = s, s = 0, t = −1, 0 against 1. -/
theorem wrong_ps_congr {f g : ℝ → ℝ → ℝ} (h : ∀ s t, 0 < s → t < 0 → f s t = g s t) {s t : ℝ} (hs : 0 ≤ s)
    (ht : t < 0) : ps f s t = ps g s t :=
  Filter.EventuallyEq.deriv_eq (by filter_upwards [Ioi_mem_nhds hs] with x hx using h x t hx ht)

/-- t ≤ 0 in place of t < 0: false at f = min(t, 0), g = t, s = 1, t = 0, 0 against 1. -/
theorem wrong_pt_congr {f g : ℝ → ℝ → ℝ} (h : ∀ s t, 0 < s → t < 0 → f s t = g s t) {s t : ℝ} (hs : 0 < s)
    (ht : t ≤ 0) : pt f s t = pt g s t :=
  Filter.EventuallyEq.deriv_eq (by filter_upwards [Iio_mem_nhds ht] with x hx using h s x hs hx)

/-- agreement only for t < −1: false at Y = S = C = S' = C' = 0, Y' = max(t + 1, 0), where A1 = 1 at t = −½. -/
theorem wrong_heat_congr {Y S C Y' S' C' : ℝ → ℝ → ℝ} (hY : ∀ s t, 0 < s → t < -1 → Y s t = Y' s t)
    (hS : ∀ s t, 0 < s → t < 0 → S s t = S' s t) (hC : ∀ s t, 0 < s → t < 0 → C s t = C' s t) :
    Heat Y S C ↔ Heat Y' S' C' := by
  unfold Heat A1 A2 A3
  refine forall_congr' fun s => forall_congr' fun t => imp_congr_right fun hs => imp_congr_right fun ht => ?_
  rw [pt_congr hY hs ht, pt_congr hS hs ht, ps_congr hY hs ht, ps_congr hC hs ht, hY s t hs ht, hS s t hs ht,
    hC s t hs ht]

/-- ω ≠ 1 in place of ω ≠ 0: false at ω = 0, Y = S = 0, C = (t + 1)s, where the inner fields vanish and A3 = t + 1. -/
theorem wrong_heat_iff_inner {ω : ℝ} (hω : ω ≠ 1) {Y S C : ℝ → ℝ → ℝ} (hY : DiffQ Y) (hS : DiffQ S) (hC : DiffQ C) :
    Heat Y S C ↔ Inner ω (toY ω Y) (toS ω S) (toC ω C) := by
  rw [inner_iff_heat hω (toY_diff hY) (toS_diff hS) (toC_diff hC)]
  exact heat_congr (fun s t hs ht => (Yh_toY hω Y hs ht).symm) (fun s t hs ht => (Sh_toS hω S hs ht).symm)
    (fun s t hs ht => (Ch_toC hω C hs ht).symm)

/-- C ≠ 1 in place of C ≠ 0: false at C = S = 0, Y = s, s = 1, t = −1, where Y_s = 1 against −Y³/4 = −¼. -/
theorem wrong_heat_eq {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0) (hC : ∀ x < 0, C s x ≠ 1)
    (h1 : ∀ x < 0, A1 Y S C s x = 0) (h2 : A2 Y S C s t = 0) :
    ps Y s t = pt (fun s x => pt Y s x / C s x) s t / C s t - Y s t ^ 3 / 4 := by
  have e : pt S s t = pt (fun s x => pt Y s x / C s x) s t := by
    show deriv (fun x => S s x) t = deriv (fun x => pt Y s x / C s x) t
    refine Filter.EventuallyEq.deriv_eq ?_
    filter_upwards [Iio_mem_nhds ht] with x hx
    have := h1 x hx
    rw [A1] at this
    rw [eq_div_iff (hC x hx)]
    linear_combination (-1 : ℝ) * this
  rw [A2] at h2
  rw [← e, eq_sub_iff_add_eq, eq_div_iff (hC t ht)]
  linear_combination (-1 : ℝ) * h2

end DSS.HeatForm

end
