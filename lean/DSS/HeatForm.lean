import DSS.L2Forcing

/-!
# The heat form of the inner problem (GAMMA.md §3; #1135, FORMAL.md row 9)

The inner system at D = ∞ in the fields y, σ, c of (ξ, θ), with L = ξ²∂_ξ + ωξ∂_θ:
L y = cσ, Lσ = cξy_ξ + c(y²/2 − 1)y, ξc_ξ = cy²/2 (`E1`, `E2`, `E3` are the three residuals). The physical inner
variables are ρ = √(2s) (`rho`, so s = ρ²/2) and t < 0, with ξ = ρ/(−t) (`xi`) and θ = −ω ln(−t) (`th`). The heat
fields are Y = y/√s, S = σ/(√2 s) and C = c, composed with that map (`Yh`, `Sh`, `Ch`), and the heat system is
Y_t = CS, S_t = C(Y_s + Y³/4), C_s = CY²/4 (`A1`, `A2`, `A3`). Partial derivatives are `ps` and `pt` of
`DSS.L2Operator`, one-variable derivatives along the coordinate lines; the fields are differentiable as functions on
ℝ² (`U2`).

1. The chain rule (`hasDerivAt_comp_t`, `hasDerivAt_comp_s`): `L_eq_rho_dt`, L f = ρ∂_t f at fixed ρ, and
   `xi_dxi_eq`, ξf_ξ = 2s∂_s f = ρ∂_ρ f at fixed t.
2. **The identities** E1 = √2 s A1, E2 = 2s√s A2, E3 = 2s A3 at every s > 0, t < 0 (`E1_eq`, `E2_eq`, `E3_eq`), so
   the inner system holds at (ξ, θ) exactly when the heat system holds at (s, t) (`inner_iff_heat_at`).
3. For ω ≠ 0 the map (s, t) ↦ (ξ, θ) is a bijection of the quadrant s > 0, t < 0 onto the half-plane ξ > 0, with
   inverse (s, t) = ((ξe^{−θ/ω})²/2, −e^{−θ/ω}) (`sq`, `tq`; `xi_sq`, `th_tq`, `sq_xi`, `tq_th`).
4. **The equivalence.** For ω ≠ 0 and y, σ, c differentiable on ξ > 0, the inner system holds on ξ > 0 if and only if
   the heat system holds on s > 0, t < 0 (`inner_iff_heat`). Conversely, every triple Y, S, C differentiable on the
   quadrant is the heat form of the inner fields y = √s Y, σ = √2 s S, c = C (`toY`, `toS`, `toC`; `Yh_toY`, …),
   which are differentiable on ξ > 0, and it solves the heat system exactly when they solve the inner system
   (`heat_iff_inner`).
5. `heat_eq`: where C ≠ 0, the system gives the nonlinear heat equation Y_s = C⁻¹∂_t(C⁻¹∂_t Y) − Y³/4.

Not proved here: the inner system itself (the large-D limit of the field equations, README "The inner problem"), the
periodicity in θ of the DSS solution, and the symmetry argument of GAMMA.md §3–4 that follows the change of variables.

Controls, false statements proved false: `control_theta_sign` (with θ = +ω ln(−t), ρ∂_t is not L),
`control_no_sqrt2` (with σ = sS, E1 is not √2 s A1), `control_cubic` (with Y³/2 in the second equation, E2 is not
2s√s A2), `control_s_scale` (ξ∂_ξ is 2s∂_s, not s∂_s), `control_omega_zero` (the equivalence fails at ω = 0).
-/

namespace DSS.HeatForm

open DSS.L2Operator (ps pt)
open DSS.L2Forcing (U2 line_s line_t)
open Real Set Filter Topology

noncomputable section

/-! ## 1. The change of variables and the two systems -/

/-- ρ = √(2s), so s = ρ²/2. -/
def rho (s : ℝ) : ℝ := √(2 * s)

/-- ξ = ρ/(−t). -/
def xi (s t : ℝ) : ℝ := rho s / -t

/-- θ = −ω ln(−t). -/
def th (ω t : ℝ) : ℝ := -ω * Real.log (-t)

/-- L f = ξ²f_ξ + ωξf_θ. -/
def L (ω : ℝ) (f : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := ξ ^ 2 * ps f ξ θ + ω * ξ * pt f ξ θ

/-- L y − cσ. -/
def E1 (ω : ℝ) (y σ c : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := L ω y ξ θ - c ξ θ * σ ξ θ

/-- Lσ − cξy_ξ − c(y²/2 − 1)y. -/
def E2 (ω : ℝ) (y σ c : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ :=
  L ω σ ξ θ - (c ξ θ * (ξ * ps y ξ θ) + c ξ θ * (y ξ θ ^ 2 / 2 - 1) * y ξ θ)

/-- ξc_ξ − cy²/2. -/
def E3 (y c : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := ξ * ps c ξ θ - c ξ θ * y ξ θ ^ 2 / 2

/-- Y = y/√s at (ξ, θ) = (ξ(s, t), θ(t)). -/
def Yh (ω : ℝ) (y : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := y (xi s t) (th ω t) / √s

/-- S = σ/(√2 s). -/
def Sh (ω : ℝ) (σ : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := σ (xi s t) (th ω t) / (√2 * s)

/-- C = c. -/
def Ch (ω : ℝ) (c : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := c (xi s t) (th ω t)

/-- Y_t − CS. -/
def A1 (Y S C : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := pt Y s t - C s t * S s t

/-- S_t − C(Y_s + Y³/4). -/
def A2 (Y S C : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := pt S s t - C s t * (ps Y s t + Y s t ^ 3 / 4)

/-- C_s − CY²/4. -/
def A3 (Y C : ℝ → ℝ → ℝ) (s t : ℝ) : ℝ := ps C s t - C s t * Y s t ^ 2 / 4

/-! ## 2. The chain rule -/

theorem rho_pos {s : ℝ} (hs : 0 < s) : 0 < rho s := Real.sqrt_pos.2 (by positivity)

theorem rho_sq {s : ℝ} (hs : 0 ≤ s) : rho s ^ 2 = 2 * s := Real.sq_sqrt (by positivity)

theorem rho_eq {s : ℝ} : rho s = √2 * √s := Real.sqrt_mul (by norm_num) s

theorem xi_pos {s t : ℝ} (hs : 0 < s) (ht : t < 0) : 0 < xi s t := div_pos (rho_pos hs) (neg_pos.2 ht)

theorem hasDerivAt_rho {s : ℝ} (hs : 0 < s) : HasDerivAt rho (1 / rho s) s := by
  have h := ((hasDerivAt_id' s).const_mul 2).sqrt (by positivity)
  exact h.congr_deriv (by unfold rho; ring)

theorem hasDerivAt_xi_t {s t : ℝ} (ht : t < 0) : HasDerivAt (fun x => xi s x) (rho s / t ^ 2) t := by
  have h := (hasDerivAt_const t (rho s)).div (hasDerivAt_neg t) (neg_ne_zero.2 ht.ne)
  exact h.congr_deriv (by ring)

theorem hasDerivAt_xi_s {s t : ℝ} (hs : 0 < s) : HasDerivAt (fun x => xi x t) (1 / (rho s * -t)) s := by
  have h := (hasDerivAt_rho hs).div_const (-t)
  exact h.congr_deriv (by ring)

theorem hasDerivAt_th (ω : ℝ) {t : ℝ} (ht : t < 0) : HasDerivAt (fun x => th ω x) (-ω / t) t := by
  have h := ((hasDerivAt_neg t).log (neg_ne_zero.2 ht.ne)).const_mul (-ω)
  exact h.congr_deriv (by ring)

/-- The derivative of a field differentiable at (ξ, θ), in its partial derivatives. -/
theorem fderiv_apply {f : ℝ → ℝ → ℝ} {ξ θ : ℝ} (hf : DifferentiableAt ℝ (U2 f) (ξ, θ)) (a b : ℝ) :
    fderiv ℝ (U2 f) (ξ, θ) (a, b) = a * ps f ξ θ + b * pt f ξ θ := by
  have e : ((a, b) : ℝ × ℝ) = a • ((1 : ℝ), (0 : ℝ)) + b • ((0 : ℝ), (1 : ℝ)) := by ext <;> simp
  rw [show ps f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (1, 0) from (line_s hf).deriv,
    show pt f ξ θ = fderiv ℝ (U2 f) (ξ, θ) (0, 1) from (line_t hf).deriv, e, map_add, map_smul, map_smul,
    smul_eq_mul, smul_eq_mul]

/-- ∂_t at fixed s of f(ξ(s, t), θ(t)). -/
theorem hasDerivAt_comp_t (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    HasDerivAt (fun x => f (xi s x) (th ω x))
      (rho s / t ^ 2 * ps f (xi s t) (th ω t) + -ω / t * pt f (xi s t) (th ω t)) t := by
  have h := hf.hasFDerivAt.comp_hasDerivAt t ((hasDerivAt_xi_t ht).prodMk (hasDerivAt_th ω ht))
  rw [fderiv_apply hf] at h
  exact h

/-- ∂_s at fixed t of f(ξ(s, t), θ(t)). -/
theorem hasDerivAt_comp_s (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    HasDerivAt (fun x => f (xi x t) (th ω t)) (ps f (xi s t) (th ω t) / (rho s * -t)) s := by
  have h := hf.hasFDerivAt.comp_hasDerivAt s ((hasDerivAt_xi_s hs).prodMk (hasDerivAt_const s (th ω t)))
  rw [fderiv_apply hf] at h
  exact h.congr_deriv (by ring)

/-- L = ρ∂_t at fixed ρ. -/
theorem L_eq_rho_dt (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    rho s * deriv (fun x => f (xi s x) (th ω x)) t = L ω f (xi s t) (th ω t) := by
  rw [(hasDerivAt_comp_t ω ht hf).deriv, L, xi]
  ring

/-- ξ∂_ξ = 2s∂_s at fixed t, which is ρ∂_ρ. -/
theorem xi_dxi_eq (ω : ℝ) {f : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hf : DifferentiableAt ℝ (U2 f) (xi s t, th ω t)) :
    2 * s * deriv (fun x => f (xi x t) (th ω t)) s = xi s t * ps f (xi s t) (th ω t) := by
  rw [(hasDerivAt_comp_s ω hs hf).deriv, xi, ← rho_sq hs.le]
  have := (rho_pos hs).ne'
  field_simp [ht.ne]

/-! ## 3. The three identities -/

theorem pt_Yh (ω : ℝ) {y : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0) (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) :
    pt (Yh ω y) s t = deriv (fun x => y (xi s x) (th ω x)) t / √s :=
  (hasDerivAt_comp_t ω ht hy).differentiableAt.hasDerivAt.div_const (√s) |>.deriv

theorem pt_Sh (ω : ℝ) {σ : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0) (hσ : DifferentiableAt ℝ (U2 σ) (xi s t, th ω t)) :
    pt (Sh ω σ) s t = deriv (fun x => σ (xi s x) (th ω x)) t / (√2 * s) :=
  (hasDerivAt_comp_t ω ht hσ).differentiableAt.hasDerivAt.div_const (√2 * s) |>.deriv

theorem ps_Ch (ω : ℝ) {c : ℝ → ℝ → ℝ} {s t : ℝ} :
    ps (Ch ω c) s t = deriv (fun x => c (xi x t) (th ω t)) s := rfl

theorem ps_Yh (ω : ℝ) {y : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) :
    ps (Yh ω y) s t = (deriv (fun x => y (xi x t) (th ω t)) s * √s - y (xi s t) (th ω t) * (1 / (2 * √s)))
      / √s ^ 2 :=
  ((hasDerivAt_comp_s ω hs hy).differentiableAt.hasDerivAt.div (Real.hasDerivAt_sqrt hs.ne')
    (Real.sqrt_pos.2 hs).ne').deriv

/-- L y − cσ = √2 s (Y_t − CS). -/
theorem E1_eq (ω : ℝ) {y σ c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) :
    E1 ω y σ c (xi s t) (th ω t) = √2 * s * A1 (Yh ω y) (Sh ω σ) (Ch ω c) s t := by
  rw [E1, A1, pt_Yh ω ht hy, ← L_eq_rho_dt ω ht hy, rho_eq, Sh, Ch]
  have h2 := (Real.sqrt_pos.2 (by norm_num : (0 : ℝ) < 2)).ne'
  have hs' := (Real.sqrt_pos.2 hs).ne'
  have hss : √s ^ 2 = s := Real.sq_sqrt hs.le
  field_simp
  linear_combination (√2 * deriv (fun x => y (xi s x) (th ω x)) t) * hss

/-- Lσ − cξy_ξ − c(y²/2 − 1)y = 2s√s (S_t − C(Y_s + Y³/4)). -/
theorem E2_eq (ω : ℝ) {y σ c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) (hσ : DifferentiableAt ℝ (U2 σ) (xi s t, th ω t)) :
    E2 ω y σ c (xi s t) (th ω t) = 2 * s * √s * A2 (Yh ω y) (Sh ω σ) (Ch ω c) s t := by
  rw [E2, A2, ← L_eq_rho_dt ω ht hσ, ← xi_dxi_eq ω hs ht hy, pt_Sh ω ht hσ, ps_Yh ω hs hy, rho_eq, Yh, Ch]
  obtain ⟨u, hu, rfl⟩ : ∃ u, 0 < u ∧ s = u ^ 2 := ⟨√s, Real.sqrt_pos.2 hs, (Real.sq_sqrt hs.le).symm⟩
  rw [Real.sqrt_sq hu.le]
  have h2 : √2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h2' := (Real.sqrt_pos.2 (by norm_num : (0 : ℝ) < 2)).ne'
  have hu' := hu.ne'
  field_simp
  linear_combination (8 * u * deriv (fun x => σ (xi (u ^ 2) x) (th ω x)) t) * h2

/-- ξc_ξ − cy²/2 = 2s (C_s − CY²/4). -/
theorem E3_eq (ω : ℝ) {y c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hc : DifferentiableAt ℝ (U2 c) (xi s t, th ω t)) :
    E3 y c (xi s t) (th ω t) = 2 * s * A3 (Yh ω y) (Ch ω c) s t := by
  rw [E3, A3, ← xi_dxi_eq ω hs ht hc, ps_Ch, Yh, Ch, div_pow, Real.sq_sqrt hs.le]
  field_simp
  ring

/-- At s > 0, t < 0 the inner system holds at (ξ, θ) exactly when the heat system holds at (s, t). -/
theorem inner_iff_heat_at (ω : ℝ) {y σ c : ℝ → ℝ → ℝ} {s t : ℝ} (hs : 0 < s) (ht : t < 0)
    (hy : DifferentiableAt ℝ (U2 y) (xi s t, th ω t)) (hσ : DifferentiableAt ℝ (U2 σ) (xi s t, th ω t))
    (hc : DifferentiableAt ℝ (U2 c) (xi s t, th ω t)) :
    (E1 ω y σ c (xi s t) (th ω t) = 0 ∧ E2 ω y σ c (xi s t) (th ω t) = 0 ∧ E3 y c (xi s t) (th ω t) = 0) ↔
      (A1 (Yh ω y) (Sh ω σ) (Ch ω c) s t = 0 ∧ A2 (Yh ω y) (Sh ω σ) (Ch ω c) s t = 0 ∧
        A3 (Yh ω y) (Ch ω c) s t = 0) := by
  rw [E1_eq ω hs ht hy, E2_eq ω hs ht hy hσ, E3_eq ω hs ht hc]
  simp [hs.ne', (Real.sqrt_pos.2 hs).ne']

/-! ## 4. The map (s, t) ↦ (ξ, θ) is a bijection for ω ≠ 0 -/

/-- t = −e^{−θ/ω}. -/
def tq (ω θ : ℝ) : ℝ := -Real.exp (-θ / ω)

/-- s = (ξe^{−θ/ω})²/2. -/
def sq (ω ξ θ : ℝ) : ℝ := (ξ * Real.exp (-θ / ω)) ^ 2 / 2

theorem tq_neg (ω θ : ℝ) : tq ω θ < 0 := neg_lt_zero.2 (Real.exp_pos _)

theorem sq_pos (ω : ℝ) {ξ : ℝ} (θ : ℝ) (hξ : 0 < ξ) : 0 < sq ω ξ θ := by unfold sq; positivity

theorem th_tq {ω : ℝ} (hω : ω ≠ 0) (θ : ℝ) : th ω (tq ω θ) = θ := by
  rw [th, tq, neg_neg, Real.log_exp]
  field_simp

theorem xi_sq (ω : ℝ) {ξ : ℝ} (θ : ℝ) (hξ : 0 < ξ) : xi (sq ω ξ θ) (tq ω θ) = ξ := by
  rw [xi, rho, sq, tq, neg_neg, show 2 * ((ξ * Real.exp (-θ / ω)) ^ 2 / 2) = (ξ * Real.exp (-θ / ω)) ^ 2 by ring,
    Real.sqrt_sq (by positivity)]
  field_simp

theorem tq_th {ω t : ℝ} (hω : ω ≠ 0) (ht : t < 0) : tq ω (th ω t) = t := by
  rw [tq, th, show -(-ω * Real.log (-t)) / ω = Real.log (-t) by field_simp, Real.exp_log (neg_pos.2 ht), neg_neg]

theorem sq_xi {ω s t : ℝ} (hω : ω ≠ 0) (hs : 0 < s) (ht : t < 0) : sq ω (xi s t) (th ω t) = s := by
  rw [sq, th, show -(-ω * Real.log (-t)) / ω = Real.log (-t) by field_simp, Real.exp_log (neg_pos.2 ht), xi,
    div_mul_cancel₀ _ (neg_ne_zero.2 ht.ne), rho_sq hs.le]
  ring

/-! ## 5. The equivalence -/

/-- The inner system on the half-plane ξ > 0. -/
def Inner (ω : ℝ) (y σ c : ℝ → ℝ → ℝ) : Prop :=
  ∀ ξ θ, 0 < ξ → E1 ω y σ c ξ θ = 0 ∧ E2 ω y σ c ξ θ = 0 ∧ E3 y c ξ θ = 0

/-- The heat system on the quadrant s > 0, t < 0. -/
def Heat (Y S C : ℝ → ℝ → ℝ) : Prop :=
  ∀ s t, 0 < s → t < 0 → A1 Y S C s t = 0 ∧ A2 Y S C s t = 0 ∧ A3 Y C s t = 0

/-- Differentiable on the half-plane ξ > 0. -/
def DiffInn (f : ℝ → ℝ → ℝ) : Prop := ∀ ξ θ, 0 < ξ → DifferentiableAt ℝ (U2 f) (ξ, θ)

/-- Differentiable on the quadrant s > 0, t < 0. -/
def DiffQ (f : ℝ → ℝ → ℝ) : Prop := ∀ s t, 0 < s → t < 0 → DifferentiableAt ℝ (U2 f) (s, t)

/-- For ω ≠ 0 and y, σ, c differentiable on ξ > 0: the inner system holds on ξ > 0 if and only if the heat system
holds on s > 0, t < 0. -/
theorem inner_iff_heat {ω : ℝ} (hω : ω ≠ 0) {y σ c : ℝ → ℝ → ℝ} (hy : DiffInn y) (hσ : DiffInn σ)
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

/-- y = √s Y as a field of (ξ, θ). -/
def toY (ω : ℝ) (Y : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := √(sq ω ξ θ) * Y (sq ω ξ θ) (tq ω θ)

/-- σ = √2 s S. -/
def toS (ω : ℝ) (S : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := √2 * sq ω ξ θ * S (sq ω ξ θ) (tq ω θ)

/-- c = C. -/
def toC (ω : ℝ) (C : ℝ → ℝ → ℝ) (ξ θ : ℝ) : ℝ := C (sq ω ξ θ) (tq ω θ)

theorem Yh_toY {ω : ℝ} (hω : ω ≠ 0) (Y : ℝ → ℝ → ℝ) {s t : ℝ} (hs : 0 < s) (ht : t < 0) :
    Yh ω (toY ω Y) s t = Y s t := by
  rw [Yh, toY, sq_xi hω hs ht, tq_th hω ht]
  have := (Real.sqrt_pos.2 hs).ne'
  field_simp

theorem Sh_toS {ω : ℝ} (hω : ω ≠ 0) (S : ℝ → ℝ → ℝ) {s t : ℝ} (hs : 0 < s) (ht : t < 0) :
    Sh ω (toS ω S) s t = S s t := by
  rw [Sh, toS, sq_xi hω hs ht, tq_th hω ht]
  have := hs.ne'
  field_simp

theorem Ch_toC {ω : ℝ} (hω : ω ≠ 0) (C : ℝ → ℝ → ℝ) {s t : ℝ} (hs : 0 < s) (ht : t < 0) :
    Ch ω (toC ω C) s t = C s t := by
  rw [Ch, toC, sq_xi hω hs ht, tq_th hω ht]

theorem diff_Psi (ω ξ θ : ℝ) :
    DifferentiableAt ℝ (fun p : ℝ × ℝ => (sq ω p.1 p.2, tq ω p.2)) (ξ, θ) := by
  unfold sq tq
  fun_prop

theorem diff_sq (ω ξ θ : ℝ) : DifferentiableAt ℝ (fun p : ℝ × ℝ => sq ω p.1 p.2) (ξ, θ) := by
  unfold sq
  fun_prop

theorem diff_comp {ω : ℝ} {F : ℝ → ℝ → ℝ} (hF : DiffQ F) {ξ θ : ℝ} (hξ : 0 < ξ) :
    DifferentiableAt ℝ (fun p : ℝ × ℝ => F (sq ω p.1 p.2) (tq ω p.2)) (ξ, θ) := by
  have h := (hF _ _ (sq_pos ω θ hξ) (tq_neg ω θ)).comp (ξ, θ) (diff_Psi ω ξ θ)
  exact h

theorem toY_diff {ω : ℝ} {Y : ℝ → ℝ → ℝ} (hY : DiffQ Y) : DiffInn (toY ω Y) := fun ξ θ hξ =>
  ((diff_sq ω ξ θ).sqrt (sq_pos ω θ hξ).ne').mul (diff_comp hY hξ)

theorem toS_diff {ω : ℝ} {S : ℝ → ℝ → ℝ} (hS : DiffQ S) : DiffInn (toS ω S) := fun ξ θ hξ =>
  ((diff_sq ω ξ θ).const_mul √2).mul (diff_comp hS hξ)

theorem toC_diff {ω : ℝ} {C : ℝ → ℝ → ℝ} (hC : DiffQ C) : DiffInn (toC ω C) := fun _ _ hξ => diff_comp hC hξ

theorem ps_congr {f g : ℝ → ℝ → ℝ} (h : ∀ s t, 0 < s → t < 0 → f s t = g s t) {s t : ℝ} (hs : 0 < s)
    (ht : t < 0) : ps f s t = ps g s t :=
  Filter.EventuallyEq.deriv_eq (by filter_upwards [Ioi_mem_nhds hs] with x hx using h x t hx ht)

theorem pt_congr {f g : ℝ → ℝ → ℝ} (h : ∀ s t, 0 < s → t < 0 → f s t = g s t) {s t : ℝ} (hs : 0 < s)
    (ht : t < 0) : pt f s t = pt g s t :=
  Filter.EventuallyEq.deriv_eq (by filter_upwards [Iio_mem_nhds ht] with x hx using h s x hs hx)

/-- The heat system sees its fields only on the quadrant. -/
theorem heat_congr {Y S C Y' S' C' : ℝ → ℝ → ℝ} (hY : ∀ s t, 0 < s → t < 0 → Y s t = Y' s t)
    (hS : ∀ s t, 0 < s → t < 0 → S s t = S' s t) (hC : ∀ s t, 0 < s → t < 0 → C s t = C' s t) :
    Heat Y S C ↔ Heat Y' S' C' := by
  unfold Heat A1 A2 A3
  refine forall_congr' fun s => forall_congr' fun t => imp_congr_right fun hs => imp_congr_right fun ht => ?_
  rw [pt_congr hY hs ht, pt_congr hS hs ht, ps_congr hY hs ht, ps_congr hC hs ht, hY s t hs ht, hS s t hs ht,
    hC s t hs ht]

/-- Every triple Y, S, C differentiable on the quadrant is the heat form of y = √s Y, σ = √2 s S, c = C, which are
differentiable on ξ > 0; for ω ≠ 0 it solves the heat system exactly when they solve the inner system. -/
theorem heat_iff_inner {ω : ℝ} (hω : ω ≠ 0) {Y S C : ℝ → ℝ → ℝ} (hY : DiffQ Y) (hS : DiffQ S) (hC : DiffQ C) :
    Heat Y S C ↔ Inner ω (toY ω Y) (toS ω S) (toC ω C) := by
  rw [inner_iff_heat hω (toY_diff hY) (toS_diff hS) (toC_diff hC)]
  exact heat_congr (fun s t hs ht => (Yh_toY hω Y hs ht).symm) (fun s t hs ht => (Sh_toS hω S hs ht).symm)
    (fun s t hs ht => (Ch_toC hω C hs ht).symm)

/-- Where C ≠ 0, the system gives the nonlinear heat equation Y_s = C⁻¹∂_t(C⁻¹∂_t Y) − Y³/4. -/
theorem heat_eq {Y S C : ℝ → ℝ → ℝ} {s t : ℝ} (ht : t < 0) (hC : ∀ x < 0, C s x ≠ 0)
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

/-! ## 6. Controls -/

/-- With θ = +ω ln(−t), ρ∂_t is not L. -/
theorem control_theta_sign : ¬ ∀ (ω s t : ℝ) (f : ℝ → ℝ → ℝ), 0 < s → t < 0 →
    DifferentiableAt ℝ (U2 f) (xi s t, ω * Real.log (-t)) →
    rho s * deriv (fun x => f (xi s x) (ω * Real.log (-x))) t = L ω f (xi s t) (ω * Real.log (-t)) := by
  intro h
  have := h 1 (1 / 2) (-1) (fun _ θ => θ) (by norm_num) (by norm_num) differentiableAt_snd
  have hr : rho (1 / 2) = 1 := by norm_num [rho]
  have hd : deriv (fun x : ℝ => 1 * Real.log (-x)) (-1) = -1 := by
    rw [(((hasDerivAt_neg (-1 : ℝ)).log (by norm_num)).const_mul 1).deriv]
    norm_num
  simp only [L, ps, pt, xi, hr, hd] at this
  norm_num at this

/-- With σ = sS (no √2), E1 is not √2 s A1. -/
theorem control_no_sqrt2 : ¬ ∀ (ω : ℝ) (y σ c : ℝ → ℝ → ℝ) (s t : ℝ), 0 < s → t < 0 →
    DifferentiableAt ℝ (U2 y) (xi s t, th ω t) →
    E1 ω y σ c (xi s t) (th ω t) = √2 * s * A1 (Yh ω y) (fun s t => σ (xi s t) (th ω t) / s) (Ch ω c) s t := by
  intro h
  have := h 1 (fun _ _ => 0) (fun _ _ => 1) (fun _ _ => 1) 1 (-1) one_pos (by norm_num) (differentiableAt_const _)
  simp [E1, A1, L, ps, pt, Yh, Ch] at this
  rw [eq_comm, Real.sqrt_eq_one] at this
  norm_num at this

/-- With Y³/2 in place of Y³/4 in the second equation, E2 is not 2s√s times its residual. -/
theorem control_cubic : ¬ ∀ (ω : ℝ) (y σ c : ℝ → ℝ → ℝ) (s t : ℝ), 0 < s → t < 0 →
    DifferentiableAt ℝ (U2 y) (xi s t, th ω t) → DifferentiableAt ℝ (U2 σ) (xi s t, th ω t) →
    E2 ω y σ c (xi s t) (th ω t) = 2 * s * √s *
      (pt (Sh ω σ) s t - Ch ω c s t * (ps (Yh ω y) s t + Yh ω y s t ^ 3 / 2)) := by
  intro h
  have h' := h 1 (fun ξ _ => ξ) (fun _ _ => 0) (fun _ _ => 1) (1 / 2) (-1) (by norm_num) (by norm_num)
    differentiableAt_fst (differentiableAt_const _)
  rw [E2_eq 1 (by norm_num) (by norm_num) differentiableAt_fst (differentiableAt_const _), A2] at h'
  have key : 2 * (1 / 2) * √(1 / 2) * Yh 1 (fun ξ _ => ξ) (1 / 2) (-1) ^ 3 = 0 := by
    simp only [Ch] at h'
    linear_combination 4 * h'
  norm_num [Yh, xi, rho] at key

/-- ξ∂_ξ is 2s∂_s, not s∂_s: E3 is not s A3. -/
theorem control_s_scale : ¬ ∀ (ω : ℝ) (y c : ℝ → ℝ → ℝ) (s t : ℝ), 0 < s → t < 0 →
    DifferentiableAt ℝ (U2 c) (xi s t, th ω t) → E3 y c (xi s t) (th ω t) = s * A3 (Yh ω y) (Ch ω c) s t := by
  intro h
  have h' := h 1 (fun _ _ => 0) (fun ξ _ => ξ) (1 / 2) (-1) (by norm_num) (by norm_num) differentiableAt_fst
  have e := E3_eq 1 (y := fun _ _ => 0) (c := fun ξ _ => ξ) (s := 1 / 2) (t := -1) (by norm_num) (by norm_num)
    differentiableAt_fst
  have hE : E3 (fun _ _ => 0) (fun ξ _ => ξ) (xi (1 / 2) (-1)) (th 1 (-1)) = 1 := by
    norm_num [E3, ps, xi, rho]
  linarith

/-- At ω = 0 the equivalence fails: θ(t) = 0, so the heat system does not see c off θ = 0. -/
theorem control_omega_zero : ¬ ∀ (y σ c : ℝ → ℝ → ℝ), DiffInn y → DiffInn σ → DiffInn c →
    (Inner 0 y σ c ↔ Heat (Yh 0 y) (Sh 0 σ) (Ch 0 c)) := by
  intro h
  have := h (fun _ _ => 0) (fun _ _ => 0) (fun ξ θ => θ * ξ) (fun _ _ _ => differentiableAt_const _)
    (fun _ _ _ => differentiableAt_const _) (fun _ _ _ => differentiableAt_snd.mul differentiableAt_fst)
  have hH : Heat (Yh 0 (fun _ _ => 0)) (Sh 0 (fun _ _ => 0)) (Ch 0 (fun ξ θ => θ * ξ)) := by
    intro s t _ _
    simp [A1, A2, A3, Yh, Sh, Ch, th, ps, pt]
  have hI := (this.2 hH) 1 1 one_pos
  norm_num [E3, ps] at hI

end

end DSS.HeatForm
